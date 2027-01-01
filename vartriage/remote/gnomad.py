"""Remote tabix gnomAD allele frequency backend.

Queries gnomAD allele frequencies from remote tabix-indexed VCF files
using HTTP byte-range requests via pysam.TabixFile. gnomAD distributes
one VCF per chromosome, so the URL template uses a {chrom} placeholder.

Satisfies the FrequencyDatabase protocol from vartriage.protocols.
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import functools
import logging
import math
import time
from collections import defaultdict
from collections.abc import Callable, Iterator
from pathlib import Path

import pysam

from vartriage.mito.genetic_code import is_mitochondrial
from vartriage.models.resolution import Resolution
from vartriage.remote.cache import RemoteScoreCache
from vartriage.remote.circuit_breaker import CircuitBreaker
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.presets import (
    get_preset,
    preset_name_for_url,
    resolve_cache_source_id,
    resolve_preset,
)

logger = logging.getLogger(__name__)

_SOURCE_ID = "gnomad-remote"

# gnomAD v4 ancestry groups carried as AF_<pop> subfields in the VCF INFO column,
# alongside the global "AF". These are the seven continental groups gnomAD reports
# per-ancestry allele frequencies for.
GNOMAD_POPULATIONS: tuple[str, ...] = (
    "afr",
    "amr",
    "asj",
    "eas",
    "fin",
    "nfe",
    "sas",
)

# INFO keys parsed for per-population lookups: global AF plus AF_<pop> for each group.
_POP_AF_KEYS: tuple[str, ...] = (
    "AF",
    *tuple(f"AF_{pop}" for pop in GNOMAD_POPULATIONS),
)

# Homozygote-count key carried alongside the AF subfields for BS2 evaluation.
# gnomAD v4 names it nhomalt; it is split per-ALT like the AF_* fields.
_HOM_COUNT_KEY = "nhomalt"

# SpliceAI maximum delta score that gnomAD v4 carries on each site record.
# The VCF declares it Number=1 (one value per record, not per ALT), so it is
# only attributed to an allele when the record has a single ALT.
SPLICEAI_KEY = "spliceai_ds_max"

# Suffix on the population cache id. Version 2 maps also carry SPLICEAI_KEY,
# so maps cached before it was parsed are not read back as "no SpliceAI".
_POPULATION_CACHE_VERSION = "pop2"

_VariantKey = tuple[str, int, str, str]
_PopulationMap = dict[str, float]


class RemoteTabixGnomAD:
    """gnomAD frequency lookups via remote tabix-indexed VCF.

    Satisfies the FrequencyDatabase protocol. Handles per-chromosome
    URL templates and multi-allelic VCF records. Uses retry with
    exponential backoff on transient network failures, consistent
    with the CADD backend.

    Parameters
    ----------
    config : RemoteTabixConfig
        Remote backend configuration. Must have gnomad_remote_url set.

    Raises
    ------
    ValueError
        If gnomad_remote_url is None.
    """

    def __init__(self, config: RemoteTabixConfig) -> None:
        if config.gnomad_remote_url is None:
            raise ValueError("gnomad_remote_url is required for RemoteTabixGnomAD")

        self._config = config
        self._url_template = resolve_preset(config.gnomad_remote_url)
        # A preset name and its URL name the same file, so they share an id.
        primary_source_id = resolve_cache_source_id(
            _SOURCE_ID, preset_name_for_url(self._url_template)
        )

        # Genomes fallback support
        preset = get_preset(config.gnomad_remote_url)
        if config.gnomad_genomes_remote_url is not None:
            self._genomes_url_template: str | None = resolve_preset(
                config.gnomad_genomes_remote_url
            )
        elif preset is not None and preset.genomes_url is not None:
            self._genomes_url_template = preset.genomes_url
        elif "gnomad.exomes.v4" in self._url_template:
            self._genomes_url_template = resolve_preset("gnomad-genomes-v4-grch38")
        else:
            self._genomes_url_template = None

        # A cached entry records the result of the whole lookup, so the cache
        # id has to say whether the genomes fallback ran. Without the suffix an
        # empty map written by an exomes-only lookup would be read back as
        # "absent from exomes and genomes" and the fallback would never run.
        if self._genomes_url_template is None:
            self._source_id = primary_source_id
        else:
            genomes_source_id = resolve_cache_source_id(
                _SOURCE_ID, preset_name_for_url(self._genomes_url_template)
            )
            genomes_token = genomes_source_id.removeprefix(f"{_SOURCE_ID}:")
            self._source_id = f"{primary_source_id}+fallback:{genomes_token}"

        self._cache = RemoteScoreCache(
            db_path=config.cache_path,
            ttl_days=config.cache_ttl_days,
        )
        self._breaker = CircuitBreaker()
        self._tabix_handles: dict[str, pysam.TabixFile] = {}
        self._genomes_tabix_handles: dict[str, pysam.TabixFile] = {}

        # Stats for audit trail
        self._network_fetches = 0
        self._cache_hits = 0
        self._frequency_lookup_failures = 0
        self._population_lookup_failures = 0

        # Read from the preset, not inferred from errors: an open that fails
        # during an outage looks the same as one for a file that does not exist.
        self._has_mitochondrial_file = _release_has_mitochondrial_file(
            self._url_template
        )

    def load(self, reference_path: Path) -> None:
        """No-op for protocol compatibility.

        Remote backends don't load from a local file. The URL is
        configured via RemoteTabixConfig at construction time.
        """

    def lookup_batch_resolutions(
        self, variants: list[_VariantKey]
    ) -> list[Resolution[float]]:
        """Query allele frequencies with explicit tri-state resolution outcomes.

        Checks the local cache first, then queries uncached variants
        via remote tabix. Returns a Resolution per variant:
        - Resolution.found(af) for variants observed in gnomAD.
        - Resolution.confirmed_absent() for variants queried and confirmed absent.
        - Resolution.lookup_failed(reason) when circuit breaker is open or query failed.

        Parameters
        ----------
        variants : list[tuple[str, int, str, str]]
            (chrom, pos, ref, alt) tuples.

        Returns
        -------
        list[Resolution[float]]
            Tri-state resolutions positionally matched to input.
        """
        if not variants:
            return []

        resolutions: list[Resolution[float] | None] = [None] * len(variants)
        uncached_indices: list[int] = []

        # Phase 1: check cache. A score hit returns found; a confirmed
        # absence returns confirmed_absent without a remote query.
        variant_list = list(variants)
        cached_scores = self._cache.get_batch(self._source_id, variant_list)
        absent_flags: list[bool] | None = None

        for i, score in enumerate(cached_scores):
            if score is not None:
                resolutions[i] = Resolution.found(score)
                self._cache_hits += 1
            else:
                if absent_flags is None:
                    absent_flags = self._cache.get_absent_batch(
                        self._source_id, variant_list
                    )
                if absent_flags[i]:
                    resolutions[i] = Resolution.confirmed_absent()
                    self._cache_hits += 1
                else:
                    uncached_indices.append(i)

        if not uncached_indices:
            return [res for res in resolutions if res is not None]

        # Phase 2: query remote for cache misses. Ranges that fail are retried
        # in deferred passes before any variant is reported as lookup_failed.
        uncached_variants = [variants[i] for i in uncached_indices]
        remote_results: dict[_VariantKey, float] = {}
        confirmed_absent: set[_VariantKey] = set()

        def run_pass(pending: list[_VariantKey]) -> list[_VariantKey]:
            if self._breaker_blocks(len(pending), "frequency"):
                return pending
            found, absent, failed = self._query_remote_batched(pending)
            remote_results.update(found)
            confirmed_absent.update(absent)
            return failed

        failed = set(
            self._run_with_deferred_retries(uncached_variants, run_pass, "frequency")
        )
        if failed:
            # Another caller sharing the cache may have completed these.
            pending = list(failed)
            scores = self._cache.get_batch(self._source_id, pending)
            absent = self._cache.get_absent_batch(self._source_id, pending)
            for variant, score, is_absent in zip(pending, scores, absent, strict=True):
                if score is not None:
                    remote_results[variant] = score
                elif is_absent:
                    confirmed_absent.add(variant)
                else:
                    continue
                failed.discard(variant)
        self._frequency_lookup_failures += len(failed)

        # Phase 3: merge results and cache. Present variants cache their score;
        # variants a successful fetch did not find cache as confirmed absent so
        # the next run is a hit, not a re-query. A failed fetch yields lookup_failed.
        cache_entries: list[tuple[str, int, str, str, float]] = []

        for idx, variant in zip(uncached_indices, uncached_variants, strict=True):
            af = remote_results.get(variant)
            if af is not None:
                resolutions[idx] = Resolution.found(af)
                chrom, pos, ref, alt = variant
                cache_entries.append((chrom, pos, ref, alt, af))
            elif variant in confirmed_absent and variant not in failed:
                resolutions[idx] = Resolution.confirmed_absent()
            else:
                resolutions[idx] = Resolution.lookup_failed(
                    self._failure_reason(variant)
                )

        if cache_entries:
            self._cache.put_batch(self._source_id, cache_entries)
        absent_entries = [v for v in confirmed_absent if v not in failed]
        if absent_entries:
            self._cache.put_absent_batch(self._source_id, absent_entries)

        return [res for res in resolutions if res is not None]

    def lookup_batch_cached_resolutions(
        self, variants: list[_VariantKey]
    ) -> list[Resolution[float] | None]:
        """Return the global-frequency results the cache already holds.

        Makes no remote query. Returns, positionally, found for a cached
        frequency, confirmed_absent for a cached absence, and None where the
        cache holds nothing. Each hit counts toward :attr:`cache_hits`.
        """
        if not variants:
            return []
        variant_list = list(variants)
        scores = self._cache.get_batch(self._source_id, variant_list)
        absent = self._cache.get_absent_batch(self._source_id, variant_list)
        results: list[Resolution[float] | None] = []
        for score, is_absent in zip(scores, absent, strict=True):
            if score is not None:
                results.append(Resolution.found(score))
            elif is_absent:
                results.append(Resolution.confirmed_absent())
            else:
                results.append(None)
                continue
            self._cache_hits += 1
        return results

    def lookup_batch(self, variants: list[_VariantKey]) -> list[float | None]:
        """Query allele frequencies for a batch of variants.

        Checks the local cache first, then queries uncached variants
        via remote tabix. Returns frequencies in the same positional
        order as the input list.

        Parameters
        ----------
        variants : list[tuple[str, int, str, str]]
            (chrom, pos, ref, alt) tuples.

        Returns
        -------
        list[float | None]
            Allele frequencies positionally matched. None for
            variants not found or when the circuit breaker is open.
        """
        resolutions = self.lookup_batch_resolutions(variants)
        return [res.value if res.is_found else None for res in resolutions]

    def lookup_batch_populations(
        self, variants: list[_VariantKey]
    ) -> list[_PopulationMap | None]:
        """Query per-population allele frequencies for a batch of variants.

        Returns, positionally matched to the input, a map per variant holding the
        global "AF" plus each "AF_<pop>" subfield present (keys: "AF" and
        "AF_afr".."AF_sas"). None marks a variant that is not in gnomAD and a
        variant whose lookup failed alike; use
        :meth:`lookup_batch_population_resolutions` to tell them apart.
        """
        return [
            res.value if res.is_found else None
            for res in self.lookup_batch_population_resolutions(variants)
        ]

    def lookup_batch_population_resolutions(
        self, variants: list[_VariantKey]
    ) -> list[Resolution[_PopulationMap]]:
        """Query per-population allele frequencies with tri-state outcomes.

        Returns a Resolution per variant: found with the population map,
        confirmed_absent when every queried release was consulted and none
        holds the variant, or lookup_failed when a remote query could not
        complete. Failed ranges are retried in deferred passes first (see
        ``RemoteTabixConfig.deferred_retry_passes``). Results come from a
        dedicated population-map cache with the same TTL and pinning
        semantics as the single-float cache, and a failed lookup is never
        cached, so the next run queries it again.
        """
        if not variants:
            return []

        resolved: dict[_VariantKey, _PopulationMap] = {}
        uncached: list[_VariantKey] = []
        # A stored empty map is a hit: confirmed queried, nothing found.
        cached_maps = self._cache.get_population_batch(
            self._population_source_id, list(variants)
        )
        for variant, af_map in zip(variants, cached_maps, strict=True):
            if af_map is None:
                uncached.append(variant)
            else:
                resolved[variant] = af_map

        def run_pass(pending: list[_VariantKey]) -> list[_VariantKey]:
            if self._breaker_blocks(len(pending), "population"):
                return pending
            return self._fetch_population_groups(pending, resolved)

        failed = set(
            self._run_with_deferred_retries(
                list(dict.fromkeys(uncached)), run_pass, "population"
            )
        )
        if failed:
            # Another caller sharing the cache may have completed these.
            pending = list(failed)
            stored = self._cache.get_population_batch(
                self._population_source_id, pending
            )
            for variant, af_map in zip(pending, stored, strict=True):
                if af_map is not None:
                    resolved[variant] = af_map
                    failed.discard(variant)
        self._population_lookup_failures += len(failed)

        results: list[Resolution[_PopulationMap]] = []
        for variant in variants:
            if variant in failed or variant not in resolved:
                results.append(Resolution.lookup_failed(self._failure_reason(variant)))
            elif resolved[variant]:
                results.append(Resolution.found(resolved[variant]))
            else:
                results.append(Resolution.confirmed_absent())
        return results

    def _fetch_population_groups(
        self,
        pending: list[_VariantKey],
        resolved: dict[_VariantKey, _PopulationMap],
    ) -> list[_VariantKey]:
        """Range-query population maps for ``pending``; return what failed.

        Every variant of a group whose query completed is written to
        ``resolved`` (an empty map for a confirmed absence) and to the cache,
        group by group, so an interrupted run resumes from the last completed
        group. Variants of a failed group are returned and not cached: an
        empty result from a failed fetch is not a confirmed absence.
        """
        failed: list[_VariantKey] = []
        for chrom, group in self._iter_groups(pending):
            fetch_ok, group_maps = self._query_range_populations(chrom, group)
            if not fetch_ok:
                failed.extend(group)
                continue

            unresolved: set[_VariantKey] = set()
            missing_variants = [v for v in group if not group_maps.get(v)]
            if missing_variants and self._genomes_url_template is not None:
                g_fetch_ok, g_maps = self._query_range_populations(
                    chrom, missing_variants, is_genomes=True
                )
                if g_fetch_ok:
                    group_maps.update({v: m for v, m in g_maps.items() if m})
                else:
                    # Not confirmed absent. Use any result another caller
                    # stored in the meantime and retry the rest.
                    unresolved = set(missing_variants)
                    stored = self._cache.get_population_batch(
                        self._population_source_id, missing_variants
                    )
                    for variant, af_map in zip(missing_variants, stored, strict=True):
                        if af_map:
                            group_maps[variant] = af_map
                            unresolved.discard(variant)

            entries: list[tuple[str, int, str, str, _PopulationMap]] = []
            for variant in group:
                if variant in unresolved:
                    failed.append(variant)
                    continue
                af_map = group_maps.get(variant, {})
                resolved[variant] = af_map
                entries.append((*variant, af_map))
            if entries:
                self._cache.put_population_batch(self._population_source_id, entries)
        return failed

    def _run_with_deferred_retries(
        self,
        variants: list[_VariantKey],
        run_pass: Callable[[list[_VariantKey]], list[_VariantKey]],
        kind: str,
    ) -> list[_VariantKey]:
        """Run ``run_pass`` and retry what it returns in deferred passes.

        A remote outage can outlast the per-query retries in
        ``_fetch_records``, which back off for seconds. Deferred passes wait
        ``deferred_retry_delay`` seconds, long enough for the circuit breaker
        to allow a probe, and retry only the variants that failed. Variants
        on a chromosome the release has no file for are not queried at all.
        Returns the variants still unresolved, including those.
        """
        outside = [v for v in variants if self._is_outside_release(v[0])]
        if outside:
            logger.info(
                "%d remote gnomAD %s lookups are for a chromosome the release has "
                "no file for (%s) and are reported as lookup_failed",
                len(outside),
                kind,
                ", ".join(sorted({v[0] for v in outside})),
            )
        queried = [v for v in variants if not self._is_outside_release(v[0])]
        pending = run_pass(queried) if queried else []
        passes = self._config.deferred_retry_passes
        for attempt in range(1, passes + 1):
            if not pending:
                break
            logger.warning(
                "Retrying %d remote gnomAD %s lookups in %.0fs (deferred pass %d/%d)",
                len(pending),
                kind,
                self._config.deferred_retry_delay,
                attempt,
                passes,
            )
            time.sleep(self._config.deferred_retry_delay)
            pending = run_pass(pending)
        if pending:
            logger.warning(
                "%d remote gnomAD %s lookups failed and are reported as "
                "lookup_failed; they will be queried again on the next run",
                len(pending),
                kind,
            )
        return outside + pending

    def _breaker_blocks(self, count: int, kind: str) -> bool:
        """True, with a WARNING, when the open circuit breaker skips a pass."""
        if not self._breaker.is_open:
            return False
        logger.warning(
            "Circuit breaker open after repeated remote failures; deferring %d "
            "gnomAD %s lookups",
            count,
            kind,
        )
        return True

    def _is_outside_release(self, chrom: str) -> bool:
        """True when the release publishes no file for ``chrom``."""
        return not self._has_mitochondrial_file and is_mitochondrial(chrom)

    def _failure_reason(self, variant: _VariantKey) -> str:
        """Why a lookup for ``variant`` reports lookup_failed."""
        if self._is_outside_release(variant[0]):
            return f"The gnomAD release has no file for {variant[0]}"
        return "Remote range query failed or timed out"

    def _query_range_populations(
        self,
        chrom: str,
        group: list[_VariantKey],
        is_genomes: bool = False,
    ) -> tuple[bool, dict[_VariantKey, dict[str, float]]]:
        """Range-query the remote gnomAD VCF, returning per-population AF maps.

        Returns a (fetch_ok, maps) pair. fetch_ok is True when the remote range
        query completed (including a successful query that found nothing), and
        False when the fetch exhausted its retries or degraded. The caller must
        not cache results from a failed fetch, since an empty map then means
        "query failed", not "confirmed absent".
        """
        results: dict[_VariantKey, dict[str, float]] = {}

        wanted: dict[tuple[int, str, str], _VariantKey] = {}
        for variant in group:
            _, pos, ref, alt = variant
            wanted[(pos, ref, alt)] = variant

        start_pos = min(v[1] for v in group)
        end_pos = max(v[1] for v in group)
        query_chrom = chrom if chrom.startswith("chr") else f"chr{chrom}"

        records = self._fetch_records(
            chrom, query_chrom, start_pos - 1, end_pos, is_genomes=is_genomes
        )
        if records is None:
            return False, results

        for record_line in records:
            parsed = self._parse_gnomad_record_populations(record_line)
            if parsed is None:
                continue
            for pos, ref, alt, af_map in parsed:
                lookup_key = (pos, ref, alt)
                if lookup_key in wanted:
                    results[wanted[lookup_key]] = af_map
                    self._network_fetches += 1

        return True, results

    def close(self) -> None:
        """Release resources."""
        for handle in self._tabix_handles.values():
            with contextlib.suppress(Exception):
                handle.close()
        self._tabix_handles.clear()

        for handle in self._genomes_tabix_handles.values():
            with contextlib.suppress(Exception):
                handle.close()
        self._genomes_tabix_handles.clear()

        self._cache.close()

    @property
    def _population_source_id(self) -> str:
        """Cache id for per-population maps, versioned by the fields they hold."""
        return f"{self._source_id}|{_POPULATION_CACHE_VERSION}"

    @property
    def frequency_lookup_failures(self) -> int:
        """Variants whose global-frequency lookup failed in this run.

        Counts :meth:`lookup_batch_resolutions` only. When the annotation
        engine takes the global frequency from the population lookup, its
        failures are in :attr:`population_lookup_failures`.
        """
        return self._frequency_lookup_failures

    @property
    def population_lookup_failures(self) -> int:
        """Variants whose population-map lookup failed in this run."""
        return self._population_lookup_failures

    @property
    def network_fetches(self) -> int:
        """Count of variants fetched from the remote server."""
        return self._network_fetches

    @property
    def cache_hits(self) -> int:
        """Count of global-frequency cache hits.

        Counts hits in :meth:`lookup_batch_resolutions` and
        :meth:`lookup_batch_cached_resolutions`; population-map cache hits
        are not included.
        """
        return self._cache_hits

    # ------------------------------------------------------------------
    # Batching and grouping
    # ------------------------------------------------------------------

    def _query_remote_batched(
        self, variants: list[_VariantKey]
    ) -> tuple[dict[_VariantKey, float], list[_VariantKey], list[_VariantKey]]:
        """Group variants by chromosome, batch by window, query remote.

        Returns (results, confirmed_absent, failed). confirmed_absent lists the
        variants a successful range query did not find, so the caller can record
        them as cache hits rather than re-querying every run. failed lists the
        variants of a group whose fetch failed, including those whose genomes
        fallback failed, so a transient failure is never mistaken for an
        absence.
        """
        results: dict[_VariantKey, float] = {}
        confirmed_absent: list[_VariantKey] = []
        failed: list[_VariantKey] = []
        for chrom, group in self._iter_groups(variants):
            fetch_ok, group_results = self._query_range(chrom, group)
            results.update(group_results)
            if not fetch_ok:
                failed.extend(group)
                continue
            absent = [v for v in group if v not in group_results]
            if self._genomes_url_template is None or not absent:
                confirmed_absent.extend(absent)
                continue
            g_fetch_ok, g_results = self._query_range(chrom, absent, is_genomes=True)
            results.update(g_results)
            unfound = [v for v in absent if v not in g_results]
            if g_fetch_ok:
                confirmed_absent.extend(unfound)
            else:
                failed.extend(unfound)
        return results, confirmed_absent, failed

    def _iter_groups(
        self, variants: list[_VariantKey]
    ) -> Iterator[tuple[str, list[_VariantKey]]]:
        """Yield (chrom, group) for variants grouped by chromosome and window."""
        by_chrom: dict[str, list[_VariantKey]] = defaultdict(list)
        for variant in variants:
            by_chrom[variant[0]].append(variant)

        window = self._config.batch_window_bp
        for chrom, chrom_variants in by_chrom.items():
            sorted_vars = sorted(chrom_variants, key=lambda v: v[1])
            for group in self._group_by_window(sorted_vars, window):
                yield chrom, group

    @staticmethod
    def _group_by_window(
        sorted_variants: list[_VariantKey],
        window: int,
    ) -> list[list[_VariantKey]]:
        """Split sorted variants into groups within `window` bp."""
        if not sorted_variants:
            return []

        groups: list[list[_VariantKey]] = []
        current_group: list[_VariantKey] = [sorted_variants[0]]

        for variant in sorted_variants[1:]:
            if variant[1] - current_group[0][1] <= window:
                current_group.append(variant)
            else:
                groups.append(current_group)
                current_group = [variant]

        groups.append(current_group)
        return groups

    # ------------------------------------------------------------------
    # Range query with retry
    # ------------------------------------------------------------------

    def _query_range(
        self,
        chrom: str,
        group: list[_VariantKey],
        is_genomes: bool = False,
    ) -> tuple[bool, dict[_VariantKey, float]]:
        """Query a range from the remote gnomAD VCF.

        Returns a (fetch_ok, results) pair. fetch_ok is True when the remote
        range query completed (including a successful query that found nothing),
        and False when the fetch exhausted its retries or degraded. The caller
        must not record absences from a failed fetch, since an empty result then
        means "query failed", not "confirmed absent".
        """
        results: dict[_VariantKey, float] = {}

        wanted: dict[tuple[int, str, str], _VariantKey] = {}
        for variant in group:
            _, pos, ref, alt = variant
            wanted[(pos, ref, alt)] = variant

        start_pos = min(v[1] for v in group)
        end_pos = max(v[1] for v in group)

        # gnomAD VCFs use "chr" prefix for GRCh38
        query_chrom = chrom if chrom.startswith("chr") else f"chr{chrom}"

        records = self._fetch_records(
            chrom, query_chrom, start_pos - 1, end_pos, is_genomes=is_genomes
        )
        if records is None:
            return False, results

        for record_line in records:
            parsed = self._parse_gnomad_record(record_line)
            if parsed is None:
                continue

            for pos, ref, alt, af in parsed:
                lookup_key = (pos, ref, alt)
                if lookup_key in wanted:
                    original_variant = wanted[lookup_key]
                    results[original_variant] = af
                    self._network_fetches += 1

        return True, results

    def _fetch_records(
        self,
        chrom: str,
        query_chrom: str,
        start: int,
        end: int,
        is_genomes: bool = False,
    ) -> list[str] | None:
        """Fetch records with retries, exponential backoff, and circuit breaker.

        Returns list of record lines on success, None on exhausted retries.
        Records breaker success on first successful fetch.
        Uses a thread-based timeout to prevent indefinite hangs on stalled
        S3 connections (pysam/htslib has no built-in timeout).
        """
        max_retries = self._config.max_retries
        timeout = self._config.read_timeout
        backoff = 1.0

        for attempt in range(max_retries + 1):
            try:
                tabix = self._get_tabix_for_chrom(chrom, is_genomes=is_genomes)
            except concurrent.futures.TimeoutError:
                tier = "genomes" if is_genomes else "exomes"
                logger.warning(
                    "Remote gnomAD %s open timed out after %.0fs for %s "
                    "(attempt %d/%d)",
                    tier,
                    self._config.connect_timeout,
                    chrom,
                    attempt + 1,
                    max_retries + 1,
                )
                if attempt == max_retries:
                    self._breaker.record_failure()
                    return None
                time.sleep(backoff)
                backoff *= 2.0
                continue
            except (OSError, ValueError, pysam.utils.SamtoolsError) as exc:
                if attempt == max_retries:
                    self._breaker.record_failure()
                    logger.warning(
                        "Remote gnomAD open exhausted retries for %s: %s",
                        chrom,
                        exc,
                    )
                    return None
                logger.debug(
                    "Remote gnomAD open attempt %d failed, retrying in %.1fs: %s",
                    attempt + 1,
                    backoff,
                    exc,
                )
                time.sleep(backoff)
                backoff *= 2.0
                self._reset_chrom_connection(chrom, is_genomes=is_genomes)
                continue

            try:
                pool = concurrent.futures.ThreadPoolExecutor(max_workers=1)
                try:

                    def _do_fetch(
                        _t: pysam.TabixFile = tabix,
                        _c: str = query_chrom,
                        _s: int = start,
                        _e: int = end,
                    ) -> list[str]:
                        return list(_t.fetch(_c, _s, _e))

                    future = pool.submit(_do_fetch)
                    records = future.result(timeout=timeout)
                finally:
                    pool.shutdown(wait=False, cancel_futures=True)

                self._breaker.record_success()
                return records
            except concurrent.futures.TimeoutError:
                tier = "genomes" if is_genomes else "exomes"
                logger.warning(
                    "Remote gnomAD %s query timed out after %.0fs for %s:%d-%d "
                    "(attempt %d/%d)",
                    tier,
                    timeout,
                    chrom,
                    start,
                    end,
                    attempt + 1,
                    max_retries + 1,
                )
                self._detach_chrom_connection(chrom, is_genomes=is_genomes)
                future.add_done_callback(
                    functools.partial(_close_orphaned_tabix, handle=tabix)
                )
                if attempt == max_retries:
                    self._breaker.record_failure()
                    return None
                time.sleep(backoff)
                backoff *= 2.0
            except (OSError, ValueError, pysam.utils.SamtoolsError) as exc:
                if attempt == max_retries:
                    self._breaker.record_failure()
                    logger.warning(
                        "Remote gnomAD query exhausted retries for %s:%d-%d: %s",
                        chrom,
                        start,
                        end,
                        exc,
                    )
                    return None

                logger.debug(
                    "Remote gnomAD query attempt %d failed, retrying in %.1fs: %s",
                    attempt + 1,
                    backoff,
                    exc,
                )
                time.sleep(backoff)
                backoff *= 2.0
                self._reset_chrom_connection(chrom, is_genomes=is_genomes)
            except Exception as exc:
                if attempt == max_retries:
                    self._breaker.record_failure()
                    logger.warning(
                        "Remote gnomAD query failed (non-standard error) for "
                        "%s:%d-%d: %s",
                        chrom,
                        start,
                        end,
                        exc,
                    )
                    return None

                logger.debug(
                    "Remote gnomAD query attempt %d hit a non-standard error, "
                    "retrying in %.1fs: %s",
                    attempt + 1,
                    backoff,
                    exc,
                )
                time.sleep(backoff)
                backoff *= 2.0
                self._reset_chrom_connection(chrom, is_genomes=is_genomes)

        return None  # unreachable, satisfies type checker

    # ------------------------------------------------------------------
    # Parsing and connection management
    # ------------------------------------------------------------------

    @staticmethod
    def _parse_gnomad_record(
        record_line: str,
    ) -> list[tuple[int, str, str, float]] | None:
        """Parse a gnomAD VCF record into list of (pos, ref, alt, af).

        Handles multi-allelic records by splitting ALT and AF fields
        and returning one entry per alternate allele.
        """
        fields = record_line.split("\t")
        if len(fields) < 8:
            return None

        try:
            pos = int(fields[1])
        except ValueError:
            return None

        ref = fields[3]
        alts = fields[4].split(",")
        info_field = fields[7]

        af_str = _extract_info_field(info_field, "AF")
        if af_str is None:
            return None

        af_values = af_str.split(",")
        entries: list[tuple[int, str, str, float]] = []

        for i, alt in enumerate(alts):
            if i >= len(af_values):
                break
            try:
                af = float(af_values[i])
                entries.append((pos, ref, alt, af))
            except ValueError:
                continue

        return entries or None

    @staticmethod
    def _parse_gnomad_record_populations(
        record_line: str,
    ) -> list[tuple[int, str, str, dict[str, float]]] | None:
        """Parse a gnomAD VCF record into (pos, ref, alt, per-population AF map).

        Returns one entry per alternate allele. The map holds the global "AF"
        plus each "AF_<pop>" subfield present for that allele and, when present,
        the "nhomalt" homozygote count (carried as a float, read back as an int
        for BS2). Missing or malformed subfields are omitted rather than
        defaulted, so a caller can tell absent from zero. Multi-allelic records
        split every field on comma and index by ALT position, matching the
        global-AF parser.
        """
        fields = record_line.split("\t")
        if len(fields) < 8:
            return None

        try:
            pos = int(fields[1])
        except ValueError:
            return None

        ref = fields[3]
        alts = fields[4].split(",")
        info_field = fields[7]

        per_key_values: dict[str, list[str]] = {}
        for key in (*_POP_AF_KEYS, _HOM_COUNT_KEY):
            raw = _extract_info_field(info_field, key)
            if raw is not None:
                per_key_values[key] = raw.split(",")

        if "AF" not in per_key_values:
            return None

        entries: list[tuple[int, str, str, dict[str, float]]] = []
        for i, alt in enumerate(alts):
            af_map: dict[str, float] = {}
            for key, values in per_key_values.items():
                if i >= len(values):
                    continue
                token = values[i]
                if token in (".", ""):
                    continue
                try:
                    af_map[key] = float(token)
                except ValueError:
                    continue
            if "AF" in af_map:
                entries.append((pos, ref, alt, af_map))

        if len(alts) == 1 and entries:
            spliceai = _parse_float(_extract_info_field(info_field, SPLICEAI_KEY))
            if spliceai is not None:
                entries[0][3][SPLICEAI_KEY] = spliceai

        return entries or None

    def _get_tabix_for_chrom(
        self, chrom: str, is_genomes: bool = False
    ) -> pysam.TabixFile:
        """Get or open the tabix handle for a chromosome.

        gnomAD distributes per-chromosome VCFs. The URL template uses
        a {chrom} placeholder that gets formatted per chromosome.
        """
        handles = self._genomes_tabix_handles if is_genomes else self._tabix_handles
        url_template = self._genomes_url_template if is_genomes else self._url_template
        if url_template is None:
            raise ValueError(
                f"No genomes URL template configured for chromosome {chrom}"
            )

        if chrom in handles:
            return handles[chrom]

        url = url_template.format(chrom=chrom)
        tier = "genomes" if is_genomes else "exomes"
        logger.info("Opening remote gnomAD %s tabix for %s: %s", tier, chrom, url)

        # pysam.TabixFile opens the remote index over HTTP with no connect
        # timeout (htslib has none), so a stalled S3 connection would block the
        # whole run forever. Bound the open with the configured connect timeout;
        # a timeout raises TimeoutError into the caller's retry/degrade path.
        #
        # The open runs in a C call that cannot be cancelled, so on timeout the
        # worker thread stays alive until htslib finally returns or errors. A
        # done-callback closes any handle that arrives after we have given up,
        # so the connection is reclaimed when the stalled open eventually
        # completes rather than leaking for the life of the process. The pool is
        # shut down without waiting so the caller is not blocked by the stall.
        pool = concurrent.futures.ThreadPoolExecutor(max_workers=1)
        future = pool.submit(pysam.TabixFile, url)
        try:
            handle: pysam.TabixFile = future.result(
                timeout=self._config.connect_timeout
            )
        except BaseException:
            future.add_done_callback(_close_late_tabix_handle)
            raise
        finally:
            pool.shutdown(wait=False, cancel_futures=True)

        handles[chrom] = handle
        return handle

    def _detach_chrom_connection(
        self, chrom: str, is_genomes: bool = False
    ) -> pysam.TabixFile | None:
        """Detach and return the active tabix handle without closing it.

        Used when a query times out while a background worker thread may still
        be actively executing inside C-level htslib/libcurl routines. Closing
        the handle immediately causes a use-after-free and SIGSEGV. Instead,
        the handle is removed from the active connection pool, and safe closing
        is deferred until the worker thread exits.
        """
        handles = self._genomes_tabix_handles if is_genomes else self._tabix_handles
        return handles.pop(chrom, None)

    def _reset_chrom_connection(self, chrom: str, is_genomes: bool = False) -> None:
        """Close and discard the tabix handle for a chromosome."""
        handles = self._genomes_tabix_handles if is_genomes else self._tabix_handles
        handle = handles.pop(chrom, None)
        if handle is not None:
            with contextlib.suppress(Exception):
                handle.close()


def _close_orphaned_tabix(
    _future: concurrent.futures.Future[list[str]],
    handle: pysam.TabixFile,
) -> None:
    """Close a TabixFile once an orphaned worker thread has exited."""
    with contextlib.suppress(Exception):
        handle.close()


def _close_late_tabix_handle(
    future: concurrent.futures.Future[pysam.TabixFile],
) -> None:
    """Close a TabixFile handle that opened after its wait timed out.

    When a remote index open exceeds the connect timeout, the caller abandons
    the wait but the htslib open cannot be cancelled and keeps running. This
    callback runs when that open finally resolves: it closes a successfully
    opened handle so the connection is released, and swallows the stored error
    of a failed open. Without it, every stalled open leaks an open connection
    for the life of the process.
    """
    if future.cancelled():
        return
    exc = future.exception()
    if exc is not None:
        return
    handle = future.result()
    with contextlib.suppress(Exception):
        handle.close()


def _release_has_mitochondrial_file(url_template: str) -> bool:
    """False when the preset behind ``url_template`` has no chrM file.

    A raw URL that matches no preset is assumed to have one, so its
    mitochondrial variants are queried as before.
    """
    preset = get_preset(preset_name_for_url(url_template))
    return preset is None or preset.has_mitochondrial_file


def _parse_float(raw: str | None) -> float | None:
    """Parse one INFO value as a finite float, or return None.

    Missing, malformed and non-finite values (``nan``, ``inf``) all return
    None, because float() accepts those spellings and a NaN would pass any
    later range check.
    """
    if raw is None or raw in (".", ""):
        return None
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _extract_info_field(info: str, key: str) -> str | None:
    """Extract a key's value from the VCF INFO column."""
    prefix = f"{key}="
    return next(
        (e[len(prefix) :] for e in info.split(";") if e.startswith(prefix)),
        None,
    )
