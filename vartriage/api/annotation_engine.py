"""API-based annotation engine composing VEP and ClinVar into AnnotatedVariants.

Same interface as the local AnnotationEngine: accepts an iterator of
raw Variants and yields AnnotatedVariants enriched with consequence,
gene name, allele frequency, and ClinVar assertions. All data comes
from remote APIs rather than local files.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from itertools import islice
from typing import TYPE_CHECKING

from vartriage.api._cache import ResponseCache
from vartriage.api._circuit_breaker import CircuitBreaker
from vartriage.api._rate_limiter import RateLimiter
from vartriage.api.clinvar_client import ClinVarClient
from vartriage.api.config import APIConfig
from vartriage.api.vep_client import VEPAnnotation, VEPClient
from vartriage.models.resolution import Resolution, ResolutionState
from vartriage.models.variant import (
    AnnotatedVariant,
    ClinVarAssertion,
    ClinVarReviewStatus,
    FunctionalConsequence,
    Variant,
)
from vartriage.models.warnings import MissingDataWarning

if TYPE_CHECKING:
    from vartriage.protocols import ClinVarDatabase, FrequencyDatabase

logger = logging.getLogger(__name__)


class APIAnnotationEngine:
    """Annotates variants via Ensembl VEP and ClinVar E-utilities.

    Processes variants in batches sized for VEP (default 200). Within
    each batch, VEP provides consequence + gene + frequency, while
    ClinVar provides clinical significance. In hybrid mode
    (``APIConfig.local_gnomad_path`` or ``local_clinvar_path`` set), the
    local files are read first and the APIs fill the gaps.

    Parameters
    ----------
    config
        API configuration with rate limits, timeouts, and build info.
    """

    def __init__(self, config: APIConfig) -> None:
        self._config = config
        self._batch_size = config.vep_batch_size
        self._warnings: list[MissingDataWarning] = []

        # Hybrid mode: local reference files read before the APIs. They load
        # before any cache or HTTP client exists, so a file that fails to
        # parse leaves nothing open. The deferred import keeps the local
        # backends out of a plain API run.
        self._local_frequency_db: FrequencyDatabase | None = None
        self._local_clinvar_db: ClinVarDatabase | None = None
        if (
            config.local_gnomad_path is not None
            or config.local_clinvar_path is not None
        ):
            from vartriage.annotation.engine import (
                build_clinvar_db,
                build_frequency_db,
            )

            if config.local_gnomad_path is not None:
                self._local_frequency_db = build_frequency_db(config.local_gnomad_path)
            self._local_clinvar_db = build_clinvar_db(config.local_clinvar_path)

        # Shared cache and per-service resilience components
        self._cache = ResponseCache(
            db_path=config.cache_path,
            default_ttl_days=config.cache_ttl_days,
        )

        vep_limiter = RateLimiter(
            tokens_per_second=config.vep_rate_limit,
            daily_limit=config.vep_daily_limit,
            service_name="vep",
        )
        vep_breaker = CircuitBreaker(service_name="vep")

        clinvar_rate = config.effective_clinvar_rate_limit
        if clinvar_rate < config.clinvar_rate_limit:
            logger.info(
                "No NCBI API key: ClinVar requests capped at %.0f per second",
                clinvar_rate,
            )
        clinvar_limiter = RateLimiter(
            tokens_per_second=clinvar_rate,
            service_name="clinvar",
        )
        clinvar_breaker = CircuitBreaker(service_name="clinvar")

        self._vep = VEPClient(
            rate_limiter=vep_limiter,
            cache=self._cache,
            circuit_breaker=vep_breaker,
            genome_build=config.genome_build,
            batch_size=config.vep_batch_size,
            max_retries=config.max_retries,
            timeout=(config.connect_timeout, config.read_timeout),
            proxy_url=config.proxy_url,
        )

        self._clinvar = ClinVarClient(
            rate_limiter=clinvar_limiter,
            cache=self._cache,
            circuit_breaker=clinvar_breaker,
            ncbi_api_key=config.ncbi_api_key,
            genome_build=config.genome_build,
            max_retries=config.max_retries,
            timeout=(config.connect_timeout, config.read_timeout),
            proxy_url=config.proxy_url,
        )

    @property
    def warnings(self) -> list[MissingDataWarning]:
        """Accumulated missing-data warnings for the limitations section."""
        return self._warnings

    def annotate(self, variants: Iterator[Variant]) -> Iterator[AnnotatedVariant]:
        """Annotate variants via VEP + ClinVar API calls.

        Consumes the input iterator in batches, queries VEP for
        consequence/frequency and ClinVar for significance, then
        yields composed AnnotatedVariant records.

        Parameters
        ----------
        variants
            Input stream of raw variants from VCF parsing.

        Yields
        ------
        AnnotatedVariant
            Variants enriched with consequence, gene name, frequency,
            and ClinVar assertion from remote APIs.
        """
        while True:
            batch = list(islice(variants, self._batch_size))
            if not batch:
                break
            yield from self._annotate_batch(batch)

    def _annotate_batch(self, batch: list[Variant]) -> list[AnnotatedVariant]:
        """Process a single batch through VEP + ClinVar.

        In hybrid mode the local gnomAD and ClinVar files are read first. A
        local gnomAD record wins over the VEP frequency, and the ClinVar API
        is asked only about variants the local ClinVar file does not list.
        """
        keys = [(v.chrom, v.pos, v.ref, v.alt) for v in batch]

        # VEP: consequence + gene + frequency (+ optional CADD)
        vep_results = self._vep.annotate_batch(keys)

        local_frequencies = self._lookup_local_frequencies(keys)
        clinvar_results, review_statuses = self._lookup_clinvar(keys)

        results: list[AnnotatedVariant] = []
        for i, variant in enumerate(batch):
            vep_ann: VEPAnnotation | None = (
                vep_results[i] if i < len(vep_results) else None
            )
            clinvar_assertion = clinvar_results[i]

            consequence = FunctionalConsequence.INTERGENIC
            gene_name: str | None = None
            vep_frequency: float | None = None
            if vep_ann is not None:
                consequence = vep_ann.consequence
                gene_name = vep_ann.gene_name
                vep_frequency = vep_ann.allele_frequency

            allele_frequency, freq_state = _merge_frequency(
                local_frequencies[i] if local_frequencies is not None else None,
                vep_frequency,
            )
            clinvar_unknown = clinvar_assertion is None
            self._record_missing_data(
                variant,
                vep_responded=vep_ann is not None,
                freq_state=freq_state,
                clinvar_unknown=clinvar_unknown,
            )

            results.append(
                AnnotatedVariant(
                    variant=variant,
                    consequence=consequence,
                    allele_frequency=allele_frequency,
                    clinvar_assertion=clinvar_assertion,
                    clinvar_review_status=review_statuses[i],
                    frequency_unknown=freq_state is ResolutionState.CONFIRMED_ABSENT,
                    clinvar_unknown=clinvar_unknown,
                    gene_name=gene_name,
                    frequency_state=freq_state,
                )
            )

        return results

    def _lookup_local_frequencies(
        self, keys: list[tuple[str, int, str, str]]
    ) -> list[Resolution[float]] | None:
        """Local gnomAD lookups in hybrid mode, or None without a local file."""
        db = self._local_frequency_db
        if db is None:
            return None
        if hasattr(db, "lookup_batch_resolutions"):
            return list(db.lookup_batch_resolutions(keys))
        # A backend without resolution states cannot confirm absence.
        return [
            Resolution.found(value)
            if value is not None
            else Resolution.lookup_failed("no record in local gnomAD")
            for value in db.lookup_batch(keys)
        ]

    def _lookup_clinvar(
        self, keys: list[tuple[str, int, str, str]]
    ) -> tuple[list[ClinVarAssertion | None], list[ClinVarReviewStatus | None]]:
        """ClinVar assertions and review statuses, local file first in hybrid mode.

        Review status comes only from a local file with a review_status
        column; the ClinVar API client returns assertions alone.
        """
        assertions: list[ClinVarAssertion | None] = [None] * len(keys)
        reviews: list[ClinVarReviewStatus | None] = [None] * len(keys)
        local_db = self._local_clinvar_db
        if local_db is not None:
            assertions = list(local_db.lookup_batch(keys))
            if hasattr(local_db, "lookup_batch_review_status"):
                reviews = list(local_db.lookup_batch_review_status(keys))

        missing = [i for i, assertion in enumerate(assertions) if assertion is None]
        if missing:
            remote = self._clinvar.lookup_batch([keys[i] for i in missing])
            for slot, i in enumerate(missing):
                assertions[i] = remote[slot] if slot < len(remote) else None
        return assertions, reviews

    def _record_missing_data(
        self,
        variant: Variant,
        *,
        vep_responded: bool,
        freq_state: ResolutionState,
        clinvar_unknown: bool,
    ) -> None:
        """Track missing data for the limitations section."""
        sources: list[tuple[str, str]] = []
        if not vep_responded:
            sources.append(("VEP", "api_error"))
        # With VEP down and no local gnomAD, the VEP warning already covers
        # the missing frequency; a local file that also had no answer is a
        # separate failed source.
        is_frequency_source_consulted = (
            vep_responded or self._local_frequency_db is not None
        )
        if (
            freq_state is ResolutionState.LOOKUP_FAILED
            and is_frequency_source_consulted
        ):
            sources.append(("gnomAD", "lookup_failed"))
        if clinvar_unknown:
            sources.append(("ClinVar", "not_found"))
        for source, reason in sources:
            self._warnings.append(
                MissingDataWarning(
                    chrom=variant.chrom,
                    pos=variant.pos,
                    ref=variant.ref,
                    alt=variant.alt,
                    source=source,
                    reason=reason,
                )
            )

    def close(self) -> None:
        """Release HTTP connections and close the cache."""
        self._vep.close()
        self._clinvar.close()
        self._cache.close()


def _merge_frequency(
    local: Resolution[float] | None, vep_frequency: float | None
) -> tuple[float | None, ResolutionState]:
    """Pick the allele frequency from a local gnomAD lookup and VEP.

    A local record wins. Otherwise the VEP frequency is used. A local file
    that confirms the variant is absent, with no VEP frequency either, gives
    CONFIRMED_ABSENT, as a local-mode run would. Without a local answer, a
    missing VEP frequency is LOOKUP_FAILED: VEP's gnomAD coverage is not
    exhaustive, so its silence is not evidence of absence and PM2 must not
    be assigned from it.
    """
    if local is not None and local.state is ResolutionState.FOUND:
        return local.value, ResolutionState.FOUND
    if vep_frequency is not None:
        return vep_frequency, ResolutionState.FOUND
    if local is not None and local.state is ResolutionState.CONFIRMED_ABSENT:
        return None, ResolutionState.CONFIRMED_ABSENT
    return None, ResolutionState.LOOKUP_FAILED
