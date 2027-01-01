"""One remote gnomAD range fetch serves the global and per-population lookups.

The per-population map carries the global AF of the same gnomAD record, with
the same genomes fallback, so the annotation engine takes the global frequency
and its lookup state from it instead of fetching every range a second time.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from vartriage.annotation.engine import AnnotationEngine
from vartriage.models.config import AnnotationConfig
from vartriage.models.resolution import Resolution, ResolutionState
from vartriage.models.variant import Variant
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.gnomad import RemoteTabixGnomAD

_EXOMES_RECORD = "chr1\t100\t.\tA\tG\t.\tPASS\tAF=0.01;AF_afr=0.03;nhomalt=2"


class _FetchLog:
    """Stand-in for remote range reads that records every call."""

    def __init__(self, *, fail: bool = False) -> None:
        self.calls: list[tuple[str, bool]] = []
        self._fail = fail

    def __call__(
        self,
        chrom: str,
        query_chrom: str,
        start: int,
        end: int,
        is_genomes: bool = False,
    ) -> list[str] | None:
        self.calls.append(("genomes" if is_genomes else "exomes", is_genomes))
        if self._fail:
            return None
        return [] if is_genomes else [_EXOMES_RECORD]


def _variant(pos: int, alt: str = "G") -> Variant:
    return Variant("chr1", pos, None, "A", alt, None, "PASS", {})


def _annotate(
    tmp_path: Path,
    fetch: _FetchLog,
    variants: list[Variant],
    cached_global: list[tuple[str, int, str, str, float]] | None = None,
):
    gtf = tmp_path / "genes.gtf"
    gtf.write_text("")
    backend = RemoteTabixGnomAD(
        RemoteTabixConfig(
            gnomad_remote_url="gnomad-v4-grch38",
            cache_path=tmp_path / "cache.db",
            cache_ttl_days=-1,
            deferred_retry_passes=0,
        )
    )
    if cached_global:
        backend._cache.put_batch(backend._source_id, cached_global)
    engine = AnnotationEngine(AnnotationConfig(gene_annotation_path=gtf))
    engine.set_frequency_db(backend)
    with patch.object(RemoteTabixGnomAD, "_fetch_records", fetch):
        annotated = list(engine.annotate(iter(variants)))
    backend.close()
    return annotated


def test_each_range_is_fetched_once_for_both_lookups(tmp_path: Path) -> None:
    fetch = _FetchLog()

    found, absent = _annotate(tmp_path, fetch, [_variant(100), _variant(150, "T")])

    # One exomes read for the window, one genomes read for the variant exomes
    # lacks. Separate global and population lookups would make four.
    assert fetch.calls == [("exomes", False), ("genomes", True)], (
        f"expected one exomes and one genomes read, got {fetch.calls}"
    )
    assert found.allele_frequency == 0.01
    assert found.frequency_state is ResolutionState.FOUND
    assert found.population_frequencies is not None
    assert found.population_frequencies.afr == 0.03
    assert absent.allele_frequency is None
    assert absent.frequency_state is ResolutionState.CONFIRMED_ABSENT
    assert absent.population_frequency_state is ResolutionState.CONFIRMED_ABSENT


def test_a_failed_range_marks_both_lookups_failed(tmp_path: Path) -> None:
    fetch = _FetchLog(fail=True)

    (variant,) = _annotate(tmp_path, fetch, [_variant(100)])

    assert fetch.calls == [("exomes", False)], "a failed range is read once per pass"
    assert variant.allele_frequency is None
    assert variant.frequency_state is ResolutionState.LOOKUP_FAILED, (
        "a failed fetch must not read as absent from gnomAD"
    )
    assert variant.population_frequency_state is ResolutionState.LOOKUP_FAILED


def test_the_separate_global_lookup_is_not_called(tmp_path: Path) -> None:
    fetch = _FetchLog()

    def refuse(*_args: object, **_kwargs: object) -> None:
        pytest.fail("the global lookup re-fetches ranges the population lookup read")

    with patch.object(RemoteTabixGnomAD, "lookup_batch_resolutions", refuse):
        (variant,) = _annotate(tmp_path, fetch, [_variant(100)])

    assert variant.allele_frequency == 0.01


def test_a_failed_range_keeps_a_cached_global_frequency(tmp_path: Path) -> None:
    fetch = _FetchLog(fail=True)

    (variant,) = _annotate(
        tmp_path, fetch, [_variant(100)], cached_global=[("chr1", 100, "A", "G", 0.02)]
    )

    assert fetch.calls == [("exomes", False)], "the cache fallback must not re-fetch"
    assert variant.allele_frequency == 0.02, "the cached global AF must survive"
    assert variant.frequency_state is ResolutionState.FOUND
    assert variant.population_frequency_state is ResolutionState.LOOKUP_FAILED


class _ResolutionsOnlyBackend:
    """Backend with population resolutions but no lookup_batch_populations."""

    def load(self, reference_path: Path) -> None:
        return None

    def lookup_batch(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[float | None]:
        return [0.04 for _ in variants]

    def lookup_batch_resolutions(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[Resolution[float]]:
        return [Resolution.found(0.04) for _ in variants]

    def lookup_batch_population_resolutions(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[Resolution[dict[str, float]]]:
        return [Resolution.found({"AF": 0.5}) for _ in variants]


def test_a_backend_without_population_maps_keeps_the_global_lookup(
    tmp_path: Path,
) -> None:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text("")
    engine = AnnotationEngine(AnnotationConfig(gene_annotation_path=gtf))
    engine.set_frequency_db(_ResolutionsOnlyBackend())  # type: ignore[arg-type]

    (variant,) = list(engine.annotate(iter([_variant(100)])))

    assert variant.allele_frequency == 0.04, (
        "without lookup_batch_populations the global lookup must supply the AF"
    )
    assert variant.frequency_state is ResolutionState.FOUND
