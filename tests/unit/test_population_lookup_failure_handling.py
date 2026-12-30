"""A failed gnomAD population lookup reaches the classifier as missing data."""

from __future__ import annotations

import importlib.util
import logging
import sys
from pathlib import Path

import pytest

from vartriage.annotation.engine import AnnotationEngine
from vartriage.classification.acmg import ACMGClassifier
from vartriage.models.config import AnnotationConfig
from vartriage.models.resolution import Resolution, ResolutionState
from vartriage.models.variant import (
    AnnotatedVariant,
    EvidenceTag,
    FunctionalConsequence,
    PopulationFrequencies,
    ScoredVariant,
    Variant,
)

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "run_benchmark.py"
_SPEC = importlib.util.spec_from_file_location("run_benchmark_t25", _SCRIPT)
assert _SPEC is not None and _SPEC.loader is not None
runner = importlib.util.module_from_spec(_SPEC)
sys.modules[_SPEC.name] = runner
_SPEC.loader.exec_module(runner)


class _FailingPopulationDB:
    """Global AF found; the population lookup failed."""

    def load(self, reference_path):
        pass

    def lookup_batch(self, variants):
        return [0.0001 for _ in variants]

    def lookup_batch_populations(self, variants):
        return [None for _ in variants]

    def lookup_batch_population_resolutions(self, variants):
        return [Resolution.lookup_failed("timed out") for _ in variants]


@pytest.fixture
def gene_annotation(tmp_path: Path) -> Path:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text("")
    return gtf


def _variant(chrom: str = "chr1") -> Variant:
    return Variant(chrom, 100, None, "A", "G", None, "PASS", {})


def test_failed_population_lookup_is_recorded_on_the_variant(
    gene_annotation: Path, caplog: pytest.LogCaptureFixture
) -> None:
    engine = AnnotationEngine(AnnotationConfig(gene_annotation_path=gene_annotation))
    engine.set_frequency_db(_FailingPopulationDB())

    with caplog.at_level(logging.WARNING, logger="vartriage.annotation.engine"):
        annotated = list(engine.annotate(iter([_variant(), _variant()])))

    assert all(
        a.population_frequency_state is ResolutionState.LOOKUP_FAILED for a in annotated
    )
    assert [w.source for w in engine.warnings].count("gnomAD_populations") == 2
    assert "2 variants have no gnomAD population frequencies" in caplog.text


def _scored(population_state: ResolutionState | None) -> ScoredVariant:
    annotated = AnnotatedVariant(
        variant=_variant(),
        consequence=FunctionalConsequence.MISSENSE,
        # Below the PM2 cutoff of 0.0001, which is exclusive.
        allele_frequency=0.00001,
        frequency_state=ResolutionState.FOUND,
        population_frequency_state=population_state,
    )
    return ScoredVariant(annotated=annotated)


def _classify(variant: ScoredVariant):
    return next(iter(ACMGClassifier().classify(iter([variant]))))


def test_pm2_is_withheld_when_the_population_lookup_failed() -> None:
    result = _classify(_scored(ResolutionState.LOOKUP_FAILED))

    assert EvidenceTag.PM2 not in result.evidence_tags, (
        "a rare global AF cannot show rarity in every population"
    )
    assert "gnomAD_populations" in result.missing_data_sources


def test_pm2_still_uses_the_global_frequency_without_a_population_backend() -> None:
    result = _classify(_scored(None))

    assert EvidenceTag.PM2 in result.evidence_tags


def test_ba1_still_fires_on_the_global_frequency_when_populations_failed() -> None:
    annotated = AnnotatedVariant(
        variant=_variant(),
        consequence=FunctionalConsequence.MISSENSE,
        allele_frequency=0.2,
        frequency_state=ResolutionState.FOUND,
        population_frequency_state=ResolutionState.LOOKUP_FAILED,
    )

    result = _classify(ScoredVariant(annotated=annotated))

    assert EvidenceTag.BA1 in result.evidence_tags


def test_found_population_map_keeps_the_existing_pm2_rule() -> None:
    annotated = AnnotatedVariant(
        variant=_variant(),
        consequence=FunctionalConsequence.MISSENSE,
        allele_frequency=0.0001,
        frequency_state=ResolutionState.FOUND,
        population_frequencies=PopulationFrequencies(global_af=0.0001, afr=0.03),
        population_frequency_state=ResolutionState.FOUND,
    )

    result = _classify(ScoredVariant(annotated=annotated))

    assert EvidenceTag.PM2 not in result.evidence_tags, "common in one population"


def test_pm2_records_both_sources_when_both_lookups_failed() -> None:
    annotated = AnnotatedVariant(
        variant=_variant(),
        consequence=FunctionalConsequence.MISSENSE,
        frequency_state=ResolutionState.LOOKUP_FAILED,
        population_frequency_state=ResolutionState.LOOKUP_FAILED,
    )

    result = _classify(ScoredVariant(annotated=annotated))

    assert {"gnomAD", "gnomAD_populations"} <= result.missing_data_sources


def _classified(chrom: str, state: ResolutionState | None):
    from vartriage.models.variant import ClassifiedVariant

    annotated = AnnotatedVariant(
        variant=_variant(chrom),
        consequence=FunctionalConsequence.MISSENSE,
        frequency_state=ResolutionState.FOUND,
        population_frequency_state=state,
    )
    return ClassifiedVariant(scored=ScoredVariant(annotated=annotated))


def test_runner_counts_failed_lookups_from_its_own_results() -> None:
    items = [
        _classified("chr1", ResolutionState.FOUND),
        _classified("chr2", ResolutionState.LOOKUP_FAILED),
        _classified("chr3", ResolutionState.CONFIRMED_ABSENT),
        _classified("chrM", ResolutionState.LOOKUP_FAILED),
    ]
    counter = runner.LookupFailureCounter()

    passed = list(counter.watch(iter(items)))

    assert passed == items, "the stream passes through unchanged"
    assert counter.count == 1, "chrM has no gnomAD v4 file and is not counted"
