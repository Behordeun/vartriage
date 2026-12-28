"""The benchmark runner keeps expert-VUS truth out of the binary metrics."""

from __future__ import annotations

from pathlib import Path

from vartriage.models.variant import (
    ACMGClassification,
    AnnotatedVariant,
    ClassifiedVariant,
    FunctionalConsequence,
    ScoredVariant,
    Variant,
)
from vartriage.validation.benchmark import BenchmarkRunner

P = ACMGClassification.PATHOGENIC
LP = ACMGClassification.LIKELY_PATHOGENIC
VUS = ACMGClassification.VUS
LB = ACMGClassification.LIKELY_BENIGN


def _classified(
    pos: int,
    tier: ACMGClassification,
    consequence: FunctionalConsequence = FunctionalConsequence.MISSENSE,
) -> ClassifiedVariant:
    annotated = AnnotatedVariant(
        variant=Variant("chr1", pos, None, "A", "G", 99.0, "PASS", {}),
        consequence=consequence,
    )
    return ClassifiedVariant(
        scored=ScoredVariant(annotated=annotated), classification=tier
    )


def _labels(tmp_path: Path, rows: list[tuple[int, str]]) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "truth_labels.tsv"
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("chrom\tpos\tref\talt\tgene\tclinvar_class\tlabel\n")
        for pos, label in rows:
            handle.write(f"chr1\t{pos}\tA\tG\tGENE\tsig\t{label}\n")
    return path


def _two_tier_rows() -> list[tuple[int, str]]:
    return [(10, "positive"), (20, "positive"), (30, "negative")]


def _two_tier_calls() -> list[ClassifiedVariant]:
    return [_classified(10, P), _classified(20, VUS), _classified(30, LB)]


def test_adding_vus_truth_leaves_the_binary_metrics_unchanged(tmp_path: Path) -> None:
    two = BenchmarkRunner(_labels(tmp_path / "a", _two_tier_rows())).evaluate(
        iter(_two_tier_calls())
    )
    rows = [*_two_tier_rows(), (40, "vus"), (50, "vus")]
    three = BenchmarkRunner(_labels(tmp_path / "b", rows)).evaluate(
        iter([*_two_tier_calls(), _classified(40, LP), _classified(50, VUS)])
    )

    assert three.counts == two.counts, "expert VUS must not enter TP/FP/TN/FN"
    assert three.ppv == two.ppv
    assert three.sensitivity == two.sensitivity
    assert three.specificity == two.specificity


def test_two_tier_truth_set_reports_no_vus_tier(tmp_path: Path) -> None:
    report = BenchmarkRunner(_labels(tmp_path / "a", _two_tier_rows())).evaluate(
        iter(_two_tier_calls())
    )

    assert report.vus_tier is None
    assert report.by_consequence is None


def test_vus_tier_counts_pathogenic_calls_on_expert_vus(tmp_path: Path) -> None:
    rows = [(10, "positive"), (20, "vus"), (30, "vus"), (40, "vus")]
    report = BenchmarkRunner(_labels(tmp_path, rows)).evaluate(
        iter(
            [
                _classified(10, P),
                _classified(20, LP),
                _classified(30, VUS),
                _classified(40, LB),
            ]
        )
    )

    tier = report.vus_tier
    assert tier is not None
    assert (tier["called_p_lp"], tier["called_vus"], tier["called_b_lb"]) == (1, 1, 1)
    ppv_all = tier["ppv_counting_vus_as_unsupported"]
    assert ppv_all["n"] == 2, "one TP plus one P/LP call on an expert VUS"
    assert ppv_all["value"] == 0.5


def test_vus_tier_reports_three_tier_kappa_of_one_for_full_agreement(
    tmp_path: Path,
) -> None:
    rows = [(10, "positive"), (20, "vus"), (30, "negative")]
    report = BenchmarkRunner(_labels(tmp_path, rows)).evaluate(
        iter([_classified(10, LP), _classified(20, VUS), _classified(30, LB)])
    )

    assert report.vus_tier is not None
    assert report.vus_tier["cohen_kappa_3tier"] == 1.0


def test_stratify_splits_results_by_consequence(tmp_path: Path) -> None:
    rows = [(10, "positive"), (20, "positive"), (30, "negative"), (40, "vus")]
    calls = [
        _classified(10, P, FunctionalConsequence.NONSENSE),
        _classified(20, VUS, FunctionalConsequence.MISSENSE),
        _classified(30, LB, FunctionalConsequence.MISSENSE),
        _classified(40, LP, FunctionalConsequence.MISSENSE),
    ]

    report = BenchmarkRunner(_labels(tmp_path, rows), stratify=True).evaluate(
        iter(calls)
    )

    strata = report.by_consequence
    assert strata is not None
    assert strata["Nonsense"]["sensitivity"]["value"] == 1.0
    missense = strata["Missense"]
    assert missense["sensitivity"]["value"] == 0.0
    assert missense["benign_recall"]["value"] == 1.0
    assert missense["vus_called_p_lp"] == 1
