"""A review_status column in the ClinVar TSV sets PP5 strength end to end."""

from __future__ import annotations

from pathlib import Path

import pytest

from vartriage._internal.cache import try_load_cache, try_write_cache
from vartriage.annotation.clinvar import DictClinVarDatabase, map_review_status
from vartriage.annotation.engine import AnnotationEngine
from vartriage.classification.acmg import ACMGClassifier
from vartriage.models.config import AnnotationConfig
from vartriage.models.variant import (
    ClinVarAssertion,
    ClinVarReviewStatus,
    EvidenceTag,
    ScoredVariant,
    Variant,
)

_GTF = (
    'chr1\ttest\tgene\t1000\t5000\t.\t+\t.\tgene_id "G1"; gene_name "GENE1";\n'
    'chr1\ttest\ttranscript\t1000\t5000\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";\n'
    'chr1\ttest\texon\t2000\t2500\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";\n'
    'chr1\ttest\tCDS\t2000\t2500\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1";\n'
)
_GNOMAD = "chrom\tpos\tref\talt\taf\nchr1\t2100\tA\tT\t0.00001\n"
_HEADER = "chrom\tpos\tref\talt\tclinical_significance"
_WITH_REVIEW = (
    f"{_HEADER}\treview_status\n"
    "chr1\t2100\tA\tT\tPathogenic\treviewed by expert panel\n"
    "chr1\t2200\tA\tT\tPathogenic\tno assertion criteria provided\n"
    "chr1\t2300\tA\tT\tPathogenic\tcriteria provided, single submitter\n"
    "chr1\t2400\tA\tT\tPathogenic\tsome future status\n"
)
_KEYS = [("chr1", pos, "A", "T") for pos in (2100, 2200, 2300, 2400)]


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("reviewed by expert panel", ClinVarReviewStatus.EXPERT_PANEL),
        ("reviewed_by_expert_panel", ClinVarReviewStatus.EXPERT_PANEL),
        ("practice guideline", ClinVarReviewStatus.EXPERT_PANEL),
        (
            "criteria_provided,_multiple_submitters,_no_conflicts",
            ClinVarReviewStatus.MULTIPLE_NO_CONFLICTS,
        ),
        (
            "criteria provided, multiple submitters, no conflicts",
            ClinVarReviewStatus.MULTIPLE_NO_CONFLICTS,
        ),
        ("Criteria provided, single submitter", ClinVarReviewStatus.SINGLE_SUBMITTER),
        (
            "criteria provided, conflicting classifications",
            ClinVarReviewStatus.CONFLICTING,
        ),
        (
            "criteria_provided,_conflicting_interpretations",
            ClinVarReviewStatus.CONFLICTING,
        ),
        ("no assertion criteria provided", ClinVarReviewStatus.NO_CRITERIA),
        ("no classification provided", ClinVarReviewStatus.NO_CRITERIA),
        ("practice_guidelines", ClinVarReviewStatus.EXPERT_PANEL),
        (
            "conflicting_interpretations_of_pathogenicity",
            ClinVarReviewStatus.CONFLICTING,
        ),
        (
            "conflicting_classifications_of_pathogenicity",
            ClinVarReviewStatus.CONFLICTING,
        ),
        ("", None),
        ("some future status", None),
        (None, None),
    ],
)
def test_review_status_strings_map_in_both_clinvar_spellings(
    raw: str | None, expected: ClinVarReviewStatus | None
) -> None:
    assert map_review_status(raw) is expected


def _write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_dict_backend_reads_the_review_status_column(tmp_path: Path) -> None:
    db = DictClinVarDatabase()
    db.load(_write(tmp_path, "clinvar.tsv", _WITH_REVIEW))

    assert db.lookup_batch_review_status(_KEYS) == [
        ClinVarReviewStatus.EXPERT_PANEL,
        ClinVarReviewStatus.NO_CRITERIA,
        ClinVarReviewStatus.SINGLE_SUBMITTER,
        None,
    ]


def test_dict_backend_without_the_column_returns_no_status(tmp_path: Path) -> None:
    db = DictClinVarDatabase()
    db.load(
        _write(tmp_path, "clinvar.tsv", f"{_HEADER}\nchr1\t2100\tA\tT\tPathogenic\n")
    )

    assert db.lookup_batch(_KEYS[:1]) == [ClinVarAssertion.PATHOGENIC]
    assert db.lookup_batch_review_status(_KEYS[:1]) == [None]


def test_dict_backend_finds_the_header_after_comment_lines(tmp_path: Path) -> None:
    db = DictClinVarDatabase()
    db.load(
        _write(tmp_path, "clinvar.tsv", "# exported from ClinVar\n\n" + _WITH_REVIEW)
    )

    assert db.lookup_batch_review_status(_KEYS[:1]) == [
        ClinVarReviewStatus.EXPERT_PANEL
    ]


@pytest.mark.parametrize("backend", ["dict", "polars"])
def test_a_later_duplicate_row_replaces_the_review_status(
    tmp_path: Path, backend: str
) -> None:
    text = (
        f"{_HEADER}\treview_status\n"
        "chr1\t2100\tA\tT\tPathogenic\treviewed by expert panel\n"
        "chr1\t2100\tA\tT\tPathogenic\t\n"
    )
    db: object
    if backend == "polars":
        pytest.importorskip("polars")
        from vartriage.annotation.clinvar_polars import PolarsClinVarDatabase

        db = PolarsClinVarDatabase()
    else:
        db = DictClinVarDatabase()
    db.load(_write(tmp_path, "clinvar.tsv", text))  # type: ignore[attr-defined]

    assert db.lookup_batch_review_status(_KEYS[:1]) == [None], (  # type: ignore[attr-defined]
        "the later row has no review status, so the earlier tier must not remain"
    )


def test_polars_backend_skips_the_cache_when_the_file_changes_during_load(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("polars")
    from vartriage.annotation import clinvar_polars

    path = _write(tmp_path, "clinvar.tsv", _WITH_REVIEW)
    real_read_csv = clinvar_polars.pl.read_csv

    def read_then_append(*args: object, **kwargs: object) -> object:
        frame = real_read_csv(*args, **kwargs)
        with open(path, "a", encoding="utf-8") as fh:
            fh.write("chr1\t2500\tA\tT\tPathogenic\treviewed by expert panel\n")
        return frame

    writes: list[object] = []
    monkeypatch.setattr(clinvar_polars.pl, "read_csv", read_then_append)
    monkeypatch.setattr(
        clinvar_polars, "try_write_cache", lambda *args: writes.append(args)
    )
    clinvar_polars.PolarsClinVarDatabase().load(path)

    assert writes == [], "a file changed during load must not be cached"


def test_polars_backend_reads_the_column_and_caches_it(tmp_path: Path) -> None:
    pytest.importorskip("polars")
    from vartriage.annotation.clinvar_polars import PolarsClinVarDatabase

    path = _write(tmp_path, "clinvar.tsv", _WITH_REVIEW)
    first = PolarsClinVarDatabase()
    first.load(path)
    cached = PolarsClinVarDatabase()
    cached.load(path)

    expected = [
        ClinVarReviewStatus.EXPERT_PANEL,
        ClinVarReviewStatus.NO_CRITERIA,
        ClinVarReviewStatus.SINGLE_SUBMITTER,
        None,
    ]
    assert first.lookup_batch_review_status(_KEYS) == expected
    assert cached.lookup_batch_review_status(_KEYS) == expected, (
        "the cached load must keep the review statuses"
    )


def test_polars_backend_rebuilds_a_cache_that_holds_only_assertions(
    tmp_path: Path,
) -> None:
    pytest.importorskip("polars")
    from vartriage.annotation.clinvar_polars import PolarsClinVarDatabase

    path = _write(tmp_path, "clinvar.tsv", _WITH_REVIEW)
    try_write_cache(path, {("chr1", 2100, "A", "T"): ClinVarAssertion.PATHOGENIC})

    db = PolarsClinVarDatabase()
    db.load(path)

    assert db.lookup_batch_review_status(_KEYS[:1]) == [
        ClinVarReviewStatus.EXPERT_PANEL
    ], "an assertion-only cache from an earlier release must be parsed again"
    rewritten = try_load_cache(path)
    assert isinstance(rewritten, tuple) and len(rewritten) == 2, (
        "the rebuilt cache holds assertions and review statuses"
    )


def _annotate(tmp_path: Path, clinvar_text: str) -> list[ScoredVariant]:
    config = AnnotationConfig(
        gene_annotation_path=_write(tmp_path, "genes.gtf", _GTF),
        gnomad_path=_write(tmp_path, "gnomad.tsv", _GNOMAD),
        clinvar_path=_write(tmp_path, "clinvar.tsv", clinvar_text),
        batch_size=1000,
    )
    variants = [
        Variant(
            chrom=chrom,
            pos=pos,
            id=None,
            ref=ref,
            alt=alt,
            qual=30.0,
            filter_status="PASS",
        )
        for chrom, pos, ref, alt in _KEYS
    ]
    annotated = list(AnnotationEngine(config).annotate(iter(variants)))
    return [
        ScoredVariant(
            annotated=a,
            cadd_phred=None,
            cadd_normalized=None,
            revel_score=None,
            composite_rank=None,
        )
        for a in annotated
    ]


def test_expert_panel_review_gives_pp5_strong_through_the_engine(
    tmp_path: Path,
) -> None:
    scored = _annotate(tmp_path, _WITH_REVIEW)
    results = list(ACMGClassifier().classify(iter(scored)))
    tags = [r.evidence_tags for r in results]

    assert EvidenceTag.PP5_STRONG in tags[0], "an expert-panel record gives PP5_Strong"
    assert EvidenceTag.PP5 not in tags[0], "an expert-panel record gives one PP5 tier"
    assert not {EvidenceTag.PP5, EvidenceTag.PP5_STRONG} & tags[1], (
        "a record without assertion criteria gives no PP5"
    )
    assert EvidenceTag.PP5 in tags[2] and EvidenceTag.PP5_STRONG not in tags[2]
    assert EvidenceTag.PP5 in tags[3], "an unrecognized status keeps Supporting PP5"
    assert EvidenceTag.PP5_STRONG not in tags[3], "an unrecognized status is not Strong"
