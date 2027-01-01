"""The pipeline and CLI load the ClinVar protein index that PS1, PM5 and BP1 read."""

from __future__ import annotations

import dataclasses
from pathlib import Path
from unittest.mock import patch

import pytest

from vartriage.cli import main
from vartriage.io.exceptions import ReferenceFileError
from vartriage.models.config import AnnotationConfig, PipelineConfig
from vartriage.models.variant import (
    AnnotatedVariant,
    EvidenceTag,
    FunctionalConsequence,
    ProteinChange,
    ScoredVariant,
    Variant,
)
from vartriage.pipeline import Pipeline

_ATTRS = 'gene_id "G1"; transcript_id "T1"; gene_name "BRCA1";'
_GTF = (
    f"chr17\tTEST\tgene\t43044295\t43125483\t.\t-\t.\t{_ATTRS}\n"
    f"chr17\tTEST\texon\t43044295\t43125483\t.\t-\t.\t{_ATTRS}\n"
)
_INDEX = (
    "gene\tposition\tref_aa\talt_aa\tchrom\tpos\tref\talt\tsignificance\n"
    "BRCA1\t1775\tM\tR\tchr17\t43091429\tT\tC\tPathogenic\n"
)


@pytest.fixture
def references(tmp_path: Path) -> dict[str, Path]:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(_GTF, encoding="utf-8")
    index = tmp_path / "protein_index.tsv"
    index.write_text(_INDEX, encoding="utf-8")
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    return {"gtf": gtf, "index": index, "vcf": vcf}


def _config(refs: dict[str, Path], index: Path | None) -> PipelineConfig:
    return PipelineConfig(
        vcf_path=refs["vcf"],
        output_path=refs["vcf"].parent / "out.json",
        annotation=AnnotationConfig(
            gene_annotation_path=refs["gtf"], clinvar_protein_index_path=index
        ),
    )


def _missense_at_a_new_codon() -> ScoredVariant:
    variant = Variant(
        chrom="chr17",
        pos=43091430,
        id=None,
        ref="A",
        alt="G",
        qual=30.0,
        filter_status="PASS",
    )
    annotated = AnnotatedVariant(
        variant=variant,
        consequence=FunctionalConsequence.MISSENSE,
        allele_frequency=0.005,
        clinvar_assertion=None,
        frequency_unknown=False,
        clinvar_unknown=False,
        gene_name="BRCA1",
        protein_change=ProteinChange(
            gene_name="BRCA1", position=1775, reference_aa="M", altered_aa="R"
        ),
    )
    return ScoredVariant(
        annotated=annotated,
        cadd_phred=25.0,
        cadd_normalized=25.0 / 99.0,
        revel_score=0.5,
        composite_rank=None,
    )


def test_configured_index_lets_the_pipeline_classifier_assign_ps1(
    references: dict[str, Path],
) -> None:
    classifier = Pipeline(
        _config(references, references["index"])
    )._build_acmg_classifier()

    tags = next(
        iter(classifier.classify(iter([_missense_at_a_new_codon()])))
    ).evidence_tags

    assert EvidenceTag.PS1 in tags, (
        "the same amino acid change as a ClinVar pathogenic must give PS1"
    )


def test_without_an_index_ps1_records_the_missing_source(
    references: dict[str, Path],
) -> None:
    classifier = Pipeline(_config(references, None))._build_acmg_classifier()

    result = next(iter(classifier.classify(iter([_missense_at_a_new_codon()]))))

    assert EvidenceTag.PS1 not in result.evidence_tags
    assert "ClinVar_protein_index" in result.missing_data_sources


def test_a_missing_index_file_fails_at_construction(
    references: dict[str, Path],
) -> None:
    with pytest.raises(FileNotFoundError, match="ClinVar protein index"):
        Pipeline(_config(references, references["gtf"].parent / "absent.tsv"))


def test_an_unreadable_index_fails_instead_of_dropping_the_criteria(
    references: dict[str, Path],
) -> None:
    broken = references["gtf"].parent / "broken.tsv"
    broken.write_text("\n".join(["BRCA1\tnot-a-number"] * 200), encoding="utf-8")

    with pytest.raises(ReferenceFileError):
        Pipeline(_config(references, broken))._build_acmg_classifier()


def test_the_index_is_listed_among_the_audited_reference_files(
    references: dict[str, Path],
) -> None:
    pipeline = Pipeline(_config(references, references["index"]))
    assert references["index"] in pipeline._collect_reference_paths()


def test_cli_passes_the_index_into_the_annotation_config(
    references: dict[str, Path],
) -> None:
    with (
        patch("vartriage.pipeline.Pipeline") as pipeline_cls,
        pytest.raises(SystemExit) as exc,
    ):
        main(
            [
                "--vcf",
                str(references["vcf"]),
                "--output",
                str(references["vcf"].parent / "out.json"),
                "--gene-annotation",
                str(references["gtf"]),
                "--clinvar-protein-index",
                str(references["index"]),
                "--skip-qc",
            ]
        )

    assert exc.value.code == 0
    config = pipeline_cls.call_args[0][0]
    assert config.annotation.clinvar_protein_index_path == references["index"]


def test_cli_rejects_the_index_without_gene_annotation(
    references: dict[str, Path], capsys: pytest.CaptureFixture[str]
) -> None:
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "--vcf",
                str(references["vcf"]),
                "--output",
                str(references["vcf"].parent / "out.json"),
                "--clinvar-protein-index",
                str(references["index"]),
            ]
        )

    assert exc.value.code == 2
    assert "--gene-annotation" in capsys.readouterr().err


def test_an_index_with_a_malformed_row_is_rejected(
    references: dict[str, Path],
) -> None:
    partial = references["gtf"].parent / "partial.tsv"
    partial.write_text(_INDEX + "BRCA1\t1776\tM\n", encoding="utf-8")

    with pytest.raises(ReferenceFileError):
        Pipeline(_config(references, partial))._build_acmg_classifier()


def test_an_index_with_no_entries_is_rejected(
    references: dict[str, Path],
) -> None:
    empty = references["gtf"].parent / "empty.tsv"
    empty.write_text(_INDEX.splitlines()[0] + "\n", encoding="utf-8")

    with pytest.raises(ReferenceFileError, match="no entries"):
        Pipeline(_config(references, empty))._build_acmg_classifier()


def test_pipeline_rejects_the_index_with_api_annotation(
    references: dict[str, Path],
) -> None:
    from vartriage.api.config import APIConfig

    config = dataclasses.replace(
        _config(references, references["index"]), api=APIConfig(mode="api")
    )

    with pytest.raises(ValueError, match="requires local annotation"):
        Pipeline(config)


@pytest.mark.parametrize("mode", ["api", "hybrid"])
def test_cli_rejects_the_index_outside_local_mode(
    references: dict[str, Path], capsys: pytest.CaptureFixture[str], mode: str
) -> None:
    with (
        patch("vartriage.pipeline.Pipeline") as pipeline_cls,
        pytest.raises(SystemExit) as exc,
    ):
        main(
            [
                "--vcf",
                str(references["vcf"]),
                "--output",
                str(references["vcf"].parent / "out.json"),
                "--gene-annotation",
                str(references["gtf"]),
                "--clinvar-protein-index",
                str(references["index"]),
                "--mode",
                mode,
                "--skip-qc",
            ]
        )

    assert exc.value.code == 2, f"expected exit 2 for --mode {mode}"
    assert "--mode local" in capsys.readouterr().err
    pipeline_cls.assert_not_called()
