"""Pipeline wiring for --secondary-findings."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from vartriage.cli import _build_parser
from vartriage.models.config import GeneFilterConfig, PipelineConfig
from vartriage.models.variant import (
    AnnotatedVariant,
    ClassifiedVariant,
    FunctionalConsequence,
    ScoredVariant,
    Variant,
)
from vartriage.pipeline import Pipeline
from vartriage.reporting.json_writer import _variant_to_dict


def _annotated(gene: str | None) -> AnnotatedVariant:
    variant = Variant(
        chrom="chr1",
        pos=100,
        id=None,
        ref="A",
        alt="T",
        qual=30.0,
        filter_status="PASS",
    )
    return AnnotatedVariant(
        variant=variant,
        consequence=FunctionalConsequence.MISSENSE,
        gene_name=gene,
    )


def _pipeline(tmp_path: Path, *, secondary: bool, panel: bool) -> Pipeline:
    gene_file = tmp_path / "genes.txt"
    gene_file.write_text("PANELGENE\n")
    config = PipelineConfig(
        vcf_path=tmp_path / "in.vcf",
        output_path=tmp_path / "out.json",
        gene_filter=GeneFilterConfig(gene_list_path=gene_file) if panel else None,
        secondary_findings=secondary,
    )
    pipeline = object.__new__(Pipeline)
    pipeline._config = config  # type: ignore[attr-defined]
    return pipeline


def _run(pipeline: Pipeline, genes: list[str | None]) -> list[AnnotatedVariant]:
    return list(pipeline._apply_gene_stages(iter([_annotated(g) for g in genes])))


def test_sf_gene_outside_panel_is_kept_and_flagged(tmp_path: Path) -> None:
    out = _run(
        _pipeline(tmp_path, secondary=True, panel=True), ["PANELGENE", "BRCA2", "EGFR"]
    )
    assert [v.gene_name for v in out] == ["PANELGENE", "BRCA2"]
    assert [v.secondary_finding for v in out] == [False, True]


def test_without_flag_panel_filter_is_unchanged(tmp_path: Path) -> None:
    out = _run(_pipeline(tmp_path, secondary=False, panel=True), ["PANELGENE", "BRCA2"])
    assert [v.gene_name for v in out] == ["PANELGENE"]
    assert not any(v.secondary_finding for v in out)


def test_flag_without_panel_marks_sf_genes_only(tmp_path: Path) -> None:
    out = _run(
        _pipeline(tmp_path, secondary=True, panel=False), ["BRCA2", "EGFR", None]
    )
    assert [v.secondary_finding for v in out] == [True, False, False]
    assert len(out) == 3


def test_json_record_has_key_only_for_secondary_findings() -> None:
    def record(flag: bool) -> dict[str, object]:
        annotated = replace(_annotated("BRCA2"), secondary_finding=flag)
        return _variant_to_dict(
            ClassifiedVariant(scored=ScoredVariant(annotated=annotated))
        )

    assert record(True)["secondary_finding"] is True
    assert "secondary_finding" not in record(False)


@pytest.mark.parametrize(
    "argv_extra, expected", [([], False), (["--secondary-findings"], True)]
)
def test_cli_flag_parses(argv_extra: list[str], expected: bool) -> None:
    args = _build_parser().parse_args(
        ["--vcf", "in.vcf", "--output", "out.json", *argv_extra]
    )
    assert args.secondary_findings is expected


def test_gene_on_both_the_panel_and_the_sf_list_is_kept_and_flagged(
    tmp_path: Path,
) -> None:
    # The mark means "this gene is on the ACMG SF list", whatever the reason
    # the variant survived the panel filter.
    gene_file = tmp_path / "genes.txt"
    gene_file.write_text("BRCA2\n")
    config = PipelineConfig(
        vcf_path=tmp_path / "in.vcf",
        output_path=tmp_path / "out.json",
        gene_filter=GeneFilterConfig(gene_list_path=gene_file),
        secondary_findings=True,
    )
    pipeline = object.__new__(Pipeline)
    pipeline._config = config  # type: ignore[attr-defined]
    out = _run(pipeline, ["BRCA2", "EGFR"])
    assert [(v.gene_name, v.secondary_finding) for v in out] == [("BRCA2", True)]
