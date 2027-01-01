"""Mitochondrial routing and maternal-inheritance no-call handling.

Routing decides whether a variant goes to the mitochondrial classifier or
the nuclear one, so a mis-route sends mtDNA through the wrong biology. And a
maternal genotype that is a no-call must not be read as "absent in mother",
which would manufacture a de novo call.
"""

from __future__ import annotations

from pathlib import Path

from vartriage.mito.classifier import MitoClassification, MitoClassifiedVariant
from vartriage.mito.gene_map import MtGeneContext
from vartriage.mito.genetic_code import is_mitochondrial
from vartriage.mito.maternal import check_maternal_inheritance
from vartriage.mito.report import (
    MITO_CSV_FIELDS,
    mito_variant_to_dict,
    mito_variant_to_row,
)
from vartriage.models.config import InheritanceConfig, PipelineConfig
from vartriage.models.variant import Variant
from vartriage.pipeline import Pipeline


class TestIsMitochondrial:
    def test_recognizes_common_names(self) -> None:
        assert is_mitochondrial("chrM")
        assert is_mitochondrial("MT")
        assert is_mitochondrial("chrMT")
        assert is_mitochondrial("M")

    def test_recognizes_refseq_accession(self) -> None:
        assert is_mitochondrial("NC_012920.1")

    def test_rejects_nuclear_contigs(self) -> None:
        assert not is_mitochondrial("chr1")
        assert not is_mitochondrial("1")
        assert not is_mitochondrial("chrX")
        assert not is_mitochondrial("chr3")

    def test_rejects_a_contig_that_reduces_to_m_under_char_stripping(self) -> None:
        # A defensive case: the old str.lstrip("CHR") logic could reduce an
        # unrelated name to "M"/"MT"; a real routing check must not.
        assert not is_mitochondrial("CHACM")


def _sample(gt: tuple) -> dict:
    return {"GT": list(gt)}


def _variant() -> Variant:
    return Variant(
        chrom="chrM",
        pos=3243,
        id=None,
        ref="A",
        alt="G",
        qual=None,
        filter_status="PASS",
        info={
            "_pysam_samples": {
                "proband": _sample((1, 1)),
                "mother": _sample((None, None)),  # maternal no-call
                "father": _sample((0, 0)),
            }
        },
    )


class TestMaternalNoCall:
    def test_maternal_no_call_is_unknown_not_de_novo(self) -> None:
        result = check_maternal_inheritance(
            _variant(),
            proband_name="proband",
            mother_name="mother",
            father_name="father",
        )
        assert result is not None
        assert result.status == "unknown"
        assert result.status != "de_novo"

    def test_confirmed_absent_in_both_is_de_novo(self) -> None:
        v = _variant()
        v.info["_pysam_samples"]["mother"] = _sample((0, 0))
        result = check_maternal_inheritance(
            v,
            proband_name="proband",
            mother_name="mother",
            father_name="father",
        )
        assert result is not None
        assert result.status == "de_novo"


class _StubMitoPipeline:
    """Stands in for MitochondrialPipeline: returns one classified variant."""

    def __init__(self, variant: Variant) -> None:
        self._variant = variant

    def run(
        self, _variants: object, _sample_name: str | None = None
    ) -> list[MitoClassifiedVariant]:
        return [
            MitoClassifiedVariant(
                variant=self._variant,
                classification=MitoClassification.VUS,
                heteroplasmy=None,
                gene_context=MtGeneContext(
                    gene_name="MT-TL1", gene_type="tRNA", is_in_coding_or_trna=True
                ),
                mitomap_entry=None,
                helix_af=None,
                classification_reason="test",
            )
        ]


def _pipeline(trio: InheritanceConfig | None, variant: Variant) -> Pipeline:
    config = PipelineConfig(
        vcf_path=Path("in.vcf"), output_path=Path("out.json"), inheritance=trio
    )
    pipeline = object.__new__(Pipeline)
    pipeline._config = config  # type: ignore[attr-defined]
    pipeline._mito_pipeline_instance = _StubMitoPipeline(variant)  # type: ignore[attr-defined]
    return pipeline


class TestPipelineWiresMaternalCheck:
    TRIO = InheritanceConfig(proband="proband", mother="mother", father="father")

    def test_trio_adds_maternal_result_to_each_mito_variant(self) -> None:
        v = _variant()
        v.info["_pysam_samples"]["mother"] = _sample((1, 1))
        results = _pipeline(self.TRIO, v)._run_mito_pipeline([v])
        assert results is not None
        assert results[0].maternal_inheritance is not None
        assert results[0].maternal_inheritance.status == "maternal"

    def test_no_trio_leaves_maternal_result_empty(self) -> None:
        v = _variant()
        results = _pipeline(None, v)._run_mito_pipeline([v])
        assert results is not None
        assert results[0].maternal_inheritance is None

    def test_report_fields_only_when_a_result_exists(self) -> None:
        v = _variant()
        v.info["_pysam_samples"]["mother"] = _sample((0, 0))
        with_trio = _pipeline(self.TRIO, v)._run_mito_pipeline([v])
        without = _pipeline(None, v)._run_mito_pipeline([v])
        assert with_trio and without
        record = mito_variant_to_dict(with_trio[0])
        assert record["maternal_status"] == "de_novo"
        assert "de novo" in record["maternal_note"]
        assert "maternal_status" not in mito_variant_to_dict(without[0])
        row = mito_variant_to_row(with_trio[0])
        assert row[MITO_CSV_FIELDS.index("maternal_status")] == "de_novo"
        assert mito_variant_to_row(without[0])[-1] == ""
