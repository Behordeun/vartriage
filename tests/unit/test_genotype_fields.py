"""Zygosity and per-sample quality metrics from the named sample's FORMAT fields."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from vartriage.annotation.genotype import (
    attach_genotype_fields,
    quality_metrics_from_info,
    zygosity_from_genotype,
)
from vartriage.models.config import PipelineConfig, SampleConfig
from vartriage.models.variant import (
    AnnotatedVariant,
    FunctionalConsequence,
    Variant,
    VariantQualityMetrics,
    Zygosity,
)
from vartriage.pipeline import Pipeline


@pytest.mark.parametrize(
    ("genotype", "alt_index", "expected"),
    [
        ("0/1", 0, Zygosity.HETEROZYGOUS),
        ("0|1", 0, Zygosity.HETEROZYGOUS),
        ("1/1", 0, Zygosity.HOMOZYGOUS_ALT),
        ("1", 0, Zygosity.HEMIZYGOUS),
        ("1/2", 0, Zygosity.HETEROZYGOUS),
        ("1/2", 1, Zygosity.HETEROZYGOUS),
        ("2/2", 1, Zygosity.HOMOZYGOUS_ALT),
        ("0/2", 0, Zygosity.UNKNOWN),
        ("./1", 0, Zygosity.UNKNOWN),
        ("./.", 0, Zygosity.UNKNOWN),
        ("", 0, Zygosity.UNKNOWN),
    ],
)
def test_zygosity_counts_the_allele_of_this_alt(
    genotype: str, alt_index: int, expected: Zygosity
) -> None:
    assert zygosity_from_genotype(genotype, alt_index) is expected


def test_quality_metrics_read_dp_gq_and_this_alts_allele_balance() -> None:
    info = {"sample_gq": 99, "sample_dp": 40, "sample_ad": [10, 20, 10]}

    assert quality_metrics_from_info(info, alt_index=1) == VariantQualityMetrics(
        depth=40, genotype_quality=99, allele_balance=0.25
    )


def test_depth_falls_back_to_the_sum_of_allele_depths() -> None:
    metrics = quality_metrics_from_info({"sample_ad": [12, 8]})

    assert metrics is not None
    assert metrics.depth == 20
    assert metrics.allele_balance == pytest.approx(0.4)


def test_zero_or_missing_allele_depths_give_no_allele_balance() -> None:
    zero = quality_metrics_from_info({"sample_dp": 0, "sample_ad": [0, 0]})
    missing_value = quality_metrics_from_info({"sample_gq": 30, "sample_ad": [5, None]})

    assert zero is not None and zero.allele_balance is None
    assert missing_value is not None and missing_value.allele_balance is None


def test_no_format_values_give_no_quality_metrics() -> None:
    assert quality_metrics_from_info({"sample_gt": "0/1"}) is None


def test_variants_without_a_sample_genotype_pass_through_unchanged() -> None:
    annotated = AnnotatedVariant(
        variant=Variant(
            chrom="chr1",
            pos=100,
            id=None,
            ref="A",
            alt="G",
            qual=50.0,
            filter_status="PASS",
        ),
        consequence=FunctionalConsequence.MISSENSE,
    )

    assert list(attach_genotype_fields(iter([annotated]))) == [annotated]


_VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP:AD\t0/1:99:40:22,18\n"
    "chr1\t2000\t.\tC\tT,G\t60\tPASS\t.\tGT:GQ:DP:AD\t1/2:80:30:2,18,10\n"
    "chr1\t3000\t.\tG\tA\t60\tPASS\t.\tGT:GQ:DP:AD\t1/1:50:25:0,25\n"
)


def test_a_sample_run_reports_zygosity_and_quality_per_alt_allele(
    tmp_path: Path,
) -> None:
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(_VCF, encoding="utf-8")
    output = tmp_path / "out.json"
    config = PipelineConfig(
        vcf_path=vcf, output_path=output, sample=SampleConfig(sample_name="S1")
    )

    Pipeline(config).run()

    records = {
        (r["position"], r["alt_allele"]): r
        for r in json.loads(output.read_text(encoding="utf-8"))
    }
    assert records[(1000, "G")]["zygosity"] == "Heterozygous"
    assert records[(1000, "G")]["sample_depth"] == 40
    assert records[(1000, "G")]["sample_genotype_quality"] == 99
    assert records[(1000, "G")]["sample_allele_balance"] == pytest.approx(0.45)
    assert records[(2000, "T")]["zygosity"] == "Heterozygous"
    assert records[(2000, "T")]["sample_allele_balance"] == pytest.approx(0.6)
    assert records[(2000, "G")]["sample_allele_balance"] == pytest.approx(1 / 3), (
        "each split allele must read its own AD entry"
    )
    assert records[(3000, "A")]["zygosity"] == "Homozygous_Alt"


def test_a_trio_run_reports_the_probands_zygosity_and_quality(
    tmp_path: Path,
) -> None:
    from vartriage.models.config import InheritanceConfig

    vcf = tmp_path / "trio.vcf"
    vcf.write_text(
        _VCF.split("#CHROM")[0]
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tMOM\tDAD\n"
        "chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP:AD\t"
        "0/1:95:36:20,16\t0/0:99:30:30,0\t0/0:99:32:32,0\n",
        encoding="utf-8",
    )
    output = tmp_path / "out.json"
    config = PipelineConfig(
        vcf_path=vcf,
        output_path=output,
        inheritance=InheritanceConfig(
            proband="KID", mother="MOM", father="DAD", patterns=["de_novo"]
        ),
    )

    Pipeline(config).run()

    (record,) = json.loads(output.read_text(encoding="utf-8"))
    assert record["zygosity"] == "Heterozygous"
    assert record["sample_depth"] == 36, "depth must come from the proband"
    assert record["sample_genotype_quality"] == 95
    assert record["sample_allele_balance"] == pytest.approx(16 / 36)


def test_a_run_without_a_named_sample_omits_the_per_sample_fields(
    tmp_path: Path,
) -> None:
    vcf = tmp_path / "sample.vcf"
    vcf.write_text(_VCF, encoding="utf-8")
    output = tmp_path / "out.json"

    Pipeline(PipelineConfig(vcf_path=vcf, output_path=output)).run()

    for record in json.loads(output.read_text(encoding="utf-8")):
        assert "zygosity" not in record
        assert "sample_depth" not in record


def test_an_info_field_named_like_a_sample_key_is_not_read_as_a_genotype(
    tmp_path: Path,
) -> None:
    vcf = tmp_path / "info.vcf"
    vcf.write_text(
        _VCF.split("#CHROM")[0]
        + '##INFO=<ID=sample_gt,Number=1,Type=String,Description="x">\n'
        + '##INFO=<ID=sample_dp,Number=1,Type=Integer,Description="x">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "chr1\t1000\t.\tA\tG\t60\tPASS\tsample_gt=1/1;sample_dp=7\t"
        + "GT:GQ\t0/1:99\n",
        encoding="utf-8",
    )
    without_sample = tmp_path / "plain.json"
    with_sample = tmp_path / "sample.json"

    Pipeline(PipelineConfig(vcf_path=vcf, output_path=without_sample)).run()
    Pipeline(
        PipelineConfig(
            vcf_path=vcf, output_path=with_sample, sample=SampleConfig(sample_name="S1")
        )
    ).run()

    (plain,) = json.loads(without_sample.read_text(encoding="utf-8"))
    (sampled,) = json.loads(with_sample.read_text(encoding="utf-8"))
    assert "zygosity" not in plain, "no sample was named, so no sample fields"
    assert sampled["zygosity"] == "Heterozygous", "FORMAT GT wins over INFO"
    assert sampled["sample_depth"] is None, "an INFO sample_dp is not the sample's DP"
    assert sampled["sample_genotype_quality"] == 99


def test_a_partial_call_reports_unknown_zygosity_with_its_quality(
    tmp_path: Path,
) -> None:
    vcf = tmp_path / "partial.vcf"
    vcf.write_text(
        _VCF.split("#CHROM")[0]
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + "chr1\t1000\t.\tA\tG\t60\tPASS\t.\tGT:GQ:DP\t./1:20:12\n",
        encoding="utf-8",
    )
    output = tmp_path / "out.json"

    Pipeline(
        PipelineConfig(
            vcf_path=vcf, output_path=output, sample=SampleConfig(sample_name="S1")
        )
    ).run()

    (record,) = json.loads(output.read_text(encoding="utf-8"))
    assert record["zygosity"] == "Unknown"
    assert record["sample_depth"] == 12
