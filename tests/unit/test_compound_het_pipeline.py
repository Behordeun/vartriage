"""The pipeline classifies compound heterozygotes end to end."""

from __future__ import annotations

from pathlib import Path

import pytest

from vartriage.models.config import (
    AnnotationConfig,
    InheritanceConfig,
    PipelineConfig,
)
from vartriage.models.variant import FunctionalConsequence
from vartriage.pipeline import Pipeline

_ATTRS = (
    'gene_id "G1"; transcript_id "T1"; gene_name "GENE1"; '
    'gene_type "protein_coding"; transcript_type "protein_coding";'
)
GTF = (
    "\n".join(
        [
            f"chr1\tTEST\tgene\t1001\t2000\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\ttranscript\t1001\t2000\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\texon\t1001\t2000\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\tCDS\t1001\t2000\t.\t+\t0\t{_ATTRS}",
        ]
    )
    + "\n"
)

VCF_HEADER = "\n".join(
    [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=10000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\tmom\tdad",
    ]
)
# One alt allele from each parent in the same gene: a compound heterozygote.
VCF_ROWS = [
    "chr1\t1100\t.\tA\tG\t60\tPASS\t.\tGT:GQ\t0/1:99\t0/1:99\t0/0:99",
    "chr1\t1500\t.\tC\tT\t60\tPASS\t.\tGT:GQ\t0/1:99\t0/0:99\t0/1:99",
]


@pytest.fixture
def trio(tmp_path: Path) -> tuple[Path, Path]:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    vcf = tmp_path / "trio.vcf"
    vcf.write_text(VCF_HEADER + "\n" + "\n".join(VCF_ROWS) + "\n", encoding="utf-8")
    return gtf, vcf


def _pipeline(tmp_path: Path, gtf: Path, vcf: Path) -> Pipeline:
    return Pipeline(
        PipelineConfig(
            vcf_path=vcf,
            output_path=tmp_path / "out.json",
            annotation=AnnotationConfig(gene_annotation_path=gtf),
            inheritance=InheritanceConfig(
                proband="child", mother="mom", father="dad", patterns=["compound_het"]
            ),
        )
    )


def test_compound_het_stream_keeps_the_annotation_of_each_variant(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    from vartriage.io.vcf_parser import VCFParser

    gtf, vcf = trio
    pipeline = _pipeline(tmp_path, gtf, vcf)
    quality_filter, annotation_engine = pipeline._build_stages()[:2]

    # The same parser settings run() uses when inheritance is configured.
    with VCFParser(vcf, extract_samples=True) as parser:
        annotated = list(
            pipeline._build_annotated_stream(
                iter(parser),
                quality_filter,
                annotation_engine,
                sample_names=parser.sample_names,
            )
        )

    assert [a.variant.pos for a in annotated] == [1100, 1500]
    for item in annotated:
        assert item.gene_name == "GENE1", "the gene annotation is kept"
        assert item.consequence is not FunctionalConsequence.INTERGENIC
        assert item.variant.info["inheritance_pattern"] == ["compound_het"]


def test_pipeline_run_with_compound_het_completes(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio

    report = _pipeline(tmp_path, gtf, vcf).run()

    assert Path(report).is_file(), "the run writes its report instead of failing"


def test_reattached_variants_keep_every_annotation_field(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    from dataclasses import fields, replace

    from vartriage.models.resolution import ResolutionState
    from vartriage.models.variant import (
        AnnotatedVariant,
        PopulationFrequencies,
        Variant,
    )

    gtf, vcf = trio
    pipeline = _pipeline(tmp_path, gtf, vcf)
    original = AnnotatedVariant(
        variant=Variant("chr1", 1100, None, "A", "G", 60.0, "PASS", {}),
        consequence=FunctionalConsequence.MISSENSE,
        allele_frequency=0.001,
        gene_name="GENE1",
        population_frequencies=PopulationFrequencies(global_af=0.001, afr=0.02),
        frequency_state=ResolutionState.FOUND,
        population_frequency_state=ResolutionState.FOUND,
        gnomad_spliceai_ds_max=0.12,
    )
    inherited = Variant(
        "chr1",
        1100,
        None,
        "A",
        "G",
        60.0,
        "PASS",
        {"inheritance_pattern": "compound_het"},
    )

    (result,) = pipeline._reattach_annotations([inherited], [original])

    assert result == replace(original, variant=inherited)
    kept = [f.name for f in fields(AnnotatedVariant) if f.name != "variant"]
    assert all(getattr(result, name) == getattr(original, name) for name in kept)
