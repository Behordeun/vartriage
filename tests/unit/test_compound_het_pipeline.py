"""The pipeline classifies compound heterozygotes end to end."""

from __future__ import annotations

import itertools
from collections.abc import Iterator
from dataclasses import MISSING, fields, replace
from pathlib import Path

import pytest

from vartriage.annotation.engine import AnnotationEngine
from vartriage.filter.quality_filter import QualityFilter
from vartriage.io.vcf_parser import VCFParser
from vartriage.knowledge.models import GeneContext
from vartriage.models.config import (
    AnnotationConfig,
    InheritanceConfig,
    PipelineConfig,
    RegionFilterConfig,
)
from vartriage.models.resolution import ResolutionState
from vartriage.models.variant import (
    AnnotatedVariant,
    ClinVarAssertion,
    ClinVarReviewStatus,
    FunctionalConsequence,
    PopulationFrequencies,
    ProteinChange,
    Variant,
    VariantQualityMetrics,
    Zygosity,
)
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
FROM_MOTHER = "GT:GQ\t0/1:99\t0/1:99\t0/0:99"
FROM_FATHER = "GT:GQ\t0/1:99\t0/0:99\t0/1:99"
# One alt allele from each parent in the same gene: a compound heterozygote.
VCF_ROWS = [
    f"chr1\t1100\t.\tA\tG\t60\tPASS\t.\t{FROM_MOTHER}",
    f"chr1\t1500\t.\tC\tT\t60\tPASS\t.\t{FROM_FATHER}",
]


class _GeneAnnotator:
    """Stand-in annotation engine that tags every variant with one gene.

    Each variant gets a distinct allele frequency (its order in the
    stream), so a test can tell which annotation ended up on which variant.
    """

    def __init__(self, gene_for_pos: dict[int, str] | None = None) -> None:
        self._gene_for_pos = gene_for_pos or {}
        self.annotated_count = 0

    def annotate(self, variants: Iterator[Variant]) -> Iterator[AnnotatedVariant]:
        for variant in variants:
            self.annotated_count += 1
            yield AnnotatedVariant(
                variant=variant,
                consequence=FunctionalConsequence.MISSENSE,
                allele_frequency=self.annotated_count / 1000,
                gene_name=self._gene_for_pos.get(variant.pos, "GENE1"),
            )


def _write_vcf(path: Path, rows: list[str]) -> Path:
    path.write_text(VCF_HEADER + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def trio(tmp_path: Path) -> tuple[Path, Path]:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(GTF, encoding="utf-8")
    return gtf, _write_vcf(tmp_path / "trio.vcf", VCF_ROWS)


def _config(tmp_path: Path, gtf: Path, vcf: Path, **extra: object) -> PipelineConfig:
    return PipelineConfig(
        vcf_path=vcf,
        output_path=tmp_path / "out.json",
        annotation=AnnotationConfig(gene_annotation_path=gtf),
        inheritance=InheritanceConfig(
            proband="child", mother="mom", father="dad", patterns=["compound_het"]
        ),
        **extra,
    )


def _stream(
    pipeline: Pipeline,
    vcf: Path,
    *,
    annotation_engine: AnnotationEngine | _GeneAnnotator | None = None,
    api_annotation_engine: object = None,
) -> Iterator[AnnotatedVariant]:
    # The same parser settings run() uses when inheritance is configured.
    with VCFParser(vcf, extract_samples=True) as parser:
        yield from pipeline._build_annotated_stream(
            iter(parser),
            QualityFilter(pipeline._config.quality_filter),
            annotation_engine,
            api_annotation_engine,
            sample_names=parser.sample_names,
        )


def test_compound_het_stream_keeps_the_annotation_of_each_variant(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio
    config = _config(tmp_path, gtf, vcf)
    pipeline = Pipeline(config)
    engine = AnnotationEngine(config.annotation)

    annotated = list(_stream(pipeline, vcf, annotation_engine=engine))

    assert [a.variant.pos for a in annotated] == [1100, 1500]
    for item in annotated:
        assert item.gene_name == "GENE1", "the gene annotation is kept"
        assert item.consequence is not FunctionalConsequence.INTERGENIC
        assert item.variant.info["inheritance_pattern"] == ["compound_het"]


def test_compound_het_runs_through_the_api_annotation_engine(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio
    pipeline = Pipeline(_config(tmp_path, gtf, vcf))
    api_engine = _GeneAnnotator()

    annotated = list(_stream(pipeline, vcf, api_annotation_engine=api_engine))

    assert api_engine.annotated_count == 2, "the API engine annotates the stream"
    assert [a.variant.info["inheritance_pattern"] for a in annotated] == [
        ["compound_het"],
        ["compound_het"],
    ], "pairing needs the gene the API engine supplies"


def test_region_filter_keeps_a_compound_het_partner_outside_the_regions(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t1000\t1200\n", encoding="utf-8")
    pipeline = Pipeline(
        _config(tmp_path, gtf, vcf, region_filter=RegionFilterConfig(bed_path=bed))
    )

    annotated = list(_stream(pipeline, vcf, api_annotation_engine=_GeneAnnotator()))

    assert [a.variant.pos for a in annotated] == [1100], "only in-region variants"
    assert annotated[0].variant.info["inheritance_pattern"] == ["compound_het"], (
        "the partner at 1500 lies outside the regions but still completes the pair"
    )


def test_variants_at_the_same_coordinate_keep_their_own_annotation(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, _ = trio
    same_site = [
        f"chr1\t1100\t.\tA\tG\t60\tPASS\t.\t{FROM_MOTHER}",
        f"chr1\t1100\t.\tA\tG\t60\tPASS\t.\t{FROM_FATHER}",
    ]
    vcf = _write_vcf(tmp_path / "same_site.vcf", same_site)
    pipeline = Pipeline(_config(tmp_path, gtf, vcf))

    annotated = list(_stream(pipeline, vcf, annotation_engine=_GeneAnnotator()))

    assert sorted(a.allele_frequency for a in annotated) == [0.001, 0.002], (
        "each record keeps the annotation it was given, not its twin's"
    )


def test_compound_het_stream_does_not_hold_the_whole_input(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, _ = trio
    # GENE1 holds a pair, then GENE2 runs on for many records. The first
    # gene's results must come out while GENE2 is still being read.
    rows = VCF_ROWS + [
        f"chr1\t{pos}\t.\tA\tG\t60\tPASS\t.\t{FROM_MOTHER}" for pos in range(3000, 3500)
    ]
    vcf = _write_vcf(tmp_path / "long.vcf", rows)
    pipeline = Pipeline(_config(tmp_path, gtf, vcf))
    engine = _GeneAnnotator({pos: "GENE2" for pos in range(3000, 3500)})

    first_gene = list(
        itertools.islice(_stream(pipeline, vcf, annotation_engine=engine), 2)
    )

    assert [a.variant.pos for a in first_gene] == [1100, 1500]
    assert engine.annotated_count < len(rows), (
        "the stream must yield before annotating the whole input"
    )


def test_pipeline_run_with_compound_het_completes(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio

    report = Pipeline(_config(tmp_path, gtf, vcf)).run()

    assert Path(report).is_file(), "the run writes its report instead of failing"


def test_reattached_variants_keep_every_annotation_field(
    tmp_path: Path, trio: tuple[Path, Path]
) -> None:
    gtf, vcf = trio
    pipeline = Pipeline(_config(tmp_path, gtf, vcf))
    original = AnnotatedVariant(
        variant=Variant("chr1", 1100, None, "A", "G", 60.0, "PASS", {}),
        consequence=FunctionalConsequence.MISSENSE,
        allele_frequency=0.001,
        clinvar_assertion=ClinVarAssertion.LIKELY_PATHOGENIC,
        clinvar_review_status=ClinVarReviewStatus.EXPERT_PANEL,
        frequency_unknown=True,
        clinvar_unknown=True,
        gene_name="GENE1",
        population_frequencies=PopulationFrequencies(global_af=0.001, afr=0.02),
        zygosity=Zygosity.HETEROZYGOUS,
        quality_metrics=VariantQualityMetrics(depth=40, genotype_quality=99),
        gene_context=GeneContext(disease_associations=(), is_actionable=True),
        protein_change=ProteinChange("GENE1", 34, "Arg", "Gln"),
        frequency_state=ResolutionState.FOUND,
        population_frequency_state=ResolutionState.FOUND,
        secondary_finding=True,
        gnomad_spliceai_ds_max=0.12,
    )
    annotation_fields = [f for f in fields(AnnotatedVariant) if f.name != "variant"]
    for field_def in annotation_fields:
        default = (
            field_def.default_factory()
            if field_def.default_factory is not MISSING
            else field_def.default
        )
        assert getattr(original, field_def.name) != default, (
            f"set {field_def.name} to a non-default value so its loss would show"
        )

    (carrier,) = pipeline._variants_with_gene_info(iter([original]))
    inherited = replace(
        carrier, info={**carrier.info, "inheritance_pattern": ["compound_het"]}
    )
    (result,) = pipeline._reattach_annotations(iter([inherited]))

    expected_variant = replace(
        original.variant,
        info={"gene": "GENE1", "inheritance_pattern": ["compound_het"]},
    )
    assert result == replace(original, variant=expected_variant)
