"""Pipeline configuration models with startup validation.

All configuration dataclasses are frozen (immutable after creation) and validate
their parameters in ``__post_init__``. Invalid values raise ``ValueError`` with
a message specifying the valid range.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from vartriage.knowledge.config import KnowledgeBaseConfig
    from vartriage.mito.config import MitoConfig
    from vartriage.qc.config import QCConfig
    from vartriage.remote.config import RemoteTabixConfig


@dataclass(frozen=True)
class DiseaseThresholds:
    """Disease-context-aware allele-frequency thresholds for BA1/BS1/PM2.

    A carrier frequency that is benign for a common recessive disorder is
    suspicious for a dominant one, so the frequency gates are selected by
    the gene's inheritance mode rather than fixed globally.

    Parameters
    ----------
    ba1_af : float
        Stand-alone benign threshold. Any population AF above this fires BA1.
    bs1_af : float
        Strong benign threshold. Any population AF above this fires BS1.
    pm2_af : float
        Rarity threshold. An AF below this in every consulted population
        supports PM2.
    """

    ba1_af: float
    bs1_af: float
    pm2_af: float


DOMINANT_THRESHOLDS = DiseaseThresholds(ba1_af=0.001, bs1_af=0.0003, pm2_af=0.00001)
RECESSIVE_THRESHOLDS = DiseaseThresholds(ba1_af=0.05, bs1_af=0.01, pm2_af=0.0001)
DEFAULT_THRESHOLDS = DiseaseThresholds(ba1_af=0.05, bs1_af=0.01, pm2_af=0.0001)

SUPPORTED_GENOME_BUILDS: frozenset[str] = frozenset({"grch37", "grch38"})


@dataclass(frozen=True)
class DiseaseContext:
    """Disease context used to select frequency thresholds for a variant.

    Parameters
    ----------
    inheritance_mode : str | None
        Inheritance pattern code (AD, AR, XL, XLD, XLR, MT) or None when
        unknown. Drives threshold selection; an unknown mode falls back to
        the default thresholds.
    prevalence : float | None
        Disease prevalence (0.0-1.0), optional. Reserved for a future
        prevalence-derived PM2 carrier threshold.
    heterogeneity_factor : float | None
        Genetic heterogeneity factor, optional.
    """

    inheritance_mode: str | None = None
    prevalence: float | None = None
    heterogeneity_factor: float | None = None

    def thresholds(self) -> DiseaseThresholds:
        """Select the threshold set for this disease context.

        Dominant modes use the stricter dominant thresholds; recessive and
        X-linked modes use the recessive set; an unknown mode uses the
        backward-compatible defaults.
        """
        mode = (self.inheritance_mode or "").upper()
        if mode in ("AD",):
            return DOMINANT_THRESHOLDS
        if mode in ("AR", "XL", "XLR", "XLD", "MT"):
            return RECESSIVE_THRESHOLDS
        return DEFAULT_THRESHOLDS


@dataclass(frozen=True)
class QualityFilterConfig:
    """Configuration for quality-based variant filtering.

    Parameters
    ----------
    min_qual : float
        Minimum QUAL score threshold. Variants with a QUAL score below this
        value are excluded from downstream analysis. Must be in the range
        [0, 1_000_000]. Default is 20.0.

    Raises
    ------
    ValueError
        If ``min_qual`` is outside the range [0, 1_000_000].
    """

    min_qual: float = 20.0

    def __post_init__(self) -> None:
        if not (0 <= self.min_qual <= 1_000_000):
            raise ValueError(
                f"min_qual must be between 0 and 1000000, got {self.min_qual}"
            )


@dataclass(frozen=True)
class AnnotationConfig:
    """Configuration for the annotation engine.

    Parameters
    ----------
    gene_annotation_path : Path
        Path to a GTF/GFF gene annotation reference file used for functional
        consequence assignment via coordinate overlap.
    gnomad_path : Path
        Path to a local gnomAD reference file for population allele frequency
        lookups.
    clinvar_path : Optional[Path]
        Path to a ClinVar reference file for clinical significance lookups.
        When None, ClinVar annotation is skipped and variants receive a null
        clinical significance value.
    reference_fasta_path : Optional[Path]
        Indexed reference FASTA for codon-level consequence calling. PS1 and
        PM5 need the protein change it yields.
    clinvar_protein_index_path : Optional[Path]
        ClinVar pathogenic missense index TSV built by
        ``scripts/prepare_clinvar_protein_index.py``. Enables PS1 and PM5
        (with ``reference_fasta_path``) and BP1. When None, those criteria
        record ``ClinVar_protein_index`` as a missing source.
    batch_size : int
        Number of variants processed per batch during vectorized annotation
        operations. Must be in the range [1_000, 100_000]. Default is 10_000.

    Raises
    ------
    ValueError
        If ``batch_size`` is outside the range [1_000, 100_000].
    """

    gene_annotation_path: Path
    gnomad_path: Path | None = None
    clinvar_path: Path | None = None
    reference_fasta_path: Path | None = None
    batch_size: int = 10_000
    clinvar_protein_index_path: Path | None = None

    def __post_init__(self) -> None:
        if not (1_000 <= self.batch_size <= 100_000):
            raise ValueError(
                f"batch_size must be between 1000 and 100000, got {self.batch_size}"
            )


@dataclass(frozen=True)
class PrioritizationConfig:
    """Configuration for the prioritization engine.

    Parameters
    ----------
    max_allele_frequency : float
        .. deprecated:: 0.14.0
            The prioritization engine no longer applies a frequency gate.
            All variants now pass through to ACMG classification where BA1/BS1
            benign evidence tags handle frequency-based filtering. This field
            is retained for backward compatibility and will be removed in v1.0.0.
        Maximum allele frequency threshold. Must be in the range [0.0, 1.0].
        Default is 0.01.
    cadd_scores_path : Optional[Path]
        Path to a CADD Phred score reference file. When None, CADD scores are
        not incorporated into composite ranking.
    revel_scores_path : Optional[Path]
        Path to a REVEL score reference file. When None, REVEL scores are not
        incorporated into composite ranking.
    spliceai_scores_path : Optional[Path]
        Path to a SpliceAI score TSV reference file. When None, SpliceAI
        scores are not incorporated into composite ranking. Mutually
        exclusive with ``spliceai_db_path``.
    spliceai_db_path : Optional[Path]
        Path to a SpliceAI SQLite database (OpenCRAVAT format). When set,
        the pipeline queries precomputed delta scores directly from the
        database. Mutually exclusive with ``spliceai_scores_path``.
    batch_size : int
        Number of variants processed per batch during vectorized score
        normalization. Must be in the range [1_000, 100_000]. Default is
        10_000.
    spliceai_from_gnomad : bool
        Use the SpliceAI maximum delta score that gnomAD v4 carries on its
        site records when no SpliceAI file or database is configured. Needs
        remote gnomAD frequencies; variants absent from gnomAD get no score.
        Illumina's terms for SpliceAI scores apply. Default is False.

    Raises
    ------
    ValueError
        If ``max_allele_frequency`` is outside the range [0.0, 1.0].
    ValueError
        If ``batch_size`` is outside the range [1_000, 100_000].
    """

    max_allele_frequency: float = 0.01
    cadd_scores_path: Path | None = None
    revel_scores_path: Path | None = None
    spliceai_scores_path: Path | None = None
    spliceai_db_path: Path | None = None
    batch_size: int = 10_000
    spliceai_from_gnomad: bool = False

    def __post_init__(self) -> None:
        if not (0.0 <= self.max_allele_frequency <= 1.0):
            raise ValueError(
                f"max_allele_frequency must be between 0.0 and 1.0, "
                f"got {self.max_allele_frequency}"
            )
        if not (1_000 <= self.batch_size <= 100_000):
            raise ValueError(
                f"batch_size must be between 1000 and 100000, got {self.batch_size}"
            )
        if self.spliceai_scores_path and self.spliceai_db_path:
            raise ValueError(
                "Cannot configure both spliceai_scores_path (TSV) and "
                "spliceai_db_path (SQLite). Choose one SpliceAI backend."
            )


@dataclass(frozen=True)
class ReportConfig:
    """Configuration for report generation.

    Parameters
    ----------
    output_format : str
        Desired output format for the final report. Accepts "json",
        "csv", "pdf", "vcf", "clinical-pdf", "clinical-html", or
        "clinical-docx". Default is ``"json"``.
    """

    output_format: Literal[
        "json",
        "csv",
        "pdf",
        "vcf",
        "clinical-pdf",
        "clinical-html",
        "clinical-docx",
    ] = "json"


@dataclass(frozen=True)
class MissingDataConfig:
    """Configuration for missing data handling behavior.

    Parameters
    ----------
    warning_threshold : int
        Maximum number of ``MissingDataWarning`` events allowed before the
        pipeline emits a summary warning. The summary includes the total count
        of missing-data events and the reference sources that contributed.
        Default is 1000.
    """

    warning_threshold: int = 1000


@dataclass(frozen=True)
class InheritanceConfig:
    """Configuration for trio-based inheritance pattern classification.

    Parameters
    ----------
    proband : str
        Proband sample name.
    mother : str
        Mother sample name.
    father : str
        Father sample name.
    patterns : list[str]
        Inheritance patterns to evaluate. Defaults to all supported.

    Raises
    ------
    ValueError
        If any sample name is empty, patterns list is empty, or any
        pattern is not in the supported set.
    """

    proband: str
    mother: str
    father: str
    patterns: list[str] = field(
        default_factory=lambda: [
            "de_novo",
            "dominant",
            "recessive",
            "compound_het",
            "x_linked",
        ]
    )

    SUPPORTED_PATTERNS: frozenset[str] = field(
        default=frozenset(
            {
                "de_novo",
                "dominant",
                "recessive",
                "compound_het",
                "x_linked",
            }
        ),
        init=False,
        repr=False,
    )

    def __post_init__(self) -> None:
        if not self.proband:
            raise ValueError("proband sample name is required")
        if not self.mother:
            raise ValueError("mother sample name is required")
        if not self.father:
            raise ValueError("father sample name is required")
        if not self.patterns:
            raise ValueError("at least one inheritance pattern is required")
        for pattern in self.patterns:
            if pattern not in self.SUPPORTED_PATTERNS:
                raise ValueError(
                    f"unsupported pattern '{pattern}'. "
                    f"Valid: {sorted(self.SUPPORTED_PATTERNS)}"
                )


@dataclass(frozen=True)
class RegionFilterConfig:
    """Configuration for BED-based region filtering.

    Parameters
    ----------
    bed_path : Path
        Path to a BED file defining target genomic intervals.
    """

    bed_path: Path


@dataclass(frozen=True)
class SampleConfig:
    """Configuration for sample extraction from multi-sample VCFs.

    Parameters
    ----------
    sample_name : str
        Name of the sample to extract from the VCF.
    min_gq : int | None
        Minimum genotype quality threshold. Variants with GQ below
        this value are excluded. Must be in range [0, 99].
        Defaults to None (no GQ filtering).

    Raises
    ------
    ValueError
        If min_gq is not None and outside range [0, 99].
    """

    sample_name: str
    min_gq: int | None = None

    def __post_init__(self) -> None:
        if self.min_gq is not None and not (0 <= self.min_gq <= 99):
            raise ValueError(f"min_gq must be between 0 and 99, got {self.min_gq}")


@dataclass(frozen=True)
class GeneFilterConfig:
    """Configuration for gene-list-based variant filtering.

    Parameters
    ----------
    gene_list_path : Path
        Path to a plain text file containing one gene symbol per line.
    """

    gene_list_path: Path


@dataclass(frozen=True)
class ClinicalReportConfig:
    """Configuration for clinical report generation.

    Parameters
    ----------
    patient_id : str
        Patient identifier (required, non-empty).
    panel_name : str
        Gene panel name (required, non-empty).
    output_format : Literal[
        "clinical-pdf", "clinical-html", "clinical-docx"
    ]
        Target output format for the clinical report.
    report_template : str
        Report template name. Default is "standard".

    Raises
    ------
    ValueError
        If patient_id or panel_name is empty or whitespace-only.
    """

    patient_id: str
    panel_name: str
    output_format: Literal["clinical-pdf", "clinical-html", "clinical-docx"]
    report_template: str = "standard"

    def __post_init__(self) -> None:
        if not self.patient_id or not self.patient_id.strip():
            raise ValueError("patient_id is required and must be non-empty")
        if not self.panel_name or not self.panel_name.strip():
            raise ValueError("panel_name is required and must be non-empty")


@dataclass(frozen=True)
class PipelineConfig:
    """Top-level pipeline configuration aggregating all sub-configs.

    Parameters
    ----------
    vcf_path : Path
        Path to the input VCF file (``.vcf`` or ``.vcf.gz``).
    output_path : Path
        Path where the output report file will be written.
    quality_filter : QualityFilterConfig
        Quality filtering settings. Defaults to standard thresholds.
    annotation : AnnotationConfig
        Annotation engine settings including reference file paths.
    prioritization : PrioritizationConfig
        Prioritization engine settings for frequency filtering and scoring.
    report : ReportConfig
        Report generation format settings.
    missing_data : MissingDataConfig
        Missing data handling and warning threshold settings.
    gene_filter : GeneFilterConfig | None
        Gene list filtering settings. When None, gene filtering is disabled
        and the annotated stream passes directly to prioritization.
    secondary_findings : bool
        When True, variants in ACMG SF genes bypass the gene list filter and
        are marked ``secondary_finding`` (shown in JSON output).
    """

    vcf_path: Path
    output_path: Path
    quality_filter: QualityFilterConfig = field(default_factory=QualityFilterConfig)
    annotation: AnnotationConfig | None = None
    prioritization: PrioritizationConfig = field(default_factory=PrioritizationConfig)
    report: ReportConfig = field(default_factory=ReportConfig)
    missing_data: MissingDataConfig = field(default_factory=MissingDataConfig)
    gene_filter: GeneFilterConfig | None = field(default=None)
    region_filter: RegionFilterConfig | None = field(default=None)
    sample: SampleConfig | None = field(default=None)
    inheritance: InheritanceConfig | None = field(default=None)
    clinical_report: ClinicalReportConfig | None = field(default=None)
    use_bundles: bool = False
    use_disease_thresholds: bool = False
    genome_build: str = "grch38"
    api: object | None = field(default=None)
    knowledge: KnowledgeBaseConfig | None = field(default=None)
    sv_vcf_path: Path | None = None
    mito: MitoConfig | None = field(default=None)
    remote: RemoteTabixConfig | None = field(default=None)
    qc: QCConfig | None = field(default=None)
    secondary_findings: bool = False

    def __post_init__(self) -> None:
        fmt = self.report.output_format
        if fmt.startswith("clinical-") and self.clinical_report is None:
            raise ValueError(
                f"clinical_report config is required when "
                f"report.output_format is '{fmt}'"
            )
