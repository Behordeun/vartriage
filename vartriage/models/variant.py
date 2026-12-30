"""Core data models for variant representation and classification.

Immutable dataclasses and enums used from VCF parsing through
ACMG/AMP classification.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import TYPE_CHECKING, Any

from vartriage.models.resolution import ResolutionState

if TYPE_CHECKING:
    from vartriage.knowledge.models import GeneContext


class FunctionalConsequence(Enum):
    """Predicted biological effect of a variant on gene function.

    Members are ordered by severity (highest first). When a variant overlaps
    multiple transcripts with different consequences, the pipeline assigns the
    most severe value according to this ordering.

    Attributes
    ----------
    FRAMESHIFT : str
        Insertion or deletion that shifts the reading frame.
    NONSENSE : str
        Premature stop codon introduction.
    SPLICE_SITE : str
        Variant within 2 bases of an exon-intron junction.
    MISSENSE : str
        Single amino acid substitution.
    IN_FRAME_INSERTION : str
        Insertion that preserves the reading frame.
    IN_FRAME_DELETION : str
        Deletion that preserves the reading frame.
    SYNONYMOUS : str
        Codon change with no amino acid change.
    INTERGENIC : str
        Variant falls outside any known coding region.
    """

    FRAMESHIFT = "Frameshift"
    NONSENSE = "Nonsense"
    SPLICE_SITE = "Splice_Site"
    MISSENSE = "Missense"
    IN_FRAME_INSERTION = "In_Frame_Insertion"
    IN_FRAME_DELETION = "In_Frame_Deletion"
    STOP_LOSS = "Stop_Loss"
    SYNONYMOUS = "Synonymous"
    INTERGENIC = "Intergenic"


# Severity ordering: index 0 is most severe.
CONSEQUENCE_SEVERITY_ORDER: list[FunctionalConsequence] = [
    FunctionalConsequence.FRAMESHIFT,
    FunctionalConsequence.NONSENSE,
    FunctionalConsequence.SPLICE_SITE,
    FunctionalConsequence.MISSENSE,
    FunctionalConsequence.IN_FRAME_INSERTION,
    FunctionalConsequence.IN_FRAME_DELETION,
    FunctionalConsequence.STOP_LOSS,
    FunctionalConsequence.SYNONYMOUS,
    FunctionalConsequence.INTERGENIC,
]


class ClinVarAssertion(Enum):
    """ClinVar clinical significance categories.

    Attributes
    ----------
    PATHOGENIC : str
        Variant is pathogenic.
    LIKELY_PATHOGENIC : str
        Variant is likely pathogenic.
    VUS : str
        Variant of uncertain significance.
    LIKELY_BENIGN : str
        Variant is likely benign.
    BENIGN : str
        Variant is benign.
    """

    PATHOGENIC = "Pathogenic"
    LIKELY_PATHOGENIC = "Likely_Pathogenic"
    VUS = "VUS"
    LIKELY_BENIGN = "Likely_Benign"
    BENIGN = "Benign"


class ClinVarReviewStatus(Enum):
    """ClinVar review-status tiers used to modulate PP5 strength.

    Maps the ClinVar ``review_status`` string onto the levels that matter
    for evidence weighting: an expert-panel assertion carries more weight
    than a single-submitter one, and an assertion with no criteria does
    not support PP5 at all.

    Attributes
    ----------
    EXPERT_PANEL : str
        Reviewed by an expert panel. Upgrades PP5 to Strong.
    MULTIPLE_NO_CONFLICTS : str
        Criteria provided, multiple submitters, no conflicts. PP5 supporting.
    SINGLE_SUBMITTER : str
        Criteria provided, single submitter. PP5 supporting.
    NO_CRITERIA : str
        No assertion criteria provided. PP5 does not fire.
    CONFLICTING : str
        Criteria provided, conflicting interpretations. PP5 does not fire.
    """

    EXPERT_PANEL = "reviewed_by_expert_panel"
    MULTIPLE_NO_CONFLICTS = "criteria_provided_multiple_submitters_no_conflicts"
    SINGLE_SUBMITTER = "criteria_provided_single_submitter"
    NO_CRITERIA = "no_assertion_criteria_provided"
    CONFLICTING = "criteria_provided_conflicting_interpretations"


class ACMGClassification(Enum):
    """Final ACMG/AMP 2015 classification for a variant.

    In v0.x, only PATHOGENIC, LIKELY_PATHOGENIC, and VUS are produced.
    LIKELY_BENIGN and BENIGN exist for forward compatibility but the
    current rules don't assign benign evidence tags yet.
    """

    PATHOGENIC = "Pathogenic"
    LIKELY_PATHOGENIC = "Likely_Pathogenic"
    VUS = "VUS"
    LIKELY_BENIGN = "Likely_Benign"
    BENIGN = "Benign"


# Classification severity ordering: index 0 is most severe.
# Used by cohort aggregation and gene burden to resolve the
# most clinically significant classification across samples.
CLASSIFICATION_SEVERITY_ORDER: list[ACMGClassification] = [
    ACMGClassification.PATHOGENIC,
    ACMGClassification.LIKELY_PATHOGENIC,
    ACMGClassification.VUS,
    ACMGClassification.LIKELY_BENIGN,
    ACMGClassification.BENIGN,
]


class EvidenceTag(Enum):
    """ACMG/AMP evidence tags assigned during classification.

    Each tag corresponds to a specific criterion from the ACMG/AMP 2015
    guidelines, with an associated strength tier defined in
    ``EVIDENCE_STRENGTH_MAP``.

    Attributes
    ----------
    PVS1 : str
        Very Strong evidence: null variant (nonsense or frameshift).
    PM2 : str
        Supporting evidence (ClinGen SVI 2020): absent or rare in population controls.
    PP3 : str
        Supporting evidence: computational pathogenicity prediction.
    PP5 : str
        Supporting evidence: reputable clinical source (ClinVar).
    """

    # Pathogenic evidence
    PVS1 = "PVS1"
    PVS1_STRONG = "PVS1_Strong"
    PVS1_MODERATE = "PVS1_Moderate"
    PS1 = "PS1"
    PM1 = "PM1"
    PM2 = "PM2"
    PM4 = "PM4"
    PM5 = "PM5"
    PP3 = "PP3"
    PP3_MODERATE = "PP3_Moderate"
    PP3_STRONG = "PP3_Strong"
    PP5 = "PP5"
    PP5_STRONG = "PP5_Strong"

    # Benign evidence
    BA1 = "BA1"
    BS1 = "BS1"
    BS2 = "BS2"
    BP1 = "BP1"
    BP3 = "BP3"
    BP4 = "BP4"
    BP4_MODERATE = "BP4_Moderate"
    BP7 = "BP7"


class EvidenceStrength(Enum):
    """ACMG evidence strength tiers used in combining rules.

    Attributes
    ----------
    VERY_STRONG : str
        Very strong level of evidence.
    STRONG : str
        Strong level of evidence.
    MODERATE : str
        Moderate level of evidence.
    SUPPORTING : str
        Supporting level of evidence.
    """

    STANDALONE = "Standalone"
    VERY_STRONG = "Very_Strong"
    STRONG = "Strong"
    MODERATE = "Moderate"
    SUPPORTING = "Supporting"


EVIDENCE_STRENGTH_MAP: dict[EvidenceTag, EvidenceStrength] = {
    # Pathogenic evidence
    EvidenceTag.PVS1: EvidenceStrength.VERY_STRONG,
    EvidenceTag.PVS1_STRONG: EvidenceStrength.STRONG,
    EvidenceTag.PVS1_MODERATE: EvidenceStrength.MODERATE,
    EvidenceTag.PS1: EvidenceStrength.STRONG,
    EvidenceTag.PM1: EvidenceStrength.MODERATE,
    # PM2 (absence/rarity) is applied at Supporting per ClinGen SVI 2020:
    # absence from population databases is weak standalone evidence, and in an
    # Expert Panel cohort it fires on the large majority of variants, so it
    # carries Supporting weight rather than Moderate.
    EvidenceTag.PM2: EvidenceStrength.SUPPORTING,
    EvidenceTag.PM4: EvidenceStrength.MODERATE,
    EvidenceTag.PM5: EvidenceStrength.MODERATE,
    EvidenceTag.PP3: EvidenceStrength.SUPPORTING,
    EvidenceTag.PP3_MODERATE: EvidenceStrength.MODERATE,
    EvidenceTag.PP3_STRONG: EvidenceStrength.STRONG,
    EvidenceTag.PP5: EvidenceStrength.SUPPORTING,
    EvidenceTag.PP5_STRONG: EvidenceStrength.STRONG,
    # Benign evidence
    EvidenceTag.BA1: EvidenceStrength.STANDALONE,
    EvidenceTag.BS1: EvidenceStrength.STRONG,
    EvidenceTag.BS2: EvidenceStrength.STRONG,
    EvidenceTag.BP1: EvidenceStrength.SUPPORTING,
    EvidenceTag.BP3: EvidenceStrength.SUPPORTING,
    EvidenceTag.BP4: EvidenceStrength.SUPPORTING,
    EvidenceTag.BP4_MODERATE: EvidenceStrength.MODERATE,
    EvidenceTag.BP7: EvidenceStrength.SUPPORTING,
}
"""Mapping of evidence tags to their strength tiers.

Used by the ACMG combining rules to determine final classification
based on accumulated evidence.
"""


@dataclass(frozen=True, slots=True)
class Variant:
    """Raw variant record from VCF parsing.

    Parameters
    ----------
    chrom : str
        Chromosome name (e.g., "chr1", "1").
    pos : int
        1-based genomic position.
    id : Optional[str]
        Variant identifier or None if missing.
    ref : str
        Reference allele.
    alt : str
        Alternate allele (single ALT; multiallelic split upstream).
    qual : Optional[float]
        Phred-scaled quality score or None if missing.
    filter_status : str
        FILTER field value (e.g., "PASS", ".", "LowQual").
    info : dict[str, Any]
        INFO field key-value pairs.
    """

    chrom: str
    pos: int
    id: str | None
    ref: str
    alt: str
    qual: float | None
    filter_status: str
    info: dict[str, Any] = field(default_factory=dict)


class Zygosity(Enum):
    """Genotype zygosity state for a variant in a specific sample."""

    HETEROZYGOUS = "Heterozygous"
    HOMOZYGOUS_ALT = "Homozygous_Alt"
    HEMIZYGOUS = "Hemizygous"
    UNKNOWN = "Unknown"


@dataclass(frozen=True, slots=True)
class VariantQualityMetrics:
    """Per-variant sequencing quality metrics from VCF FORMAT fields."""

    depth: int | None = None
    genotype_quality: int | None = None
    allele_balance: float | None = None
    is_low_confidence: bool = False


@dataclass(frozen=True, slots=True)
class PopulationFrequencies:
    """Per-population gnomAD allele frequencies."""

    global_af: float | None = None
    afr: float | None = None
    amr: float | None = None
    asj: float | None = None
    eas: float | None = None
    fin: float | None = None
    nfe: float | None = None
    sas: float | None = None
    hom_count: int | None = None

    @property
    def max_population_af(self) -> float | None:
        """Highest frequency across all population subgroups."""
        values = [
            v
            for v in (
                self.afr,
                self.amr,
                self.asj,
                self.eas,
                self.fin,
                self.nfe,
                self.sas,
            )
            if v is not None
        ]
        if values:
            return max(values)
        return self.global_af

    def any_exceeds(self, threshold: float) -> bool:
        """True if any population-specific AF exceeds the threshold."""
        max_af = self.max_population_af
        return max_af is not None and max_af > threshold

    def all_below(self, threshold: float) -> bool:
        """True if ALL population AFs are strictly below threshold (or None).

        Uses >= to reject: a value AT the threshold is NOT below it.
        This matches the global AF path which uses `af < threshold`.
        """
        for af in (
            self.afr,
            self.amr,
            self.asj,
            self.eas,
            self.fin,
            self.nfe,
            self.sas,
            self.global_af,
        ):
            if af is not None and af >= threshold:
                return False
        return True


@dataclass(frozen=True, slots=True)
class ProteinChange:
    """Amino acid substitution from codon-level resolution.

    Parameters
    ----------
    gene_name : str
        Gene symbol where the substitution occurs.
    position : int
        1-based amino acid position in the protein.
    reference_aa : str
        Single-letter reference amino acid.
    altered_aa : str
        Single-letter alternate amino acid ("*" for stop-gain).
    """

    gene_name: str
    position: int
    reference_aa: str
    altered_aa: str

    @property
    def hgvs_p(self) -> str:
        """HGVS-style protein notation (e.g., p.R123H)."""
        return f"p.{self.reference_aa}{self.position}{self.altered_aa}"


@dataclass(frozen=True, slots=True)
class AnnotatedVariant:
    """Variant enriched with functional and population annotations.

    Parameters
    ----------
    variant : Variant
        Original variant record.
    consequence : FunctionalConsequence
        Most severe predicted functional effect.
    allele_frequency : Optional[float]
        gnomAD population frequency (0.0-1.0) or None if unknown.
    clinvar_assertion : Optional[ClinVarAssertion]
        ClinVar clinical significance or None if not found.
    frequency_unknown : bool
        True if variant was queried and confirmed absent from gnomAD.
        False if frequency database was unconsulted, lookup failed, or observed.
    clinvar_unknown : bool
        True if variant was absent from ClinVar.
    gene_name : Optional[str]
        Gene symbol from consequence annotation, or None for intergenic variants.
    protein_change : Optional[ProteinChange]
        Amino acid substitution from codon resolution, or None if not a
        coding SNV or resolution failed.
    frequency_state : Optional[ResolutionState]
        Tri-state lookup outcome (FOUND, CONFIRMED_ABSENT, LOOKUP_FAILED),
        or None if unconsulted.
    population_frequency_state : Optional[ResolutionState]
        Outcome of the per-population gnomAD lookup, or None when the
        frequency backend has no per-population lookup or the frequency came
        from HelixMTdb. LOOKUP_FAILED means ``population_frequencies`` is
        None because the remote query failed, not because gnomAD lacks the
        variant.
    secondary_finding : bool
        True when ``--secondary-findings`` is active and the gene is on the
        ACMG SF list.
    gnomad_spliceai_ds_max : Optional[float]
        SpliceAI maximum delta score read from the gnomAD record of this
        variant, or None when the variant is absent from gnomAD, the record
        carries no score, or frequencies did not come from remote gnomAD.
        Used as the SpliceAI score only when
        ``PrioritizationConfig.spliceai_from_gnomad`` is set.
    """

    variant: Variant
    consequence: FunctionalConsequence
    allele_frequency: float | None = None
    clinvar_assertion: ClinVarAssertion | None = None
    clinvar_review_status: ClinVarReviewStatus | None = None
    frequency_unknown: bool = False
    clinvar_unknown: bool = False
    gene_name: str | None = None
    population_frequencies: PopulationFrequencies | None = None
    zygosity: Zygosity = Zygosity.UNKNOWN
    quality_metrics: VariantQualityMetrics | None = None
    gene_context: GeneContext | None = None
    protein_change: ProteinChange | None = None
    frequency_state: ResolutionState | None = None
    population_frequency_state: ResolutionState | None = None
    secondary_finding: bool = False
    gnomad_spliceai_ds_max: float | None = None


@dataclass(frozen=True, slots=True)
class ScoredVariant:
    """Annotated variant with pathogenicity scores attached.

    Parameters
    ----------
    annotated : AnnotatedVariant
        Fully annotated variant.
    cadd_phred : Optional[float]
        Raw CADD Phred score (0-99+).
    cadd_normalized : Optional[float]
        CADD normalized to 0.0-1.0 scale.
    revel_score : Optional[float]
        REVEL score (0.0-1.0).
    spliceai_score : Optional[float]
        SpliceAI delta score (0.0-1.0) predicting splice-disrupting
        effects. None when SpliceAI is not configured or the variant
        has no lookup match.
    composite_rank : Optional[float]
        Weighted composite rank derived from available scores using
        dynamic proportional weight redistribution.
    """

    annotated: AnnotatedVariant
    cadd_phred: float | None = None
    cadd_normalized: float | None = None
    revel_score: float | None = None
    spliceai_score: float | None = None
    composite_rank: float | None = None
    prioritization_score: float | None = None

    def __post_init__(self) -> None:
        # Sync: prioritization_score is the canonical field,
        # composite_rank kept for backward compatibility
        if self.prioritization_score is None and self.composite_rank is not None:
            object.__setattr__(self, "prioritization_score", self.composite_rank)
        elif self.composite_rank is None and self.prioritization_score is not None:
            object.__setattr__(self, "composite_rank", self.prioritization_score)


@dataclass(frozen=True, slots=True)
class ClassifiedVariant:
    """Scored variant with ACMG/AMP classification.

    Parameters
    ----------
    scored : ScoredVariant
        Scored variant with pathogenicity rank.
    evidence_tags : frozenset[EvidenceTag]
        Set of ACMG evidence tags assigned.
    classification : ACMGClassification
        Final ACMG/AMP classification result.
    missing_data_sources : frozenset[str]
        Names of data sources unavailable for classification.
    """

    scored: ScoredVariant
    evidence_tags: frozenset[EvidenceTag] = field(default_factory=frozenset)
    classification: ACMGClassification = ACMGClassification.VUS
    missing_data_sources: frozenset[str] = field(default_factory=frozenset)
    has_conflicting_evidence: bool = False
