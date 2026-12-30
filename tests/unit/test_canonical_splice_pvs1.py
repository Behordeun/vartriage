"""PVS1 for canonical +/-1 and +/-2 splice-site variants.

These tests cover the null-variant rule, which applies when the exon-skipping
decision tree is switched off. The tree has its own tests.
"""

from __future__ import annotations

import pytest

from vartriage.annotation.transcript_index import TranscriptCDSIndex
from vartriage.classification.acmg import ACMGClassifier
from vartriage.models.variant import (
    AnnotatedVariant,
    EvidenceTag,
    FunctionalConsequence,
    ScoredVariant,
    Variant,
)

# Two CDS exons, 0-based half-open: [0, 100) and [200, 300). The intron is
# [100, 200), so the canonical bases are 0-based 100, 101 and 198, 199, which
# are 1-based VCF positions 101, 102 and 199, 200.
CANONICAL_POSITIONS = (101, 102, 199, 200)
NON_CANONICAL_POSITIONS = (99, 100, 103, 198, 201)


def _index() -> TranscriptCDSIndex:
    index = TranscriptCDSIndex()
    index.add_cds_exon("t1", "GENE", "chr1", 0, 100, "+", 0)
    index.add_cds_exon("t1", "GENE", "chr1", 200, 300, "+", 0)
    index.finalize()
    return index


def _splice(
    pos: int, spliceai: float | None = None, gene: str = "GENE"
) -> ScoredVariant:
    annotated = AnnotatedVariant(
        variant=Variant("chr1", pos, None, "A", "T", 99.0, "PASS", {}),
        consequence=FunctionalConsequence.SPLICE_SITE,
        gene_name=gene,
    )
    return ScoredVariant(annotated=annotated, spliceai_score=spliceai)


def _tags(classifier: ACMGClassifier, variant: ScoredVariant) -> set[EvidenceTag]:
    return set(next(iter(classifier.classify(iter([variant])))).evidence_tags)


@pytest.mark.parametrize("pos", CANONICAL_POSITIONS)
def test_index_finds_canonical_intronic_positions(pos: int) -> None:
    assert _index().is_canonical_splice("GENE", "chr1", pos - 1, pos)


@pytest.mark.parametrize("pos", NON_CANONICAL_POSITIONS)
def test_index_rejects_exonic_and_deeper_intronic_positions(pos: int) -> None:
    assert not _index().is_canonical_splice("GENE", "chr1", pos - 1, pos)


def test_index_ignores_other_genes_and_chromosomes() -> None:
    index = _index()

    assert not index.is_canonical_splice("OTHER", "chr1", 100, 101)
    assert not index.is_canonical_splice("GENE", "chr2", 100, 101)


def test_canonical_splice_in_lof_gene_gets_very_strong_pvs1_without_spliceai() -> None:
    classifier = ACMGClassifier(
        nmd_lookup=_index(),
        lof_gene_list=frozenset({"GENE"}),
        splice_decision_tree=False,
    )

    tags = _tags(classifier, _splice(101, spliceai=None))

    assert EvidenceTag.PVS1 in tags, "canonical +1 is a null variant"
    assert EvidenceTag.PVS1_STRONG not in tags, "one PVS1 strength per variant"


def test_canonical_splice_outside_lof_genes_gets_strong_pvs1() -> None:
    classifier = ACMGClassifier(nmd_lookup=_index(), lof_gene_list=frozenset({"X"}))

    tags = _tags(classifier, _splice(200, spliceai=0.05))

    assert EvidenceTag.PVS1_STRONG in tags
    assert EvidenceTag.PVS1 not in tags


def test_non_canonical_splice_window_variant_keeps_the_spliceai_rule() -> None:
    classifier = ACMGClassifier(nmd_lookup=_index(), lof_gene_list=frozenset({"GENE"}))

    low = _tags(classifier, _splice(100, spliceai=0.3))
    high = _tags(classifier, _splice(100, spliceai=0.9))

    assert EvidenceTag.PVS1 not in low and EvidenceTag.PVS1_STRONG not in low
    assert EvidenceTag.PVS1 in high


def test_rule_can_be_switched_off() -> None:
    classifier = ACMGClassifier(
        nmd_lookup=_index(),
        lof_gene_list=frozenset({"GENE"}),
        canonical_splice_pvs1=False,
    )

    tags = _tags(classifier, _splice(101, spliceai=None))

    assert EvidenceTag.PVS1 not in tags and EvidenceTag.PVS1_STRONG not in tags


def test_without_transcript_structure_the_spliceai_rule_applies() -> None:
    classifier = ACMGClassifier(lof_gene_list=frozenset({"GENE"}))

    tags = _tags(classifier, _splice(101, spliceai=None))

    assert EvidenceTag.PVS1 not in tags and EvidenceTag.PVS1_STRONG not in tags


@pytest.mark.parametrize("pos", CANONICAL_POSITIONS)
def test_every_canonical_position_keeps_very_strong_pvs1_next_to_the_last_exon(
    pos: int,
) -> None:
    # The intron here borders the last exon, which the nonsense and frameshift
    # path would downgrade for NMD escape. The canonical rule applies no NMD
    # downgrade, so both ends of the intron must get the same strength.
    classifier = ACMGClassifier(
        nmd_lookup=_index(),
        lof_gene_list=frozenset({"GENE"}),
        splice_decision_tree=False,
    )

    tags = _tags(classifier, _splice(pos, spliceai=None))

    assert EvidenceTag.PVS1 in tags, f"position {pos} should get Very Strong PVS1"
    assert EvidenceTag.PVS1_STRONG not in tags


class _EscapeZoneOnlyLookup:
    """A custom NMD lookup written before is_canonical_splice existed."""

    def escape_zone(self, gene_name: str, chrom: str, pos: int) -> None:
        return None


def test_custom_lookup_without_canonical_support_falls_back_to_spliceai() -> None:
    classifier = ACMGClassifier(
        nmd_lookup=_EscapeZoneOnlyLookup(),  # type: ignore[arg-type]
        lof_gene_list=frozenset({"GENE"}),
    )

    without_score = _tags(classifier, _splice(101, spliceai=None))
    with_score = _tags(classifier, _splice(101, spliceai=0.9))

    assert EvidenceTag.PVS1 not in without_score
    assert EvidenceTag.PVS1 in with_score, "the SpliceAI rule still applies"


def test_index_that_was_never_finalized_still_finds_canonical_positions() -> None:
    index = TranscriptCDSIndex()
    # Added out of genomic order, as a transcript-ordered GTF would on the
    # minus strand, and finalize() is never called.
    index.add_cds_exon("t1", "GENE", "chr1", 200, 300, "-", 0)
    index.add_cds_exon("t1", "GENE", "chr1", 0, 100, "-", 0)

    assert index.is_canonical_splice("GENE", "chr1", 100, 101)
    assert not index.is_canonical_splice("GENE", "chr1", 150, 151)
