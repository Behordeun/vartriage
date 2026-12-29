"""PVS1 for canonical +/-1 and +/-2 splice-site variants."""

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
    classifier = ACMGClassifier(nmd_lookup=_index(), lof_gene_list=frozenset({"GENE"}))

    tags = _tags(classifier, _splice(101, spliceai=None))

    assert EvidenceTag.PVS1 in tags, "canonical +1 is a null variant"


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

    assert EvidenceTag.PVS1 not in tags
