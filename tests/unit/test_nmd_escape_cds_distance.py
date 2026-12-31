"""The PVS1 NMD-escape rule measures the 50-nt window along the CDS.

A stop codon within 50 coding bases of the last exon-exon junction escapes
nonsense-mediated decay. The window is counted in coding bases, so it does not
stretch across the last intron, and a short penultimate exon carries it into
the exon before. VCF positions are 1-based and the transcript index is
0-based, so these tests pin the exact boundary bases on both strands.
"""

from __future__ import annotations

import pytest

from vartriage.annotation.transcript_index import TranscriptCDSIndex
from vartriage.classification.acmg import ACMGClassifier
from vartriage.knowledge.models import GeneConstraint, GeneContext
from vartriage.models.variant import (
    AnnotatedVariant,
    EvidenceTag,
    FunctionalConsequence,
    ScoredVariant,
    Variant,
)

_LOF_INTOLERANT = GeneConstraint(pli=0.99, loeuf=0.1, mis_z=1.0)

# 0-based half-open CDS exons. On the plus strand the last exon is the
# highest; on the minus strand it is the lowest. Introns are long, so a
# genomic distance to the junction would never fall within 50 nt.
_THREE_EXONS = [(0, 100), (1000, 1100), (5000, 5100)]
# The penultimate exon is 20 nt, so the window reaches 30 nt into exon one.
_SHORT_PENULTIMATE = [(0, 100), (1000, 1020), (5000, 5100)]


def _index(exons: list[tuple[int, int]], strand: str) -> TranscriptCDSIndex:
    index = TranscriptCDSIndex()
    for start, end in exons:
        index.add_cds_exon("t1", "GENE", "chr1", start, end, strand, 0)
    index.finalize()
    return index


def _pvs1_strength(
    index: TranscriptCDSIndex,
    vcf_pos: int,
    *,
    ref: str = "C",
    alt: str = "T",
    consequence: FunctionalConsequence = FunctionalConsequence.NONSENSE,
) -> EvidenceTag:
    classifier = ACMGClassifier(nmd_lookup=index, lof_gene_list=frozenset({"GENE"}))
    variant = ScoredVariant(
        annotated=AnnotatedVariant(
            variant=Variant("chr1", vcf_pos, None, ref, alt, 99.0, "PASS", {}),
            consequence=consequence,
            gene_name="GENE",
            gene_context=GeneContext(
                disease_associations=(), constraint=_LOF_INTOLERANT
            ),
        )
    )
    tags, _ = classifier._assign_tags(variant)
    pvs1 = {EvidenceTag.PVS1, EvidenceTag.PVS1_STRONG} & tags
    assert len(pvs1) == 1, (
        f"expected one PVS1 strength, got {sorted(t.value for t in tags)}"
    )
    return pvs1.pop()


@pytest.mark.parametrize(
    ("vcf_pos", "expected", "why"),
    [
        (1100, EvidenceTag.PVS1_STRONG, "last base of the penultimate exon, 1 nt away"),
        (1051, EvidenceTag.PVS1_STRONG, "50 nt before the junction"),
        (1050, EvidenceTag.PVS1, "51 nt before the junction"),
        (50, EvidenceTag.PVS1, "far upstream in the first exon"),
    ],
)
def test_plus_strand_window_is_counted_in_coding_bases(
    vcf_pos: int, expected: EvidenceTag, why: str
) -> None:
    assert _pvs1_strength(_index(_THREE_EXONS, "+"), vcf_pos) is expected, why


@pytest.mark.parametrize(
    ("vcf_pos", "expected", "why"),
    [
        (1001, EvidenceTag.PVS1_STRONG, "last base of the penultimate exon, 1 nt away"),
        (1050, EvidenceTag.PVS1_STRONG, "50 nt before the junction"),
        (1051, EvidenceTag.PVS1, "51 nt before the junction"),
    ],
)
def test_minus_strand_window_is_counted_in_coding_bases(
    vcf_pos: int, expected: EvidenceTag, why: str
) -> None:
    assert _pvs1_strength(_index(_THREE_EXONS, "-"), vcf_pos) is expected, why


@pytest.mark.parametrize(
    ("vcf_pos", "expected"),
    [(71, EvidenceTag.PVS1_STRONG), (70, EvidenceTag.PVS1)],
)
def test_window_continues_past_a_short_penultimate_exon(
    vcf_pos: int, expected: EvidenceTag
) -> None:
    # 20 nt of exon two plus 30 nt of exon one: 0-based 70 is 50 nt away.
    assert _pvs1_strength(_index(_SHORT_PENULTIMATE, "+"), vcf_pos) is expected


def test_frameshift_deletion_is_placed_at_its_first_deleted_base() -> None:
    # The VCF anchor (1-based 1050) is 51 nt from the junction and unchanged.
    # The first deleted base, 1-based 1051, is 50 nt away, so NMD is escaped.
    strength = _pvs1_strength(
        _index(_THREE_EXONS, "+"),
        1050,
        ref="AC",
        alt="A",
        consequence=FunctionalConsequence.FRAMESHIFT,
    )
    assert strength is EvidenceTag.PVS1_STRONG


def test_last_exon_variant_still_escapes_decay() -> None:
    assert _pvs1_strength(_index(_THREE_EXONS, "+"), 5060) is EvidenceTag.PVS1_STRONG


def test_zone_counts_upstream_distance_across_exons() -> None:
    zone = _index(_SHORT_PENULTIMATE, "+").escape_zone("GENE", "chr1", 70)
    assert zone is not None
    assert zone.is_near_last_junction(1019), "last base of the penultimate exon"
    assert zone.is_near_last_junction(70), "50 nt away once exon two is counted"
    assert not zone.is_near_last_junction(69), "51 nt away"
    assert not zone.is_near_last_junction(500), "intronic positions are not in the CDS"
