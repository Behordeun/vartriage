"""PVS1 strength for canonical splice-site variants from exon-skipping geometry."""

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

# One transcript on the plus strand, CDS exons 0-based half-open. Total CDS is
# 1,200 nt, so 10% is 120 nt.
#
#   name  span          length  role
#   A     [0, 300)      300     first exon, holds the start codon
#   B     [1000, 1100)  100     internal, frameshift when skipped
#   C     [2000, 2099)  99      internal, in frame, 8% of the protein
#   D     [3000, 3300)  300     internal, in frame, 25% of the protein
#   E     [4000, 4100)  100     penultimate, frameshift when skipped
#   F     [5000, 5301)  301     last exon, holds the stop codon
PLUS_EXONS = (
    (0, 300),
    (1000, 1100),
    (2000, 2099),
    (3000, 3300),
    (4000, 4100),
    (5000, 5301),
)

# Canonical 1-based VCF positions. The donor side of an exon [s, e) is the two
# intronic bases after it, 0-based e and e+1, which are 1-based e+1 and e+2.
# The acceptor side is the two bases before it, 0-based s-2 and s-1, which are
# 1-based s-1 and s.
A_DONOR = 301
B_ACCEPTOR, B_DONOR = 1000, 1101
C_ACCEPTOR = 2000
D_ACCEPTOR = 3000
E_ACCEPTOR = 4000
F_ACCEPTOR = 5000


def _index(
    exons: tuple[tuple[int, int], ...] = PLUS_EXONS,
    strand: str = "+",
    gene: str = "GENE",
    transcript: str = "t1",
    index: TranscriptCDSIndex | None = None,
) -> TranscriptCDSIndex:
    index = index or TranscriptCDSIndex()
    for start, end in exons:
        index.add_cds_exon(transcript, gene, "chr1", start, end, strand, 0)
    index.finalize()
    return index


def _splice(pos: int, gene: str = "GENE") -> ScoredVariant:
    annotated = AnnotatedVariant(
        variant=Variant("chr1", pos, None, "A", "T", 99.0, "PASS", {}),
        consequence=FunctionalConsequence.SPLICE_SITE,
        gene_name=gene,
    )
    return ScoredVariant(annotated=annotated, spliceai_score=None)


def _pvs1_tags(classifier: ACMGClassifier, variant: ScoredVariant) -> set[EvidenceTag]:
    tags = set(next(iter(classifier.classify(iter([variant])))).evidence_tags)
    return tags & {
        EvidenceTag.PVS1,
        EvidenceTag.PVS1_STRONG,
        EvidenceTag.PVS1_MODERATE,
    }


def _classifier(index: TranscriptCDSIndex, lof_genes: set[str]) -> ACMGClassifier:
    return ACMGClassifier(nmd_lookup=index, lof_gene_list=frozenset(lof_genes))


@pytest.mark.parametrize(
    ("pos", "expected", "reason"),
    [
        (A_DONOR, EvidenceTag.PVS1_MODERATE, "skips the start-codon exon"),
        (B_ACCEPTOR, EvidenceTag.PVS1, "frameshift with 499 nt before the last exon"),
        (B_DONOR, EvidenceTag.PVS1, "same exon from the donor side"),
        (C_ACCEPTOR, EvidenceTag.PVS1_MODERATE, "in frame, 8% of the protein"),
        (D_ACCEPTOR, EvidenceTag.PVS1_STRONG, "in frame, 25% of the protein"),
        (E_ACCEPTOR, EvidenceTag.PVS1_STRONG, "frameshift without NMD, 33% lost"),
        (F_ACCEPTOR, EvidenceTag.PVS1_STRONG, "last exon, 25% of the protein"),
    ],
)
def test_plus_strand_exon_skip_strength_follows_the_tree(
    pos: int, expected: EvidenceTag, reason: str
) -> None:
    classifier = _classifier(_index(), {"GENE"})

    tags = _pvs1_tags(classifier, _splice(pos))

    assert tags == {expected}, f"{reason}: expected exactly {expected.value}"


def test_minus_strand_uses_transcription_order_for_first_and_last_exon() -> None:
    classifier = _classifier(_index(strand="-"), {"GENE"})

    # Highest-coordinate exon is the first in transcription order.
    first = _pvs1_tags(classifier, _splice(F_ACCEPTOR))
    # Lowest-coordinate exon is the last, 300 of 1,200 nt, in frame.
    last = _pvs1_tags(classifier, _splice(A_DONOR))
    # With the order reversed, B sits next to A, which is now the last exon,
    # so no CDS lies between them and a frameshift cannot trigger NMD.
    internal = _pvs1_tags(classifier, _splice(B_ACCEPTOR))

    assert first == {EvidenceTag.PVS1_MODERATE}
    assert last == {EvidenceTag.PVS1_STRONG}
    assert internal == {EvidenceTag.PVS1_STRONG}, (
        "on the minus strand B is next to the last exon, so no window is left"
    )


def test_small_last_exon_is_moderate() -> None:
    index = _index(((0, 300), (1000, 1670), (2000, 2030)), gene="SMALL")
    classifier = _classifier(index, {"SMALL"})

    tags = _pvs1_tags(classifier, _splice(2000, gene="SMALL"))

    assert tags == {EvidenceTag.PVS1_MODERATE}, "30 of 1,000 nt is 3% of the protein"


def test_gene_without_established_lof_mechanism_is_capped_at_strong() -> None:
    classifier = _classifier(_index(), {"OTHER"})

    capped = _pvs1_tags(classifier, _splice(B_ACCEPTOR))
    lower = _pvs1_tags(classifier, _splice(C_ACCEPTOR))

    assert capped == {EvidenceTag.PVS1_STRONG}, "the tree allows Very Strong here"
    assert lower == {EvidenceTag.PVS1_MODERATE}, "the cap never raises a strength"


def test_switching_the_tree_off_restores_the_null_variant_rule() -> None:
    classifier = ACMGClassifier(
        nmd_lookup=_index(),
        lof_gene_list=frozenset({"GENE"}),
        splice_decision_tree=False,
    )

    tags = _pvs1_tags(classifier, _splice(C_ACCEPTOR))

    assert tags == {EvidenceTag.PVS1}


def test_frameshift_needs_more_than_fifty_nt_before_the_last_exon() -> None:
    near = _index(((0, 300), (1000, 1100), (2000, 2050), (3000, 3300)))
    far = _index(((0, 300), (1000, 1100), (2000, 2051), (3000, 3300)))

    at_limit = _pvs1_tags(_classifier(near, {"GENE"}), _splice(B_ACCEPTOR))
    past_limit = _pvs1_tags(_classifier(far, {"GENE"}), _splice(B_ACCEPTOR))

    assert at_limit == {EvidenceTag.PVS1_STRONG}, "50 nt is not more than 50 nt"
    assert past_limit == {EvidenceTag.PVS1}, "51 nt can hold a stop that triggers NMD"


def test_moderate_pvs1_adds_two_points_to_the_total() -> None:
    from vartriage.classification.points import score_points

    moderate = score_points(frozenset({EvidenceTag.PVS1_MODERATE}))
    strong = score_points(frozenset({EvidenceTag.PVS1_STRONG}))

    assert (moderate, strong) == (2, 4)


def test_index_reports_the_geometry_of_the_skipped_exon() -> None:
    geometry = _index().canonical_splice_skip(
        "GENE", "chr1", B_ACCEPTOR - 1, B_ACCEPTOR
    )

    assert geometry is not None
    assert geometry.skipped_exon_length == 100
    assert geometry.total_cds_length == 1200
    assert geometry.downstream_cds_length == 900
    assert geometry.nmd_window_length == 499
    assert not geometry.is_first_exon and not geometry.is_last_exon


def test_index_returns_none_away_from_canonical_sites() -> None:
    index = _index()

    assert index.canonical_splice_skip("GENE", "chr1", 1050, 1051) is None
    assert (
        index.canonical_splice_skip("OTHER", "chr1", B_ACCEPTOR - 1, B_ACCEPTOR) is None
    )


def test_index_uses_the_transcript_with_the_longest_cds() -> None:
    index = _index(((0, 300), (1000, 1100), (2000, 2099)), transcript="short")
    _index(PLUS_EXONS, transcript="long", index=index)

    geometry = index.canonical_splice_skip("GENE", "chr1", B_ACCEPTOR - 1, B_ACCEPTOR)

    assert geometry is not None
    assert geometry.total_cds_length == 1200, (
        "the longer transcript represents the gene"
    )


def test_lookup_without_the_skip_method_keeps_the_null_variant_rule() -> None:
    class _CanonicalOnlyLookup:
        def escape_zone(self, gene_name: str, chrom: str, pos: int) -> None:
            return None

        def is_canonical_splice(
            self, gene_name: str, chrom: str, start: int, end: int
        ) -> bool:
            return True

    classifier = ACMGClassifier(
        nmd_lookup=_CanonicalOnlyLookup(),  # type: ignore[arg-type]
        lof_gene_list=frozenset({"GENE"}),
    )

    assert _pvs1_tags(classifier, _splice(C_ACCEPTOR)) == {EvidenceTag.PVS1}


def _indel(pos: int, ref: str, alt: str) -> ScoredVariant:
    annotated = AnnotatedVariant(
        variant=Variant("chr1", pos, None, ref, alt, 99.0, "PASS", {}),
        consequence=FunctionalConsequence.SPLICE_SITE,
        gene_name="GENE",
    )
    return ScoredVariant(annotated=annotated, spliceai_score=None)


# Exon B is [1000, 1100), so its donor site is 1-based 1101 (+1) and 1102 (+2).
# Exon C is [2000, 2099), so its acceptor site is 1-based 1999 (-2) and 2000 (-1).
@pytest.mark.parametrize(
    ("pos", "ref", "alt", "expected", "reason"),
    [
        (1101, "G", "GA", {EvidenceTag.PVS1}, "insertion between +1 and +2"),
        (1102, "T", "TA", set(), "insertion after +2 keeps GT"),
        (1100, "C", "CA", set(), "insertion before +1 keeps GT"),
        (1999, "A", "AT", {EvidenceTag.PVS1_MODERATE}, "insertion between -2 and -1"),
        (2000, "G", "GT", set(), "insertion after -1 keeps AG"),
        (1100, "CGT", "C", {EvidenceTag.PVS1}, "deletion of +1 and +2"),
        (1102, "TAA", "T", set(), "deletion after +2 keeps GT"),
    ],
)
def test_indels_match_a_canonical_site_only_when_they_change_it(
    pos: int, ref: str, alt: str, expected: set[EvidenceTag], reason: str
) -> None:
    classifier = _classifier(_index(), {"GENE"})

    assert _pvs1_tags(classifier, _indel(pos, ref, alt)) == expected, reason


def test_transcript_without_coding_bases_gives_no_geometry() -> None:
    index = TranscriptCDSIndex()
    index.add_cds_exon("t1", "GENE", "chr1", 100, 100, "+", 0)
    index.add_cds_exon("t1", "GENE", "chr1", 200, 200, "+", 0)
    index.finalize()

    assert index.canonical_splice_skip("GENE", "chr1", 100, 101) is None, (
        "no protein length, so no share of it can be computed"
    )


def test_moderate_pvs1_has_a_narrative_explanation() -> None:
    from vartriage.reporting.clinical.narrative import EvidenceNarrativeBuilder

    classifier = _classifier(_index(), {"GENE"})
    classified = next(iter(classifier.classify(iter([_splice(C_ACCEPTOR)]))))

    text = EvidenceNarrativeBuilder().format_evidence_tag(
        EvidenceTag.PVS1_MODERATE, classified
    )

    assert "exon skip" in text and "evidence criterion met" not in text
