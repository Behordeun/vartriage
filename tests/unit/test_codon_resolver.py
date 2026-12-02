"""Unit tests for CodonResolver using a tiny synthetic FASTA.

Layout (0-based genomic coordinates):

chr1
  F+ (plus strand): CDS exons [10,15) "ATGGA" and [40,44) "ATGC"
      CDS = ATGGAATGC -> ATG GAA TGC (M E C); codon 1 spans the exon junction.
  F+ shorter transcript FS: exon [10,15) only (loses the longest-CDS tiebreak).
  R- (minus strand): CDS exon [60,69) = revcomp("ATGGAATGC") = "GCATTCCAT".
  FR+ (frame offset 1): exon [80,87) "CATGGAA"; first base skipped.
  AMB+: exon [90,93) "ANG" (ambiguous base).
chr3: "ATGGA" with a truncated CDS (the last codon is incomplete).
chrM: "TGG" (Trp); TGA is Trp in the mitochondrial code, stop in the nuclear one.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import pysam
import pytest

from vartriage.annotation.codon_resolver import CodonContext, CodonResolver
from vartriage.annotation.transcript_index import TranscriptCDSIndex


def _chr1() -> str:
    seq = ["C"] * 100
    seq[10:15] = "ATGGA"
    seq[40:44] = "ATGC"
    seq[60:69] = "GCATTCCAT"
    seq[80:87] = "CATGGAA"
    seq[90:93] = "ANG"
    return "".join(seq)


@pytest.fixture(scope="module")
def fasta_path(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("fasta") / "ref.fa"
    path.write_text(f">chr1\n{_chr1()}\n>chr3\nATGGA\n>chrM\nTGGCCCCCCC\n")
    pysam.faidx(str(path))
    return path


@pytest.fixture(scope="module")
def index() -> TranscriptCDSIndex:
    idx = TranscriptCDSIndex()
    idx.add_cds_exon("F", "GENEF", "chr1", 10, 15, "+", 0)
    idx.add_cds_exon("F", "GENEF", "chr1", 40, 44, "+", 0)
    idx.add_cds_exon("FS", "GENEF", "chr1", 10, 15, "+", 0)
    idx.add_cds_exon("R", "GENER", "chr1", 60, 69, "-", 0)
    idx.add_cds_exon("FR", "GENEFR", "chr1", 80, 87, "+", 1)
    idx.add_cds_exon("AMB", "GENEAMB", "chr1", 90, 93, "+", 0)
    idx.add_cds_exon("TRUNC_P", "GENET", "chr3", 0, 5, "+", 0)
    idx.add_cds_exon("TRUNC_M", "GENET", "chr3", 0, 5, "-", 0)
    idx.add_cds_exon("MT", "MT-GENE", "chrM", 0, 3, "+", 0)
    idx.add_cds_exon("NOFASTA", "GENEX", "chr9", 0, 3, "+", 0)
    idx.finalize()
    return idx


@pytest.fixture()
def resolver(fasta_path: Path, index: TranscriptCDSIndex) -> Iterator[CodonResolver]:
    r = CodonResolver(fasta_path, index)
    yield r
    r.close()


def _res(
    r: CodonResolver, chrom: str, pos0: int, ref: str, alt: str, tx: str | None
) -> CodonContext | None:
    return r.resolve(chrom, pos0 + 1, ref, alt, transcript_id=tx)


class TestForwardStrand:
    def test_missense_start_codon(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 10, "A", "G", "F")
        assert ctx == CodonContext(
            transcript_id="F",
            gene_name="GENEF",
            cds_position=0,
            codon_index=0,
            codon_position=0,
            reference_codon="ATG",
            altered_codon="GTG",
            reference_aa="M",
            altered_aa="V",
            is_synonymous=False,
            is_nonsense=False,
        )

    def test_nonsense(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 13, "G", "T", "F")
        assert ctx is not None
        assert (ctx.reference_aa, ctx.altered_aa) == ("E", "*")
        assert ctx.is_nonsense and not ctx.is_synonymous

    def test_split_codon_across_junction_synonymous(
        self, resolver: CodonResolver
    ) -> None:
        # Codon 1 = G(13) A(14) A(40); the third base sits in exon 2.
        ctx = _res(resolver, "chr1", 40, "A", "G", "F")
        assert ctx is not None
        assert ctx.reference_codon == "GAA" and ctx.altered_codon == "GAG"
        assert ctx.codon_index == 1 and ctx.codon_position == 2
        assert ctx.is_synonymous and not ctx.is_nonsense

    def test_split_codon_missense_in_first_exon(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 14, "A", "C", "F")
        assert ctx is not None
        assert (ctx.reference_aa, ctx.altered_aa) == ("E", "A")

    def test_second_exon_stop_gain(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 43, "C", "A", "F")
        assert ctx is not None
        assert ctx.reference_codon == "TGC" and ctx.altered_codon == "TGA"
        assert ctx.is_nonsense

    def test_lowercase_alt_is_uppercased(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 10, "A", "g", "F")
        assert ctx is not None and ctx.altered_codon == "GTG"


class TestReverseStrand:
    def test_missense_complements_alt(self, resolver: CodonResolver) -> None:
        # genomic T->C at 68 is sense A->G at CDS position 0.
        ctx = _res(resolver, "chr1", 68, "T", "C", "R")
        assert ctx is not None
        assert ctx.reference_codon == "ATG" and ctx.altered_codon == "GTG"
        assert ctx.cds_position == 0

    def test_synonymous(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 63, "T", "C", "R")
        assert ctx is not None
        assert ctx.reference_codon == "GAA" and ctx.altered_codon == "GAG"
        assert ctx.is_synonymous

    def test_nonsense(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 65, "C", "A", "R")
        assert ctx is not None
        assert ctx.altered_codon == "TAA" and ctx.is_nonsense


class TestFrameOffset:
    def test_codon_starts_after_offset(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chr1", 81, "A", "G", "FR")
        assert ctx is not None
        assert ctx.cds_position == 1 and ctx.codon_index == 0
        assert ctx.reference_codon == "ATG" and ctx.altered_codon == "GTG"

    def test_position_before_first_codon_returns_none(
        self, resolver: CodonResolver
    ) -> None:
        assert _res(resolver, "chr1", 80, "C", "T", "FR") is None


class TestMitochondrial:
    def test_tga_is_trp_not_stop(self, resolver: CodonResolver) -> None:
        ctx = _res(resolver, "chrM", 2, "G", "A", "MT")
        assert ctx is not None
        assert ctx.reference_codon == "TGG" and ctx.altered_codon == "TGA"
        assert (ctx.reference_aa, ctx.altered_aa) == ("W", "W")
        assert ctx.is_synonymous and not ctx.is_nonsense


class TestNoResult:
    @pytest.mark.parametrize(
        ("ref", "alt"), [("AT", "A"), ("A", "AT"), ("AT", "GC"), ("", "A")]
    )
    def test_non_snv(self, resolver: CodonResolver, ref: str, alt: str) -> None:
        assert resolver.resolve("chr1", 11, ref, alt, transcript_id="F") is None

    def test_unknown_transcript_id(self, resolver: CodonResolver) -> None:
        assert resolver.resolve("chr1", 11, "A", "G", transcript_id="NOPE") is None

    def test_no_overlapping_transcript(self, resolver: CodonResolver) -> None:
        assert resolver.resolve("chr1", 100, "C", "G") is None

    def test_position_outside_cds_of_given_transcript(
        self, resolver: CodonResolver
    ) -> None:
        assert _res(resolver, "chr1", 20, "C", "G", "F") is None

    def test_ambiguous_reference_base(self, resolver: CodonResolver) -> None:
        assert _res(resolver, "chr1", 90, "A", "G", "AMB") is None

    @pytest.mark.parametrize(("tx", "pos0"), [("TRUNC_P", 4), ("TRUNC_M", 0)])
    def test_incomplete_final_codon(
        self, resolver: CodonResolver, tx: str, pos0: int
    ) -> None:
        # pos0 is the last CDS base of a 5 bp CDS, so codon 1 is incomplete.
        assert _res(resolver, "chr3", pos0, "A", "C", tx) is None

    def test_contig_missing_from_fasta(self, resolver: CodonResolver) -> None:
        assert _res(resolver, "chr9", 0, "A", "C", "NOFASTA") is None


class TestTranscriptSelection:
    def test_default_prefers_longest_cds(self, resolver: CodonResolver) -> None:
        ctx = resolver.resolve("chr1", 11, "A", "G")
        assert ctx is not None and ctx.transcript_id == "F"

    def test_explicit_transcript_overrides(self, resolver: CodonResolver) -> None:
        ctx = resolver.resolve("chr1", 11, "A", "G", transcript_id="FS")
        assert ctx is not None and ctx.transcript_id == "FS"
