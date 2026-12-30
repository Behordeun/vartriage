"""Transcript CDS index for codon-level consequence resolution.

Builds a per-transcript map of CDS exon coordinates from the GTF
annotation, enabling genomic-to-CDS-position conversion needed for
determining which codon a variant falls in.

The index is built during GTF parsing (piggybacks on the existing
interval tree load) and stored alongside the interval data.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from itertools import pairwise

logger = logging.getLogger(__name__)


@dataclass(frozen=True, slots=True)
class NMDEscapeZone:
    """Last-exon / last-junction geometry for one transcript.

    Derived from a transcript's ordered CDS exons plus strand. Used to
    downgrade PVS1 for nonsense/frameshift variants that escape
    nonsense-mediated decay: variants in the last exon, within ``margin``
    nt of the final exon-exon junction, or in a single-exon gene.

    Coordinates are 0-based genomic; ``last_exon`` is half-open.
    """

    is_single_exon: bool
    last_exon_start: int
    last_exon_end: int
    last_junction_pos: int

    def is_in_last_exon(self, pos: int) -> bool:
        """True if a 0-based genomic position falls in the last CDS exon."""
        return self.last_exon_start <= pos < self.last_exon_end

    def is_near_last_junction(self, pos: int, margin: int = 50) -> bool:
        """True if a position is within ``margin`` nt of the final junction.

        The NMD-escape rule covers the last 50 nt before the final
        exon-exon junction, so a variant on either side of the junction
        within the margin escapes decay.
        """
        return abs(pos - self.last_junction_pos) <= margin


@dataclass(frozen=True, slots=True)
class CDSExon:
    """A single CDS exon in genomic coordinates (0-based, half-open).

    ``frame`` is the GTF reading-frame of this exon, or None when the frame was
    not supplied (e.g. a legacy cache entry or a directly-constructed exon). A
    None frame is not used to derive the transcript frame_offset.
    """

    start: int
    end: int
    frame: int | None = None


@dataclass
class TranscriptCDS:
    """CDS structure for a single transcript.

    Stores ordered CDS exons, strand, frame offset, and provides
    genomic-to-CDS position mapping for codon resolution.

    Parameters
    ----------
    transcript_id
        Ensembl or RefSeq transcript identifier.
    gene_name
        Gene symbol.
    chrom
        Chromosome name.
    strand
        "+" or "-".
    frame_offset
        Reading frame offset (0, 1, or 2) of the translation-start CDS exon
        (lowest-coordinate exon on the '+' strand, highest-coordinate on '-'),
        derived in finalize. Indicates how many bases to skip before the first
        complete codon.
    """

    transcript_id: str
    gene_name: str
    chrom: str
    strand: str
    frame_offset: int = 0
    cds_exons: list[CDSExon] = field(default_factory=list)

    @property
    def cds_length(self) -> int:
        """Total CDS length in bases."""
        return sum(e.end - e.start for e in self.cds_exons)

    def genomic_to_cds_position(self, genomic_pos: int) -> int | None:
        """Map a 0-based genomic position to a 0-based CDS position.

        Returns None if the position doesn't fall within any CDS exon
        of this transcript.

        Parameters
        ----------
        genomic_pos
            0-based genomic coordinate.

        Returns
        -------
        Optional[int]
            0-based position within the concatenated CDS sequence.
            Accounts for strand (negative strand counts from the last exon).
        """
        if self.strand == "+":
            return self._forward_mapping(genomic_pos)
        return self._reverse_mapping(genomic_pos)

    def _forward_mapping(self, genomic_pos: int) -> int | None:
        """Map position on the forward strand."""
        cds_offset = 0
        for exon in self.cds_exons:
            if exon.start <= genomic_pos < exon.end:
                return cds_offset + (genomic_pos - exon.start)
            cds_offset += exon.end - exon.start
        return None

    def _reverse_mapping(self, genomic_pos: int) -> int | None:
        """Map position on the reverse strand.

        For negative-strand genes, the CDS is read from the last exon
        to the first (in genomic order). The CDS position counts from
        the 3' end of the last CDS exon.
        """
        cds_offset = 0
        # Reverse strand: iterate exons in reverse genomic order
        for exon in reversed(self.cds_exons):
            if exon.start <= genomic_pos < exon.end:
                # Distance from the end of this exon (since we read 3'->5')
                return cds_offset + (exon.end - 1 - genomic_pos)
            cds_offset += exon.end - exon.start
        return None

    def finalize(self) -> None:
        """Sort CDS exons by genomic position and set the start-codon frame.

        ``frame_offset`` is derived from the translation-start exon (the
        lowest-coordinate exon on the plus strand, the highest-coordinate exon
        on the minus strand), independent of the order exons were added, so a
        coordinate-sorted GTF yields the same frame as a transcript-ordered one.
        Derivation happens only when that exon carries a known frame; when the
        frame is unknown (a directly-constructed exon or a legacy cache entry)
        the existing ``frame_offset`` is preserved.
        """
        self.cds_exons.sort(key=lambda e: e.start)
        if self.cds_exons:
            start_exon = self.cds_exons[-1] if self.strand == "-" else self.cds_exons[0]
            if start_exon.frame is not None:
                self.frame_offset = start_exon.frame

    def escape_zone(self) -> NMDEscapeZone | None:
        """Build the NMD-escape geometry for this transcript.

        Call after :meth:`finalize` (CDS exons sorted by genomic start).
        The last exon in transcription order is the highest-coordinate exon
        on the plus strand and the lowest-coordinate exon on the minus
        strand; the final exon-exon junction is that exon's boundary facing
        the rest of the transcript. Returns None when the transcript has no
        CDS exons.
        """
        if not self.cds_exons:
            return None

        is_single = len(self.cds_exons) == 1

        if self.strand == "-":
            last_exon = self.cds_exons[0]
            # Transcription reads high->low; the junction is the 3' (high) end.
            junction = last_exon.end - 1
        else:
            last_exon = self.cds_exons[-1]
            # Transcription reads low->high; the junction is the 5' (low) end.
            junction = last_exon.start

        return NMDEscapeZone(
            is_single_exon=is_single,
            last_exon_start=last_exon.start,
            last_exon_end=last_exon.end,
            last_junction_pos=junction,
        )


class TranscriptCDSIndex:
    """Index of CDS structures for all transcripts in a GTF file.

    Built during GTF parsing by collecting CDS feature lines per
    transcript. Provides lookup by transcript_id and by genomic
    coordinate (find which transcript's CDS overlaps a position).
    """

    def __init__(self) -> None:
        self._transcripts: dict[str, TranscriptCDS] = {}
        self._finalized: bool = False
        self._by_gene: dict[str, list[TranscriptCDS]] | None = None

    def add_cds_exon(
        self,
        transcript_id: str,
        gene_name: str,
        chrom: str,
        start: int,
        end: int,
        strand: str,
        frame: int,
    ) -> None:
        """Register a CDS exon for a transcript.

        Parameters
        ----------
        transcript_id
            Transcript identifier.
        gene_name
            Gene symbol.
        chrom
            Chromosome.
        start
            0-based start (inclusive).
        end
            0-based end (exclusive).
        strand
            "+" or "-".
        frame
            Reading frame (0, 1, 2) from GTF column 8.
        """
        if transcript_id not in self._transcripts:
            self._transcripts[transcript_id] = TranscriptCDS(
                transcript_id=transcript_id,
                gene_name=gene_name,
                chrom=chrom,
                strand=strand,
                frame_offset=frame,
            )
        self._transcripts[transcript_id].cds_exons.append(
            CDSExon(start=start, end=end, frame=frame)
        )
        self._finalized = False
        self._by_gene = None

    def finalize(self) -> None:
        """Sort all transcript CDS exons. Call after GTF parsing is complete."""
        for transcript in self._transcripts.values():
            transcript.finalize()
        self._finalized = True
        logger.debug(
            "TranscriptCDSIndex finalized: %d transcripts", len(self._transcripts)
        )

    def get_transcript(self, transcript_id: str) -> TranscriptCDS | None:
        """Look up a transcript by ID."""
        return self._transcripts.get(transcript_id)

    def find_overlapping(self, chrom: str, pos: int) -> list[TranscriptCDS]:
        """Find all transcripts whose CDS overlaps a genomic position.

        Parameters
        ----------
        chrom
            Chromosome name.
        pos
            0-based genomic position.

        Returns
        -------
        list[TranscriptCDS]
            Transcripts with a CDS exon covering this position.
            May be empty for intergenic/intronic positions.
        """
        results: list[TranscriptCDS] = []
        for transcript in self._transcripts.values():
            if transcript.chrom != chrom:
                continue
            for exon in transcript.cds_exons:
                if exon.start <= pos < exon.end:
                    results.append(transcript)
                    break
        return results

    def escape_zone(self, gene_name: str, chrom: str, pos: int) -> NMDEscapeZone | None:
        """Resolve the NMD-escape geometry covering a genomic position.

        Finds the transcript of ``gene_name`` whose CDS overlaps ``pos`` on
        ``chrom`` and returns its :class:`NMDEscapeZone`. When several
        transcripts of the gene overlap, the one with the most CDS exons is
        used (the most complete model). Returns None when no transcript of
        the gene covers the position, so PVS1 keeps its current strength.
        """
        candidates = [
            t for t in self.find_overlapping(chrom, pos) if t.gene_name == gene_name
        ]
        if not candidates:
            return None
        best = max(candidates, key=lambda t: len(t.cds_exons))
        return best.escape_zone()

    def is_canonical_splice(
        self, gene_name: str, chrom: str, start: int, end: int
    ) -> bool:
        """True when a variant touches a canonical splice site of the gene.

        The canonical sites are the first two and last two intronic bases of
        each intron between consecutive CDS exons of a transcript of
        ``gene_name``: the +1/+2 donor and -1/-2 acceptor positions on either
        strand. ``start`` and ``end`` are the variant's 0-based half-open
        reference span. Introns in UTRs are not considered, because a splice
        change there does not remove coding sequence.
        """
        if not self._finalized:
            # The intron boundaries are read from neighbouring exons, which are
            # only in genomic order once finalize() has sorted them.
            self.finalize()
        for transcript in self._transcripts_for_gene(gene_name):
            if transcript.chrom != chrom:
                continue
            exons = transcript.cds_exons
            for left, right in pairwise(exons):
                donor_or_acceptor = (left.end, left.end + 2)
                acceptor_or_donor = (right.start - 2, right.start)
                for site_start, site_end in (donor_or_acceptor, acceptor_or_donor):
                    if start < site_end and end > site_start:
                        return True
        return False

    def _transcripts_for_gene(self, gene_name: str) -> list[TranscriptCDS]:
        """Transcripts of one gene, from a map built once on first use."""
        if self._by_gene is None:
            by_gene: dict[str, list[TranscriptCDS]] = {}
            for transcript in self._transcripts.values():
                by_gene.setdefault(transcript.gene_name, []).append(transcript)
            self._by_gene = by_gene
        return self._by_gene.get(gene_name, [])

    @property
    def transcript_count(self) -> int:
        """Number of transcripts in the index."""
        return len(self._transcripts)

    @classmethod
    def build_from_gtf(cls, gtf_path: str) -> TranscriptCDSIndex:
        """Build a finalized index from a GTF file's CDS features.

        Parses only the CDS feature lines, which is all the NMD-escape
        geometry needs; no reference FASTA is required. Returns a finalized
        index ready for ``escape_zone`` lookups. A line that cannot be parsed
        is skipped rather than aborting the build.
        """
        index = cls()
        with open(gtf_path, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                record = cls._parse_gtf_cds_line(line)
                if record is not None:
                    transcript_id, gene_name, chrom, start, end, strand, frame = record
                    index.add_cds_exon(
                        transcript_id=transcript_id,
                        gene_name=gene_name,
                        chrom=chrom,
                        start=start,
                        end=end,
                        strand=strand,
                        frame=frame,
                    )
        index.finalize()
        return index

    @staticmethod
    def _parse_gtf_cds_line(
        line: str,
    ) -> tuple[str, str, str, int, int, str, int] | None:
        """Parse one GTF CDS line into add_cds_exon arguments, or None to skip."""
        import re

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9 or parts[2] != "CDS":
            return None
        try:
            start = int(parts[3]) - 1
            end = int(parts[4])
        except ValueError:
            return None
        try:
            frame = int(parts[7]) if parts[7] != "." else 0
        except ValueError:
            frame = 0
        attrs = parts[8]
        transcript_match = re.search(r'transcript_id\s+"([^"]+)"', attrs)
        if not transcript_match:
            return None
        gene_match = re.search(r'gene_name\s+"([^"]+)"', attrs)
        return (
            transcript_match.group(1),
            gene_match.group(1) if gene_match else "unknown",
            parts[0],
            start,
            end,
            parts[6],
            frame,
        )

    def to_serializable(self) -> dict[str, object]:
        """Serialize for caching alongside the interval tree."""
        data: dict[str, object] = {}
        for tid, tc in self._transcripts.items():
            data[tid] = {
                "gene_name": tc.gene_name,
                "chrom": tc.chrom,
                "strand": tc.strand,
                "frame_offset": tc.frame_offset,
                "cds_exons": [(e.start, e.end, e.frame) for e in tc.cds_exons],
            }
        return data

    @classmethod
    def from_serializable(cls, data: dict[str, object]) -> TranscriptCDSIndex:
        """Reconstruct from cached data."""
        index = cls()
        for tid, info in data.items():
            if not isinstance(info, dict):
                continue
            tc = TranscriptCDS(
                transcript_id=tid,
                gene_name=str(info.get("gene_name", "")),
                chrom=str(info.get("chrom", "")),
                strand=str(info.get("strand", "+")),
                frame_offset=int(info.get("frame_offset", 0)),
            )
            for exon_tuple in info.get("cds_exons", []):
                if isinstance(exon_tuple, (list, tuple)) and len(exon_tuple) >= 2:
                    # Legacy 2-field entries have no per-exon frame; use None so a
                    # later finalize() preserves the separately-restored frame_offset.
                    frame = exon_tuple[2] if len(exon_tuple) >= 3 else None
                    tc.cds_exons.append(
                        CDSExon(start=exon_tuple[0], end=exon_tuple[1], frame=frame)
                    )
            index._transcripts[tid] = tc
        index._finalized = True
        return index
