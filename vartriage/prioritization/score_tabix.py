"""Indexed score table lookups for bgzipped, tabix-indexed score files.

A genome-wide REVEL table holds about 77 million rows, and loading it into a
dict takes several gigabytes of memory. A bgzipped copy with a tabix index is
read one region at a time instead, so only the rows near the queried variants
are parsed and memory stays flat whatever the table size.

Expected layout, the same as the plain TSV score files:
    chrom, pos, ref, alt, score (tab-separated), sorted by chrom and pos,
    compressed with ``bgzip`` and indexed with ``tabix -s 1 -b 2 -e 2``.
    Header lines starting with ``#``, or one skipped with ``tabix -S 1``,
    are ignored.
"""

from __future__ import annotations

import logging
import os
import shlex
from collections import defaultdict
from pathlib import Path
from types import TracebackType

import pysam

from vartriage._internal.path_safety import resolve_path
from vartriage.prioritization.score_loader import CoordinateKey

logger = logging.getLogger(__name__)

# Positions closer than this are read in one tabix fetch. A wider window
# reads a few more rows; a narrower one issues more seeks. 10 kb keeps a
# gene's variants in one or a few fetches.
_MERGE_GAP_BP: int = 10_000

_INDEX_SUFFIXES: tuple[str, ...] = (".tbi", ".csi")

_COMPRESSED_SUFFIXES: tuple[str, ...] = (".gz", ".bgz")


def is_tabix_score_path(path: Path) -> bool:
    """Whether a score file path names a bgzipped table to read through tabix."""
    return path.name.endswith(_COMPRESSED_SUFFIXES)


class TabixScoreTable:
    """Look up scores by coordinate from a bgzipped, tabix-indexed table.

    Parameters
    ----------
    path : Path
        bgzipped score table with a ``.tbi`` or ``.csi`` index beside it.

    Raises
    ------
    ValueError
        If the file is missing, unreadable, has no index, or cannot be
        opened as a tabix file.
    """

    def __init__(self, path: Path) -> None:
        resolved = resolve_path(path)
        if not resolved.is_file():
            raise ValueError(f"Score file not found: {path}")
        if not os.access(resolved, os.R_OK):
            raise ValueError(f"Score file not readable: {path}")
        index = _find_index(path, resolved)
        if index is None:
            raise ValueError(
                f"Score file {path} has no tabix index. Pass the uncompressed "
                "TSV instead, or create the index with: "
                f"tabix -s 1 -b 2 -e 2 -S 1 {shlex.quote(str(path))}"
            )
        try:
            self._tabix = pysam.TabixFile(str(resolved), index=str(index))
        except OSError as exc:
            raise ValueError(
                f"Cannot open score file {path} with tabix: {exc}"
            ) from exc
        self._path = resolved
        self._contigs = set(self._tabix.contigs)

    def lookup_batch(self, variants: list[CoordinateKey]) -> list[float | None]:
        """Return the score for each coordinate, or None where the table has none.

        Parameters
        ----------
        variants : list[CoordinateKey]
            (chrom, pos, ref, alt) tuples, 1-based positions.

        Returns
        -------
        list[float | None]
            Scores positionally matched to the input.
        """
        found: dict[CoordinateKey, float] = {}
        by_chrom: dict[str, list[int]] = defaultdict(list)
        for chrom, pos, _, _ in variants:
            by_chrom[chrom].append(pos)

        wanted = set(variants)
        for chrom, positions in by_chrom.items():
            contig = self._resolve_contig(chrom)
            if contig is None:
                continue
            for start, end in _merge_windows(positions):
                self._read_window(chrom, contig, start, end, wanted, found)

        return [found.get(key) for key in variants]

    def close(self) -> None:
        """Close the underlying tabix handle."""
        self._tabix.close()

    def __enter__(self) -> TabixScoreTable:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        self.close()

    def _resolve_contig(self, chrom: str) -> str | None:
        """Map a variant chromosome onto the table's contig naming.

        VCFs and score tables disagree on the ``chr`` prefix often enough
        that both spellings are tried.
        """
        if chrom in self._contigs:
            return chrom
        alternate = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
        if alternate in self._contigs:
            return alternate
        return None

    def _read_window(
        self,
        chrom: str,
        contig: str,
        start: int,
        end: int,
        wanted: set[CoordinateKey],
        found: dict[CoordinateKey, float],
    ) -> None:
        """Parse one region's rows, keeping those that match a wanted variant."""
        for row in self._tabix.fetch(contig, start - 1, end):
            parts = row.split("\t")
            if len(parts) < 5:
                continue
            try:
                key: CoordinateKey = (chrom, int(parts[1]), parts[2], parts[3])
                if key in wanted:
                    found[key] = float(parts[4])
            except ValueError:
                logger.warning("Skipping malformed row in %s: %r", self._path, row)


def _find_index(configured: Path, resolved: Path) -> Path | None:
    """Return the index beside the configured path or, failing that, its target.

    A symlinked table may keep its index next to the link rather than next
    to the file it points at, so both locations are checked.
    """
    for base in (configured, resolved):
        for suffix in _INDEX_SUFFIXES:
            candidate = Path(str(base) + suffix)
            if candidate.is_file():
                return candidate
    return None


def _merge_windows(positions: list[int]) -> list[tuple[int, int]]:
    """Merge 1-based positions into inclusive windows split at gaps above the limit."""
    ordered = sorted(set(positions))
    windows: list[tuple[int, int]] = []
    start = end = ordered[0]
    for pos in ordered[1:]:
        if pos - end > _MERGE_GAP_BP:
            windows.append((start, end))
            start = pos
        end = pos
    windows.append((start, end))
    return windows
