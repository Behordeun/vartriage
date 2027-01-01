"""REVEL scores read from a bgzipped, tabix-indexed table.

The engine reads such a table one region at a time instead of loading every
row into a dict, and must return the same scores the dict path returns.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pysam
import pytest

from vartriage.models.config import PrioritizationConfig
from vartriage.prioritization.engine import PrioritizationEngine
from vartriage.prioritization.score_loader import ScoreLoader
from vartriage.prioritization.score_tabix import TabixScoreTable, is_tabix_score_path

_ROWS = [
    ("chr1", 100, "A", "G", 0.11),
    ("chr1", 100, "A", "T", 0.22),
    ("chr1", 250, "C", "T", 0.33),
    ("chr1", 90_000, "G", "A", 0.44),
    ("chr2", 500, "T", "C", 0.55),
]


def _write_tsv(path: Path, chrom_prefix: str = "chr") -> Path:
    lines = ["chrom\tpos\tref\talt\tscore"]
    for chrom, pos, ref, alt, score in _ROWS:
        lines.append(
            f"{chrom.replace('chr', chrom_prefix)}\t{pos}\t{ref}\t{alt}\t{score}"
        )
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_indexed(tmp_path: Path, chrom_prefix: str = "chr") -> Path:
    plain = _write_tsv(tmp_path / "revel.tsv", chrom_prefix)
    compressed = tmp_path / "revel.tsv.gz"
    pysam.tabix_compress(str(plain), str(compressed), force=True)
    pysam.tabix_index(
        str(compressed), seq_col=0, start_col=1, end_col=1, line_skip=1, force=True
    )
    return compressed


def test_lookups_match_the_dict_loader(tmp_path: Path) -> None:
    indexed = _write_indexed(tmp_path)
    keys = [(c, p, r, a) for c, p, r, a, _ in _ROWS] + [("chr1", 100, "A", "C")]

    expected = ScoreLoader().lookup_batch(
        keys, ScoreLoader().load_revel(tmp_path / "revel.tsv")
    )
    with TabixScoreTable(indexed) as table:
        observed = table.lookup_batch(keys)

    assert observed == expected, "tabix and dict lookups must return the same scores"
    assert observed[-1] is None, "an allele absent from the table has no score"


def test_a_chr_prefix_mismatch_still_finds_the_row(tmp_path: Path) -> None:
    indexed = _write_indexed(tmp_path, chrom_prefix="")

    with TabixScoreTable(indexed) as table:
        scores = table.lookup_batch([("chr1", 250, "C", "T"), ("2", 500, "T", "C")])

    assert scores == [0.33, 0.55]


def test_an_unknown_contig_returns_no_score(tmp_path: Path) -> None:
    indexed = _write_indexed(tmp_path)

    with TabixScoreTable(indexed) as table:
        assert table.lookup_batch([("chrM", 100, "A", "G")]) == [None]


def test_a_table_without_an_index_is_rejected(tmp_path: Path) -> None:
    plain = _write_tsv(tmp_path / "revel.tsv")
    compressed = tmp_path / "revel.tsv.gz"
    pysam.tabix_compress(str(plain), str(compressed), force=True)

    with pytest.raises(ValueError, match="no tabix index"):
        TabixScoreTable(compressed)


def test_the_engine_reads_an_indexed_table_without_loading_it(tmp_path: Path) -> None:
    indexed = _write_indexed(tmp_path)

    def refuse(*_args: object, **_kwargs: object) -> None:
        pytest.fail("an indexed REVEL table must not be loaded into a dict")

    with patch.object(ScoreLoader, "load_revel", refuse):
        engine = PrioritizationEngine(PrioritizationConfig(revel_scores_path=indexed))

    assert engine._revel_table is not None
    assert engine._revel_table.lookup_batch([("chr1", 90_000, "G", "A")]) == [0.44]


def test_only_compressed_names_take_the_tabix_path() -> None:
    assert is_tabix_score_path(Path("revel.tsv.gz"))
    assert is_tabix_score_path(Path("revel.tsv.bgz"))
    assert not is_tabix_score_path(Path("revel.tsv"))
