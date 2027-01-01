"""The pyranges GTF frames keep what the annotator reads and nothing more."""

from __future__ import annotations

from pathlib import Path

import pytest

pd = pytest.importorskip("pandas")
pr = pytest.importorskip("pyranges")

from vartriage._internal.cache import cache_path_for
from vartriage.annotation.consequence_pyranges import (
    _CACHE_TAG,
    PyRangesConsequenceAnnotator,
    PyRangesIntervalIndex,
    _slim_frames,
)
from vartriage.models.variant import Variant

_ATTRS = (
    'gene_id "G1"; transcript_id "T1"; gene_name "GENE"; gene_type "protein_coding";'
)
_GTF = (
    "\n".join(
        [
            f"chr1\tTEST\tgene\t1\t400\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\texon\t1\t100\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\tCDS\t1\t100\t.\t+\t0\t{_ATTRS}",
        ]
    )
    + "\n"
)


def _variant(chrom: str, pos: int) -> Variant:
    return Variant(
        chrom=chrom, pos=pos, id=None, ref="A", alt="T", qual=None, filter_status="PASS"
    )


def _gene_symbol_only_frame() -> object:
    base = {
        "Chromosome": "chr1",
        "Strand": "+",
        "gene_id": "ENSG1",
        "Gene": "GENEA",
        "transcript_id": "T1",
        "gene_type": "protein_coding",
    }
    return pr.PyRanges(
        pd.DataFrame(
            [
                {**base, "Feature": "gene", "Start": 100, "End": 400},
                {**base, "Feature": "exon", "Start": 100, "End": 200},
                {**base, "Feature": "CDS", "Start": 120, "End": 180},
            ]
        )
    )


def test_slim_frames_keep_the_gene_symbol_column_when_gene_name_is_absent() -> None:
    gr, exon_gr = _slim_frames(_gene_symbol_only_frame())

    assert "Gene" in gr.df.columns, "Gene is the symbol fallback for gene_names_batch"
    assert "gene_type" not in gr.df.columns, "unread attribute columns must be dropped"
    assert list(exon_gr.df.columns) == ["Chromosome", "Start", "End", "Strand"]

    index = PyRangesIntervalIndex()
    index._gr, index._exon_gr = gr, exon_gr
    index._loaded = True
    annotator = PyRangesConsequenceAnnotator.__new__(PyRangesConsequenceAnnotator)
    annotator._index = index
    annotator._annotation_path = None  # type: ignore[assignment]
    annotator._fallback = None

    names = annotator.gene_names_batch([_variant("chr1", 150)])
    assert names == ["GENEA"], "the symbol, not the gene_id, must reach the report"


def test_loading_a_gtf_removes_the_full_column_cache_of_earlier_releases(
    tmp_path: Path,
) -> None:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(_GTF, encoding="utf-8")
    obsolete = cache_path_for(gtf, "pyranges")
    obsolete.write_bytes(b"full-column cache written by an earlier release")

    PyRangesIntervalIndex().load(gtf)

    assert not obsolete.exists(), "the unread cache must not keep its disk space"
    assert cache_path_for(gtf, _CACHE_TAG).exists(), "the slim cache must be written"


def test_loading_a_gtf_with_no_obsolete_cache_writes_only_the_slim_cache(
    tmp_path: Path,
) -> None:
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(_GTF, encoding="utf-8")

    PyRangesIntervalIndex().load(gtf)

    caches = sorted(p.name for p in tmp_path.iterdir() if p.name != gtf.name)
    assert caches == [cache_path_for(gtf, _CACHE_TAG).name]
