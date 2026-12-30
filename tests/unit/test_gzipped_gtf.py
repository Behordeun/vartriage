"""Gene annotation readers accept gzip-compressed GTF files."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from vartriage._internal.text_files import open_text
from vartriage.annotation.transcript_index import TranscriptCDSIndex
from vartriage.structural.annotator import SVAnnotator

_ATTRS = (
    'gene_id "G1"; transcript_id "T1"; gene_name "GENE"; gene_type "protein_coding";'
)
GTF = (
    "\n".join(
        [
            "##description: test annotation",
            f"chr1\tTEST\tgene\t1\t400\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\texon\t1\t100\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\tCDS\t1\t100\t.\t+\t0\t{_ATTRS}",
            f"chr1\tTEST\texon\t201\t300\t.\t+\t.\t{_ATTRS}",
            f"chr1\tTEST\tCDS\t201\t300\t.\t+\t2\t{_ATTRS}",
        ]
    )
    + "\n"
)


@pytest.fixture
def plain_gtf(tmp_path: Path) -> Path:
    path = tmp_path / "genes.gtf"
    path.write_text(GTF, encoding="utf-8")
    return path


@pytest.fixture
def gzipped_gtf(tmp_path: Path) -> Path:
    path = tmp_path / "genes.gtf.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(GTF)
    return path


def test_open_text_reads_plain_and_gzipped_files_alike(
    plain_gtf: Path, gzipped_gtf: Path
) -> None:
    with open_text(plain_gtf) as plain, open_text(gzipped_gtf) as packed:
        assert plain.read() == packed.read() == GTF


def test_open_text_detects_gzip_by_content_not_name(tmp_path: Path) -> None:
    misnamed_plain = tmp_path / "genes.gtf.gz"
    misnamed_plain.write_text(GTF, encoding="utf-8")
    unnamed_gzip = tmp_path / "genes.annotation"
    with gzip.open(unnamed_gzip, "wt", encoding="utf-8") as handle:
        handle.write(GTF)

    with open_text(misnamed_plain) as first, open_text(unnamed_gzip) as second:
        assert first.read() == second.read() == GTF


def test_transcript_index_builds_the_same_from_a_gzipped_gtf(
    plain_gtf: Path, gzipped_gtf: Path
) -> None:
    plain = TranscriptCDSIndex.build_from_gtf(str(plain_gtf))
    packed = TranscriptCDSIndex.build_from_gtf(str(gzipped_gtf))

    assert packed.transcript_count == plain.transcript_count == 1
    # 1-based 101 is the +1 base of the only intron.
    assert packed.is_canonical_splice("GENE", "chr1", 100, 101), (
        "canonical splice PVS1 needs the index a gzipped GTF builds"
    )
    assert packed.to_serializable() == plain.to_serializable()


def test_structural_variant_annotator_loads_a_gzipped_gtf(
    plain_gtf: Path, gzipped_gtf: Path
) -> None:
    plain = SVAnnotator(gene_annotation_path=plain_gtf)
    packed = SVAnnotator(gene_annotation_path=gzipped_gtf)

    assert packed._genes == plain._genes
    assert packed._genes, "the gene record must be loaded"
