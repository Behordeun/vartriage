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


def _write_misnamed_pair(tmp_path: Path) -> tuple[Path, Path]:
    gzip_without_suffix = tmp_path / "packed" / "genes.gtf"
    gzip_without_suffix.parent.mkdir()
    with gzip.open(gzip_without_suffix, "wt", encoding="utf-8") as handle:
        handle.write(GTF)
    plain_with_suffix = tmp_path / "plain" / "genes.gtf.gz"
    plain_with_suffix.parent.mkdir()
    plain_with_suffix.write_text(GTF, encoding="utf-8")
    return gzip_without_suffix, plain_with_suffix


def test_interval_tree_consequence_index_reads_gtf_whatever_its_name(
    tmp_path: Path, plain_gtf: Path
) -> None:
    from vartriage._internal.interval_tree import SortedArrayIntervalIndex

    reference = SortedArrayIntervalIndex()
    reference.load(plain_gtf)
    expected = reference.overlap("chr1", 50, "A", "G")
    assert expected, "the plain GTF must yield an overlap for the test to mean anything"

    for path in _write_misnamed_pair(tmp_path):
        index = SortedArrayIntervalIndex()
        index.load(path)
        assert index.overlap("chr1", 50, "A", "G") == expected, f"misread {path}"


def test_pyranges_consequence_index_reads_gtf_whatever_its_name(
    tmp_path: Path, plain_gtf: Path
) -> None:
    pytest.importorskip("pyranges")
    from vartriage.annotation.consequence_pyranges import PyRangesIntervalIndex

    reference = PyRangesIntervalIndex()
    reference.load(plain_gtf)
    expected = reference.overlap("chr1", 50, "A", "G")
    assert expected, "the plain GTF must yield an overlap for the test to mean anything"

    for path in _write_misnamed_pair(tmp_path):
        index = PyRangesIntervalIndex()
        index.load(path)
        assert index.overlap("chr1", 50, "A", "G") == expected, f"misread {path}"


def test_open_text_reports_a_truncated_gzip_as_os_error(tmp_path: Path) -> None:
    whole = gzip.compress((GTF * 50).encode("utf-8"))
    truncated = tmp_path / "genes.gtf.gz"
    truncated.write_bytes(whole[: len(whole) // 2])

    with (
        pytest.raises(OSError, match="truncated or corrupt"),
        open_text(truncated) as handle,
    ):
        handle.read()


def test_transcript_index_build_reports_a_truncated_gzip_as_os_error(
    tmp_path: Path,
) -> None:
    whole = gzip.compress((GTF * 50).encode("utf-8"))
    truncated = tmp_path / "genes.gtf.gz"
    truncated.write_bytes(whole[: len(whole) // 2])

    with pytest.raises(OSError):
        TranscriptCDSIndex.build_from_gtf(str(truncated))


def test_open_text_decodes_the_file_it_probed(tmp_path: Path) -> None:
    path = tmp_path / "genes.gtf"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(GTF)

    with open_text(path) as stream:
        # Replace the path with plain text after the probe. The open handle
        # still points at the gzip file, so it must decode as gzip.
        path.unlink()
        path.write_text("plain replacement\n", encoding="utf-8")
        assert stream.read() == GTF
