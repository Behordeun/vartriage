"""The gnomAD-SV sites VCF to --gnomad-sv BED transformer."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from vartriage.bundle.transformer import (
    SvVcfToBedTransformer,
    get_transformer,
)
from vartriage.structural.annotator import SVAnnotator

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _rec(chrom: str, pos: int, info: str) -> str:
    return f"{chrom}\t{pos}\tid\tN\t<X>\t99\tPASS\t{info}\n"


RECORDS = [
    _rec("chr1", 10000, "CHR2=chr1;END=295666;SVTYPE=DUP;AF=0.001997"),
    _rec("chr1", 22000, "CHR2=chr1;END=30000;SVTYPE=DEL;AF=9e-06"),
    # breakend: no single interval
    _rec("chr1", 10434, "CHR2=chr2;END=10434;SVTYPE=BND;AF=0.114"),
    # inter-chromosomal translocation labelled as another type
    _rec("chr1", 50000, "CHR2=chr3;END=60000;SVTYPE=CPX;AF=0.5"),
    # no AF, bad AF, no END
    _rec("chr1", 70000, "CHR2=chr1;END=80000;SVTYPE=DEL"),
    _rec("chr1", 71000, "CHR2=chr1;END=80000;SVTYPE=DEL;AF=."),
    _rec("chr1", 72000, "CHR2=chr1;SVTYPE=DEL;AF=0.1"),
    "chr1\t73000\tshort\n",
]


@pytest.fixture
def vcf(tmp_path: Path) -> Path:
    path = tmp_path / "sv.vcf"
    path.write_text(HEADER + "".join(RECORDS))
    return path


def _body(path: Path) -> list[list[str]]:
    lines = path.read_text().splitlines()
    assert lines[0].startswith("#")
    return [line.split("\t") for line in lines[1:]]


def test_registry_resolves_the_transformer() -> None:
    assert isinstance(
        get_transformer("sv_vcf_to_bed", "gnomad-sv"), SvVcfToBedTransformer
    )


def test_keeps_only_intra_chromosomal_records_with_af(
    vcf: Path, tmp_path: Path
) -> None:
    dest = tmp_path / "out.bed"
    result = SvVcfToBedTransformer().transform(vcf, dest, "grch38")
    assert result.rows_written == 2
    assert _body(dest) == [
        ["chr1", "10000", "295666", "DUP", "0.001997"],
        ["chr1", "22000", "30000", "DEL", "9e-06"],
    ]


def test_reads_gzip_input(vcf: Path, tmp_path: Path) -> None:
    gz = tmp_path / "sv.vcf.gz"
    gz.write_bytes(gzip.compress(vcf.read_bytes()))
    dest = tmp_path / "out.bed"
    assert SvVcfToBedTransformer().transform(gz, dest, "grch38").rows_written == 2


def test_missing_source_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        SvVcfToBedTransformer().transform(
            tmp_path / "nope.vcf", tmp_path / "o", "grch38"
        )


def test_output_loads_in_the_sv_annotator(vcf: Path, tmp_path: Path) -> None:
    dest = tmp_path / "out.bed"
    SvVcfToBedTransformer().transform(vcf, dest, "grch38")
    annotator = SVAnnotator(gnomad_sv_path=dest)
    records = annotator._sv_database["chr1"]
    assert [(r.start, r.end, r.sv_type, r.allele_frequency) for r in records] == [
        (10000, 295666, "DUP", 0.001997),
        (22000, 30000, "DEL", 9e-06),
    ]


def test_crlf_line_endings_are_handled(tmp_path: Path) -> None:
    src = tmp_path / "crlf.vcf"
    src.write_bytes((HEADER + RECORDS[0]).replace("\n", "\r\n").encode())
    dest = tmp_path / "out.bed"
    assert SvVcfToBedTransformer().transform(src, dest, "grch38").rows_written == 1
    assert _body(dest) == [["chr1", "10000", "295666", "DUP", "0.001997"]]
