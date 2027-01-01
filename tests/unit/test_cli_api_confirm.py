"""API-mode runs over 1,000 variants ask before querying public services."""

from __future__ import annotations

import io
from pathlib import Path

import pytest

from vartriage.cli import API_CONFIRM_THRESHOLD, _confirm_large_api_run

_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=248956422>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def _write_vcf(path: Path, records: int) -> Path:
    lines = [f"chr1\t{1000 + i}\t.\tA\tG\t50\tPASS\t.\n" for i in range(records)]
    path.write_text(_HEADER + "".join(lines), encoding="utf-8")
    return path


class _Terminal(io.StringIO):
    def __init__(self, text: str, *, is_tty: bool) -> None:
        super().__init__(text)
        self._is_tty = is_tty

    def isatty(self) -> bool:
        return self._is_tty


@pytest.fixture
def large_vcf(tmp_path: Path) -> Path:
    return _write_vcf(tmp_path / "large.vcf", API_CONFIRM_THRESHOLD + 1)


def test_small_run_does_not_ask(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    vcf = _write_vcf(tmp_path / "small.vcf", API_CONFIRM_THRESHOLD)
    monkeypatch.setattr("sys.stdin", _Terminal("", is_tty=True))

    _confirm_large_api_run(vcf, no_confirm=False)

    assert capsys.readouterr().err == ""


def test_large_interactive_run_continues_on_yes(
    large_vcf: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sys.stdin", _Terminal("y\n", is_tty=True))

    _confirm_large_api_run(large_vcf, no_confirm=False)


def test_large_interactive_run_stops_on_anything_but_yes(
    large_vcf: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("sys.stdin", _Terminal("\n", is_tty=True))

    with pytest.raises(SystemExit) as exc:
        _confirm_large_api_run(large_vcf, no_confirm=False)
    assert exc.value.code == 1, "an empty answer must cancel the run"


def test_large_non_interactive_run_notes_and_continues(
    large_vcf: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr("sys.stdin", _Terminal("", is_tty=False))

    _confirm_large_api_run(large_vcf, no_confirm=False)

    assert "--no-confirm" in capsys.readouterr().err


def test_no_confirm_skips_the_check(
    large_vcf: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr("sys.stdin", _Terminal("", is_tty=True))

    _confirm_large_api_run(large_vcf, no_confirm=True)

    assert capsys.readouterr().err == ""
