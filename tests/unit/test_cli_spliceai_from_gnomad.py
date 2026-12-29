"""CLI checks for --spliceai-from-gnomad."""

from __future__ import annotations

import argparse
from pathlib import Path

import pytest

from vartriage import cli
from vartriage.remote.config import RemoteTabixConfig

REMOTE = RemoteTabixConfig(gnomad_remote_url="gnomad-v4-grch38")


def _args(enabled: bool = True) -> argparse.Namespace:
    return argparse.Namespace(spliceai_from_gnomad=enabled)


def test_flag_with_remote_gnomad_in_local_mode_is_accepted() -> None:
    cli._require_remote_gnomad_for_spliceai(_args(), None, REMOTE)


def test_flag_off_needs_nothing() -> None:
    cli._require_remote_gnomad_for_spliceai(_args(enabled=False), None, None)


def test_flag_without_remote_gnomad_exits_with_usage_error(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as exc:
        cli._require_remote_gnomad_for_spliceai(_args(), None, None)

    assert exc.value.code == 2
    assert "--gnomad-remote" in capsys.readouterr().err


def test_flag_with_remote_cadd_only_exits_with_usage_error() -> None:
    cadd_only = RemoteTabixConfig(cadd_remote_url="cadd-v1.7-grch38")

    with pytest.raises(SystemExit) as exc:
        cli._require_remote_gnomad_for_spliceai(_args(), None, cadd_only)

    assert exc.value.code == 2, "remote CADD alone cannot supply gnomAD records"


def test_flag_in_api_mode_exits_with_usage_error(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as exc:
        cli._require_remote_gnomad_for_spliceai(_args(), object(), REMOTE)

    assert exc.value.code == 2
    assert "--mode local" in capsys.readouterr().err


def test_cohort_run_rejects_the_flag(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    vcfs = [str(tmp_path / "a.vcf"), str(tmp_path / "b.vcf")]

    with pytest.raises(SystemExit) as exc:
        cli._run_cohort_cli(
            [
                "--vcf",
                *vcfs,
                "--output",
                str(tmp_path / "out"),
                "--spliceai-from-gnomad",
            ]
        )

    assert exc.value.code == 2
    assert "cohort" in capsys.readouterr().err
