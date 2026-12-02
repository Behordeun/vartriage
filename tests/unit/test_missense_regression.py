"""Tests for the GIAB missense-subset regression helper."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from vartriage.validation.missense_regression import compare, main, summarize


def _v(cons: str, tier: str, tags: list[str], revel: float | None) -> dict[str, Any]:
    return {
        "functional_consequence": cons,
        "acmg_classification": tier,
        "evidence_tags": tags,
        "revel_score": revel,
    }


VARIANTS = [
    _v("Missense", "VUS", ["PM2", "PP3"], 0.7),
    _v("Missense", "Likely_Benign", ["BP4"], 0.1),
    _v("Missense", "Likely_Pathogenic", ["PM2", "PP3_Strong", "PM1"], 0.95),
    _v("Missense", "VUS", [], None),
    _v("Synonymous", "VUS", [], None),
]


def test_summarize_counts_only_missense() -> None:
    s = summarize(VARIANTS)
    assert s["n_missense"] == 4
    assert s["tier_counts"] == {"Likely_Benign": 1, "Likely_Pathogenic": 1, "VUS": 2}
    assert s["plp_rate"] == 0.25
    assert s["pp3_rate"] == 0.5
    assert s["bp4_rate"] == 0.25
    assert s["revel_coverage"] == 0.75


def test_summarize_empty_subset_is_zero_not_error() -> None:
    s = summarize([_v("Synonymous", "VUS", [], None)])
    assert s["n_missense"] == 0 and s["plp_rate"] == 0.0


def test_identical_runs_pass() -> None:
    assert compare(summarize(VARIANTS), summarize(VARIANTS)) == []


def test_plp_increase_is_flagged_but_decrease_is_not() -> None:
    base = summarize(VARIANTS)
    worse = {**base, "plp_rate": base["plp_rate"] + 0.01}
    better = {**base, "plp_rate": base["plp_rate"] - 0.01}
    assert any("plp_rate" in p for p in compare(base, worse))
    assert compare(base, better) == []


def test_rate_shift_and_count_change_flagged() -> None:
    base = summarize(VARIANTS)
    shifted = {**base, "pp3_rate": base["pp3_rate"] + 0.1, "n_missense": 5}
    problems = compare(base, shifted)
    assert any("pp3_rate" in p for p in problems)
    assert any("missense count" in p for p in problems)


def test_cli_baseline_roundtrip(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "r.json"
    results.write_text(json.dumps(VARIANTS))
    base = tmp_path / "b.json"
    assert main([str(results), "--write-baseline", str(base)]) == 0
    assert main([str(results), "--baseline", str(base)]) == 0

    changed = [_v("Missense", "Pathogenic", ["PP3_Strong"], 0.99)] * 4
    results.write_text(json.dumps({"variants": changed}))
    assert main([str(results), "--baseline", str(base)]) == 1
    assert "REGRESSION" in capsys.readouterr().err


def test_cli_rejects_dict_without_variants_key(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "r.json"
    results.write_text(json.dumps({"calls": VARIANTS}))
    assert main([str(results)]) == 2
    assert "no 'variants' key" in capsys.readouterr().err


def test_cli_rejects_results_without_missense(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "r.json"
    results.write_text(json.dumps([_v("Synonymous", "VUS", [], None)]))
    base = tmp_path / "b.json"
    assert main([str(results), "--write-baseline", str(base)]) == 2
    assert not base.exists()
    assert "no Missense variants" in capsys.readouterr().err


def test_cli_rejects_same_baseline_and_write_path(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    results = tmp_path / "r.json"
    results.write_text(json.dumps(VARIANTS))
    base = tmp_path / "b.json"
    base.write_text("{}")
    assert (
        main([str(results), "--baseline", str(base), "--write-baseline", str(base)])
        == 2
    )
    assert base.read_text() == "{}"
    assert "must differ" in capsys.readouterr().err
