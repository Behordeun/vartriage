"""Missense-subset regression check for GIAB pipeline output.

GIAB HG002 has no pathogenic truth set, so this measures the specificity side
of missense triage on a healthy genome: how many missense calls reach
Pathogenic/Likely Pathogenic (false-positive proxy), how often PP3 and BP4
fire, and how much of the subset has a REVEL score. It does not measure
sensitivity; that comes from the ClinGen eRepo benchmark (see docs/validation.md).

Workflow when changing a predictor or its thresholds::

    python -m vartriage.validation.missense_regression results.json --write-baseline before.json
    # ... change the predictor, rerun the pipeline ...
    python -m vartriage.validation.missense_regression results2.json --baseline before.json
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

_PLP = {"Pathogenic", "Likely_Pathogenic"}
_PP3_TAGS = {"PP3", "PP3_Moderate", "PP3_Strong"}
_BP4_TAGS = {"BP4", "BP4_Moderate"}


def summarize(variants: list[dict[str, Any]]) -> dict[str, Any]:
    """Summarize the Missense subset of a pipeline JSON result list."""
    subset = [v for v in variants if v.get("functional_consequence") == "Missense"]
    n = len(subset)
    tiers = Counter(v.get("acmg_classification", "unknown") for v in subset)

    def rate(count: int) -> float:
        return count / n if n else 0.0

    tags = [set(v.get("evidence_tags") or []) for v in subset]
    return {
        "n_missense": n,
        "tier_counts": dict(sorted(tiers.items())),
        "plp_rate": rate(sum(tiers[t] for t in _PLP)),
        "pp3_rate": rate(sum(1 for t in tags if t & _PP3_TAGS)),
        "bp4_rate": rate(sum(1 for t in tags if t & _BP4_TAGS)),
        "revel_coverage": rate(
            sum(1 for v in subset if v.get("revel_score") is not None)
        ),
    }


def compare(
    baseline: dict[str, Any],
    current: dict[str, Any],
    max_plp_increase: float = 0.002,
    max_rate_shift: float = 0.02,
) -> list[str]:
    """Return human-readable regressions of ``current`` against ``baseline``.

    A rise in the P/LP rate beyond ``max_plp_increase`` (absolute) is a
    specificity regression. PP3, BP4 and REVEL-coverage rates may move by at
    most ``max_rate_shift`` in either direction before the change is flagged
    for review.
    """
    problems: list[str] = []
    if baseline["n_missense"] != current["n_missense"]:
        problems.append(
            f"missense count changed: {baseline['n_missense']} -> {current['n_missense']}"
            " (different input or consequence calling)"
        )
    plp_delta = current["plp_rate"] - baseline["plp_rate"]
    if plp_delta > max_plp_increase:
        problems.append(f"plp_rate rose by {plp_delta:+.4f} (limit {max_plp_increase})")
    for key in ("pp3_rate", "bp4_rate", "revel_coverage"):
        delta = current[key] - baseline[key]
        if abs(delta) > max_rate_shift:
            problems.append(
                f"{key} shifted by {delta:+.4f} (limit +/-{max_rate_shift})"
            )
    return problems


def _load_variants(path: Path) -> list[dict[str, Any]]:
    data = json.loads(path.read_text())
    if isinstance(data, dict):
        if "variants" not in data:
            raise ValueError(f"{path}: JSON object has no 'variants' key")
        variants = data["variants"]
    else:
        variants = data
    if not isinstance(variants, list):
        raise ValueError(f"{path}: expected a list of variants")
    return variants


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("results", type=Path, help="Pipeline JSON output")
    parser.add_argument("--baseline", type=Path, help="Baseline summary to compare to")
    parser.add_argument("--write-baseline", type=Path, help="Write summary here")
    args = parser.parse_args(argv)

    if args.baseline and args.baseline == args.write_baseline:
        print("Error: --baseline and --write-baseline must differ", file=sys.stderr)
        return 2
    try:
        summary = summarize(_load_variants(args.results))
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    if summary["n_missense"] == 0:
        print(f"Error: {args.results} has no Missense variants", file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2))
    if args.write_baseline:
        args.write_baseline.write_text(json.dumps(summary, indent=2) + "\n")
    if args.baseline:
        problems = compare(json.loads(args.baseline.read_text()), summary)
        for p in problems:
            print(f"REGRESSION: {p}", file=sys.stderr)
        return 1 if problems else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
