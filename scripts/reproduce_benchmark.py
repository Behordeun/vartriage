"""Reproduce the full-genome ClinVar benchmark from pinned inputs.

The script has three jobs. It checks every input file against the SHA-256
hashes in ``validation/benchmark_lock.json``. It runs the pipeline over the
frozen truth set. It writes the metrics next to a manifest that records the
code version, the input hashes and the environment, then compares the counts
with the expected values in ``validation/expected_stage3.json``.

Usage:
    python scripts/reproduce_benchmark.py verify --references-dir data/references
    python scripts/reproduce_benchmark.py run --references-dir data/references \
        --out-dir validation_results/reproduce

Exit codes: 0 on success, 1 on a usage or input problem, 2 when an input hash
does not match the lock, 3 when the metrics differ from the expected values.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import re
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK = PROJECT_ROOT / "validation" / "benchmark_lock.json"
DEFAULT_EXPECTED = PROJECT_ROOT / "validation" / "expected_stage3.json"
DEFAULT_TRUTH_DIR = PROJECT_ROOT / "validation" / "truth_set"
DEFAULT_KNOWLEDGE_DIR = PROJECT_ROOT / "validation" / "knowledge"

EXIT_OK = 0
EXIT_USAGE = 1
EXIT_HASH_MISMATCH = 2
EXIT_METRIC_MISMATCH = 3

HASH_CHUNK_BYTES = 8 * 1024 * 1024

# Counts must match exactly. The pipeline is deterministic for fixed inputs,
# so a one-variant difference is a real change in behaviour.
EXACT_FIELDS: tuple[str, ...] = (
    "truth_total",
    "matched",
    "unmatched_truth",
    "counts",
    "confusion",
)

TRACKED_PACKAGES: tuple[str, ...] = (
    "vartriage",
    "pysam",
    "pandas",
    "pyranges",
    "polars",
    "numpy",
)


@dataclass(frozen=True)
class InputCheck:
    """Outcome of comparing one input file with its locked hash."""

    name: str
    path: Path
    expected_sha256: str
    actual_sha256: str | None

    @property
    def is_present(self) -> bool:
        return self.actual_sha256 is not None

    @property
    def is_match(self) -> bool:
        return self.actual_sha256 == self.expected_sha256


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file, read in fixed-size chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(HASH_CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    """Read a JSON object from disk."""
    with path.open(encoding="utf-8") as handle:
        loaded = json.load(handle)
    if not isinstance(loaded, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return loaded


def resolve_input_paths(
    lock: dict[str, Any], references_dir: Path, truth_dir: Path, knowledge_dir: Path
) -> dict[str, Path]:
    """Map each locked input name to the path where it is expected on disk."""
    paths: dict[str, Path] = {}
    for name, entry in lock["references"].items():
        paths[name] = references_dir / entry["file"]
    for name, entry in lock["knowledge"].items():
        paths[f"knowledge/{name}"] = knowledge_dir / entry["file"]
    for name, entry in lock["truth_set"].items():
        paths[f"truth_set/{name}"] = truth_dir / entry["file"]
    return paths


def locked_hashes(lock: dict[str, Any]) -> dict[str, str]:
    """Collect the expected SHA-256 for every locked input name."""
    hashes: dict[str, str] = {}
    for name, entry in lock["references"].items():
        hashes[name] = entry["sha256"]
    for name, entry in lock["knowledge"].items():
        hashes[f"knowledge/{name}"] = entry["sha256"]
    for name, entry in lock["truth_set"].items():
        hashes[f"truth_set/{name}"] = entry["sha256"]
    return hashes


def check_inputs(
    lock: dict[str, Any], references_dir: Path, truth_dir: Path, knowledge_dir: Path
) -> list[InputCheck]:
    """Hash every locked input that exists and compare it with the lock."""
    paths = resolve_input_paths(lock, references_dir, truth_dir, knowledge_dir)
    expected = locked_hashes(lock)
    checks: list[InputCheck] = []
    for name, path in paths.items():
        actual = sha256_file(path) if path.is_file() else None
        checks.append(InputCheck(name, path, expected[name], actual))
    return checks


def report_checks(checks: list[InputCheck]) -> bool:
    """Print one line per input and return True when all inputs match."""
    all_match = True
    for check in checks:
        if not check.is_present:
            status = "MISSING"
        elif check.is_match:
            status = "ok"
        else:
            status = "HASH MISMATCH"
        if status != "ok":
            all_match = False
        print(f"  {status:<13} {check.name}  ({check.path})")
    return all_match


def installed_version_state() -> dict[str, str]:
    """Compare the imported package version with the source tree version.

    An editable install keeps the version from the day it was installed, so a
    checkout that has moved on reports an old number. The manifest records
    both values and flags the difference.
    """
    pyproject_text = (PROJECT_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    match = re.search(r'^version\s*=\s*"([^"]+)"', pyproject_text, flags=re.MULTILINE)
    source_version = match.group(1) if match else "unknown"
    try:
        installed_version = metadata.version("vartriage")
    except metadata.PackageNotFoundError:
        installed_version = "not installed"
    return {
        "source_tree": source_version,
        "installed_metadata": installed_version,
        "is_consistent": str(source_version == installed_version).lower(),
    }


def git_state() -> dict[str, Any]:
    """Return the commit and working-tree state, or an empty marker."""

    def run_git(*args: str) -> str:
        completed = subprocess.run(  # noqa: S603
            ["git", *args],  # noqa: S607
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
        return completed.stdout.strip()

    try:
        return {
            "commit": run_git("rev-parse", "HEAD"),
            "describe": run_git("describe", "--tags", "--always"),
            "is_dirty": bool(run_git("status", "--porcelain", "--untracked-files=no")),
        }
    except (OSError, subprocess.SubprocessError):
        return {"commit": None, "describe": None, "is_dirty": None}


def package_versions() -> dict[str, str]:
    """Record the installed version of each package that can change results."""
    versions: dict[str, str] = {}
    for package in TRACKED_PACKAGES:
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = "not installed"
    return versions


def run_benchmark_cli(
    lock: dict[str, Any],
    references_dir: Path,
    truth_dir: Path,
    knowledge_dir: Path,
    metrics_path: Path,
    scope: str,
) -> int:
    """Run scripts/run_benchmark.py with the locked input layout."""
    scripts_dir = Path(__file__).resolve().parent
    if str(scripts_dir) not in sys.path:
        sys.path.insert(0, str(scripts_dir))
    import run_benchmark

    remote = lock["remote"]
    argv = [
        "--truth-vcf", str(truth_dir / lock["truth_set"]["truth_vcf"]["file"]),
        "--labels", str(truth_dir / lock["truth_set"]["truth_labels"]["file"]),
        "--gtf", str(references_dir / lock["references"]["gencode_gtf"]["file"]),
        "--revel", str(references_dir / lock["references"]["revel"]["file"]),
        "--fasta", str(references_dir / lock["references"]["genome_fasta"]["file"]),
        "--knowledge-dir", str(knowledge_dir),
        "--gnomad-remote", remote["gnomad_preset"],
        "--out", str(metrics_path),
        "--scope", scope,
    ]  # fmt: skip
    return int(run_benchmark.main(argv))


def compare_with_expected(
    observed: dict[str, Any], expected: dict[str, Any]
) -> list[str]:
    """Return one message per field whose observed value differs from expected."""
    return [
        f"{field}: observed {json.dumps(observed.get(field), sort_keys=True)}"
        f" expected {json.dumps(expected.get(field), sort_keys=True)}"
        for field in EXACT_FIELDS
        if observed.get(field) != expected.get(field)
    ]


def write_manifest(
    path: Path,
    *,
    lock_path: Path,
    checks: list[InputCheck],
    metrics_path: Path,
    seconds: float,
    differences: list[str] | None,
    expected_path: Path | None,
) -> None:
    """Write the reproducibility manifest next to the metrics file."""
    manifest = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "command": sys.argv,
        "lock_file": str(lock_path),
        "lock_sha256": sha256_file(lock_path),
        "version": installed_version_state(),
        "git": git_state(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": package_versions(),
        "inputs": {
            check.name: {"sha256": check.actual_sha256, "matches_lock": check.is_match}
            for check in checks
        },
        "metrics_file": str(metrics_path),
        "metrics_sha256": sha256_file(metrics_path),
        "expected_file": str(expected_path) if expected_path else None,
        "differs_from_expected": differences,
        "run_seconds": round(seconds, 1),
    }
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def command_verify(args: argparse.Namespace) -> int:
    """Hash the inputs and report. Exit 2 when any file is missing or differs."""
    lock = load_json(args.lock)
    checks = check_inputs(lock, args.references_dir, args.truth_dir, args.knowledge_dir)
    print(f"Checking {len(checks)} inputs against {args.lock.name}")
    return EXIT_OK if report_checks(checks) else EXIT_HASH_MISMATCH


def command_run(args: argparse.Namespace) -> int:
    """Verify inputs, run the benchmark, write the manifest, compare."""
    lock = load_json(args.lock)
    checks = check_inputs(lock, args.references_dir, args.truth_dir, args.knowledge_dir)
    print(f"Checking {len(checks)} inputs against {args.lock.name}")
    if not report_checks(checks):
        if not args.skip_verify:
            print("Input check failed. Fix the files above or pass --skip-verify.")
            return EXIT_HASH_MISMATCH
        print("Continuing despite the mismatch because --skip-verify was given.")

    version_state = installed_version_state()
    if version_state["is_consistent"] != "true":
        print(
            "warning: installed vartriage metadata says "
            f"{version_state['installed_metadata']} but the source tree is "
            f"{version_state['source_tree']}. Run `uv sync` so provenance is correct."
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = args.out_dir / "metrics.json"
    started = time.monotonic()
    status = run_benchmark_cli(
        lock,
        args.references_dir,
        args.truth_dir,
        args.knowledge_dir,
        metrics_path,
        args.scope,
    )
    seconds = time.monotonic() - started
    if status != 0:
        return EXIT_USAGE

    observed = load_json(metrics_path)
    differences: list[str] | None = None
    expected_path: Path | None = None
    if args.expected is not None and args.expected.is_file():
        expected_path = args.expected
        differences = compare_with_expected(observed, load_json(args.expected))

    write_manifest(
        args.out_dir / "manifest.json",
        lock_path=args.lock,
        checks=checks,
        metrics_path=metrics_path,
        seconds=seconds,
        differences=differences,
        expected_path=expected_path,
    )
    print(f"Wrote {metrics_path} and {args.out_dir / 'manifest.json'}")

    if differences:
        print("Metrics differ from the expected values:")
        for line in differences:
            print(f"  {line}")
        return EXIT_METRIC_MISMATCH
    if differences is not None:
        print("Metrics match the expected values exactly.")
    return EXIT_OK


def build_parser() -> argparse.ArgumentParser:
    """Create the command-line parser."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    def add_common(target: argparse.ArgumentParser) -> None:
        target.add_argument("--references-dir", type=Path, required=True)
        target.add_argument("--truth-dir", type=Path, default=DEFAULT_TRUTH_DIR)
        target.add_argument("--knowledge-dir", type=Path, default=DEFAULT_KNOWLEDGE_DIR)
        target.add_argument("--lock", type=Path, default=DEFAULT_LOCK)

    verify = sub.add_parser("verify", help="Hash inputs and compare with the lock.")
    add_common(verify)
    verify.set_defaults(handler=command_verify)

    run = sub.add_parser(
        "run", help="Run the benchmark and write metrics and manifest."
    )
    add_common(run)
    run.add_argument("--out-dir", type=Path, required=True)
    run.add_argument("--expected", type=Path, default=DEFAULT_EXPECTED)
    run.add_argument("--scope", default="full-genome-reproduction")
    run.add_argument(
        "--skip-verify",
        action="store_true",
        help="Continue after an input mismatch. The manifest records the mismatch.",
    )
    run.set_defaults(handler=command_run)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point."""
    args = build_parser().parse_args(argv)
    try:
        return int(args.handler(args))
    except (OSError, ValueError, KeyError) as error:
        print(f"error: {error}", file=sys.stderr)
        return EXIT_USAGE


if __name__ == "__main__":
    raise SystemExit(main())
