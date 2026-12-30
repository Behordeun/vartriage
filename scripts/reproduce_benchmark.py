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

    python scripts/reproduce_benchmark.py rebuild-truth --work-dir /tmp/truth_work

Exit codes: 0 on success, 1 on a usage or pipeline problem, 2 when an input hash
does not match the lock, 3 when the metrics differ from the expected values.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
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
from typing import Any, NoReturn

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK = PROJECT_ROOT / "validation" / "benchmark_lock.json"
DEFAULT_EXPECTED = PROJECT_ROOT / "validation" / "expected_stage3.json"
DEFAULT_TRUTH_DIR = PROJECT_ROOT / "validation" / "truth_set"
DEFAULT_KNOWLEDGE_DIR = PROJECT_ROOT / "validation" / "knowledge"

EXIT_OK = 0
EXIT_USAGE = 1
EXIT_HASH_MISMATCH = 2
EXIT_METRIC_MISMATCH = 3
EXIT_INCOMPLETE_LOOKUPS = 4

HASH_CHUNK_BYTES = 8 * 1024 * 1024
TRUTH_BUILD_TIMEOUT_SECONDS = 3600

# Counts must match exactly. The pipeline is deterministic for fixed inputs
# once every remote lookup has completed, which the run checks before
# comparing, so a one-variant difference is then a real change in behaviour.
EXACT_FIELDS: tuple[str, ...] = (
    "truth_total",
    "matched",
    "unmatched_truth",
    "counts",
    "confusion",
    "cohen_kappa",
    "vus_tier",
    "by_consequence",
)

# The pinned gnomAD v4.1.1 release has no mitochondrial VCF, so these variants
# never get a remote lookup and are left out of the completeness check.
CHROMOSOMES_WITHOUT_GNOMAD_FILE: frozenset[str] = frozenset({"chrM", "chrMT", "MT"})

TRACKED_PACKAGES: tuple[str, ...] = (
    "vartriage",
    "pysam",
    "pandas",
    "pyranges",
    "polars",
    "numpy",
)


@dataclass(frozen=True)
class BenchmarkSpec:
    """Where one benchmark's truth set and expected counts live."""

    truth_key: str
    truth_dir: Path
    expected: Path
    runner_flags: tuple[str, ...] = ()
    builder_flags: tuple[str, ...] = ()


BENCHMARKS: dict[str, BenchmarkSpec] = {
    "stage3": BenchmarkSpec(
        truth_key="truth_set",
        truth_dir=DEFAULT_TRUTH_DIR,
        expected=DEFAULT_EXPECTED,
    ),
    "erepo": BenchmarkSpec(
        truth_key="erepo_truth_set",
        truth_dir=PROJECT_ROOT / "validation" / "erepo_truth_set",
        expected=PROJECT_ROOT / "validation" / "expected_erepo.json",
        runner_flags=("--stratify",),
        builder_flags=("--include-vus",),
    ),
    # Same truth set as erepo, with SpliceAI read from the gnomAD records the
    # run already fetches. Its expected file is separate, so the two runs
    # measure the effect of that one source.
    "erepo-gnomad-spliceai": BenchmarkSpec(
        truth_key="erepo_truth_set",
        truth_dir=PROJECT_ROOT / "validation" / "erepo_truth_set",
        expected=PROJECT_ROOT / "validation" / "expected_erepo_gnomad_spliceai.json",
        runner_flags=("--stratify", "--spliceai-from-gnomad"),
        builder_flags=("--include-vus",),
    ),
}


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
    lock: dict[str, Any],
    references_dir: Path,
    truth_dir: Path,
    knowledge_dir: Path,
    truth_key: str = "truth_set",
) -> dict[str, Path]:
    """Map each locked input name to the path where it is expected on disk."""
    paths: dict[str, Path] = {}
    for name, entry in lock["references"].items():
        paths[name] = references_dir / entry["file"]
    for name, entry in lock["knowledge"].items():
        paths[f"knowledge/{name}"] = knowledge_dir / entry["file"]
    for name, entry in lock[truth_key].items():
        paths[f"{truth_key}/{name}"] = truth_dir / entry["file"]
    return paths


def locked_hashes(lock: dict[str, Any], truth_key: str = "truth_set") -> dict[str, str]:
    """Collect the expected SHA-256 for every locked input name."""
    hashes: dict[str, str] = {}
    for name, entry in lock["references"].items():
        hashes[name] = entry["sha256"]
    for name, entry in lock["knowledge"].items():
        hashes[f"knowledge/{name}"] = entry["sha256"]
    for name, entry in lock[truth_key].items():
        hashes[f"{truth_key}/{name}"] = entry["sha256"]
    return hashes


def check_inputs(
    lock: dict[str, Any],
    references_dir: Path,
    truth_dir: Path,
    knowledge_dir: Path,
    truth_key: str = "truth_set",
) -> list[InputCheck]:
    """Hash every locked input that exists and compare it with the lock."""
    paths = resolve_input_paths(
        lock, references_dir, truth_dir, knowledge_dir, truth_key
    )
    expected = locked_hashes(lock, truth_key)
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
            "is_dirty": bool(run_git("status", "--porcelain")),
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


def load_sibling_script(name: str) -> Any:
    """Load ``scripts/<name>.py`` by path, so a stale module cache cannot be reused."""
    module_path = Path(__file__).resolve().parent / f"{name}.py"
    spec = importlib.util.spec_from_file_location(
        f"vartriage_script_{name}", module_path
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_benchmark_cli(
    lock: dict[str, Any],
    references_dir: Path,
    truth_dir: Path,
    knowledge_dir: Path,
    metrics_path: Path,
    scope: str,
    remote_cache: Path,
    spec: BenchmarkSpec = BENCHMARKS["stage3"],
) -> int:
    """Run scripts/run_benchmark.py with the locked input layout."""
    run_benchmark = load_sibling_script("run_benchmark")
    remote = lock["remote"]
    truth = lock[spec.truth_key]
    argv = [
        "--truth-vcf", str(truth_dir / truth["truth_vcf"]["file"]),
        "--labels", str(truth_dir / truth["truth_labels"]["file"]),
        "--gtf", str(references_dir / lock["references"]["gencode_gtf"]["file"]),
        "--revel", str(references_dir / lock["references"]["revel"]["file"]),
        "--fasta", str(references_dir / lock["references"]["genome_fasta"]["file"]),
        "--knowledge-dir", str(knowledge_dir),
        "--gnomad-remote", remote["gnomad_preset"],
        "--remote-cache", str(remote_cache),
        "--out", str(metrics_path),
        "--scope", scope,
        *spec.runner_flags,
    ]  # fmt: skip
    return int(run_benchmark.main(argv))


def unresolved_remote_lookups(
    lock: dict[str, Any],
    truth_dir: Path,
    remote_cache: Path,
    spec: BenchmarkSpec,
) -> int:
    """Count truth variants without a completed remote gnomAD lookup.

    A remote query that fails, even after the deferred retries, is never
    cached, so a variant absent from the run's cache is one whose population
    data or global frequency is missing from the figures. Reads the cache
    only; makes no network request.
    """
    from vartriage.remote.config import RemoteTabixConfig
    from vartriage.remote.gnomad import RemoteTabixGnomAD

    labels = truth_dir / lock[spec.truth_key]["truth_labels"]["file"]
    with labels.open(encoding="utf-8", newline="") as handle:
        variants = [
            (row["chrom"], int(row["pos"]), row["ref"], row["alt"])
            for row in csv.DictReader(handle, delimiter="\t")
            if row["chrom"] not in CHROMOSOMES_WITHOUT_GNOMAD_FILE
        ]
    backend = RemoteTabixGnomAD(
        RemoteTabixConfig(
            gnomad_remote_url=lock["remote"]["gnomad_preset"],
            cache_path=remote_cache,
            cache_ttl_days=-1,
        )
    )
    try:
        return len(backend.uncached_variants(variants))
    finally:
        backend.close()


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
    remote_cache: Path,
    cache_started_empty: bool,
    unresolved_lookups: int,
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
        "remote_cache": str(remote_cache),
        "remote_cache_started_empty": cache_started_empty,
        "unresolved_remote_lookups": unresolved_lookups,
    }
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def command_verify(args: argparse.Namespace) -> int:
    """Hash the inputs and report. Exit 2 when any file is missing or differs."""
    lock = load_json(args.lock)
    checks = check_inputs(
        lock,
        args.references_dir,
        args.truth_dir,
        args.knowledge_dir,
        args.spec.truth_key,
    )
    print(f"Checking {len(checks)} inputs against {args.lock.name}")
    return EXIT_OK if report_checks(checks) else EXIT_HASH_MISMATCH


def command_run(args: argparse.Namespace) -> int:
    """Verify inputs, run the benchmark, write the manifest, compare."""
    if not args.no_compare and not args.expected.is_file():
        print(
            f"error: expected-counts file not found: {args.expected}. "
            "Pass --no-compare to run without a comparison.",
            file=sys.stderr,
        )
        return EXIT_USAGE
    lock = load_json(args.lock)
    checks = check_inputs(
        lock,
        args.references_dir,
        args.truth_dir,
        args.knowledge_dir,
        args.spec.truth_key,
    )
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
    manifest_path = args.out_dir / "manifest.json"
    # Remove results from an earlier run so a failed attempt cannot leave files
    # that look like its own output.
    metrics_path.unlink(missing_ok=True)
    manifest_path.unlink(missing_ok=True)
    # A cache shared with other runs can hold entries written under a different
    # preset, so the default is a cache that starts empty with the output.
    remote_cache = args.remote_cache or (args.out_dir / "remote_cache.db")
    cache_started_empty = not remote_cache.exists()
    started = time.monotonic()
    status = run_benchmark_cli(
        lock,
        args.references_dir,
        args.truth_dir,
        args.knowledge_dir,
        metrics_path,
        args.scope,
        remote_cache,
        args.spec,
    )
    seconds = time.monotonic() - started
    if status != 0:
        return EXIT_USAGE

    unresolved = unresolved_remote_lookups(
        lock, args.truth_dir, remote_cache, args.spec
    )
    observed = load_json(metrics_path)
    differences: list[str] | None = None
    expected_path: Path | None = None
    if not args.no_compare:
        expected_path = args.expected
        differences = compare_with_expected(observed, load_json(args.expected))

    write_manifest(
        manifest_path,
        lock_path=args.lock,
        checks=checks,
        metrics_path=metrics_path,
        seconds=seconds,
        differences=differences,
        expected_path=expected_path,
        remote_cache=remote_cache,
        cache_started_empty=cache_started_empty,
        unresolved_lookups=unresolved,
    )
    print(f"Wrote {metrics_path} and {manifest_path}")

    if unresolved:
        print(
            f"error: {unresolved} truth variants have no completed remote gnomAD "
            "lookup, so these figures are incomplete. Rerun with the same "
            "--out-dir (or --remote-cache) to query only those variants again."
        )
        return EXIT_INCOMPLETE_LOOKUPS

    if differences:
        print("Metrics differ from the expected values:")
        for line in differences:
            print(f"  {line}")
        return EXIT_METRIC_MISMATCH
    if differences is not None:
        print("Metrics match the expected values exactly.")
    return EXIT_OK


def command_rebuild_truth(args: argparse.Namespace) -> int:
    """Rebuild the truth set from the pinned ClinVar archive and compare hashes."""
    lock = load_json(args.lock)
    source = lock["truth_set_source"]
    fetcher = load_sibling_script("fetch_benchmark_references")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    archive = fetcher.safe_child(args.work_dir, Path(source["url"]).name)

    print(f"Fetching {source['url']}")
    fetcher.download_with_resume(source["url"], archive, source["size_bytes"])
    actual = sha256_file(archive)
    if actual != source["sha256"]:
        archive.unlink(missing_ok=True)
        print(f"ClinVar archive sha256 {actual} does not match the lock.")
        return EXIT_HASH_MISMATCH

    rebuild_dir = args.work_dir / "truth_rebuild"
    builder = Path(__file__).resolve().parent / "build_truth_set.py"
    completed = subprocess.run(  # noqa: S603
        [
            sys.executable,
            str(builder),
            "--clinvar",
            str(archive),
            "--out-dir",
            str(rebuild_dir),
            "--fasta",
            str(args.references_dir / lock["references"]["genome_fasta"]["file"]),
            *args.spec.builder_flags,
        ],
        check=False,
        timeout=TRUTH_BUILD_TIMEOUT_SECONDS,
    )
    if completed.returncode != 0:
        print("build_truth_set.py failed.", file=sys.stderr)
        return EXIT_USAGE

    mismatched = [
        name
        for name, entry in lock[args.spec.truth_key].items()
        if not (rebuild_dir / entry["file"]).is_file()
        or sha256_file(rebuild_dir / entry["file"]) != entry["sha256"]
    ]
    for name in lock[args.spec.truth_key]:
        print(f"  {'DIFFERS' if name in mismatched else 'identical':<9} {name}")
    return EXIT_HASH_MISMATCH if mismatched else EXIT_OK


class _UsageParser(argparse.ArgumentParser):
    """Argument parser that exits with EXIT_USAGE instead of argparse's status 2.

    Status 2 is reserved for an input hash mismatch in this script.
    """

    def error(self, message: str) -> NoReturn:
        self.print_usage(sys.stderr)
        print(f"error: {message}", file=sys.stderr)
        raise SystemExit(EXIT_USAGE)


def build_parser() -> argparse.ArgumentParser:
    """Create the command-line parser."""
    parser = _UsageParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    def add_benchmark(target: argparse.ArgumentParser) -> None:
        target.add_argument(
            "--benchmark",
            choices=sorted(BENCHMARKS),
            default="stage3",
            help="Which benchmark to check or run. Default: stage3.",
        )

    def add_common(target: argparse.ArgumentParser) -> None:
        add_benchmark(target)
        target.add_argument("--references-dir", type=Path, required=True)
        target.add_argument(
            "--truth-dir",
            type=Path,
            default=None,
            help="Truth-set directory. Default: the benchmark's directory in validation/.",
        )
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
    run.add_argument(
        "--expected",
        type=Path,
        default=None,
        help="Expected counts. Default: the benchmark's file in validation/.",
    )
    run.add_argument("--scope", default="full-genome-reproduction")
    run.add_argument(
        "--remote-cache",
        type=Path,
        default=None,
        help="Reuse this remote-lookup cache. Default: a new cache inside --out-dir.",
    )
    run.add_argument(
        "--no-compare",
        action="store_true",
        help="Run without comparing the counts to the expected file.",
    )
    run.add_argument(
        "--skip-verify",
        action="store_true",
        help="Continue after an input mismatch. The manifest records the mismatch.",
    )
    run.set_defaults(handler=command_run)

    rebuild = sub.add_parser(
        "rebuild-truth",
        help="Rebuild the truth set from the pinned ClinVar archive and compare hashes.",
    )
    add_benchmark(rebuild)
    rebuild.add_argument("--work-dir", type=Path, required=True)
    rebuild.add_argument(
        "--references-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "references",
        help="Directory holding the pinned GRCh38 FASTA used for normalisation.",
    )
    rebuild.add_argument("--lock", type=Path, default=DEFAULT_LOCK)
    rebuild.set_defaults(handler=command_rebuild_truth)
    return parser


def resolve_benchmark_defaults(args: argparse.Namespace) -> argparse.Namespace:
    """Attach the benchmark spec and fill paths the user did not give."""
    args.spec = BENCHMARKS[args.benchmark]
    if getattr(args, "truth_dir", "absent") is None:
        args.truth_dir = args.spec.truth_dir
    if getattr(args, "expected", "absent") is None:
        args.expected = args.spec.expected
    return args


def main(argv: list[str] | None = None) -> int:
    """Entry point."""
    args = resolve_benchmark_defaults(build_parser().parse_args(argv))
    try:
        return int(args.handler(args))
    except (OSError, ValueError, KeyError) as error:
        print(f"error: {error}", file=sys.stderr)
        return EXIT_USAGE


if __name__ == "__main__":
    raise SystemExit(main())
