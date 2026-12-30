"""Unit tests for the benchmark reproduction scripts and the committed lock."""

from __future__ import annotations

import hashlib
import json
import re
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

from scripts import fetch_benchmark_references as fetcher
from scripts import reproduce_benchmark as repro

PROJECT_ROOT = Path(__file__).resolve().parents[2]
HEX_64 = re.compile(r"^[0-9a-f]{64}$")


def _write(path: Path, content: bytes) -> str:
    path.write_bytes(content)
    return hashlib.sha256(content).hexdigest()


def _tiny_lock(references_dir: Path, truth_dir: Path, knowledge_dir: Path) -> dict:
    return {
        "references": {
            "gencode_gtf": {
                "file": "genes.gtf",
                "sha256": _write(references_dir / "genes.gtf", b"gtf"),
            }
        },
        "knowledge": {
            "constraint": {
                "file": "constraint.tsv",
                "sha256": _write(knowledge_dir / "constraint.tsv", b"gene\n"),
            }
        },
        "truth_set": {
            "truth_vcf": {
                "file": "truth.vcf",
                "sha256": _write(truth_dir / "truth.vcf", b"##vcf\n"),
            }
        },
    }


@pytest.fixture
def layout(tmp_path: Path) -> tuple[Path, Path, Path]:
    references, truth, knowledge = (tmp_path / n for n in ("refs", "truth", "know"))
    for directory in (references, truth, knowledge):
        directory.mkdir()
    return references, truth, knowledge


def test_sha256_file_matches_hashlib_for_multi_chunk_input(tmp_path: Path) -> None:
    payload = b"acgt" * (repro.HASH_CHUNK_BYTES // 4 + 10)
    path = tmp_path / "blob.bin"
    path.write_bytes(payload)

    assert repro.sha256_file(path) == hashlib.sha256(payload).hexdigest()


def test_check_inputs_reports_every_input_ok_when_hashes_match(layout) -> None:
    references, truth, knowledge = layout
    lock = _tiny_lock(references, truth, knowledge)

    checks = repro.check_inputs(lock, references, truth, knowledge)

    assert {check.name for check in checks} == {
        "gencode_gtf",
        "knowledge/constraint",
        "truth_set/truth_vcf",
    }
    assert all(check.is_match for check in checks), "expected every input to match"


def test_check_inputs_flags_a_modified_file_as_mismatch(layout) -> None:
    references, truth, knowledge = layout
    lock = _tiny_lock(references, truth, knowledge)
    (references / "genes.gtf").write_bytes(b"edited")

    by_name = {
        c.name: c for c in repro.check_inputs(lock, references, truth, knowledge)
    }

    assert by_name["gencode_gtf"].is_present
    assert not by_name["gencode_gtf"].is_match, "edited file must not match the lock"
    assert by_name["truth_set/truth_vcf"].is_match


def test_check_inputs_flags_an_absent_file_as_missing(layout) -> None:
    references, truth, knowledge = layout
    lock = _tiny_lock(references, truth, knowledge)
    (truth / "truth.vcf").unlink()

    by_name = {
        c.name: c for c in repro.check_inputs(lock, references, truth, knowledge)
    }

    assert not by_name["truth_set/truth_vcf"].is_present


def test_compare_with_expected_accepts_identical_counts() -> None:
    observed = {
        "truth_total": 10,
        "matched": 10,
        "unmatched_truth": 0,
        "counts": {"tp": 4, "fp": 1},
        "confusion": {"VUS": {"Pathogenic": 3}},
    }

    assert repro.compare_with_expected(observed, dict(observed)) == []


def test_compare_with_expected_names_the_field_that_moved_by_one_variant() -> None:
    expected = {
        "truth_total": 10,
        "matched": 10,
        "unmatched_truth": 0,
        "counts": {"tp": 4, "fp": 1},
        "confusion": {},
    }
    observed = {**expected, "counts": {"tp": 5, "fp": 1}}

    differences = repro.compare_with_expected(observed, expected)

    assert len(differences) == 1
    assert differences[0].startswith("counts:"), differences


def test_committed_inputs_match_the_lock() -> None:
    lock = repro.load_json(repro.DEFAULT_LOCK)

    checks = repro.check_inputs(
        lock,
        references_dir=PROJECT_ROOT / "data" / "references",
        truth_dir=repro.DEFAULT_TRUTH_DIR,
        knowledge_dir=repro.DEFAULT_KNOWLEDGE_DIR,
    )

    committed = [c for c in checks if c.name.startswith(("truth_set/", "knowledge/"))]
    expected_count = len(lock["truth_set"]) + len(lock["knowledge"])
    assert len(committed) == expected_count, "every committed input must be checked"
    bad = [c.name for c in committed if not c.is_match]
    assert not bad, f"committed validation files differ from the lock: {bad}"


def test_lock_entries_carry_full_hashes_and_download_sources() -> None:
    lock = repro.load_json(repro.DEFAULT_LOCK)

    for name, entry in lock["references"].items():
        assert HEX_64.match(entry["sha256"]), f"{name}: sha256 is not 64 hex digits"
        source = entry["source"]
        assert HEX_64.match(source["sha256"]), f"{name}: download sha256 malformed"
        assert source["size_bytes"] > 0, f"{name}: download size missing"
        assert source["url"].startswith("https://"), f"{name}: url must use https"
        assert source["derive"] in {"gunzip", "revel_zip_to_tsv"}, name
    for section in ("knowledge", "truth_set"):
        for name, entry in lock[section].items():
            assert HEX_64.match(entry["sha256"]), f"{section}/{name}: bad sha256"


def test_expected_counts_are_consistent_with_the_confusion_matrix() -> None:
    expected = repro.load_json(repro.DEFAULT_EXPECTED)
    counts = expected["counts"]
    confusion = expected["confusion"]

    positive_truth = sum(row.get("Pathogenic", 0) for row in confusion.values())
    negative_truth = sum(row.get("Benign", 0) for row in confusion.values())
    called_positive = (
        confusion["Pathogenic"]["Pathogenic"]
        + confusion["Likely_Pathogenic"]["Pathogenic"]
    )

    assert positive_truth + negative_truth == expected["truth_total"]
    assert counts["tp"] == called_positive
    assert counts["tp"] + counts["fn"] == positive_truth
    assert counts["vus_on_positive"] == confusion["VUS"]["Pathogenic"]
    assert counts["vus_on_negative"] == confusion["VUS"]["Benign"]


def _make_flaky_handler(payload: bytes, drop_after: int):
    """Build a handler class with its own state, so tests never share it.

    The first full-body request is cut off after ``drop_after`` bytes. A second
    request without a Range header is refused, so a downloader that restarts from
    byte zero fails the test instead of passing by luck.
    """
    state = {"dropped": False, "requested_ranges": []}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_args: object) -> None:
            return

        def do_GET(self) -> None:
            header = self.headers.get("Range")
            state["requested_ranges"].append(header)
            if header is None and state["dropped"]:
                self.send_error(400, "restart without Range")
                return
            start = int(header.split("=")[1].split("-")[0]) if header else 0
            body = payload[start:]
            self.send_response(206 if header else 200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            if not state["dropped"]:
                state["dropped"] = True
                self.wfile.write(body[:drop_after])
                self.wfile.flush()
                self.close_connection = True
                return
            self.wfile.write(body)

    return Handler, state


@pytest.fixture
def flaky_server():
    payload = bytes(range(256)) * 400
    drop_after = len(payload) // 3
    handler, state = _make_flaky_handler(payload, drop_after)
    server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server, payload, drop_after, state
    server.shutdown()
    server.server_close()


def test_download_resumes_from_the_received_offset_after_server_closes_early(
    flaky_server, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server, payload, drop_after, state = flaky_server
    monkeypatch.setattr(fetcher, "RETRY_PAUSE_SECONDS", 0)
    url = f"http://127.0.0.1:{server.server_address[1]}/file.bin"
    destination = tmp_path / "file.bin"

    fetcher.download_with_resume(
        url, destination, len(payload), allowed_schemes=("http",)
    )

    assert state["dropped"], "server never truncated, resume not exercised"
    assert state["requested_ranges"][-1] == f"bytes={drop_after}-", (
        "retry must ask for the bytes after the ones already on disk"
    )
    assert destination.read_bytes() == payload, (
        "resumed download must be byte-identical"
    )


def test_download_rejects_a_url_scheme_outside_the_allowlist(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not allowed"):
        fetcher.download_with_resume("file:///etc/hosts", tmp_path / "hosts", 10)


@pytest.mark.parametrize("name", ["../escape.bin", "/tmp/absolute.bin", "a/../../b"])
def test_safe_child_rejects_names_that_leave_the_directory(
    tmp_path: Path, name: str
) -> None:
    with pytest.raises(ValueError, match="outside"):
        fetcher.safe_child(tmp_path, name)


def test_safe_child_accepts_a_plain_file_name(tmp_path: Path) -> None:
    assert fetcher.safe_child(tmp_path, "ok.bin") == (tmp_path / "ok.bin").resolve()


def test_full_size_download_with_the_wrong_hash_is_removed(tmp_path: Path) -> None:
    payload = b"not the locked bytes"
    entry = {
        "file": "out.txt",
        "sha256": "0" * 64,
        "source": {
            "url": "https://example.invalid/archive.gz",
            "download_name": "archive.gz",
            "size_bytes": len(payload),
            "sha256": "1" * 64,
            "derive": "gunzip",
        },
    }
    (tmp_path / "archive.gz").write_bytes(payload)

    with pytest.raises(RuntimeError, match="does not match"):
        fetcher.prepare_reference("sample", entry, tmp_path, keep=False)

    assert not (tmp_path / "archive.gz").exists(), (
        "a bad full-size download must be deleted so the next run fetches it again"
    )


def test_verify_hash_rejects_a_file_with_the_wrong_digest(tmp_path: Path) -> None:
    path = tmp_path / "x.bin"
    path.write_bytes(b"content")

    with pytest.raises(RuntimeError, match="does not match"):
        fetcher.verify_hash(path, "0" * 64, "sample")


def test_locked_hashes_cover_every_resolved_path(layout) -> None:
    references, truth, knowledge = layout
    lock = _tiny_lock(references, truth, knowledge)

    paths = repro.resolve_input_paths(lock, references, truth, knowledge)

    assert set(paths) == set(repro.locked_hashes(lock))


def test_ensure_fasta_index_creates_the_fai_next_to_the_fasta(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nACGTACGT\n", encoding="utf-8")

    fetcher.ensure_fasta_index(fasta)

    assert (tmp_path / "ref.fa.fai").is_file(), "pipeline needs the .fai index"


def test_ensure_fasta_index_ignores_files_that_are_not_fasta(tmp_path: Path) -> None:
    table = tmp_path / "scores.tsv"
    table.write_text("chrom\tpos\n", encoding="utf-8")

    fetcher.ensure_fasta_index(table)

    assert not (tmp_path / "scores.tsv.fai").exists()


def test_ensure_fasta_index_rebuilds_an_index_older_than_the_fasta(
    tmp_path: Path,
) -> None:
    import os

    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    fetcher.ensure_fasta_index(fasta)
    index = tmp_path / "ref.fa.fai"
    os.utime(index, (1, 1))
    fasta.write_text(">chr1\nACGTACGTAC\n", encoding="utf-8")

    fetcher.ensure_fasta_index(fasta)

    assert index.read_text(encoding="utf-8").split("\t")[1] == "10", (
        "stale index must be rebuilt for the new sequence length"
    )


def test_run_without_an_expected_file_is_an_error_unless_no_compare(
    layout, tmp_path: Path
) -> None:
    references, truth, knowledge = layout
    lock_path = tmp_path / "lock.json"
    lock_path.write_text(json.dumps(_tiny_lock(references, truth, knowledge)))

    status = repro.main(
        [
            "run",
            "--references-dir", str(references),
            "--truth-dir", str(truth),
            "--knowledge-dir", str(knowledge),
            "--lock", str(lock_path),
            "--out-dir", str(tmp_path / "out"),
            "--expected", str(tmp_path / "missing.json"),
        ]
    )  # fmt: skip

    assert status == repro.EXIT_USAGE, "a missing baseline must not pass silently"


def test_failed_run_removes_results_left_by_an_earlier_run(
    layout, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    references, truth, knowledge = layout
    lock_path = tmp_path / "lock.json"
    lock_path.write_text(json.dumps(_tiny_lock(references, truth, knowledge)))
    expected = tmp_path / "expected.json"
    expected.write_text("{}")
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    (out_dir / "metrics.json").write_text("{}")
    (out_dir / "manifest.json").write_text("{}")
    monkeypatch.setattr(repro, "run_benchmark_cli", lambda *_a, **_k: 1)

    status = repro.main(
        [
            "run",
            "--references-dir", str(references),
            "--truth-dir", str(truth),
            "--knowledge-dir", str(knowledge),
            "--lock", str(lock_path),
            "--out-dir", str(out_dir),
            "--expected", str(expected),
        ]
    )  # fmt: skip

    assert status == repro.EXIT_USAGE
    assert not (out_dir / "metrics.json").exists(), "stale metrics must be removed"
    assert not (out_dir / "manifest.json").exists(), "stale manifest must be removed"


def _run_with_metrics(
    layout, tmp_path: Path, monkeypatch, metrics: dict
) -> tuple[int, Path]:
    references, truth, knowledge = layout
    lock_path = tmp_path / "lock.json"
    lock_path.write_text(json.dumps(_tiny_lock(references, truth, knowledge)))
    out_dir = tmp_path / "out"

    def fake_run(*args, **_kwargs):
        Path(args[4]).write_text(json.dumps(metrics))
        return 0

    monkeypatch.setattr(repro, "run_benchmark_cli", fake_run)
    status = repro.main(
        [
            "run",
            "--references-dir", str(references),
            "--truth-dir", str(truth),
            "--knowledge-dir", str(knowledge),
            "--lock", str(lock_path),
            "--out-dir", str(out_dir),
            "--no-compare",
        ]
    )  # fmt: skip
    return status, out_dir


def test_run_with_failed_remote_lookups_exits_incomplete_and_sets_metrics_aside(
    layout, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    status, out_dir = _run_with_metrics(
        layout, tmp_path, monkeypatch, {"remote_lookup_failures": 3}
    )

    assert status == repro.EXIT_INCOMPLETE_LOOKUPS
    assert not (out_dir / "metrics.json").exists(), (
        "incomplete figures are not published"
    )
    assert (out_dir / "metrics.incomplete.json").exists()
    manifest = json.loads((out_dir / "manifest.json").read_text())
    assert manifest["remote_lookup_failures"] == 3


def test_run_without_a_lookup_failure_count_is_an_error(
    layout, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    status, _ = _run_with_metrics(layout, tmp_path, monkeypatch, {})

    assert status == repro.EXIT_USAGE, "completeness must be shown, not assumed"


def test_run_with_every_lookup_completed_succeeds(
    layout, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    status, out_dir = _run_with_metrics(
        layout, tmp_path, monkeypatch, {"remote_lookup_failures": 0}
    )

    assert status == repro.EXIT_OK
    assert (out_dir / "metrics.json").exists()


def test_missing_required_arguments_exit_with_the_usage_status() -> None:
    with pytest.raises(SystemExit) as raised:
        repro.main(["run"])

    assert raised.value.code == repro.EXIT_USAGE


def test_erepo_truth_set_files_match_the_lock() -> None:
    lock = repro.load_json(repro.DEFAULT_LOCK)
    spec = repro.BENCHMARKS["erepo"]

    checks = repro.check_inputs(
        lock,
        references_dir=PROJECT_ROOT / "data" / "references",
        truth_dir=spec.truth_dir,
        knowledge_dir=repro.DEFAULT_KNOWLEDGE_DIR,
        truth_key=spec.truth_key,
    )

    truth = [c for c in checks if c.name.startswith(f"{spec.truth_key}/")]
    assert len(truth) == len(lock[spec.truth_key])
    assert all(c.is_match for c in truth), [c.name for c in truth if not c.is_match]


def test_erepo_benchmark_asks_for_vus_tier_and_stratified_output() -> None:
    spec = repro.BENCHMARKS["erepo"]

    assert "--stratify" in spec.runner_flags
    assert "--include-vus" in spec.builder_flags
    assert spec.expected.name == "expected_erepo.json"


@pytest.mark.parametrize("benchmark", sorted(repro.BENCHMARKS))
def test_benchmark_choice_sets_the_default_truth_dir_and_expected_file(
    tmp_path: Path, benchmark: str
) -> None:
    args = repro.build_parser().parse_args(
        [
            "run",
            "--benchmark", benchmark,
            "--references-dir", str(tmp_path),
            "--out-dir", str(tmp_path / "out"),
        ]
    )  # fmt: skip

    resolved = repro.resolve_benchmark_defaults(args)

    assert resolved.truth_dir == repro.BENCHMARKS[benchmark].truth_dir
    assert resolved.expected == repro.BENCHMARKS[benchmark].expected


def test_explicit_truth_dir_overrides_the_benchmark_default(tmp_path: Path) -> None:
    args = repro.build_parser().parse_args(
        [
            "verify",
            "--benchmark", "erepo",
            "--references-dir", str(tmp_path),
            "--truth-dir", str(tmp_path / "mine"),
        ]
    )  # fmt: skip

    assert repro.resolve_benchmark_defaults(args).truth_dir == tmp_path / "mine"


def test_expected_erepo_counts_are_consistent_with_the_confusion_matrix() -> None:
    expected = repro.load_json(repro.BENCHMARKS["erepo"].expected)
    counts = expected["counts"]
    confusion = expected["confusion"]
    tier = expected["vus_tier"]

    positive_truth = sum(row.get("Pathogenic", 0) for row in confusion.values())
    vus_truth = sum(row.get("VUS", 0) for row in confusion.values())
    called_positive = (
        confusion["Pathogenic"]["Pathogenic"]
        + confusion["Likely_Pathogenic"]["Pathogenic"]
    )

    assert counts["tp"] == called_positive
    assert counts["tp"] + counts["fn"] == positive_truth
    assert tier["expert_vus_matched"] == vus_truth
    assert tier["called_p_lp"] + tier["called_vus"] + tier["called_b_lb"] == vus_truth


def test_compare_with_expected_flags_a_kappa_change() -> None:
    expected = {"truth_total": 1, "counts": {}, "cohen_kappa": 0.1172}
    observed = {**expected, "cohen_kappa": 0.1180}

    differences = repro.compare_with_expected(observed, expected)

    assert [d.split(":")[0] for d in differences] == ["cohen_kappa"]
