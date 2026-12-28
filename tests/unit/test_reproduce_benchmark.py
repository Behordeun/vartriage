"""Unit tests for the benchmark reproduction scripts and the committed lock."""

from __future__ import annotations

import hashlib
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

    positive_truth = sum(row["Pathogenic"] for row in confusion.values())
    negative_truth = sum(row["Benign"] for row in confusion.values())
    called_positive = (
        confusion["Pathogenic"]["Pathogenic"]
        + confusion["Likely_Pathogenic"]["Pathogenic"]
    )

    assert positive_truth + negative_truth == expected["truth_total"]
    assert counts["tp"] == called_positive
    assert counts["tp"] + counts["fn"] == positive_truth
    assert counts["vus_on_positive"] == confusion["VUS"]["Pathogenic"]
    assert counts["vus_on_negative"] == confusion["VUS"]["Benign"]


class _FlakyRangeHandler(BaseHTTPRequestHandler):
    """Serves a payload but drops the first full-body response part-way through."""

    payload: bytes = b""
    drop_after: int = 0
    dropped: bool = False

    def log_message(self, *_args: object) -> None:
        return

    def do_GET(self) -> None:
        cls = type(self)
        header = self.headers.get("Range")
        start = int(header.split("=")[1].rstrip("-")) if header else 0
        body = cls.payload[start:]
        self.send_response(206 if header else 200)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        if not cls.dropped and start == 0:
            cls.dropped = True
            self.wfile.write(body[: cls.drop_after])
            self.wfile.flush()
            self.close_connection = True
            return
        self.wfile.write(body)


@pytest.fixture
def flaky_server() -> object:
    payload = bytes(range(256)) * 400
    _FlakyRangeHandler.payload = payload
    _FlakyRangeHandler.drop_after = len(payload) // 3
    _FlakyRangeHandler.dropped = False
    server = ThreadingHTTPServer(("127.0.0.1", 0), _FlakyRangeHandler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server, payload
    server.shutdown()
    server.server_close()


def test_download_resumes_after_server_closes_early(
    flaky_server, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server, payload = flaky_server
    monkeypatch.setattr(fetcher, "RETRY_PAUSE_SECONDS", 0)
    url = f"http://127.0.0.1:{server.server_address[1]}/file.bin"
    destination = tmp_path / "file.bin"

    fetcher.download_with_resume(url, destination, len(payload))

    assert _FlakyRangeHandler.dropped, "server never truncated, resume not exercised"
    assert destination.read_bytes() == payload, (
        "resumed download must be byte-identical"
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
