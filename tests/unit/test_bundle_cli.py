"""Bundle CLI tests with a stub registry, downloader and transformer.

Nothing is downloaded: the registry is an in-memory fixture, downloads write a
few bytes to a temporary storage root, and transforms are replaced by fakes.
"""

from __future__ import annotations

import dataclasses
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from vartriage.bundle import cli as bundle_cli
from vartriage.bundle.downloader import (
    BatchDownloadResult,
    DownloadError,
    DownloadResult,
)
from vartriage.bundle.registry import BundleEntry, BundleRegistry
from vartriage.bundle.transformer import TransformResult
from vartriage.cli import main


def _entry(name: str, builds: list[str], urls: dict[str, str]) -> BundleEntry:
    return BundleEntry(
        name=name,
        display_name=name.title(),
        description="stub",
        source_urls=urls,
        version="v1",
        expected_size_bytes=8,
        checksum_sha256="",
        transformed_checksum="",
        genome_builds=builds,
        release_date="2026-01-01",
        transform_type="vcf_to_tsv",
    )


REGISTRY = BundleRegistry(
    version="test",
    updated_at="2026-01-01",
    bundles={
        "alpha": _entry("alpha", ["grch38"], {"grch38": "https://x.test/alpha.tsv.gz"}),
        "beta": _entry("beta", ["grch38"], {"grch38": "https://x.test/beta.tsv.gz"}),
        "nourl": _entry("nourl", ["grch38"], {}),
    },
)


class FakeDownloader:
    fail = False

    def __init__(self, show_progress: bool = True) -> None:
        pass

    def download(self, url: str, dest: Path, **_: Any) -> DownloadResult:
        if FakeDownloader.fail:
            raise DownloadError(url, "network down")
        dest.write_bytes(b"raw data")
        return DownloadResult(
            path=dest,
            bytes_downloaded=8,
            resumed=False,
            duration_seconds=0.1,
            checksum_verified=False,
        )


class FakeTransformer:
    error: Exception | None = None

    def transform(self, raw: Path, dest: Path, build: str) -> TransformResult:
        if FakeTransformer.error:
            raise FakeTransformer.error
        dest.write_text("chrom\tpos\n1\t1\n")
        return TransformResult(output_path=dest, rows_written=1, source_path=raw)


def fake_download_many(requests: list[Any], **_: Any) -> BatchDownloadResult:
    out = BatchDownloadResult()
    for req in requests:
        if req.label == "beta" and FakeDownloader.fail:
            out.errors[req.label] = "network down"
            continue
        req.dest.write_bytes(b"raw data")
        out.results[req.label] = DownloadResult(
            path=req.dest,
            bytes_downloaded=8,
            resumed=False,
            duration_seconds=0.1,
            checksum_verified=False,
        )
        out.total_bytes += 8
    return out


@pytest.fixture(autouse=True)
def _stubs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("VARTRIAGE_BUNDLE_STORAGE", str(tmp_path / "bundles"))
    monkeypatch.setenv("HOME", str(tmp_path))
    FakeDownloader.fail = False
    FakeTransformer.error = None
    monkeypatch.setattr(
        BundleRegistry, "load", classmethod(lambda cls, path=None: REGISTRY)
    )
    monkeypatch.setattr(bundle_cli, "BundleDownloader", FakeDownloader)
    monkeypatch.setattr(bundle_cli, "download_many", fake_download_many)
    monkeypatch.setattr(
        bundle_cli, "get_transformer", lambda *_a, **_k: FakeTransformer()
    )


def run(capsys: pytest.CaptureFixture[str], *argv: str) -> tuple[int | None, str, str]:
    code: int | None = None
    try:
        main(["bundle", *argv])
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) or exc.code is None else 1
    cap = capsys.readouterr()
    return code, cap.out, cap.err


class TestDownloadSingle:
    def test_requires_name_or_all(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, _, err = run(capsys, "download")
        assert code == 1 and "--bundle" in err

    def test_unknown_bundle(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, _, err = run(capsys, "download", "--bundle", "ghost")
        assert code == 1 and "not found" in err and "alpha" in err

    def test_bundle_without_url_for_build(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, _, err = run(capsys, "download", "--bundle", "nourl")
        assert code == 1 and "No URL" in err

    def test_success_then_status_and_verify(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, out, _ = run(capsys, "download", "--bundle", "alpha", "--no-progress")
        assert (
            code == 0 and "Manifest written" in out and "Transformed: 1 records" in out
        )

        code, out, _ = run(capsys, "status")
        assert code == 0 and "alpha" in out and "Installed bundles" in out

        code, out, _ = run(capsys, "verify")
        assert code == 0 and "alpha: OK" in out

        code, out, _ = run(capsys, "verify", "--bundle", "alpha", "--strict")
        assert code == 0

    def test_no_transform_keeps_raw_file(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, out, _ = run(capsys, "download", "--bundle", "alpha", "--no-transform")
        assert code == 0 and "Transforming" not in out
        files = [p for p in (tmp_path / "bundles").rglob("*") if p.is_file()]
        assert any(p.read_bytes() == b"raw data" for p in files)
        assert not any(p.suffix == ".tsv" for p in files)

    def test_download_error(self, capsys: pytest.CaptureFixture[str]) -> None:
        FakeDownloader.fail = True
        code, _, err = run(capsys, "download", "--bundle", "alpha")
        assert code == 1 and "network down" in err

    def test_transform_failure_is_reported_but_install_completes(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        FakeTransformer.error = ValueError("bad rows")
        code, _, err = run(capsys, "download", "--bundle", "alpha")
        assert code == 0 and "Transform failed: bad rows" in err


@pytest.fixture()
def unknown_transform(monkeypatch: pytest.MonkeyPatch) -> None:
    """Registry with a normal bundle and one that names a nonexistent transform."""
    bad = dataclasses.replace(
        _entry("sv", ["grch38"], {"grch38": "https://x.test/sv.vcf.gz"}),
        transform_type="no_such_transform",
    )
    registry = BundleRegistry(
        version="test",
        updated_at="2026-01-01",
        bundles={"alpha": REGISTRY.bundles["alpha"], "sv": bad},
    )
    monkeypatch.setattr(
        BundleRegistry, "load", classmethod(lambda cls, path=None: registry)
    )

    def fake_get_transformer(transform_type: str, bundle_name: str = "") -> object:
        if transform_type == "no_such_transform":
            raise ValueError(f"Unknown transform type: {transform_type}")
        return FakeTransformer()

    monkeypatch.setattr(bundle_cli, "get_transformer", fake_get_transformer)


def _stored_files(tmp_path: Path) -> list[Path]:
    root = tmp_path / "bundles"
    return [p for p in root.rglob("*") if p.is_file()] if root.exists() else []


@pytest.mark.usefixtures("unknown_transform")
class TestUnknownTransformType:
    def test_single_download_fails_before_downloading(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(capsys, "download", "--bundle", "sv")
        assert code == 1
        assert "Unknown transform type: no_such_transform" in err
        assert "--no-transform" in err
        assert _stored_files(tmp_path) == []

    def test_single_download_with_no_transform_keeps_raw_file(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, _ = run(capsys, "download", "--bundle", "sv", "--no-transform")
        assert code == 0
        assert any(p.read_bytes() == b"raw data" for p in _stored_files(tmp_path))

    def test_download_all_skips_the_bad_bundle_and_exits_1(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, out, err = run(capsys, "download", "--all")
        assert code == 1
        assert "Skipping 'sv': Unknown transform type: no_such_transform" in err
        assert "Batch complete: 1 succeeded" in out
        names = {p.parent.name for p in _stored_files(tmp_path)}
        assert "alpha" in names and "sv" not in names

    def test_download_all_with_no_transform_fetches_everything(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, out, _ = run(capsys, "download", "--all", "--no-transform")
        assert code == 0 and "Batch complete: 2 succeeded" in out


class TestDownloadAll:
    def test_all_then_skip_installed(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "download", "--all", "--no-progress")
        assert code == 0 and "Batch complete: 2 succeeded" in out

        code, out, _ = run(capsys, "download", "--all")
        assert code == 0 and "All bundles already installed" in out

    def test_batch_errors_exit_1(self, capsys: pytest.CaptureFixture[str]) -> None:
        FakeDownloader.fail = True
        code, _, err = run(capsys, "download", "--all", "--no-transform")
        assert code == 1 and "beta: network down" in err

    def test_no_bundles_for_build(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, _, err = run(capsys, "download", "--all", "--build", "grch37")
        assert code == 1 and "No bundles available" in err

    def test_invalid_dest(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, _, err = run(capsys, "download", "--all", "--dest", "../escape")
        assert code == 1 and "traversal" in err


class TestVerify:
    def _install(self, capsys: pytest.CaptureFixture[str]) -> Path:
        run(capsys, "download", "--bundle", "alpha")
        root = Path(__import__("os").environ["VARTRIAGE_BUNDLE_STORAGE"])
        return root / "grch38" / "alpha"

    def test_unknown_bundle_filter(self, capsys: pytest.CaptureFixture[str]) -> None:
        self._install(capsys)
        code, _, err = run(capsys, "verify", "--bundle", "beta")
        assert code == 1 and "not installed" in err

    def test_missing_transformed_file(self, capsys: pytest.CaptureFixture[str]) -> None:
        bundle_dir = self._install(capsys)
        (bundle_dir / "alpha.tsv").unlink()
        code, out, _ = run(capsys, "verify")
        assert code == 1 and "MISSING" in out and "failed verification" in out

    def test_transformed_checksum_mismatch(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        bundle_dir = self._install(capsys)
        (bundle_dir / "alpha.tsv").write_text("tampered\n")
        code, out, _ = run(capsys, "verify")
        assert code == 1 and "CHECKSUM MISMATCH (transformed)" in out

    def test_raw_checksum_mismatch(self, capsys: pytest.CaptureFixture[str]) -> None:
        bundle_dir = self._install(capsys)
        (bundle_dir / "raw" / "alpha.tsv.gz").write_bytes(b"tampered")
        code, out, _ = run(capsys, "verify")
        assert code == 1 and "CHECKSUM MISMATCH (raw)" in out

    def test_strict_flags_missing_checksums(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        bundle_dir = self._install(capsys)
        manifest = bundle_dir / "manifest.json"
        data = json.loads(manifest.read_text())
        data["transformed_checksum"] = ""
        manifest.write_text(json.dumps(data))
        code, out, _ = run(capsys, "verify", "--strict")
        assert code == 1 and "UNVERIFIED" in out


class TestListAndRegistry:
    def test_list_marks_installed(self, capsys: pytest.CaptureFixture[str]) -> None:
        run(capsys, "download", "--bundle", "alpha")
        code, out, _ = run(capsys, "list", "--json")
        assert code == 0
        status = {b["name"]: b["status"] for b in json.loads(out)}
        assert status["alpha"] == "installed"
        assert status["beta"] == "available"

    def test_list_json_has_all_bundles(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        import json

        code, out, _ = run(capsys, "list", "--json")
        assert code == 0
        assert {b["name"] for b in json.loads(out)} >= {"alpha", "beta"}

    def test_update_registry_reports_version(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, out, _ = run(capsys, "update-registry")
        assert code == 0 and "Registry version: test" in out and "Bundles: 3" in out


class TestStrictChecksumsWithoutDigest:
    """--strict-checksums must fail up front when the registry has no digest."""

    def test_single_download_fails_before_downloading(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys, "download", "--bundle", "alpha", "--strict-checksums"
        )
        assert code == 1
        assert "no SHA-256 digest" in err
        assert "Nothing was downloaded" in err
        assert _stored_files(tmp_path) == []

    def test_single_download_without_flag_still_works(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, _, _ = run(capsys, "download", "--bundle", "alpha")
        assert code == 0

    def test_download_all_skips_every_bundle_without_a_digest(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(capsys, "download", "--all", "--strict-checksums")
        assert code == 1
        assert "Skipping 'alpha'" in err and "Skipping 'beta'" in err
        assert _stored_files(tmp_path) == []

    def test_download_all_installs_the_bundle_that_has_a_digest(
        self,
        capsys: pytest.CaptureFixture[str],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        bundles = dict(REGISTRY.bundles)
        bundles["alpha"] = replace(
            bundles["alpha"], checksum_sha256="sha256:" + "0" * 64
        )
        registry = BundleRegistry(
            version="test", updated_at="2026-01-01", bundles=bundles
        )
        monkeypatch.setattr(
            BundleRegistry, "load", classmethod(lambda cls, path=None: registry)
        )
        code, out, err = run(capsys, "download", "--all", "--strict-checksums")
        assert code == 1
        assert "Skipping 'beta'" in err and "Skipping 'alpha'" not in err
        assert "Batch complete: 1 succeeded" in out
