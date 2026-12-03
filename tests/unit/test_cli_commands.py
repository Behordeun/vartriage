"""CLI tests: every subcommand run through ``main`` against tiny committed fixtures.

No gnomAD/CADD files and no network are used; the fixture VCFs live in
``tests/fixtures``. Bundle commands are pointed at a temporary storage root.
"""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from vartriage.cli import main
from vartriage.io.exceptions import VariantPrioritizationError

FIXTURES = Path(__file__).resolve().parent.parent / "fixtures"
SAMPLE1 = FIXTURES / "mini_sample1.vcf"
SAMPLE2 = FIXTURES / "mini_sample2.vcf"
SV_VCF = FIXTURES / "mini_sv.vcf"


def run(capsys: pytest.CaptureFixture[str], *argv: str) -> tuple[int | None, str, str]:
    """Run main(argv) and return (exit code, stdout, stderr)."""
    code: int | None = None
    try:
        main(list(argv))
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) or exc.code is None else 1
    captured = capsys.readouterr()
    return code, captured.out, captured.err


@pytest.fixture(autouse=True)
def _isolated_bundle_storage(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("VARTRIAGE_BUNDLE_STORAGE", str(tmp_path / "bundles"))
    monkeypatch.setenv("HOME", str(tmp_path))


class TestMainPipeline:
    def test_version(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "--version")
        assert code == 0 and out.startswith("vartriage ")

    def test_missing_vcf_exits_1(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys,
            "--vcf",
            str(tmp_path / "nope.vcf"),
            "--output",
            str(tmp_path / "o.json"),
        )
        assert code == 1 and "VCF file not found" in err

    def test_json_report_end_to_end_without_references(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_path = tmp_path / "report.json"
        code, out, _ = run(capsys, "--vcf", str(SAMPLE1), "--output", str(out_path))
        assert code == 0
        assert out.strip().endswith("report.json")
        report = json.loads(out_path.read_text())
        assert isinstance(report, (dict, list))

    def test_unrecognised_option_exits_2(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, _, err = run(
            capsys, "--vcf", str(SAMPLE1), "--output", "x.json", "--no-such-flag"
        )
        assert code == 2 and "unrecognized arguments" in err

    @pytest.mark.parametrize("fmt", ["clinical-pdf", "clinical-html", "clinical-docx"])
    def test_clinical_format_requires_patient_metadata(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path, fmt: str
    ) -> None:
        code, _, err = run(
            capsys,
            "--vcf", str(SAMPLE1),
            "--output", str(tmp_path / "r"),
            "--output-format", fmt,
        )  # fmt: skip
        assert code == 2 and "--patient-id" in err

    @pytest.mark.parametrize(
        ("exc", "expected_msg"),
        [
            (FileNotFoundError("gtf missing"), "gtf missing"),
            (OSError("disk full"), "report generation failed: disk full"),
            (VariantPrioritizationError("bad"), "pipeline failed: bad"),
            (RuntimeError("boom"), "unexpected failure: boom"),
        ],
    )
    def test_pipeline_errors_map_to_exit_1(
        self,
        capsys: pytest.CaptureFixture[str],
        tmp_path: Path,
        exc: Exception,
        expected_msg: str,
    ) -> None:
        with patch("vartriage.cli._run_pipeline", side_effect=exc):
            code, _, err = run(
                capsys, "--vcf", str(SAMPLE1), "--output", str(tmp_path / "o.json")
            )
        assert code == 1 and expected_msg in err


class TestQc:
    def test_missing_vcf(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(capsys, "qc", "--vcf", str(tmp_path / "x.vcf"))
        assert code == 1 and "VCF file not found" in err

    def test_non_strict_reports_but_exits_0(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_json = tmp_path / "qc.json"
        code, out, err = run(
            capsys, "qc", "--vcf", str(SAMPLE1), "--output-json", str(out_json)
        )
        assert code == 0
        assert "QC report written to" in out and "QC Verdict" in err
        assert out_json.exists()

    def test_strict_fail_exits_3(self, capsys: pytest.CaptureFixture[str]) -> None:
        # Four variants are critically below the expected WES count.
        code, _, err = run(capsys, "qc", "--vcf", str(SAMPLE1), "--strict")
        assert code == 3 and "QC FAILED" in err

    def test_range_overrides_accepted(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, _, _ = run(
            capsys, "qc", "--vcf", str(SAMPLE1),
            "--expected-titv", "1.0,3.0", "--expected-het-hom", "0.5,3.0",
            "--assay-type", "panel",
        )  # fmt: skip
        assert code == 0

    @pytest.mark.parametrize("bad", ["abc", "1.0", "3.0,1.0"])
    def test_bad_range_rejected(
        self, capsys: pytest.CaptureFixture[str], bad: str
    ) -> None:
        code, _, err = run(capsys, "qc", "--vcf", str(SAMPLE1), "--expected-titv", bad)
        assert code not in (0, None) and "--expected-titv" in err


class TestSv:
    def test_json_report(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_path = tmp_path / "sv.json"
        code, _, _ = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(out_path)
        )
        assert code == 0
        data = json.loads(out_path.read_text())
        assert data["total_variants"] == 2
        assert {v["sv_type"] for v in data["variants"]} == {"DEL", "DUP"}

    def test_csv_report(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_path = tmp_path / "sv.csv"
        code, _, _ = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(out_path),
            "--output-format", "csv",
        )  # fmt: skip
        assert code == 0 and out_path.read_text().count("\n") >= 3

    def test_type_and_size_filters(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_path = tmp_path / "sv.json"
        code, _, _ = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(out_path),
            "--sv-types", "DEL", "--min-sv-size", "100", "--max-sv-size", "9000",
        )  # fmt: skip
        assert code == 0
        assert [v["sv_type"] for v in json.loads(out_path.read_text())["variants"]] == [
            "DEL"
        ]

    def test_max_sv_size_alone_drops_larger_svs(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_path = tmp_path / "sv.json"
        code, _, _ = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(out_path),
            "--max-sv-size", "9000",
        )  # fmt: skip
        assert code == 0
        types = [v["sv_type"] for v in json.loads(out_path.read_text())["variants"]]
        assert types == ["DEL"]

    @pytest.mark.parametrize("value", ["", ",", " , "])
    def test_empty_sv_types_exits_2(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path, value: str
    ) -> None:
        code, _, err = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(tmp_path / "o"),
            "--sv-types", value,
        )  # fmt: skip
        assert code == 2 and "no SV types" in err

    def test_unknown_sv_type_exits_2(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys, "sv", "--sv-vcf", str(SV_VCF), "--output", str(tmp_path / "o"),
            "--sv-types", "DEL,XYZ",
        )  # fmt: skip
        assert code == 2 and "--sv-types" in err

    def test_missing_input(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys,
            "sv",
            "--sv-vcf",
            str(tmp_path / "x.vcf"),
            "--output",
            str(tmp_path / "o"),
        )
        assert code == 1 and err.strip()


class TestRemote:
    def test_list_presets(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "remote", "list-presets")
        assert code == 0 and "cadd" in out and "gnomad" in out

    def test_list_presets_filtered(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "remote", "list-presets", "--source", "gnomad")
        assert code == 0 and "gnomad" in out and "cadd" not in out

    def test_no_subcommand_prints_help(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, out, _ = run(capsys, "remote")
        assert code == 0 and "list-presets" in out


class TestCohort:
    def test_two_vcfs_write_reports(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        out_dir = tmp_path / "cohort"
        code, out, _ = run(
            capsys,
            "cohort",
            "--vcf",
            str(SAMPLE1),
            str(SAMPLE2),
            "--output",
            str(out_dir),
        )
        assert code == 0
        names = {Path(line).name for line in out.split()}
        assert {"cohort_variants.json", "cohort_summary.json"} <= names

    def test_manifest_with_labels(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        manifest = tmp_path / "m.tsv"
        manifest.write_text(f"# comment\n{SAMPLE1}\tA\n{SAMPLE2}\tB\n")
        code, _, _ = run(
            capsys, "cohort", "--manifest", str(manifest), "--output", str(tmp_path / "c"),
            "--output-format", "csv", "--cohort-name", "demo", "--no-singletons",
        )  # fmt: skip
        assert code == 0

    def test_missing_manifest(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys,
            "cohort",
            "--manifest",
            str(tmp_path / "none"),
            "--output",
            str(tmp_path / "c"),
        )
        assert code == 1 and "manifest file not found" in err

    def test_single_vcf_rejected(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys, "cohort", "--vcf", str(SAMPLE1), "--output", str(tmp_path / "c")
        )
        assert code == 2 and "at least 2" in err

    def test_missing_sample_vcf(
        self, capsys: pytest.CaptureFixture[str], tmp_path: Path
    ) -> None:
        code, _, err = run(
            capsys, "cohort", "--vcf", str(SAMPLE1), str(tmp_path / "gone.vcf"),
            "--output", str(tmp_path / "c"),
        )  # fmt: skip
        assert code == 1 and "VCF file not found" in err

    @pytest.mark.parametrize(
        ("exc", "expected_code"),
        [
            (FileNotFoundError("ref"), 1),
            (ValueError("bad cfg"), 2),
            (RuntimeError("boom"), 1),
        ],
    )
    def test_runner_errors_map_to_exit_codes(
        self,
        capsys: pytest.CaptureFixture[str],
        tmp_path: Path,
        exc: Exception,
        expected_code: int,
    ) -> None:
        with patch("vartriage.cohort.runner.run_cohort", side_effect=exc):
            code, _, err = run(
                capsys, "cohort", "--vcf", str(SAMPLE1), str(SAMPLE2),
                "--output", str(tmp_path / "c"),
            )  # fmt: skip
        assert code == expected_code and err.strip()


class TestBundle:
    def test_list_table(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "bundle", "list")
        assert code == 0 and "bundles available for grch38" in out

    def test_list_json(self, capsys: pytest.CaptureFixture[str]) -> None:
        code, out, _ = run(capsys, "bundle", "list", "--json")
        assert code == 0
        assert json.loads(out)

    def test_status_with_nothing_installed(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, out, _ = run(capsys, "bundle", "status")
        assert code == 0 and "No bundles installed" in out

    def test_verify_with_nothing_installed_does_not_crash(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, _, _ = run(capsys, "bundle", "verify")
        assert code in (0, 1)

    def test_no_subcommand_prints_usage(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        code, _, err = run(capsys, "bundle")
        assert code == 1 and "Usage: vartriage bundle" in err

    def test_download_rejects_absolute_dest_without_network(
        self, capsys: pytest.CaptureFixture[str]
    ) -> None:
        with patch("vartriage.bundle.cli._run_transform") as transform:
            code, _, err = run(
                capsys,
                "bundle",
                "download",
                "--bundle",
                "clinvar",
                "--dest",
                "/abs/path",
            )
        assert code == 1 and "Absolute storage paths not allowed" in err
        transform.assert_not_called()
