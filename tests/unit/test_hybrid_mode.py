"""Hybrid mode: local gnomAD and ClinVar read before the APIs."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import pytest

httpx = pytest.importorskip("httpx")

from vartriage.api.annotation_engine import APIAnnotationEngine
from vartriage.api.config import APIConfig
from vartriage.api.vep_client import VEPAnnotation
from vartriage.models.config import PipelineConfig
from vartriage.models.resolution import ResolutionState
from vartriage.models.variant import (
    ClinVarAssertion,
    ClinVarReviewStatus,
    FunctionalConsequence,
    Variant,
)
from vartriage.pipeline import Pipeline

_LOCAL_RECORD = ("chr1", 100, "A", "G")
_LOCAL_ABSENT = ("chr1", 200, "C", "T")


def _variant(key: tuple[str, int, str, str]) -> Variant:
    chrom, pos, ref, alt = key
    return Variant(
        chrom=chrom, pos=pos, id=None, ref=ref, alt=alt, qual=30.0, filter_status="PASS"
    )


def _vep(allele_frequency: float | None) -> VEPAnnotation:
    return VEPAnnotation(
        consequence=FunctionalConsequence.MISSENSE,
        gene_name="GENE1",
        allele_frequency=allele_frequency,
        cadd_phred=None,
        transcript_id="ENST00000001",
        hgvsc="c.1A>G",
        hgvsp="p.Met1Val",
        ensembl_release="112",
    )


def _write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def local_files(tmp_path: Path) -> dict[str, Path]:
    return {
        "gnomad": _write(
            tmp_path, "gnomad.tsv", "chrom\tpos\tref\talt\taf\nchr1\t100\tA\tG\t0.03\n"
        ),
        "clinvar": _write(
            tmp_path,
            "clinvar.tsv",
            "chrom\tpos\tref\talt\tclinical_significance\treview_status\n"
            "chr1\t100\tA\tG\tPathogenic\treviewed by expert panel\n",
        ),
    }


def _engine(tmp_path: Path, **local: Path) -> APIAnnotationEngine:
    config = APIConfig(
        mode="hybrid", cache_path=tmp_path / "cache.db", vep_batch_size=5, **local
    )
    return APIAnnotationEngine(config)


def test_local_records_win_and_the_apis_fill_the_gaps(
    tmp_path: Path, local_files: dict[str, Path]
) -> None:
    engine = _engine(
        tmp_path,
        local_gnomad_path=local_files["gnomad"],
        local_clinvar_path=local_files["clinvar"],
    )
    engine._vep.annotate_batch = MagicMock(return_value=[_vep(0.5), _vep(0.0004)])
    engine._clinvar.lookup_batch = MagicMock(return_value=[ClinVarAssertion.BENIGN])

    local, gap = list(
        engine.annotate(iter([_variant(_LOCAL_RECORD), _variant(_LOCAL_ABSENT)]))
    )

    assert local.allele_frequency == pytest.approx(0.03), "local gnomAD wins over VEP"
    assert local.clinvar_assertion is ClinVarAssertion.PATHOGENIC
    assert local.clinvar_review_status is ClinVarReviewStatus.EXPERT_PANEL
    assert local.consequence is FunctionalConsequence.MISSENSE, "VEP sets consequence"
    assert gap.allele_frequency == pytest.approx(0.0004), "VEP fills a local miss"
    assert gap.frequency_state is ResolutionState.FOUND
    assert gap.clinvar_assertion is ClinVarAssertion.BENIGN
    engine._clinvar.lookup_batch.assert_called_once_with([_LOCAL_ABSENT])


def test_local_absence_without_a_vep_frequency_is_confirmed_absent(
    tmp_path: Path, local_files: dict[str, Path]
) -> None:
    engine = _engine(tmp_path, local_gnomad_path=local_files["gnomad"])
    engine._vep.annotate_batch = MagicMock(return_value=[_vep(None)])
    engine._clinvar.lookup_batch = MagicMock(return_value=[None])

    (annotated,) = engine.annotate(iter([_variant(_LOCAL_ABSENT)]))

    assert annotated.frequency_state is ResolutionState.CONFIRMED_ABSENT
    assert annotated.allele_frequency is None
    assert not any(w.source == "gnomAD" for w in engine.warnings), (
        "a confirmed absence is not a failed lookup"
    )


def test_without_local_files_a_missing_vep_frequency_stays_lookup_failed(
    tmp_path: Path,
) -> None:
    engine = _engine(tmp_path)
    engine._vep.annotate_batch = MagicMock(return_value=[_vep(None)])
    engine._clinvar.lookup_batch = MagicMock(return_value=[None])

    (annotated,) = engine.annotate(iter([_variant(_LOCAL_ABSENT)]))

    assert annotated.frequency_state is ResolutionState.LOOKUP_FAILED
    assert any(w.source == "gnomAD" for w in engine.warnings)


def test_local_clinvar_alone_skips_the_api_for_listed_variants(
    tmp_path: Path, local_files: dict[str, Path]
) -> None:
    engine = _engine(tmp_path, local_clinvar_path=local_files["clinvar"])
    engine._vep.annotate_batch = MagicMock(return_value=[_vep(0.01)])
    engine._clinvar.lookup_batch = MagicMock(return_value=[])

    (annotated,) = engine.annotate(iter([_variant(_LOCAL_RECORD)]))

    assert annotated.clinvar_assertion is ClinVarAssertion.PATHOGENIC
    assert annotated.allele_frequency == pytest.approx(0.01)
    engine._clinvar.lookup_batch.assert_not_called()


def test_local_paths_are_rejected_outside_hybrid_mode(
    local_files: dict[str, Path],
) -> None:
    with pytest.raises(ValueError, match="hybrid"):
        APIConfig(mode="api", local_gnomad_path=local_files["gnomad"])


def test_pipeline_rejects_a_missing_hybrid_file(tmp_path: Path) -> None:
    vcf = _write(
        tmp_path,
        "in.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    config = PipelineConfig(
        vcf_path=vcf,
        output_path=tmp_path / "out.json",
        api=APIConfig(mode="hybrid", local_gnomad_path=tmp_path / "absent.tsv"),
    )

    with pytest.raises(FileNotFoundError, match="Hybrid-mode gnomAD"):
        Pipeline(config)


@pytest.mark.parametrize(
    ("mode", "expected"),
    [("hybrid", (True, True)), ("api", (False, False))],
)
def test_cli_passes_local_files_only_in_hybrid_mode(
    tmp_path: Path,
    local_files: dict[str, Path],
    capsys: pytest.CaptureFixture[str],
    mode: str,
    expected: tuple[bool, bool],
) -> None:
    from unittest.mock import patch

    from vartriage.cli import main

    vcf = _write(
        tmp_path,
        "in.vcf",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    with (
        patch("vartriage.pipeline.Pipeline") as pipeline_cls,
        pytest.raises(SystemExit) as exc,
    ):
        main(
            [
                "--vcf",
                str(vcf),
                "--output",
                str(tmp_path / "out.json"),
                "--mode",
                mode,
                "--gnomad",
                str(local_files["gnomad"]),
                "--clinvar",
                str(local_files["clinvar"]),
                "--no-confirm",
                "--skip-qc",
            ]
        )

    assert exc.value.code == 0
    api = pipeline_cls.call_args[0][0].api
    assert (api.local_gnomad_path is not None, api.local_clinvar_path is not None) == (
        expected
    )
    stderr = capsys.readouterr().err
    if mode == "api":
        assert "--gnomad, --clinvar not used in --mode api" in stderr


def test_a_toml_local_path_is_dropped_outside_hybrid_mode(tmp_path: Path) -> None:
    toml = _write(tmp_path, "api.toml", '[api]\nlocal_gnomad_path = "gnomad.tsv"\n')

    api = APIConfig.load(toml, mode="api", cache_path=tmp_path / "c.db")
    hybrid = APIConfig.load(toml, mode="hybrid", cache_path=tmp_path / "c.db")

    assert api.local_gnomad_path is None
    assert hybrid.local_gnomad_path == Path("gnomad.tsv")


def test_an_unparsable_local_file_fails_before_api_resources_open(
    tmp_path: Path,
) -> None:
    from vartriage.io.exceptions import ReferenceFileError

    bad = _write(
        tmp_path,
        "bad.tsv",
        "chrom\tpos\tref\talt\tclinical_significance\n"
        "chr1\tnot-a-position\tA\tG\tPathogenic\n",
    )

    with pytest.raises(ReferenceFileError):
        _engine(tmp_path, local_clinvar_path=bad)

    assert not (tmp_path / "cache.db").exists(), "no cache may be opened"


def test_a_local_gnomad_failure_is_reported_when_vep_is_down(tmp_path: Path) -> None:
    engine = _engine(tmp_path)
    engine._local_frequency_db = MagicMock(
        spec=["lookup_batch"], lookup_batch=MagicMock(return_value=[None])
    )
    engine._vep.annotate_batch = MagicMock(return_value=[None])
    engine._clinvar.lookup_batch = MagicMock(return_value=[None])

    list(engine.annotate(iter([_variant(_LOCAL_ABSENT)])))

    sources = {w.source for w in engine.warnings}
    assert {"VEP", "gnomAD"} <= sources
