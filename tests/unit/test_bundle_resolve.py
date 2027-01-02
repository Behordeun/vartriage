"""Bundle path resolution shared by the CLI, the cohort runner and Pipeline."""

from __future__ import annotations

from pathlib import Path

import pytest

from vartriage.bundle import resolve
from vartriage.bundle.resolve import apply_bundles, resolve_bundle_paths
from vartriage.bundle.storage import BundleStorage
from vartriage.models.config import (
    AnnotationConfig,
    InheritanceConfig,
    PipelineConfig,
    PrioritizationConfig,
)
from vartriage.pipeline import Pipeline


class _FakeStorage(BundleStorage):
    """Storage whose installed bundles are a fixed build -> name -> path map."""

    def __init__(self, installed: dict[tuple[str, str], Path]) -> None:
        super().__init__(base_path=Path("unused"))
        self._installed = installed

    def resolve_path(
        self, build: str, bundle_name: str, strict: bool = False
    ) -> Path | None:
        return self._installed.get((build, bundle_name))


def _touch(tmp_path: Path, name: str) -> Path:
    path = tmp_path / name
    path.write_text("", encoding="utf-8")
    return path


def _vcf(tmp_path: Path) -> Path:
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        encoding="utf-8",
    )
    return vcf


def test_empty_slots_are_filled_and_given_paths_are_kept(tmp_path: Path) -> None:
    given = _touch(tmp_path, "my_clinvar.tsv")
    bundled_gtf = _touch(tmp_path, "gencode.gtf")
    storage = _FakeStorage(
        {
            ("grch38", "gencode"): bundled_gtf,
            ("grch38", "clinvar"): _touch(tmp_path, "bundled_clinvar.tsv"),
        }
    )

    paths = resolve_bundle_paths(
        {"gene_annotation": None, "clinvar": given, "revel_scores": None},
        "grch38",
        storage=storage,
    )

    assert paths["gene_annotation"] == bundled_gtf
    assert paths["clinvar"] == given, "a path the caller set must not be replaced"
    assert paths["revel_scores"] is None, "an uninstalled bundle leaves the slot empty"


def test_bundles_are_looked_up_for_the_requested_build(tmp_path: Path) -> None:
    grch37_gtf = _touch(tmp_path, "gencode37.gtf")
    storage = _FakeStorage({("grch37", "gencode"): grch37_gtf})

    assert (
        resolve_bundle_paths({"gene_annotation": None}, "grch38", storage=storage)[
            "gene_annotation"
        ]
        is None
    )
    assert (
        resolve_bundle_paths({"gene_annotation": None}, "grch37", storage=storage)[
            "gene_annotation"
        ]
        == grch37_gtf
    )


def test_an_unsupported_build_is_rejected() -> None:
    with pytest.raises(ValueError, match="genome_build"):
        resolve_bundle_paths({}, "hg19", storage=_FakeStorage({}))


def test_missing_bundles_are_logged_when_requested(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level("WARNING", logger="vartriage.bundle.resolve"):
        resolve_bundle_paths(
            {"revel_scores": None},
            "grch38",
            storage=_FakeStorage({}),
            warn_missing=True,
        )

    assert "vartriage bundle download --bundle revel" in caplog.text
    assert len(caplog.records) == 1, "only the slot the caller passed is resolved"


def test_a_configured_spliceai_database_skips_the_spliceai_bundle(
    tmp_path: Path,
) -> None:
    looked_up: list[str] = []

    class _RecordingStorage(_FakeStorage):
        def resolve_path(
            self, build: str, bundle_name: str, strict: bool = False
        ) -> Path | None:
            looked_up.append(bundle_name)
            return None

    config = PipelineConfig(
        vcf_path=_vcf(tmp_path),
        output_path=tmp_path / "out.json",
        prioritization=PrioritizationConfig(
            spliceai_db_path=_touch(tmp_path, "spliceai.db")
        ),
        use_bundles=True,
    )

    resolved = apply_bundles(config, storage=_RecordingStorage({}))

    assert "spliceai" not in looked_up
    assert resolved.prioritization.spliceai_scores_path is None


def test_apply_bundles_builds_annotation_and_scores_from_bundles(
    tmp_path: Path,
) -> None:
    gtf = _touch(tmp_path, "gencode.gtf")
    revel = _touch(tmp_path, "revel.tsv")
    storage = _FakeStorage({("grch38", "gencode"): gtf, ("grch38", "revel"): revel})
    config = PipelineConfig(
        vcf_path=_vcf(tmp_path), output_path=tmp_path / "out.json", use_bundles=True
    )

    resolved = apply_bundles(config, storage=storage)

    assert resolved.annotation is not None
    assert resolved.annotation.gene_annotation_path == gtf
    assert resolved.prioritization.revel_scores_path == revel


def test_apply_bundles_keeps_configured_paths(tmp_path: Path) -> None:
    own_gtf = _touch(tmp_path, "own.gtf")
    own_cadd = _touch(tmp_path, "own_cadd.tsv")
    storage = _FakeStorage(
        {
            ("grch38", "gencode"): _touch(tmp_path, "gencode.gtf"),
            ("grch38", "cadd"): _touch(tmp_path, "bundled_cadd.tsv"),
        }
    )
    config = PipelineConfig(
        vcf_path=_vcf(tmp_path),
        output_path=tmp_path / "out.json",
        annotation=AnnotationConfig(gene_annotation_path=own_gtf),
        prioritization=PrioritizationConfig(cadd_scores_path=own_cadd),
        use_bundles=True,
    )

    resolved = apply_bundles(config, storage=storage)

    assert resolved.annotation is not None
    assert resolved.annotation.gene_annotation_path == own_gtf
    assert resolved.prioritization.cadd_scores_path == own_cadd


def test_apply_bundles_does_nothing_without_use_bundles(tmp_path: Path) -> None:
    config = PipelineConfig(vcf_path=_vcf(tmp_path), output_path=tmp_path / "o.json")

    assert apply_bundles(config, storage=_FakeStorage({})) is config


def test_pipeline_uses_bundles_so_compound_het_gets_annotation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gtf = _touch(tmp_path, "gencode.gtf")
    installed = {("grch38", "gencode"): gtf}
    monkeypatch.setattr(resolve, "BundleStorage", lambda: _FakeStorage(installed))
    config = PipelineConfig(
        vcf_path=_vcf(tmp_path),
        output_path=tmp_path / "out.json",
        inheritance=InheritanceConfig(
            proband="CHILD_01",
            mother="MOTHER_01",
            father="FATHER_01",
            patterns=["compound_het"],
        ),
        use_bundles=True,
    )

    pipeline = Pipeline(config)

    assert pipeline._config.annotation is not None, (
        "the GENCODE bundle must supply the annotation compound_het needs"
    )
    assert pipeline._config.annotation.gene_annotation_path == gtf


def test_pipeline_without_the_gencode_bundle_still_requires_annotation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(resolve, "BundleStorage", lambda: _FakeStorage({}))
    config = PipelineConfig(
        vcf_path=_vcf(tmp_path),
        output_path=tmp_path / "out.json",
        inheritance=InheritanceConfig(
            proband="CHILD_01",
            mother="MOTHER_01",
            father="FATHER_01",
            patterns=["compound_het"],
        ),
        use_bundles=True,
    )

    with pytest.raises(ValueError, match="compound_het"):
        Pipeline(config)


def test_pipeline_rejects_an_unsupported_genome_build(tmp_path: Path) -> None:
    config = PipelineConfig(
        vcf_path=_vcf(tmp_path), output_path=tmp_path / "out.json", genome_build="hg38"
    )

    with pytest.raises(ValueError, match="genome_build"):
        Pipeline(config)


def test_pipeline_rejects_an_api_build_that_differs_from_the_pipeline_build(
    tmp_path: Path,
) -> None:
    from vartriage.api.config import APIConfig

    config = PipelineConfig(
        vcf_path=_vcf(tmp_path),
        output_path=tmp_path / "out.json",
        genome_build="grch38",
        api=APIConfig(mode="api", genome_build="grch37"),
    )

    with pytest.raises(ValueError, match="must match"):
        Pipeline(config)


def test_cli_rejects_an_unsupported_genome_build(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from vartriage.cli import main

    with pytest.raises(SystemExit) as exc:
        main(
            [
                "--vcf",
                str(_vcf(tmp_path)),
                "--output",
                str(tmp_path / "out.json"),
                "--genome-build",
                "hg38",
            ]
        )

    assert exc.value.code == 2
    assert "--genome-build" in capsys.readouterr().err
