"""SpliceAI scores read from gnomAD site records."""

from __future__ import annotations

import logging
import math
from pathlib import Path
from unittest.mock import patch

import pytest

from vartriage.annotation import engine as annotation_engine
from vartriage.models.config import PrioritizationConfig
from vartriage.models.variant import (
    AnnotatedVariant,
    FunctionalConsequence,
    Variant,
)
from vartriage.prioritization.engine import PrioritizationEngine
from vartriage.prioritization.scoring import (
    ScoreValidationWarning,
    validate_spliceai_scores,
)
from vartriage.remote import gnomad
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.gnomad import RemoteTabixGnomAD

INFO = "AF=0.0001;AF_afr=0.0002;nhomalt=0;spliceai_ds_max=0.91"
VARIANT = ("chr17", 43063950, "C", "T")


def _record(alt: str, info: str = INFO) -> str:
    return f"chr17\t43063950\t.\tC\t{alt}\t.\tPASS\t{info}"


def _annotated(pos: int, spliceai: float | None) -> AnnotatedVariant:
    return AnnotatedVariant(
        variant=Variant("chr17", pos, None, "C", "T", 99.0, "PASS", {}),
        consequence=FunctionalConsequence.SPLICE_SITE,
        gnomad_spliceai_ds_max=spliceai,
    )


def _backend(tmp_path: Path) -> RemoteTabixGnomAD:
    return RemoteTabixGnomAD(
        RemoteTabixConfig(
            gnomad_remote_url="gnomad-v4-grch38",
            cache_path=tmp_path / "cache.db",
            cache_ttl_days=-1,
        )
    )


@pytest.mark.parametrize("score", [0.0, 0.07, 0.42, 0.91, 1.0])
def test_single_alt_record_carries_its_spliceai_score(score: float) -> None:
    info = f"AF=0.0001;nhomalt=0;spliceai_ds_max={score}"
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(_record("T", info))

    assert entries is not None
    assert entries[0][3][gnomad.SPLICEAI_KEY] == score, (
        f"expected the record's own score {score}"
    )


def test_multi_alt_record_does_not_attribute_the_per_site_score() -> None:
    info = "AF=0.0001,0.0003;nhomalt=0,0;spliceai_ds_max=0.91"
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(_record("T,G", info))

    assert entries is not None
    assert [(e[2], e[3]["AF"]) for e in entries] == [("T", 0.0001), ("G", 0.0003)], (
        "both alleles keep their frequencies"
    )
    assert all(gnomad.SPLICEAI_KEY not in e[3] for e in entries), (
        "a Number=1 score cannot be assigned to one of several alleles"
    )


@pytest.mark.parametrize("raw", [".", "nan", "NaN", "inf", "-inf", "abc"])
def test_missing_malformed_or_non_finite_spliceai_value_is_omitted(raw: str) -> None:
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(
        _record("T", f"AF=0.0001;spliceai_ds_max={raw}")
    )

    assert entries is not None
    assert gnomad.SPLICEAI_KEY not in entries[0][3], f"{raw!r} must not be kept"


def test_population_cache_id_is_versioned(tmp_path: Path) -> None:
    backend = _backend(tmp_path)

    assert backend._population_source_id == f"{backend._source_id}|pop2", (
        "maps cached before SpliceAI was parsed must not be read back"
    )


def test_map_cached_under_the_old_id_is_ignored_and_queried_again(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)
    old_map = {"AF": 0.0001}
    backend._cache.put_population_batch(backend._source_id, [(*VARIANT, old_map)])
    fresh_map = {"AF": 0.0001, gnomad.SPLICEAI_KEY: 0.91}
    queried: list[tuple[str, int, str, str]] = []

    def query(self, chrom, group, is_genomes=False):
        queried.extend(group)
        return True, {v: fresh_map for v in group}

    with patch.object(RemoteTabixGnomAD, "_query_range_populations", query):
        result = backend.lookup_batch_populations([VARIANT])

    assert queried == [VARIANT], "an old-id map must not count as a cache hit"
    assert result == [fresh_map]


def test_annotation_engine_and_remote_backend_agree_on_the_key() -> None:
    assert annotation_engine.SPLICEAI_KEY == gnomad.SPLICEAI_KEY


def _scores(config: PrioritizationConfig, batch: list[AnnotatedVariant]) -> list:
    engine = PrioritizationEngine(config)
    return [v.spliceai_score for v in engine._score_batch(batch)]


def test_gnomad_spliceai_is_used_only_when_enabled() -> None:
    batch = [_annotated(10, 0.91), _annotated(20, None)]

    off = _scores(PrioritizationConfig(), batch)
    on = _scores(PrioritizationConfig(spliceai_from_gnomad=True), batch)

    assert off == [None, None], "default behaviour must not change"
    assert sorted(on, key=lambda s: s is None) == [0.91, None]


def test_spliceai_file_wins_over_gnomad_record(tmp_path: Path) -> None:
    scores = tmp_path / "spliceai.tsv"
    scores.write_text("#chrom\tpos\tref\talt\tscore\nchr17\t10\tC\tT\t0.30\n")
    config = PrioritizationConfig(
        spliceai_scores_path=scores, spliceai_from_gnomad=True
    )

    result = _scores(config, [_annotated(10, 0.91)])

    assert result == [0.30], "a configured SpliceAI file takes precedence"


def test_configured_file_without_entries_still_wins(tmp_path: Path) -> None:
    scores = tmp_path / "spliceai.tsv"
    scores.write_text("#chrom\tpos\tref\talt\tscore\n")
    config = PrioritizationConfig(
        spliceai_scores_path=scores, spliceai_from_gnomad=True
    )

    result = _scores(config, [_annotated(10, 0.91)])

    assert result == [None], "an empty configured file must not hand over to gnomAD"


def test_validator_rejects_nan_spliceai_scores() -> None:
    with pytest.warns(ScoreValidationWarning):
        result = validate_spliceai_scores([math.nan, 0.5])

    assert result == [None, 0.5], "NaN must not reach scoring as a valid score"


def test_pipeline_warns_when_no_backend_can_supply_the_score(
    caplog: pytest.LogCaptureFixture,
) -> None:
    from vartriage.models.config import PipelineConfig, ReportConfig
    from vartriage.pipeline import Pipeline

    pipeline = Pipeline.__new__(Pipeline)
    pipeline._config = PipelineConfig(
        vcf_path=Path("in.vcf"),
        output_path=Path("out.json"),
        prioritization=PrioritizationConfig(spliceai_from_gnomad=True),
        report=ReportConfig(output_format="json"),
    )

    with caplog.at_level(logging.WARNING, logger="vartriage.pipeline"):
        pipeline._warn_if_gnomad_spliceai_unavailable(None)

    assert "no variant will get a SpliceAI score" in caplog.text
