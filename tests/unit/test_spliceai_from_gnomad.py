"""SpliceAI scores read from gnomAD site records."""

from __future__ import annotations

from pathlib import Path

from vartriage.annotation import engine as annotation_engine
from vartriage.models.config import PrioritizationConfig
from vartriage.models.variant import (
    AnnotatedVariant,
    FunctionalConsequence,
    Variant,
)
from vartriage.prioritization.engine import PrioritizationEngine
from vartriage.remote import gnomad
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.gnomad import RemoteTabixGnomAD

INFO = "AF=0.0001;AF_afr=0.0002;nhomalt=0;spliceai_ds_max=0.91"


def _record(alt: str, info: str = INFO) -> str:
    return f"chr17\t43063950\t.\tC\t{alt}\t.\tPASS\t{info}"


def _annotated(pos: int, spliceai: float | None) -> AnnotatedVariant:
    return AnnotatedVariant(
        variant=Variant("chr17", pos, None, "C", "T", 99.0, "PASS", {}),
        consequence=FunctionalConsequence.SPLICE_SITE,
        gnomad_spliceai_ds_max=spliceai,
    )


def test_single_alt_record_carries_its_spliceai_score() -> None:
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(_record("T"))

    assert entries is not None
    assert entries[0][3][gnomad.SPLICEAI_KEY] == 0.91


def test_multi_alt_record_does_not_attribute_the_per_site_score() -> None:
    info = "AF=0.0001,0.0003;nhomalt=0,0;spliceai_ds_max=0.91"
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(_record("T,G", info))

    assert entries is not None
    assert all(gnomad.SPLICEAI_KEY not in e[3] for e in entries), (
        "a Number=1 score cannot be assigned to one of several alleles"
    )


def test_missing_or_dot_spliceai_value_is_omitted() -> None:
    entries = RemoteTabixGnomAD._parse_gnomad_record_populations(
        _record("T", "AF=0.0001;spliceai_ds_max=.")
    )

    assert entries is not None
    assert gnomad.SPLICEAI_KEY not in entries[0][3]


def test_population_cache_id_is_versioned(tmp_path: Path) -> None:
    backend = RemoteTabixGnomAD(
        RemoteTabixConfig(
            gnomad_remote_url="gnomad-v4-grch38",
            cache_path=tmp_path / "cache.db",
            cache_ttl_days=-1,
        )
    )

    assert backend._population_source_id == f"{backend._source_id}|pop2", (
        "maps cached before SpliceAI was parsed must not be read back"
    )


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
