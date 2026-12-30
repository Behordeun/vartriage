"""The gnomAD cache keeps exomes-only results apart from fallback results."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

from vartriage.remote.cache import RemoteScoreCache
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.gnomad import RemoteTabixGnomAD
from vartriage.remote.presets import preset_name_for_url, resolve_preset

VARIANT = ("chr17", 43061077, "G", "C")
GENOMES_MAP = {"AF": 0.0014, "AF_afr": 0.005}


def _backend(tmp_path: Path, preset: str = "gnomad-v4-grch38") -> RemoteTabixGnomAD:
    config = RemoteTabixConfig(
        gnomad_remote_url=preset,
        cache_path=tmp_path / "remote_cache.db",
        cache_ttl_days=-1,
        deferred_retry_delay=0,
    )
    return RemoteTabixGnomAD(config)


def _fake_query(exomes_ok: bool, genomes_ok: bool, genomes_map: dict):
    """Return a stand-in for _query_range_populations.

    Exomes never find the variant. Genomes find it when ``genomes_map`` is set.
    """

    def query(self, chrom, group, is_genomes=False):
        if is_genomes:
            if not genomes_ok:
                return False, {}
            return True, {v: genomes_map for v in group if genomes_map}
        return exomes_ok, {}

    return query


def test_fallback_source_id_differs_from_the_exomes_only_id(tmp_path: Path) -> None:
    backend = _backend(tmp_path)

    assert backend._source_id == (
        "gnomad-remote:gnomad-exomes-v4-grch38+fallback:gnomad-genomes-v4-grch38"
    )


def test_composite_and_exomes_presets_share_one_fallback_cache(tmp_path: Path) -> None:
    composite = _backend(tmp_path, "gnomad-v4-grch38")
    exomes = _backend(tmp_path, "gnomad-exomes-v4-grch38")

    assert composite._source_id == exomes._source_id, (
        "both presets run the genomes fallback, so their cached results agree"
    )


def test_genomes_only_preset_keeps_its_plain_source_id(tmp_path: Path) -> None:
    backend = _backend(tmp_path, "gnomad-genomes-v4-grch38")

    assert backend._source_id == "gnomad-remote:gnomad-genomes-v4-grch38"


def test_preset_name_for_url_maps_a_preset_url_back_to_its_name() -> None:
    url = resolve_preset("gnomad-genomes-v4-grch38")

    assert preset_name_for_url(url) == "gnomad-genomes-v4-grch38"
    assert preset_name_for_url("https://example.org/x.vcf.bgz") == (
        "https://example.org/x.vcf.bgz"
    )


def test_exomes_only_absence_from_an_older_cache_does_not_skip_the_fallback(
    tmp_path: Path,
) -> None:
    # An older release wrote an empty map under the plain exomes id after
    # querying exomes only. That entry must not stop the fallback now.
    cache = RemoteScoreCache(db_path=tmp_path / "remote_cache.db", ttl_days=-1)
    cache.put_population_batch(
        "gnomad-remote:gnomad-exomes-v4-grch38", [(*VARIANT, {})]
    )
    backend = _backend(tmp_path)

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        _fake_query(exomes_ok=True, genomes_ok=True, genomes_map=GENOMES_MAP),
    ):
        result = backend.lookup_batch_populations([VARIANT])

    assert result == [GENOMES_MAP], "genomes frequency must be found"


def test_failed_genomes_fallback_is_not_cached_as_absence(tmp_path: Path) -> None:
    backend = _backend(tmp_path)

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        _fake_query(exomes_ok=True, genomes_ok=False, genomes_map=GENOMES_MAP),
    ):
        first = backend.lookup_batch_populations([VARIANT])
    assert first == [None]

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        _fake_query(exomes_ok=True, genomes_ok=True, genomes_map=GENOMES_MAP),
    ):
        second = backend.lookup_batch_populations([VARIANT])

    assert second == [GENOMES_MAP], (
        "a failed fallback must be retried, not read back as absent"
    )


def test_absence_in_both_exomes_and_genomes_is_cached(tmp_path: Path) -> None:
    backend = _backend(tmp_path)

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        _fake_query(exomes_ok=True, genomes_ok=True, genomes_map={}),
    ):
        backend.lookup_batch_populations([VARIANT])

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        side_effect=AssertionError("confirmed absence must be a cache hit"),
    ):
        again = backend.lookup_batch_populations([VARIANT])

    assert again == [None]


def test_preset_name_and_its_url_share_one_cache_id(tmp_path: Path) -> None:
    by_name = _backend(tmp_path, "gnomad-exomes-v4-grch38")
    by_url = _backend(tmp_path, resolve_preset("gnomad-exomes-v4-grch38"))

    assert by_name._source_id == by_url._source_id


def test_failed_fallback_uses_a_frequency_another_caller_cached(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)
    other = _backend(tmp_path)

    def query_and_let_other_caller_finish(self, chrom, group, is_genomes=False):
        if not is_genomes:
            return True, {}
        # Another process finishes first and stores the genomes frequency.
        other._cache.put_population_batch(
            other._population_source_id, [(*VARIANT, GENOMES_MAP)]
        )
        return False, {}

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        query_and_let_other_caller_finish,
    ):
        result = backend.lookup_batch_populations([VARIANT])

    assert result == [GENOMES_MAP], "the stored frequency must not be dropped"
