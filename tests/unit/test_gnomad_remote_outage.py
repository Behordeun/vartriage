"""Remote gnomAD lookups through a transient outage."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from vartriage.models.resolution import ResolutionState
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.gnomad import RemoteTabixGnomAD

PRESENT = ("chr19", 38485679, "T", "C")
ABSENT = ("chr19", 38486095, "A", "G")
MITO = ("chrM", 3243, "A", "G")
RECORD = "chr19\t38485679\t.\tT\tC\t.\tPASS\tAF=0.02;AF_afr=0.08;AF_nfe=0.001;nhomalt=3"


class _FlakyTabix:
    """A tabix handle whose first ``failures`` fetches raise OSError."""

    def __init__(self, failures: int) -> None:
        self.failures = failures
        self.fetches = 0

    def fetch(self, chrom: str, start: int, end: int) -> list[str]:
        self.fetches += 1
        if self.fetches <= self.failures:
            raise OSError("connection reset by peer")
        return [RECORD] if start < PRESENT[1] <= end else []

    def close(self) -> None:
        return None


def _backend(tmp_path: Path, passes: int = 2) -> RemoteTabixGnomAD:
    # The exomes-only preset keeps the fallback out of these tests; the
    # composite preset runs the genomes query against the same fake handle.
    config = RemoteTabixConfig(
        gnomad_remote_url="gnomad-exomes-v4-grch38",
        gnomad_genomes_remote_url=None,
        cache_path=tmp_path / "remote_cache.db",
        cache_ttl_days=-1,
        max_retries=0,
        deferred_retry_passes=passes,
        deferred_retry_delay=0,
    )
    backend = RemoteTabixGnomAD(config)
    backend._genomes_url_template = None
    return backend


def _open_with(handle: _FlakyTabix, missing: set[str] | None = None):
    missing = missing or set()

    def open_chrom(self, chrom: str, is_genomes: bool = False):
        if chrom in missing:
            raise OSError(f"could not open file for {chrom}")
        return handle

    return open_chrom


def _states(resolutions) -> list[ResolutionState]:
    return [res.state for res in resolutions]


def test_population_lookup_recovers_from_an_outage_in_a_deferred_pass(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)
    handle = _FlakyTabix(failures=1)

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(handle)):
        result = backend.lookup_batch_population_resolutions([PRESENT, ABSENT])

    assert _states(result) == [ResolutionState.FOUND, ResolutionState.CONFIRMED_ABSENT]
    assert result[0].value is not None and result[0].value["AF_afr"] == 0.08
    assert backend.population_lookup_failures == 0, "the deferred pass recovered"
    assert handle.fetches == 2, "one failed fetch, then one deferred retry"


def test_population_lookup_that_never_recovers_is_reported_as_failed(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)
    handle = _FlakyTabix(failures=100)

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(handle)):
        result = backend.lookup_batch_population_resolutions([PRESENT, ABSENT])

    assert _states(result) == [ResolutionState.LOOKUP_FAILED] * 2, (
        "a failed lookup must not read as absent from gnomAD"
    )
    assert backend.population_lookup_failures == 2
    assert handle.fetches == 3, "first pass plus two deferred passes"


def test_failed_population_lookup_is_not_cached_and_is_queried_again(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path, passes=0)
    down = _FlakyTabix(failures=100)
    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(down)):
        backend.lookup_batch_population_resolutions([PRESENT])

    up = _FlakyTabix(failures=0)
    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(up)):
        again = backend.lookup_batch_population_resolutions([PRESENT])

    assert _states(again) == [ResolutionState.FOUND]
    assert up.fetches == 1, "the earlier failure left no cache entry behind"


def test_confirmed_absence_is_cached_as_absent(tmp_path: Path) -> None:
    backend = _backend(tmp_path)
    handle = _FlakyTabix(0)
    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(handle)):
        first = backend.lookup_batch_population_resolutions([ABSENT])

    assert handle.fetches == 1, "the absence comes from a completed remote query"
    assert _states(first) == [ResolutionState.CONFIRMED_ABSENT]

    with patch.object(
        RemoteTabixGnomAD,
        "_query_range_populations",
        side_effect=AssertionError("a cached absence must not be queried"),
    ):
        again = backend.lookup_batch_population_resolutions([ABSENT])

    assert _states(again) == [ResolutionState.CONFIRMED_ABSENT]


def test_open_circuit_breaker_defers_lookups_instead_of_dropping_them(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    backend = _backend(tmp_path)
    opened = {"done": False}

    def breaker_open_once(self) -> bool:
        if opened["done"]:
            return False
        opened["done"] = True
        return True

    with (
        patch.object(
            RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(_FlakyTabix(0))
        ),
        patch.object(type(backend._breaker), "is_open", property(breaker_open_once)),
        caplog.at_level("WARNING", logger="vartriage.remote.gnomad"),
    ):
        result = backend.lookup_batch_population_resolutions([PRESENT])

    assert _states(result) == [ResolutionState.FOUND]
    assert "Circuit breaker open" in caplog.text, "the skip is logged at WARNING"


def test_chromosome_without_a_file_in_the_release_is_not_queried(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)
    calls: list[str] = []
    open_chrom = _open_with(_FlakyTabix(0))

    def counting_open(self, chrom: str, is_genomes: bool = False):
        calls.append(chrom)
        return open_chrom(self, chrom, is_genomes)

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", counting_open):
        result = backend.lookup_batch_population_resolutions([MITO, PRESENT])

    assert _states(result) == [ResolutionState.LOOKUP_FAILED, ResolutionState.FOUND]
    assert result[0].reason == "The gnomAD release has no file for chrM"
    assert "chrM" not in calls, "the gnomAD v4 preset has no mitochondrial file"


def test_failed_first_open_is_retried_in_a_deferred_pass(tmp_path: Path) -> None:
    backend = _backend(tmp_path)
    opens = {"n": 0}
    handle = _FlakyTabix(0)

    def open_fails_once(self, chrom: str, is_genomes: bool = False):
        opens["n"] += 1
        if opens["n"] == 1:
            raise OSError("could not open file: connection refused")
        return handle

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", open_fails_once):
        result = backend.lookup_batch_population_resolutions([PRESENT])

    assert _states(result) == [ResolutionState.FOUND], (
        "an open that fails during an outage is not taken as a missing file"
    )


def test_result_another_caller_cached_is_used_instead_of_a_failure(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path, passes=0)
    other = _backend(tmp_path, passes=0)
    other_map = {"AF": 0.02, "AF_afr": 0.08}

    def fail_after_other_caller_finishes(self, chrom, group, is_genomes=False):
        other._cache.put_population_batch(
            other._population_source_id, [(*v, other_map) for v in group]
        )
        return False, {}

    with patch.object(
        RemoteTabixGnomAD, "_query_range_populations", fail_after_other_caller_finishes
    ):
        result = backend.lookup_batch_population_resolutions([PRESENT])

    assert _states(result) == [ResolutionState.FOUND]
    assert backend.population_lookup_failures == 0


def test_mitochondrial_variants_are_queried_for_a_raw_url(tmp_path: Path) -> None:
    config = RemoteTabixConfig(
        gnomad_remote_url="https://example.com/{chrom}.vcf.bgz",
        cache_path=tmp_path / "remote_cache.db",
        max_retries=0,
        deferred_retry_delay=0,
    )
    backend = RemoteTabixGnomAD(config)
    calls: list[str] = []
    open_chrom = _open_with(_FlakyTabix(0))

    def counting_open(self, chrom: str, is_genomes: bool = False):
        calls.append(chrom)
        return open_chrom(self, chrom, is_genomes)

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", counting_open):
        backend.lookup_batch_population_resolutions([MITO])

    assert "chrM" in calls, "a URL outside the presets declares no missing files"


def test_global_frequency_lookup_recovers_from_an_outage(tmp_path: Path) -> None:
    backend = _backend(tmp_path)
    handle = _FlakyTabix(failures=1)

    with patch.object(RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(handle)):
        result = backend.lookup_batch_resolutions([PRESENT, ABSENT])

    assert _states(result) == [ResolutionState.FOUND, ResolutionState.CONFIRMED_ABSENT]
    assert result[0].value == 0.02
    assert backend.frequency_lookup_failures == 0


def test_global_frequency_lookup_that_never_recovers_is_reported_as_failed(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)

    with patch.object(
        RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(_FlakyTabix(100))
    ):
        result = backend.lookup_batch_resolutions([PRESENT, ABSENT])

    assert _states(result) == [ResolutionState.LOOKUP_FAILED] * 2
    assert backend.frequency_lookup_failures == 2


def test_lookup_batch_populations_keeps_its_map_or_none_contract(
    tmp_path: Path,
) -> None:
    backend = _backend(tmp_path)

    with patch.object(
        RemoteTabixGnomAD, "_get_tabix_for_chrom", _open_with(_FlakyTabix(0))
    ):
        maps = backend.lookup_batch_populations([PRESENT, ABSENT])

    assert maps[0] is not None and maps[0]["AF"] == 0.02
    assert maps[1] is None


@pytest.mark.parametrize(
    ("field", "value"),
    [("deferred_retry_passes", -1), ("deferred_retry_delay", -0.5)],
)
def test_config_rejects_negative_deferred_retry_settings(
    field: str, value: float
) -> None:
    with pytest.raises(ValueError, match=field):
        RemoteTabixConfig(gnomad_remote_url="gnomad-v4-grch38", **{field: value})
