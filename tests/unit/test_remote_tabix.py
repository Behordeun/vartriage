"""Unit tests for the remote tabix score backend modules."""

from __future__ import annotations

import time
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from vartriage.remote.cache import RemoteScoreCache
from vartriage.remote.circuit_breaker import CircuitBreaker, CircuitState
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.presets import (
    get_preset,
    is_preset_name,
    list_presets,
    resolve_cache_source_id,
    resolve_preset,
)

# ============================================================
# RemoteTabixConfig tests
# ============================================================


class TestRemoteTabixConfig:
    """Validation and property behavior for RemoteTabixConfig."""

    def test_defaults_have_no_remote_active(self) -> None:
        config = RemoteTabixConfig()
        assert not config.is_cadd_active
        assert not config.is_gnomad_active
        assert not config.has_any_remote

    def test_cadd_url_activates_cadd(self) -> None:
        config = RemoteTabixConfig(cadd_remote_url="cadd-v1.7-grch38")
        assert config.is_cadd_active
        assert not config.is_gnomad_active
        assert config.has_any_remote

    def test_gnomad_url_activates_gnomad(self) -> None:
        config = RemoteTabixConfig(gnomad_remote_url="gnomad-exomes-v4-grch38")
        assert not config.is_cadd_active
        assert config.is_gnomad_active
        assert config.has_any_remote

    def test_both_urls_active(self) -> None:
        config = RemoteTabixConfig(
            cadd_remote_url="cadd-v1.7-grch38",
            gnomad_remote_url="gnomad-exomes-v4-grch38",
        )
        assert config.is_cadd_active
        assert config.is_gnomad_active

    def test_cache_ttl_minus_one_is_pinned(self) -> None:
        config = RemoteTabixConfig(cache_ttl_days=-1)
        assert config.cache_ttl_days == -1

    def test_cache_ttl_below_minus_one_raises(self) -> None:
        with pytest.raises(ValueError, match="cache_ttl_days must be >= -1"):
            RemoteTabixConfig(cache_ttl_days=-2)

    def test_connect_timeout_zero_raises(self) -> None:
        with pytest.raises(ValueError, match="connect_timeout must be > 0"):
            RemoteTabixConfig(connect_timeout=0)

    def test_read_timeout_negative_raises(self) -> None:
        with pytest.raises(ValueError, match="read_timeout must be > 0"):
            RemoteTabixConfig(read_timeout=-1.0)

    def test_max_retries_negative_raises(self) -> None:
        with pytest.raises(ValueError, match="max_retries must be >= 0"):
            RemoteTabixConfig(max_retries=-1)

    def test_batch_window_zero_raises(self) -> None:
        with pytest.raises(ValueError, match="batch_window_bp must be >= 1"):
            RemoteTabixConfig(batch_window_bp=0)

    def test_frozen_dataclass(self) -> None:
        config = RemoteTabixConfig()
        with pytest.raises(AttributeError):
            config.cache_ttl_days = 60  # type: ignore[misc]


# ============================================================
# Presets tests
# ============================================================


class TestPresets:
    """Named preset registry resolution."""

    def test_resolve_known_cadd_preset(self) -> None:
        url = resolve_preset("cadd-v1.7-grch38")
        assert "krishna.gs.washington.edu" in url
        assert "GRCh38" in url

    def test_resolve_known_gnomad_preset(self) -> None:
        url = resolve_preset("gnomad-exomes-v4-grch38")
        assert "{chrom}" in url
        assert "gnomad" in url

    def test_resolve_gnomad_genomes_preset(self) -> None:
        url = resolve_preset("gnomad-genomes-v4-grch38")
        assert "{chrom}" in url
        assert "genomes" in url
        assert "gnomad.genomes.v4.1.1" in url

    def test_gnomad_genomes_preset_metadata(self) -> None:
        entry = get_preset("gnomad-genomes-v4-grch38")
        assert entry is not None
        assert entry.source == "gnomad"
        assert entry.genome_build == "grch38"

    def test_resolve_raw_url_passes_through(self) -> None:
        raw = "https://example.com/scores.tsv.gz"
        assert resolve_preset(raw) == raw

    def test_resolve_http_url_passes_through(self) -> None:
        raw = "http://internal.server/scores.tsv.gz"
        assert resolve_preset(raw) == raw

    def test_resolve_unknown_preset_raises(self) -> None:
        with pytest.raises(ValueError, match="Unknown preset 'nonexistent'"):
            resolve_preset("nonexistent")

    def test_error_message_lists_available_presets(self) -> None:
        with pytest.raises(ValueError, match=r"cadd-v1\.7-grch38"):
            resolve_preset("bogus")

    def test_get_preset_returns_entry(self) -> None:
        entry = get_preset("cadd-v1.7-grch38")
        assert entry is not None
        assert entry.source == "cadd"
        assert entry.genome_build == "grch38"

    def test_get_preset_returns_none_for_unknown(self) -> None:
        assert get_preset("nonexistent") is None

    def test_list_presets_returns_all(self) -> None:
        presets = list_presets()
        assert len(presets) == 6

    def test_list_presets_filtered_by_source(self) -> None:
        cadd_presets = list_presets(source="cadd")
        gnomad_presets = list_presets(source="gnomad")
        assert all(p.source == "cadd" for p in cadd_presets)
        assert all(p.source == "gnomad" for p in gnomad_presets)
        assert len(cadd_presets) == 3
        assert len(gnomad_presets) == 3

    def test_list_presets_sorted_by_name(self) -> None:
        presets = list_presets()
        names = [p.name for p in presets]
        assert names == sorted(names)

    def test_is_preset_name_true(self) -> None:
        assert is_preset_name("cadd-v1.7-grch38")

    def test_is_preset_name_false_for_url(self) -> None:
        assert not is_preset_name("https://example.com/file.tsv.gz")

    def test_is_preset_name_false_for_unknown(self) -> None:
        assert not is_preset_name("unknown-preset")

    def test_composite_shares_cache_source_id_with_exomes(self) -> None:
        composite_id = resolve_cache_source_id("gnomad-remote", "gnomad-v4-grch38")
        exomes_id = resolve_cache_source_id("gnomad-remote", "gnomad-exomes-v4-grch38")
        assert composite_id == exomes_id == "gnomad-remote:gnomad-exomes-v4-grch38"

    def test_gnomad_backend_resolves_genomes_fallback_dynamically(self) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        # Composite preset activates genomes fallback
        c1 = RemoteTabixConfig(gnomad_remote_url="gnomad-v4-grch38")
        b1 = RemoteTabixGnomAD(c1)
        assert b1._genomes_url_template is not None
        assert "genomes" in b1._genomes_url_template

        # Raw v4 exomes URL activates genomes fallback
        raw_exomes = "https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1.1/vcf/exomes/gnomad.exomes.v4.1.1.sites.{chrom}.vcf.bgz"
        c2 = RemoteTabixConfig(gnomad_remote_url=raw_exomes)
        b2 = RemoteTabixGnomAD(c2)
        assert b2._genomes_url_template is not None
        assert "genomes" in b2._genomes_url_template

        # Custom genomes URL explicitly provided
        c3 = RemoteTabixConfig(
            gnomad_remote_url="https://custom.org/exomes.vcf.bgz",
            gnomad_genomes_remote_url="gnomad-genomes-v4-grch38",
        )
        b3 = RemoteTabixGnomAD(c3)
        assert b3._genomes_url_template is not None
        assert "genomes" in b3._genomes_url_template

        # Genomes-only preset has no secondary fallback
        c4 = RemoteTabixConfig(gnomad_remote_url="gnomad-genomes-v4-grch38")
        b4 = RemoteTabixGnomAD(c4)
        assert b4._genomes_url_template is None


# ============================================================
# RemoteScoreCache tests
# ============================================================


@pytest.fixture
def score_cache(tmp_path: Path) -> RemoteScoreCache:
    """Fresh score cache with 1-day TTL."""
    c = RemoteScoreCache(db_path=tmp_path / "test_remote_cache.db", ttl_days=1)
    yield c
    c.close()


@pytest.fixture
def pinned_score_cache(tmp_path: Path) -> RemoteScoreCache:
    """Score cache with pinned mode (never expires)."""
    c = RemoteScoreCache(db_path=tmp_path / "pinned_remote_cache.db", ttl_days=-1)
    yield c
    c.close()


class TestRemoteScoreCache:
    """SQLite score cache with TTL and batch operations."""

    def test_put_and_get_single(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        result = score_cache.get("cadd-remote", "chr1", 100, "A", "T")
        assert result == 23.5

    def test_get_missing_returns_none(self, score_cache: RemoteScoreCache) -> None:
        assert score_cache.get("cadd-remote", "chr1", 999, "G", "C") is None

    def test_put_overwrites(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 10.0)
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 25.0)
        assert score_cache.get("cadd-remote", "chr1", 100, "A", "T") == 25.0

    def test_different_sources_are_independent(
        self, score_cache: RemoteScoreCache
    ) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 10.0)
        score_cache.put("gnomad-remote", "chr1", 100, "A", "T", 0.001)
        assert score_cache.get("cadd-remote", "chr1", 100, "A", "T") == 10.0
        assert score_cache.get("gnomad-remote", "chr1", 100, "A", "T") == 0.001

    def test_get_batch_returns_positional_results(
        self, score_cache: RemoteScoreCache
    ) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        score_cache.put("cadd-remote", "chr1", 200, "G", "C", 15.0)

        variants = [
            ("chr1", 100, "A", "T"),
            ("chr1", 150, "C", "G"),  # not cached
            ("chr1", 200, "G", "C"),
        ]
        results = score_cache.get_batch("cadd-remote", variants)
        assert results == [23.5, None, 15.0]

    def test_put_batch(self, score_cache: RemoteScoreCache) -> None:
        entries = [
            ("chr1", 100, "A", "T", 23.5),
            ("chr1", 200, "G", "C", 15.0),
            ("chr2", 50, "T", "A", 8.2),
        ]
        score_cache.put_batch("cadd-remote", entries)
        assert score_cache.get("cadd-remote", "chr1", 100, "A", "T") == 23.5
        assert score_cache.get("cadd-remote", "chr2", 50, "T", "A") == 8.2

    def test_put_batch_empty_is_noop(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put_batch("cadd-remote", [])
        stats = score_cache.stats()
        assert stats.entry_count == 0

    def test_expired_entry_returns_none(self, tmp_path: Path) -> None:
        # Use 1-day TTL and insert a record with timestamp far in the past
        cache = RemoteScoreCache(db_path=tmp_path / "short_ttl.db", ttl_days=1)
        # Manually insert with very old timestamp (epoch 0 = 1970)
        conn = cache._ensure_connection()
        conn.execute(
            "INSERT INTO remote_scores VALUES (?, ?, ?, ?, ?, ?, ?)",
            ("cadd-remote", "chr1", 100, "A", "T", 23.5, 0),
        )
        conn.commit()
        assert cache.get("cadd-remote", "chr1", 100, "A", "T") is None
        cache.close()

    def test_pinned_mode_never_expires(
        self, pinned_score_cache: RemoteScoreCache
    ) -> None:
        # Insert with a very old timestamp
        conn = pinned_score_cache._ensure_connection()
        conn.execute(
            "INSERT INTO remote_scores VALUES (?, ?, ?, ?, ?, ?, ?)",
            ("cadd-remote", "chr1", 100, "A", "T", 23.5, 1000000),
        )
        conn.commit()
        assert pinned_score_cache.get("cadd-remote", "chr1", 100, "A", "T") == 23.5

    def test_evict_expired(self, tmp_path: Path) -> None:
        cache = RemoteScoreCache(db_path=tmp_path / "evict.db", ttl_days=1)
        # Insert with current time
        cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        # Insert with old time
        conn = cache._ensure_connection()
        conn.execute(
            "INSERT OR REPLACE INTO remote_scores VALUES (?, ?, ?, ?, ?, ?, ?)",
            ("cadd-remote", "chr1", 200, "G", "C", 15.0, 0),
        )
        conn.commit()
        evicted = cache.evict_expired()
        assert evicted == 1
        assert cache.get("cadd-remote", "chr1", 100, "A", "T") == 23.5
        assert cache.get("cadd-remote", "chr1", 200, "G", "C") is None
        cache.close()

    def test_evict_expired_pinned_is_noop(
        self, pinned_score_cache: RemoteScoreCache
    ) -> None:
        pinned_score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        assert pinned_score_cache.evict_expired() == 0

    def test_clear_all(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        score_cache.put("gnomad-remote", "chr1", 100, "A", "T", 0.001)
        deleted = score_cache.clear()
        assert deleted == 2
        assert score_cache.stats().entry_count == 0

    def test_clear_by_source(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        score_cache.put("gnomad-remote", "chr1", 100, "A", "T", 0.001)
        deleted = score_cache.clear(source="cadd-remote")
        assert deleted == 1
        assert score_cache.get("gnomad-remote", "chr1", 100, "A", "T") == 0.001

    def test_stats(self, score_cache: RemoteScoreCache) -> None:
        score_cache.put("cadd-remote", "chr1", 100, "A", "T", 23.5)
        score_cache.put("gnomad-remote", "chr1", 100, "A", "T", 0.001)
        stats = score_cache.stats()
        assert stats.entry_count == 2
        assert stats.entries_by_source == {"cadd-remote": 1, "gnomad-remote": 1}
        assert stats.disk_size_bytes > 0


# ============================================================
# CircuitBreaker tests
# ============================================================


class TestCircuitBreaker:
    """Circuit breaker state machine transitions."""

    def test_starts_closed(self) -> None:
        cb = CircuitBreaker()
        assert cb.state == CircuitState.CLOSED
        assert not cb.is_open

    def test_single_failure_stays_closed(self) -> None:
        cb = CircuitBreaker(failure_threshold=5)
        cb.record_failure()
        assert cb.state == CircuitState.CLOSED

    def test_opens_at_threshold(self) -> None:
        cb = CircuitBreaker(failure_threshold=3, failure_window_seconds=60.0)
        cb.record_failure()
        cb.record_failure()
        cb.record_failure()
        assert cb.state == CircuitState.OPEN
        assert cb.is_open

    def test_success_resets_failure_count(self) -> None:
        cb = CircuitBreaker(failure_threshold=3)
        cb.record_failure()
        cb.record_failure()
        cb.record_success()
        cb.record_failure()
        cb.record_failure()
        # Still needs 3 consecutive — success reset the counter
        assert cb.state == CircuitState.CLOSED

    def test_transitions_to_half_open_after_recovery(self) -> None:
        cb = CircuitBreaker(
            failure_threshold=2,
            recovery_seconds=0.01,
        )
        cb.record_failure()
        cb.record_failure()
        assert cb.state == CircuitState.OPEN

        time.sleep(0.02)
        assert cb.state == CircuitState.HALF_OPEN
        assert not cb.is_open  # half-open allows probe

    def test_success_in_half_open_closes_circuit(self) -> None:
        cb = CircuitBreaker(
            failure_threshold=2,
            recovery_seconds=0.01,
        )
        cb.record_failure()
        cb.record_failure()
        time.sleep(0.02)
        assert cb.state == CircuitState.HALF_OPEN

        cb.record_success()
        assert cb.state == CircuitState.CLOSED

    def test_failure_in_half_open_reopens(self) -> None:
        cb = CircuitBreaker(
            failure_threshold=2,
            recovery_seconds=0.01,
        )
        cb.record_failure()
        cb.record_failure()
        time.sleep(0.02)
        assert cb.state == CircuitState.HALF_OPEN

        cb.record_failure()
        assert cb.state == CircuitState.OPEN

    def test_old_failures_outside_window_are_forgotten(self) -> None:
        cb = CircuitBreaker(
            failure_threshold=3,
            failure_window_seconds=0.01,
        )
        cb.record_failure()
        cb.record_failure()
        time.sleep(0.02)
        # Old failures expired
        cb.record_failure()
        assert cb.state == CircuitState.CLOSED


# ============================================================
# RemoteTabixCADD tests (mocked pysam)
# ============================================================


class TestRemoteTabixCADD:
    """CADD backend with mocked pysam.TabixFile."""

    def _make_config(self, tmp_path: Path) -> RemoteTabixConfig:
        return RemoteTabixConfig(
            cadd_remote_url="cadd-v1.7-grch38",
            cache_path=tmp_path / "test_cadd_cache.db",
            cache_ttl_days=30,
        )

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_lookup_batch_parses_cadd_records(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = self._make_config(tmp_path)

        # Mock tabix returns CADD-format records
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(
            [
                "22\t100\tA\tT\t3.14\t23.5",
                "22\t100\tA\tG\t2.10\t15.0",
                "22\t100\tA\tC\t1.50\t10.0",
            ]
        )
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)
        variants = [("chr22", 100, "A", "T")]
        results = backend.lookup_batch(variants)

        assert results == {("chr22", 100, "A", "T"): 23.5}
        backend.close()

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_lookup_batch_strips_chr_prefix(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter([])
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)
        backend.lookup_batch([("chr22", 100, "A", "T")])

        # Should query with bare "22", not "chr22"
        mock_tabix.fetch.assert_called_once_with("22", 99, 100)
        backend.close()

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_cache_hit_skips_network(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(["22\t100\tA\tT\t3.14\t23.5"])
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)

        # First call: network fetch
        results1 = backend.lookup_batch([("chr22", 100, "A", "T")])
        assert results1 == {("chr22", 100, "A", "T"): 23.5}
        assert backend.network_fetches == 1

        # Second call: cache hit
        mock_tabix.fetch.return_value = iter([])
        results2 = backend.lookup_batch([("chr22", 100, "A", "T")])
        assert results2 == {("chr22", 100, "A", "T"): 23.5}
        assert backend.cache_hits == 1
        backend.close()

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_network_failure_returns_empty_gracefully(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.side_effect = OSError("Connection refused")
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)
        results = backend.lookup_batch([("chr22", 100, "A", "T")])

        # No crash, just empty results
        assert results == {}
        backend.close()

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_circuit_breaker_stops_queries(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.side_effect = OSError("timeout")
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)

        # Trip the circuit breaker (5 failures)
        for _ in range(5):
            backend.lookup_batch([("chr22", i * 20000, "A", "T") for i in range(1)])

        # Breaker open — no more fetch calls
        call_count_before = mock_tabix.fetch.call_count
        backend.lookup_batch([("chr22", 999999, "G", "C")])
        assert mock_tabix.fetch.call_count == call_count_before
        backend.close()

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_batch_window_groups_nearby_variants(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.cadd import RemoteTabixCADD

        config = RemoteTabixConfig(
            cadd_remote_url="cadd-v1.7-grch38",
            cache_path=tmp_path / "batch_test.db",
            batch_window_bp=10_000,
        )
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(
            [
                "22\t100\tA\tT\t3.14\t23.5",
                "22\t200\tG\tC\t2.50\t18.0",
            ]
        )
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixCADD(config)
        # Two variants within 10kb should produce one fetch call
        variants = [("chr22", 100, "A", "T"), ("chr22", 200, "G", "C")]
        backend.lookup_batch(variants)

        assert mock_tabix.fetch.call_count == 1
        backend.close()


# ============================================================
# RemoteTabixGnomAD tests (mocked pysam)
# ============================================================


class TestRemoteTabixGnomAD:
    """gnomAD backend with mocked pysam.TabixFile."""

    def _make_config(self, tmp_path: Path) -> RemoteTabixConfig:
        return RemoteTabixConfig(
            gnomad_remote_url="https://example.com/{chrom}.vcf.bgz",
            cache_path=tmp_path / "test_gnomad_cache.db",
            cache_ttl_days=30,
            # Deferred passes still run; the delay before each is dropped.
            deferred_retry_delay=0,
        )

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_stalled_index_open_degrades_without_hanging(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = RemoteTabixConfig(
            gnomad_remote_url="https://example.com/{chrom}.vcf.bgz",
            cache_path=tmp_path / "stalled_open_cache.db",
            cache_ttl_days=30,
            connect_timeout=0.2,
            max_retries=0,
            deferred_retry_passes=0,
        )

        def _never_returns(_url: str) -> object:
            time.sleep(30)
            raise AssertionError("open should have timed out")

        mock_tabix_cls.side_effect = _never_returns

        backend = RemoteTabixGnomAD(config)
        start = time.monotonic()
        results = backend.lookup_batch([("chr22", 100, "A", "T")])
        elapsed = time.monotonic() - start
        backend.close()

        assert results == [None]
        assert elapsed < 5.0

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_stalled_query_fetch_degrades_without_hanging(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = RemoteTabixConfig(
            gnomad_remote_url="https://example.com/{chrom}.vcf.bgz",
            cache_path=tmp_path / "stalled_fetch_cache.db",
            cache_ttl_days=30,
            connect_timeout=10.0,
            read_timeout=0.2,
            max_retries=0,
            deferred_retry_passes=0,
        )

        mock_tabix = MagicMock()

        def _slow_fetch(*_args: object, **_kwargs: object) -> object:
            time.sleep(0.8)
            return iter([])

        mock_tabix.fetch.side_effect = _slow_fetch
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        start = time.monotonic()
        results = backend.lookup_batch([("chr22", 100, "A", "T")])
        elapsed = time.monotonic() - start

        assert results == [None]
        assert elapsed < 0.6
        assert "chr22" not in backend._tabix_handles

        time.sleep(1.5)
        assert mock_tabix.close.call_count == 1
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_lookup_batch_parses_gnomad_vcf(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        # gnomAD VCF record: CHROM POS ID REF ALT QUAL FILTER INFO
        mock_tabix.fetch.return_value = iter(
            [
                "chr22\t100\t.\tA\tT\t.\tPASS\tAF=0.0015;AN=100000",
            ]
        )
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        results = backend.lookup_batch([("chr22", 100, "A", "T")])

        assert results == [0.0015]
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_handles_multiallelic_vcf(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        # Multi-allelic: A>T,G with two AF values
        mock_tabix.fetch.return_value = iter(
            [
                "chr22\t100\t.\tA\tT,G\t.\tPASS\tAF=0.0015,0.05;AN=100000",
            ]
        )
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        results = backend.lookup_batch([("chr22", 100, "A", "G")])

        assert results == [0.05]
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_variant_not_found_returns_none(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter([])
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        results = backend.lookup_batch([("chr22", 100, "A", "T")])

        assert results == [None]
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_cache_hit_skips_network(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(
            ["chr22\t100\t.\tA\tT\t.\tPASS\tAF=0.0015;AN=100000"]
        )
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)

        # First call: network
        results1 = backend.lookup_batch([("chr22", 100, "A", "T")])
        assert results1 == [0.0015]
        assert backend.network_fetches == 1

        # Second call: cache hit
        mock_tabix.fetch.return_value = iter([])
        results2 = backend.lookup_batch([("chr22", 100, "A", "T")])
        assert results2 == [0.0015]
        assert backend.cache_hits == 1
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_network_failure_returns_none_gracefully(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.side_effect = OSError("Connection refused")
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        results = backend.lookup_batch([("chr22", 100, "A", "T")])

        assert results == [None]
        backend.close()

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_per_chromosome_url_formatting(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = self._make_config(tmp_path)
        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter([])
        mock_tabix_cls.return_value = mock_tabix

        backend = RemoteTabixGnomAD(config)
        backend.lookup_batch([("chr22", 100, "A", "T")])

        # Should open with {chrom} replaced
        mock_tabix_cls.assert_called_with("https://example.com/chr22.vcf.bgz")
        backend.close()


# ============================================================
# CLI integration tests
# ============================================================


class TestCLIRemoteFlags:
    """CLI flag parsing for remote tabix arguments."""

    def test_build_remote_config_returns_none_when_no_flags(self) -> None:
        from vartriage.cli import _build_remote_config

        args = MagicMock()
        args.cadd_remote = None
        args.gnomad_remote = None
        args.remote_cache_ttl = 30
        args.cadd_scores = None
        args.gnomad = None

        assert _build_remote_config(args) is None

    def test_build_remote_config_with_cadd_preset(self) -> None:
        from vartriage.cli import _build_remote_config

        args = MagicMock()
        args.cadd_remote = "cadd-v1.7-grch38"
        args.gnomad_remote = None
        args.remote_cache_ttl = 60
        args.cadd_scores = None
        args.gnomad = None

        config = _build_remote_config(args)
        assert config is not None
        assert config.cadd_remote_url == "cadd-v1.7-grch38"
        assert config.cache_ttl_days == 60

    def test_local_cadd_overrides_remote(self) -> None:
        from vartriage.cli import _build_remote_config

        args = MagicMock()
        args.cadd_remote = "cadd-v1.7-grch38"
        args.gnomad_remote = "gnomad-exomes-v4-grch38"
        args.remote_cache_ttl = 30
        args.cadd_scores = Path("/some/local.tsv")  # local wins
        args.gnomad = None

        config = _build_remote_config(args)
        assert config is not None
        assert config.cadd_remote_url is None  # overridden by local
        assert config.gnomad_remote_url == "gnomad-exomes-v4-grch38"

    def test_local_gnomad_overrides_remote(self) -> None:
        from vartriage.cli import _build_remote_config

        args = MagicMock()
        args.cadd_remote = "cadd-v1.7-grch38"
        args.gnomad_remote = "gnomad-exomes-v4-grch38"
        args.remote_cache_ttl = 30
        args.cadd_scores = None
        args.gnomad = Path("/some/gnomad.vcf.bgz")  # local wins

        config = _build_remote_config(args)
        assert config is not None
        assert config.cadd_remote_url == "cadd-v1.7-grch38"
        assert config.gnomad_remote_url is None  # overridden by local

    def test_both_local_override_returns_none(self) -> None:
        from vartriage.cli import _build_remote_config

        args = MagicMock()
        args.cadd_remote = "cadd-v1.7-grch38"
        args.gnomad_remote = "gnomad-exomes-v4-grch38"
        args.remote_cache_ttl = 30
        args.cadd_scores = Path("/some/local.tsv")
        args.gnomad = Path("/some/gnomad.vcf.bgz")

        config = _build_remote_config(args)
        assert config is None  # both overridden, no remote needed


# ============================================================
# Integration: PrioritizationEngine remote CADD wiring
# ============================================================


class TestPrioritizationEngineRemoteCADD:
    """Verify that PrioritizationEngine uses RemoteTabixCADD when
    no local CADD file is configured."""

    @patch("vartriage.remote.cadd.pysam.TabixFile")
    def test_remote_cadd_used_when_no_local_scores(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.models.config import PrioritizationConfig
        from vartriage.models.variant import (
            AnnotatedVariant,
            FunctionalConsequence,
            Variant,
        )
        from vartriage.prioritization.engine import PrioritizationEngine
        from vartriage.remote.config import RemoteTabixConfig

        remote_config = RemoteTabixConfig(
            cadd_remote_url="cadd-v1.7-grch38",
            cache_path=tmp_path / "test_int_cadd.db",
            cache_ttl_days=30,
        )
        pri_config = PrioritizationConfig(cadd_scores_path=None)

        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(["22\t100\tA\tT\t3.14\t23.5"])
        mock_tabix_cls.return_value = mock_tabix

        engine = PrioritizationEngine(config=pri_config, remote_config=remote_config)

        # remote_cadd should be instantiated
        assert engine._remote_cadd is not None
        assert engine._cadd_scores == {}

        # Build a minimal annotated variant
        variant = Variant(
            chrom="chr22",
            pos=100,
            id=None,
            ref="A",
            alt="T",
            qual=30.0,
            filter_status="PASS",
        )
        annotated = AnnotatedVariant(
            variant=variant,
            consequence=FunctionalConsequence.MISSENSE,
            allele_frequency=0.001,
        )

        # Run scoring — should use remote CADD
        scored = list(engine.prioritize(iter([annotated])))
        assert len(scored) == 1
        # The variant should have a CADD score from remote
        assert scored[0].cadd_phred == 23.5
        engine._remote_cadd.close()

    def test_falls_back_to_none_when_no_local_and_no_remote(self) -> None:
        from vartriage.models.config import PrioritizationConfig
        from vartriage.models.variant import (
            AnnotatedVariant,
            FunctionalConsequence,
            Variant,
        )
        from vartriage.prioritization.engine import PrioritizationEngine

        pri_config = PrioritizationConfig(cadd_scores_path=None)
        engine = PrioritizationEngine(config=pri_config, remote_config=None)

        assert engine._remote_cadd is None
        assert engine._cadd_scores == {}

        variant = Variant(
            chrom="chr22",
            pos=100,
            id=None,
            ref="A",
            alt="T",
            qual=30.0,
            filter_status="PASS",
        )
        annotated = AnnotatedVariant(
            variant=variant,
            consequence=FunctionalConsequence.MISSENSE,
            allele_frequency=0.001,
        )

        scored = list(engine.prioritize(iter([annotated])))
        assert len(scored) == 1
        # No CADD source available — score should be None
        assert scored[0].cadd_phred is None


# ============================================================
# Integration: AnnotationEngine remote gnomAD injection
# ============================================================


class TestAnnotationEngineRemoteGnomAD:
    """Verify that AnnotationEngine accepts an injected remote gnomAD
    backend and uses it for frequency lookups."""

    @patch("vartriage.remote.gnomad.pysam.TabixFile")
    def test_remote_gnomad_injected_and_used(
        self, mock_tabix_cls: MagicMock, tmp_path: Path
    ) -> None:
        from vartriage.annotation.engine import AnnotationEngine
        from vartriage.models.config import AnnotationConfig
        from vartriage.models.variant import Variant
        from vartriage.remote.config import RemoteTabixConfig
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        # Create a minimal gene annotation file for the engine
        gtf_path = tmp_path / "genes.gtf"
        gtf_path.write_text(
            "chr22\tENSEMBL\tgene\t1\t1000000\t.\t+\t.\t"
            'gene_id "GENE1"; gene_name "BRCA1";\n'
        )

        # Annotation config with no local gnomAD
        ann_config = AnnotationConfig(
            gene_annotation_path=gtf_path,
            gnomad_path=None,
        )

        remote_config = RemoteTabixConfig(
            gnomad_remote_url="https://example.com/{chrom}.vcf.bgz",
            cache_path=tmp_path / "test_int_gnomad.db",
            cache_ttl_days=30,
        )

        mock_tabix = MagicMock()
        mock_tabix.fetch.return_value = iter(
            ["chr22\t100\t.\tA\tT\t.\tPASS\tAF=0.005;AN=100000"]
        )
        mock_tabix_cls.return_value = mock_tabix

        engine = AnnotationEngine(ann_config)
        # No frequency DB initially
        assert not engine.has_frequency_db

        # Inject remote gnomAD
        remote_gnomad = RemoteTabixGnomAD(remote_config)
        engine.set_frequency_db(remote_gnomad)
        assert engine.has_frequency_db

        # Annotate a variant
        variant = Variant(
            chrom="chr22",
            pos=100,
            id=None,
            ref="A",
            alt="T",
            qual=30.0,
            filter_status="PASS",
        )
        annotated = list(engine.annotate(iter([variant])))
        assert len(annotated) == 1
        # Frequency should come from remote gnomAD
        assert annotated[0].allele_frequency == 0.005
        remote_gnomad.close()


# ============================================================
# Per-population AF parsing
# ============================================================


class TestPerPopulationParsing:
    """Parse AF plus AF_<pop> subfields from gnomAD VCF records."""

    def test_population_constant_has_seven_groups(self) -> None:
        from vartriage.remote.gnomad import GNOMAD_POPULATIONS

        assert GNOMAD_POPULATIONS == (
            "afr",
            "amr",
            "asj",
            "eas",
            "fin",
            "nfe",
            "sas",
        )

    def test_single_allele_returns_global_and_population_af(self) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        line = "\t".join(
            [
                "chr1",
                "100",
                ".",
                "A",
                "G",
                ".",
                "PASS",
                "AF=0.01;AF_afr=0.08;AF_nfe=0.001;AF_eas=0.0",
            ]
        )
        parsed = RemoteTabixGnomAD._parse_gnomad_record_populations(line)
        assert parsed is not None
        assert len(parsed) == 1
        pos, ref, alt, af_map = parsed[0]
        assert (pos, ref, alt) == (100, "A", "G")
        assert af_map["AF"] == 0.01
        assert af_map["AF_afr"] == 0.08
        assert af_map["AF_nfe"] == 0.001
        assert af_map["AF_eas"] == 0.0

    def test_multiallelic_indexes_population_af_by_alt(self) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        line = "\t".join(
            [
                "chr1",
                "200",
                ".",
                "A",
                "G,T",
                ".",
                "PASS",
                "AF=0.01,0.02;AF_afr=0.08,0.16;AF_nfe=0.001,0.002",
            ]
        )
        parsed = RemoteTabixGnomAD._parse_gnomad_record_populations(line)
        assert parsed is not None
        assert len(parsed) == 2
        assert parsed[0][3]["AF"] == 0.01 and parsed[0][3]["AF_afr"] == 0.08
        assert parsed[1][3]["AF"] == 0.02 and parsed[1][3]["AF_afr"] == 0.16
        assert parsed[1][2] == "T"

    def test_missing_population_subfield_is_omitted_not_zeroed(self) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        line = "\t".join(
            [
                "chr1",
                "300",
                ".",
                "C",
                "T",
                ".",
                "PASS",
                "AF=0.05;AF_afr=.",
            ]
        )
        parsed = RemoteTabixGnomAD._parse_gnomad_record_populations(line)
        assert parsed is not None
        af_map = parsed[0][3]
        assert af_map["AF"] == 0.05
        assert "AF_afr" not in af_map  # "." omitted, not read as 0.0
        assert "AF_sas" not in af_map  # absent subfield omitted

    def test_record_without_global_af_returns_none(self) -> None:
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        line = "\t".join(
            [
                "chr1",
                "400",
                ".",
                "C",
                "T",
                ".",
                "PASS",
                "AC=3;AF_afr=0.02",
            ]
        )
        assert RemoteTabixGnomAD._parse_gnomad_record_populations(line) is None


class TestPopulationLookupBatch:
    """lookup_batch_populations positional-result behavior."""

    def _make_backend(self, tmp_path: Path) -> object:
        from vartriage.remote.cache import RemoteScoreCache
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = RemoteTabixConfig(
            gnomad_remote_url="gnomad-genomes-v4-grch38", deferred_retry_delay=0
        )
        backend = object.__new__(RemoteTabixGnomAD)
        backend._config = config
        backend._genomes_url_template = None
        backend._genomes_tabix_handles = {}
        backend._breaker = CircuitBreaker()
        backend._network_fetches = 0
        backend._frequency_lookup_failures = 0
        backend._population_lookup_failures = 0
        backend._opened_chroms = set()
        backend._unavailable_chroms = set()
        backend._source_id = "gnomad-genomes-v4-grch38"
        backend._cache = RemoteScoreCache(
            db_path=tmp_path / "pop_cache.db", ttl_days=-1
        )
        return backend

    def test_duplicate_variant_gets_result_at_every_index(self, tmp_path: Path) -> None:
        backend = self._make_backend(tmp_path)
        variant = ("chr1", 100, "A", "G")
        af_map = {"AF": 0.01, "AF_afr": 0.08}

        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(True, {variant: af_map}),
        ):
            results = backend.lookup_batch_populations([variant, variant])

        assert results == [af_map, af_map]

    def test_empty_batch_returns_empty(self, tmp_path: Path) -> None:
        backend = self._make_backend(tmp_path)
        assert backend.lookup_batch_populations([]) == []

    def test_missing_variant_stays_none(self, tmp_path: Path) -> None:
        backend = self._make_backend(tmp_path)
        found = ("chr1", 100, "A", "G")
        missing = ("chr1", 200, "C", "T")
        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(True, {found: {"AF": 0.02}}),
        ):
            results = backend.lookup_batch_populations([found, missing])
        assert results[0] == {"AF": 0.02}
        assert results[1] is None

    def test_second_lookup_is_cache_hit_without_remote_query(
        self, tmp_path: Path
    ) -> None:
        backend = self._make_backend(tmp_path)
        found = ("chr1", 100, "A", "G")
        missing = ("chr1", 200, "C", "T")

        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(True, {found: {"AF": 0.02, "AF_afr": 0.05}}),
        ) as mocked:
            first = backend.lookup_batch_populations([found, missing])
            assert mocked.call_count >= 1

        # Second pass must be served entirely from the population cache,
        # including the confirmed-absent variant, with no remote query.
        with patch.object(
            type(backend),
            "_query_range_populations",
            side_effect=AssertionError("must not query remote on a cache hit"),
        ):
            second = backend.lookup_batch_populations([found, missing])

        assert second == first
        assert second[0] == {"AF": 0.02, "AF_afr": 0.05}
        assert second[1] is None


# ============================================================
# Regression: transient failure must not poison population cache
# ============================================================


class TestPopulationCacheTransientFailure:
    """A failed range query must not cache variants as confirmed-absent.

    When _fetch_records exhausts its retries, _query_range_populations returns
    (False, {}).  The batch loop must skip the cache-write for that group so the
    variants are re-queried on the next run rather than permanently recorded as
    absent under clinical pinning (cache_ttl_days=-1).
    """

    @staticmethod
    def _make_backend(tmp_path: Path) -> object:
        from vartriage.remote.cache import RemoteScoreCache
        from vartriage.remote.gnomad import RemoteTabixGnomAD

        config = RemoteTabixConfig(
            gnomad_remote_url="gnomad-genomes-v4-grch38", deferred_retry_delay=0
        )
        backend = object.__new__(RemoteTabixGnomAD)
        backend._config = config
        backend._genomes_url_template = None
        backend._genomes_tabix_handles = {}
        backend._breaker = CircuitBreaker()
        backend._network_fetches = 0
        backend._frequency_lookup_failures = 0
        backend._population_lookup_failures = 0
        backend._opened_chroms = set()
        backend._unavailable_chroms = set()
        backend._source_id = "gnomad-genomes-v4-grch38"
        backend._cache = RemoteScoreCache(
            db_path=tmp_path / "pop_cache.db", ttl_days=-1
        )
        return backend

    def test_failed_fetch_does_not_cache_variants(self, tmp_path: Path) -> None:
        backend = self._make_backend(tmp_path)
        variant = ("chr1", 100, "A", "G")

        # First lookup: remote query fails (exhausted retries).
        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(False, {}),
        ):
            first = backend.lookup_batch_populations([variant])
        assert first == [None], "failed fetch must not populate results"

        # Second lookup: remote succeeds with real data. If the failed fetch
        # had been cached as confirmed-absent, this would be a cache hit
        # returning None rather than querying remote again.
        af_map = {"AF": 0.03, "AF_eas": 0.12}
        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(True, {variant: af_map}),
        ) as mocked:
            second = backend.lookup_batch_populations([variant])
            assert mocked.call_count >= 1, "must re-query remote after a prior failure"
        assert second == [af_map]

    def test_successful_fetch_caches_confirmed_absence(self, tmp_path: Path) -> None:
        """A successful query that found nothing IS cached (confirmed absent)."""
        backend = self._make_backend(tmp_path)
        variant = ("chr1", 100, "A", "G")

        with patch.object(
            type(backend),
            "_query_range_populations",
            return_value=(True, {}),
        ):
            first = backend.lookup_batch_populations([variant])
        assert first == [None]

        # Second lookup must be a cache hit: the confirmed absence was stored.
        with patch.object(
            type(backend),
            "_query_range_populations",
            side_effect=AssertionError("must not re-query a confirmed absence"),
        ):
            second = backend.lookup_batch_populations([variant])
        assert second == [None]


# ============================================================
# Regression: stalled TabixFile open cleans up late-arriving handle
# ============================================================


class TestStalledOpenHandleCleanup:
    """A timed-out TabixFile open must close any late-arriving handle.

    When the connect timeout fires, a done-callback is attached so that if
    the htslib open eventually completes, the handle is closed rather than
    leaked for the process lifetime.
    """

    def test_late_arriving_handle_is_closed(self) -> None:
        import concurrent.futures

        from vartriage.remote.gnomad import _close_late_tabix_handle

        handle = MagicMock()
        future: concurrent.futures.Future[MagicMock] = concurrent.futures.Future()
        future.set_result(handle)

        _close_late_tabix_handle(future)
        handle.close.assert_called_once()

    def test_failed_open_does_not_crash_callback(self) -> None:
        import concurrent.futures

        from vartriage.remote.gnomad import _close_late_tabix_handle

        future: concurrent.futures.Future[MagicMock] = concurrent.futures.Future()
        future.set_exception(OSError("connection refused"))

        # Must not raise — the callback just swallows the error.
        _close_late_tabix_handle(future)

    def test_cancelled_future_does_not_crash_callback(self) -> None:
        import concurrent.futures

        from vartriage.remote.gnomad import _close_late_tabix_handle

        future: concurrent.futures.Future[MagicMock] = concurrent.futures.Future()
        future.cancel()

        _close_late_tabix_handle(future)
