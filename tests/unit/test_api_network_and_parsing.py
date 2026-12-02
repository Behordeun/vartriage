"""Network-failure, Retry-After and CADD response-parsing paths of the API clients.

All HTTP traffic goes through httpx.MockTransport; nothing touches the network.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

httpx = pytest.importorskip("httpx")

from vartriage.api._base import APIClientError, BaseAPIClient
from vartriage.api._cache import ResponseCache
from vartriage.api._circuit_breaker import CircuitBreaker
from vartriage.api._rate_limiter import RateLimiter
from vartriage.api.cadd_client import CADDClient


def _deps(tmp_path: Path) -> tuple[RateLimiter, CircuitBreaker, ResponseCache]:
    return (
        RateLimiter(tokens_per_second=1000.0, burst=100, service_name="t"),
        CircuitBreaker(failure_threshold=5, recovery_timeout=60.0, service_name="t"),
        ResponseCache(db_path=tmp_path / "c.db", default_ttl_days=1),
    )


def _base(tmp_path: Path, handler: object, retries: int = 3) -> BaseAPIClient:
    rl, cb, cache = _deps(tmp_path)
    client = BaseAPIClient(
        base_url="https://test.example.com",
        rate_limiter=rl,
        cache=cache,
        circuit_breaker=cb,
        service_name="test",
        max_retries=retries,
    )
    client._client = httpx.Client(
        base_url="https://test.example.com",
        transport=httpx.MockTransport(handler),
        timeout=httpx.Timeout(5.0),
    )
    return client


@pytest.fixture(autouse=True)
def _no_sleep() -> Iterator[MagicMock]:
    with patch("vartriage.api._base.time.sleep") as slept:
        yield slept


class TestNetworkErrors:
    @pytest.mark.parametrize(
        "exc", [httpx.ConnectError("refused"), httpx.ReadTimeout("slow")]
    )
    def test_transient_network_error_is_retried(
        self, tmp_path: Path, exc: Exception
    ) -> None:
        calls = [0]

        def handler(request: httpx.Request) -> httpx.Response:
            calls[0] += 1
            if calls[0] == 1:
                raise exc
            return httpx.Response(200, json={"ok": True})

        client = _base(tmp_path, handler)
        assert client.request("GET", "/x").json() == {"ok": True}
        assert calls[0] == 2

    def test_persistent_timeout_raises_after_all_attempts(self, tmp_path: Path) -> None:
        calls = [0]

        def handler(request: httpx.Request) -> httpx.Response:
            calls[0] += 1
            raise httpx.ReadTimeout("slow")

        client = _base(tmp_path, handler, retries=3)
        with pytest.raises(APIClientError, match="All 3 attempts failed"):
            client.request("GET", "/x")
        assert calls[0] == 3


class TestRetryAfter:
    @pytest.mark.parametrize("header", ["soon", "500"])
    def test_unusable_retry_after_falls_back_to_backoff(
        self, tmp_path: Path, header: str, _no_sleep: MagicMock
    ) -> None:
        calls = [0]

        def handler(request: httpx.Request) -> httpx.Response:
            calls[0] += 1
            if calls[0] == 1:
                return httpx.Response(429, headers={"Retry-After": header})
            return httpx.Response(200, json={})

        client = _base(tmp_path, handler)
        assert client.request("GET", "/x").status_code == 200
        assert calls[0] == 2
        _no_sleep.assert_called_once_with(1)


def _cadd(tmp_path: Path) -> CADDClient:
    rl, cb, cache = _deps(tmp_path)
    return CADDClient(rate_limiter=rl, cache=cache, circuit_breaker=cb, max_retries=2)


class _Resp:
    def __init__(self, data: object = None, raises: Exception | None = None) -> None:
        self._data, self._raises = data, raises

    def json(self) -> object:
        if self._raises:
            raise self._raises
        return self._data


HEADER = ["Chrom", "Pos", "Ref", "Alt", "RawScore", "PHRED"]


class TestCaddParseResponse:
    def test_matching_row(self, tmp_path: Path) -> None:
        data = [
            HEADER,
            ["1", "5", "A", "C", "0.1", "9.5"],
            ["1", "5", "A", "G", "1", "25.1"],
        ]
        assert _cadd(tmp_path)._parse_response(_Resp(data), "A", "G") == 25.1

    def test_no_matching_row(self, tmp_path: Path) -> None:
        data = [HEADER, ["1", "5", "A", "C", "0.1", "9.5"]]
        assert _cadd(tmp_path)._parse_response(_Resp(data), "A", "T") is None

    @pytest.mark.parametrize(
        "resp",
        [
            _Resp(raises=ValueError("bad json")),
            _Resp({"not": "a list"}),
            _Resp([HEADER]),
            _Resp(["header-not-a-list", ["1"]]),
        ],
    )
    def test_malformed_payload(self, tmp_path: Path, resp: _Resp) -> None:
        assert _cadd(tmp_path)._parse_response(resp, "A", "G") is None

    def test_unrenamed_long_header_uses_positional_fallback(
        self, tmp_path: Path
    ) -> None:
        data = [["c", "p", "r", "a", "x", "y"], ["1", "5", "A", "G", "0", "31.0"]]
        assert _cadd(tmp_path)._parse_response(_Resp(data), "A", "G") == 31.0

    def test_short_unnamed_header_is_rejected(self, tmp_path: Path) -> None:
        data = [["a", "b", "c"], ["1", "5", "A"]]
        assert _cadd(tmp_path)._parse_response(_Resp(data), "A", "G") is None

    def test_short_rows_and_non_numeric_phred_are_skipped(self, tmp_path: Path) -> None:
        data = [
            HEADER,
            ["1", "5"],
            ["1", "5", "A", "G", "0", "n/a"],
            ["1", "5", "A", "G", "0", "12.0"],
        ]
        assert _cadd(tmp_path)._parse_response(_Resp(data), "A", "G") == 12.0
