"""The bundle registry pins the benchmark reference archives by checksum."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import vartriage.bundle

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REGISTRY_PATH = Path(vartriage.bundle.__file__).parent / "registry.json"
LOCK_PATH = PROJECT_ROOT / "validation" / "benchmark_lock.json"

# Registry bundle name -> benchmark lock reference name.
PINNED_BUNDLES = {"revel": "revel", "gencode": "gencode_gtf"}


def _registry_entries() -> dict[str, dict]:
    registry = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
    return registry.get("bundles", registry)


@pytest.mark.parametrize("bundle_name", sorted(PINNED_BUNDLES))
def test_registry_checksum_matches_the_benchmark_lock(bundle_name: str) -> None:
    entry = _registry_entries()[bundle_name]
    lock = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    source = lock["references"][PINNED_BUNDLES[bundle_name]]["source"]

    assert entry["checksum_sha256"] == f"sha256:{source['sha256']}", (
        f"{bundle_name}: registry checksum differs from the benchmark lock"
    )
    assert entry["expected_size_bytes"] == source["size_bytes"], (
        f"{bundle_name}: registry size differs from the benchmark lock"
    )
