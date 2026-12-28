"""Download and prepare the pinned reference files for the benchmark.

Every source in ``validation/benchmark_lock.json`` has a URL, a byte size and a
SHA-256. A download is accepted only when both match, so a connection that
closes early cannot leave a truncated file behind. Interrupted transfers resume
from the bytes already on disk.

Usage:
    python scripts/fetch_benchmark_references.py --references-dir data/references
    python scripts/fetch_benchmark_references.py --references-dir data/references \
        --only gencode_gtf revel

Requires about 11 GB of free disk space and takes roughly an hour on a slow link.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import http.client
import json
import shutil
import sys
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LOCK = PROJECT_ROOT / "validation" / "benchmark_lock.json"

CHUNK_BYTES = 8 * 1024 * 1024
CONNECT_TIMEOUT_SECONDS = 30
FASTA_SUFFIXES = {".fa", ".fasta"}
MAX_ATTEMPTS = 40
RETRY_PAUSE_SECONDS = 5


def sha256_file(path: Path) -> str:
    """Return the SHA-256 hex digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def download_with_resume(url: str, destination: Path, expected_size: int) -> None:
    """Fetch ``url`` into ``destination`` until it has exactly ``expected_size`` bytes.

    The server can close the connection early without an error, so the size on
    disk is the only reliable sign that the transfer finished.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, MAX_ATTEMPTS + 1):
        have = destination.stat().st_size if destination.exists() else 0
        if have == expected_size:
            return
        if have > expected_size:
            destination.unlink()
            have = 0
        request = urllib.request.Request(url)  # noqa: S310
        if have:
            request.add_header("Range", f"bytes={have}-")
        try:
            with urllib.request.urlopen(
                request, timeout=CONNECT_TIMEOUT_SECONDS
            ) as response:  # noqa: S310
                resumed = response.status == 206
                mode = "ab" if resumed else "wb"
                with destination.open(mode) as out:
                    while chunk := response.read(CHUNK_BYTES):
                        out.write(chunk)
        except (
            urllib.error.URLError,
            http.client.HTTPException,
            TimeoutError,
            ConnectionError,
        ) as error:
            print(f"  attempt {attempt}: {error}; retrying", file=sys.stderr)
        current = destination.stat().st_size if destination.exists() else 0
        print(f"  attempt {attempt}: {current}/{expected_size} bytes")
        if current == expected_size:
            return
        time.sleep(RETRY_PAUSE_SECONDS)
    raise RuntimeError(
        f"could not complete download of {url} after {MAX_ATTEMPTS} attempts"
    )


def verify_hash(path: Path, expected: str, label: str) -> None:
    """Raise when the file hash differs from the locked value."""
    actual = sha256_file(path)
    if actual != expected:
        raise RuntimeError(f"{label}: sha256 {actual} does not match locked {expected}")


def gunzip(source: Path, destination: Path) -> None:
    """Decompress a gzip file."""
    with gzip.open(source, "rb") as src, destination.open("wb") as dst:
        shutil.copyfileobj(src, dst, CHUNK_BYTES)


def derive_revel(archive: Path, member: str, destination: Path) -> None:
    """Convert the REVEL CSV inside the Zenodo archive with the bundle transformer."""
    from vartriage.bundle.transformer import CsvToTsvTransformer

    csv_path = destination.with_suffix(".source.csv")
    with (
        zipfile.ZipFile(archive) as bundle,
        bundle.open(member) as src,
        csv_path.open("wb") as dst,
    ):
        shutil.copyfileobj(src, dst, CHUNK_BYTES)
    try:
        CsvToTsvTransformer().transform(csv_path, destination, "grch38")
    finally:
        csv_path.unlink(missing_ok=True)


def ensure_fasta_index(path: Path) -> None:
    """Create the .fai index next to a FASTA file when it is missing.

    The pipeline opens the FASTA through pysam, which needs the index.
    """
    if path.suffix not in FASTA_SUFFIXES:
        return
    if path.with_name(path.name + ".fai").exists():
        return
    import pysam

    pysam.faidx(str(path))


def prepare_reference(
    name: str, entry: dict[str, Any], references_dir: Path, keep: bool
) -> None:
    """Download, verify and derive one locked reference file."""
    target = references_dir / entry["file"]
    if target.is_file() and sha256_file(target) == entry["sha256"]:
        ensure_fasta_index(target)
        print(f"{name}: already present and verified")
        return

    source = entry["source"]
    download_path = references_dir / source["download_name"]
    print(f"{name}: downloading {source['url']}")
    download_with_resume(source["url"], download_path, source["size_bytes"])
    verify_hash(download_path, source["sha256"], f"{name} download")

    print(f"{name}: preparing {target.name} ({source['derive']})")
    if source["derive"] == "gunzip":
        gunzip(download_path, target)
    elif source["derive"] == "revel_zip_to_tsv":
        derive_revel(download_path, source["archive_member"], target)
    else:
        raise ValueError(f"{name}: unknown derive step {source['derive']!r}")
    verify_hash(target, entry["sha256"], f"{name} prepared file")
    ensure_fasta_index(target)
    if not keep:
        download_path.unlink(missing_ok=True)
    print(f"{name}: ok")


def main(argv: list[str] | None = None) -> int:
    """Entry point."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--references-dir", type=Path, required=True)
    parser.add_argument("--lock", type=Path, default=DEFAULT_LOCK)
    parser.add_argument(
        "--only", nargs="*", default=None, help="Reference names to fetch."
    )
    parser.add_argument("--keep-downloads", action="store_true")
    args = parser.parse_args(argv)

    with args.lock.open(encoding="utf-8") as handle:
        lock = json.load(handle)
    references: dict[str, dict[str, Any]] = lock["references"]
    names = args.only if args.only else list(references)
    unknown = [name for name in names if name not in references]
    if unknown:
        print(f"error: unknown reference(s): {', '.join(unknown)}", file=sys.stderr)
        return 1

    args.references_dir.mkdir(parents=True, exist_ok=True)
    try:
        for name in names:
            prepare_reference(
                name, references[name], args.references_dir, args.keep_downloads
            )
    except (RuntimeError, ValueError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
