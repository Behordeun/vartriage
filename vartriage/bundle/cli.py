"""CLI handlers for the 'vartriage bundle' subcommand group.

Implements: download, list, verify, status, update-registry.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from vartriage.bundle._checksums import compute_sha256
from vartriage.bundle._disk import format_bytes
from vartriage.bundle.config import BundleConfig
from vartriage.bundle.downloader import (
    BatchDownloadResult,
    BundleDownloader,
    DownloadError,
    DownloadRequest,
    download_many,
)
from vartriage.bundle.manifest import BundleManifest
from vartriage.bundle.registry import BundleEntry, BundleRegistry
from vartriage.bundle.storage import BundleStorage
from vartriage.bundle.transformer import get_transformer


def add_bundle_subcommands(subparsers: Any) -> None:
    """Add bundle subcommands to an argparse subparsers group.

    This is called from the main CLI module during parser setup.
    """
    dl = subparsers.add_parser("download", help="Download a reference bundle")
    dl.add_argument("--bundle", default=None, help="Bundle name to download")
    dl.add_argument(
        "--all",
        action="store_true",
        dest="download_all",
        help="Download all bundles for the build",
    )
    dl.add_argument("--build", default=None, help="Genome build (default: from config)")
    dl.add_argument("--dest", default=None, help="Custom storage directory")
    dl.add_argument("--no-transform", action="store_true", help="Skip transformation")
    dl.add_argument("--no-progress", action="store_true", help="Suppress progress bar")

    dl.add_argument(
        "--strict-checksums",
        action="store_true",
        help="Enforce checksum validation; fail if bundle checksum is unregistered",
    )

    ls = subparsers.add_parser("list", help="List available and installed bundles")
    ls.add_argument("--build", default=None, help="Filter by genome build")
    ls.add_argument(
        "--json", action="store_true", dest="json_output", help="JSON output"
    )

    vf = subparsers.add_parser("verify", help="Verify installed bundle checksums")
    vf.add_argument("--bundle", default=None, help="Specific bundle to verify")
    vf.add_argument("--build", default=None, help="Genome build")
    vf.add_argument(
        "--strict",
        action="store_true",
        help="Enforce that manifests contain valid raw and transformed checksums",
    )

    subparsers.add_parser("status", help="Show installed bundles and disk usage")
    subparsers.add_parser("update-registry", help="Fetch latest bundle registry")


def run_bundle_command(args: argparse.Namespace) -> int:
    """Dispatch to the appropriate bundle subcommand handler.

    Returns
    -------
    int
        Exit code (0 for success, non-zero for errors).
    """
    config = BundleConfig.load()
    build = getattr(args, "build", None) or config.default_build

    command = getattr(args, "bundle_command", None)

    if command == "download":
        return _cmd_download(args, config, build)
    elif command == "list":
        return _cmd_list(args, config, build)
    elif command == "verify":
        return _cmd_verify(args, config, build)
    elif command == "status":
        _cmd_status(config, build)
        return 0
    elif command == "update-registry":
        _cmd_update_registry()
        return 0
    else:
        print("Usage: vartriage bundle <command>", file=sys.stderr)
        print(
            "Commands: download, list, verify, status, update-registry", file=sys.stderr
        )
        return 1


def _resolve_storage_path(raw: str | None, default: Path) -> Path:
    """Resolve a user-supplied storage directory under the default base.

    The resolved path is guaranteed to stay within the ``default``
    directory. Absolute paths are rejected; only relative fragments
    are accepted.

    Raises
    ------
    ValueError
        If the resolved path escapes the default base directory or
        contains null bytes.
    """
    base = default.resolve()
    if not raw:
        return base
    if "\x00" in raw:
        raise ValueError(f"Invalid storage path: {raw!r}")
    candidate = Path(raw)
    # Reject absolute paths from user input
    if candidate.is_absolute():
        raise ValueError(f"Absolute storage paths not allowed: {raw!r}")
    resolved = (base / candidate).resolve()
    # is_relative_to requires Python 3.9+; project minimum is 3.10
    if not resolved.is_relative_to(base):
        raise ValueError(f"Path traversal detected for storage path: {raw!r}")
    return resolved


def _sanitize_filename(raw_name: str) -> str:
    """Sanitize a filename extracted from a URL to prevent path traversal.

    Raises
    ------
    ValueError
        If the filename is empty, contains '..', or is otherwise unsafe.
    """
    # Strip any path separators that may have been embedded
    name = raw_name.replace("/", "").replace("\\", "")
    if not name or ".." in name or name.startswith("."):
        raise ValueError(f"Unsafe filename derived from URL: '{raw_name}'")
    return name


def _transform_error(entry: BundleEntry) -> str | None:
    """Return why a bundle's transform cannot run, or None when it can."""
    try:
        get_transformer(entry.transform_type, entry.name)
    except ValueError as exc:
        return str(exc)
    return None


def _checksum_error(entry: BundleEntry, strict: bool) -> str | None:
    """Return why strict checksum verification cannot work, or None when it can."""
    if strict and not entry.checksum_sha256:
        return "the registry records no SHA-256 digest for it"
    return None


def _cmd_download(
    args: argparse.Namespace,
    config: BundleConfig,
    build: str,
) -> int:
    """Handle 'vartriage bundle download'."""
    registry = BundleRegistry.load()
    bundle_name = getattr(args, "bundle", None)
    download_all = getattr(args, "download_all", False)

    if not bundle_name and not download_all:
        print(
            "Error: Provide --bundle <name> or --all to download bundles.",
            file=sys.stderr,
        )
        return 1

    if download_all:
        return _cmd_download_all(args, config, build, registry)

    # At this point bundle_name is guaranteed to be a non-empty string
    assert isinstance(bundle_name, str)

    entry = registry.get(bundle_name, build)
    if entry is None:
        print(
            f"Error: Bundle '{bundle_name}' not found for build '{build}'.",
            file=sys.stderr,
        )
        print(
            f"Available bundles: {', '.join(registry.bundle_names())}", file=sys.stderr
        )
        return 1

    # Resolve URL for this build
    url = entry.source_urls.get(build.lower())
    if not url:
        print(
            f"Error: No URL for build '{build}' in bundle '{bundle_name}'.",
            file=sys.stderr,
        )
        return 1

    if not getattr(args, "no_transform", False):
        problem = _transform_error(entry)
        if problem:
            print(
                f"Error: Bundle '{bundle_name}' cannot be installed: {problem}. "
                "Nothing was downloaded; use --no-transform to fetch the raw file.",
                file=sys.stderr,
            )
            return 1

    strict_checksum = (
        getattr(args, "strict_checksums", False) or config.strict_checksums
    )
    problem = _checksum_error(entry, strict_checksum)
    if problem:
        print(
            f"Error: Bundle '{bundle_name}' cannot be verified: {problem}. "
            "Nothing was downloaded; omit --strict-checksums to download it "
            "without checksum verification.",
            file=sys.stderr,
        )
        return 1

    # Set up storage
    try:
        storage_path = _resolve_storage_path(
            getattr(args, "dest", None), config.storage_path
        )
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    storage = BundleStorage(storage_path)
    storage.ensure_dirs(build, bundle_name)

    # Determine raw file destination
    raw_dir = storage.raw_dir(build, bundle_name)
    raw_filename = _sanitize_filename(url.split("/")[-1])
    raw_dest = raw_dir / raw_filename

    print(f"Downloading {entry.display_name} v{entry.version} ({build})...")
    print(f"  Source: {url}")
    print(f"  Destination: {raw_dest}")

    # Download
    show_progress = not getattr(args, "no_progress", False)
    downloader = BundleDownloader(show_progress=show_progress)

    try:
        result = downloader.download(
            url=url,
            dest=raw_dest,
            expected_size=entry.expected_size_bytes,
            expected_checksum=entry.checksum_sha256,
            strict_checksum=strict_checksum,
        )
    except (DownloadError, OSError) as exc:
        print(f"\nError: {exc}", file=sys.stderr)
        return 1

    print(
        f"\n  Downloaded: {format_bytes(result.bytes_downloaded)} "
        f"in {result.duration_seconds:.1f}s"
    )

    transformed_filename = _run_transform(
        args, entry, storage, build, bundle_name, raw_dest, raw_filename
    )

    transformed_path = (
        storage.bundle_dir(build, bundle_name) / transformed_filename
        if transformed_filename
        else None
    )
    transformed_checksum = (
        compute_sha256(transformed_path)
        if (transformed_path is not None and transformed_path.exists())
        else ""
    )

    # Write manifest
    timestamp = datetime.now(timezone.utc).isoformat()
    manifest = BundleManifest(
        bundle_name=bundle_name,
        version=entry.version,
        genome_build=build,
        download_timestamp=timestamp,
        source_url=url,
        raw_checksum=compute_sha256(raw_dest) if raw_dest.exists() else "",
        transformed_checksum=transformed_checksum,
        transformed_filename=transformed_filename,
        raw_filename=raw_filename,
        transform_type=entry.transform_type,
        file_size_bytes=raw_dest.stat().st_size if raw_dest.exists() else 0,
    )
    manifest.save(storage.manifest_path(build, bundle_name))
    print("  Manifest written.")
    print(f"\nDone. Bundle '{bundle_name}' installed for {build}.")
    return 0


def _run_transform(
    args: argparse.Namespace,
    entry: BundleEntry,
    storage: BundleStorage,
    build: str,
    bundle_name: str,
    raw_dest: Path,
    raw_filename: str,
) -> str:
    """Run the transform step, returning the transformed filename."""
    if getattr(args, "no_transform", False):
        return raw_filename

    print(f"  Transforming ({entry.transform_type})...")
    transformer = get_transformer(entry.transform_type, bundle_name)
    bundle_dir = storage.bundle_dir(build, bundle_name)
    output_name = f"{bundle_name}.tsv"
    if entry.transform_type == "none":
        output_name = raw_filename.replace(".gz", "")

    transform_dest = bundle_dir / output_name
    try:
        t_result = transformer.transform(raw_dest, transform_dest, build)
        print(f"  Transformed: {t_result.rows_written} records -> {output_name}")
        return output_name
    except (ImportError, OSError, ValueError) as exc:
        print(f"  Transform failed: {exc}", file=sys.stderr)
        print(f"  Raw file retained at: {raw_dest}", file=sys.stderr)
        return ""


def _cmd_download_all(
    args: argparse.Namespace,
    config: BundleConfig,
    build: str,
    registry: BundleRegistry,
) -> int:
    """Download all available bundles for a build using parallel downloads."""
    available = registry.available_for_build(build)
    if not available:
        print(f"No bundles available for {build}.", file=sys.stderr)
        return 1

    strict_checksum = (
        getattr(args, "strict_checksums", False) or config.strict_checksums
    )
    skipped = 0
    usable = []
    for entry in available:
        problem = None
        hint = ""
        if not getattr(args, "no_transform", False):
            problem = _transform_error(entry)
            hint = "Use --no-transform to fetch the raw file."
        if problem is None:
            problem = _checksum_error(entry, strict_checksum)
            hint = "Omit --strict-checksums to download it unverified."
        if problem:
            skipped += 1
            print(f"Skipping '{entry.name}': {problem}. {hint}", file=sys.stderr)
        else:
            usable.append(entry)
    available = usable
    if not available:
        return 1

    try:
        storage_path = _resolve_storage_path(
            getattr(args, "dest", None), config.storage_path
        )
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    storage = BundleStorage(storage_path)
    show_progress = not getattr(args, "no_progress", False)

    requests = _build_download_requests(
        available, storage, build, strict_checksum=strict_checksum
    )

    if not requests:
        print(f"All bundles already installed for {build}.")
        return 1 if skipped else 0

    print(
        f"Downloading {len(requests)} bundle(s) for {build} "
        f"(concurrency: {config.download_concurrency})..."
    )

    batch_result = download_many(
        requests=requests,
        concurrency=config.download_concurrency,
        max_retries=3,
        show_progress=show_progress,
    )

    no_transform = getattr(args, "no_transform", False)
    _process_batch_results(available, batch_result, storage, build, no_transform)

    print(
        f"\nBatch complete: {batch_result.success_count} succeeded, "
        f"{batch_result.error_count} failed, "
        f"{format_bytes(batch_result.total_bytes)} downloaded "
        f"in {batch_result.duration_seconds:.1f}s."
    )

    if batch_result.errors:
        print("\nFailed downloads:", file=sys.stderr)
        for label, err in batch_result.errors.items():
            print(f"  {label}: {err}", file=sys.stderr)
        return 1

    return 1 if skipped else 0


def _build_download_requests(
    available: list[BundleEntry],
    storage: BundleStorage,
    build: str,
    strict_checksum: bool = False,
) -> list[DownloadRequest]:
    """Build download requests for bundles not already installed."""
    requests: list[DownloadRequest] = []
    for entry in available:
        if storage.is_installed(build, entry.name):
            print(f"  {entry.name}: already installed, skipping.")
            continue

        url = entry.source_urls.get(build.lower())
        if not url:
            continue

        storage.ensure_dirs(build, entry.name)
        raw_dir = storage.raw_dir(build, entry.name)
        raw_filename = _sanitize_filename(url.split("/")[-1])
        raw_dest = raw_dir / raw_filename

        requests.append(
            DownloadRequest(
                url=url,
                dest=raw_dest,
                expected_size=entry.expected_size_bytes,
                expected_checksum=entry.checksum_sha256,
                label=entry.name,
                strict_checksum=strict_checksum,
            )
        )
    return requests


def _process_batch_results(
    available: list[BundleEntry],
    batch_result: BatchDownloadResult,
    storage: BundleStorage,
    build: str,
    no_transform: bool,
) -> None:
    """Transform successful downloads and write manifests."""
    for entry in available:
        if entry.name not in batch_result.results:
            continue

        dl_result = batch_result.results[entry.name]
        raw_dest = dl_result.path

        transformed_filename = _transform_entry(
            entry, storage, build, raw_dest, no_transform
        )

        transformed_path = (
            storage.bundle_dir(build, entry.name) / transformed_filename
            if transformed_filename
            else None
        )
        transformed_checksum = (
            compute_sha256(transformed_path)
            if (transformed_path is not None and transformed_path.exists())
            else ""
        )

        timestamp = datetime.now(timezone.utc).isoformat()
        url = entry.source_urls.get(build.lower(), "")
        manifest = BundleManifest(
            bundle_name=entry.name,
            version=entry.version,
            genome_build=build,
            download_timestamp=timestamp,
            source_url=url,
            raw_checksum=compute_sha256(raw_dest) if raw_dest.exists() else "",
            transformed_checksum=transformed_checksum,
            transformed_filename=transformed_filename,
            raw_filename=raw_dest.name,
            transform_type=entry.transform_type,
            file_size_bytes=raw_dest.stat().st_size if raw_dest.exists() else 0,
        )
        manifest.save(storage.manifest_path(build, entry.name))


def _transform_entry(
    entry: BundleEntry,
    storage: BundleStorage,
    build: str,
    raw_dest: Path,
    no_transform: bool,
) -> str:
    """Transform a single downloaded entry, returning the output filename."""
    if no_transform:
        return raw_dest.name

    transformer = get_transformer(entry.transform_type, entry.name)
    bundle_dir = storage.bundle_dir(build, entry.name)
    output_name = f"{entry.name}.tsv"
    if entry.transform_type == "none":
        output_name = raw_dest.name.replace(".gz", "")

    transform_dest = bundle_dir / output_name
    try:
        t_result = transformer.transform(raw_dest, transform_dest, build)
        print(f"  {entry.name}: transformed {t_result.rows_written} records")
        return output_name
    except (ImportError, OSError, ValueError) as exc:
        print(f"  {entry.name}: transform failed: {exc}", file=sys.stderr)
        return ""


def _cmd_list(args: argparse.Namespace, config: BundleConfig, build: str) -> int:
    """Handle 'vartriage bundle list'."""
    registry = BundleRegistry.load()
    storage = BundleStorage(config.storage_path)

    available = registry.available_for_build(build)

    if getattr(args, "json_output", False):
        _print_list_json(available, storage, build)
    else:
        _print_list_table(available, storage, build)

    return 0


def _print_list_json(
    available: list[BundleEntry], storage: BundleStorage, build: str
) -> None:
    """Print bundle list as JSON."""
    output = []
    for entry in available:
        installed_ver = storage.installed_version(build, entry.name)
        output.append(
            {
                "name": entry.name,
                "display_name": entry.display_name,
                "version": entry.version,
                "installed_version": installed_ver,
                "status": "installed" if installed_ver else "available",
                "genome_builds": entry.genome_builds,
            }
        )
    print(json.dumps(output, indent=2))


def _print_list_table(
    available: list[BundleEntry], storage: BundleStorage, build: str
) -> None:
    """Print bundle list as formatted table."""
    print(f"Score bundles for {build}:")
    print(f"{'Name':<22} {'Version':<10} {'Status':<12} {'Description'}")
    print("-" * 78)

    for entry in sorted(available, key=lambda e: e.name):
        status = _install_status(storage, build, entry)
        desc = (
            entry.description[:35] + "..."
            if len(entry.description) > 38
            else entry.description
        )
        print(f"  {entry.name:<20} {entry.version:<10} {status:<12} {desc}")

    print(f"\n{len(available)} bundles available for {build}.")


def _install_status(storage: BundleStorage, build: str, entry: BundleEntry) -> str:
    """Determine install status string for a bundle entry."""
    installed_ver = storage.installed_version(build, entry.name)
    if not installed_ver:
        return "available"
    if installed_ver == entry.version:
        return "installed"
    return f"outdated ({installed_ver})"


def _cmd_verify(args: argparse.Namespace, config: BundleConfig, build: str) -> int:
    """Handle 'vartriage bundle verify'."""
    storage = BundleStorage(config.storage_path)
    manifests = storage.list_installed(build)
    strict = getattr(args, "strict", False) or config.strict_checksums

    if not manifests:
        print(f"No bundles installed for {build}.")
        return 0

    bundle_filter = getattr(args, "bundle", None)
    if bundle_filter:
        manifests = [m for m in manifests if m.bundle_name == bundle_filter]
        if not manifests:
            print(
                f"Bundle '{bundle_filter}' not installed for {build}.", file=sys.stderr
            )
            return 1

    errors = 0
    for manifest in manifests:
        if not _verify_manifest(manifest, storage, build, strict=strict):
            errors += 1

    if errors:
        print(f"\n{errors} bundle(s) failed verification.")
        return 1

    print(f"\nAll {len(manifests)} bundle(s) verified.")
    return 0


def _verify_manifest(
    manifest: BundleManifest,
    storage: BundleStorage,
    build: str,
    strict: bool = False,
) -> bool:
    """Verify a single bundle manifest. Returns True if OK, False on failure."""
    bundle_dir = storage.bundle_dir(build, manifest.bundle_name)
    transformed = bundle_dir / manifest.transformed_filename

    if not transformed.exists():
        print(f"  {manifest.bundle_name}: MISSING ({transformed})")
        return False

    # Check transformed checksum
    if manifest.transformed_checksum:
        actual = compute_sha256(transformed)
        if actual.lower() != manifest.transformed_checksum.lower():
            print(f"  {manifest.bundle_name}: CHECKSUM MISMATCH (transformed)")
            print(f"    expected: {manifest.transformed_checksum}")
            print(f"    actual:   {actual}")
            return False
    elif strict:
        print(
            f"  {manifest.bundle_name}: UNVERIFIED (transformed checksum missing in manifest)"
        )
        return False

    # Check raw checksum if raw file is present
    raw_path = (
        storage.raw_dir(build, manifest.bundle_name) / manifest.raw_filename
        if manifest.raw_filename
        else None
    )
    if raw_path and raw_path.exists():
        if manifest.raw_checksum:
            actual = compute_sha256(raw_path)
            if actual.lower() != manifest.raw_checksum.lower():
                print(f"  {manifest.bundle_name}: CHECKSUM MISMATCH (raw)")
                print(f"    expected: {manifest.raw_checksum}")
                print(f"    actual:   {actual}")
                return False
        elif strict:
            print(
                f"  {manifest.bundle_name}: UNVERIFIED (raw checksum missing in manifest)"
            )
            return False

    print(f"  {manifest.bundle_name}: OK (v{manifest.version})")
    return True


def _cmd_status(config: BundleConfig, build: str) -> None:
    """Handle 'vartriage bundle status'."""
    storage = BundleStorage(config.storage_path)
    manifests = storage.list_installed(build)
    usage = storage.disk_usage(build)

    if not manifests:
        print(f"No bundles installed for {build}.")
        print("Run 'vartriage bundle download --bundle <name>' to get started.")
        return

    total_bytes = sum(usage.values())
    print(f"Installed bundles ({build}): {len(manifests)}")
    print(f"Total disk usage: {format_bytes(total_bytes)}")
    print()
    print(f"{'Bundle':<22} {'Version':<10} {'Size':<10} {'Downloaded'}")
    print("-" * 65)

    for manifest in manifests:
        size = usage.get(manifest.bundle_name, 0)
        date = (
            manifest.download_timestamp[:10]
            if manifest.download_timestamp
            else "unknown"
        )
        print(
            f"  {manifest.bundle_name:<20} {manifest.version:<10} "
            f"{format_bytes(size):<10} {date}"
        )

    print(f"\nStorage path: {config.storage_path}")


def _cmd_update_registry() -> None:
    """Handle 'vartriage bundle update-registry'."""
    registry = BundleRegistry.load()
    print(f"Registry version: {registry.version}")
    print(f"Last updated: {registry.updated_at}")
    print(f"Bundles: {len(registry.bundles)}")
    print()
    print("Note: In v0.6.0, the registry is bundled with the package.")
    print("Remote registry updates will be available in a future release.")
