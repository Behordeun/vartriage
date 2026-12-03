"""Bundle configuration: TOML parsing with env var overrides.

Reads user preferences from ~/.vartriage/config.toml and
overrides from environment variables.
"""

from __future__ import annotations

import logging
import os

# Python 3.11+ has tomllib in stdlib; for 3.10 we use tomli
import sys
from dataclasses import dataclass, field
from pathlib import Path

from vartriage._internal.path_safety import resolve_path

log = logging.getLogger(__name__)

if sys.version_info >= (3, 11):
    import tomllib
else:
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        tomllib = None  # type: ignore[assignment,unused-ignore]


def _resolve_storage_config(raw: str) -> Path:
    """Resolve a user-supplied storage path from config or env var.

    Uses resolve_path (not safe_write_path) because config values are
    user-typed and may legitimately contain '..' for relative references.
    Creates parent directories on success.
    """
    expanded = Path(os.path.expanduser(raw))
    resolved = resolve_path(expanded)
    resolved.mkdir(parents=True, exist_ok=True)
    return resolved


@dataclass
class BundleConfig:
    """User configuration for the bundle subsystem.

    Parameters
    ----------
    default_build : str
        Default genome build for downloads (default: "grch38").
    download_concurrency : int
        Number of parallel downloads (default: 2).
    storage_path : Path
        Root storage directory for bundles.
    auto_verify : bool
        Verify checksums automatically after download (default: True).
    strict_checksums : bool
        Fail downloads and verification when bundle checksums are absent (default: False).
    http_proxy : str
        HTTP proxy URL, empty string if none.
    https_proxy : str
        HTTPS proxy URL, empty string if none.
    """

    default_build: str = "grch38"
    download_concurrency: int = 2
    storage_path: Path = field(
        default_factory=lambda: Path.home() / ".vartriage" / "bundles"
    )
    auto_verify: bool = True
    strict_checksums: bool = False
    http_proxy: str = ""
    https_proxy: str = ""

    @classmethod
    def load(cls, path: Path | None = None) -> BundleConfig:
        """Load config from TOML file with env var overrides.

        Parameters
        ----------
        path : Path, optional
            Path to config.toml. Defaults to ~/.vartriage/config.toml.

        Returns
        -------
        BundleConfig
            Parsed configuration with env var overrides applied.
        """
        if path is None:
            path = Path.home() / ".vartriage" / "config.toml"

        config = cls()

        if path.exists():
            if tomllib is None:
                import warnings

                warnings.warn(
                    f"Config file {path} exists but TOML parsing is "
                    "unavailable. Install 'tomli' on Python 3.10 to "
                    "enable configuration.",
                    stacklevel=2,
                )
            else:
                config._apply_toml(path)

        config._apply_env_overrides()
        return config

    def _apply_toml(self, path: Path) -> None:
        """Parse TOML file and apply values to config."""
        try:
            path = resolve_path(path)
            if not path.exists():
                return
            with open(path, "rb") as f:
                data = tomllib.load(f)
        except (OSError, ValueError):
            return

        bundle_section = data.get("bundle", {})
        if "default_build" in bundle_section:
            self.default_build = str(bundle_section["default_build"])
        if "download_concurrency" in bundle_section:
            self.download_concurrency = int(bundle_section["download_concurrency"])
        if "storage_path" in bundle_section:
            try:
                self.storage_path = _resolve_storage_config(
                    str(bundle_section["storage_path"])
                )
            except (OSError, ValueError) as exc:
                log.warning(
                    "Ignoring invalid bundle.storage_path in %s: %s",
                    path,
                    exc,
                )
        if "auto_verify" in bundle_section:
            self.auto_verify = bool(bundle_section["auto_verify"])
        if "strict_checksums" in bundle_section:
            self.strict_checksums = bool(bundle_section["strict_checksums"])

        proxy_section = bundle_section.get("proxy", {})
        if "http_proxy" in proxy_section:
            self.http_proxy = str(proxy_section["http_proxy"])
        if "https_proxy" in proxy_section:
            self.https_proxy = str(proxy_section["https_proxy"])

        ignored = [
            key
            for key, active in (
                (
                    "auto_verify = false",
                    "auto_verify" in bundle_section and not self.auto_verify,
                ),
                ("bundle.proxy.http_proxy", bool(self.http_proxy)),
                ("bundle.proxy.https_proxy", bool(self.https_proxy)),
            )
            if active
        ]
        if ignored:
            log.warning(
                "Ignoring %s in %s: nothing reads these settings. Downloads use "
                "the HTTP_PROXY and HTTPS_PROXY environment variables.",
                ", ".join(ignored),
                path,
            )

    def _apply_env_overrides(self) -> None:
        """Apply environment variable overrides."""
        env_storage = os.environ.get("VARTRIAGE_BUNDLE_STORAGE")
        if env_storage:
            try:
                self.storage_path = _resolve_storage_config(env_storage)
            except (OSError, ValueError) as exc:
                log.warning("Ignoring invalid VARTRIAGE_BUNDLE_STORAGE: %s", exc)

        env_build = os.environ.get("VARTRIAGE_DEFAULT_BUILD")
        if env_build:
            self.default_build = env_build

        env_strict = os.environ.get("VARTRIAGE_STRICT_CHECKSUMS")
        if env_strict:
            self.strict_checksums = env_strict.strip().lower() in (
                "1",
                "true",
                "yes",
                "on",
            )
