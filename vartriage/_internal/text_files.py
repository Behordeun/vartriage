"""Open plain or gzip-compressed text reference files."""

from __future__ import annotations

import gzip
import io
import zlib
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any, TextIO

_GZIP_MAGIC = b"\x1f\x8b"


@contextmanager
def _read_errors_as_os_error(path: str | Path) -> Iterator[None]:
    # gzip reports a truncated stream as EOFError and corrupt deflate data
    # as zlib.error, neither of which is an OSError. Callers handle missing
    # or unreadable references through OSError, so both are folded into it.
    try:
        yield
    except (EOFError, zlib.error) as exc:
        raise OSError(f"{path}: gzip stream is truncated or corrupt ({exc})") from exc


class _GzipReader(io.BufferedIOBase):
    """Decompress an already-open binary file, raising OSError on bad data."""

    def __init__(self, raw: io.BufferedReader, path: str | Path) -> None:
        super().__init__()
        self._raw = raw
        self._path = path
        self._gzip = gzip.GzipFile(fileobj=raw, mode="rb")

    @property
    def name(self) -> Any:
        return self._raw.name

    def readable(self) -> bool:
        return True

    def read(self, size: int | None = -1) -> bytes:
        with _read_errors_as_os_error(self._path):
            return self._gzip.read(-1 if size is None else size)

    def read1(self, size: int = -1) -> bytes:
        with _read_errors_as_os_error(self._path):
            return self._gzip.read1(size)

    def close(self) -> None:
        if self.closed:
            return
        try:
            self._gzip.close()
        finally:
            self._raw.close()
            super().close()


def open_text(path: str | Path) -> TextIO:
    """Open a UTF-8 text file for reading, decompressing it when gzipped.

    The format is read from the first two bytes rather than the file name,
    so a gzipped GTF opens whatever it is called, and a plain file named
    ``.gz`` is not handed to the decompressor. bgzip output is gzip, so it
    opens the same way. The probe and the read share one file handle, so the
    decoder always matches the file being read even if the path is replaced
    in between.

    Parameters
    ----------
    path
        File to open.

    Returns
    -------
    TextIO
        A text stream, to be closed by the caller (use it in a ``with``).

    Raises
    ------
    OSError
        If the file cannot be opened, or while reading if its gzip stream is
        truncated or corrupt.
    """
    raw = open(path, "rb")  # noqa: SIM115 - ownership passes to the returned stream
    try:
        is_gzip = raw.read(2) == _GZIP_MAGIC
        raw.seek(0)
        buffer: _GzipReader | io.BufferedReader = (
            _GzipReader(raw, path) if is_gzip else raw
        )
    except BaseException:
        raw.close()
        raise
    return io.TextIOWrapper(buffer, encoding="utf-8")
