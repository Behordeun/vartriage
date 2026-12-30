"""Open plain or gzip-compressed text reference files."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import TextIO

_GZIP_MAGIC = b"\x1f\x8b"


def open_text(path: str | Path) -> TextIO:
    """Open a UTF-8 text file for reading, decompressing it when gzipped.

    The format is read from the first two bytes rather than the file name,
    so a gzipped GTF opens whatever it is called, and a plain file named
    ``.gz`` is not handed to the decompressor. bgzip output is gzip, so it
    opens the same way.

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
        If the file cannot be opened or its gzip stream is corrupt.
    """
    with open(path, "rb") as probe:
        is_gzip = probe.read(2) == _GZIP_MAGIC
    if is_gzip:
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")
