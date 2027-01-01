"""Polars-accelerated ClinVar clinical significance lookup.

Uses polars for fast TSV parsing, then converts to a Python dict for
O(1) per-variant lookups. The dict is cached to disk via pickle so
subsequent runs skip TSV parsing entirely (~0.03s load from cache vs
20+ seconds of parsing 4.4M rows).

Only available when polars is installed (part of the ``accelerated``
optional extra).

The reference file format is TSV with columns:
    chrom, pos, ref, alt, clinical_significance

An optional ``review_status`` column, named in the header, sets PP5 strength.

Clinical significance string values map to ClinVarAssertion enum members:
    "Pathogenic"           -> ClinVarAssertion.PATHOGENIC
    "Likely pathogenic"    -> ClinVarAssertion.LIKELY_PATHOGENIC
    "Uncertain significance" -> ClinVarAssertion.VUS
    "Likely benign"        -> ClinVarAssertion.LIKELY_BENIGN
    "Benign"               -> ClinVarAssertion.BENIGN
"""

from __future__ import annotations

import logging
from pathlib import Path

try:
    import polars as pl

    _POLARS_AVAILABLE = True
except ImportError:
    _POLARS_AVAILABLE = False

from vartriage._internal.cache import try_load_cache, try_write_cache
from vartriage._internal.text_files import open_text
from vartriage.annotation.clinvar import (
    REVIEW_STATUS_COLUMN,
    _map_significance,
    map_review_status,
    review_status_column,
)
from vartriage.io.exceptions import ReferenceFileError
from vartriage.models.variant import ClinVarAssertion, ClinVarReviewStatus

_VariantKey = tuple[str, int, str, str]

logger = logging.getLogger(__name__)

_SIGNIFICANCE_MAP: dict[str, ClinVarAssertion] = {
    "Pathogenic": ClinVarAssertion.PATHOGENIC,
    "Likely pathogenic": ClinVarAssertion.LIKELY_PATHOGENIC,
    "Uncertain significance": ClinVarAssertion.VUS,
    "Likely benign": ClinVarAssertion.LIKELY_BENIGN,
    "Benign": ClinVarAssertion.BENIGN,
}

_REVERSE_MAP: dict[ClinVarAssertion, str] = {v: k for k, v in _SIGNIFICANCE_MAP.items()}


class PolarsClinVarDatabase:
    """ClinVar lookup using polars for parsing + dict for O(1) lookups.

    Parses ClinVar TSV via polars, converts to a Python dict keyed on
    (chrom, pos, ref, alt) -> ClinVarAssertion for O(1) per-variant
    lookups. The dict is pickle-cached so repeated runs load in ~0.03s.

    This replaces the previous approach of per-batch DataFrame.join()
    which was O(N*M) per batch (N=batch_size, M=reference_size).

    Parameters
    ----------
    None

    Raises
    ------
    ImportError
        If polars is not installed when the class is instantiated.
    """

    def __init__(self) -> None:
        if not _POLARS_AVAILABLE:
            raise ImportError(
                "polars is required for PolarsClinVarDatabase. "
                "Install with: pip install vartriage[accelerated]"
            )
        self._data: dict[_VariantKey, ClinVarAssertion] = {}
        self._review_statuses: dict[_VariantKey, ClinVarReviewStatus] = {}
        self._loaded: bool = False

    def load(self, reference_path: Path) -> None:
        """Load ClinVar reference data from a TSV file into a lookup dict.

        Checks for a pickle cache first. On cache hit, deserializes
        the dict directly. On cache miss, parses the TSV via polars,
        converts to dict, and writes the cache for next time.

        Parameters
        ----------
        reference_path : Path
            Path to the ClinVar reference file in TSV format.

        Raises
        ------
        ReferenceFileError
            If the file does not exist, is not readable, or contains
            malformed data that cannot be parsed.
        """
        if not reference_path.exists():
            raise ReferenceFileError(f"{reference_path}: file not found")

        if not reference_path.is_file():
            raise ReferenceFileError(f"{reference_path}: not a regular file")

        # The cache holds (assertions, review statuses). A cache written by a
        # release that stored only the assertion dict fails this shape check
        # and the file is parsed again.
        cached = try_load_cache(reference_path)
        if (
            isinstance(cached, tuple)
            and len(cached) == 2
            and all(isinstance(part, dict) for part in cached)
        ):
            self._data, self._review_statuses = cached
            logger.info("ClinVar dict loaded from cache (%d entries)", len(self._data))
            self._loaded = True
            return

        # The header and the rows are read in two opens. If the file changes
        # between them, the parse may not match the file the cache would be
        # stamped against, so the cache write is skipped.
        stat_before = reference_path.stat()
        try:
            with open_text(reference_path) as fh:
                header = fh.readline().rstrip("\r\n").split("\t")
        except (OSError, UnicodeDecodeError) as exc:
            raise ReferenceFileError(
                f"{reference_path}: failed to read ClinVar header: {exc}"
            ) from exc
        review_index = review_status_column(header)
        columns = ["chrom", "pos", "ref", "alt", "clinical_significance"]
        schema = {
            "chrom": pl.Utf8,
            "pos": pl.Int64,
            "ref": pl.Utf8,
            "alt": pl.Utf8,
            "clinical_significance": pl.Utf8,
        }
        if review_index is not None:
            review_name = header[review_index]
            columns.append(review_name)
            schema[review_name] = pl.Utf8

        try:
            df = pl.read_csv(
                reference_path,
                separator="\t",
                has_header=True,
                columns=columns,
                schema_overrides=schema,
            )
        except Exception as exc:
            raise ReferenceFileError(
                f"{reference_path}: failed to parse ClinVar reference "
                f"with polars: {exc}"
            ) from exc

        # Map every significance string through the shared parser (handles
        # compound and qualified terms), keeping only rows that resolve to a
        # recognized assertion.
        chroms = df["chrom"].to_list()
        positions = df["pos"].to_list()
        refs = df["ref"].to_list()
        alts = df["alt"].to_list()
        sigs = df["clinical_significance"].to_list()
        review_values: list[str | None] = (
            df[header[review_index]].to_list()
            if review_index is not None
            else [None] * len(chroms)
        )

        self._data = {}
        self._review_statuses = {}
        for i in range(len(chroms)):
            assertion = _map_significance(sigs[i])
            if assertion is None:
                continue
            key = (chroms[i], positions[i], refs[i], alts[i])
            self._data[key] = assertion
            review = map_review_status(review_values[i])
            if review is None:
                self._review_statuses.pop(key, None)
            else:
                self._review_statuses[key] = review

        self._loaded = True
        logger.info(
            "ClinVar dict built: %d entries, %d with a %s",
            len(self._data),
            len(self._review_statuses),
            REVIEW_STATUS_COLUMN,
        )

        stat_after = reference_path.stat()
        if (stat_before.st_mtime_ns, stat_before.st_size) != (
            stat_after.st_mtime_ns,
            stat_after.st_size,
        ):
            logger.warning(
                "%s changed while it was read; not caching the parsed ClinVar data",
                reference_path,
            )
            return
        try_write_cache(reference_path, (self._data, self._review_statuses))

    def lookup_batch(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[ClinVarAssertion | None]:
        """Batch lookup of ClinVar assertions via O(1) dict access.

        Parameters
        ----------
        variants : list[tuple[str, int, str, str]]
            List of (chrom, pos, ref, alt) tuples to look up.

        Returns
        -------
        list[Optional[ClinVarAssertion]]
            ClinVar assertions in the same order as input. None for
            variants not found in the ClinVar database.
        """
        if not variants:
            return []

        return [self._data.get(key) for key in variants]

    def lookup_batch_review_status(
        self, variants: list[_VariantKey]
    ) -> list[ClinVarReviewStatus | None]:
        """Batch lookup of ClinVar review status by genomic coordinate.

        Returns None for a variant that is not in the file, whose review
        status is unrecognized, or when the file has no review_status column.
        """
        return [self._review_statuses.get(key) for key in variants]
