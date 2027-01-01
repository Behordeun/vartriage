"""Dictionary-based ClinVar clinical significance lookup.

Pure-Python ClinVarDatabase implementation using an in-memory dictionary
keyed on (chrom, pos, ref, alt) tuples. Works without any optional
dependencies. Uses only the Python standard library plus core package models.

The reference file format is TSV with columns:
    chrom, pos, ref, alt, clinical_significance

A header row may name an optional ``review_status`` column, holding the
ClinVar review status of each record. When present, PP5 strength follows it.

Clinical significance string values map to ClinVarAssertion enum members:
    "Pathogenic"           -> ClinVarAssertion.PATHOGENIC
    "Likely pathogenic"    -> ClinVarAssertion.LIKELY_PATHOGENIC
    "Uncertain significance" -> ClinVarAssertion.VUS
    "Likely benign"        -> ClinVarAssertion.LIKELY_BENIGN
    "Benign"               -> ClinVarAssertion.BENIGN
"""

from __future__ import annotations

from pathlib import Path

from vartriage._internal.path_safety import resolve_path
from vartriage.io.exceptions import ReferenceFileError
from vartriage.models.variant import ClinVarAssertion, ClinVarReviewStatus

REVIEW_STATUS_COLUMN = "review_status"

# Keys are ClinVar review-status strings normalized by _normalize_review_status,
# which folds the variant_summary spelling ("criteria provided, single
# submitter") and the VCF CLNREVSTAT spelling ("criteria_provided,_single_
# submitter") to one form. A practice guideline ranks above an expert panel
# (four review stars against three), so it takes the expert-panel strength.
_REVIEW_STATUS_MAP: dict[str, ClinVarReviewStatus] = {
    "practice_guideline": ClinVarReviewStatus.EXPERT_PANEL,
    "practice_guidelines": ClinVarReviewStatus.EXPERT_PANEL,
    "reviewed_by_expert_panel": ClinVarReviewStatus.EXPERT_PANEL,
    "criteria_provided_multiple_submitters_no_conflicts": (
        ClinVarReviewStatus.MULTIPLE_NO_CONFLICTS
    ),
    "criteria_provided_single_submitter": ClinVarReviewStatus.SINGLE_SUBMITTER,
    "criteria_provided_conflicting_interpretations": ClinVarReviewStatus.CONFLICTING,
    "criteria_provided_conflicting_classifications": ClinVarReviewStatus.CONFLICTING,
    "conflicting_interpretations_of_pathogenicity": ClinVarReviewStatus.CONFLICTING,
    "conflicting_classifications_of_pathogenicity": ClinVarReviewStatus.CONFLICTING,
    "no_assertion_criteria_provided": ClinVarReviewStatus.NO_CRITERIA,
    "no_classification_provided": ClinVarReviewStatus.NO_CRITERIA,
    "no_interpretation_for_the_single_variant": ClinVarReviewStatus.NO_CRITERIA,
}

_SIGNIFICANCE_MAP: dict[str, ClinVarAssertion] = {
    "Pathogenic": ClinVarAssertion.PATHOGENIC,
    "Likely pathogenic": ClinVarAssertion.LIKELY_PATHOGENIC,
    "Uncertain significance": ClinVarAssertion.VUS,
    "Likely benign": ClinVarAssertion.LIKELY_BENIGN,
    "Benign": ClinVarAssertion.BENIGN,
}

# Severity order used to pick the winner from a compound assertion such as
# "Pathogenic/Likely pathogenic": the more clinically significant side wins.
_SEVERITY_RANK: dict[ClinVarAssertion, int] = {
    ClinVarAssertion.PATHOGENIC: 4,
    ClinVarAssertion.LIKELY_PATHOGENIC: 3,
    ClinVarAssertion.BENIGN: 2,
    ClinVarAssertion.LIKELY_BENIGN: 1,
    ClinVarAssertion.VUS: 0,
}


def _normalize_review_status(raw: str) -> str:
    words = raw.strip().lower().replace(",", " ").replace("_", " ").split()
    return "_".join(words)


def map_review_status(raw: str | None) -> ClinVarReviewStatus | None:
    """Map a ClinVar review-status string to the tier that sets PP5 strength.

    Accepts both the variant_summary spelling and the VCF CLNREVSTAT
    spelling. Returns None for an empty or unrecognized string, which PP5
    treats like a file without review status (Supporting).
    """
    if raw is None:
        return None
    return _REVIEW_STATUS_MAP.get(_normalize_review_status(raw))


def review_status_column(header: list[str]) -> int | None:
    """Index of the review_status column in a ClinVar TSV header, or None."""
    for index, name in enumerate(header):
        if name.strip().lower() == REVIEW_STATUS_COLUMN:
            return index
    return None


def _map_significance(raw: str) -> ClinVarAssertion | None:
    """Map a ClinVar significance string to an assertion.

    Handles the exact terms plus the common real-world variations: leading
    or trailing whitespace, case, a trailing qualifier after a comma (for
    example "Likely pathogenic, low penetrance"), the "Conflicting
    interpretations of pathogenicity" category (treated as uncertain), and
    compound assertions joined by "/" or "|" (the most severe component
    wins). Returns None for a string with no recognizable component.
    """
    if raw is None:
        return None

    text = raw.strip()
    if not text:
        return None

    lowered = text.lower()
    if lowered.startswith("conflicting"):
        return ClinVarAssertion.VUS

    # Drop a trailing qualifier after a comma, then split any compound joined
    # by "/" or "|" into its parts.
    primary = text.split(",")[0]
    parts = primary.replace("|", "/").split("/")

    matched: list[ClinVarAssertion] = []
    lookup = {k.lower(): v for k, v in _SIGNIFICANCE_MAP.items()}
    for part in parts:
        assertion = lookup.get(part.strip().lower())
        if assertion is not None:
            matched.append(assertion)

    if not matched:
        return None

    return max(matched, key=lambda a: _SEVERITY_RANK[a])


class DictClinVarDatabase:
    """Pure-Python dict-based ClinVar lookup implementing ClinVarDatabase.

    Loads a ClinVar TSV reference file into a dictionary keyed on
    (chrom, pos, ref, alt) -> ClinVarAssertion. Lookups are O(1) per
    variant after the initial load.

    Parameters
    ----------
    None

    Examples
    --------
    >>> db = DictClinVarDatabase()
    >>> db.load(Path("clinvar_reference.tsv"))
    >>> results = db.lookup_batch([("chr1", 12345, "A", "T")])
    """

    def __init__(self) -> None:
        self._data: dict[tuple[str, int, str, str], ClinVarAssertion] = {}
        self._review_statuses: dict[tuple[str, int, str, str], ClinVarReviewStatus] = {}
        self._loaded: bool = False

    def load(self, reference_path: Path) -> None:
        """Load ClinVar reference data from a TSV file.

        Parameters
        ----------
        reference_path : Path
            Path to the ClinVar reference file in TSV format with
            columns: chrom, pos, ref, alt, clinical_significance.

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

        try:
            self._data, self._review_statuses = self._parse_tsv(reference_path)
        except ReferenceFileError:
            raise
        except Exception as exc:
            raise ReferenceFileError(
                f"{reference_path}: failed to parse ClinVar reference: {exc}"
            ) from exc

        self._loaded = True

    def lookup_batch(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[ClinVarAssertion | None]:
        """Batch lookup of ClinVar assertions by genomic coordinate.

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
        return [self._data.get(key) for key in variants]

    def lookup_batch_review_status(
        self, variants: list[tuple[str, int, str, str]]
    ) -> list[ClinVarReviewStatus | None]:
        """Batch lookup of ClinVar review status by genomic coordinate.

        Returns None for a variant that is not in the file, whose review
        status is unrecognized, or when the file has no review_status column.
        """
        return [self._review_statuses.get(key) for key in variants]

    def _parse_tsv(
        self, path: Path
    ) -> tuple[
        dict[tuple[str, int, str, str], ClinVarAssertion],
        dict[tuple[str, int, str, str], ClinVarReviewStatus],
    ]:
        """Parse the ClinVar TSV reference into lookup dictionaries.

        Parameters
        ----------
        path : Path
            Path to the TSV file.

        Returns
        -------
        tuple[dict, dict]
            Mapping from (chrom, pos, ref, alt) to assertion, and to review
            status for records whose review status is recognized. The second
            mapping is empty when the header names no review_status column.

        Raises
        ------
        ReferenceFileError
            If any line has fewer than 5 columns or a non-integer position.
        """
        data: dict[tuple[str, int, str, str], ClinVarAssertion] = {}
        reviews: dict[tuple[str, int, str, str], ClinVarReviewStatus] = {}
        review_column: int | None = None
        is_header_seen = False
        path = resolve_path(path)

        with open(path, encoding="utf-8") as fh:
            for line_num, line in enumerate(fh, start=1):
                stripped = line.strip()

                if not stripped or stripped.startswith("#"):
                    continue

                if not is_header_seen and stripped.lower().startswith("chrom"):
                    is_header_seen = True
                    review_column = review_status_column(stripped.split("\t"))
                    continue

                parts = stripped.split("\t")
                if len(parts) < 5:
                    raise ReferenceFileError(
                        f"{path}: line {line_num} has {len(parts)} "
                        f"columns, expected at least 5"
                    )

                chrom = parts[0]
                try:
                    pos = int(parts[1])
                except ValueError as exc:
                    raise ReferenceFileError(
                        f"{path}: line {line_num} has non-integer "
                        f"position value '{parts[1]}'"
                    ) from exc

                ref = parts[2]
                alt = parts[3]
                significance_str = parts[4]

                assertion = _map_significance(significance_str)
                if assertion is None:
                    # Skip strings with no recognizable component rather than
                    # failing the entire load. Compound and qualified terms
                    # are handled by _map_significance.
                    continue

                key = (chrom, pos, ref, alt)
                data[key] = assertion
                # A later duplicate row replaces the assertion, so it must
                # also replace (or clear) the review tier paired with it.
                review = (
                    map_review_status(parts[review_column])
                    if review_column is not None and review_column < len(parts)
                    else None
                )
                if review is None:
                    reviews.pop(key, None)
                else:
                    reviews[key] = review

        return data, reviews
