"""Heteroplasmy extraction and level classification for mtDNA variants.

Mitochondrial DNA exists in hundreds to thousands of copies per cell.
Variants can be present in a fraction of copies (heteroplasmy) rather
than the binary het/hom states of nuclear diploid variants. This module
extracts the alternate allele fraction from VCF FORMAT fields and
classifies it into clinically meaningful categories.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Any, Literal

from vartriage.io.vcf_parser import ALT_INDEX_KEY, PYSAM_SAMPLES_KEY

logger = logging.getLogger(__name__)

HeteroplasmyCategory = Literal[
    "homoplasmic",
    "high",
    "moderate",
    "low",
    "sub_threshold",
]

# Threshold boundaries (applied to percentage 0-100)
_HOMOPLASMIC_THRESHOLD: float = 95.0
_HIGH_THRESHOLD: float = 60.0
_MODERATE_THRESHOLD: float = 20.0
_LOW_THRESHOLD: float = 1.0


@dataclass(frozen=True, slots=True)
class HeteroplasmyLevel:
    """Heteroplasmy measurement for a mitochondrial variant.

    Parameters
    ----------
    fraction
        Alternate allele fraction (0.0 to 1.0).
    percentage
        Same value expressed as a percentage (0.0 to 100.0).
    category
        Clinical classification bucket based on the percentage.
    depth
        Total read depth at this position (sum of all allele depths).
    """

    fraction: float
    percentage: float
    category: HeteroplasmyCategory
    depth: int


def classify_level(percentage: float) -> HeteroplasmyCategory:
    """Classify a heteroplasmy percentage into a clinical category.

    Thresholds per the spec:
    - homoplasmic: >= 95%
    - high: 60% to <95%
    - moderate: 20% to <60%
    - low: 1% to <20%
    - sub_threshold: < 1% (likely artifact or sequencing noise)

    Parameters
    ----------
    percentage
        Heteroplasmy as a percentage (0.0-100.0).

    Returns
    -------
    HeteroplasmyCategory
        The classification bucket.
    """
    if percentage >= _HOMOPLASMIC_THRESHOLD:
        return "homoplasmic"
    if percentage >= _HIGH_THRESHOLD:
        return "high"
    if percentage >= _MODERATE_THRESHOLD:
        return "moderate"
    if percentage >= _LOW_THRESHOLD:
        return "low"
    return "sub_threshold"


def extract_heteroplasmy(
    info: dict[str, Any], sample_name: str | None = None
) -> HeteroplasmyLevel | None:
    """Extract heteroplasmy level from VCF variant info dict.

    With a sample name, that sample's FORMAT AD, then FORMAT AF, are read
    first, and INFO AD and AF are read only when the VCF has at most one
    sample. In a multi-sample VCF the INFO AF is the allele frequency across
    all samples, not the named sample's heteroplasmy. Without a sample name
    the order is INFO AD, INFO AF, then the first sample's FORMAT AD and AF.
    The first usable value wins.

    Parameters
    ----------
    info
        Variant info dict, potentially containing AD or AF directly,
        or _pysam_samples with per-sample FORMAT data from VCFParser.
    sample_name
        Sample to extract FORMAT data from. When None, uses the first
        available sample in _pysam_samples.

    Returns
    -------
    HeteroplasmyLevel or None
        Extracted heteroplasmy, or None if neither AD nor AF is available
        or the data is malformed.
    """
    # A variant split from a multi-allelic record carries its ALT position;
    # AD and AF keep one value per allele, so that position selects its own.
    alt_index = info.get(ALT_INDEX_KEY, 0)
    sample_data = info.get(PYSAM_SAMPLES_KEY)
    if sample_name is not None:
        named = _from_sample_format(sample_data, sample_name, alt_index)
        if named is not None:
            return named
        # INFO values describe the named sample only in a single-sample VCF.
        # With several samples they are cohort values, and a misspelled or
        # absent sample name must not turn them into a heteroplasmy level.
        if sample_data is not None and len(sample_data) > 1:
            return None

    from_info = _from_fields(info, alt_index)
    if from_info is not None:
        return from_info

    if sample_name is not None:
        return None
    return _from_sample_format(sample_data, None, alt_index)


def _from_fields(fields: dict[str, Any], alt_index: int) -> HeteroplasmyLevel | None:
    """Read heteroplasmy from AD, then AF, in an INFO or FORMAT field dict."""
    ad = fields.get("AD")
    if ad is not None:
        result = _from_allele_depths(ad, alt_index)
        if result is not None:
            return result
    af = fields.get("AF")
    if af is not None:
        return _from_allele_fraction(af, alt_index)
    return None


def _from_sample_format(
    sample_data: dict[str, Any] | None, sample_name: str | None, alt_index: int
) -> HeteroplasmyLevel | None:
    """Read heteroplasmy from one sample's FORMAT AD, then FORMAT AF."""
    if sample_data is None:
        return None
    sample_entry = _get_sample_entry(sample_data, sample_name)
    if sample_entry is None:
        return None
    return _from_fields(sample_entry, alt_index)


def _get_sample_entry(
    sample_data: dict[str, Any], sample_name: str | None
) -> dict[str, Any] | None:
    """Get the sample entry dict from _pysam_samples."""
    if not sample_data:
        return None
    if sample_name is not None:
        return sample_data.get(sample_name)
    # Fall back to first sample
    for entry in sample_data.values():
        if isinstance(entry, dict):
            return entry
    return None


def _from_allele_depths(ad: Any, alt_index: int = 0) -> HeteroplasmyLevel | None:
    """Compute heteroplasmy from allele depth values.

    AD holds the REF depth followed by one depth per ALT. ``alt_index``
    picks the ALT, so a split allele of a multi-allelic site reads its own
    depth. The fraction is that ALT's depth over REF plus that ALT.
    """
    if not hasattr(ad, "__len__") or len(ad) < alt_index + 2:
        return None

    try:
        ref_depth = int(ad[0])
        alt_depth = int(ad[alt_index + 1])
    except (TypeError, ValueError):
        return None

    if ref_depth < 0 or alt_depth < 0:
        return None

    total = ref_depth + alt_depth
    if total <= 0:
        return None

    fraction = alt_depth / total
    percentage = fraction * 100.0
    category = classify_level(percentage)

    return HeteroplasmyLevel(
        fraction=fraction,
        percentage=percentage,
        category=category,
        depth=total,
    )


def _from_allele_fraction(af: Any, alt_index: int = 0) -> HeteroplasmyLevel | None:
    """Build heteroplasmy from a pre-computed allele fraction value.

    AF may be a single float or a list with one value per ALT, from which
    ``alt_index`` picks the allele. Depth is unknown in this path, so it is
    reported as 0.
    """
    try:
        value = float(af[alt_index]) if hasattr(af, "__len__") else float(af)
    except (TypeError, ValueError, IndexError):
        return None

    if value < 0.0 or value > 1.0:
        return None

    percentage = value * 100.0
    category = classify_level(percentage)

    return HeteroplasmyLevel(
        fraction=value,
        percentage=percentage,
        category=category,
        depth=0,
    )
