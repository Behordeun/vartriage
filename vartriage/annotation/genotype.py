"""Zygosity and per-sample quality from the genotype a filter attached.

The sample extractor (``--sample``) and the inheritance filter (trio mode)
copy the named sample's FORMAT values into ``Variant.info`` under the
``sample_*`` keys below. This module turns them into the ``zygosity`` and
``quality_metrics`` fields of ``AnnotatedVariant``. A run without a named
sample leaves both fields at their defaults.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import replace
from typing import Any

from vartriage.io.vcf_parser import ALT_INDEX_KEY
from vartriage.models.variant import AnnotatedVariant, VariantQualityMetrics, Zygosity

SAMPLE_GT_KEY = "sample_gt"
SAMPLE_GQ_KEY = "sample_gq"
SAMPLE_DP_KEY = "sample_dp"
SAMPLE_AD_KEY = "sample_ad"


def zygosity_from_genotype(genotype: str, alt_index: int = 0) -> Zygosity:
    """Zygosity of one ALT allele in a VCF genotype string.

    Parameters
    ----------
    genotype : str
        Genotype as written by the filters, for example ``0/1``, ``1/1``,
        ``1`` (haploid) or ``1/2``. ``|`` phasing is accepted.
    alt_index : int
        Zero-based index of the ALT allele in its original VCF record. A
        record split into one variant per ALT sets it, because GT allele
        numbers refer to the unsplit record.

    Returns
    -------
    Zygosity
        HEMIZYGOUS for a haploid call of the allele, HOMOZYGOUS_ALT when
        every called allele is this ALT, HETEROZYGOUS when it is one of
        several different called alleles, and UNKNOWN when the genotype is
        missing, partly missing, or does not carry this ALT.
    """
    alleles = genotype.replace("|", "/").split("/")
    if not alleles or "." in alleles or not all(a.isdigit() for a in alleles):
        return Zygosity.UNKNOWN

    target = str(alt_index + 1)
    carried = alleles.count(target)
    if carried == 0:
        return Zygosity.UNKNOWN
    if len(alleles) == 1:
        return Zygosity.HEMIZYGOUS
    if carried == len(alleles):
        return Zygosity.HOMOZYGOUS_ALT
    return Zygosity.HETEROZYGOUS


def quality_metrics_from_info(
    info: Mapping[str, Any], alt_index: int = 0
) -> VariantQualityMetrics | None:
    """Per-sample depth, genotype quality and allele balance, or None.

    Depth is FORMAT DP, or the sum of AD when DP is absent. Allele balance
    is this ALT's AD divided by the sum of AD. ``is_low_confidence`` is not
    set here, since no threshold is configured for it.
    """
    allele_depths = _allele_depths(info.get(SAMPLE_AD_KEY))
    depth = _as_int(info.get(SAMPLE_DP_KEY))
    if depth is None and allele_depths is not None:
        depth = sum(allele_depths)
    genotype_quality = _as_int(info.get(SAMPLE_GQ_KEY))
    allele_balance = _allele_balance(allele_depths, alt_index)

    if depth is None and genotype_quality is None and allele_balance is None:
        return None
    return VariantQualityMetrics(
        depth=depth,
        genotype_quality=genotype_quality,
        allele_balance=allele_balance,
    )


def copy_depth_fields(sample_entry: Mapping[str, Any], info: dict[str, Any]) -> None:
    """Copy a sample's FORMAT DP and AD into ``info`` as ``sample_*`` keys.

    The filters strip the full per-sample data from ``info``, so the values
    ``quality_metrics_from_info`` reads have to be copied first.
    """
    # A VCF INFO field with the same name must not stand in for a missing
    # FORMAT value, so the keys are cleared before the sample's are copied.
    info.pop(SAMPLE_DP_KEY, None)
    info.pop(SAMPLE_AD_KEY, None)
    depth = sample_entry.get("DP")
    if depth is not None:
        info[SAMPLE_DP_KEY] = depth
    allele_depths = sample_entry.get("AD")
    if allele_depths is not None:
        info[SAMPLE_AD_KEY] = allele_depths


def attach_genotype_fields(
    annotated: Iterator[AnnotatedVariant],
) -> Iterator[AnnotatedVariant]:
    """Set zygosity and quality_metrics on variants that carry a sample GT.

    Call this only for runs that name a sample or a trio proband: the
    filters for those runs write ``sample_gt`` on every variant they keep,
    so an INFO field of the same name cannot be read as a genotype.
    quality_metrics is always set for these variants, with None values when
    the sample has no DP, GQ or AD, so it marks a variant as sample-derived.
    """
    for variant in annotated:
        info = variant.variant.info
        genotype = info.get(SAMPLE_GT_KEY)
        if not isinstance(genotype, str):
            yield variant
            continue
        alt_index = _as_int(info.get(ALT_INDEX_KEY)) or 0
        yield replace(
            variant,
            zygosity=zygosity_from_genotype(genotype, alt_index),
            quality_metrics=(
                quality_metrics_from_info(info, alt_index) or VariantQualityMetrics()
            ),
        )


def _as_int(value: object) -> int | None:
    # bool is an int subclass, and pysam never returns one for these fields.
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    return None


def _allele_depths(value: object) -> list[int] | None:
    if not isinstance(value, Sequence) or isinstance(value, str) or not value:
        return None
    depths = [_as_int(v) for v in value]
    if any(d is None for d in depths):
        return None
    return [d for d in depths if d is not None]


def _allele_balance(allele_depths: list[int] | None, alt_index: int) -> float | None:
    if allele_depths is None or len(allele_depths) <= alt_index + 1:
        return None
    total = sum(allele_depths)
    if total == 0:
        return None
    return allele_depths[alt_index + 1] / total
