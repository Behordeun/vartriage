"""Fill reference paths from installed bundles.

The CLI, the cohort runner and ``Pipeline`` all accept ``use_bundles``. This
module holds the one mapping from reference slot to bundle name, so the three
entry points resolve the same files.
"""

from __future__ import annotations

import logging
from dataclasses import replace
from pathlib import Path

from vartriage.bundle.storage import BundleStorage
from vartriage.models.config import (
    SUPPORTED_GENOME_BUILDS,
    AnnotationConfig,
    PipelineConfig,
)

logger = logging.getLogger(__name__)

# Reference slot -> bundle name in the bundle registry.
BUNDLE_NAMES: dict[str, str] = {
    "gene_annotation": "gencode",
    "gnomad": "gnomad-exomes-chr22",
    "clinvar": "clinvar",
    "cadd_scores": "cadd",
    "revel_scores": "revel",
    "spliceai_scores": "spliceai",
}


def resolve_bundle_paths(
    paths: dict[str, Path | None],
    genome_build: str,
    *,
    storage: BundleStorage | None = None,
    warn_missing: bool = False,
) -> dict[str, Path | None]:
    """Return ``paths`` with empty slots filled from installed bundles.

    Parameters
    ----------
    paths : dict[str, Path | None]
        Reference paths keyed by slots from ``BUNDLE_NAMES``. Only the slots
        present are resolved, and a slot that already has a path keeps it.
    genome_build : str
        Assembly whose bundles are used, ``grch37`` or ``grch38``.
    storage : BundleStorage | None
        Bundle storage to read from. Defaults to the user's bundle directory.
    warn_missing : bool
        Log a warning for each empty slot whose bundle is not installed.

    Returns
    -------
    dict[str, Path | None]
        A new dict; the input is not modified.

    Raises
    ------
    ValueError
        If ``genome_build`` is not a supported assembly.
    """
    validate_genome_build(genome_build)
    bundle_storage = storage if storage is not None else BundleStorage()
    resolved = dict(paths)
    for slot, bundle_name in BUNDLE_NAMES.items():
        if slot not in resolved or resolved[slot] is not None:
            continue
        bundle_path = bundle_storage.resolve_path(genome_build, bundle_name)
        if bundle_path is not None:
            resolved[slot] = bundle_path
        elif warn_missing:
            logger.warning(
                "Bundle '%s' for reference '%s' not installed; "
                "this annotation source will be unavailable. "
                "Install with: vartriage bundle download --bundle %s",
                bundle_name,
                slot,
                bundle_name,
            )
    return resolved


def validate_genome_build(genome_build: str) -> None:
    """Raise ValueError unless ``genome_build`` is a supported assembly."""
    if genome_build not in SUPPORTED_GENOME_BUILDS:
        raise ValueError(
            f"genome_build must be one of {sorted(SUPPORTED_GENOME_BUILDS)}, "
            f"got {genome_build!r}"
        )


def apply_bundles(
    config: PipelineConfig, *, storage: BundleStorage | None = None
) -> PipelineConfig:
    """Fill a pipeline config's empty reference paths from installed bundles.

    Returns ``config`` unchanged when ``use_bundles`` is False. Paths already
    set in ``annotation`` or ``prioritization`` are kept. When ``annotation``
    is None and a GENCODE bundle is installed, an ``AnnotationConfig`` is
    built from the bundled GENCODE, gnomAD and ClinVar files. Without a
    GENCODE bundle, gnomAD and ClinVar bundles cannot be used, because
    annotation needs a gene annotation file.
    """
    if not config.use_bundles:
        return config

    annotation = config.annotation
    prioritization = config.prioritization
    slots: dict[str, Path | None] = {
        "gene_annotation": annotation.gene_annotation_path if annotation else None,
        "gnomad": annotation.gnomad_path if annotation else None,
        "clinvar": annotation.clinvar_path if annotation else None,
        "cadd_scores": prioritization.cadd_scores_path,
        "revel_scores": prioritization.revel_scores_path,
    }
    # A configured SpliceAI database excludes a SpliceAI score table, so the
    # bundle is not looked up (or checksummed) at all.
    if prioritization.spliceai_db_path is None:
        slots["spliceai_scores"] = prioritization.spliceai_scores_path
    paths = resolve_bundle_paths(
        slots, config.genome_build, storage=storage, warn_missing=True
    )

    gene_annotation = paths["gene_annotation"]
    if annotation is not None:
        annotation = replace(
            annotation, gnomad_path=paths["gnomad"], clinvar_path=paths["clinvar"]
        )
    elif gene_annotation is not None:
        annotation = AnnotationConfig(
            gene_annotation_path=gene_annotation,
            gnomad_path=paths["gnomad"],
            clinvar_path=paths["clinvar"],
        )

    spliceai_scores = paths.get("spliceai_scores", prioritization.spliceai_scores_path)
    prioritization = replace(
        prioritization,
        cadd_scores_path=paths["cadd_scores"],
        revel_scores_path=paths["revel_scores"],
        spliceai_scores_path=spliceai_scores,
    )
    return replace(config, annotation=annotation, prioritization=prioritization)
