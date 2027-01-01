"""Gene knowledge annotator stage for the pipeline.

Sits between the AnnotationEngine and PrioritizationEngine. Enriches
each AnnotatedVariant with gene-level context (disease associations,
constraint, actionability, phenotype match score). Optionally filters
by inheritance mode and actionability.

Also provides score boosting via boost_scores() for the prioritization
stage.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from dataclasses import replace
from itertools import islice

from vartriage.knowledge.config import KnowledgeBaseConfig
from vartriage.knowledge.registry import (
    GeneKnowledgeRegistry,
    apply_phenotype_boost,
    phenotype_adjusted_rank,
)
from vartriage.models.config import PrioritizationConfig
from vartriage.models.variant import AnnotatedVariant, ScoredVariant

logger = logging.getLogger(__name__)


# Matches the PrioritizationConfig default, so a caller that does not pass
# the engine's batch size still re-ranks along the default engine batches.
_DEFAULT_BATCH_SIZE = PrioritizationConfig.batch_size


def _boosted_score_sort_key(variant: ScoredVariant) -> tuple[int, float]:
    """Sort key for descending phenotype-adjusted rank, missing ranks last."""
    score = phenotype_adjusted_rank(variant)
    if score is None:
        return (1, 0.0)
    return (0, -score)


class GeneKnowledgeAnnotator:
    """Enrich AnnotatedVariants with gene-disease linkage context.

    Processes a stream of AnnotatedVariants and attaches a GeneContext
    to each. Filters by inheritance mode and actionability when configured.
    Provides phenotype score boosting for the prioritization stage.

    Parameters
    ----------
    config : KnowledgeBaseConfig
        Knowledge base configuration with data dir, HPO terms,
        inheritance mode filter, and actionable flag.
    """

    def __init__(self, config: KnowledgeBaseConfig) -> None:
        self._registry = GeneKnowledgeRegistry(config)
        self._inheritance_mode: str | None = config.inheritance_mode
        self._flag_actionable: bool = config.flag_actionable
        self._filter_actionable: bool = config.filter_actionable

    @property
    def registry(self) -> GeneKnowledgeRegistry:
        """Access the underlying gene knowledge registry."""
        return self._registry

    def annotate(
        self, variants: Iterator[AnnotatedVariant]
    ) -> Iterator[AnnotatedVariant]:
        """Attach gene context to each variant in the stream.

        Filtering order:
        1. Inheritance mode check (cheap OMIM lookup, avoids full context build)
        2. Build gene context (registry lookup + phenotype overlap)
        3. Actionability filter (when filter_actionable is set)

        Intergenic variants (gene_name=None) pass through all filters.

        Parameters
        ----------
        variants : Iterator[AnnotatedVariant]
            Input stream of annotated variants (gene_name already resolved).

        Yields
        ------
        AnnotatedVariant
            Variants with gene_context field populated.
        """
        for variant in variants:
            gene_symbol = variant.gene_name

            # Inheritance mode filter runs first to skip context build
            if self._inheritance_mode is not None and gene_symbol is not None:
                gene_modes = self._registry.omim.get_inheritance_modes(gene_symbol)
                if gene_modes and self._inheritance_mode not in gene_modes:
                    continue

            gene_context = self._registry.build_gene_context(gene_symbol)

            # Actionability filter: when filter_actionable is set, only
            # yield variants in actionable genes (intergenic passes through)
            if (
                self._filter_actionable
                and gene_symbol is not None
                and not gene_context.is_actionable
            ):
                continue

            yield replace(variant, gene_context=gene_context)

    def boost_scores(
        self,
        scored: Iterator[ScoredVariant],
        batch_size: int = _DEFAULT_BATCH_SIZE,
    ) -> Iterator[ScoredVariant]:
        """Apply the phenotype boost and rank variants by the boosted score.

        Multiplies prioritization_score by (1 + phenotype_match_score).
        Variants without gene_context or with zero overlap keep their
        score. composite_rank keeps the unboosted score, so a report shows
        both values.

        The prioritization engine emits variants in batches, each sorted by
        composite_rank. This method reads the same batches and, when any
        variant in a batch was boosted, re-sorts it by the phenotype-adjusted
        composite rank (see phenotype_adjusted_rank), descending with missing
        ranks last. The sort is stable, and a batch with no boosted variant
        passes through unchanged.

        Parameters
        ----------
        scored : Iterator[ScoredVariant]
            Scored variants from the prioritization engine.
        batch_size : int
            The prioritization engine's batch size, by default the
            PrioritizationConfig default. The engine scores one output per
            input variant, so batches of this size line up with the
            engine's sorted batches.

        Yields
        ------
        ScoredVariant
            Variants with boosted prioritization_score where applicable,
            in phenotype-adjusted rank order within each batch.
        """
        while True:
            batch = list(islice(scored, batch_size))
            if not batch:
                return
            yield from self._boost_batch(batch)

    def _boost_batch(self, batch: list[ScoredVariant]) -> list[ScoredVariant]:
        is_any_boosted = False
        for i, variant in enumerate(batch):
            ctx = variant.annotated.gene_context
            if ctx is None or ctx.phenotype_match_score == 0.0:
                continue
            boosted = apply_phenotype_boost(
                variant.prioritization_score, ctx.phenotype_match_score
            )
            batch[i] = replace(variant, prioritization_score=boosted)
            is_any_boosted = True

        if is_any_boosted:
            batch.sort(key=_boosted_score_sort_key)
        return batch
