"""Annotation engine with backend auto-detection.

Composes consequence assignment, gnomAD frequency lookups, and ClinVar
lookups into a batch-processing pipeline. Picks the fastest available
backend (pyranges, polars) at init time, falling back to pure-Python
when the optional deps aren't installed.
"""

from __future__ import annotations

import logging
import re as _re
from collections.abc import Iterator
from itertools import islice
from pathlib import Path
from typing import Any

from vartriage._internal.path_safety import resolve_path
from vartriage.annotation.consequence_refine import refine_coding_snv_consequence
from vartriage.models.config import AnnotationConfig
from vartriage.models.resolution import ResolutionState
from vartriage.models.variant import (
    AnnotatedVariant,
    ClinVarAssertion,
    ClinVarReviewStatus,
    FunctionalConsequence,
    PopulationFrequencies,
    ProteinChange,
    Variant,
)
from vartriage.models.warnings import MissingDataWarning
from vartriage.protocols import ClinVarDatabase, FrequencyDatabase, IntervalIndex

# Key of the SpliceAI score in a remote gnomAD population map. Matches
# vartriage.remote.gnomad.SPLICEAI_KEY; kept local so this module does not
# import the remote backend.
SPLICEAI_KEY = "spliceai_ds_max"

logger = logging.getLogger(__name__)


def _pyranges_available() -> bool:
    """Check whether pyranges is importable."""
    try:
        import pyranges  # noqa: F401

        return True
    except ImportError:
        return False


def _polars_available() -> bool:
    """Check whether polars is importable."""
    try:
        import polars  # noqa: F401

        return True
    except ImportError:
        return False


_GTF_ATTR_CACHE: dict[str, _re.Pattern[str]] = {}


def _coerce_hom_count(raw: object) -> int | None:
    """Coerce a gnomAD homozygote-count field (nhomalt / AC_Hom) to int.

    The field arrives as an int, a float, or a numeric string depending on
    the backend. A missing or unparseable value yields None so BS2 records
    the homozygote source as absent rather than firing on bad data.
    """
    if raw is None:
        return None
    if isinstance(raw, bool):
        # bool is an int subclass but a homozygote count is never a bool;
        # treat it as unparseable rather than coercing True to 1.
        return None
    if isinstance(raw, int):
        return raw
    if isinstance(raw, (float, str)):
        try:
            return int(float(raw))
        except (TypeError, ValueError):
            return None
    return None


def _extract_gtf_attr(attrs: str, key: str) -> str | None:
    """Extract a single attribute value from a GTF attributes string."""
    pattern = _GTF_ATTR_CACHE.get(key)
    if pattern is None:
        pattern = _re.compile(rf'{key}\s+"([^"]+)"')
        _GTF_ATTR_CACHE[key] = pattern
    match = pattern.search(attrs)
    return match.group(1) if match else None


class AnnotationEngine:
    """Annotates variants with consequence, frequency, and ClinVar data.

    Processes in configurable batch sizes. Picks the fastest backend
    at construction time:

    - Consequence: pyranges if available, else pure-Python sorted intervals
    - Frequency/ClinVar: polars if available, else dict-based lookups

    Parameters
    ----------
    config : AnnotationConfig
        Reference file paths and batch_size.

    Raises
    ------
    FileNotFoundError
        If a required reference file is missing.
    ValueError
        If batch_size is outside [1_000, 100_000].
    """

    def __init__(self, config: AnnotationConfig) -> None:
        self._config = config
        self._warnings: list[MissingDataWarning] = []
        self._population_lookup_failures = 0

        # Validate file paths upfront (fail-fast)
        self._validate_paths(config)

        # Initialize consequence annotator
        self._consequence_annotator: IntervalIndex = self._build_consequence_annotator(
            config.gene_annotation_path
        )

        # Attach CodonResolver for proper amino acid-level consequence calling
        if config.reference_fasta_path is not None:
            self._attach_codon_resolver(config.reference_fasta_path)

        # Initialize normalizer for consistent database lookups
        self._normalizer: object = None
        if config.reference_fasta_path is not None:
            from vartriage._internal.normalizer import VariantNormalizer

            self._normalizer = VariantNormalizer(config.reference_fasta_path)
            logger.info(
                "VariantNormalizer active: indels will be left-aligned before lookups"
            )

        # Initialize frequency database
        self._frequency_db: FrequencyDatabase | None = None
        if config.gnomad_path is not None:
            self._frequency_db = self._build_frequency_db(config.gnomad_path)

        # Initialize ClinVar database (optional)
        self._clinvar_db: ClinVarDatabase | None = self._build_clinvar_db(
            config.clinvar_path
        )

        # Mitochondrial population frequency database (HelixMTdb)
        self._helix_db = None
        try:
            from vartriage.mito.frequency import HelixMTdbDatabase

            self._helix_db = HelixMTdbDatabase()
        except Exception as exc:
            logger.debug("HelixMTdbDatabase unavailable: %s", exc)

        # Capability flags (determined once at init, not per-call hasattr)
        self._supports_batch_gene_names: bool = hasattr(
            self._consequence_annotator, "gene_names_batch"
        )
        self._supports_batch_cds: bool = hasattr(
            self._consequence_annotator, "cds_overlaps_batch"
        )

        # Build CodonResolver for pyranges backend protein change resolution.
        # For the pure-Python backend, the resolver is attached via
        # _attach_codon_resolver above; for pyranges, we build it here.
        self._pyranges_codon_resolver: Any = None
        if self._supports_batch_cds and config.reference_fasta_path is not None:
            self._pyranges_codon_resolver = self._build_pyranges_codon_resolver()

    @property
    def warnings(self) -> list[MissingDataWarning]:
        """Warnings accumulated for variants missing from references."""
        return self._warnings

    def set_frequency_db(self, db: FrequencyDatabase) -> None:
        """Replace the frequency database with an external implementation.

        Used by the pipeline to inject a remote tabix gnomAD backend
        when no local gnomAD file is available.

        Parameters
        ----------
        db : FrequencyDatabase
            Replacement frequency database (must satisfy the protocol).
        """
        self._frequency_db = db

    @property
    def has_frequency_db(self) -> bool:
        """Whether a frequency database is available."""
        return self._frequency_db is not None

    @property
    def has_population_lookup(self) -> bool:
        """Whether the frequency database returns per-population gnomAD maps.

        Only such a backend can supply ``gnomad_spliceai_ds_max``.
        """
        return self._frequency_db is not None and hasattr(
            self._frequency_db, "lookup_batch_populations"
        )

    def annotate(self, variants: Iterator[Variant]) -> Iterator[AnnotatedVariant]:
        """Annotate variants with consequence, frequency, and ClinVar data.

        Processes variants in batches of ``config.batch_size`` (default
        10,000). Each batch undergoes consequence assignment, frequency
        lookup, and ClinVar lookup via the Protocol interfaces selected
        at construction time.

        Parameters
        ----------
        variants : Iterator[Variant]
            Input stream of raw variants.

        Yields
        ------
        AnnotatedVariant
            Variants enriched with functional consequence, allele
            frequency, and ClinVar clinical significance.
        """
        batch_size = self._config.batch_size
        self._population_lookup_failures = 0

        while True:
            batch = list(islice(variants, batch_size))
            if not batch:
                break

            yield from self._annotate_batch(batch)

        if self._population_lookup_failures:
            logger.warning(
                "%d variants have no gnomAD population frequencies because the "
                "remote lookup failed or the release has no file for their "
                "chromosome. PM2 is withheld for them and BA1/BS1 use the global "
                "frequency; rerun to query failed lookups again.",
                self._population_lookup_failures,
            )

    def _annotate_batch(self, batch: list[Variant]) -> list[AnnotatedVariant]:
        """Run consequence + frequency + ClinVar on a single batch."""
        # Consequence assignment (uses original coordinates for overlap)
        consequences = self._consequence_annotator.assign_batch(batch)

        # Refine coding SNVs from their resolved codon so a stop-gain reads
        # as NONSENSE (and a same-amino-acid change as SYNONYMOUS) instead of
        # the interval backend's base "coding SNV -> missense" call.
        consequences = self._refine_snv_consequences(batch, consequences)

        # Gene name + protein change extraction via overlap queries
        gene_names, protein_changes = self._extract_gene_and_protein(batch)

        # Normalize coordinates for database lookups (gnomAD, ClinVar)
        # Consequence calling uses original coords (GTF overlap is position-based)
        # but frequency/ClinVar lookups need normalized coords for matching
        variant_keys = [(v.chrom, v.pos, v.ref, v.alt) for v in batch]
        if self._normalizer is not None:
            variant_keys = [
                self._normalizer.normalize(c, p, r, a)  # type: ignore[attr-defined]
                for c, p, r, a in variant_keys
            ]

        # Per-population frequencies, when the backend can provide them. This
        # lets BA1/BS1/PM2 reason about a variant common in one ancestry but
        # globally rare, instead of only the single global number.
        population_frequencies, gnomad_spliceai, population_states = (
            self._lookup_population_frequencies(variant_keys)
        )

        frequency_consulted = self._frequency_db is not None
        frequencies: list[float | None]
        freq_states: list[ResolutionState | None]

        if frequency_consulted and self._frequency_db is not None:
            if self._serves_global_from_populations():
                # The population map carries the global AF of the same gnomAD
                # record, with the same genomes fallback, so one remote range
                # fetch serves both lookups. A separate global lookup would
                # fetch every range again and, during an outage, repeat the
                # deferred retry waits.
                frequencies = [
                    pop.global_af if pop is not None else None
                    for pop in population_frequencies
                ]
                freq_states = list(population_states)
                self._fill_failed_from_global_cache(
                    variant_keys, frequencies, freq_states
                )
            elif hasattr(self._frequency_db, "lookup_batch_resolutions"):
                resolutions = self._frequency_db.lookup_batch_resolutions(variant_keys)
                frequencies = [res.value for res in resolutions]
                freq_states = [res.state for res in resolutions]
            else:
                frequencies = self._frequency_db.lookup_batch(variant_keys)
                freq_states = [
                    ResolutionState.FOUND
                    if f is not None
                    else ResolutionState.LOOKUP_FAILED
                    for f in frequencies
                ]
        else:
            frequencies = [None] * len(batch)
            freq_states = [None] * len(batch)

        # Mitochondrial frequency fallback for chrM variants
        from vartriage.mito.genetic_code import is_mitochondrial

        if self._helix_db is not None:
            for i, variant in enumerate(batch):
                if is_mitochondrial(variant.chrom) and frequencies[i] is None:
                    mt_af = self._helix_db.get_af(variant.pos, variant.ref, variant.alt)
                    if mt_af is not None:
                        frequencies[i] = mt_af
                        freq_states[i] = ResolutionState.FOUND
                    else:
                        freq_states[i] = ResolutionState.CONFIRMED_ABSENT
                    # gnomAD has no mitochondrial file, so its population
                    # lookup is not the source for this variant.
                    population_states[i] = None

        # ClinVar lookup
        clinvar_assertions: list[ClinVarAssertion | None] = []
        if self._clinvar_db is not None:
            clinvar_assertions = self._clinvar_db.lookup_batch(variant_keys)
        else:
            clinvar_assertions = [None] * len(batch)

        # ClinVar review status, when the backend exposes the extended column.
        # Backends loading only the basic (chrom,pos,ref,alt,significance)
        # format leave every entry None, so PP5 keeps its single-assertion
        # behavior unchanged.
        review_statuses = self._lookup_review_statuses(variant_keys)

        # Compose results
        results: list[AnnotatedVariant] = []
        for i, variant in enumerate(batch):
            freq = frequencies[i]
            state = freq_states[i]
            clinvar = clinvar_assertions[i]

            frequency_unknown = state is ResolutionState.CONFIRMED_ABSENT
            clinvar_unknown = clinvar is None

            # Emit warnings for missing data only when databases were consulted
            if frequency_consulted:
                if state is ResolutionState.CONFIRMED_ABSENT:
                    self._warnings.append(
                        MissingDataWarning(
                            chrom=variant.chrom,
                            pos=variant.pos,
                            ref=variant.ref,
                            alt=variant.alt,
                            source="gnomAD",
                            reason="not_found",
                        )
                    )
                elif state is ResolutionState.LOOKUP_FAILED:
                    self._warnings.append(
                        MissingDataWarning(
                            chrom=variant.chrom,
                            pos=variant.pos,
                            ref=variant.ref,
                            alt=variant.alt,
                            source="gnomAD",
                            reason="lookup_failed",
                        )
                    )

            if population_states[i] is ResolutionState.LOOKUP_FAILED:
                self._population_lookup_failures += 1
                self._warnings.append(
                    MissingDataWarning(
                        chrom=variant.chrom,
                        pos=variant.pos,
                        ref=variant.ref,
                        alt=variant.alt,
                        source="gnomAD_populations",
                        reason="lookup_failed",
                    )
                )

            if clinvar_unknown and self._clinvar_db is not None:
                self._warnings.append(
                    MissingDataWarning(
                        chrom=variant.chrom,
                        pos=variant.pos,
                        ref=variant.ref,
                        alt=variant.alt,
                        source="ClinVar",
                        reason="not_found",
                    )
                )

            results.append(
                AnnotatedVariant(
                    variant=variant,
                    consequence=consequences[i],
                    allele_frequency=freq,
                    clinvar_assertion=clinvar,
                    clinvar_review_status=review_statuses[i],
                    frequency_unknown=frequency_unknown,
                    clinvar_unknown=clinvar_unknown,
                    gene_name=gene_names[i],
                    protein_change=protein_changes[i],
                    population_frequencies=population_frequencies[i],
                    frequency_state=state,
                    population_frequency_state=population_states[i],
                    gnomad_spliceai_ds_max=gnomad_spliceai[i],
                )
            )

        return results

    def _serves_global_from_populations(self) -> bool:
        """Whether the global AF can come from the per-population lookup.

        Requires both population methods: ``_lookup_population_frequencies``
        reads results only from a backend exposing ``lookup_batch_populations``,
        and the lookup states only from ``lookup_batch_population_resolutions``.
        """
        db = self._frequency_db
        return hasattr(db, "lookup_batch_populations") and hasattr(
            db, "lookup_batch_population_resolutions"
        )

    def _fill_failed_from_global_cache(
        self,
        variant_keys: list[tuple[str, int, str, str]],
        frequencies: list[float | None],
        freq_states: list[ResolutionState | None],
    ) -> None:
        """Use cached global results where the population lookup failed.

        The global-frequency cache can hold a result the population cache does
        not, for example one written before the population cache id changed.
        Reading it needs no remote query, so a failed range is still fetched
        only once. Updates both lists in place.
        """
        db = self._frequency_db
        if db is None or not hasattr(db, "lookup_batch_cached_resolutions"):
            return
        failed = [
            i
            for i, state in enumerate(freq_states)
            if state is ResolutionState.LOOKUP_FAILED
        ]
        if not failed:
            return
        cached = db.lookup_batch_cached_resolutions([variant_keys[i] for i in failed])
        for i, res in zip(failed, cached, strict=True):
            if res is not None:
                frequencies[i] = res.value
                freq_states[i] = res.state

    def _lookup_population_frequencies(
        self, variant_keys: list[tuple[str, int, str, str]]
    ) -> tuple[
        list[PopulationFrequencies | None],
        list[float | None],
        list[ResolutionState | None],
    ]:
        """Fetch per-population frequencies when the backend supports them.

        Backends that only expose the global lookup (polars, dict) leave
        every entry None, so the classifier falls back to the global AF as
        before. A backend exposing lookup_batch_populations returns a map
        per variant of the global AF plus each ancestry-group AF, mapped
        here onto PopulationFrequencies.

        Returns the population frequencies and, positionally, the SpliceAI
        maximum delta score carried on the same gnomAD record (None when
        absent). The score is not a frequency; it rides along because the
        same record supplies it.

        The third list holds each lookup's outcome when the backend reports
        one (``lookup_batch_population_resolutions``), else None, so a failed
        remote query is not read as "absent from gnomAD".
        """
        empty: list[PopulationFrequencies | None] = [None] * len(variant_keys)
        no_scores: list[float | None] = [None] * len(variant_keys)
        states: list[ResolutionState | None] = [None] * len(variant_keys)
        db = self._frequency_db
        if db is None or not hasattr(db, "lookup_batch_populations"):
            return empty, no_scores, states

        maps: list[dict[str, float] | None]
        if hasattr(db, "lookup_batch_population_resolutions"):
            resolutions = db.lookup_batch_population_resolutions(variant_keys)
            maps = [res.value for res in resolutions]
            states = [res.state for res in resolutions]
        else:
            maps = db.lookup_batch_populations(variant_keys)
        result: list[PopulationFrequencies | None] = []
        spliceai: list[float | None] = []
        for af_map in maps:
            spliceai.append(af_map.get(SPLICEAI_KEY) if af_map else None)
            if not af_map:
                result.append(None)
                continue
            result.append(
                PopulationFrequencies(
                    global_af=af_map.get("AF"),
                    afr=af_map.get("AF_afr"),
                    amr=af_map.get("AF_amr"),
                    asj=af_map.get("AF_asj"),
                    eas=af_map.get("AF_eas"),
                    fin=af_map.get("AF_fin"),
                    nfe=af_map.get("AF_nfe"),
                    sas=af_map.get("AF_sas"),
                    hom_count=_coerce_hom_count(af_map.get("nhomalt")),
                )
            )
        return result, spliceai, states

    def _lookup_review_statuses(
        self, variant_keys: list[tuple[str, int, str, str]]
    ) -> list[ClinVarReviewStatus | None]:
        """Fetch ClinVar review status when the backend exposes it.

        The shipped ClinVar backends return a status for records of a TSV
        whose header names a ``review_status`` column, and None otherwise.
        A backend without ``lookup_batch_review_status`` leaves every entry
        None. With no status, PP5 keeps its single-assertion Supporting
        strength.
        """
        empty: list[ClinVarReviewStatus | None] = [None] * len(variant_keys)
        db = self._clinvar_db
        if db is None or not hasattr(db, "lookup_batch_review_status"):
            return empty
        statuses: list[ClinVarReviewStatus | None] = db.lookup_batch_review_status(
            variant_keys
        )
        return statuses

    def _extract_gene_and_protein(
        self, batch: list[Variant]
    ) -> tuple[list[str | None], list[ProteinChange | None]]:
        """Extract gene names and protein changes for a batch of variants.

        Uses the vectorized gene_names_batch() when available (pyranges
        backend) for O(1) bulk join instead of per-variant overlap queries.
        For protein changes, uses batched CDS overlap detection + CodonResolver
        on just the CDS-overlapping variants.

        Falls back to per-variant overlap() only for backends without
        vectorized methods (pure-Python SortedArrayIntervalIndex).

        Parameters
        ----------
        batch : list[Variant]
            Variants to look up.

        Returns
        -------
        tuple[list[Optional[str]], list[Optional[ProteinChange]]]
            Gene names and protein changes positionally matched to the batch.
        """
        # Fast path: use vectorized gene_names_batch when available
        # (pyranges backend). This does ONE interval join for the whole
        # batch instead of N individual joins.
        if self._supports_batch_gene_names:
            fast_gene_names = self._consequence_annotator.gene_names_batch(batch)  # type: ignore[attr-defined]

            # Protein changes: use batched CDS overlap + CodonResolver
            fast_protein_changes = self._resolve_protein_changes_batched(batch)

            # If a protein change was found, override gene_name with the
            # gene from the transcript that produced it (consistency rule)
            for i, pc in enumerate(fast_protein_changes):
                if pc is not None:
                    fast_gene_names[i] = pc.gene_name

            return fast_gene_names, fast_protein_changes

        # Slow path: per-variant overlap (pure-Python backend with codon resolver)
        gene_names: list[str | None] = []
        protein_changes: list[ProteinChange | None] = []

        for variant in batch:
            overlaps = self._consequence_annotator.overlap(
                chrom=variant.chrom,
                pos=variant.pos,
                ref=variant.ref,
                alt=variant.alt,
            )
            if not overlaps:
                gene_names.append(None)
                protein_changes.append(None)
                continue

            protein_change = self._first_nonsynonymous_protein_change(overlaps)
            if protein_change is not None:
                gene_names.append(protein_change.gene_name)
            else:
                gene_names.append(overlaps[0].get("gene_name"))
            protein_changes.append(protein_change)

        return gene_names, protein_changes

    def _resolve_protein_changes_batched(
        self, batch: list[Variant]
    ) -> list[ProteinChange | None]:
        """Resolve protein changes using batched CDS detection + CodonResolver.

        Steps:
        1. Use cds_overlaps_batch() for ONE bulk interval join to find
           which variants overlap CDS regions and their transcript IDs.
        2. For only those variants (typically <5% of a chr22 VCF), call
           CodonResolver.resolve() to get the amino acid change.

        If no reference FASTA is configured (no CodonResolver available),
        returns all None (protein changes cannot be determined without
        a reference genome).
        """
        protein_changes: list[ProteinChange | None] = [None] * len(batch)

        if not self._supports_batch_cds or self._pyranges_codon_resolver is None:
            return protein_changes

        # Step 1: batched CDS overlap detection (one bulk join)
        cds_overlaps = self._consequence_annotator.cds_overlaps_batch(batch)  # type: ignore[attr-defined]

        # Step 2: resolve protein changes only for CDS-overlapping variants
        for i, transcript_ids in enumerate(cds_overlaps):
            if not transcript_ids:
                continue

            variant = batch[i]
            # Only resolve SNVs (CodonResolver handles single-base substitutions)
            if len(variant.ref) != 1 or len(variant.alt) != 1:
                continue

            # Try each overlapping transcript until we get a non-synonymous change
            for tid in transcript_ids:
                ctx = self._pyranges_codon_resolver.resolve(
                    chrom=variant.chrom,
                    pos=variant.pos,
                    ref=variant.ref,
                    alt=variant.alt,
                    transcript_id=tid,
                )
                if ctx is not None and not ctx.is_synonymous:
                    protein_changes[i] = ProteinChange(
                        gene_name=ctx.gene_name,
                        position=ctx.codon_index + 1,
                        reference_aa=ctx.reference_aa,
                        altered_aa=ctx.altered_aa,
                    )
                    break

        return protein_changes

    def _refine_snv_consequences(
        self,
        batch: list[Variant],
        consequences: list[FunctionalConsequence],
    ) -> list[FunctionalConsequence]:
        """Refine coding-SNV consequences from resolved codons.

        The interval backends call every coding SNV missense. For each such
        SNV this resolves the codon (via the pyranges CodonResolver, or via
        the codon context the pure-Python backend attaches to overlaps) and
        upgrades the consequence to NONSENSE, STOP_LOSS, or SYNONYMOUS when
        the amino acid change warrants it. Non-SNVs and non-coding calls are
        left untouched, and a variant whose codon cannot be resolved keeps
        its base call.
        """
        refined = list(consequences)

        coding_snv_indices = [
            i
            for i, v in enumerate(batch)
            if len(v.ref) == 1
            and len(v.alt) == 1
            and consequences[i]
            in (
                FunctionalConsequence.MISSENSE,
                FunctionalConsequence.SYNONYMOUS,
            )
        ]
        if not coding_snv_indices:
            return refined

        # Pyranges backend: resolve via the dedicated CodonResolver keyed on
        # the CDS-overlapping transcripts.
        if self._supports_batch_cds and self._pyranges_codon_resolver is not None:
            cds_overlaps = self._consequence_annotator.cds_overlaps_batch(batch)  # type: ignore[attr-defined]
            for i in coding_snv_indices:
                ctx = self._best_codon_context(batch[i], cds_overlaps[i])
                refined[i] = refine_coding_snv_consequence(consequences[i], ctx)
            return refined

        # Pure-Python backend: the codon context rides along on the overlap
        # records already produced by the interval index.
        for i in coding_snv_indices:
            variant = batch[i]
            overlaps = self._consequence_annotator.overlap(
                chrom=variant.chrom,
                pos=variant.pos,
                ref=variant.ref,
                alt=variant.alt,
            )
            ctx = next(
                (o.get("codon_context") for o in overlaps if o.get("codon_context")),
                None,
            )
            refined[i] = refine_coding_snv_consequence(consequences[i], ctx)

        return refined

    def _best_codon_context(self, variant: Variant, transcript_ids: list[str]) -> Any:
        """Resolve a codon context for a coding SNV via the pyranges resolver.

        Prefers a nonsense or otherwise non-synonymous result across the
        overlapping transcripts, so a stop-gain in any transcript is not
        masked by a synonymous call in another.
        """
        best: Any = None
        for tid in transcript_ids:
            ctx = self._pyranges_codon_resolver.resolve(
                chrom=variant.chrom,
                pos=variant.pos,
                ref=variant.ref,
                alt=variant.alt,
                transcript_id=tid,
            )
            if ctx is None:
                continue
            if ctx.is_nonsense:
                return ctx
            if best is None or (best.is_synonymous and not ctx.is_synonymous):
                best = ctx
        return best

    def _build_pyranges_codon_resolver(self) -> Any:
        """Build a CodonResolver for the pyranges backend path.
        Called once at init time. Returns None if construction fails.
        """
        try:
            if self._config.gene_annotation_path is None:
                logger.info("No gene annotation path, skipping CodonResolver")
                return None

            from vartriage._internal.text_files import open_text
            from vartriage.annotation.codon_resolver import CodonResolver
            from vartriage.annotation.transcript_index import TranscriptCDSIndex

            # Build transcript index by parsing CDS features from GTF
            transcript_index = TranscriptCDSIndex()
            gtf_path = self._config.gene_annotation_path

            with open_text(gtf_path) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9 or parts[2] != "CDS":
                        continue

                    chrom = parts[0]
                    start = int(parts[3]) - 1  # GTF is 1-based
                    end = int(parts[4])  # GTF end is inclusive, convert to exclusive
                    strand = parts[6]
                    try:
                        frame = int(parts[7]) if parts[7] != "." else 0
                    except ValueError:
                        frame = 0

                    # Parse attributes for gene_name and transcript_id
                    attrs = parts[8]
                    gene_name = _extract_gtf_attr(attrs, "gene_name")
                    transcript_id = _extract_gtf_attr(attrs, "transcript_id")
                    if not transcript_id:
                        continue

                    transcript_index.add_cds_exon(
                        transcript_id=transcript_id,
                        gene_name=gene_name or "unknown",
                        chrom=chrom,
                        start=start,
                        end=end,
                        strand=strand,
                        frame=frame,
                    )

            transcript_index.finalize()

            resolver = CodonResolver(
                self._config.reference_fasta_path,  # type: ignore[arg-type]
                transcript_index,
            )
            logger.info(
                "CodonResolver created for pyranges backend (FASTA: %s)",
                self._config.reference_fasta_path,
            )
            return resolver
        except Exception as exc:
            logger.warning(
                "Could not create CodonResolver for pyranges backend: %s", exc
            )
            return None

    @staticmethod
    def _first_nonsynonymous_protein_change(
        overlaps: list[dict[str, Any]],
    ) -> ProteinChange | None:
        """Extract ProteinChange from the first non-synonymous codon context."""
        for overlap in overlaps:
            ctx = overlap.get("codon_context")
            if ctx is None or ctx.is_synonymous:
                continue
            return ProteinChange(
                gene_name=ctx.gene_name,
                position=ctx.codon_index + 1,
                reference_aa=ctx.reference_aa,
                altered_aa=ctx.altered_aa,
            )
        return None

    def _extract_gene_names(self, batch: list[Variant]) -> list[str | None]:
        """Extract gene names for a batch of variants.

        Delegates to _extract_gene_and_protein for consistency.
        """
        gene_names, _ = self._extract_gene_and_protein(batch)
        return gene_names

    def _validate_paths(self, config: AnnotationConfig) -> None:
        """Fail fast if any required reference file is missing."""
        if not config.gene_annotation_path.exists():
            raise FileNotFoundError(
                f"Gene annotation file not found: {config.gene_annotation_path}"
            )

        if config.gnomad_path is not None and not config.gnomad_path.exists():
            raise FileNotFoundError(
                f"gnomAD reference file not found: {config.gnomad_path}"
            )

        if config.clinvar_path is not None and not config.clinvar_path.exists():
            raise FileNotFoundError(
                f"ClinVar reference file not found: {config.clinvar_path}"
            )

        if config.reference_fasta_path is not None:
            if not config.reference_fasta_path.exists():
                raise FileNotFoundError(
                    f"Reference FASTA not found: {config.reference_fasta_path}"
                )
            fai_path = Path(str(config.reference_fasta_path) + ".fai")
            if not fai_path.exists():
                raise FileNotFoundError(
                    f"FASTA index (.fai) not found: {fai_path}. "
                    f"Run 'samtools faidx {config.reference_fasta_path}' to create it."
                )

    def _build_consequence_annotator(self, annotation_path: Path) -> IntervalIndex:
        """Pick the best consequence annotator available.

        Tries pyranges first, falls back to the pure-Python interval tree.

        Parameters
        ----------
        annotation_path : Path
            GTF/GFF gene annotation file.

        Returns
        -------
        IntervalIndex
            Loaded consequence annotator.
        """
        annotation_path = resolve_path(annotation_path)
        if _pyranges_available():
            try:
                from vartriage.annotation.consequence_pyranges import (
                    PyRangesConsequenceAnnotator,
                )

                logger.info("Using pyranges backend for consequence annotation")
                return PyRangesConsequenceAnnotator(annotation_path)
            except Exception as exc:
                logger.warning(
                    "pyranges backend failed, falling back to pure-Python: %s",
                    exc,
                )

        from vartriage.annotation.consequence import ConsequenceAnnotator

        logger.info("Using pure-Python backend for consequence annotation")
        return ConsequenceAnnotator(annotation_path)

    def _attach_codon_resolver(self, fasta_path: Path) -> None:
        """Create and attach a CodonResolver for proper consequence calling.

        Only works with the pure-Python SortedArrayIntervalIndex backend
        (which exposes set_codon_resolver). The pyranges backend handles
        consequence differently and doesn't need this.
        """
        annotator = self._consequence_annotator
        if not hasattr(annotator, "set_codon_resolver"):
            logger.info(
                "Codon resolver not supported by %s backend, using positional heuristic",
                type(annotator).__name__,
            )
            return

        transcript_index = getattr(annotator, "transcript_index", None)
        if transcript_index is None:
            logger.warning("No TranscriptCDSIndex available, skipping codon resolution")
            return

        from vartriage.annotation.codon_resolver import CodonResolver

        resolver = CodonResolver(fasta_path, transcript_index)
        annotator.set_codon_resolver(resolver)
        logger.info("CodonResolver attached: using FASTA-backed consequence calling")

    def _build_frequency_db(self, gnomad_path: Path) -> FrequencyDatabase:
        """Pick the best frequency database available (see build_frequency_db)."""
        return build_frequency_db(gnomad_path)

    def _build_clinvar_db(self, clinvar_path: Path | None) -> ClinVarDatabase | None:
        """Pick the best ClinVar backend, or None (see build_clinvar_db)."""
        return build_clinvar_db(clinvar_path)


def build_frequency_db(gnomad_path: Path) -> FrequencyDatabase:
    """Pick the best frequency database available.

    Selects backend based on file extension:
    - .vcf.bgz / .vcf.gz → tabix VCF backend (on-the-fly queries)
    - .tsv / .tsv.gz → polars if available, otherwise pure-Python dict

    Parameters
    ----------
    gnomad_path : Path
        gnomAD reference file (VCF or TSV).

    Returns
    -------
    FrequencyDatabase
        Loaded frequency database.
    """
    gnomad_name = gnomad_path.name
    if gnomad_name.endswith((".vcf.bgz", ".vcf.gz")):
        from vartriage.annotation.frequency_tabix import TabixFrequencyDatabase

        logger.info("Using tabix VCF backend for frequency lookup")
        freq_db: FrequencyDatabase = TabixFrequencyDatabase()
        freq_db.load(gnomad_path)
        return freq_db

    if _polars_available():
        try:
            from vartriage.annotation.frequency_polars import (
                PolarsFrequencyDatabase,
            )

            logger.info("Using polars backend for frequency lookup")
            polars_db: FrequencyDatabase = PolarsFrequencyDatabase()
            polars_db.load(gnomad_path)
            return polars_db
        except Exception as exc:
            logger.warning(
                "polars frequency backend failed, falling back to pure-Python: %s",
                exc,
            )

    from vartriage.annotation.frequency import DictFrequencyDatabase

    logger.info("Using pure-Python backend for frequency lookup")
    freq_db = DictFrequencyDatabase()
    freq_db.load(gnomad_path)
    return freq_db


def build_clinvar_db(clinvar_path: Path | None) -> ClinVarDatabase | None:
    """Pick the best ClinVar backend, or None if no path given.

    Parameters
    ----------
    clinvar_path : Optional[Path]
        ClinVar reference file, or None to skip.

    Returns
    -------
    Optional[ClinVarDatabase]
        Loaded ClinVar database, or None.
    """
    if clinvar_path is None:
        return None

    if _polars_available():
        try:
            from vartriage.annotation.clinvar_polars import PolarsClinVarDatabase

            logger.info("Using polars backend for ClinVar lookup")
            clinvar_db: ClinVarDatabase = PolarsClinVarDatabase()
            clinvar_db.load(clinvar_path)
            return clinvar_db
        except Exception as exc:
            logger.warning(
                "polars ClinVar backend failed, falling back to pure-Python: %s",
                exc,
            )

    from vartriage.annotation.clinvar import DictClinVarDatabase

    logger.info("Using pure-Python backend for ClinVar lookup")
    clinvar_db = DictClinVarDatabase()
    clinvar_db.load(clinvar_path)
    return clinvar_db
