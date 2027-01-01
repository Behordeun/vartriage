"""Functional consequence assignment using pyranges for vectorized overlaps.

Optimized backend for consequence assignment using pyranges vectorized
genomic interval overlap queries. Activated automatically when pyranges
is installed; otherwise falls back to SortedArrayIntervalIndex.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from vartriage.io.exceptions import ReferenceFileError
from vartriage.models.variant import (
    CONSEQUENCE_SEVERITY_ORDER,
    FunctionalConsequence,
    Variant,
)

logger = logging.getLogger(__name__)

# The cache holds the slimmed frames; a new tag keeps a cache written with
# every GTF column from being read back.
_CACHE_TAG = "pyranges-slim"

_RELEVANT_FEATURES = frozenset({"exon", "CDS", "transcript", "gene"})

_KEPT_COLUMNS = (
    "Chromosome",
    "Start",
    "End",
    "Strand",
    "Feature",
    "gene_id",
    "gene_name",
    # Some GFF3 sources carry the symbol only as Gene; gene_names_batch
    # falls back to it before gene_id.
    "Gene",
    "transcript_id",
)

_CATEGORICAL_COLUMNS = ("Feature", "gene_id", "gene_name", "Gene", "transcript_id")

# Tags of caches written by earlier releases for the same GTF. They are no
# longer read, so loading removes them rather than leaving gigabytes behind.
_OBSOLETE_CACHE_TAGS = ("pyranges",)

_EXON_COLUMNS = ("Chromosome", "Start", "End", "Strand")

try:
    import numpy as np
    import pandas as pd
    import pyranges as pr

    PYRANGES_AVAILABLE = True
except ImportError:
    PYRANGES_AVAILABLE = False


class PyRangesIntervalIndex:
    """Genomic interval index using pyranges for vectorized overlap queries.

    Implements the IntervalIndex protocol using pyranges for efficient
    batch overlap operations. Requires the pyranges optional dependency.

    Parameters
    ----------
    None

    Raises
    ------
    ImportError
        If pyranges is not installed.

    Examples
    --------
    >>> from pathlib import Path
    >>> index = PyRangesIntervalIndex()
    >>> index.load(Path("gencode.v38.annotation.gtf"))
    >>> hits = index.overlap("chr1", 12345, "A", "T")
    """

    def __init__(self) -> None:
        if not PYRANGES_AVAILABLE:
            raise ImportError(
                "pyranges is required for PyRangesIntervalIndex. "
                "Install with: pip install vartriage[accelerated]"
            )
        self._gr: pr.PyRanges | None = None
        self._exon_gr: pr.PyRanges | None = None
        self._loaded: bool = False

    def load(self, annotation_path: Path) -> None:
        """Load gene annotation from a GTF/GFF file into pyranges.

        Uses pickle-based caching: first load parses the GTF and saves
        a cache file adjacent to the source. Subsequent loads deserialize
        the cache in seconds instead of re-parsing the full GTF.

        Parameters
        ----------
        annotation_path : Path
            Path to the GTF or GFF gene annotation file.

        Raises
        ------
        FileNotFoundError
            If the annotation file does not exist.
        ReferenceFileError
            If the file cannot be parsed as valid GTF/GFF.
        """
        if not annotation_path.exists():
            raise FileNotFoundError(
                f"Gene annotation file not found: {annotation_path}"
            )

        from vartriage._internal.cache import try_load_cache, try_write_cache

        # Cache is validated by try_load_cache: checks source mtime,
        # vartriage version, Python version, and the pandas/pyranges/polars
        # backend versions before accepting (a backend upgrade can otherwise
        # make a previously-written cache deserialize into an object the
        # current backend mishandles). The cache file is co-located with the
        # GTF and shares its trust boundary (an attacker who can write the
        # cache can also write the GTF).
        cached = try_load_cache(annotation_path, tag=_CACHE_TAG)
        if cached is not None:
            self._gr, self._exon_gr = cached
            self._loaded = True
            return

        try:
            gr = _read_gtf_any_compression(annotation_path)
        except Exception as exc:
            raise ReferenceFileError(
                f"{annotation_path}: failed to parse GTF/GFF - {exc}"
            ) from exc

        self._gr, self._exon_gr = _slim_frames(gr)
        self._loaded = True

        # Removed before the write so its disk space is free for the new cache.
        _remove_obsolete_caches(annotation_path)
        try_write_cache(annotation_path, (self._gr, self._exon_gr), tag=_CACHE_TAG)

    def overlap(self, chrom: str, pos: int, ref: str, alt: str) -> list[dict[str, Any]]:
        """Return overlapping gene regions for a variant coordinate.

        Parameters
        ----------
        chrom : str
            Chromosome name (e.g., "chr1", "1").
        pos : int
            1-based genomic position.
        ref : str
            Reference allele.
        alt : str
            Alternate allele.

        Returns
        -------
        list[dict[str, Any]]
            List of overlapping regions with keys 'gene_name',
            'feature_type', 'transcript_id', 'consequence', and
            'is_splice_site'. Empty list when no overlaps found.
        """
        if not self._loaded or self._gr is None:
            return []

        var_start = pos - 1
        var_end = var_start + max(len(ref), len(alt))

        query_df = pd.DataFrame(
            {
                "Chromosome": [chrom],
                "Start": [var_start],
                "End": [var_end],
            }
        )
        query_gr = pr.PyRanges(query_df)

        hits = self._gr.join(query_gr)
        if hits.df.empty:
            return []

        is_splice = self._check_splice_site(chrom, var_start, var_end)

        results: list[dict[str, Any]] = []
        for _, row in hits.df.iterrows():
            feature_type = row.get("Feature", "unknown")
            gene_name = row.get("gene_name", row.get("gene_id", "unknown"))
            transcript_id = row.get("transcript_id", "")

            consequence = _determine_consequence_pyranges(
                ref=ref,
                alt=alt,
                feature_type=feature_type,
                is_splice_site=is_splice,
            )

            results.append(
                {
                    "gene_name": gene_name,
                    "feature_type": feature_type,
                    "transcript_id": transcript_id,
                    "consequence": consequence,
                    "is_splice_site": is_splice,
                }
            )

        return results

    def _check_splice_site(self, chrom: str, var_start: int, var_end: int) -> bool:
        """Check if variant falls within 2 bases of an exon-intron junction.

        Parameters
        ----------
        chrom : str
            Chromosome name.
        var_start : int
            0-based variant start.
        var_end : int
            0-based variant end (exclusive).

        Returns
        -------
        bool
            True if variant overlaps a splice site region.
        """
        if self._exon_gr is None or self._exon_gr.df.empty:
            return False

        exon_df = self._exon_gr.df
        chrom_exons = exon_df[exon_df["Chromosome"] == chrom]

        if chrom_exons.empty:
            return False

        # Vectorized splice-site test across all exons on the chromosome.
        # Donor site: within 2 bases of the exon end; acceptor site: within 2
        # bases of the exon start. A variant [var_start, var_end) hits a splice
        # site when it overlaps either window for any exon. Evaluated as a
        # boolean mask rather than a per-row Python loop, which is orders of
        # magnitude faster on chromosomes with thousands of exons.
        exon_start = chrom_exons["Start"].to_numpy()
        exon_end = chrom_exons["End"].to_numpy()

        donor_hit = (var_start < exon_end + 2) & (var_end > exon_end - 2)
        acceptor_hit = (var_start < exon_start + 2) & (var_end > exon_start - 2)

        return bool((donor_hit | acceptor_hit).any())


class PyRangesConsequenceAnnotator:
    """Assign functional consequence using pyranges vectorized overlaps.

    Provides the same interface as ConsequenceAnnotator but uses pyranges
    for batch overlap operations, offering better performance on large
    datasets.

    Parameters
    ----------
    annotation_path : Path
        Path to the GTF or GFF gene annotation file.

    Raises
    ------
    ImportError
        If pyranges is not installed.
    FileNotFoundError
        If the annotation file does not exist.
    ReferenceFileError
        If the file cannot be parsed as valid GTF/GFF.
    """

    def __init__(self, annotation_path: Path) -> None:
        self._index = PyRangesIntervalIndex()
        self._index.load(annotation_path)
        # Retained so assign_batch can lazily build the pure-Python annotator
        # and degrade to it if the vectorized join raises at run time, rather
        # than aborting the whole classification run.
        self._annotation_path = annotation_path
        self._fallback: Any | None = None

    def _fallback_batch(self, variants: list[Variant]) -> list[FunctionalConsequence]:
        """Delegate a batch to the pure-Python annotator (built once, lazily).

        The pandas backend computes the same consequences by the same rules; it
        is the correct degradation when the vectorized path raises, so a backend
        hiccup costs speed, not a failed run.
        """
        if self._fallback is None:
            from vartriage.annotation.consequence import ConsequenceAnnotator

            self._fallback = ConsequenceAnnotator(self._annotation_path)
        return self._fallback.assign_batch(variants)

    def load(self, annotation_path: Path) -> None:
        """Load gene annotation from a GTF/GFF file.

        Parameters
        ----------
        annotation_path : Path
            Path to the GTF or GFF gene annotation file.
        """
        self._index.load(annotation_path)

    def overlap(self, chrom: str, pos: int, ref: str, alt: str) -> list[dict[str, Any]]:
        """Return overlapping gene regions for a variant coordinate.

        Parameters
        ----------
        chrom : str
            Chromosome name.
        pos : int
            1-based genomic position.
        ref : str
            Reference allele.
        alt : str
            Alternate allele.

        Returns
        -------
        list[dict[str, Any]]
            Overlapping regions from the interval index.
        """
        return self._index.overlap(chrom, pos, ref, alt)

    def assign(self, variant: Variant) -> FunctionalConsequence:
        """Assign the most severe functional consequence for a variant.

        Parameters
        ----------
        variant : Variant
            The variant to annotate.

        Returns
        -------
        FunctionalConsequence
            Most severe consequence, or INTERGENIC if no overlap.
        """
        overlaps = self._index.overlap(
            chrom=variant.chrom,
            pos=variant.pos,
            ref=variant.ref,
            alt=variant.alt,
        )

        if not overlaps:
            return FunctionalConsequence.INTERGENIC

        return _most_severe_consequence_pyranges(overlaps)

    def gene_names_batch(self, variants: list[Variant]) -> list[str | None]:
        """Extract gene names for a batch using a single vectorized join.

        Parameters
        ----------
        variants : list[Variant]
            Variants to look up gene names for.

        Returns
        -------
        list[Optional[str]]
            Gene names positionally matched to the batch.
        """
        if not variants:
            return []

        if not self._index._loaded or self._index._gr is None:
            return [None] * len(variants)

        _query_df, query_gr = self._build_query(variants)

        hits = self._index._gr.join(query_gr)
        hits_df = hits.df

        gene_names: list[str | None] = [None] * len(variants)

        if hits_df.empty:
            return gene_names

        # Pick the first hit per variant index
        gene_col = next(
            (col for col in ("gene_name", "Gene", "gene_id") if col in hits_df.columns),
            None,
        )

        if gene_col is None:
            return gene_names

        seen: set[int] = set()
        idx_col = hits_df["_idx"].to_numpy()
        gene_vals = hits_df[gene_col].to_numpy()
        for raw_idx, val in zip(idx_col, gene_vals, strict=True):
            var_idx = int(raw_idx)
            if var_idx not in seen:
                seen.add(var_idx)
                if pd.notna(val):
                    gene_names[var_idx] = str(val)

        return gene_names

    def assign_batch(self, variants: list[Variant]) -> list[FunctionalConsequence]:
        """Assign consequences to a batch, with a safe pure-Python fallback.

        Runs the vectorized pyranges path and, if it raises for any reason
        (e.g. a backend-version hiccup in the overlap join), degrades to the
        pure-Python annotator for this batch instead of aborting the run. The
        two backends apply the same consequence rules, so the fallback changes
        speed, not the result.

        Parameters
        ----------
        variants : list[Variant]
            List of variants to annotate.

        Returns
        -------
        list[FunctionalConsequence]
            Consequences in the same order as input variants.
        """
        try:
            return self._assign_batch_vectorized(variants)
        except Exception as exc:
            logger.warning(
                "pyranges batch annotation failed (%s); falling back to the "
                "pure-Python backend for this batch",
                exc,
            )
            return self._fallback_batch(variants)

    def _assign_batch_vectorized(
        self, variants: list[Variant]
    ) -> list[FunctionalConsequence]:
        """Assign consequences to a batch of variants using vectorized join.

        Builds a single PyRanges from all variant positions, joins against
        the gene model in one operation, then maps consequences back.

        Parameters
        ----------
        variants : list[Variant]
            List of variants to annotate.

        Returns
        -------
        list[FunctionalConsequence]
            Consequences in the same order as input variants.
        """
        if not variants:
            return []

        if not self._index._loaded or self._index._gr is None:
            return [FunctionalConsequence.INTERGENIC] * len(variants)

        # Build a DataFrame of all variant positions at once
        query_df, query_gr = self._build_query(variants, include_alleles=True)

        # Single vectorized join against gene model
        hits = self._index._gr.join(query_gr)
        hits_df = hits.df

        # Initialize all as Intergenic
        results: list[FunctionalConsequence] = [FunctionalConsequence.INTERGENIC] * len(
            variants
        )

        if hits_df.empty:
            return results

        # Build splice site lookup (vectorized)
        splice_positions = self._find_splice_positions(query_df)

        # Group hits by variant index, pick most severe consequence
        severity_rank = {
            c.value: idx for idx, c in enumerate(CONSEQUENCE_SEVERITY_ORDER)
        }

        # Iterate the join hits as column arrays, not row Series. iterrows
        # builds a pandas Series per hit, and the batch produces roughly 20
        # hits per variant (gene, transcript, exon, CDS across transcripts),
        # so per-row Series construction dominated the whole annotation stage.
        # Columns pulled once as numpy arrays and zipped drop that cost.
        feature_col = (
            hits_df["Feature"].to_numpy()
            if "Feature" in hits_df.columns
            else np.full(len(hits_df), "unknown")
        )
        idx_col = hits_df["_idx"].to_numpy()
        ref_col = (
            hits_df["_ref"].to_numpy()
            if "_ref" in hits_df.columns
            else np.full(len(hits_df), "")
        )
        alt_col = (
            hits_df["_alt"].to_numpy()
            if "_alt" in hits_df.columns
            else np.full(len(hits_df), "")
        )

        for raw_idx, feature_type, ref, alt in zip(
            idx_col, feature_col, ref_col, alt_col, strict=True
        ):
            var_idx = int(raw_idx)
            is_splice = var_idx in splice_positions

            consequence_str = _determine_consequence_pyranges(
                ref=ref,
                alt=alt,
                feature_type=feature_type,
                is_splice_site=is_splice,
            )

            new_rank = severity_rank.get(
                consequence_str, len(CONSEQUENCE_SEVERITY_ORDER)
            )
            current_rank = severity_rank.get(
                results[var_idx].value, len(CONSEQUENCE_SEVERITY_ORDER)
            )

            if new_rank < current_rank:
                results[var_idx] = FunctionalConsequence(consequence_str)

        return results

    def _build_query(
        self,
        variants: list[Variant],
        include_alleles: bool = False,
    ) -> tuple[pd.DataFrame, pr.PyRanges]:
        """Build a PyRanges query from a list of variants.

        Parameters
        ----------
        variants : list[Variant]
            Variants to convert into genomic intervals.
        include_alleles : bool
            Whether to include _ref and _alt columns in the DataFrame.

        Returns
        -------
        tuple[pd.DataFrame, pr.PyRanges]
            The query DataFrame and corresponding PyRanges object.
        """
        records = []
        for i, v in enumerate(variants):
            var_start = v.pos - 1
            var_end = var_start + max(len(v.ref), len(v.alt))
            rec: dict[str, Any] = {
                "Chromosome": v.chrom,
                "Start": var_start,
                "End": var_end,
                "_idx": i,
            }
            if include_alleles:
                rec["_ref"] = v.ref
                rec["_alt"] = v.alt
            records.append(rec)

        query_df = pd.DataFrame(records)
        return query_df, pr.PyRanges(query_df)

    def _find_splice_positions(
        self,
        query_df: pd.DataFrame,
    ) -> set[int]:
        """Identify variant indices that overlap splice sites.

        Resolves the whole batch with one interval join instead of scanning
        the exon frame once per variant. Each exon contributes two 4bp
        boundary windows, a donor window straddling the exon end and an
        acceptor window straddling the exon start, matching the half-open
        edge test in the single-variant path. A variant hits a splice site
        when its interval overlaps any such window, which is exactly a
        sorted-interval overlap join.
        """
        splice_positions: set[int] = set()
        if self._index._exon_gr is None or self._index._exon_gr.df.empty:
            return splice_positions
        if query_df.empty:
            return splice_positions

        exon_df = self._index._exon_gr.df
        exon_start = exon_df["Start"].to_numpy()
        exon_end = exon_df["End"].to_numpy()
        exon_chrom = exon_df["Chromosome"].to_numpy()

        # The single-variant test accepts a variant [vs, ve) at an edge when
        # vs < edge + 2 and ve > edge - 2. Overlap of [vs, ve) with a half-open
        # window [W_start, W_end) is vs < W_end and ve > W_start, so the
        # equivalent window is [edge - 2, edge + 2): a donor window at the exon
        # end and an acceptor window at the exon start.
        window_chrom = np.concatenate([exon_chrom, exon_chrom])
        window_start = np.concatenate([exon_end - 2, exon_start - 2])
        window_end = np.concatenate([exon_end + 2, exon_start + 2])

        windows_gr = pr.PyRanges(
            pd.DataFrame(
                {
                    "Chromosome": window_chrom,
                    "Start": window_start,
                    "End": window_end,
                }
            )
        )

        query_gr = pr.PyRanges(query_df[["Chromosome", "Start", "End", "_idx"]].copy())

        hits = query_gr.join(windows_gr)
        hits_df = hits.df
        if hits_df.empty:
            return splice_positions

        return {int(i) for i in hits_df["_idx"].unique()}

    def cds_overlaps_batch(self, variants: list[Variant]) -> list[list[str]]:
        """Find CDS-overlapping transcript IDs for a batch of variants.

        Does ONE vectorized join against the gene model, filters to CDS
        features, and returns the transcript IDs per variant. Used by the
        engine to drive codon resolution only on CDS-overlapping variants.

        Parameters
        ----------
        variants : list[Variant]
            Variants to check.

        Returns
        -------
        list[list[str]]
            Per-variant list of transcript IDs that overlap CDS regions.
            Empty list for variants not in any CDS.
        """
        if not variants:
            return []

        if not self._index._loaded or self._index._gr is None:
            return [[] for _ in variants]

        _query_df, query_gr = self._build_query(variants)

        hits = self._index._gr.join(query_gr)
        hits_df = hits.df

        result: list[list[str]] = [[] for _ in variants]
        if hits_df.empty:
            return result

        # Only CDS hits matter for codon resolution
        cds_hits = hits_df[hits_df["Feature"] == "CDS"]
        if cds_hits.empty:
            return result

        if "transcript_id" not in cds_hits.columns:
            return result
        idx_col = cds_hits["_idx"].to_numpy()
        tid_col = cds_hits["transcript_id"].to_numpy()
        for raw_idx, transcript_id in zip(idx_col, tid_col, strict=True):
            var_idx = int(raw_idx)
            if transcript_id and transcript_id not in result[var_idx]:
                result[var_idx].append(transcript_id)

        return result


def _determine_consequence_pyranges(
    ref: str,
    alt: str,
    feature_type: str,
    is_splice_site: bool,
) -> str:
    """Determine functional consequence based on variant type and context.

    Parameters
    ----------
    ref : str
        Reference allele.
    alt : str
        Alternate allele.
    feature_type : str
        GTF feature type of the overlapping region.
    is_splice_site : bool
        Whether the variant is at a splice site.

    Returns
    -------
    str
        The FunctionalConsequence value string.
    """
    if is_splice_site:
        return FunctionalConsequence.SPLICE_SITE.value

    is_coding = feature_type == "CDS"

    if not is_coding:
        if feature_type in {"exon", "transcript", "gene"}:
            return FunctionalConsequence.SYNONYMOUS.value
        return FunctionalConsequence.INTERGENIC.value

    ref_len = len(ref)
    alt_len = len(alt)
    is_snv = ref_len == 1 and alt_len == 1

    if is_snv:
        return FunctionalConsequence.MISSENSE.value

    length_diff = alt_len - ref_len

    if length_diff == 0:
        return FunctionalConsequence.MISSENSE.value

    if length_diff % 3 != 0:
        return FunctionalConsequence.FRAMESHIFT.value

    if length_diff > 0:
        return FunctionalConsequence.IN_FRAME_INSERTION.value
    return FunctionalConsequence.IN_FRAME_DELETION.value


def _most_severe_consequence_pyranges(
    overlaps: list[dict[str, Any]],
) -> FunctionalConsequence:
    """Select the most severe consequence from overlap results.

    Parameters
    ----------
    overlaps : list[dict[str, Any]]
        Overlap results containing 'consequence' keys.

    Returns
    -------
    FunctionalConsequence
        The most severe consequence found.
    """
    severity_rank = {c.value: idx for idx, c in enumerate(CONSEQUENCE_SEVERITY_ORDER)}

    best_consequence = FunctionalConsequence.INTERGENIC
    best_rank = severity_rank[best_consequence.value]

    for overlap in overlaps:
        consequence_str = overlap.get(
            "consequence", FunctionalConsequence.INTERGENIC.value
        )
        rank = severity_rank.get(consequence_str, len(CONSEQUENCE_SEVERITY_ORDER))
        if rank < best_rank:
            best_rank = rank
            best_consequence = FunctionalConsequence(consequence_str)

    return best_consequence


def _remove_obsolete_caches(annotation_path: Path) -> None:
    """Delete caches of this GTF written under tags no release reads now.

    An older vartriage install that shares the GTF rebuilds its own cache on
    its next run, so removal costs it one parse at most.
    """
    from vartriage._internal.cache import cache_path_for

    for tag in _OBSOLETE_CACHE_TAGS:
        obsolete = cache_path_for(annotation_path, tag)
        try:
            obsolete.unlink()
        except FileNotFoundError:
            continue
        except OSError as exc:
            logger.warning("Could not remove obsolete GTF cache %s: %s", obsolete, exc)
        else:
            logger.info("Removed obsolete GTF cache %s", obsolete)


def _slim_frames(gr: Any) -> tuple[Any, Any]:
    """Keep only the features and columns the consequence path reads.

    A GENCODE GTF parses to about 30 attribute columns of Python strings,
    which take several gigabytes as a genome-wide frame. The annotator reads
    only the coordinates, the feature type and the gene and transcript
    identifiers, and the splice check reads only exon coordinates. Repeated
    identifier and feature values are stored as categoricals.
    """
    df = gr.df
    df = df.loc[df["Feature"].isin(_RELEVANT_FEATURES), :]
    kept = [col for col in _KEPT_COLUMNS if col in df.columns]
    df = df[kept].copy()
    for col in _CATEGORICAL_COLUMNS:
        if col in df.columns:
            df[col] = df[col].astype("category")
    exon_columns = [col for col in _EXON_COLUMNS if col in df.columns]
    exon_df = df.loc[df["Feature"] == "exon", exon_columns].copy()
    return pr.PyRanges(df), pr.PyRanges(exon_df)


def _read_gtf_any_compression(annotation_path: Path) -> Any:
    """Read a GTF into pyranges, detecting gzip from the file contents.

    ``pr.read_gtf`` takes a path and lets pandas infer compression from the
    suffix, so a gzipped GTF without ``.gz`` (or a plain one with it) fails.
    Reading through ``open_text`` hands pandas an already-decoded stream.
    The header comment count is taken first because ``read_gtf_full``
    expects it, as ``pr.read_gtf`` would compute it.
    """
    from pyranges.readers import read_gtf_full

    from vartriage._internal.text_files import open_text

    with open_text(annotation_path) as handle:
        comment_lines = 0
        for line in handle:
            if not line.startswith("#"):
                break
            comment_lines += 1
    with open_text(annotation_path) as handle:
        return read_gtf_full(handle, skiprows=comment_lines)
