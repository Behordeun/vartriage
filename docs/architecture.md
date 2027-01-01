# Architecture

Package structure, the Protocol-based backend system, and extension points.

## Package structure

```text
vartriage/
├── __init__.py              # Public API exports
├── pipeline.py              # Top-level orchestrator
├── cli.py                   # Command-line interface (main run + bundle/cohort/sv/remote/qc subcommands)
├── protocols.py             # Protocol interfaces for swappable backends
├── exceptions.py            # VarTriageWarning base class
├── py.typed                 # PEP 561 marker
├── io/
│   ├── vcf_parser.py       # pysam-based VCF streaming with sample extraction
│   └── exceptions.py       # Error hierarchy (ParseError, ConfigurationError, etc.)
├── filter/
│   ├── quality_filter.py   # FILTER + QUAL gate
│   ├── gene_filter.py      # Gene-list-based variant filtering (v0.4.0)
│   ├── region_filter.py    # BED-based genomic interval filtering (v0.3.0)
│   ├── sample_extractor.py # Single-sample extraction from multi-sample VCFs (v0.3.0)
│   ├── inheritance_filter.py  # Trio-based inheritance patterns (v0.4.0)
│   └── secondary_findings.py # ACMG SF v3.2 screening (v0.10.0)
├── annotation/
│   ├── engine.py            # Orchestrator with backend auto-detection
│   ├── consequence.py       # Pure-Python interval tree consequence lookup
│   ├── consequence_pyranges.py  # PyRanges backend (vectorized batch join)
│   ├── consequence_refine.py # Refines SNV consequence from the resolved codon
│   ├── codon_resolver.py   # FASTA-backed codon extraction + translation (v0.8.0)
│   ├── transcript_index.py # Per-transcript CDS exon map from GTF (v0.8.0)
│   ├── frequency.py         # Dict-based gnomAD lookup
│   ├── frequency_polars.py  # Polars backend (optional)
│   ├── frequency_tabix.py   # Tabix VCF backend (pysam, zero-memory)
│   ├── clinvar.py           # Dict-based ClinVar lookup
│   ├── clinvar_polars.py    # Polars backend (optional)
│   └── clinvar_protein_index.py  # ClinVar pathogenic missense index for PS1/PM5 (v0.14.0)
├── prioritization/
│   ├── engine.py            # Scoring orchestrator (no AF gate)
│   ├── frequency_filter.py  # Allele frequency threshold filter
│   ├── score_loader.py     # CADD/REVEL/SpliceAI TSV loading into dicts
│   ├── score_tabix.py      # Tabix-indexed score table (REVEL), read per batch
│   ├── spliceai_db.py       # OpenCRAVAT SQLite SpliceAI backend (--spliceai-db)
│   └── scoring.py           # Score normalization + composite + prioritization_score
├── classification/
│   ├── acmg.py              # Evidence tag assignment (pathogenic + benign criteria)
│   ├── points.py            # SVI point values and tier ladder (Tavtigian 2018/2020)
│   └── combining.py         # Thin wrapper over points.py + has_conflicting_evidence flag
├── cohort/                  # Multi-sample cohort analysis (v0.11.0)
│   ├── __init__.py          # Public exports
│   ├── runner.py            # Cohort orchestration and manifest parsing
│   ├── aggregator.py        # Cross-sample variant merging by coordinate
│   ├── statistics.py        # Gene burden + recurrence stats
│   ├── report.py            # JSON/CSV cohort report writer
│   └── pipeline.py          # Multi-sample orchestrator
├── reporting/
│   ├── generator.py         # Format routing + atomic write
│   ├── json_writer.py       # JSON serialization (streaming)
│   ├── csv_writer.py        # CSV serialization (streaming)
│   ├── vcf_writer.py        # Annotated VCF output with tabix index (v0.4.0)
│   ├── pdf_writer.py        # ReportLab PDF (optional)
│   ├── pdf_fallback.py      # Fallback when reportlab not installed
│   └── clinical/            # Clinical report generation (v0.5.0)
│       ├── generator.py     # Clinical report orchestrator
│       ├── models.py        # Clinical report data structures
│       ├── narrative.py     # Per-variant evidence narrative builder
│       ├── template_engine.py  # Template rendering engine
│       ├── templates.py     # HTML/DOCX template definitions
│       └── audit.py         # JSON audit trail sidecar writer
├── bundle/                  # Score bundle downloader (v0.6.0)
│   ├── cli.py              # Bundle subcommand (download, list, verify, status)
│   ├── config.py           # TOML configuration loader
│   ├── downloader.py       # HTTP download with resume + retry
│   ├── transformer.py      # Post-download format conversion
│   ├── registry.py         # Bundle registry (available bundles + versions)
│   ├── registry.json       # Static registry data
│   ├── storage.py          # Path resolution + bundle layout management
│   ├── manifest.py         # Per-bundle manifest tracking
│   ├── _checksums.py       # SHA-256 verification
│   ├── _disk.py            # Disk space pre-flight checks
│   └── _progress.py        # Download progress display
├── api/                     # API annotation backend (v0.7.0)
│   ├── __init__.py          # Lazy exports
│   ├── _base.py             # BaseAPIClient (retry, rate limit, circuit breaker)
│   ├── _rate_limiter.py     # Token bucket with daily caps
│   ├── _circuit_breaker.py  # CLOSED/OPEN/HALF_OPEN state machine
│   ├── _cache.py            # SQLite response cache with TTL
│   ├── _notation.py         # VCF-to-VEP coordinate converter
│   ├── _consequence_map.py  # SO term to FunctionalConsequence mapping
│   ├── config.py            # APIConfig dataclass
│   ├── vep_client.py        # Ensembl VEP batch POST client
│   ├── clinvar_client.py    # NCBI ClinVar E-utilities client
│   ├── cadd_client.py       # CADD REST score lookups
│   ├── spliceai_client.py   # SpliceAI Lookup with smart filtering
│   ├── annotation_engine.py # Composes VEP + ClinVar into annotate() interface
│   ├── score_provider.py    # CADD hierarchy + SpliceAI
│   └── gnomad_client.py     # gnomAD GraphQL API for population frequencies (v0.14.0)
├── knowledge/               # Gene-disease linkage knowledge base (v0.12.0)
│   ├── __init__.py          # Public exports
│   ├── omim.py              # OMIM gene-disease associations + inheritance modes
│   ├── hpo.py               # HPO phenotype term mappings per gene
│   ├── clingen_validity.py  # ClinGen gene-disease validity levels
│   ├── constraint.py        # gnomAD constraint metrics (pLI, LOEUF, mis_z)
│   ├── actionability.py     # ClinGen actionability curations
│   ├── registry.py          # GeneKnowledgeRegistry: flyweight-cached composite lookup
│   ├── lof_mechanism.py     # ClinGen LoF-mechanism gene set
│   ├── _validation.py       # Header validation shared by the TSV loaders
│   ├── annotator.py         # GeneKnowledgeAnnotator pipeline stage
│   ├── config.py            # KnowledgeBaseConfig dataclass
│   └── models.py            # GeneContext dataclass
├── structural/              # Structural variant triage (v0.13.0)
│   ├── __init__.py          # Public exports
│   ├── parser.py            # SVParser: pysam-based SV VCF streaming
│   ├── annotator.py         # SVAnnotator: gene overlap, dosage, gnomAD-SV frequency
│   ├── scoring.py           # SVScorer: composite pathogenicity score
│   ├── classifier.py        # SVClassifier: ClinGen 2020 evidence sections 1-4
│   ├── pipeline.py          # SVTriagePipeline orchestrator
│   ├── report.py            # SVReportBuilder: clinical report section
│   ├── combiner.py          # merge_findings(): unified SNV + SV ranked output
│   ├── config.py            # SVTriageConfig frozen dataclass
│   └── models.py            # StructuralVariant, AnnotatedSV, ScoredSV, ClassifiedSV, enums
├── mito/                    # Mitochondrial variant analysis (v0.15.0)
│   ├── __init__.py          # Public exports
│   ├── frequency.py         # HelixMTdb population frequencies
│   ├── gene_map.py          # Mitochondrial gene map (37 genes + D-loop)
│   ├── maternal.py          # Trio maternal inheritance check (run when a trio is given)
│   ├── mitomap.py           # MITOMAP pathogenic mutation lookup
│   ├── pipeline.py          # mtDNA sub-pipeline
│   ├── report.py            # Output serialization for mtDNA variants
│   ├── genetic_code.py      # Vertebrate mitochondrial genetic code
│   ├── heteroplasmy.py      # Heteroplasmy quantification from AD/AF fields
│   ├── classifier.py        # mtDNA-specific classification (not nuclear ACMG)
│   └── config.py            # MitoConfig frozen dataclass
├── remote/                  # Remote tabix scoring (v0.16.0)
│   ├── __init__.py          # Public exports
│   ├── cadd.py              # RemoteTabixCADD (HTTP byte-range tabix)
│   ├── gnomad.py            # RemoteTabixGnomAD (HTTP byte-range tabix)
│   ├── presets.py           # Named presets (cadd, gnomAD exomes + genomes v4.1.1)
│   ├── cache.py             # SQLite score cache with TTL
│   ├── circuit_breaker.py   # Network failure protection
│   └── config.py            # RemoteTabixConfig frozen dataclass
├── qc/                      # VCF quality control pre-flight (v0.18.0)
│   ├── __init__.py          # Public exports
│   ├── metrics.py           # QCComputer streaming engine + QCMetrics
│   ├── thresholds.py        # AssayThresholds (wgs/wes/panel presets)
│   ├── validator.py         # QCValidator, QCReport, QCStatus
│   ├── report.py            # stderr table, JSON, clinical section
│   └── config.py            # QCConfig frozen dataclass
├── validation/              # Benchmark and regression tooling
│   ├── benchmark.py         # Classifier vs expert truth: sensitivity, PPV, Cohen's kappa, Wilson CIs
│   └── missense_regression.py  # Missense-subset summary and baseline comparison for GIAB runs
├── models/
│   ├── config.py            # All config dataclasses
│   ├── variant.py           # Variant, AnnotatedVariant, ScoredVariant, ClassifiedVariant, enums
│   ├── cohort.py            # CohortConfig, CohortVariant, GeneBurden, CohortSummary
│   ├── resolution.py        # Resolution: FOUND / CONFIRMED_ABSENT / LOOKUP_FAILED for lookups
│   └── warnings.py          # MissingDataWarning
├── data/
│   ├── acmg_sf_v3.2.txt    # ACMG Secondary Findings gene list (v0.10.0)
│   ├── lof_mechanism_genes.tsv # ClinGen LoF-mechanism gene set (PVS1 gate)
│   ├── clingen_dosage.tsv   # ClinGen dosage sensitivity
│   ├── clingen_{benign,pathogenic}_regions.bed # ClinGen region sets
│   ├── knowledge/           # Bundled gene-disease linkage TSV files (v0.12.0)
│   │   ├── omim_gene_disease.tsv
│   │   ├── clingen_validity.tsv
│   │   ├── hpo_gene_annotations.tsv
│   │   ├── gnomad_constraint.tsv
│   │   └── clingen_actionability.tsv
│   └── mito/                # Bundled mtDNA reference data (v0.15.0)
│       ├── mt_gene_map.tsv
│       ├── mitomap_pathogenic.tsv
│       └── helixmtdb_frequency.tsv
└── _internal/
    ├── batch.py             # Batch iteration utilities
    ├── cache.py             # Pickle caching with mtime + version-stamp invalidation
    ├── genetic_code.py      # Standard genetic code + translate_codon() (v0.8.0)
    ├── normalizer.py        # Left-align + trim indel normalization (v0.8.0)
    ├── interval_tree.py     # Sorted-array interval tree
    ├── path_safety.py       # Path traversal prevention (CWE-22)
    ├── vectorized.py        # NumPy vectorized operations
    └── warning_accumulator.py  # Warning collection + threshold
```

## Filtering stages (v0.3.0+)

The pipeline supports several optional filtering stages activated by configuration:

```text
[QCPreflight] → VCFParser → [SampleExtractor] → [InheritanceFilter] → [RegionFilter] → QualityFilter → AnnotationEngine → [GeneFilter] → [GeneKnowledgeAnnotator] → PrioritizationEngine → [PhenotypeBoost] → ACMGClassifier → ReportGenerator
```

Stages in brackets activate conditionally:

- **SampleExtractor** (`--sample`): pulls a single sample from multi-sample VCFs, filtering to variants where the named sample carries an alt allele. Applies optional GQ threshold.
- **InheritanceFilter** (`--proband/--mother/--father`): classifies variants into Mendelian inheritance patterns (de_novo, dominant, recessive, compound_het, x_linked) based on trio genotypes. Mutually exclusive with SampleExtractor.
- **RegionFilter** (`--regions`): restricts to variants overlapping BED intervals.
- **GeneFilter** (`--gene-list`): post-annotation filter keeping only variants in specified genes.
- **SecondaryFindingsFilter** (`--secondary-findings`): marks variants in ACMG SF v3.2 genes (`secondary_finding` in JSON output) and keeps them when `--gene-list` would otherwise drop them.
- **GeneKnowledgeAnnotator** (any of `--hpo-terms`, `--inheritance-mode`, `--flag-actionable`, `--filter-actionable-only` or `--knowledge-dir`): enriches variants with OMIM disease associations, ClinGen validity, HPO phenotype terms, gnomAD constraint, and actionability. Filters by inheritance mode and actionability when configured.
- **PhenotypeBoost** (`--hpo-terms`): applies a multiplicative score boost (1.0-2.0) to variants in genes matching patient HPO phenotype terms.

## Codon-level consequence calling (v0.8.0+)

When `--reference-fasta` is provided, the annotation engine uses a two-step process for SNVs in CDS regions:

1. `TranscriptCDSIndex` builds a per-transcript exon map from GTF CDS features, mapping genomic coordinates to CDS positions with strand awareness.
2. `CodonResolver` extracts the reference codon from the FASTA (handling split codons at exon junctions), substitutes the variant base, translates both codons via `genetic_code.translate_codon()`, and compares amino acids.

On the minus strand the codon is complemented base by base in CDS order (not reversed), and `resolve()` returns `None` when the contig is absent from the FASTA or the codon is incomplete. This correctly distinguishes synonymous, missense, and nonsense changes. Without the FASTA, the positional heuristic ("SNV in CDS = Missense") is used as a fallback.

## Variant normalization (v0.8.0+)

`_internal/normalizer.py` implements left-alignment and trimming for indels before database lookups. The algorithm (Tan et al. 2015):

1. Right-trim matching suffix bases
2. Left-trim matching prefix bases
3. Left-align by shifting the variant leftward while the last base of ref matches the last base of alt

A 1000-iteration safety cap prevents infinite loops on pathological inputs. Normalization reduces silent lookup failures caused by representation differences between VCF callers and reference databases.

## Bundle downloader (v0.6.0+)

```text
vartriage/bundle/
├── cli.py              # Subcommands: download, list, verify, status, update-registry
├── config.py           # TOML config (~/.vartriage/config.toml)
├── downloader.py       # HTTP GET with Range resume, exponential backoff, progress bar
├── transformer.py      # Post-download conversion (VCF-to-TSV, ClinVar normalize, etc.)
├── registry.py         # Available bundles: clinvar, gnomad-exomes-chr22, revel, gencode, spliceai, gnomad-sv
├── storage.py          # Layout: ~/.vartriage/bundles/{build}/{bundle_name}/
├── manifest.py         # Per-bundle tracking (version, checksum, timestamp)
├── _checksums.py       # SHA-256 file verification
├── _disk.py            # Free space pre-flight
└── _progress.py        # stderr progress bar
```

Bundles are reference files packaged for automatic download and transformation. `--use-bundles` in the CLI auto-resolves paths from installed bundles. Explicit path flags always take precedence.

Integrity verification: SHA-256 digests are computed and recorded in `manifest.json` for both raw downloaded files and transformed reference artifacts. When strict checksum enforcement is enabled (via `--strict-checksums`, `vartriage bundle verify --strict`, or `VARTRIAGE_STRICT_CHECKSUMS=true` in `config.toml`), missing, unrecorded, or mismatched checksums fail closed with `UnverifiedChecksumError`.

Storage layout: `~/.vartriage/bundles/{build}/{bundle_name}/` (configurable via `VARTRIAGE_BUNDLE_STORAGE` env var).

## Clinical report generation (v0.5.0+)

```text
vartriage/reporting/clinical/
├── generator.py         # Orchestrator: collects classified variants, routes to template
├── models.py            # ClinicalReportData, FindingEntry, EvidenceCard structures
├── narrative.py         # Plain-language ACMG evidence descriptions per variant
├── template_engine.py   # Renders HTML (self-contained, inlined CSS) or DOCX
├── templates.py         # Section templates: header, summary, findings, limitations, methodology
└── audit.py             # JSON audit trail sidecar (.audit.json) with SHA-256 checksums
```

Three output formats: `clinical-html` (self-contained, no JS), `clinical-pdf` (via WeasyPrint), `clinical-docx` (via python-docx). Each produces an audit trail sidecar recording the run manifest, reference file checksums, and per-variant decision log.

Reports include: computational-only disclaimer (citing ACMG/AMP 2015), executive summary, findings table sorted by classification tier, per-variant evidence cards with criterion explanations, limitations section, methodology description, and sign-off block.

## API annotation backend (v0.7.0+)

The API package provides an alternative annotation backend that queries remote services instead of local files. All components use deferred httpx imports so that `import vartriage` works without httpx installed.

The `BaseAPIClient` composes rate limiting, circuit breaking, and retry into a single request path shared by all service-specific clients:

- **Rate limiter**: token bucket with configurable per-service limits and daily caps
- **Circuit breaker**: CLOSED/OPEN/HALF_OPEN state machine, opens after 5 consecutive failures, half-open probe after 60 s
- **Retry**: exponential backoff (1s, 2s, 4s) with Retry-After header parsing
- **Cache**: SQLite-backed with configurable TTL (7 days default, 30 days for ClinVar, pinned mode for clinical reproducibility)

See [API Mode Guide](api-mode.md) for usage and configuration.

## Cohort analysis module (v0.11.0+)

The cohort module builds on top of the standard pipeline. `CohortPipeline` runs each sample VCF through the full `Pipeline` (parse, filter, annotate, score, classify), collects `ClassifiedVariant` results, then feeds them to `CohortAggregator`. The aggregator groups variants by `(chrom, pos, ref, alt)`, resolves cross-sample severity, and produces `CohortVariant` records. `CohortStatistics` computes derived metrics (gene burden, recurrence distribution) and `CohortReportGenerator` serializes everything to disk.

Parallel processing uses `concurrent.futures.ThreadPoolExecutor` since per-sample work is I/O-bound (VCF parsing via pysam, reference file reads). The GIL releases during pysam's C-level I/O operations.

See [Cohort Analysis Guide](cohort-analysis.md) for usage.

## Protocol-based backend system

The library uses Python `Protocol` classes (structural subtyping) to define contracts between the orchestrator and backend implementations. These are declared in `protocols.py`.

**Key protocols:**

- `IntervalIndex` - genomic interval overlap queries
- `FrequencyDatabase` - population frequency lookups
- `ClinVarDatabase` - clinical significance lookups
- `PDFRenderer` - PDF output rendering

Each protocol has two implementations:

1. A pure-Python fallback that works with only `pysam` + `numpy` installed
2. An optimized backend activated when optional extras (`polars`, `pyranges`, `reportlab`) are present

At construction time, `AnnotationEngine` auto-detects available backends. It attempts the optimized backend first; if the import fails or initialization raises, it falls back to the pure-Python implementation.

**Why protocols instead of ABC:**

- No inheritance required; backends only need the correct method signatures.
- Testable with plain mock objects.
- Static-typing contracts only: the protocols are not `runtime_checkable`, so `isinstance` checks against them do not work.

## Adding a new annotation source

To add a new annotation source (e.g., OMIM):

1. Define the Protocol in `protocols.py`:

    ```python
    class OMIMDatabase(Protocol):
        def load(self, reference_path: Path) -> None: ...
        def lookup_batch(
            self, variants: list[tuple[str, int, str, str]]
        ) -> list[Optional[str]]: ...
    ```

2. Write the pure-Python implementation in `annotation/omim.py`.

3. Optionally write an accelerated implementation in `annotation/omim_polars.py`.

4. Update `AnnotationEngine.__init__` to build the backend (with fallback logic).

5. Update `AnnotationEngine._annotate_batch` to call the new backend and incorporate results into `AnnotatedVariant`.

6. If the annotation adds a new field, update the `AnnotatedVariant` dataclass in `models/variant.py`.

## Adding a new evidence tag

To add a new ACMG evidence criterion:

1. Add the tag to the `EvidenceTag` enum in `models/variant.py`.
2. Add its strength to `EVIDENCE_STRENGTH_MAP`.
3. Add an `_evaluate_*` method to `ACMGClassifier` in `classification/acmg.py`.
4. Call it from `_assign_tags`.
5. Update the point values or tier thresholds in `classification/points.py` if the new strength tier changes them.

## Cache layer

`_internal/cache.py` provides transparent pickle caching for expensive reference file parsing. The flow:

1. The loader calls `try_load_cache(source_path, tag=None)`.
2. The cache looks for a `.vartriage.cache` file next to the source.
3. If the cache exists, has a matching version stamp (vartriage version, Python major.minor, and the pandas/pyranges/polars backend versions), and the source mtime hasn't changed, it deserializes and returns the data.
4. On a miss the loader parses the source itself and calls `try_write_cache(source_path, data, tag=None)`, which writes atomically (temp file + `os.rename`).

Currently cached: the pyranges GTF frames (tag `pyranges-slim`), the pure-Python GTF interval trees, the CADD, REVEL and SpliceAI score dicts, and the polars gnomAD and ClinVar frames. A tabix-indexed REVEL or gnomAD file is read in place and not cached.

Cache invalidation triggers:

- Source file mtime changes (you downloaded a new GENCODE release, etc.)
- vartriage version changes (internal data structures may have changed)
- Python major.minor changes
- pandas / pyranges / polars backend version changes (a cache pickles backend objects, so a backend upgrade can otherwise make a stored cache deserialize into an object the current backend mishandles)
- Cache file deleted manually

The atomic write ensures a crash during serialization won't leave a corrupt cache.

## Frequency backend routing

`AnnotationEngine` selects the frequency backend based on the file extension of `gnomad_path`:

| Extension | Backend | Memory profile |
| --- | --- | --- |
| `.vcf.bgz`, `.vcf.gz` | `TabixFrequencyDatabase` | Near-zero (queries on the fly) |
| `.tsv`, `.tsv.gz` | `PolarsFrequencyDatabase` or `DictFrequencyDatabase` | Full dict in RAM |

`TabixFrequencyDatabase` uses pysam's `TabixFile` to query the bgzipped VCF by region. Each batch of variants is looked up individually by `chrom:pos`. This is slower per-query than the dict backend but uses no memory for the reference file, making it practical for full gnomAD (17 GB compressed).

The dict/polars backends remain the better choice when the file fits in RAM and you're annotating large batches.

## Scoring model (v0.8.0+)

Two scoring paths coexist:

- **Composite rank** (legacy, v0.1.0): weighted average of normalized CADD and REVEL. When SpliceAI is available (v0.4.0+), weights are 0.5/0.3/0.2 (REVEL/CADD/SpliceAI). Falls back to proportional redistribution when scores are missing.
- **Prioritization score** (v0.8.0+): literature-validated scoring. Takes the maximum of the available REVEL, SpliceAI and CADD Phred/99 (capped at 1.0) scores; the variant consequence is not used. The recommended ranking method.

Both are present in output for backward compatibility. `composite_rank` is deprecated; no removal version is set.

## Memory model

The pipeline reads the input VCF in batches (default 10,000 variants), so the input itself is never held whole. The final `ClassifiedVariant` list is accumulated for report generation and grows with the number of variants that pass filtering. In the measured exome runs every input variant reached the output.

Most of the memory goes to reference data, not to the input. The GTF frames, and any reference file loaded into a dict, stay in memory for the whole run. Peak memory therefore depends on which reference files are given and in which form:

| Reference | In memory | On disk, read per batch |
| --- | --- | --- |
| GTF | Slim pyranges frames, always (the GENCODE v46 exome run without REVEL peaks at 1.6 GB in total) | |
| REVEL | Plain `.tsv` (about 8 to 9 GB for the genome-wide table) | Bgzipped with a tabix index |
| gnomAD | `.tsv`, `.tsv.gz` | `.vcf.gz`, `.vcf.bgz` with a tabix index, or remote |
| CADD | Local `--cadd-scores` file, always | Remote (`--cadd-remote`) |
| SpliceAI | Local `--spliceai-scores` file, always | OpenCRAVAT SQLite (`--spliceai-db`) |
| ClinVar | Always | |

A local CADD or SpliceAI file is loaded whole, so only a file restricted to the regions of interest is practical; a genome-wide CADD or SpliceAI file does not fit in memory on a typical machine. ClinVar memory has not been measured. Measured figures for the exome, a slice and the eRepo benchmark are in [runtime and memory](validation.md#runtime-and-memory), each tied to the commit it was measured on. Release 0.1.0 measured a 4M-variant genome under 2 GB. That was before FASTA codon resolution, the transcript index, the splice checks and the later reference inputs were added, and it has not been re-measured since, so it is not a current bound.

The chunked fallback in `PrioritizationEngine` reduces batch sizes on `MemoryError` (cap: 500K per chunk). It bounds per-batch work only and does not reduce the reference data held in memory.
