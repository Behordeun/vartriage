# Pipeline Stages

## Data flow

```text
[QCPreflight] → VCFParser → [SampleExtractor|InheritanceFilter] → [RegionFilter] → QualityFilter → AnnotationEngine → [GeneFilter] → [GeneKnowledgeAnnotator] → PrioritizationEngine → [PhenotypeBoost] → ACMGClassifier → ReportGenerator
```

Stages in brackets are optional. They activate based on configuration:

- `QCPreflight` runs by default from the CLI (`--assay-type` picks the threshold preset) and is skipped with `--skip-qc`; from Python it runs only when `PipelineConfig.qc` is set
- `SampleExtractor` activates with `--sample` (mutually exclusive with InheritanceFilter)
- `InheritanceFilter` activates with `--proband/--mother/--father`
- `RegionFilter` activates with `--regions`
- `GeneFilter` activates with `--gene-list`
- `SecondaryFindingsFilter` activates with `--secondary-findings`
- `GeneKnowledgeAnnotator` activates when any of `--hpo-terms`, `--inheritance-mode`, `--flag-actionable`, `--filter-actionable-only` or `--knowledge-dir` is given (bundled data is used unless `--knowledge-dir` overrides it)
- `PhenotypeBoost` activates with `--hpo-terms`

Each stage consumes an iterator and yields an iterator. Only one batch lives in memory at a time.

## QC Pre-flight (optional)

**Classes:** `QCComputer`, `QCValidator`

Runs before annotation to assess whether the input sample is biologically plausible. Streams the VCF once (independent of the annotation pass), counting transitions/transversions, het/hom genotypes, insertions/deletions, and per-chromosome variants.

**Input:** File path to a VCF file.

**Output:** A `QCReport` with per-metric checks and an overall PASS/WARN/FAIL verdict. Printed to stderr and exposed via `Pipeline.qc_report`.

**Behavior:**

- Single streaming pass, no annotation lookups, no random access (O(N) time, O(contigs) memory)
- Validates Ti/Tv, het/hom, variant count, and ins/del against the assay-specific preset (`wgs`, `wes`, `panel`)
- Het/hom requires a sample; single-sample VCFs auto-detect it
- Metrics with no data (no indels, no genotype calls) are reported as WARN and can raise the overall verdict to WARN
- With `--strict-qc`, a FAIL verdict halts the pipeline with exit code 3 before annotation
- Without `--strict-qc`, WARN and FAIL are logged and the pipeline proceeds

See the [Quality Control Guide](quality-control.md) for metric definitions, thresholds, and CLI reference.

## VCF Parsing

**Class:** `VCFParser`

Streams `Variant` records from `.vcf` or `.vcf.gz` files using pysam (htslib wrapper). Compressed files require a `.tbi` tabix index.

**Input:** File path to a VCF file.

**Output:** Iterator of `Variant` dataclass instances.

**Behavior:**

- Validates the VCF header at construction (fail-fast on missing `##fileformat` or `#CHROM`)
- Yields one record at a time, no buffering
- Multiallelic sites: takes the first ALT allele (split upstream)
- Missing QUAL becomes `None`
- FILTER field preserved as-is ("PASS", ".", or semicolon-joined filter names)

**Errors:**

- `FileNotFoundError` if VCF or `.tbi` index missing
- `ParseError` on malformed headers or data lines

## Sample Extraction (optional, v0.3.0+)

**Class:** `SampleExtractor`

Extracts a single sample from multi-sample VCFs, keeping only variants where the named sample carries an alternate allele.

**Input:** Iterator of `Variant` (with `_pysam_samples` in info dict).

**Output:** Iterator of `Variant` (subset, with `sample_gt`, `sample_name` and, when the VCF has them, `sample_gq`, `sample_dp` and `sample_ad` in info dict).

**Behavior:**

- Looks up the named sample in the VCF header
- Filters to variants where the sample's genotype contains at least one alt allele
- Optionally applies a genotype quality (GQ) threshold
- Variants below GQ threshold are dropped
- After annotation, `zygosity` and `quality_metrics` on `AnnotatedVariant` are set from these values. The inheritance filter (trio mode) attaches the same keys for the proband, so trio runs get them too.

`zygosity` is Heterozygous, Homozygous_Alt, Hemizygous (a haploid call) or Unknown (a missing or partly missing call, or one that does not carry this ALT). For an allele split from a multi-allelic record, the GT allele numbers and the AD entry are read for that allele's own ALT index, so `1/2` is heterozygous for each ALT. `quality_metrics` holds FORMAT DP (or the sum of AD when DP is absent), GQ, and the allele balance, this ALT's AD over the sum of AD. `is_low_confidence` is not set by the pipeline. JSON output adds `zygosity`, `sample_depth`, `sample_genotype_quality` and `sample_allele_balance` together for the nuclear findings of these runs, including `Unknown` zygosity and null values the sample lacks; without `--sample` or a trio the fields are left out. Mitochondrial findings go through the mitochondrial pipeline and do not carry these fields.

**Errors:**

- `ValueError` if the sample name does not exist in the VCF header

**Configuration:** `SampleConfig(sample_name="PROBAND_01", min_gq=20)`

**CLI:** `--sample PROBAND_01 --min-gq 20`

Mutually exclusive with trio arguments (`--proband/--mother/--father`).

## Region Filtering (optional, v0.3.0+)

**Class:** `RegionFilter`

Restricts analysis to variants overlapping genomic intervals from a BED file.

**Input:** Iterator of `Variant`.

**Output:** Iterator of `Variant` (subset overlapping at least one BED interval).

**Behavior:**

- Parses BED file at construction (0-based half-open intervals)
- Builds an interval index per chromosome
- Each variant is checked for overlap with any target interval
- Variants outside all intervals are dropped

**Errors:**

- `FileNotFoundError` if BED file does not exist
- `ParseError` if the BED file is malformed (fewer than 3 columns, non-numeric coordinates)

**Configuration:** `RegionFilterConfig(bed_path=Path("target_regions.bed"))`

**CLI:** `--regions target_regions.bed`

## Quality Filtering

**Class:** `QualityFilter`

Drops variants that fail machine-level quality controls.

**Input:** Iterator of `Variant`.

**Output:** Iterator of `Variant` (subset).

**Rules:**

1. FILTER field must be `"PASS"` or `"."` (missing/not-applied)
2. QUAL score must be present and at least `min_qual` (default 20.0)

Variants with missing QUAL emit a `MissingDataWarning` before being dropped.

**Configuration:** `QualityFilterConfig(min_qual=20.0)`

## Inheritance Pattern Classification (optional)

**Class:** `InheritanceFilter`

When a proband-mother-father trio is configured, replaces SampleExtractor and classifies each variant into Mendelian inheritance patterns based on family genotypes.

**Input:** Iterator of `Variant` (with `_pysam_samples` in info dict).

**Output:** Iterator of `Variant` (with `inheritance_pattern`, `sample_gt`, `sample_name` in info dict).

**Patterns classified:**

| Pattern | Condition |
| --------- | ----------- |
| de_novo | Proband has alt, both parents hom-ref |
| dominant | Proband het, exactly one parent het |
| recessive | Proband hom-alt with both parents het, or (consanguinity) one parent het and the other het, hom-alt, or unavailable |
| compound_het | Two+ het variants in same gene from different parents (trans) |
| x_linked | ChrX variant, proband has alt, mother is het carrier |

A single variant can carry multiple labels when it satisfies more than one rule. Variants where the proband is hom-ref or has missing genotype are skipped.

When a gene-inheritance map is supplied, inheritance calls incompatible with the gene's expected mode are dropped: a dominant-only gene keeps dominant and de_novo calls, a recessive gene keeps recessive and compound_het calls, and an X-linked gene keeps x_linked calls. A gene absent from the map, or no map at all, leaves all patterns in place.

Compound het requires gene annotation, so the pipeline positions InheritanceFilter after AnnotationEngine when compound_het is in the patterns list.

**Configuration:** `InheritanceConfig(proband="CHILD", mother="MOM", father="DAD")`

**CLI:** `--proband CHILD --mother MOM --father DAD [--inheritance-pattern de_novo ...]`

Mutually exclusive with `--sample`.

## Annotation

**Class:** `AnnotationEngine`

Enriches each variant with three annotations, processed in configurable batches (default 10,000).

**Input:** Iterator of `Variant`.

**Output:** Iterator of `AnnotatedVariant`.

**Annotations added:**

| Annotation | Source | Lookup method |
| ------------ | -------- | --------------- |
| Functional consequence | GTF/GFF gene models | Coordinate overlap |
| Population frequency | gnomAD | Exact match (chrom, pos, ref, alt) |
| ClinVar assertion | ClinVar | Exact match (chrom, pos, ref, alt) |

**Backend auto-detection:**

The engine picks the fastest available backend at construction:

- Consequence: PyRanges (if installed) or pure-Python sorted interval tree
- Frequency: Polars (if installed) or dict-based lookup; tabix VCF (zero-memory) for `.vcf.bgz`/`.vcf.gz` gnomAD files
- ClinVar: Polars (if installed) or dict-based lookup

Both produce the same results. The accelerated backends run faster on large reference files.

**Codon-level consequence calling (v0.8.0+):**

When `reference_fasta_path` is configured, the engine uses actual amino acid comparison for SNVs in CDS regions instead of the positional heuristic. `TranscriptCDSIndex` maps genomic coordinates to CDS positions via the GTF, then `CodonResolver` extracts the reference codon from FASTA, substitutes the variant base, translates both, and compares. Correctly distinguishes synonymous, missense, and nonsense. Without FASTA, the fallback heuristic ("SNV in CDS = Missense") is used.

**Variant normalization (v0.8.0+):**

When a reference FASTA is available, indels are left-aligned and trimmed before database lookups. This reduces silent lookup failures from representation differences between callers and databases. The algorithm follows Tan et al. 2015 with a 1000-iteration safety cap.

**Population-specific frequencies (v0.9.0+):**

When gnomAD data includes per-population columns (AFR, AMR, ASJ, EAS, FIN, NFE, SAS), these are stored in `PopulationFrequencies` on `AnnotatedVariant`. PM2 checks ALL populations below threshold. BA1/BS1 check if ANY population exceeds threshold.

**Missing data handling:**

- Variant queried in gnomAD and not found: `allele_frequency=None`, `frequency_unknown=True`, `frequency_state=CONFIRMED_ABSENT`, emits `MissingDataWarning`.
- Variant unconsulted (gnomAD reference omitted or annotation not configured): `allele_frequency=None`, `frequency_unknown=False`, `frequency_state=None`, records `gnomAD` in missing sources and does not fire PM2.
- Remote gnomAD lookup failed (network error or open circuit breaker): `allele_frequency=None`, `frequency_unknown=False`, `frequency_state=LOOKUP_FAILED`, emits `MissingDataWarning(reason="lookup_failed")`, does not fire PM2.
- Variant not in ClinVar: `clinvar_assertion=None`, `clinvar_unknown=True`, emits `MissingDataWarning`.

**Configuration:** `AnnotationConfig(gene_annotation_path, gnomad_path=None, clinvar_path=None, reference_fasta_path=None, batch_size=10_000)`

## Gene Filtering (optional)

**Class:** `GeneFilter`

Restricts the annotated variant stream to only those variants whose gene symbol appears in a user-supplied text file.

**Input:** Iterator of `AnnotatedVariant`.

**Output:** Iterator of `AnnotatedVariant` (subset).

**Behavior:**

- Loads a plain text file at construction: one gene symbol per line, comment lines (`#`) and blank lines skipped
- Normalizes all symbols to uppercase for case-insensitive matching
- Yields only variants whose `gene_name` (from annotation) matches a gene in the set
- Intergenic variants (`gene_name=None`) are silently excluded
- After the stream is consumed, logs a WARNING listing any panel genes with zero matching variants

**Errors:**

- `FileNotFoundError` if the gene list file does not exist
- `ValueError` if the file contains zero valid gene symbols

**Configuration:** `GeneFilterConfig(gene_list_path=Path("my_panel.txt"))`

## Secondary Findings Screening (`--secondary-findings`)

**Class:** `SecondaryFindingsFilter`

Marks variants in the 81 ACMG Secondary Findings (SF v3.2) medically actionable genes. It is off by default and runs only when `--secondary-findings` (or `PipelineConfig(secondary_findings=True)`) is set, right after the gene list filter.

**Input:** Iterator of `AnnotatedVariant`.

**Output:** Iterator of `AnnotatedVariant`, with `secondary_finding=True` set on variants in SF genes.

**Behavior:**

- Loads the built-in gene list from `vartriage/data/acmg_sf_v3.2.txt` (shipped as package data)
- With `--gene-list`, variants in SF genes are kept even when the gene is not on the list; all other variants outside the list are still dropped
- Without `--gene-list`, nothing is dropped and SF-gene variants are only marked
- JSON output adds `"secondary_finding": true` to those records. The key is absent for every other record
- CSV, VCF and clinical reports do not show the mark, and clinical reports have no secondary findings section
- `run_to_classification` (used by cohort analysis) applies the same stage when the config enables it; the cohort CLI does not
- `is_secondary_finding(gene_name)` and `split_stream()` remain available for direct use in Python

## Prioritization

**Class:** `PrioritizationEngine`

Filters by allele frequency and computes composite pathogenicity scores.

**Input:** Iterator of `AnnotatedVariant`.

**Output:** Iterator of `ScoredVariant` (sorted descending by composite rank within each batch).

**Two phases:**

1. **No frequency gate:** `PrioritizationEngine` no longer drops variants by allele frequency (`engine.py` states that all variants pass through scoring). The `max_allele_frequency` option is retained for backward compatibility and has no effect; frequency-based benign evidence is assigned by BA1 and BS1 in the classifier.

2. **Composite scoring:** Normalizes and combines CADD + REVEL + SpliceAI scores:
   - CADD normalized: `min(cadd_phred / 99.0, 1.0)`
   - Three scores present: `(REVEL * 0.5) + (CADD_normalized * 0.3) + (SpliceAI * 0.2)`
   - Two scores present: weights redistribute proportionally among available scores
   - Single score present: used as-is
   - Falls back to legacy 0.6/0.4 formula when SpliceAI is not configured
   - Variants without any scores get `composite_rank=None` and sort last

**Memory safety:** On `MemoryError`, automatically retries with smaller chunk sizes (capped at 500,000 per chunk).

**Prioritization score (v0.8.0+):**

A separate `prioritization_score` field uses literature-validated scoring:

The score is the maximum of whichever of these are available (the variant's consequence is not used):

- REVEL score
- SpliceAI delta score
- CADD Phred / 99 (capped at 1.0), matching the composite-rank normalization

This is the recommended ranking method. `composite_rank` (legacy weighted average) is kept for backward compatibility but deprecated. Both are present in output; no removal version is set for `composite_rank`.

**Configuration:** `PrioritizationConfig(max_allele_frequency=0.01, cadd_scores_path=None, revel_scores_path=None, spliceai_scores_path=None, spliceai_db_path=None, batch_size=10_000, spliceai_from_gnomad=False)`. `spliceai_scores_path` and `spliceai_db_path` are mutually exclusive, a configured SpliceAI file or database takes precedence over `spliceai_from_gnomad`, and `max_allele_frequency` has no effect

## ACMG Classification

**Class:** `ACMGClassifier`

Assigns ACMG/AMP 2015 evidence tags and determines final classification.

**Input:** Iterator of `ScoredVariant`.

**Output:** Iterator of `ClassifiedVariant`.

**Evidence criteria evaluated:**

Pathogenic criteria:

| Tag | Strength | Condition |
| ----- | ---------- | ----------- |
| PVS1 | Very Strong | Nonsense or frameshift in a gene with an established LoF mechanism (ClinGen-curated set); canonical +/-1/2 splice variant in such a gene whose exon skip shifts the frame and can trigger NMD; or another splice-site window variant with SpliceAI > 0.8 |
| PVS1_Strong | Strong | PVS1 downgraded: gene not on the curated LoF-mechanism set, or the null variant escapes NMD (last exon, within 50 nt of the final junction, or single-exon gene). Also a canonical splice variant whose exon skip removes more than 10% of the protein |
| PVS1_Moderate | Moderate | Canonical splice variant whose exon skip removes 10% or less of the protein, or skips the start-codon exon |
| PS1 | Strong | Same amino acid change as established ClinVar Pathogenic, via different nucleotide (requires protein index + codon resolution) |
| PM1 | Moderate | Missense in a critical functional domain (missense constraint region, gnomAD mis_z > 3.09) |
| PM2 | Supporting | All population AFs < 0.0001, or confirmed absent from gnomAD (population-specific when available; unconsulted data never triggers PM2) |
| PM4 | Moderate | In-frame insertion/deletion or stop-loss variant not flagged as repetitive (a variant without a repeat INFO flag counts as non-repetitive) |
| PM5 | Moderate | Novel missense at an amino acid position with known pathogenic missense in ClinVar (requires protein index) |
| PP3 | Supporting | REVEL > 0.644, SpliceAI > 0.5 on a splice-adjacent variant, or CADD Phred >= 22.7 when no REVEL score is available |
| PP3 | Moderate | REVEL > 0.773 (ClinGen-calibrated, Pejaver et al. 2022), or CADD Phred >= 28.1 when no REVEL score is available |
| PP3 | Strong | REVEL > 0.932 (Pejaver et al. 2022) |
| PP5 | Supporting | ClinVar Pathogenic, no conflicting Benign/Likely_Benign. No PP5 when the review status is no assertion criteria or conflicting |
| PP5_Strong | Strong | ClinVar Pathogenic with review status "reviewed by expert panel" |

Benign criteria:

| Tag | Strength | Condition |
| ----- | ---------- | ----------- |
| BA1 | Standalone | Any population AF > 5% (overrides all pathogenic evidence) |
| BS1 | Strong | Any population AF > 1% (only when BA1 not already assigned) |
| BP1 | Supporting | Missense in a gene where LoF is the established mechanism and missense is not known pathogenic |
| BP3 | Supporting | In-frame indel flagged as repetitive in the VCF INFO field, without functional domain disruption |
| BP4 | Supporting | Missense with REVEL < 0.290, missense with CADD Phred < 10 when no REVEL score is available, or other consequences with CADD Phred < 10 (never for nonsense, frameshift, stop-loss or in-frame indels) |
| BP4 | Moderate | Missense with REVEL < 0.183 (ClinGen-calibrated, Pejaver et al. 2022) |
| BP7 | Supporting | Synonymous with SpliceAI < 0.1 |

BS2 (strong benign) is emitted for a variant observed homozygous in gnomAD when the gene is associated with a dominant disorder, using the gnomAD homozygote count (nhomalt / AC_Hom). It does not fire for recessive genes, where homozygous carriers are expected. BS1 plus BS2 (-8 points) reaches Benign (<= -7).

**Combining (ClinGen SVI point system, Tavtigian et al. 2018, 2020):**

Each criterion contributes signed points by strength (Supporting 1, Moderate 2, Strong 4, Very Strong 8; benign negated). The classifier sums them and maps the total through the Tavtigian threshold ladder:

- **Pathogenic:** total >= 10
- **Likely_Pathogenic:** total 6 to 9
- **VUS:** total 0 to 5 (insufficient net evidence in either direction)
- **Likely_Benign:** total -6 to -1
- **Benign:** total <= -7, or BA1 (standalone override)

Opposing evidence resolves by arithmetic rather than forcing VUS whenever both signs are present. BA1 is standalone: when assigned, it overrides all pathogenic evidence and forces a Benign classification.

When a required data source is unavailable for a criterion, that tag is omitted and the source name is recorded in `missing_data_sources`.

## Report Generation

**Class:** `ReportGenerator`

Serializes classified variants to JSON, CSV, PDF, or clinical report formats.

**Input:** Sequence of `ClassifiedVariant` + output path.

**Output:** File at the specified path.

**Formats:**

- **JSON:** Array of variant objects with all fields
- **CSV:** One row per variant, header row included
- **PDF:** Formatted clinical report (requires `reportlab` or uses fallback renderer)
- **VCF:** Bgzipped VCF with tabix index, injecting VARTRIAGE_* INFO fields for classified variants
- **Clinical HTML/PDF/DOCX:** Structured clinical reports with evidence narratives (see below)

**Atomicity:** Writes to a temp file first, then performs an atomic rename. If the write fails, no partial output exists at the target path.

**Configuration:** `ReportConfig(output_format="json")`

## Clinical Report Generation

**Class:** `ClinicalReportGenerator`

Produces structured clinical-style variant reports (research use only) with a reviewer sign-off block from ClassifiedVariant data. Activated when `--output-format` is `clinical-html`, `clinical-pdf`, or `clinical-docx`.

**Input:** Iterator of `ClassifiedVariant` + `ClinicalReportConfig` + output path.

**Output:** Clinical report file + `.audit.json` sidecar.

**Report sections (in order):**

1. **Header:** patient ID, panel name, analysis date (ISO 8601), pipeline version.
2. **Executive Summary:** total variants analyzed, count per classification tier (Pathogenic, Likely_Pathogenic, VUS).
3. **Findings Table:** variants ranked by tier (Pathogenic first), then by composite rank descending within tier. With `--hpo-terms` the composite rank is multiplied by the phenotype boost for ordering, and the rank cell shows the adjusted value when the boost changed it.
4. **Evidence Cards:** one per variant. Each card contains gene name, consequence, population frequency, predictor scores, ClinVar data, inheritance pattern, and ACMG criteria with plain-language explanations.
5. **Limitations:** lists any data sources that were unavailable during classification.
6. **Methodology:** pipeline version, reference file paths, classification parameters, analysis timestamp.
7. **Sign-off:** placeholder fields for reviewer name, review date, and digital signature.

**Evidence narratives:**

The `EvidenceNarrativeBuilder` transforms raw ClassifiedVariant fields into human-readable text using hardcoded string templates. No LLM or generative AI is invoked. Each narrative includes:

- Gene name and protein consequence
- Allele frequency with denominator context (e.g., "0.000008 (1 in 125,000)")
- Predictor scores with scale context (e.g., "REVEL: 0.95 (scale 0-1)"; the generated text currently also prints a fixed "threshold 0.7" for REVEL, which does not match the PP3 cutoffs of 0.644, 0.773 and 0.932)
- ACMG evidence tags with one-sentence explanations of why each tag fired
- Inheritance pattern when available
- Notes on missing data sources

**Audit trail:**

A `.audit.json` sidecar is written alongside the report. Contains:

- Run manifest: all config parameters, reference file paths with SHA-256 checksums, pipeline version, execution timestamp, Python version, platform
- Decision log: one entry per variant with evidence tags assigned, tags skipped (with reasons), intermediate scores, and final classification

**Output formats:**

- `clinical-html`: Self-contained HTML with inlined CSS. No external stylesheets, no JavaScript. Viewable offline in any browser.
- `clinical-pdf`: Renders the HTML to PDF via WeasyPrint. Raises `ImportError` if weasyprint is not installed. Text remains selectable.
- `clinical-docx`: Word document via python-docx. Uses Heading 1, Heading 2, Normal, and Table Grid styles. Raises `ImportError` if python-docx is not installed.

**Empty variant handling:**

When zero variants pass triage, the report includes all sections with zero counts and a statement: "No variants meeting triage criteria were identified within the requested panel target areas."

**Configuration:** `ClinicalReportConfig(patient_id="...", panel_name="...", output_format="clinical-html")`
