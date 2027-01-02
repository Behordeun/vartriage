# vartriage

[![CI](https://github.com/Behordeun/vartriage/actions/workflows/ci.yml/badge.svg)](https://github.com/Behordeun/vartriage/actions/workflows/ci.yml) [![Publish to PyPI](https://github.com/Behordeun/vartriage/actions/workflows/publish.yml/badge.svg)](https://github.com/Behordeun/vartriage/actions/workflows/publish.yml) [![CodeQL](https://github.com/Behordeun/vartriage/actions/workflows/codeql.yml/badge.svg)](https://github.com/Behordeun/vartriage/actions/workflows/codeql.yml) [![Deploy Docs](https://github.com/Behordeun/vartriage/actions/workflows/docs.yml/badge.svg)](https://github.com/Behordeun/vartriage/actions/workflows/docs.yml) [![GIAB Validation](https://github.com/Behordeun/vartriage/actions/workflows/validation.yaml/badge.svg)](https://github.com/Behordeun/vartriage/actions/workflows/validation.yaml)

Streaming computational variant triage and VUS stratification library for gene panels and whole genomes. VCF in, ACMG-classified report out.

```bash
pip install vartriage[all]
vartriage --vcf patient.vcf.gz --output report.html --output-format clinical-html \
  --patient-id PAT-001 --panel-name "Cardiac Panel v3" --use-bundles
```

**What it does:** VarTriage is a research-use computational triage pre-filter and VUS stratifier for gene-panel and genome sequencing data. It applies quality filtering, consequence annotation (GENCODE, with codon-level resolution via reference FASTA), population frequency lookup (gnomAD, population-specific via local files, remote tabix, or API), pathogenicity scoring (CADD/REVEL/SpliceAI with ClinGen-calibrated thresholds), gene-disease linkage (OMIM/ClinGen/HPO/gnomAD constraint), phenotype-driven prioritization, ACMG/AMP classification with strength modulation (PVS1, PS1, PM1, PM2, PM4, PM5, PP3, PP5, BA1, BS1, BS2, BP1, BP3, BP4, BP7), ClinGen SVI point-system combining (Tavtigian et al. 2018, 2020), trio inheritance analysis, multi-sample cohort analysis (recurrence, gene burden), ACMG Secondary Findings screening, **structural variant triage (ClinGen 2020 framework)**, **mitochondrial variant analysis (mtDNA-specific classification with heteroplasmy, MITOMAP, and HelixMTdb)**, **remote tabix scoring (CADD/gnomAD via HTTP byte-range, no 80 GB download)**, **VCF quality control (Ti/Tv, het/hom, variant count sanity checks with strict-gate support)**, and clinical report generation with audit trail and computational-only disclaimer.

**Why use it:**

- Single Python package, no Java/Perl/Spark dependencies
- Streams the input VCF; an exome of 26,895 variants classifies in 21 seconds without a frequency source, at a peak of 1.4 GB RAM with a tabix-indexed REVEL table, so it runs on an 8 GB machine. The first run on a new GTF builds its cache and peaks at 6.6 GB, and loading the plain REVEL TSV into memory raises the peak to 10.6 GB. These figures cover exomes and panels with gnomAD local-indexed or remote. Local CADD and SpliceAI files and ClinVar load whole into memory, and whole genomes have not been re-measured ([runtime and memory](docs/validation.md#runtime-and-memory), [memory model](docs/architecture.md#memory-model))
- Codon-level consequence calling with reference FASTA (correct missense vs synonymous)
- Benign + pathogenic ACMG criteria (ClinGen-calibrated, including benign BP1, BP3, BP4, BP7, BS1, BS2, BA1): classifies variants across all 5 tiers
- ClinGen SVI point-system combining (Tavtigian et al. 2018, 2020): signed points summed per variant and mapped through the Tavtigian threshold ladder; opposing evidence nets by arithmetic
- Gene-disease linkage: OMIM, ClinGen validity, HPO phenotype matching, gnomAD constraint, actionability
- Phenotype-driven: `--hpo-terms` boosts variants in genes matching patient symptoms
- Trio-aware: de novo, dominant, recessive, compound het, X-linked
- ACMG Secondary Findings (SF v3.2): screens 81 medically actionable genes
- Score bundle downloader: `vartriage bundle download --bundle clinvar` fetches and prepares reference files
- API mode: annotate gene panels via Ensembl VEP + ClinVar + gnomAD API with zero local files
- Outputs: JSON, CSV, PDF, HTML clinical reports, IGV-loadable annotated VCF
- Structural variant triage: ClinGen 2020 framework for DEL/DUP/INV/INS/BND/CNV
- Mitochondrial variant analysis: automatic chrM detection, heteroplasmy quantification, MITOMAP/HelixMTdb annotation, mtDNA-specific classification
- Remote tabix scoring: query CADD (80 GB) and gnomAD (15+ GB) via HTTP byte-range without local downloads (`--cadd-remote cadd-v1.7-grch38`)
- Typed API with Protocol-based backends

**Benchmarks:**

| Workload                       | Variants | Wall time | Peak RSS |
| ------------------------------ | -------- | --------- | -------- |
| WGS QC only                    | 4M       | 156 s     | 122 MB   |
| chr22 full annotation (GIAB)   | 50K      | 30 s      | ~670 MB  |
| chr22 annotation (100K gnomAD) | 130K     | 19.5 s    | 453 MB   |

*Measured on vartriage 0.17.2 and earlier, not re-measured for 1.5.0. The 4M-variant WGS QC row has no recorded source in the repository.*

Reference files are cached after first parse. Subsequent runs load from cache in seconds.

**Validation (ClinVar expert-panel benchmark):** 22,113 ClinVar expert-panel and practice-guideline variants from the 2026-09-28 release (12,545 expert P/LP, 5,621 expert B/LB, 3,947 expert VUS), run through the full pipeline from pinned inputs. Two runs from an empty cache gave identical results. `scripts/reproduce_benchmark.py run --benchmark erepo --references-dir <dir> --out-dir <dir>` reruns it and checks every count ([Reproducing the benchmarks](docs/reproducing-benchmarks.md)).

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP calls against expert P/LP and B/LB) | 0.999 | [0.998, 0.999] | 6,831 |
| PPV counting P/LP calls on expert VUS as unsupported | 0.984 | [0.981, 0.987] | 6,933 |
| Overall pathogenic sensitivity | 0.544 | [0.535, 0.553] | 12,545 |
| Frameshift sensitivity | 0.861 | [0.851, 0.870] | 5,409 |
| Nonsense sensitivity | 0.772 | [0.753, 0.789] | 2,046 |
| Missense sensitivity | 0.062 | [0.054, 0.070] | 3,248 |
| Splice-site sensitivity | 0.285 | [0.262, 0.310] | 1,361 |
| Specificity | 0.996 | [0.993, 0.998] | 2,248 |

All intervals are 95% Wilson score intervals. The run leaves out SpliceAI (its scores are distributed behind a sign-in and cannot be pinned), so splice-site variants reach PVS1 only at a canonical +/-1 or +/-2 position. It also leaves out the ClinVar protein index and ClinVar annotation, because ClinVar supplies the truth labels, so PS1, PM5, BP1 and PP5 cannot fire.

**Reading the figures:**

VarTriage is a research-use computational triage pre-filter and VUS stratifier, not a diagnostic classifier.

- **High precision.** 8 of 6,831 P/LP calls land on an expert B/LB variant. Counting the 102 P/LP calls on expert VUS as unsupported gives a PPV of 0.984.
- **Missense ceiling.** Under the ClinGen SVI point system, PP3 at Strong (+4) plus PM2 at Supporting (+1) reaches +5, which is a VUS. Likely Pathogenic needs +6, so a missense variant needs another criterion. In this run only PM1 can supply it, which is why missense sensitivity is 0.062.
- **Null variants.** Frameshift and nonsense variants in genes with an established loss-of-function mechanism earn PVS1 at Very Strong (+8) and carry most of the true positives. One that escapes nonsense-mediated decay (in the last exon, or within 50 coding bases of the last exon-exon junction) gets Strong instead and needs other evidence to reach Likely Pathogenic. A canonical splice-site variant earns Very Strong only when its exon skip shifts the reading frame; smaller in-frame skips get PVS1 at Moderate or Strong and stay VUS without other evidence.
- **Expert VUS.** 90.2% of expert VUS stay VUS.

See [the validation guide](docs/validation.md) for the full breakdown by consequence, the Stage 3 benchmark and the historical runs.

**Known limitations:**

- Missense variants lacking functional or case-level evidence are held at VUS per ClinGen SVI rules; manual review or orthogonal assays are required to clear them.
- Validation is concordance against ClinVar expert panel submissions; an orthogonal prospective cohort is required for clinical-grade diagnostic deployment.
- BS2 (observed in healthy controls) is emitted for dominant-disorder genes when gnomAD homozygote counts are available; it does not fire for recessive genes or without homozygote-count data.
- BP6 (reputable source reports benign without criteria) and functional criteria (BS3/PS3) cannot be evaluated purely in-silico and require clinical or experimental evidence.

## Install

```bash
pip install vartriage
```

Optional extras:

```bash
pip install vartriage[accelerated]   # polars + pyranges backends
pip install vartriage[pdf]           # reportlab PDF reports (Python 3.11+ only)
pip install vartriage[clinical]      # weasyprint (Python 3.11+ only) + python-docx for clinical HTML/PDF/DOCX reports
pip install vartriage[api]           # httpx for API annotation mode
pip install vartriage[all]           # everything
```

## CLI

```bash
vartriage --vcf sample.vcf.gz --output candidates.json
```

### Score bundles

Download reference files automatically:

```bash
# See available bundles
vartriage bundle list

# Download ClinVar + gnomAD for chr22
vartriage bundle download --bundle clinvar
vartriage bundle download --bundle gnomad-exomes-chr22

# Run with auto-resolved reference paths
vartriage --vcf sample.vcf.gz --output results.json --use-bundles
```

The gnomAD bundle covers chromosome 22 only, and there is no CADD bundle (use `--cadd-scores` or `--cadd-remote`).

### API mode

Annotate variants via remote APIs with zero local reference files:

```bash
# Gene panel, no downloads needed
vartriage --vcf panel.vcf --output results.json --mode api

# Hybrid: local gnomAD, API for consequence and ClinVar
vartriage --vcf panel.vcf --output results.json --mode hybrid --gnomad gnomad.tsv

# With NCBI API key for faster ClinVar queries
vartriage --vcf panel.vcf --output results.json --mode api --api-key YOUR_KEY
```

Queries Ensembl VEP, ClinVar, CADD, and SpliceAI. Responses are cached in SQLite for instant re-runs. See [API Mode Guide](https://github.com/Behordeun/vartriage/blob/main/docs/api-mode.md) for configuration and performance details.

### Cohort analysis

Analyze multiple samples together to find shared variants, compute recurrence frequencies, and generate per-gene burden reports:

```bash
# Multiple VCF files directly
vartriage cohort --vcf sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
  --output cohort_results/ --cohort-name "cardiac_cohort"

# From a manifest file (one VCF path per line, optional tab-separated labels)
vartriage cohort --manifest samples.tsv --output cohort_results/ \
  --cohort-name "cardiac_cohort" --output-format csv

# With annotation references and gene filtering
vartriage cohort --manifest samples.tsv --output cohort_results/ \
  --gene-annotation gencode.v44.gtf --gnomad gnomad.v4.sites.tsv \
  --clinvar clinvar.tsv --cadd-scores cadd.tsv --revel-scores revel.tsv \
  --gene-list cardiac_panel.txt --use-bundles

# Parallel processing with custom thresholds
vartriage cohort --manifest samples.tsv --output cohort_results/ \
  --parallel --max-workers 8 --min-recurrence 3 --max-af 0.01 --no-singletons
```

**Manifest format** - plain text, one VCF path per line. Optional tab-separated second column for sample labels:

```text
# Cardiac cohort 2026
/data/vcfs/patient_001.vcf.gz   Patient 001
/data/vcfs/patient_002.vcf.gz   Patient 002
/data/vcfs/patient_003.vcf.gz   Patient 003
```

**Output files** - three files per run:

| File                             | Contents                                                                                  |
| -------------------------------- | ----------------------------------------------------------------------------------------- |
| `{cohort_name}_variants.json`    | All cohort variants with recurrence counts, per-sample classifications, and evidence tags |
| `{cohort_name}_gene_burden.json` | Per-gene statistics: variant count, pathogenic count, penetrance, samples affected        |
| `{cohort_name}_summary.json`     | Top-level metrics: total variants, shared/singleton/universal counts, top recurrent genes |

**Key options:**

| Flag               | Default | Description                                                |
| ------------------ | ------- | ---------------------------------------------------------- |
| `--min-recurrence` | 2       | Min samples a variant must appear in; keeps singletons     |
| `--max-af`         | 0.05    | Exclude variants above this population frequency           |
| `--no-singletons`  | false   | Drop variants seen in only one sample                      |
| `--parallel`       | false   | Process samples concurrently                               |
| `--max-workers`    | 4       | Thread pool size for parallel mode                         |

Parallel mode uses `ThreadPoolExecutor`. Per-sample work is I/O-bound (pysam releases the GIL during C-level VCF parsing), so threads are effective here without needing multiprocessing.

### Gene-disease linkage

Connect variants to clinical context with phenotype-driven prioritization:

```bash
# Phenotype-driven: boost epilepsy-related genes for a seizure patient
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --hpo-terms HP:0001250,HP:0001249,HP:0002197

# Filter to autosomal recessive genes
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --inheritance-mode AR

# Flag ClinGen actionable genes (adds is_actionable, keeps every variant).
# Use --filter-actionable-only to keep only variants in actionable genes.
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --flag-actionable

# Combine all three
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --hpo-terms HP:0001250,HP:0001249 --inheritance-mode AD --flag-actionable
```

Output includes per-variant: disease associations (with MIM numbers), ClinGen validity level, gnomAD constraint metrics (pLI/LOEUF/mis_z), actionability status, and phenotype match score.

See [Gene-Disease Linkage Guide](https://github.com/Behordeun/vartriage/blob/main/docs/gene-disease-linkage.md) for data file formats, Python API usage, and validation details.

### Structural variant triage

Classify structural variants (DEL, DUP, INV, INS, BND, CNV) using the ClinGen 2020 technical standards:

```bash
# Standalone SV analysis
vartriage sv --sv-vcf sv_calls.vcf.gz --output sv_report.json \
  --gene-annotation gencode.v46.gtf \
  --dosage-sensitivity clingen_dosage.tsv \
  --gnomad-sv gnomad_sv.bed \
  --pathogenic-regions clingen_pathogenic_regions.bed

# Combined SNV + SV analysis
vartriage --vcf snv.vcf.gz --sv-vcf sv_calls.vcf.gz \
  --output report.json --gene-annotation gencode.v46.gtf
```

Pipeline: SVParser (streams from VCF) -> SVAnnotator (gene overlap, dosage sensitivity, gnomAD-SV frequency) -> SVScorer (composite pathogenicity score) -> SVClassifier (ClinGen evidence sections 1-4, 5-tier classification).

Supports Manta, DELLY, GATK-SV, GRIDSS, and LUMPY. See [Structural Variants Guide](https://github.com/Behordeun/vartriage/blob/main/docs/structural-variants.md) for the full CLI reference and Python API.

### Mitochondrial variant analysis

Automatic detection and classification of mitochondrial DNA variants using mtDNA-specific criteria:

```bash
# Automatic: chrM/MT variants in the VCF are detected and classified separately
vartriage --vcf wgs.vcf.gz --output results.json

# Custom heteroplasmy threshold (default: 1%)
vartriage --vcf wgs.vcf.gz --output results.json --mt-min-heteroplasmy 5.0

# Skip mitochondrial analysis (targeted panels without mtDNA capture)
vartriage --vcf panel.vcf.gz --output results.json --skip-mito
```

The mitochondrial pipeline uses the vertebrate mitochondrial genetic code for amino acid prediction, extracts heteroplasmy levels from AD/AF fields, queries MITOMAP for disease associations, checks HelixMTdb for population frequency, and classifies variants independently of the nuclear ACMG criteria. Results appear in a dedicated "Mitochondrial Findings" section in output reports.

See [Mitochondrial Variants Guide](https://github.com/Behordeun/vartriage/blob/main/docs/mitochondrial.md) for heteroplasmy thresholds, classification rules, and data update instructions.

### Quality control

Compute sample-level QC metrics (Ti/Tv, het/hom, variant count, ins/del) and validate them against expected ranges before annotation runs. Catches contamination, sample swaps, and caller artifacts early:

```bash
# Standalone QC check, no annotation
vartriage qc --vcf sample.vcf.gz --sample SAMPLE1 --assay-type wes

# Write a machine-readable QC report
vartriage qc --vcf sample.vcf.gz --sample SAMPLE1 --assay-type wgs \
  --output-json qc_report.json

# Gate the full pipeline: halt before annotation on any FAIL
vartriage --vcf sample.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --assay-type wgs --strict-qc

# Skip QC for a pre-validated file
vartriage --vcf sample.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv --skip-qc
```

Each metric is validated against assay-specific ranges (`wgs`, `wes`, `panel`) and reported as PASS, WARN, or FAIL with an overall verdict printed to stderr. Without `--strict-qc`, WARN and FAIL are logged and the pipeline proceeds; with `--strict-qc`, a FAIL halts before annotation and exits with code 3. Warn ranges are overridable via `--expected-titv`, `--expected-het-hom`, or a `[qc]` section in `~/.vartriage/config.toml`.

See [Quality Control Guide](https://github.com/Behordeun/vartriage/blob/main/docs/quality-control.md) for the metric definitions, thresholds, and Python API.

### Remote tabix scoring

Query CADD and gnomAD scores from public servers via HTTP byte-range requests. No local download of the 80+ GB CADD file or 15+ GB gnomAD required. A first remote gnomAD run is bound by the network, about 1.2 seconds per variant in the measured run, and later runs read the local cache. That suits gene panels and repeat runs; for a first run on an exome or genome, use a local gnomAD copy ([runtime and memory](docs/validation.md#runtime-and-memory)).

Remote lookups are not private. The server sees which byte ranges of its files are read, and those map to the genomic regions around the queried variants. API mode sends the variants themselves to the Ensembl, NCBI and gnomAD APIs. When the regions in a sample must not leave your network, use local reference files:

```bash
# CADD scores via remote tabix (named preset)
vartriage --vcf panel.vcf --output results.json \
  --gene-annotation gencode.gtf --cadd-remote cadd-v1.7-grch38

# gnomAD frequencies via remote tabix
vartriage --vcf panel.vcf --output results.json \
  --gene-annotation gencode.gtf --gnomad-remote gnomad-exomes-v4-grch38

# Both together with local ClinVar
vartriage --vcf patient.vcf.gz --output report.json \
  --gene-annotation gencode.gtf --clinvar clinvar.tsv \
  --cadd-remote cadd-v1.7-grch38 --gnomad-remote gnomad-exomes-v4-grch38

# Pinned cache for clinical reproducibility (scores never expire)
vartriage --vcf panel.vcf --output results.json \
  --cadd-remote cadd-v1.7-grch38 --remote-cache-ttl -1

# List available presets
vartriage remote list-presets
```

Scores are cached locally in SQLite (`~/.vartriage/remote_cache.db`) with a 30-day TTL by default. Local files always take priority over remote. A circuit breaker prevents the pipeline from stalling on network failures.

See [Remote Tabix Guide](https://github.com/Behordeun/vartriage/blob/main/docs/remote-tabix.md) for presets, caching, Python API, and configuration details.

### Full options

```bash
vartriage \
  --vcf sample.vcf.gz \
  --output report.json \
  --output-format json \
  --reference-fasta GRCh38.fa \
  --gene-annotation gencode.v44.gtf \
  --gnomad gnomad.v4.sites.tsv \
  --clinvar clinvar_20240101.tsv \
  --cadd-scores cadd_scores.tsv \
  --revel-scores revel_scores.tsv \
  --spliceai-scores spliceai_scores.tsv \
  --gene-list my_panel.txt \
  --regions target_regions.bed \
  --sample PROBAND_01 \
  --min-gq 20 \
  --secondary-findings
```

Clinical report options:

```bash
vartriage \
  --vcf sample.vcf.gz \
  --output clinical_report.html \
  --output-format clinical-html \
  --patient-id PAT-2026-001 \
  --panel-name "Cardiac Panel v3" \
  --gene-annotation gencode.v44.gtf \
  --gnomad gnomad.v4.sites.tsv \
  --clinvar clinvar_20240101.tsv \
  --cadd-scores cadd_scores.tsv \
  --revel-scores revel_scores.tsv \
  --spliceai-scores spliceai_scores.tsv \
  --gene-list cardiac_panel.txt
```

Formats: `clinical-html` (self-contained HTML), `clinical-pdf` (requires weasyprint), `clinical-docx` (requires python-docx). Both `--patient-id` and `--panel-name` are required for clinical formats.

Run `vartriage --help` for the complete list.

## Python API

Run the whole pipeline:

```python
from pathlib import Path
from vartriage import (
    Pipeline, PipelineConfig, AnnotationConfig,
    PrioritizationConfig, QualityFilterConfig, ReportConfig,
)

config = PipelineConfig(
    vcf_path=Path("sample.vcf.gz"),
    output_path=Path("candidates.json"),
    quality_filter=QualityFilterConfig(min_qual=30.0),
    annotation=AnnotationConfig(
        gene_annotation_path=Path("gencode.v44.gtf"),
        gnomad_path=Path("gnomad.v4.sites.tsv"),
        clinvar_path=Path("clinvar_20240101.tsv"),
    ),
    prioritization=PrioritizationConfig(
        cadd_scores_path=Path("cadd_scores.tsv"),
        revel_scores_path=Path("revel_scores.tsv"),
    ),
    report=ReportConfig(output_format="json"),
)

pipeline = Pipeline(config)
pipeline.run()
```

Or use stages individually:

```python
from vartriage import VCFParser, QualityFilter, QualityFilterConfig

with VCFParser(Path("input.vcf.gz")) as parser:
    qf = QualityFilter(QualityFilterConfig(min_qual=30.0))
    for variant in qf.apply(iter(parser)):
        print(f"{variant.chrom}:{variant.pos} {variant.ref}>{variant.alt}")
```

API mode (no local reference files needed):

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig
from vartriage.api.config import APIConfig

api_config = APIConfig.load(
    mode="api",
    genome_build="grch38",
    ncbi_api_key="your-key-here",  # or set NCBI_API_KEY env var
)

config = PipelineConfig(
    vcf_path=Path("panel.vcf"),
    output_path=Path("results.json"),
    report=ReportConfig(output_format="json"),
    api=api_config,
)

pipeline = Pipeline(config)
pipeline.run()
```

Cohort analysis across multiple samples:

```python
from pathlib import Path
from vartriage import CohortPipeline, CohortConfig, PipelineConfig, AnnotationConfig, PrioritizationConfig

cohort_config = CohortConfig(
    sample_vcfs=[
        Path("patient_001.vcf.gz"),
        Path("patient_002.vcf.gz"),
        Path("patient_003.vcf.gz"),
    ],
    output_path=Path("cohort_results/"),
    cohort_name="cardiac_cohort",
    min_recurrence=2,
    max_af_threshold=0.05,
    output_format="json",
)

# Optional: shared annotation config applied to all samples
annotation = AnnotationConfig(
    gene_annotation_path=Path("gencode.v44.gtf"),
    gnomad_path=Path("gnomad.v4.sites.tsv"),
)

pipeline = CohortPipeline(
    cohort_config=cohort_config,
    annotation_config=annotation,
)
report_paths = pipeline.run()

# Access results programmatically
for variant in pipeline.variants:
    if variant.sample_count >= 2:
        print(f"{variant.gene_name}: {variant.chrom}:{variant.pos} "
              f"in {variant.sample_count}/{variant.total_samples} samples")

for burden in pipeline.gene_burdens:
    if burden.pathogenic_count > 0:
        print(f"{burden.gene_name}: {burden.pathogenic_count} pathogenic, "
              f"penetrance={burden.penetrance:.0%}")
```

Structural variant triage:

```python
from pathlib import Path
from vartriage.structural import SVTriagePipeline, SVTriageConfig

config = SVTriageConfig(
    vcf_path=Path("sv_calls.vcf.gz"),
    output_path=Path("sv_report.json"),
    gene_annotation_path=Path("gencode.v46.gtf"),
    dosage_sensitivity_path=Path("clingen_dosage.tsv"),
    gnomad_sv_path=Path("gnomad_sv.bed"),
    pathogenic_regions_path=Path("pathogenic_regions.bed"),
)

pipeline = SVTriagePipeline(config)
output = pipeline.run()
```

## Pipeline stages

```text
[QCPreflight] → VCFParser → [SampleExtractor] → [RegionFilter] → QualityFilter → AnnotationEngine → [GeneFilter] → [SecondaryFindingsFilter] → [GeneKnowledgeAnnotator] → PrioritizationEngine → [PhenotypeBoost] → ACMGClassifier → ReportGenerator
```

Stages in brackets are optional and activate based on config.

**QC pre-flight** (`--assay-type`, `--strict-qc`, `--skip-qc`) - Streams the VCF once before annotation to compute Ti/Tv, het/hom, variant count, and ins/del ratios, then validates them against assay-specific ranges. Prints a PASS/WARN/FAIL table to stderr. With `--strict-qc`, a FAIL halts the pipeline (exit code 3) before annotation runs. Disabled with `--skip-qc`.

**Sample extraction** (`--sample`) - Pulls a single sample from multi-sample VCFs. Only variants where the named sample carries an alternate allele are kept. Optional `--min-gq` threshold drops low-confidence genotype calls.

**Region filtering** (`--regions`) - Restricts to variants overlapping intervals in a BED file. Useful for gene panel target regions.

**Quality filtering** - Drops variants where FILTER isn't PASS/`.`, QUAL is below threshold (default 20), or QUAL is missing entirely.

**Annotation** - Adds functional consequence (from GTF gene models), population frequency (gnomAD), and ClinVar significance. Multiple-transcript conflicts resolve to the most damaging consequence. Consequence severity: Frameshift > Nonsense > Splice_Site > Missense > In_Frame_Insertion > In_Frame_Deletion > Stop_Loss > Synonymous > Intergenic.

**Gene filtering** (`--gene-list`) - After annotation, restricts to variants in genes from a user-supplied text file. Case-insensitive matching. Logs a warning for any panel genes with zero hits (catches typos).

**Prioritization** - Composite scoring from normalized CADD Phred, REVEL, and SpliceAI. No frequency gate is applied at this stage: common variants are handled in ACMG classification through the BA1/BS1 benign tags. `PrioritizationConfig.max_allele_frequency` is deprecated and has no effect.

```text
composite = (REVEL × 0.5) + (CADD_normalized × 0.3) + (SpliceAI × 0.2)
```

CADD normalization: Phred score divided by 99.0 (`CADD_MAX_PHRED`), capped at 1.0. The separate `prioritization_score` field is the maximum of the available REVEL, SpliceAI and CADD (Phred / 99.0, capped at 1.0) scores, regardless of consequence. REVEL and SpliceAI are already bounded 0.0–1.0 and used directly without rescaling.

When only two scores are available, weights redistribute proportionally. Single available score is used directly. Falls back to the legacy two-score formula (0.6/0.4) when SpliceAI is not configured.

**ACMG classification** - Tags evidence per ACMG/AMP 2015 guidelines with ClinGen SVI-calibrated thresholds (Pejaver et al. 2022):

| Tag           | Strength    | Condition                                                                                                        |
| ------------- | ----------- | ---------------------------------------------------------------------------------------------------------------- |
| PVS1          | Very Strong | Nonsense or frameshift in a LoF-mechanism gene (ClinGen-curated); canonical +/-1/2 splice variant whose exon skip shifts the frame and can trigger NMD, in such a gene; or another splice-site window variant with SpliceAI > 0.8 |
| PVS1_Strong   | Strong      | PVS1 downgraded: gene not on LoF-mechanism set, null variant escapes NMD (last exon, final junction, 1-exon), or canonical splice exon skip removes more than 10% of the protein |
| PVS1_Moderate | Moderate    | Canonical splice variant whose exon skip removes 10% or less of the protein, or skips the start-codon exon        |
| PS1           | Strong      | Same amino acid change as ClinVar Pathogenic via different nucleotide (requires `--clinvar-protein-index` + `--reference-fasta`) |
| PM1           | Moderate    | Missense in a critical functional domain (missense constraint region, gnomAD mis_z > 3.09)                       |
| PM2           | Supporting  | All population AFs < 0.0001, or absent from gnomAD (population-aware)                                            |
| PM4           | Moderate    | In-frame insertion/deletion or stop-loss variant in a non-repetitive region                                      |
| PM5           | Moderate    | Novel missense at amino acid position with known pathogenic missense in ClinVar (requires `--clinvar-protein-index` + `--reference-fasta`) |
| PP3           | Supporting  | REVEL > 0.644, CADD ≥ 22.7 when REVEL unavailable, or SpliceAI > 0.5 on splice-adjacent                          |
| PP3_MODERATE  | Moderate    | REVEL > 0.773 (ClinGen-calibrated), or CADD ≥ 28.1 when REVEL unavailable                                        |
| PP3_STRONG    | Strong      | REVEL > 0.932 (ClinGen-calibrated)                                                                               |
| PP5           | Supporting  | ClinVar Pathogenic without conflicting Benign (basic format, or non-expert review status)                        |
| PP5_Strong    | Strong      | ClinVar Pathogenic reviewed by an expert panel (extended review-status format)                                   |
| BA1           | Standalone  | Any population AF > 5% (standalone Benign, overrides all pathogenic evidence)                                    |
| BS1           | Strong      | Any population AF > 1% (strong benign)                                                                           |
| BS2           | Strong      | Homozygous in gnomAD for a dominant-disorder gene (observed in healthy controls)                                 |
| BP1           | Supporting  | Missense in a gene where LoF is the established mechanism (requires `--clinvar-protein-index`)                  |
| BP3           | Supporting  | In-frame indel in a repetitive region (requires a repeat flag in the VCF INFO field)                             |
| BP4           | Supporting  | REVEL < 0.290 (missense) or CADD < 10 (non-missense)                                                             |
| BP4_MODERATE  | Moderate    | REVEL < 0.183 (ClinGen-calibrated)                                                                               |
| BP7           | Supporting  | Synonymous + SpliceAI < 0.1                                                                                      |

Tags combine into Pathogenic, Likely_Pathogenic, VUS, Likely_Benign, or Benign through the ClinGen SVI point system (Tavtigian et al. 2018, 2020): each criterion contributes signed points by strength, the total maps through the Tavtigian threshold ladder, and opposing evidence nets by arithmetic. BA1 is standalone and overrides all conflicting pathogenic evidence. Missing data sources mean the tag is simply omitted.

BS2 (strong benign, observed in healthy controls) fires for a variant observed homozygous in gnomAD when the gene is associated with a dominant disorder; it does not fire for recessive genes, where homozygous carriers are expected, and records `gnomAD_homozygotes` as missing when a dominant gene lacks a homozygote count.

**Report output** - JSON and CSV stream directly from the iterator (no buffering). PDF materializes for page layout. VCF re-reads the source file, injects VARTRIAGE_* INFO fields for classified variants, and writes bgzipped output with a tabix index. Clinical formats (`clinical-html`, `clinical-pdf`, `clinical-docx`) produce structured reports with a computational-only disclaimer (citing ACMG/AMP 2015), per-variant evidence narratives, an executive summary, a Sample Quality Control section (when QC runs), findings table, evidence cards, limitations, methodology, and sign-off sections. A JSON audit trail sidecar (`.audit.json`) is written alongside each clinical report. Output fields: chromosome, position, ref/alt alleles, gene_name, functional consequence, allele frequency, revel_score, composite rank, prioritization_score, ClinVar assertion, ACMG classification, evidence tags, disease_associations, clingen_validity, gene_constraint, is_actionable, phenotype_match_score.

## Configuration

### QualityFilterConfig

| Field    | Type  | Default | Range       |
| -------- | ----- | ------- | ----------- |
| min_qual | float | 20.0    | 0-1,000,000 |

### AnnotationConfig

| Field                | Type | Default  | Notes                                                          |
| -------------------- | ---- | -------- | -------------------------------------------------------------- |
| gene_annotation_path | Path | required | GTF/GFF                                                        |
| gnomad_path          | Path | None     | TSV or tabix VCF (.vcf.bgz/.vcf.gz); optional                  |
| clinvar_path         | Path | None     | TSV                                                            |
| reference_fasta_path | Path | None     | Indexed FASTA (.fa + .fai) for codon-level consequence calling |
| batch_size           | int  | 10,000   | 1,000-100,000                                                  |

### PrioritizationConfig

| Field                | Type  | Default | Notes                                              |
| -------------------- | ----- | ------- | -------------------------------------------------- |
| max_allele_frequency | float | 0.01    | Deprecated, no effect (0.0-1.0 accepted)           |
| spliceai_db_path     | Path  | None    | SpliceAI SQLite; mutually exclusive with scores    |
| spliceai_from_gnomad | bool  | False   | Use gnomAD SpliceAI score when no SpliceAI file    |
| cadd_scores_path     | Path  | None    | CADD Phred TSV                                     |
| revel_scores_path    | Path  | None    | REVEL TSV, or a bgzipped tabix-indexed TSV         |
| spliceai_scores_path | Path  | None    | SpliceAI TSV                                       |
| batch_size           | int   | 10,000  | 1,000-100,000                                      |

### ReportConfig

| Field         | Type | Default | Options                                                                       |
| ------------- | ---- | ------- | ----------------------------------------------------------------------------- |
| output_format | str  | "json"  | "json", "csv", "pdf", "vcf", "clinical-html", "clinical-pdf", "clinical-docx" |

### ClinicalReportConfig

| Field           | Type | Default    | Options                                          |
| --------------- | ---- | ---------- | ------------------------------------------------ |
| patient_id      | str  | required   | Patient identifier                               |
| panel_name      | str  | required   | Gene panel name                                  |
| output_format   | str  | required   | "clinical-pdf", "clinical-html", "clinical-docx" |
| report_template | str  | "standard" | Template name                                    |

Constructed automatically when `--output-format` is a `clinical-*` value. Requires `--patient-id` and `--panel-name`.

### GeneFilterConfig

| Field          | Type | Default  | Notes                                |
| -------------- | ---- | -------- | ------------------------------------ |
| gene_list_path | Path | required | Plain text, one gene symbol per line |

### RegionFilterConfig

| Field    | Type | Default  | Notes                          |
| -------- | ---- | -------- | ------------------------------ |
| bed_path | Path | required | BED file with target intervals |

### SampleConfig

| Field       | Type | Default  | Notes                             |
| ----------- | ---- | -------- | --------------------------------- |
| sample_name | str  | required | Sample name from VCF header       |
| min_gq      | int  | None     | Genotype quality threshold (0-99) |

### CohortConfig

| Field              | Type       | Default  | Notes                                     |
| ------------------ | ---------- | -------- | ----------------------------------------- |
| sample_vcfs        | list[Path] | required | At least 2 VCF file paths                 |
| output_path        | Path       | required | Output directory for reports              |
| cohort_name        | str        | "cohort" | Identifier for output filenames           |
| min_recurrence     | int        | 2        | Minimum samples for recurrence            |
| output_format      | str        | "json"   | "json" or "csv"                           |
| max_af_threshold   | float      | 0.05     | Max population AF for inclusion (0.0-1.0) |
| include_singletons | bool       | True     | Include variants in only 1 sample         |
| sample_labels      | dict       | None     | Map file stems to display labels          |
| parallel           | bool       | False    | Process samples concurrently              |
| max_workers        | int        | 4        | Thread pool size (>= 1)                   |

### KnowledgeBaseConfig

| Field             | Type            | Default  | Notes                                                   |
| ----------------- | --------------- | -------- | ------------------------------------------------------- |
| data_dir          | Path \| None    | None     | Custom TSV directory (defaults to bundled package data) |
| hpo_terms         | frozenset[str]  | empty    | Patient HPO terms (HP:NNNNNNN format)                   |
| inheritance_mode  | str \| None     | None     | Filter: AD, AR, XL, XLD, XLR, MT                        |
| flag_actionable   | bool            | False    | Add `is_actionable` to output without filtering         |
| filter_actionable | bool            | False    | Drop variants in non-actionable genes; intergenic pass  |

The stage is active whenever `PipelineConfig.knowledge` is set. On the CLI, any of `--hpo-terms`, `--inheritance-mode`, `--flag-actionable`, `--filter-actionable-only` or `--knowledge-dir` sets it.

### MitoConfig

| Field            | Type         | Default | Notes                                                    |
| ---------------- | ------------ | ------- | -------------------------------------------------------- |
| enabled          | bool         | True    | Enable/disable mitochondrial analysis                    |
| min_heteroplasmy | float        | 1.0     | Minimum heteroplasmy % for reporting (0.0-100.0)         |
| gene_map_path    | Path \| None | None    | Custom mt_gene_map.tsv (defaults to bundled)             |
| mitomap_path     | Path \| None | None    | Custom mitomap_pathogenic.tsv (defaults to bundled)      |
| helixmtdb_path   | Path \| None | None    | Custom helixmtdb_frequency.tsv (defaults to bundled)     |

Mitochondrial analysis is auto-enabled when chrM/MT variants are present in the VCF. Use `--skip-mito` (CLI) or `MitoConfig(enabled=False)` to disable.

### QCConfig

| Field              | Type          | Default | Notes                                                   |
| ------------------ | ------------- | ------- | ------------------------------------------------------- |
| assay_type         | str           | "wes"   | `wgs`, `wes`, or `panel` (selects threshold preset)     |
| strict             | bool          | False   | FAIL halts the pipeline with exit code 3                |
| skip               | bool          | False   | Bypass QC entirely                                      |
| expected_ti_tv     | tuple \| None | None    | Override Ti/Tv warn range `(min, max)`                  |
| expected_het_hom   | tuple \| None | None    | Override het/hom warn range `(min, max)`                |
| sample_id          | str \| None   | None    | Sample for het/hom (single-sample VCFs auto-detect)     |

QC runs before annotation. Use `--assay-type`, `--strict-qc`, and `--skip-qc` (CLI) or set `PipelineConfig(qc=QCConfig(...))`. Warn ranges are also overridable via a `[qc]` section in `~/.vartriage/config.toml`.

## Reference file formats

All TSV with a header row. Tab-separated.

**Gene list** - Plain text file, one gene symbol per line. Comment lines starting with `#` are ignored. Blank lines are skipped. Symbols are matched case-insensitively.

```text
# Cardiac panel v2
BRCA1
BRCA2
TP53
MLH1
```

**gnomAD (TSV)** - columns: `chrom`, `pos`, `ref`, `alt`, `af`. The value `'.'` in the af column is treated as null (gnomAD compatibility).

**gnomAD (tabix VCF)** - bgzipped VCF with a `.tbi` index (`.vcf.bgz` or `.vcf.gz`). When you point `gnomad_path` at a tabix-indexed file, vartriage queries it on the fly with zero memory overhead for the reference. Useful when your gnomAD file is too large to fit in RAM as a dict.

**ClinVar** - columns: `chrom`, `pos`, `ref`, `alt`, `clinical_significance`. Values: Pathogenic, Likely pathogenic, Uncertain significance, Likely benign, Benign.

**CADD / REVEL / SpliceAI** - columns: `chrom`, `pos`, `ref`, `alt`, `score`. Lines starting with `#` are skipped. All three use the same TSV format.

**REVEL (tabix TSV)** - the same columns, bgzipped with a `.tbi` index (`.tsv.gz` or `.tsv.bgz`). vartriage then reads only the regions around each batch of variants instead of loading the table into memory. The genome-wide REVEL table holds about 77 million scores, which take about 6 GB as a dict, so this is the way to run exomes and genomes on a laptop. The published GRCh38 table has rows with no GRCh38 position (`.`) and a few out-of-order positions, so drop and sort them before indexing. The stable sort keeps duplicate rows in file order, so the same score wins as with the plain TSV:

```bash
{ head -1 revel_grch38.tsv
  awk -F'\t' 'NR > 1 && $2 != "."' revel_grch38.tsv | sort -s -t "$(printf '\t')" -k1,1 -k2,2n
} | bgzip -c > revel_grch38.tsv.gz
tabix -s 1 -b 2 -e 2 -S 1 revel_grch38.tsv.gz
```

## Missing data handling

Variants absent from gnomAD are never dropped; they get `frequency_unknown=True`, and PM2 can still apply. Same for ClinVar: no match means `clinvar_unknown=True`.

A `MissingDataWarning` fires per lookup miss. After a run:

```python
acc = pipeline.warning_accumulator
print(f"{acc.total_count} missing data events across {acc.sources}")
```

## Warning hierarchy

All warnings inherit from `VarTriageWarning` (a `UserWarning` subclass). Silence everything at once:

```python
import warnings
from vartriage import VarTriageWarning
warnings.filterwarnings("ignore", category=VarTriageWarning)
```

## Dependencies

| Package                 | Required | Extra         | Purpose                            |
| ----------------------- | -------- | ------------- | ---------------------------------- |
| pysam >=0.22,<1.0       | yes      | -             | VCF streaming via htslib           |
| numpy >=1.24,<3.0       | yes      | -             | Score normalization                |
| polars >=0.20,<2.0      | no       | [accelerated] | Batch frequency/ClinVar joins      |
| pyranges >=0.1,<1.0     | no       | [accelerated] | Interval overlap queries           |
| reportlab >=4.0,<5.0    | no       | [pdf]         | PDF report rendering               |
| weasyprint >=69.0,<71.0 | no       | [clinical]    | Clinical HTML/PDF rendering        |
| pydyf >=0.11,<0.13      | no       | [clinical]    | PDF writer (matches weasyprint)    |
| python-docx >=1.0,<2.0  | no       | [clinical]    | Clinical DOCX rendering            |
| httpx >=0.27,<1.0       | no       | [api]         | Remote API annotation              |

Without optional extras, the library uses pure-Python fallbacks (dict lookups, bisect-based interval tree). Same output either way; the accelerated path is faster on large reference files.

## Caching

Reference files (GTF gene models, CADD scores, REVEL scores, SpliceAI scores) are parsed once and cached as pickle files adjacent to the source (with a `.vartriage.cache` suffix). On subsequent runs, the cache loads in seconds instead of re-parsing.

Cache invalidation is automatic: if the source file's mtime changes or the vartriage version changes, the cache rebuilds. Writes are atomic (temp file + rename), so a crash mid-write won't corrupt anything.

To force a fresh parse, delete the `.vartriage.cache` file next to your reference.

## Type checking

The package ships a `py.typed` marker (PEP 561). All protocol return types are fully typed, with no `Any` in the annotation engine interfaces.

```bash
mypy --strict vartriage/
```

## Tests

```bash
pytest tests/                     # full suite
pytest tests/ -m "not slow"       # skip benchmarks
```

## CI

GitHub Actions runs on Python 3.10, 3.11, and 3.12. Python 3.13 is not tested. PyPI publishing uses trusted publisher (no token in secrets).

## Project layout

```text
vartriage/
    cli.py                # CLI entry point
    pipeline.py           # Orchestrator
    protocols.py          # Protocol interfaces (IntervalIndex, FrequencyDatabase, etc.)
    io/                   # VCF parsing
    filter/               # Quality, region, sample, and gene filtering
    annotation/           # Consequence, frequency, ClinVar lookups
    knowledge/            # Gene-disease linkage (OMIM, ClinGen, HPO, constraint)
    prioritization/       # CADD/REVEL/SpliceAI scoring and ranking (ScoreLoader)
    classification/       # ACMG evidence tagging
    structural/           # SV triage: parser, annotator, scorer, classifier, report
    mito/                 # Mitochondrial: genetic code, heteroplasmy, MITOMAP, classifier
    reporting/            # JSON, CSV, PDF, VCF (streaming writers)
        clinical/         # Clinical report generation (HTML/PDF/DOCX + audit trail)
    qc/                   # VCF quality control pre-flight (Ti/Tv, het/hom, variant counts)
    remote/               # Remote tabix scoring (CADD, gnomAD) with SQLite cache
    validation/           # Benchmark and regression-check scripts
    cohort/               # Multi-sample cohort analysis
    models/               # Dataclasses, enums, configs, warnings
    bundle/               # Score bundle downloader and transformer
    api/                  # Remote API annotation (VEP, ClinVar, CADD, SpliceAI)
    data/knowledge/       # Bundled gene-disease TSV files
    data/mito/            # Bundled mtDNA reference data (gene map, MITOMAP, HelixMTdb)
    _internal/            # Batch utils, interval tree, caching, vectorized ops
    py.typed              # PEP 561 marker
```

## Contributing

See [CONTRIBUTING.md](https://github.com/Behordeun/vartriage/blob/main/CONTRIBUTING.md).

## License

MIT
