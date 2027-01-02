# Examples

Real-world usage patterns beyond the basic tutorial.

## Whole-genome QC run (no annotation)

Parse and export without any reference files. Good for validating a VCF before committing to a full annotated run.

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig

config = PipelineConfig(
    vcf_path=Path("wgs_sample.vcf.gz"),
    output_path=Path("wgs_qc.json"),
    report=ReportConfig(output_format="json"),
)

pipeline = Pipeline(config)
pipeline.run()

# Check how many variants made it through quality filtering
import json

results = json.loads(Path("wgs_qc.json").read_text())
print(f"{len(results)} variants passed QC")
```

No annotation means no frequency lookups, no ClinVar hits. Just parsing and quality filtering. Gives you variant counts and confirms the file is well-formed.

## Exome panel with scores and codon-level consequences

For rare disease analysis, supply gnomAD frequencies, ClinVar, CADD and REVEL scores, and a reference FASTA. There is no allele-frequency cutoff to configure: variants common in gnomAD receive the BA1/BS1 benign evidence tags during ACMG classification instead of being dropped (`PrioritizationConfig.max_allele_frequency` is deprecated and has no effect):

```python
from pathlib import Path
from vartriage import (
    Pipeline,
    PipelineConfig,
    AnnotationConfig,
    PrioritizationConfig,
    QualityFilterConfig,
    ReportConfig,
)

config = PipelineConfig(
    vcf_path=Path("patient_exome.vcf.gz"),
    output_path=Path("rare_candidates.json"),
    quality_filter=QualityFilterConfig(min_qual=30.0),
    annotation=AnnotationConfig(
        gene_annotation_path=Path("refs/gencode.v44.gtf"),
        gnomad_path=Path("refs/gnomad.v4.exomes.tsv"),
        clinvar_path=Path("refs/clinvar.tsv"),
        reference_fasta_path=Path(
            "refs/GRCh38.fa"
        ),  # enables codon-level consequence calling
    ),
    prioritization=PrioritizationConfig(
        cadd_scores_path=Path("refs/cadd_v1.7.tsv"),
        revel_scores_path=Path("refs/revel_v1.3.tsv"),
    ),
    report=ReportConfig(output_format="json"),
)

pipeline = Pipeline(config)
pipeline.run()
```

Variants with gnomAD AF above 1% get BS1 and above 5% get BA1, which pushes them toward Likely Benign or Benign. Rare variants with high CADD or REVEL scores rank highest.

## CLI batch processing

Loop over a directory of VCFs, one output per sample:

```bash
for vcf in samples/*.vcf.gz; do
  sample=$(basename "$vcf" .vcf.gz)
  vartriage \
    --vcf "$vcf" \
    --output "results/${sample}.json" \
    --reference-fasta refs/GRCh38.fa \
    --gene-annotation refs/gencode.v44.gtf \
    --gnomad refs/gnomad.v4.exomes.tsv \
    --clinvar refs/clinvar.tsv \
    --cadd-scores refs/cadd_v1.7.tsv \
    --revel-scores refs/revel_v1.3.tsv \
    --spliceai-scores refs/spliceai_scores.tsv \
    --gene-list refs/cardiac_panel.txt
  echo "Done: $sample"
done
```

The `--reference-fasta` flag enables codon-level consequence calling (correct missense vs synonymous) and left-aligns indels before database lookups. Without it, the pipeline uses a positional heuristic that may miscall some synonymous variants as missense.

Each run is independent. Safe to parallelize with `xargs` or GNU `parallel` if your machine has the RAM for it.

## Trio inheritance analysis

Identify de novo, dominant, recessive, compound het, and X-linked variants from a proband-mother-father trio:

```bash
vartriage \
  --vcf trio_merged.vcf.gz \
  --output trio_results.json \
  --proband CHILD_01 \
  --mother MOTHER_01 \
  --father FATHER_01 \
  --inheritance-pattern de_novo \
  --inheritance-pattern recessive \
  --gene-annotation refs/gencode.v44.gtf \
  --gnomad refs/gnomad.v4.exomes.tsv \
  --clinvar refs/clinvar.tsv \
  --cadd-scores refs/cadd.tsv \
  --revel-scores refs/revel.tsv \
  --spliceai-scores refs/spliceai.tsv
```

Or run all patterns (the default when trio args are provided but no `--inheritance-pattern` specified):

```bash
vartriage \
  --vcf trio_merged.vcf.gz \
  --output trio_results.json \
  --proband CHILD_01 \
  --mother MOTHER_01 \
  --father FATHER_01 \
  --use-bundles
```

Python API:

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig
from vartriage.models.config import InheritanceConfig

config = PipelineConfig(
    vcf_path=Path("trio_merged.vcf.gz"),
    output_path=Path("trio_results.json"),
    inheritance=InheritanceConfig(
        proband="CHILD_01",
        mother="MOTHER_01",
        father="FATHER_01",
        patterns=["de_novo", "recessive", "compound_het"],
    ),
    report=ReportConfig(output_format="json"),
    use_bundles=True,
)

pipeline = Pipeline(config)
pipeline.run()
```

The `--proband/--mother/--father` flags are mutually exclusive with `--sample`. Compound het detection requires annotation (gene names needed for grouping). With `use_bundles=True` the GENCODE bundle supplies it, so install it first with `vartriage bundle download --bundle gencode`, or pass `annotation=AnnotationConfig(gene_annotation_path=...)`. Without either, `Pipeline` raises `ValueError` for the `compound_het` pattern.

## Accessing individual stages

You don't have to run the full pipeline. Each stage is a standalone component.

### VCFParser + QualityFilter only

```python
from pathlib import Path
from vartriage import VCFParser, QualityFilter, QualityFilterConfig

qf = QualityFilter(QualityFilterConfig(min_qual=30.0))

with VCFParser(Path("input.vcf.gz")) as parser:
    passing = list(qf.apply(iter(parser)))

print(f"{len(passing)} variants passed QUAL >= 30")
```

### AnnotationEngine standalone

```python
from pathlib import Path
from vartriage import (
    VCFParser,
    QualityFilter,
    QualityFilterConfig,
    AnnotationEngine,
    AnnotationConfig,
)

ann = AnnotationEngine(
    AnnotationConfig(
        gene_annotation_path=Path("refs/gencode.v44.gtf"),
        gnomad_path=Path("refs/gnomad.v4.exomes.tsv"),
        clinvar_path=Path("refs/clinvar.tsv"),
    )
)

with VCFParser(Path("input.vcf.gz")) as parser:
    qf = QualityFilter(QualityFilterConfig(min_qual=30.0))
    annotated = list(ann.annotate(qf.apply(iter(parser))))

# Now you have AnnotatedVariant objects with consequence, AF, ClinVar
for v in annotated[:5]:
    print(
        f"{v.variant.chrom}:{v.variant.pos} "
        f"{v.consequence.value} AF={v.allele_frequency}"
    )
```

## Custom filtering on output

Load the JSON output from a previous run and filter down to actionable variants:

```python
import csv
import json
from pathlib import Path

results = json.loads(Path("results/candidates.json").read_text())

# Keep only Pathogenic and Likely Pathogenic
pathogenic = [
    v
    for v in results
    if v["acmg_classification"] in ("Pathogenic", "Likely_Pathogenic")
]

print(f"{len(pathogenic)} actionable variants out of {len(results)} total")

# Export to CSV for sharing with clinicians
fields = [
    "chromosome",
    "position",
    "ref_allele",
    "alt_allele",
    "functional_consequence",
    "allele_frequency",
    "composite_rank",
    "acmg_classification",
    "clinvar_assertion",
]

with open("results/pathogenic_only.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(pathogenic)
```

## Memory monitoring

Track peak RSS during a large run. Useful for verifying the streaming pipeline stays within bounds on your hardware:

```python
import os
import resource
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig

config = PipelineConfig(
    vcf_path=Path("large_wgs.vcf.gz"),
    output_path=Path("large_output.json"),
    report=ReportConfig(output_format="json"),
)

pipeline = Pipeline(config)
pipeline.run()

# Peak RSS in MB (Linux/macOS)
peak_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
# macOS reports bytes, Linux reports KB
if os.uname().sysname == "Darwin":
    peak_mb = peak_kb / (1024 * 1024)
else:
    peak_mb = peak_kb / 1024

print(f"Peak RSS: {peak_mb:.1f} MB")
```

The pipeline streams variants in batches, so RSS should stay well under 2GB even for 4M+ variant WGS files.

## Suppressing warnings

vartriage emits warnings when variants lack gnomAD frequency data or ClinVar assertions. For large runs where you expect many missing annotations, suppress them:

```python
import warnings
from vartriage import VarTriageWarning

# Silence all vartriage warnings
warnings.filterwarnings("ignore", category=VarTriageWarning)
```

Or target a specific warning subclass:

```python
import warnings
from vartriage import MissingDataWarning

# Only suppress missing-data warnings, keep everything else
warnings.filterwarnings("ignore", category=MissingDataWarning)
```

You can also check what was suppressed after the run via the warning accumulator:

```python
pipeline.run()
acc = pipeline.warning_accumulator
print(f"Suppressed {acc.total_count} missing-data events")
print(f"Sources: {acc.sources}")
```

## Clinical report generation

Produce a structured clinical report with per-variant evidence narratives and a JSON audit trail. The report includes an executive summary, findings table, evidence cards with ACMG criteria explanations, limitations, methodology, and sign-off sections.

### HTML report (self-contained)

```bash
vartriage \
  --vcf patient_exome.vcf.gz \
  --output clinical_report.html \
  --output-format clinical-html \
  --patient-id PAT-2026-042 \
  --panel-name "Hereditary Cancer Panel v2" \
  --gene-annotation refs/gencode.v44.gtf \
  --gnomad refs/gnomad.v4.exomes.tsv \
  --clinvar refs/clinvar.tsv \
  --cadd-scores refs/cadd_v1.7.tsv \
  --revel-scores refs/revel_v1.3.tsv \
  --spliceai-scores refs/spliceai_scores.tsv \
  --gene-list refs/hereditary_cancer_panel.txt
```

Output: `clinical_report.html` (open in any browser, no network needed) and `clinical_report.html.audit.json`.

### PDF report

```bash
pip install vartriage[clinical]  # one-time install; weasyprint requires Python 3.11+

vartriage \
  --vcf patient_exome.vcf.gz \
  --output clinical_report.pdf \
  --output-format clinical-pdf \
  --patient-id PAT-2026-042 \
  --panel-name "Hereditary Cancer Panel v2" \
  --gene-annotation refs/gencode.v44.gtf \
  --gnomad refs/gnomad.v4.exomes.tsv \
  --clinvar refs/clinvar.tsv \
  --cadd-scores refs/cadd_v1.7.tsv \
  --revel-scores refs/revel_v1.3.tsv \
  --spliceai-scores refs/spliceai_scores.tsv \
  --gene-list refs/hereditary_cancer_panel.txt
```

Text in the PDF is selectable and searchable. Evidence cards avoid page breaks mid-card.

### Python API with clinical report

```python
from pathlib import Path
from vartriage import (
    Pipeline,
    PipelineConfig,
    AnnotationConfig,
    PrioritizationConfig,
    QualityFilterConfig,
    ReportConfig,
)
from vartriage.models.config import ClinicalReportConfig

config = PipelineConfig(
    vcf_path=Path("patient_exome.vcf.gz"),
    output_path=Path("clinical_report.html"),
    quality_filter=QualityFilterConfig(min_qual=30.0),
    annotation=AnnotationConfig(
        gene_annotation_path=Path("refs/gencode.v44.gtf"),
        gnomad_path=Path("refs/gnomad.v4.exomes.tsv"),
        clinvar_path=Path("refs/clinvar.tsv"),
        reference_fasta_path=Path(
            "refs/GRCh38.fa"
        ),  # enables codon-level consequence calling
    ),
    prioritization=PrioritizationConfig(
        cadd_scores_path=Path("refs/cadd_v1.7.tsv"),
        revel_scores_path=Path("refs/revel_v1.3.tsv"),
        spliceai_scores_path=Path("refs/spliceai_scores.tsv"),
    ),
    report=ReportConfig(output_format="clinical-html"),
    clinical_report=ClinicalReportConfig(
        patient_id="PAT-2026-042",
        panel_name="Hereditary Cancer Panel v2",
        output_format="clinical-html",
    ),
)

pipeline = Pipeline(config)
pipeline.run()
```

### Reading the audit trail

```python
import json
from pathlib import Path

audit = json.loads(Path("clinical_report.html.audit.json").read_text())

manifest = audit["run_manifest"]
print(f"Patient: {manifest['patient_id']}")
print(f"Panel: {manifest['panel_name']}")
print(f"Pipeline: {manifest['pipeline_version']}")
print(f"Executed: {manifest['execution_timestamp']}")
print(f"References used: {len(manifest['reference_files'])}")

# Per-variant decisions
for entry in audit["decision_log"]:
    tags = ", ".join(entry["evidence_tags_assigned"])
    print(
        f"  {entry['gene_name']} "
        f"{entry['chromosome']}:{entry['position']} "
        f"-> {entry['classification']} [{tags}]"
    )
```

### Batch clinical reports

Generate one clinical report per sample in a directory:

```bash
for vcf in samples/*.vcf.gz; do
  sample=$(basename "$vcf" .vcf.gz)
  vartriage \
    --vcf "$vcf" \
    --output "reports/${sample}_clinical.html" \
    --output-format clinical-html \
    --patient-id "$sample" \
    --panel-name "Cardiac Panel v3" \
    --gene-annotation refs/gencode.v44.gtf \
    --gnomad refs/gnomad.v4.exomes.tsv \
    --clinvar refs/clinvar.tsv \
    --cadd-scores refs/cadd_v1.7.tsv \
    --revel-scores refs/revel_v1.3.tsv \
    --spliceai-scores refs/spliceai_scores.tsv \
    --gene-list refs/cardiac_panel.txt
  echo "Report generated: ${sample}"
done
```

Each run produces a report file and its audit sidecar. Safe to parallelize.

## Cohort analysis

### Basic multi-sample comparison

Find shared variants across a group of patients:

```bash
vartriage cohort \
  --vcf samples/patient_001.vcf.gz samples/patient_002.vcf.gz samples/patient_003.vcf.gz \
  --output cohort_results/ \
  --cohort-name "cardiac_study" \
  --use-bundles \
  --gene-list refs/cardiac_panel.txt
```

Output lands in `cohort_results/`: three files (variants, gene burden, summary).

### Manifest-driven cohort

For larger studies, use a manifest file (tab-separated: path, then label) instead of listing VCFs on the command line:

```text
# samples.tsv
/data/vcfs/patient_001.vcf.gz	Patient 001
/data/vcfs/patient_002.vcf.gz	Patient 002
/data/vcfs/patient_003.vcf.gz	Patient 003
/data/vcfs/patient_004.vcf.gz	Patient 004
```

```bash
vartriage cohort \
  --manifest samples.tsv \
  --output cohort_results/ \
  --cohort-name "rare_disease_arm_a" \
  --min-recurrence 3 \
  --max-af 0.001 \
  --no-singletons \
  --parallel --max-workers 8 \
  --use-bundles
```

Only variants shared by at least 3 samples with population AF below 0.1% show up in the output.

### Python API cohort workflow

```python
from pathlib import Path
from vartriage import (
    CohortPipeline,
    CohortConfig,
    AnnotationConfig,
    PrioritizationConfig,
)

vcf_dir = Path("samples/")
vcf_files = sorted(vcf_dir.glob("*.vcf.gz"))

cohort_config = CohortConfig(
    sample_vcfs=vcf_files,
    output_path=Path("cohort_results/"),
    cohort_name="study_2026",
    min_recurrence=2,
    max_af_threshold=0.01,
    parallel=True,
    max_workers=4,
)

annotation = AnnotationConfig(
    gene_annotation_path=Path("refs/gencode.v44.gtf"),
    gnomad_path=Path("refs/gnomad.v4.exomes.tsv"),
    clinvar_path=Path("refs/clinvar.tsv"),
)

pipeline = CohortPipeline(
    cohort_config=cohort_config,
    annotation_config=annotation,
)
pipeline.run()

# Print top recurrent genes
for burden in pipeline.gene_burdens[:10]:
    print(
        f"{burden.gene_name}: {burden.pathogenic_count} pathogenic, "
        f"{burden.samples_affected}/{cohort_config.sample_count} samples"
    )
```

### Post-hoc filtering of cohort results

Load a previous cohort run and drill into specific genes:

```python
import json
from pathlib import Path

variants = json.loads(Path("cohort_results/study_2026_variants.json").read_text())

# Filter to MYBPC3 variants shared by 3+ samples
mybpc3_shared = [
    v for v in variants if v["gene_name"] == "MYBPC3" and v["sample_count"] >= 3
]

for v in mybpc3_shared:
    samples = ", ".join(s["sample_id"] for s in v["samples"])
    print(
        f"  {v['chrom']}:{v['pos']} {v['ref']}>{v['alt']} "
        f"({v['max_classification']}) in: {samples}"
    )
```

## Score bundle downloader

### First-time setup with bundles

Download reference files and run the pipeline without specifying paths:

```bash
# Install reference bundles (one-time)
vartriage bundle download --bundle clinvar
vartriage bundle download --bundle gnomad-exomes-chr22
vartriage bundle download --bundle gencode
vartriage bundle download --bundle revel

# Run using installed bundles (paths auto-resolved)
vartriage \
  --vcf patient_exome.vcf.gz \
  --output results.json \
  --use-bundles
```

No `--gnomad`, `--clinvar`, `--gene-annotation`, or `--revel-scores` flags needed. The pipeline finds them in `~/.vartriage/bundles/grch38/`. The gnomAD bundle here covers chromosome 22 only, so frequencies for other chromosomes are missing. There is no CADD bundle; pass `--cadd-scores` or `--cadd-remote` if you want CADD.

### Mixing bundles with explicit paths

Bundles fill in what you don't specify. Explicit paths take priority:

```bash
# Uses bundle gnomAD + GENCODE, but your own ClinVar file
vartriage \
  --vcf patient.vcf.gz \
  --output results.json \
  --use-bundles \
  --clinvar /data/custom_clinvar_2026.tsv
```

### Python API with bundles

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig

config = PipelineConfig(
    vcf_path=Path("patient.vcf.gz"),
    output_path=Path("results.json"),
    report=ReportConfig(output_format="json"),
    use_bundles=True,
    genome_build="grch38",
)

pipeline = Pipeline(config)
pipeline.run()
```

### Checking what's installed

```bash
# List available vs installed bundles
vartriage bundle list

# Detailed status with disk usage
vartriage bundle status

# Verify checksums of installed bundles
vartriage bundle verify
```

### Clinical reports with bundles

Combine `--use-bundles` with clinical output to resolve reference files from installed bundles (gnomAD covers chr22 only; no CADD bundle):

```bash
vartriage \
  --vcf patient.vcf.gz \
  --output report.html \
  --output-format clinical-html \
  --patient-id PAT-2026-100 \
  --panel-name "Cardiac Panel v3" \
  --use-bundles \
  --gene-list refs/cardiac_panel.txt
```

Only the gene list needs to be specified explicitly (it's project-specific, not a standard reference).

### Custom storage location

Override the default bundle storage path:

```bash
export VARTRIAGE_BUNDLE_STORAGE=/shared/genomics/vartriage_bundles

# Downloads go to /shared/genomics/vartriage_bundles/grch38/clinvar/
vartriage bundle download --bundle clinvar

# Pipeline picks them up from the same location
vartriage --vcf input.vcf.gz --output out.json --use-bundles
```

Or pass `--dest` for a single download. The path is relative to the storage root; absolute paths are rejected:

```bash
vartriage bundle download --bundle clinvar --dest project_a
```

### GRCh37 builds

For hg19/GRCh37 data, specify the build:

```bash
vartriage bundle download --bundle clinvar --build grch37
vartriage --vcf hg19_sample.vcf.gz --output out.json --use-bundles --genome-build grch37
```

## API annotation mode

### Gene panel with zero local files

No reference file downloads needed. Queries Ensembl VEP, ClinVar, and CADD via HTTP:

```bash
pip install vartriage[api]

vartriage \
  --vcf gene_panel.vcf.gz \
  --output panel_results.json \
  --mode api
```

Typical time: under 30 seconds for a 50-variant panel.

### Hybrid mode: local gnomAD + API for the rest

Use a local gnomAD file you already have. VEP supplies consequence and gene, VEP fills frequencies for variants the file lacks, and the ClinVar API handles ClinVar (add `--clinvar` to read a local ClinVar file first):

```bash
vartriage \
  --vcf sample.vcf.gz \
  --output results.json \
  --mode hybrid \
  --gnomad refs/gnomad.v4.exomes.tsv
```

### API mode with clinical report

Combine API annotation with clinical report generation:

```bash
vartriage \
  --vcf patient_panel.vcf.gz \
  --output clinical_report.html \
  --output-format clinical-html \
  --mode api \
  --patient-id PAT-2026-055 \
  --panel-name "Epilepsy Gene Panel" \
  --revel-scores refs/revel_v1.3.tsv
```

REVEL scores require a local file (no public API). All other annotations come from the network.

### Python API with API mode

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, ReportConfig
from vartriage.api import APIConfig

config = PipelineConfig(
    vcf_path=Path("panel.vcf.gz"),
    output_path=Path("results.json"),
    report=ReportConfig(output_format="json"),
    api=APIConfig(mode="api", genome_build="grch38"),
)

pipeline = Pipeline(config)
pipeline.run()
```

### Cache management

API responses are cached in a SQLite file, by default `~/.vartriage/api_cache.db` (`cache_path` in `APIConfig`). There is no CLI command to inspect or clear it. Delete the file to force fresh API queries.

### Performance note

API mode is 20-130x slower than local mode depending on variant count. For whole-exome or whole-genome datasets, use local mode with the bundle downloader instead:

```bash
vartriage bundle download --all
vartriage --vcf wgs.vcf.gz --output results.json --use-bundles
```
