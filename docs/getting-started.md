# Getting Started

## Requirements

- Python 3.10 to 3.12 (the versions tested in CI)
- A VCF file (`.vcf` or `.vcf.gz` with `.tbi` index)
- Reference files for annotation (gnomAD, gene models, optionally ClinVar) **or** API mode (`pip install vartriage[api]`) which queries remote services instead
- Reference genome FASTA with index (optional, enables codon-level consequence calling and variant normalization)

## Installation

Base install (pure-Python backends, no optional dependencies):

```bash
pip install vartriage
```

With faster annotation backends (polars for batch joins, pyranges for interval queries):

```bash
pip install vartriage[accelerated]
```

With PDF report support:

```bash
pip install vartriage[pdf]
```

On Python 3.10 the `pdf` extra installs nothing, because `reportlab` and `weasyprint` (used by the `clinical` extra and `[all]`) require Python 3.11 or newer. PDF and `clinical-pdf` output need 3.11+.

With API annotation mode (no local reference files needed):

```bash
pip install vartriage[api]
```

Everything:

```bash
pip install vartriage[all]
```

## Quick example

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

The output is a JSON file at `candidates.json` with variants ranked by composite pathogenicity score and classified using the ClinGen SVI Bayesian point framework. VarTriage is a research-use computational triage pre-filter: high-confidence pathogenic variants (such as loss-of-function variants in curated haploinsufficient genes) are identified with high PPV (0.999 in the v1.5.0 expert-panel benchmark), while variants lacking orthogonal functional or case-level evidence are retained at VUS for expert review.

## Caching

After the first run, reference files (GTF, CADD, REVEL) are cached as pickle files next to the source. Subsequent runs skip parsing and load in seconds. The cache auto-invalidates when the source file changes or you upgrade vartriage.

## CLI quick start

Run the same pipeline from the command line:

```bash
vartriage --vcf sample.vcf.gz --output candidates.json
```

That's the minimal invocation: VCF in, JSON out. Without annotation references, you get basic QC and parsing.

With the full set of flags:

```bash
vartriage \
  --vcf sample.vcf.gz \
  --output candidates.json \
  --output-format json \
  --gene-annotation gencode.v44.gtf \
  --gnomad gnomad.v4.sites.tsv \
  --clinvar clinvar_20240101.tsv \
  --cadd-scores cadd_scores.tsv \
  --revel-scores revel_scores.tsv
```

On success, the CLI prints the output path and exits 0. On failure it prints the error to stderr and exits with one of these codes: 1 for a runtime or missing-file error, 2 for invalid arguments or configuration, 3 when `--strict-qc` is set and a QC metric reaches FAIL.

For the full flag reference:

```bash
vartriage --help
```

## What you need

| Item                             | Purpose                                                                           | Where to get it                                                           |
| -------------------------------- | --------------------------------------------------------------------------------- | ------------------------------------------------------------------------- |
| VCF file                         | Input variants                                                                    | Your sequencing pipeline (GATK, DeepVariant, etc.)                        |
| Gene annotation (GTF/GFF)        | Functional consequence assignment                                                 | [GENCODE](https://www.gencodegenes.org/human/)                            |
| gnomAD frequency file            | Population frequency lookup (PM2, BS1 and BA1 evidence)                           | [gnomAD downloads](https://gnomad.broadinstitute.org/downloads)           |
| ClinVar file (optional)          | Clinical significance lookup                                                      | [ClinVar FTP](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/)                  |
| CADD scores (optional)           | Pathogenicity scoring                                                             | [CADD download](https://cadd.gs.washington.edu/download)                  |
| REVEL scores (optional)          | Pathogenicity scoring                                                             | [REVEL download](https://sites.google.com/site/revelgenomics/)            |
| SpliceAI scores (optional)       | Splice impact prediction                                                          | [SpliceAI precomputed](https://basespace.illumina.com/s/otSPW8hnhaZR)     |
| ClinVar protein index (optional) | PS1/PM5 evidence criteria (same/different missense at known pathogenic positions) | Generated from ClinVar VCF via `scripts/prepare_clinvar_protein_index.py` |
| Reference FASTA (optional)       | Codon-level consequence calling                                                   | [UCSC or Ensembl](https://hgdownload.soe.ucsc.edu/goldenPath/)            |

Or skip manual downloads entirely using the bundle downloader (v0.6.0+):

```bash
vartriage bundle download --bundle clinvar
vartriage bundle download --bundle gnomad-exomes-chr22
vartriage bundle download --bundle gencode
vartriage bundle download --bundle revel
vartriage --vcf sample.vcf.gz --output results.json --use-bundles
```

The gnomAD bundle covers chromosome 22 only, and there is no CADD bundle (use `--cadd-scores` or `--cadd-remote`).

Or use API mode (v0.7.0+) for gene panels without any local files:

```bash
pip install vartriage[api]
vartriage --vcf panel.vcf --output results.json --mode api
```

See [Reference Files](reference-files.md) for column format requirements and preparation steps.
