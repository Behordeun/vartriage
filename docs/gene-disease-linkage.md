# Gene-Disease Linkage Guide

Added in v0.12.0. Connects variants to their clinical context via gene-level annotations from OMIM, ClinGen, HPO, and gnomAD constraint data.

## Overview

When gene-disease linkage is active, each variant receives a `gene_context` containing:

- **Disease associations** from OMIM (disease name, MIM number, inheritance mode)
- **ClinGen validity** level (Definitive, Strong, Moderate, Limited, etc.)
- **gnomAD constraint** metrics (pLI, LOEUF, mis_z)
- **Actionability** status from ClinGen curations
- **Phenotype match score** (0.0-1.0) when patient HPO terms are provided

## Quick start

```bash
# Phenotype-driven prioritization for an epilepsy patient
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --hpo-terms HP:0001250,HP:0001249,HP:0002197

# Filter to autosomal recessive genes only
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --inheritance-mode AR

# Annotate medically actionable findings (non-destructive tagging)
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --flag-actionable

# Filter output strictly to medically actionable genes
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --filter-actionable-only

# Custom knowledge data directory
vartriage --vcf patient.vcf.gz --output results.json \
  --gene-annotation gencode.gtf --gnomad gnomad.tsv \
  --hpo-terms HP:0001250 --knowledge-dir /path/to/custom/data/
```

## CLI flags

| Flag                     | Description                                                                     |
| ------------------------ | ------------------------------------------------------------------------------- |
| `--hpo-terms`            | Comma-separated HPO term IDs (HP:NNNNNNN format). Activates phenotype boost     |
| `--inheritance-mode`     | Filter to genes matching this mode: AD, AR, XL, XLD, XLR, MT. Exact match on the OMIM code: `XL` does not match `XLD` or `XLR` |
| `--flag-actionable`      | Annotate ClinGen actionable genes without filtering out non-actionable variants |
| `--filter-actionable-only` | Filter stream to retain only variants in ClinGen actionable genes             |
| `--knowledge-dir`        | Path to custom TSV data directory (defaults to bundled package data)            |

Any of these flags activates the gene-disease linkage pipeline stage.

## Phenotype-driven prioritization

When `--hpo-terms` is provided, variants in genes whose HPO annotations overlap with the patient's phenotype receive a ranking boost:

```text
boosted_score = prioritization_score * (1 + overlap)
```

Where `overlap` = (number of patient HPO terms matching the gene) / (total patient HPO terms).

The boost factor ranges from 1.0 (no match) to 2.0 (perfect match). It is applied after prioritization scoring and before ACMG classification, and it changes only the ranking: the ACMG classification of a variant does not depend on its phenotype match.

Reports are ordered by the phenotype-adjusted rank, `composite_rank * (1 + overlap)`. `composite_rank` itself keeps the unboosted value, and `phenotype_match_score` holds the overlap, so both parts of the ranking appear in the JSON and CSV output. `prioritization_score` (the maximum single predictor score) is multiplied by the same factor, but it does not set the order.

The JSON, CSV and PDF reports are ordered by the adjusted rank within each scoring batch (10,000 variants by default), the same scope as the unboosted sort. The clinical report orders findings by classification tier, then by the adjusted rank within each tier, and its findings table shows the adjusted rank next to the composite rank when the boost changed it. The annotated VCF keeps the record order of the input VCF, and its `VARTRIAGE_RANK` field is the unboosted composite rank. Without `--hpo-terms`, the adjusted rank equals `composite_rank` and no order changes.

### Example

Patient presenting with seizures (HP:0001250) and intellectual disability (HP:0001249):

- **SCN1A** (Dravet syndrome): gene has both terms in HPO annotations. Overlap = 2/2 = 1.0. Score boosted by 2x.
- **BRCA1** (breast cancer): gene HPO terms don't overlap with epilepsy. Overlap = 0/2 = 0.0. No boost.

Result: a SCN1A variant with a composite rank of 0.6 ranks as 1.2, above a BRCA1 variant with a composite rank of 0.9 in the same batch. In the clinical report it ranks above the BRCA1 variant when both have the same classification.

## Inheritance mode filtering

When `--inheritance-mode AR` is set:

- Variants in genes with **only AD** inheritance in OMIM are dropped
- Variants in genes with **AR** (among potentially multiple modes) pass through
- Intergenic variants (no gene) pass through
- Genes **absent from OMIM** pass through (benefit of the doubt)

This is useful for consanguineous families where you expect homozygous AR variants to be causative.

## Actionability tagging and filtering

VarTriage provides two complementary actionability controls:

1. **Non-destructive annotation (`--flag-actionable`)**:
   - `gene_context.is_actionable` is populated whenever gene-disease linkage is active, for any of the five flags, so this flag on its own only turns the linkage stage on. The intervention type is held in the knowledge base (bundled data: surveillance, therapeutic) but is not written to JSON or CSV output.
   - Preserves all variants in the stream without excluding non-actionable or uncurated genes.
   - Ideal for comprehensive reports where actionability is highlighted for downstream clinical review.

2. **Exclusion filtering (`--filter-actionable-only`)**:
   - Strictly filters the variant stream to retain only variants in genes with ClinGen actionability curations (intergenic variants pass through).
   - Filters out variants in genes lacking actionability curations.
   - Ideal for targeted secondary-findings analysis or focused actionable-variant triage.

## Output fields

### JSON

```json
{
  "chromosome": "chr2",
  "position": 166848884,
  "gene_name": "SCN1A",
  "acmg_classification": "Pathogenic",
  "disease_associations": [
    {
      "disease_name": "Dravet syndrome",
      "mim_number": "607208",
      "inheritance_mode": "AD"
    }
  ],
  "clingen_validity": "Definitive",
  "gene_constraint": {
    "pli": 1.0,
    "loeuf": 0.07,
    "mis_z": 5.44
  },
  "is_actionable": false,
  "phenotype_match_score": 1.0
}
```

### CSV

New columns appended after `missing_data_sources`:

| Column                  | Description                                               |
| ----------------------- | --------------------------------------------------------- |
| `disease_associations`  | Semicolon-separated: `"Dravet syndrome [MIM:607208] (AD)"`|
| `clingen_validity`      | Definitive, Strong, Moderate, Limited, Disputed, Refuted, No Known Disease Relationship, or empty |
| `gene_constraint_pli`   | pLI score (0.0-1.0)                                       |
| `gene_constraint_loeuf` | LOEUF score                                               |
| `gene_constraint_mis_z` | Missense Z-score                                          |
| `is_actionable`         | True/False                                                |
| `phenotype_match_score` | Overlap fraction (0.0-1.0)                                |

## Python API

```python
from pathlib import Path
from vartriage import Pipeline, PipelineConfig, AnnotationConfig, ReportConfig
from vartriage.knowledge.config import KnowledgeBaseConfig

knowledge = KnowledgeBaseConfig(
    hpo_terms=frozenset({"HP:0001250", "HP:0001249"}),
    inheritance_mode="AD",
)

config = PipelineConfig(
    vcf_path=Path("patient.vcf.gz"),
    output_path=Path("results.json"),
    annotation=AnnotationConfig(
        gene_annotation_path=Path("gencode.gtf"),
        gnomad_path=Path("gnomad.tsv"),
    ),
    report=ReportConfig(output_format="json"),
    knowledge=knowledge,
)

pipeline = Pipeline(config)
pipeline.run()
```

Access the registry directly for gene lookups:

```python
from vartriage.knowledge import GeneKnowledgeRegistry, KnowledgeBaseConfig

config = KnowledgeBaseConfig(
    hpo_terms=frozenset({"HP:0001250", "HP:0001249"}),
)
registry = GeneKnowledgeRegistry(config)

# Gene-level annotations
ann = registry.annotate_gene("SCN1A")
print(ann.disease_associations)  # tuple of DiseaseAssociation
print(ann.constraint.pli)  # 1.0
print(ann.clingen_validity)  # "Definitive"

# Phenotype overlap
overlap = registry.phenotype_overlap("SCN1A")  # 1.0
```

## Data files

Bundled TSV files live at `vartriage/data/knowledge/`:

| File                          | Columns                                                  | Content                        |
| ----------------------------- | -------------------------------------------------------- | ------------------------------ |
| `omim_gene_disease.tsv`       | gene_symbol, disease_name, mim_number, inheritance_mode  | OMIM gene-disease map          |
| `hpo_gene_annotations.tsv`    | gene_symbol, hpo_terms (semicolon-separated)             | HPO phenotype terms            |
| `clingen_validity.tsv`        | gene_symbol, validity_level                              | ClinGen validity               |
| `gnomad_constraint.tsv`       | gene_symbol, pli, loeuf, mis_z                           | gnomAD constraint              |
| `clingen_actionability.tsv`   | gene_symbol, intervention_type                           | ClinGen actionability          |

### Custom data

To use your own gene-disease data, create a directory with the same TSV format and pass it via `--knowledge-dir`. A missing file gives empty lookups and a logged warning; a file whose header lacks the required columns raises a `ValueError`.

### Updating bundled data

The bundled dataset covers 22 clinically relevant genes (15 of them with ClinGen actionability curations) and is current as of the release date. For broader coverage, prepare your own TSVs from:

- [ClinGen Gene-Disease Validity](https://search.clinicalgenome.org/kb/gene-validity)
- [HPO Gene Annotations](https://hpo.jax.org/data/annotations)
- [gnomAD Gene Constraint](https://gnomad.broadinstitute.org/downloads)
- [ClinGen Actionability](https://actionability.clinicalgenome.org/)

## Pipeline integration

```text
AnnotationEngine (consequence + frequency + ClinVar)
  → [GeneFilter]
  → GeneKnowledgeAnnotator (gene_context + inheritance filter + actionability filter)
  → PrioritizationEngine (scoring)
  → Phenotype Boost (score * (1 + overlap))
  → ACMGClassifier
  → ReportGenerator
```

The `GeneKnowledgeAnnotator` runs after the `AnnotationEngine` because it needs the resolved `gene_name` from consequence calling. It's constructed once at `Pipeline.__init__` and reused across runs to avoid re-loading TSV files.

## Validation

The `scripts/validate_affected_patient.py` script demonstrates a full clinical validation by:

1. Taking the healthy GIAB HG002 chr22 VCF (50,284 variants)
2. Spiking in 5 known pathogenic NF2 variants from ClinVar
3. Running the pipeline with NF2-matching HPO terms
4. Verifying that NF2 variants are correctly annotated with disease associations, constraint metrics, actionability, and phenotype match score

Run it:

```bash
python scripts/validate_affected_patient.py
```

## Limitations

- Phenotype matching uses exact HPO term overlap. Semantic similarity (HPO ontology traversal) is not yet implemented.
- Bundled data covers 22 genes (15 with actionability curations). Broader coverage requires custom TSV files.
- Gene-disease data is static per release. Use `--knowledge-dir` for more current data.
- Inheritance mode filtering uses OMIM annotations only (not patient genotype).
