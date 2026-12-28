# Validation

This document describes how to validate vartriage against benchmark datasets and details its benchmark performance (research use only; not validated for clinical use). Three validation datasets are evaluated, with different cohorts, data sources and sizes. Numbers from one are not comparable with numbers from another:

1. **ClinVar Expert-Panel (eRepo) Benchmark** — measuring multi-tier ACMG classification concordance, pathogenic sensitivity, missense sensitivity, positive predictive value (PPV), and Cohen's $\kappa$ against expert consensus.
2. **Stage 3 Full-Genome ClinVar Benchmark (v1.4.4)** — 18,166 expert-curated ClinVar variants (12,545 pathogenic, 5,621 benign) run through the full pipeline with remote gnomAD, genome-wide REVEL and GENCODE v46.
3. **GIAB chr22 Benchmark** — genomic-scale validation measuring specificity, execution footprint, and runtime characteristics on whole-genome sequencing data.

## Headline Benchmark: ClinVar eRepo (v1.2.0 Shipped Release)

The v1.2.0 production evaluation reflects the frozen ClinGen SVI Bayesian point framework (Tavtigian et al. 2018, 2020) with PM2 calibrated to Supporting strength (+1 point) per ClinGen SVI 2020 recommendations and PVS1 Very Strong gated on established ClinGen loss-of-function disease mechanisms. The benchmark cohort is 15,334 ClinGen eRepo variants (3+ star SNVs): 6,476 expert Pathogenic/Likely Pathogenic, 5,233 expert Benign/Likely Benign and 3,625 expert VUS. This run used gnomAD GraphQL API frequencies, Ensembl VEP consequences and REVEL scores, with SpliceAI scores for 2,097 variants. REVEL matched 52.8% of variants. It is a different cohort and a different data stack from the Stage 3 benchmark below.

> **Reproducibility.** These figures were recorded from one-off scripts that are not in this repository, and the per-variant output was not archived. `scripts/validate_clingen_erepo.py` does not reproduce them: it no longer runs against the current classifier API and it selects a different ClinVar snapshot. Treat them as recorded results that have not been independently reproduced. The Stage 3 benchmark below uses a frozen truth set and can be re-run with `scripts/run_benchmark.py`.

All metrics include two-sided 95% Wilson score confidence intervals:

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| Positive Predictive Value (PPV) | 0.916 | [0.906, 0.925] | 3,344 (P/LP calls) |
| Overall Pathogenic Sensitivity | 0.473 | [0.461, 0.485] | 6,476 |
| Nonsense Sensitivity | 0.815 | [0.798, 0.831] | 2,134 |
| Splice-Site Sensitivity | 0.775 | [0.746, 0.800] | 918 |
| Missense Sensitivity | 0.185 | [0.172, 0.198] | 3,319 |
| Cohen's $\kappa$ (unweighted, 5-tier) | 0.135 | [0.126, 0.144] | 15,334 |

Sensitivity rows use the expert P/LP variants of each class as the denominator. The PPV denominator is the 3,344 variants VarTriage called Pathogenic or Likely Pathogenic (3,064 true positives). Of the 280 false positives, 258 are variants with an expert VUS assertion and 22 are expert Benign or Likely Benign.

### Clinical Positioning: Computational Triage Pre-filter and VUS Stratifier

VarTriage is engineered from first principles as an **research-use computational triage pre-filter and VUS stratifier**, separating high-confidence candidates from variants requiring experimental or manual curation, rather than a standalone diagnostic classifier.

#### 1. High Positive Predictive Value (91.6% PPV)

When VarTriage renders a Pathogenic or Likely Pathogenic call, that call is backed by multi-layered, guideline-calibrated computational evidence. The tool prioritizes clinical precision over aggressive classification: clinical genetics workflows cannot afford high false-positive rates that trigger unwarranted follow-up or diagnostic misdirection.

#### 2. The Missense Bottleneck in Pure Computational Triage (18.5% Sensitivity)

A superficial reading of an 18.5% missense sensitivity might suggest underperformance. In reality, it represents rigorous adherence to ACMG/AMP and ClinGen SVI specifications.

Under the ClinGen SVI Bayesian point system:
- **Pathogenic:** $\ge +10$ points
- **Likely Pathogenic:** $+6$ to $+9$ points
- **Variant of Uncertain Significance (VUS):** $0$ to $+5$ points
- **Likely Benign:** $-1$ to $-6$ points
- **Benign:** $\le -7$ points

In a pure computational triage setting (processing raw VCFs without clinical phenotypes, pedigree records, or laboratory assays):
- An in-silico predictor (REVEL > 0.773 or > 0.932) earns PP3 at Moderate (+2) or Strong (+4) points.
- Population rarity (confirmed absence or gnomAD AF $< 10^{-4}$; $10^{-5}$ for dominant genes when disease-aware thresholds are enabled) earns PM2 at Supporting (+1) point per ClinGen SVI 2020.
- Combined, PP3 + PM2 yield $+3$ to $+5$ points.

Because $+5$ points remains below the $+6$ point threshold required for Likely Pathogenic, an isolated missense variant **cannot and should not cross into Likely Pathogenic** without orthogonal evidence:
- Experimental functional assays (**PS3**, +4 or +8 points)
- Case-level segregation, de novo occurrence, or parental phase (**PS2/PS4**, +2 to +8 points)
- Specific allelic recurrence of established pathogenic residues (**PS1/PM5**, +2 or +4 points via ClinVar protein index)

Tools that report missense sensitivities of 70–85% on automated benchmarks typically achieve this by:
1. Treating PM2 as Moderate (+2 points) or Strong (+4 points), directly violating ClinGen SVI calibration.
2. Inappropriately stacking multiple collinear in-silico tools (e.g. CADD + REVEL + PolyPhen) as independent lines of evidence.
3. Over-calling variants based on ClinVar assertions without verifying independent underlying criteria.

VarTriage strictly refuses to artificially escalate missense variants. Holding unverified missense variants at VUS follows from the ClinGen SVI point framework: computational evidence plus rarity reaches at most +5 points, below the +6 needed for Likely Pathogenic.

#### 3. High Nonsense Sensitivity (81.5%)

For nonsense variants, loss of function is often the primary disease mechanism. When a gene possesses an established LoF mechanism (curated via ClinGen Haploinsufficiency Score 3 or 30), PVS1 fires at Very Strong (+8 points). Combined with PM2 at Supporting (+1 point) or protein length alteration (PM4, +2 points), the variant easily clears the Likely Pathogenic ($\ge +6$) or Pathogenic ($\ge +10$) threshold, achieving 81.5% sensitivity (1,740 of 2,134). The benchmark results label this stratum Nonsense and do not report frameshifts separately.

#### 4. Understanding the Concordance Metric: Cohen's $\kappa$ = 0.135

Unweighted Cohen's $\kappa$ measures chance-corrected categorical agreement across all 5 ACMG tiers. In a benchmark where most of the truth set consists of expert-panel resolved variants in the definitive Pathogenic and Benign extremes (3,625 of the 15,334 variants, 23.6%, are expert VUS, which also contribute to the disagreement) and an automated pre-filter deliberately holds variants lacking functional/clinical evidence in the middle tier (VUS), standard unweighted $\kappa$ penalizes every P $\to$ VUS or B $\to$ VUS triage holding as a 100% classification error.

Crucially:
- Directional inversions (calling a true Pathogenic variant Benign, or a true Benign variant Pathogenic) are rare: 37 of 11,709 expert P/LP and B/LB variants (15 expert P/LP called B/LB, 22 expert B/LB called P/LP).
- In a triage setting, routing an uncertain variant to VUS is the conservative choice: it signals that manual expert review or functional testing is required. Routing an uncertain variant to Likely Pathogenic on in-silico evidence alone risks over-calling.
- Evaluated as a triage pre-filter (flagging variants with enough computational evidence to warrant expert review), the 91.6% PPV is agreement with ClinGen eRepo expert-panel assertions. It is not a measure of diagnostic certainty.

#### 5. Benign Sensitivity and Evidence Progress

Historically, automated benign classification was constrained by missing benign criteria. With the implementation of BP1 (missense in established LoF disease gene without pathogenic missense) and BP3 (in-frame indel in repetitive sequence), benign resolution can expand under the SVI framework alongside BS1/BS2/BA1. BP1 needs a ClinVar protein index, which the CLI does not load (see [ACMG criteria](acmg-criteria.md)), and BP3 needs a repeat flag in the VCF INFO field. Complete benign resolution requires manual clinical correlation (BP6) and negative functional assays (BS3).

---

## Stage 3 Full-Genome Validation Benchmark (v1.4.4)

The Stage 3 benchmark runs the end-to-end VarTriage pipeline over a frozen genome-wide ClinVar truth set ($n = 18,166$ variants on GRCh38, covering 11,896 SNVs and 6,270 Indels on chr1-7, chr9-22, chrX and chrM; the truth set contains no chr8 or chrY variants). The truth set is rebuilt from the ClinVar release of 2026-09-28 and committed under `validation/truth_set/`. The run uses GENCODE v46 transcript annotation, the GRCh38 primary assembly FASTA, genome-wide REVEL v1.3 scores, gnomAD v4.1.1 composite remote frequency resolution (`gnomad-v4-grch38`, exomes with a genomes fallback) and the gene knowledge files in `validation/knowledge/` (a seed set of 22 genes for ClinGen validity, HPO and OMIM (15 for actionability), plus gnomAD v4.0 constraint metrics for all genes). Every input is pinned by SHA-256 in `validation/benchmark_lock.json`, and [Reproducing the benchmarks](reproducing-benchmarks.md) gives the commands that rerun it and check the counts against `validation/expected_stage3.json`.

All metrics are computed with two-sided 95% Wilson score confidence intervals:

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| Positive Predictive Value (PPV) | **0.999** | [0.998, 1.000] | 6,488 |
| Specificity | **0.997** | [0.994, 0.999] | 2,246 |
| Pathogenic Sensitivity | **0.517** | [0.508, 0.525] | 12,545 |
| Negative Predictive Value (NPV) | **0.270** | [0.260, 0.279] | 8,303 |
| Cohen's $\kappa$ (unweighted, 5-tier) | **0.054** | n/a* | 18,166 |

*\* $\kappa$ is an inter-rater agreement coefficient rather than a binomial proportion; Wilson score confidence intervals do not apply.*

PPV and specificity are computed over resolved calls only: the 9,409 VUS calls (6,034 on pathogenic truth, 3,375 on benign truth) are in neither denominator. Read them together with the sensitivity of 0.517 and a benign recall of 39.9% (2,240 of 5,621 benign truth variants called Benign or Likely Benign). These figures come from runs that start with an empty gnomAD cache, which `scripts/reproduce_benchmark.py` does by default. Two such runs gave identical counts. The gnomAD exomes release has no chrM file, so the 127 mitochondrial truth variants carry no population frequency in this run.

### Confusion Matrix & Classification Breakdown

| VarTriage \ Truth | Pathogenic | Benign | Total Calls |
| --- | --- | --- | --- |
| **Pathogenic** | 8 | 0 | 8 |
| **Likely Pathogenic** | 6,474 | 6 | 6,480 |
| **VUS (Held)** | 6,034 | 3,375 | 9,409 |
| **Likely Benign** | 29 | 866 | 895 |
| **Benign** | 0 | 1,374 | 1,374 |
| **Total Truth** | 12,545 | 5,621 | 18,166 |

### Metric Derivations & VUS Handling

For a triage pre-filter, variants fall into three operational categories: **actionable pathogenic** (Pathogenic / Likely Pathogenic), **indeterminate / held** (VUS), and **benign** (Benign / Likely Benign). The benchmark harness reports metrics based on explicit definitions of true and false calls:

- **Positive Predictive Value (PPV = 0.999, $n = 6,488$)**:
  $$\text{PPV} = \frac{\text{TP}}{\text{TP} + \text{FP}} = \frac{8 + 6,474}{(8 + 6,474) + (0 + 6)} = \frac{6,482}{6,488} = 0.9991$$
  Of all variants classified as Pathogenic or Likely Pathogenic, 99.91% are expert-curated pathogenic variants (6 false positives).

- **Specificity (0.997, $n = 2,246$)**:
  $$\text{Specificity} = \frac{\text{TN}}{\text{TN} + \text{FP}} = \frac{866 + 1,374}{(866 + 1,374) + 6} = \frac{2,240}{2,246} = 0.9973$$
  Evaluated across all definitive benign classifications ($B / LB$) plus false-positive pathogenic classifications ($FP = 6$).

- **Pathogenic Sensitivity (0.517, $n = 12,545$)**:
  $$\text{Sensitivity} = \frac{\text{TP}}{\text{Total Positive Truth}} = \frac{6,482}{12,545} = 0.5167$$
  Here, non-detected pathogenic variants ($FN = 6,063$) consist of $6,034$ variants held at VUS and $29$ variants classified as Likely Benign.

- **Negative Predictive Value (Harness $\text{NPV} = 0.270, n = 8,303$ vs. Resolved Benign $\text{PV} = 0.987, n = 2,269$)**:
  In the automated benchmark runner, negative predictive value is defined conservatively as:
  $$\text{NPV}_{\text{harness}} = \frac{\text{TN}}{\text{TN} + \text{FN}} = \frac{2,240}{2,240 + 6,063} = \frac{2,240}{8,303} = 0.2698$$
  Because the automated test harness includes all uncalled pathogenic variants held at VUS ($6,034$) in the false-negative pool ($FN = 6,063$), the harness NPV ($27.0\%$) reflects sensitivity holding rather than misclassification.

  When evaluated on **resolved benign calls** (Benign and Likely Benign, $n = 2,269$ total calls):
  $$\text{Benign Predictive Value} = \frac{\text{TN}}{\text{TN} + \text{Directional FN}} = \frac{2,240}{2,240 + 29} = \frac{2,240}{2,269} = 0.9872 \; (98.7\%)$$
  Only $29$ pathogenic truth variants ($0.23\%$ of positive truth) received a Likely Benign classification (zero received Benign), while $2,240$ were concordant benign.

### Clinical Takeaways

1. **Low false discovery rate (0.09%)**: Across 6,488 total pathogenic calls (Pathogenic and Likely Pathogenic), 6 were expert-curated Benign or Likely Benign in this truth set ($\text{PPV} = 99.91\%$, so the false discovery rate is $1 - \text{PPV} = 0.09\%$). This is agreement with ClinVar assertions, not a clinical error rate. The false-positive rate among resolved benign calls is $6 / 2{,}246 = 0.27\%$ (specificity 99.7%, below).
2. **High Specificity (99.7%)**: Of the resolved benign calls, 2,240 out of 2,246 were concordant ($\text{Specificity} = 99.73\%$), reflecting the population frequency ceilings (BA1/BS1) and the calibrated computational benign rules.
3. **Computational Triage Ceiling (51.7% Overall Sensitivity)**: Consistent with the ClinGen SVI Bayesian point framework, unobserved missense variants lacking case-level segregation (PS2/PS4), experimental functional assays (PS3), or established protein recurrence (PS1/PM5) earn a maximum of $+5$ points (PP3 Moderate/Strong $+2$ to $+4$ plus PM2 Supporting $+1$). Because $+5$ points remains below the $+6$ points required for Likely Pathogenic, holding unverified missense at VUS follows from the point arithmetic. It is not a clinical validation. Over 99.5% of truth-positive non-calls (6,034 of 6,063) were held at VUS rather than misclassified as benign.
4. **Understanding Cohen's $\kappa$ = 0.054 in Genome-Wide Truth Sets**: Unweighted Cohen's $\kappa$ measures chance-corrected categorical agreement across all 5 discrete ACMG tiers. In the Stage 3 cohort ($n = 18,166$), the truth set is composed exclusively of definitive ClinVar assertions (Pathogenic and Benign), with zero truth variants labeled VUS. Because VarTriage operates as a research-use computational pre-filter that intentionally holds unverified missense and non-coding variants at VUS ($9,409$ total VUS calls: $6,034$ on positive truth, $3,375$ on negative truth), unweighted $\kappa$ penalizes every single VUS hold as a complete disagreement. Compared to the curated eRepo panel ($\kappa = 0.135$, where clinical panels enrich for well-characterized LoF variants), the full-genome truth set spans a broader spectrum of uncurated and non-coding variants, naturally expanding the VUS holding pool. As shown by the $99.9\%$ PPV and $99.7\%$ Specificity, directional misclassifications remain near zero ($0.09\%$ FP and $0.23\%$ directional FN).

---

## Historical Benchmarks (Superseded Runs)

### v1.4.0 Full-Genome Run (before the minus-strand codon fix)

This run used the same truth set, references and gene knowledge files as the v1.4.4 run above, but read gnomAD frequencies through a shared cache in `~/.vartriage`. That cache held empty entries written by older releases that queried exomes only, and the genomes fallback was skipped for those variants. With that cache, 1,175 truth variants that have a genomes frequency got none, so the benign side of this run is understated. Re-running the v1.4.0 tag against the same cache reproduces these counts exactly. On that cache, bisecting the commits between v1.4.0 and v1.4.4 puts the change in true and false positives on the fix for minus-strand codon resolution: it added 315 true positives and removed 2 false positives. The pathogenic counts of v1.4.4 are the same with the shared cache and with an empty one.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP call) | 0.999 | [0.997, 0.999] | 6,175 |
| Specificity | 0.994 | [0.988, 0.997] | 1,364 |
| Pathogenic sensitivity | 0.492 | [0.483, 0.500] | 12,545 |
| NPV | 0.175 | [0.167, 0.184] | 7,734 |

The counts were TP 6,167, FP 8, TN 1,356 and FN 6,378, with 6,321 VUS calls on pathogenic truth and 4,257 on benign truth.

### Historical Run 1: v1.0.0 Full-Genome Release Run (PM2 Moderate Era)

The v1.0.0 release figures come from a single full-genome run over an expert-curated truth set of 18,166 pinned-ClinVar variants (GRCh38), using genome-wide REVEL, gnomAD exomes v4.1.1 frequencies (remote tabix, pinned cache), and GENCODE v46. This run predated the PM2 Supporting reconciliation and the PVS1 LoF mechanism gate.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP call) | 0.999 | [0.997, 0.999] | 8,062 |
| Pathogenic sensitivity | 0.642 | [0.633, 0.650] | 12,545 |
| Specificity | 0.990 | [0.982, 0.994] | 1,187 |
| NPV | 0.207 | [0.197, 0.218] | 5,670 |

### Historical Run 2: v0.17.5 eRepo Run (Pre-Point-Engine)

The earlier eRepo figures below predate both the ClinGen SVI Bayesian point engine (the combining path since v0.18.3) and the v1.0.0 full-genome benchmark. They are retained for history and do not describe the current release. The v0.17.5 eRepo cohort (21,506 classified variants) is a different variant set from the v1.2.0 headline cohort (15,334), so 70.5% and 47.3% sensitivity are not like-for-like.

| Benchmark | Variants | Pathogenic Sensitivity | Specificity | PPV | Runtime |
| --- | --- | --- | --- | --- | --- |
| GIAB chr22 | 50,284 | n/a | 71.8% | n/a | 30 s |
| ClinVar eRepo | 21,506 | 70.5% | n/a | 99.2% | n/a |

---

## GIAB Validation

This document describes how to validate vartriage against Genome in a Bottle (GIAB) benchmark data, a widely used reference set for germline variant calling evaluation. Here it supplies a realistic genome-scale variant set for measuring annotation, concordance with ClinVar assertions and runtime. It does not validate variant calling.

## Overview

The validation uses GIAB sample HG002 (Ashkenazi Jewish trio son) with the v4.2.1 benchmark set on GRCh38. We run vartriage on the benchmark VCF and compare classification results against ClinVar assertions to measure concordance.

This is not a variant *calling* benchmark (vartriage does not call variants). It validates the annotation, prioritization, and ACMG classification stages against known-truth clinical significance.

## What we measure

| Metric                      | Definition                                                                                                                  |
| --------------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| Sensitivity vs ClinVar      | Fraction of ClinVar Pathogenic/Likely Pathogenic variants that vartriage also classifies as Pathogenic or Likely Pathogenic |
| Classification distribution | Breakdown of P / LP / VUS across the variant set                                                                            |
| Evidence tag coverage       | How often each ACMG criterion (PVS1, PM2, PP3, PP5) fires                                                                   |
| Missing data rate           | Fraction of variants lacking gnomAD, ClinVar, or predictor scores                                                           |

## Quick start

```bash
# Install dependencies
pip install vartriage[all]
brew install bcftools htslib wget  # macOS
# or: apt-get install bcftools tabix wget  # Ubuntu/Debian

# Run the validation script
./scripts/validate_giab.sh --output-dir validation_results
```

The script handles downloading, extraction, running the pipeline, and computing metrics. Expect ~20 GB of downloads on first run (gnomAD chr22 is the largest file). Subsequent runs reuse cached downloads.

By default the script passes no reference FASTA, so consequences use the positional heuristic. Add `--reference-fasta /path/to/GRCh38.fa` (indexed with `samtools faidx`) to resolve codons from the sequence. Each run writes `results/reference_fasta_<timestamp>.txt` recording which of the two was used, so a result file can be interpreted later. Runs of this script before the option existed passed no FASTA. Whether the Stage 3 benchmark above used one was not recorded.

## Data sources

| Resource                          | Size    | Source                                                                                                                           |
| --------------------------------- | ------- | -------------------------------------------------------------------------------------------------------------------------------- |
| GIAB HG002 benchmark VCF (GRCh38) | ~250 MB | [NIST FTP](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/) |
| GIAB high-confidence regions BED  | ~2 MB   | Same FTP                                                                                                                         |
| ClinVar VCF (GRCh38)              | ~80 MB  | [NCBI FTP](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/)                                                                 |
| gnomAD v4.1.1 exomes chr22        | ~4.7 GB | [gnomAD Downloads](https://gnomad.broadinstitute.org/downloads)                                                                  |

The script downloads chr22 only for a faster validation cycle. For full-genome validation, modify the script to download the complete gnomAD exomes VCF and remove the `-r chr22` filter.

## Expected results (chr22)

Based on GIAB HG002 chr22 with ClinVar and gnomAD annotation:

- Roughly 50,000 to 85,000 variants pass quality filters in the high-confidence regions (50,284 in the committed v0.17.2 GIAB run; the example output below shows 84,231)
- 5-15 variants have ClinVar Pathogenic or Likely Pathogenic assertions
- P/LP concordance vs ClinVar is measured on those few variants (11 of 12 in the example output below), so it is not a statistically meaningful sensitivity estimate
- Most variants classify as VUS (expected for a healthy individual's germline)

## Interpreting validation output

The script produces four output files:

### validation_metrics.json

```json
{
  "validation_summary": {
    "total_variants_processed": 84231,
    "classification_distribution": {
      "VUS": 84210,
      "Likely_Pathogenic": 14,
      "Pathogenic": 7
    }
  },
  "concordance": {
    "clinvar_actionable_count": 12,
    "pipeline_actionable_count": 21,
    "concordant_count": 11,
    "sensitivity_vs_clinvar": 0.917
  }
}
```

### Key considerations

**Why sensitivity might be below 100%:**

- ClinVar assertions based on functional studies that the pipeline cannot replicate computationally
- Variants where CADD/REVEL scores are below threshold despite clinical evidence
- Variants in regions not covered by the predictor score files

**Why pipeline might flag variants ClinVar does not:**

- PM2 fires for rare variants absent from gnomAD, even without ClinVar annotation
- PP3 fires on high predictor scores regardless of ClinVar status
- These are *candidates* for clinical review, not false positives per se

## Full-genome validation

For full validation across all chromosomes:

```bash
# Modify the script to use full gnomAD and CADD/REVEL scores
# Warning: requires ~500 GB disk space and several hours
export FULL_GENOME=true
./scripts/validate_giab.sh --output-dir full_validation
```

You will also need:

- CADD whole-genome pre-scored file (~350 GB uncompressed)
- REVEL scores file (~2 GB)
- SpliceAI pre-computed scores (~30 GB)
- GENCODE v44 GTF (~1.5 GB)

## Trio validation

To validate inheritance pattern classification, use the full Ashkenazi trio:

```bash
vartriage \
  --vcf giab_trio_merged.vcf.gz \
  --proband HG002 \
  --mother HG004 \
  --father HG003 \
  --output trio_validation.json \
  --output-format json \
  --gnomad refs/gnomad.v4.exomes.vcf.bgz \
  --clinvar refs/clinvar.tsv \
  --cadd-scores refs/cadd_v1.7.tsv \
  --revel-scores refs/revel_v1.3.tsv
```

Expected: de novo variants in HG002 should be correctly identified when comparing against parental genotypes.

## CI integration

The validation script can run in CI with a cached reference data volume:

```yaml
# .github/workflows/validation.yaml (manual trigger)
name: GIAB Validation
on: workflow_dispatch
jobs:
  validate:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with:
          python-version: "3.11"
      - run: pip install -e .[all]
      - run: sudo apt-get install -y bcftools tabix
      - run: ./scripts/validate_giab.sh
      - uses: actions/upload-artifact@v4
        with:
          name: validation-results
          path: validation_results/
```

This runs on-demand rather than on every PR (too slow and too much data).

---

## ClinVar Expert-Panel (eRepo) Validation

> **Historical (v0.17.5), superseded by the v1.2.0 eRepo benchmark at the top of this document.** The figures in this section predate the ClinGen SVI Bayesian point engine (the combining path since v0.18.3) and the v1.2.0 benchmark. They are retained to document the eRepo methodology and the pre-point-engine behavior, and do not describe the current release.

The eRepo validation uses ClinVar submissions from Expert Panels only (review status 3+ stars). These are the highest-confidence clinical variant interpretations available, representing consensus multi-lab assessments.

### eRepo Overview

Unlike GIAB (which tests runtime and specificity on a healthy genome), the eRepo benchmark directly measures whether vartriage's ACMG criteria produce correct classifications for variants with established clinical significance.

### Data source

- ClinVar VCF filtered to `CLNREVSTAT` containing "reviewed_by_expert_panel"
- 21,928 variants across all chromosomes
- Split: 12,274 Pathogenic/Likely Pathogenic, 5,531 Benign/Likely Benign and 3,703 VUS (expert assertions)

### Metrics (v0.17.5, SpliceAI SQLite + remote gnomAD)

| Metric | v0.17.3 (no SpliceAI) | v0.17.5 (SpliceAI SQLite) |
| ------ | --------------------- | ------------------------- |
| Classified variants | 21,614 | 21,506 |
| Pathogenic sensitivity | 65.6% | 70.5% |
| Splice-site sensitivity | 9.8% | 55.9% |
| Benign sensitivity | 6.0% | 6.0% |
| Positive predictive value (PPV) | 99.2% | 99.2% |

### Stratified by consequence type (v0.17.5)

| Consequence | Sensitivity |
| ----------- | ----------- |
| Missense | 46.9% |
| Frameshift | 99.7% |
| Splice_Site | 55.9% |
| Synonymous | 0.0% |

> The two tables above represent the historical v0.17.5 measurements, retained for longitudinal provenance. The current shipped engine is v1.2.0, which enforces ClinGen SVI point-system combining, PM2 at Supporting strength, and the ClinGen curated LoF mechanism gate for PVS1 Very Strong.

### Stratified Performance by Consequence (v1.2.0 Shipped Release)

Per-consequence results from the stored v1.2.0 strict-combining run (`results/concordance_v1.2.0_headline.json` and `results/erepo_stratified.json` in `vartriage-acmg-concordance`; 15,334 variants, 6,476 expert P/LP and 5,233 expert B/LB). Intervals are 95% Wilson. "Benign recall" is the fraction of expert B/LB variants in that class that VarTriage calls Benign or Likely Benign.

| Consequence | Expert P/LP (n) | P/LP sensitivity | 95% CI | Expert B/LB (n) | Benign recall | 95% CI |
| --- | --- | --- | --- | --- | --- | --- |
| Missense | 3,319 | 18.5% (613) | [17.2, 19.8] | 1,594 | 40.6% (647) | [38.2, 43.0] |
| Nonsense | 2,134 | 81.5% (1,740) | [79.8, 83.1] | 16 | 0.0% (0) | [0.0, 19.4] |
| Splice-Site | 918 | 77.5% (711) | [74.6, 80.0] | 285 | 20.0% (57) | [15.8, 25.0] |
| Synonymous | 104 | 0.0% (0) | [0.0, 3.6] | 3,329 | 33.9% (1,127) | [32.3, 35.5] |

Intergenic has one P/LP and nine B/LB variants and is omitted. The stored results contain no per-class count of expert B/LB variants wrongly called P/LP, so per-class specificity cannot be reported from them; the overall false-positive count is 280 on the P/LP side (PPV 91.6%) and 298 on the B/LB side (benign PPV 86.1%).

> **Correction.** Earlier versions of this guide and the README reported "Truncating 91.1% (n = 1,805)" and a missense n of 3,922. Neither is supported by the stored results. 1,805 is the number of null variants reassigned to PVS1 Very Strong (91.5% of them carry an expert Pathogenic assertion), which is a precision figure. The values above come from the stored per-class results.

### Missense sensitivity and predictor choice

The 18.5% missense sensitivity is mostly a property of the point system, not of REVEL.

- **Arithmetic ceiling.** PP3 tops out at Strong (+4) and PM2 is held at Supporting (+1), so computational evidence plus rarity reaches +5, which is a VUS. Likely Pathogenic needs +6. A missense variant clears that only with another independent criterion (PM1, PM5, PS1, or case-level evidence). A more accurate predictor changes which variants earn PP3, but cannot lift them over the line on its own.
- **Where a predictor does matter.** REVEL is matched for 52.8% of the benchmark variants, and removing it costs 9.0 percentage points of overall sensitivity (ablation `no_revel`, 47.3% to 38.3%). A predictor with full missense coverage mainly helps variants that currently have no PP3 or BP4 at all.
- **AlphaMissense and ESM1b (not integrated in this release).** Both were calibrated for PP3/BP4 in Bergquist et al. 2025 (Genet Med, doi:10.1016/j.gim.2025.101402), where all three tools evaluated reached Strong pathogenic evidence. Integration is deferred because (1) this release has not verified the license terms or file size of the genome-wide score files, which must be checked before bundling or downloading them, (2) the calibrated cutoffs from that paper are not yet in `classification/acmg.py`, and (3) a switch must show a measured before/after delta first. Until then PP3/BP4 use REVEL (Pejaver et al. 2022 thresholds), with CADD as the fallback.
- **Single-tool rule.** ClinGen guidance asks for one predefined tool per classification, so a swap replaces REVEL rather than adding a second vote.

#### Missense regression check on GIAB

GIAB HG002 has no pathogenic truth set, so it cannot measure sensitivity. It does measure the specificity side on a healthy genome: how many missense variants reach P/LP, how often PP3 and BP4 fire, and REVEL coverage. `vartriage.validation.missense_regression` summarises the missense subset of a pipeline JSON and compares it with a stored baseline:

```bash
./scripts/validate_giab.sh --output-dir validation_results --region chr22
python -m vartriage.validation.missense_regression <one results json from validation_results/results/> \
    --write-baseline missense_baseline_before.json
# change predictor or thresholds, rerun the pipeline, then:
python -m vartriage.validation.missense_regression <new results json> \
    --baseline missense_baseline_before.json
```

It exits 2 when the input has no Missense variants, has no `variants` key, or when `--baseline` and `--write-baseline` name the same file. It exits 1 if the missense count changes, the P/LP rate rises by more than 0.002 (absolute), or the PP3, BP4 or REVEL-coverage rate moves by more than 0.02. No baseline is committed yet: generate it from a fresh GIAB run on the release you are comparing against. Sensitivity changes must still be measured on the eRepo benchmark.

### Interpretation (v1.2.0)

**High PPV (91.6%)** demonstrates that when VarTriage issues a Pathogenic or Likely Pathogenic call, its call matches the expert-panel assertion in 91.6% of cases on this cohort (research use only). The tool is deliberately conservative and precise: it avoids overcalling in-silico predictions.

**Moderate overall sensitivity (47.3%)** reflects the reality of automated ACMG/AMP classification under the ClinGen SVI Bayesian point system. The majority of clinically curated pathogenic variants in expert repositories are missense changes whose classifications were established via clinical case segregation (PS2/PS4) or in-vitro functional assays (PS3). Because an automated VCF triage tool cannot access medical records or execute wet-lab assays, it retains these variants at VUS rather than inflating computational scores.

**Benign classification dynamics:**
- BP1 (missense in a gene where truncating variants are the established mechanism and missense variants have not been proven pathogenic) and BP3 (in-frame indels in repetitive sequence) are implemented as benign evidence tags (-1 point each) under the SVI framework. BP1 fires only when a ClinVar protein index is supplied through the Python API (the CLI has no flag for it), and BP3 needs a repeat flag in the VCF INFO field.
- Along with BA1 (stand-alone benign frequency), BS1 (frequency greater than expected), and BS2 (observed in healthy controls), benign sensitivity is calibrated to avoid false negatives.
- BP6 (reputable source reports benign without criteria) and BS3 (functional assay demonstrating no deleterious effect) require orthogonal curation and are not inferred computationally.

### Running the eRepo validation

The validation script lives in the paper reproducibility repository (`vartriage-streaming-acmg`):

```bash
cd vartriage-streaming-acmg
pip install -e .
python analysis/validate_erepo.py
```

This produces stratified results in `results/erepo_stratified.json` and summary metrics in the console.

### Comparison to existing tools

| Tool | Pathogenic Sensitivity | PPV | Architecture |
| ---- | ---------------------- | --- | ------------ |
| VarTriage v1.2.0 (shipped) | 47.3% | 91.6% | Streaming, SVI point-engine, calibrated PM2 Supporting, LoF mechanism gate |
| VarTriage v0.17.5 (historical) | 70.5% | 99.2% | Streaming, pre-point-engine, uncalibrated PM2 Moderate |
| BIAS-2015 (reference, source and benchmark not recorded here) | ~85% | ~75% | Batch, requires InterVar |
| AutoACMG (reference, source and benchmark not recorded here) | ~78% | ~82% | Web service |

The VarTriage rows use the cohorts stated in each section above (v1.2.0: 15,334 variants; v0.17.5: 21,506 variants). The external tools' figures come from other benchmarks, so the table is indicative only and not a head-to-head comparison.

VarTriage is positioned as a high-precision, research-use computational triage pre-filter and VUS stratifier with operational simplicity (single pip install, streaming architecture, no Java/Perl), not an uncalibrated diagnostic classifier. Higher apparent sensitivities in other tools frequently stem from uncalibrated point inflation or treating computational predictors as definitive clinical evidence.

### Provenance

Validation results are tracked with full provenance:

```json
{
  "vartriage_version": "0.17.5",
  "clinvar_date": "2025-01-13",
  "genome_build": "GRCh38",
  "gencode_version": "v46",
  "gnomad_version": "v4.1.1",
  "revel_version": "v1.3",
  "spliceai_source": "OpenCRAVAT SQLite",
  "execution_timestamp": "2026-08-17T...",
  "total_variants": 21506
}
```
