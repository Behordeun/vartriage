# Validation

This document describes how to validate vartriage against benchmark datasets and details its benchmark performance (research use only; not validated for clinical use). Three validation datasets are evaluated, with different cohorts, data sources and sizes. Numbers from one are not comparable with numbers from another:

1. **ClinVar Expert-Panel (eRepo) Benchmark**: 22,113 ClinVar expert-panel and practice-guideline variants (12,545 pathogenic, 5,621 benign, 3,947 VUS), with results by consequence and for the expert-VUS tier.
2. **Stage 3 Full-Genome ClinVar Benchmark**: 18,166 expert-curated ClinVar variants (12,545 pathogenic, 5,621 benign) run through the full pipeline with remote gnomAD, genome-wide REVEL and GENCODE v46.
3. **GIAB chr22 Benchmark** — genomic-scale validation measuring specificity, execution footprint, and runtime characteristics on whole-genome sequencing data.

## ClinVar Expert-Panel (eRepo) Benchmark

The eRepo benchmark measures how VarTriage's ACMG classifications compare with ClinVar assertions from ClinGen expert panels and practice guidelines. Its truth set is built from the ClinVar release of 2026-09-28 with the same filters as the Stage 3 set below, and additionally keeps the 3,947 expert-panel VUS assertions as a third tier: 22,113 variants in total, 12,545 expert P/LP, 5,621 expert B/LB and 3,947 expert VUS, committed under `validation/erepo_truth_set/`. The pathogenic and benign variants are the Stage 3 truth set, so the binary metrics are the same as Stage 3. What this benchmark adds is the VUS tier and the per-consequence breakdown.

The run uses the same pinned inputs as Stage 3: GENCODE v46, the GRCh38 primary assembly FASTA, REVEL v1.3, gnomAD v4.1.1 remote frequencies (`gnomad-v4-grch38`) and the gene knowledge files in `validation/knowledge/`. Two runs that each started with an empty gnomAD cache gave identical results in every field. Rerun it with `scripts/reproduce_benchmark.py run --benchmark erepo --references-dir <dir> --out-dir <dir>`, which compares the result with `validation/expected_erepo.json` (see [Reproducing the benchmarks](reproducing-benchmarks.md)).

Three sources of evidence are left out on purpose, and each one lowers some figures:

- **No SpliceAI.** The genome-wide SpliceAI scores are distributed by Illumina behind a sign-in, so they cannot be pinned for anyone who reruns the benchmark. A splice-site variant at a canonical +/-1 or +/-2 intronic position still earns PVS1, at a strength set by the exon it would skip. Any other splice-site variant needs a SpliceAI score above 0.8 for PVS1, so none of them reaches P/LP in this run.
- **No ClinVar protein index.** PS1, PM5 and BP1 need a protein index built from ClinVar. ClinVar is also the source of the truth labels, so using it would let the labels leak into the evidence.
- **No ClinVar annotation.** For the same reason PP5 cannot fire.

### Overall

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP calls against expert P/LP and B/LB) | 0.999 | [0.998, 0.999] | 6,831 |
| PPV counting P/LP calls on expert VUS as unsupported | 0.984 | [0.981, 0.987] | 6,933 |
| Pathogenic sensitivity | 0.544 | [0.535, 0.553] | 12,545 |
| Specificity | 0.996 | [0.993, 0.998] | 2,248 |
| NPV | 0.281 | [0.272, 0.291] | 7,962 |
| Cohen's $\kappa$, 3 tiers (P/LP, VUS, B/LB) | 0.379 | n/a | 22,113 |
| Cohen's $\kappa$, 5 tiers | 0.120 | n/a | 22,113 |

Of the 3,947 expert VUS, VarTriage called 3,562 VUS (90.2%), 102 P/LP (2.6%) and 283 B/LB (7.2%). The 102 P/LP calls on expert VUS are what separate the two PPV rows.

### By consequence

Sensitivity is the share of expert P/LP variants called P/LP. Benign recall is the share of expert B/LB variants called B or LB. Intervals are 95% Wilson.

| Consequence | Expert P/LP | Sensitivity | 95% CI | Expert B/LB | Benign recall | Expert VUS | VUS called P/LP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Frameshift | 5,409 | 0.861 | [0.851, 0.870] | 7 | 0.143 | 87 | 10 |
| Nonsense | 2,046 | 0.772 | [0.753, 0.789] | 9 | 0.000 | 65 | 16 |
| Missense | 3,248 | 0.062 | [0.054, 0.070] | 1,559 | 0.443 | 2,956 | 62 |
| Splice site | 1,361 | 0.285 | [0.262, 0.310] | 97 | 0.175 | 236 | 14 |
| Synonymous | 336 | 0.000 | [0.000, 0.011] | 3,868 | 0.388 | 478 | 0 |
| In-frame deletion | 110 | 0.000 | [0.000, 0.034] | 36 | 0.111 | 58 | 0 |
| In-frame insertion | 26 | 0.000 | [0.000, 0.129] | 20 | 0.300 | 32 | 0 |
| Intergenic | 9 | 0.000 | [0.000, 0.299] | 25 | 0.800 | 34 | 0 |

One stop-loss variant (an expert VUS, called VUS) is omitted.

### Reading the results

The figures follow from the ClinGen SVI point system (Tavtigian et al. 2018, 2020) as VarTriage applies it, with PM2 at Supporting. The tier thresholds on the summed points are:

- **Pathogenic:** $\ge +10$
- **Likely Pathogenic:** $+6$ to $+9$
- **VUS:** $0$ to $+5$
- **Likely Benign:** $-1$ to $-6$
- **Benign:** $\le -7$

- **Null variants.** Frameshift and nonsense variants in a gene with an established loss-of-function mechanism earn PVS1 at Very Strong (+8). With PM2 (+1) they clear Likely Pathogenic, which is why these strata carry most of the true positives. One that escapes nonsense-mediated decay, in the last exon or within 50 coding bases of the last exon-exon junction, gets Strong (+4) instead and stays a VUS without other evidence. A canonical splice-site variant, one that touches the first two or last two intronic bases of an intron between two coding exons, is rated by the exon it would skip, following the ClinGen PVS1 decision tree: Very Strong when the skip shifts the reading frame and NMD is possible, Strong when it removes more than 10% of the protein, Moderate otherwise (see [ACMG criteria](acmg-criteria.md)).
- **Missense.** PP3 tops out at Strong (+4) and PM2 adds +1, so computational evidence plus rarity reaches +5, still a VUS. A missense variant reaches Likely Pathogenic only with another criterion. In this run that can only be PM1 (+2), because PS1 and PM5 are left out and case-level and functional evidence (PS2, PS3, PS4) are not available to a VCF-only tool. Missense sensitivity is therefore low by construction here, not a measure of REVEL alone.
- **Splice sites and in-frame indels.** Splice-site sensitivity is 0.285. A canonical variant rated Strong (+4) or Moderate (+2) reaches at most +5 with PM2, which is a VUS, so only the frameshifting skips reach Likely Pathogenic. Most of the canonical variants held at VUS skip a small in-frame exon. A splice-region variant outside the canonical positions needs a SpliceAI score above 0.8, which this run does not have. In-frame indels earn PM4 (+2) and PM2 (+1) at most, which stays below +6.
- **Expert VUS.** Nine in ten expert VUS stay VUS. Of the 102 that VarTriage calls P/LP, 62 are missense variants that reached +6 through PM1 and PP3, and 40 are frameshift, nonsense or canonical splice-site variants (26 and 14) where PVS1 applied but the expert panel did not reach a pathogenic classification.
- **Benign side.** Specificity is high because few P/LP calls land on expert B/LB variants. Benign recall is low for most strata because a variant needs frequency (BA1, BS1, BS2) or computational benign evidence (BP4, BP7) to move below 0 points, and many expert B/LB variants are rare.

These are agreement figures against ClinVar expert assertions on one truth set. They are not a clinical error rate.

### With SpliceAI from gnomAD records

The `erepo-gnomad-spliceai` benchmark runs the same truth set and inputs with `--spliceai-from-gnomad`, which reads the SpliceAI delta score that gnomAD v4.1 publishes per site (`spliceai_ds_max`) from the gnomAD records the run already fetches. Nothing else changes, and no extra download is needed. Rerun it with `scripts/reproduce_benchmark.py run --benchmark erepo-gnomad-spliceai --references-dir <dir> --out-dir <dir>`, which compares the result with `validation/expected_erepo_gnomad_spliceai.json`.

Only variants that have a gnomAD record get a score. A rare pathogenic splice variant that gnomAD never observed gets none, so this source covers less than the genome-wide SpliceAI files. In the truth set, 40.1% of expert P/LP canonical splice-site variants have a gnomAD SpliceAI score and 34.1% score above 0.8. The scores come from Illumina's SpliceAI and keep Illumina's terms of use (see [Remote tabix](remote-tabix.md)).

| Metric | Without SpliceAI | With gnomAD SpliceAI | 95% CI | n |
| --- | --- | --- | --- | --- |
| PPV | 0.999 | 0.999 | [0.998, 0.999] | 6,939 |
| PPV counting P/LP calls on expert VUS as unsupported | 0.984 | 0.982 | [0.979, 0.985] | 7,058 |
| Pathogenic sensitivity | 0.544 | 0.552 | [0.544, 0.561] | 12,545 |
| Specificity | 0.996 | 0.997 | [0.995, 0.999] | 2,940 |
| NPV | 0.281 | 0.343 | [0.333, 0.353] | 8,546 |
| Cohen's $\kappa$, 3 tiers | 0.379 | 0.422 | n/a | 22,113 |
| Cohen's $\kappa$, 5 tiers | 0.120 | 0.126 | n/a | 22,113 |

True positives rise from 6,823 to 6,931 and false positives stay at 8. Splice-site sensitivity goes from 0.285 to 0.364 [0.339, 0.390], because splice-region variants outside the canonical positions can now reach PVS1 through a SpliceAI score above 0.8, and 31 expert VUS splice-site variants are called P/LP (14 without SpliceAI). Synonymous benign recall goes from 0.388 to 0.568, because BP7 needs a SpliceAI score showing no splice impact and now has one. The other strata do not change. Expert VUS called P/LP go from 102 to 119.

---

## Stage 3 Full-Genome Validation Benchmark

The Stage 3 benchmark runs the end-to-end VarTriage pipeline over a frozen genome-wide ClinVar truth set ($n = 18,166$ variants on GRCh38, covering 11,896 SNVs and 6,270 Indels on chr1-7, chr9-22, chrX and chrM; the truth set contains no chr8 or chrY variants). The truth set is rebuilt from the ClinVar release of 2026-09-28 and committed under `validation/truth_set/`. The run uses GENCODE v46 transcript annotation, the GRCh38 primary assembly FASTA, genome-wide REVEL v1.3 scores, gnomAD v4.1.1 composite remote frequency resolution (`gnomad-v4-grch38`, exomes with a genomes fallback) and the gene knowledge files in `validation/knowledge/` (a seed set of 22 genes for ClinGen validity, HPO and OMIM (15 for actionability), plus gnomAD v4.0 constraint metrics for all genes). Every input is pinned by SHA-256 in `validation/benchmark_lock.json`, and [Reproducing the benchmarks](reproducing-benchmarks.md) gives the commands that rerun it and check the counts against `validation/expected_stage3.json`.

All metrics are computed with two-sided 95% Wilson score confidence intervals:

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| Positive Predictive Value (PPV) | **0.999** | [0.998, 0.999] | 6,831 |
| Specificity | **0.996** | [0.993, 0.998] | 2,248 |
| Pathogenic Sensitivity | **0.544** | [0.535, 0.553] | 12,545 |
| Negative Predictive Value (NPV) | **0.281** | [0.272, 0.291] | 7,962 |
| Cohen's $\kappa$ (unweighted, 5-tier) | **0.054** | n/a* | 18,166 |

*\* $\kappa$ is an inter-rater agreement coefficient rather than a binomial proportion; Wilson score confidence intervals do not apply.*

PPV and specificity are computed over resolved calls only: the 9,067 VUS calls (5,694 on pathogenic truth, 3,373 on benign truth) are in neither denominator. Read them together with the sensitivity of 0.544 and a benign recall of 39.9% (2,240 of 5,621 benign truth variants called Benign or Likely Benign). The counts are the same as the binary counts of the eRepo benchmark above, whose pathogenic and benign variants are this truth set. That benchmark gave the same counts from an empty gnomAD cache, which `scripts/reproduce_benchmark.py` starts with by default, and from a complete cache reused across runs. The gnomAD exomes release has no chrM file, so the 127 mitochondrial truth variants carry no population frequency in this run.

### Confusion Matrix & Classification Breakdown

| VarTriage \ Truth | Pathogenic | Benign | Total Calls |
| --- | --- | --- | --- |
| **Pathogenic** | 9 | 0 | 9 |
| **Likely Pathogenic** | 6,814 | 8 | 6,822 |
| **VUS (Held)** | 5,694 | 3,373 | 9,067 |
| **Likely Benign** | 28 | 867 | 895 |
| **Benign** | 0 | 1,373 | 1,373 |
| **Total Truth** | 12,545 | 5,621 | 18,166 |

### Metric Derivations & VUS Handling

For a triage pre-filter, variants fall into three operational categories: **actionable pathogenic** (Pathogenic / Likely Pathogenic), **indeterminate / held** (VUS), and **benign** (Benign / Likely Benign). The benchmark harness reports metrics based on explicit definitions of true and false calls:

- **Positive Predictive Value (PPV = 0.999, $n = 6,831$)**:
  $$\text{PPV} = \frac{\text{TP}}{\text{TP} + \text{FP}} = \frac{9 + 6,814}{(9 + 6,814) + (0 + 8)} = \frac{6,823}{6,831} = 0.9988$$
  Of all variants classified as Pathogenic or Likely Pathogenic, 99.88% are expert-curated pathogenic variants (8 false positives).

- **Specificity (0.996, $n = 2,248$)**:
  $$\text{Specificity} = \frac{\text{TN}}{\text{TN} + \text{FP}} = \frac{867 + 1,373}{(867 + 1,373) + 8} = \frac{2,240}{2,248} = 0.9964$$
  Evaluated across all definitive benign classifications ($B / LB$) plus false-positive pathogenic classifications ($FP = 8$).

- **Pathogenic Sensitivity (0.544, $n = 12,545$)**:
  $$\text{Sensitivity} = \frac{\text{TP}}{\text{Total Positive Truth}} = \frac{6,823}{12,545} = 0.5439$$
  Here, non-detected pathogenic variants ($FN = 5,722$) consist of $5,694$ variants held at VUS and $28$ variants classified as Likely Benign.

- **Negative Predictive Value (Harness $\text{NPV} = 0.281, n = 7,962$ vs. Resolved Benign $\text{PV} = 0.988, n = 2,268$)**:
  In the automated benchmark runner, negative predictive value is defined conservatively as:
  $$\text{NPV}_{\text{harness}} = \frac{\text{TN}}{\text{TN} + \text{FN}} = \frac{2,240}{2,240 + 5,722} = \frac{2,240}{7,962} = 0.2813$$
  Because the automated test harness includes all uncalled pathogenic variants held at VUS ($5,694$) in the false-negative pool ($FN = 5,722$), the harness NPV ($28.1\%$) reflects sensitivity holding rather than misclassification.

  When evaluated on **resolved benign calls** (Benign and Likely Benign, $n = 2,268$ total calls):
  $$\text{Benign Predictive Value} = \frac{\text{TN}}{\text{TN} + \text{Directional FN}} = \frac{2,240}{2,240 + 28} = \frac{2,240}{2,268} = 0.9877 \; (98.8\%)$$
  Only $28$ pathogenic truth variants ($0.22\%$ of positive truth) received a Likely Benign classification (zero received Benign), while $2,240$ were concordant benign.

### Clinical Takeaways

1. **Low false discovery rate (0.12%)**: Across 6,831 total pathogenic calls (Pathogenic and Likely Pathogenic), 8 were expert-curated Benign or Likely Benign in this truth set ($\text{PPV} = 99.88\%$, so the false discovery rate is $1 - \text{PPV} = 0.12\%$). This is agreement with ClinVar assertions, not a clinical error rate. The false-positive rate among resolved benign calls is $8 / 2{,}248 = 0.36\%$ (specificity 99.6%, below).
2. **High Specificity (99.6%)**: Of the resolved benign calls, 2,240 out of 2,248 were concordant ($\text{Specificity} = 99.64\%$), reflecting the population frequency ceilings (BA1/BS1) and the calibrated computational benign rules.
3. **Computational Triage Ceiling (54.4% Overall Sensitivity)**: Consistent with the ClinGen SVI Bayesian point framework, unobserved missense variants lacking case-level segregation (PS2/PS4), experimental functional assays (PS3), or established protein recurrence (PS1/PM5) earn a maximum of $+5$ points (PP3 Moderate/Strong $+2$ to $+4$ plus PM2 Supporting $+1$). Because $+5$ points remains below the $+6$ points required for Likely Pathogenic, holding unverified missense at VUS follows from the point arithmetic. It is not a clinical validation. Over 99.5% of truth-positive non-calls (5,694 of 5,722) were held at VUS rather than misclassified as benign.
4. **Understanding Cohen's $\kappa$ = 0.054 in Genome-Wide Truth Sets**: Unweighted Cohen's $\kappa$ measures chance-corrected categorical agreement across all 5 discrete ACMG tiers. In the Stage 3 cohort ($n = 18,166$), the truth set is composed exclusively of definitive ClinVar assertions (Pathogenic and Benign), with zero truth variants labeled VUS. Because VarTriage operates as a research-use computational pre-filter that intentionally holds unverified missense and non-coding variants at VUS ($9,067$ total VUS calls: $5,694$ on positive truth, $3,373$ on negative truth), unweighted $\kappa$ penalizes every single VUS hold as a complete disagreement. Compared to the eRepo benchmark ($\kappa = 0.120$ on five tiers, 0.379 on three, where expert VUS are part of the truth set), the full-genome truth set spans a broader spectrum of uncurated and non-coding variants, naturally expanding the VUS holding pool. As shown by the $99.9\%$ PPV and $99.6\%$ Specificity, directional misclassifications remain near zero ($0.12\%$ FP and $0.22\%$ directional FN).

---

## Runtime and Memory

Measured on an Apple M3 Pro (12 cores, 36 GB RAM, macOS) with the code that slims the GTF frames (commit `33abe98`, on top of 1.7.0 and the tabix-indexed REVEL reader), except the two runs from an empty remote cache, which are network-bound and were measured on 1.7.0 (commit `24d8f9d`). Every run used the GENCODE v46 GTF and the GRCh38 FASTA from disk, with the GTF cache already built unless noted. Times are wall-clock seconds and memory is peak resident set size, both from `/usr/bin/time -l`. Each remote run started from its own empty or warm cache. Every rerun matched the earlier output of the same run record for record, and the eRepo metrics matched exactly.

The exome input is GIAB HG002 v4.2.1 (GRCh38) restricted to GENCODE v46 CDS plus 10 bp on each side: 26,895 variants. The slice is chr21 and chr22 of that exome: 930 variants.

| Input | Frequency source | REVEL table | Wall time | Peak memory |
| --- | --- | --- | --- | --- |
| Exome, 26,895 variants | None | Tabix-indexed | 21 s | 1.4 GB |
| Exome, 26,895 variants | None | Tabix-indexed, first run (builds the GTF cache) | 56 s | 6.6 GB |
| Exome, 26,895 variants | None | Plain TSV | 47 s | 10.6 GB |
| Exome, 26,895 variants | None | None | 12 s | 1.6 GB |
| Slice, 930 variants | None | Tabix-indexed | 8 s | 1.1 GB |
| Slice, 930 variants | None | Plain TSV | 42 s | 8.8 GB |
| Slice, 930 variants | Remote gnomAD, warm cache | Tabix-indexed | 8 s | 1.1 GB |
| Slice, 930 variants | Remote gnomAD, warm cache | Plain TSV | 43 s | 9.4 GB |
| Slice, 930 variants | Remote gnomAD, empty cache (1.7.0) | Plain TSV | 1,125 s | 9.9 GB |
| eRepo benchmark, 22,113 variants | Local gnomAD v4.1 exomes file | Tabix-indexed | 60 s | 1.7 GB |
| eRepo benchmark, 22,113 variants | Local gnomAD v4.1 exomes file | Plain TSV | 95 s | 10.1 GB |
| eRepo benchmark, 22,113 variants | Remote gnomAD, empty cache (1.7.0) | Plain TSV | 2,234 s | 10.6 GB |

- **Memory on an 8 GB machine.** With the tabix-indexed REVEL table, every run above peaks under 2 GB once the GTF cache exists. The first run on a new GTF parses it and writes the cache, which peaks at 6.6 GB and takes about 35 seconds more; later runs read the cache. The plain REVEL TSV loads all 77 million scores into memory, which adds about 35 seconds and 8 to 9 GB, so it needs a 16 GB machine. See the README's score file formats for how to build the indexed copy.
- **What these runs do not cover.** None of them used a local CADD or SpliceAI file, or ClinVar. Those inputs load whole into memory and add to the peak in proportion to their size; their cost has not been measured here. No whole-genome input was run. See the [memory model](architecture.md#memory-model) for which inputs are read per batch and which are held in memory.
- **Start-up.** With the plain TSV, loading the REVEL table dominates start-up, which is why the slice and the exome take about the same time. With the indexed table, start-up is a few seconds and run time follows the number of variants.
- **Remote gnomAD.** A run from an empty cache is bound by the network, not the CPU: the slice used 129 seconds of CPU time in 1,125 seconds of wall time, about 1.2 seconds per variant on this connection. Cached results make a repeat run about as fast as a run without frequencies. Remote gnomAD suits gene panels and repeat runs. For an exome or genome, a first run from an empty cache takes hours, so use a local gnomAD copy. A local copy is also the choice when the queried regions must stay private, since the remote host sees which regions each run reads.
- **Local gnomAD.** The local row used a file holding only the gnomAD v4.1 exome records at the eRepo positions, read through `--gnomad`. That backend reads the global allele frequency only. Against the published eRepo figures, the pathogenic-side counts were identical (TP 6,823, FP 8, FN 5,722), while 860 expert-benign variants moved from B/LB to VUS for want of the genomes records and per-population frequencies. A local copy meant for real runs should carry both.

## Historical Benchmarks (Superseded Runs)

### v1.5.0 Full-Genome and eRepo Runs (before canonical splice-site PVS1)

Same truth sets and pinned inputs as the current runs above. In v1.5.0 every splice-site variant needed a SpliceAI score above 0.8 for PVS1, and these runs have no SpliceAI source, so no splice-site variant reached P/LP. PVS1 for canonical splice-site variants, rated by exon skipping, gives the current figures. The Stage 3 counts and the eRepo binary counts were identical, and two eRepo runs from an empty gnomAD cache gave identical results.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP call) | 0.999 | [0.998, 1.000] | 6,488 |
| PPV counting P/LP calls on expert VUS as unsupported (eRepo) | 0.985 | [0.981, 0.987] | 6,583 |
| Specificity | 0.997 | [0.994, 0.999] | 2,246 |
| Pathogenic sensitivity | 0.517 | [0.508, 0.525] | 12,545 |
| Splice-site sensitivity (eRepo) | 0.000 | [0.000, 0.003] | 1,361 |
| NPV | 0.270 | [0.260, 0.279] | 8,303 |

Counts: 6,482 true positives, 6 false positives, 2,240 true negatives. Of the 3,947 eRepo expert VUS, 95 were called P/LP. Cohen's $\kappa$ was 0.054 on Stage 3, and 0.117 (five tiers) and 0.363 (three tiers) on eRepo.

### v1.4.0 Full-Genome Run (before the minus-strand codon fix)

This run used the same truth set, references and gene knowledge files as the v1.5.0 run above, but read gnomAD frequencies through a shared cache in `~/.vartriage`. That cache held empty entries written by older releases that queried exomes only, and the genomes fallback was skipped for those variants. With that cache, 1,175 truth variants that have a genomes frequency got none, so the benign side of this run is understated. Re-running the v1.4.0 tag against the same cache reproduces these counts exactly. On that cache, bisecting the commits between v1.4.0 and v1.4.4 puts the change in true and false positives on the fix for minus-strand codon resolution: it added 315 true positives and removed 2 false positives. The pathogenic counts of v1.4.4 are the same with the shared cache and with an empty one.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP call) | 0.999 | [0.997, 0.999] | 6,175 |
| Specificity | 0.994 | [0.988, 0.997] | 1,364 |
| Pathogenic sensitivity | 0.492 | [0.483, 0.500] | 12,545 |
| NPV | 0.175 | [0.167, 0.184] | 7,734 |

The counts were TP 6,167, FP 8, TN 1,356 and FN 6,378, with 6,321 VUS calls on pathogenic truth and 4,257 on benign truth.

### v1.2.0 eRepo Run (recorded, not reproducible)

These figures were the eRepo headline before v1.5.0. They come from one-off scripts that are not in this repository, run against a different cohort (15,334 three-star-and-above SNVs: 6,476 expert P/LP, 5,233 expert B/LB and 3,625 expert VUS) and a different data stack (gnomAD GraphQL API frequencies, Ensembl VEP consequences, REVEL matched for 52.8% of variants, SpliceAI for 2,097 variants). The per-variant output was not archived, so they cannot be checked. They also predate the minus-strand codon fix in v1.4.1. They are kept for history only and are not comparable with the v1.5.0 eRepo figures above.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP calls, expert VUS counted as false positives) | 0.916 | [0.906, 0.925] | 3,344 |
| Pathogenic sensitivity | 0.473 | [0.461, 0.485] | 6,476 |
| Nonsense sensitivity | 0.815 | [0.798, 0.831] | 2,134 |
| Splice-site sensitivity | 0.775 | [0.746, 0.800] | 918 |
| Missense sensitivity | 0.185 | [0.172, 0.198] | 3,319 |
| Cohen's $\kappa$ (unweighted, 5-tier) | 0.135 | [0.126, 0.144] | 15,334 |

Of the 280 false positives in that run, 258 were expert VUS and 22 expert B/LB.

### Historical Run 1: v1.0.0 Full-Genome Release Run (PM2 Moderate Era)

The v1.0.0 release figures come from a single full-genome run over an expert-curated truth set of 18,166 pinned-ClinVar variants (GRCh38), using genome-wide REVEL, gnomAD exomes v4.1.1 frequencies (remote tabix, pinned cache), and GENCODE v46. This run predated the PM2 Supporting reconciliation and the PVS1 LoF mechanism gate.

| Metric | Value | 95% CI | n |
| --- | --- | --- | --- |
| PPV (P/LP call) | 0.999 | [0.997, 0.999] | 8,062 |
| Pathogenic sensitivity | 0.642 | [0.633, 0.650] | 12,545 |
| Specificity | 0.990 | [0.982, 0.994] | 1,187 |
| NPV | 0.207 | [0.197, 0.218] | 5,670 |

### Historical Run 2: v0.17.5 eRepo Run (Pre-Point-Engine)

The earlier eRepo figures below predate both the ClinGen SVI Bayesian point engine (the combining path since v0.18.3) and the v1.0.0 full-genome benchmark. They are retained for history and do not describe the current release. The v0.17.5 eRepo cohort (21,506 classified variants) is a different variant set from both the v1.2.0 cohort (15,334) and the v1.5.0 eRepo truth set (22,113), so their sensitivities are not like-for-like.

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

By default the script passes no reference FASTA, so consequences use the positional heuristic. Add `--reference-fasta /path/to/GRCh38.fa` (indexed with `samtools faidx`) to resolve codons from the sequence. Each run writes `results/reference_fasta_<timestamp>.txt` recording which of the two was used, so a result file can be interpreted later. Runs of this script before the option existed passed no FASTA. The Stage 3 benchmark passes the pinned GRCh38 FASTA.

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

### validation_metrics_<timestamp>.json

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
# Edit the script to point at full gnomAD and CADD/REVEL score files first.
# Warning: requires ~500 GB disk space and several hours.
./scripts/validate_giab.sh --output-dir full_validation --region chr1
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

## Missense predictor choice

Missense sensitivity in the eRepo benchmark (0.062 in v1.5.0) is mostly a property of the point system, not of REVEL.

- **Arithmetic ceiling.** PP3 tops out at Strong (+4) and PM2 is held at Supporting (+1), so computational evidence plus rarity reaches +5, which is a VUS. Likely Pathogenic needs +6. A missense variant clears that only with another independent criterion (PM1, PM5, PS1, or case-level evidence). A more accurate predictor changes which variants earn PP3, but cannot lift them over the line on its own.
- **AlphaMissense and ESM1b (not integrated in this release).** Both were calibrated for PP3/BP4 in Bergquist et al. 2025 (Genet Med, doi:10.1016/j.gim.2025.101402), where all three tools evaluated reached Strong pathogenic evidence. Integration is deferred because (1) this release has not verified the license terms or file size of the genome-wide score files, which must be checked before bundling or downloading them, (2) the calibrated cutoffs from that paper are not yet in `classification/acmg.py`, and (3) a switch must show a measured before/after delta on the eRepo benchmark first. Until then PP3/BP4 use REVEL (Pejaver et al. 2022 thresholds), with CADD as the fallback.
- **Single-tool rule.** ClinGen guidance asks for one predefined tool per classification, so a swap replaces REVEL rather than adding a second vote.

### Missense regression check on GIAB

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

## Benign criteria

- BP1 (missense in a gene where truncating variants are the established mechanism and missense variants have not been proven pathogenic) and BP3 (in-frame indels in repetitive sequence) are implemented as benign evidence tags (-1 point each) under the SVI framework. BP1 fires only when a ClinVar protein index is supplied through the Python API (the CLI has no flag for it), and BP3 needs a repeat flag in the VCF INFO field.
- BA1 (stand-alone benign frequency), BS1 (frequency greater than expected) and BS2 (observed in healthy controls) need gnomAD frequencies.
- BP6 (reputable source reports benign without criteria) and BS3 (functional assay demonstrating no deleterious effect) require orthogonal curation and are not inferred computationally.

## Provenance

Each run of `scripts/reproduce_benchmark.py` writes a `manifest.json` next to its `metrics.json`. It records the vartriage version from the installed package and from `pyproject.toml`, the git commit and whether the tree had uncommitted or untracked changes, the Python and package versions, the SHA-256 of every input, the lock file hash, the gnomAD cache used and whether it started empty, the command line and the run time.

## Historical eRepo runs before the point engine (v0.17.x)

These figures predate the ClinGen SVI point engine (the combining path since v0.18.3), PM2 at Supporting and the PVS1 loss-of-function gate. The cohort was 21,928 expert-panel variants (12,274 P/LP, 5,531 B/LB and 3,703 VUS). They are kept for history and do not describe the current release.

| Metric | v0.17.3 (no SpliceAI) | v0.17.5 (SpliceAI SQLite) |
| ------ | --------------------- | ------------------------- |
| Classified variants | 21,614 | 21,506 |
| Pathogenic sensitivity | 65.6% | 70.5% |
| Splice-site sensitivity | 9.8% | 55.9% |
| Benign sensitivity | 6.0% | 6.0% |
| Positive predictive value (PPV) | 99.2% | 99.2% |

| Consequence (v0.17.5) | Sensitivity |
| ----------- | ----------- |
| Missense | 46.9% |
| Frameshift | 99.7% |
| Splice_Site | 55.9% |
| Synonymous | 0.0% |
