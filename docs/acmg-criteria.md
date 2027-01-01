# ACMG/AMP Variant Classification

How vartriage evaluates ACMG/AMP 2015 evidence criteria and combines them into a five-tier classification. This document covers every criterion the classifier implements, the data sources each one requires, ClinGen-calibrated thresholds, combining rules, and how to enable PS1/PM5 via the ClinVar protein index.

## Overview

The `ACMGClassifier` evaluates each scored variant against 15 evidence criteria (8 pathogenic: PVS1, PS1, PM1, PM2, PM4, PM5, PP3, PP5; 7 benign: BA1, BS1, BS2, BP1, BP3, BP4, BP7) and combines them through the ClinGen SVI point system to produce a final classification: Pathogenic, Likely Pathogenic, VUS, Likely Benign, or Benign. PVS1, PP3, PP5, and BP4 fire at multiple strength levels (PVS1 very-strong or strong; PP3 supporting, moderate or strong; BP4 supporting or moderate; PP5 supporting or strong) based on ClinGen-calibrated thresholds and, for PVS1, nonsense-mediated-decay geometry and, for PP5, ClinVar review status; these are single criteria with strength modulation, not separate criteria.

When a required data source is unavailable for a criterion, that criterion is skipped and the source is recorded in `missing_data_sources` on the output. This makes the system additive: providing more reference data enables more criteria without changing behavior for the criteria you already have.

## Pathogenic criteria

### PVS1 (Very Strong / Strong)

Null variant in a gene where loss-of-function is a known mechanism of disease.

| Condition | Fires when | Strength |
| --------- | ---------- | -------- |
| Nonsense or Frameshift in a gene with an established LoF disease mechanism | Always | Very Strong (downgraded to Strong on NMD escape) |
| Nonsense or Frameshift in a gene not established as LoF-mechanism | Always | Strong (PVS1_Strong) |
| Canonical splice site (+/-1 or +/-2 intronic base of a coding intron), exon skip that shifts the reading frame and can trigger NMD | Gene has an established LoF disease mechanism | Very Strong |
| Canonical splice site, exon skip that removes more than 10% of the protein | Always | Strong (PVS1_Strong) |
| Canonical splice site, exon skip that removes 10% or less of the protein, or skips the start-codon exon | Always | Moderate (PVS1_Moderate) |
| Other splice-site window variant (the last two exonic bases at an exon edge) | SpliceAI max delta > 0.8 | Very Strong |

PVS1 reaches Very Strong only when loss of function is an **established disease mechanism** for the gene, determined from a curated LoF-mechanism gene set. The bundled set (`vartriage/data/lof_mechanism_genes.tsv`, since v1.2.0) is derived from the ClinGen gene curation list: a gene qualifies when its ClinGen Haploinsufficiency Score is 3 (sufficient evidence for dominant haploinsufficiency) or 30 (gene associated with an autosomal recessive phenotype). Both encode an established LoF mechanism per the ClinGen PVS1 decision tree (Abou Tayoun et al. 2018). A gene not on the set fails closed to Strong.

gnomAD constraint (pLI/LOEUF) is **not** used to grant Very Strong. Those metrics measure intolerance to heterozygous loss of function in the population, which misclassifies recessive and viable-carrier disease genes: BRCA1/2, CFTR, the mismatch-repair genes, and PAH are definitive LoF-disease genes yet score low pLI because carriers survive and appear in gnomAD. Gating on curated mechanism rather than constraint is what lets a nonsense variant in BRCA2 correctly reach Very Strong.

A lab can supply its own `lof_gene_list` to the classifier to override the bundled set, for example a VCEP-curated mechanism list. Genes on the supplied list receive Very Strong; genes off it fail closed to Strong.

ACMG/AMP 2015 lists canonical +/-1 and +/-2 splice variants among null variants, and they need no SpliceAI score. A position counts as canonical when it is one of the first two or last two bases of an intron between consecutive CDS exons of a transcript of the gene, read from the GTF's CDS records. Introns in UTRs are not counted. An insertion or deletion counts only when it changes a base of the site: the anchor base VCF gives before an indel is unchanged, so an insertion after the +2 base or before the -1 base, which leaves the GT or AG in place, does not count.

The strength follows the exon-skipping branch of the ClinGen PVS1 decision tree (Abou Tayoun et al. 2018). The variant is assumed to skip the coding exon that borders the disrupted site, and the exon structure gives the rest:

- The first coding exon, which holds the start codon, rates Moderate.
- A skip that shifts the reading frame (exon length not a multiple of three) rates Very Strong when NMD is possible, which here means more than 50 nt of CDS between the skipped exon and the last exon.
- Any other skip rates Strong when it removes more than 10% of the protein and Moderate otherwise. A skip that keeps the frame removes the exon. A frameshift that cannot trigger NMD, and a skip of the last exon, remove the protein from that exon onward.
- The result is never higher than the loss-of-function mechanism allows, so a gene not established as LoF-mechanism is capped at Strong.

The structure does not show where a frameshift puts the new stop codon, so a frameshift with a window longer than 50 nt can rate Very Strong when the stop in fact lands in the last exon. The tree's check for a critical functional region is not applied. The transcript with the longest CDS among those the variant touches is used, because the index carries no MANE flag. `ACMGClassifier(splice_decision_tree=False)` gives every canonical splice variant the strength of a nonsense variant in the same gene, and `canonical_splice_pvs1=False` restores the SpliceAI-only rule.

For the other splice-site window variants, and for every splice-site variant when no transcript structure is available, PVS1 needs SpliceAI > 0.8. If such a variant lacks SpliceAI data, PVS1 is not assigned and "SpliceAI" is recorded as a missing source.

**Required data:** Functional consequence (from GTF annotation). SpliceAI scores for splice-site variants. The curated LoF-mechanism gene set (bundled by default) for Very Strong determination. Transcript CDS structure (from the GTF annotation already loaded for consequence calling) for the NMD-escape downgrade.

**NMD escape (v0.19.0):** when a transcript CDS index is available, a Very Strong PVS1 for a nonsense or frameshift variant is downgraded to Strong (PVS1_Strong) if the variant escapes nonsense-mediated decay: it falls in the last exon, within the 50 coding bases before the final exon-exon junction, or in a single-exon gene. The 50 nt are counted along the CDS, so the intron before the last exon does not count, and a penultimate exon shorter than 50 nt carries the window into the exon before it. An indel is placed at its first changed base, not the unchanged VCF anchor base. Such a variant may produce a truncated but partially functional protein, so the Very Strong assignment is not warranted. The downgrade only ever lowers strength and never applies to a non-null variant. When no transcript structure is available the strength is unchanged and `transcript_structure` is recorded as a missing source for any Very Strong nonsense or frameshift PVS1.

### PS1 (Strong)

Same amino acid change as an established pathogenic variant, arising from a different nucleotide change.

This criterion applies only to missense variants. It fires when:

1. The variant produces a specific amino acid substitution (e.g., M1775R in BRCA1)
2. ClinVar has a Pathogenic variant at that exact position with that exact substitution
3. The ClinVar variant uses a different codon (different nucleotide change)

The logic: if a different DNA change producing the same protein-level effect is already known to be pathogenic, the query variant is expected to have the same functional impact.

**Required data:**

- Reference FASTA (for codon resolution to determine amino acid change)
- ClinVar protein index TSV (pre-processed list of pathogenic missense variants with protein annotations)

**Does not fire when:** The query variant is the exact same nucleotide change as the ClinVar entry (that would be PP5, not PS1).

### PM2 (Supporting)

Absent from controls (or at extremely low frequency if recessive).

Fires when all population-specific allele frequencies are below 0.0001. Uses gnomAD per-population data when available (AFR, AMR, ASJ, EAS, FIN, NFE, SAS). If any single population exceeds the threshold, PM2 does not fire.

When a variant is confirmed absent from gnomAD (queried and confirmed absent from the database), PM2 fires. Per ACMG/AMP 2015, "absent from controls" satisfies PM2. With gnomAD v4.1.1 covering 730K+ exomes, absence from the database indicates the variant is rare in the general population.

Crucially, unconsulted frequency sources (when `--gnomad` is omitted, annotation is not configured, or an external lookup fails) never trigger PM2. In clinical genomics, the absence of evidence must not be conflated with evidence of rarity. Unconsulted or failed lookups leave the frequency state unconfirmed and record `gnomAD` in `missing_data_sources` rather than failing open to PM2.

PM2 is applied at Supporting strength (one point), following the ClinGen SVI 2020 recommendation. Absence from population databases is weak standalone evidence, so it contributes Supporting rather than Moderate weight. The strength is the committed default in `EVIDENCE_STRENGTH_MAP` and can be overridden per call through the point engine's `strength_overrides` parameter where a gene-specific VCEP specification applies.

Falls back to global allele frequency when per-population data is absent. When all frequency fields are None and the variant was not confirmed absent from a queried database, "gnomAD" is recorded as missing.

**Required data:** gnomAD allele frequencies (local TSV/tabix or API).

### PM1 (Moderate)

Missense variant in a functionally constrained gene region.

Fires for a missense variant when the gene's gnomAD missense constraint marks it as missense-constrained (mis_z > 3.09). This is a gene-level proxy for a critical functional domain, not a domain annotation. When gene constraint data is unavailable, `gnomAD_constraint` is recorded as a missing source.

**Required data:** gnomAD gene constraint (gene knowledge data, enabled by `--hpo-terms`, `--inheritance-mode`, `--flag-actionable`, `--filter-actionable-only` or `--knowledge-dir`).

### PM4 (Moderate)

Protein length changes from an in-frame indel or a stop-loss variant.

Fires for in-frame insertions, in-frame deletions and stop-loss variants outside annotated repeat regions. In-frame indels in repeat regions are evaluated under BP3 instead.

Repeat status comes only from VCF INFO flags (`REPEAT`, `IN_REPEAT`, `REPETITIVE`, `SIMPLE_REPEAT`, `STR`, `RMSK`, set to true or 1). A variant with no such flag is treated as non-repetitive, so a qualifying consequence receives PM4 whether or not the VCF carries repeat annotations at all. Without repeat annotations, PM4 can therefore fire for indels that sit in repeats, and BP3 never fires.

**Required data:** Functional consequence (from GTF annotation). Repeat annotations are optional and only used to exclude annotated repeat regions.

### PM5 (Moderate)

Novel missense change at an amino acid residue where a different pathogenic missense change has been observed.

This criterion applies only to missense variants. It fires when:

1. The variant introduces a missense change at position X
2. ClinVar has a Pathogenic missense variant at position X
3. The ClinVar variant produces a *different* amino acid substitution than the query

The logic: the position is sensitive to missense variation, so novel missense changes there carry elevated risk.

**Required data:** Same as PS1 (reference FASTA + ClinVar protein index).

**Does not fire when:** PS1 already fired for this variant. PS1 is stronger evidence (same change) and subsumes PM5 (different change at same position).

### PP3 (Supporting, Moderate or Strong)

Computational evidence supports a deleterious effect.

Thresholds are calibrated per ClinGen SVI recommendations (Pejaver et al., Am J Hum Genet, 2022). The calibration study validated REVEL thresholds against ClinVar truth sets and established that different score ranges correspond to different evidence strengths.

| Strength | Threshold | Rationale |
| -------- | --------- | --------- |
| Strong | REVEL > 0.932 | Pejaver et al. 2022 calibrated strong pathogenic evidence |
| Moderate | REVEL > 0.773 | Odds of pathogenicity > 4.33 (moderate evidence) |
| Moderate | CADD $\ge$ 28.1 | ClinGen SVI calibrated moderate pathogenic evidence |
| Supporting | REVEL > 0.644 | Odds of pathogenicity > 2.08 (supporting evidence) |
| Supporting | CADD $\ge$ 22.7 | ClinGen SVI calibrated supporting pathogenic evidence |
| Supporting | SpliceAI > 0.5 on splice-adjacent variant | Moderate splice disruption predicted |

Only the highest applicable strength fires. When REVEL > 0.932 PP3 fires at strong strength, when REVEL > 0.773 or CADD $\ge$ 28.1 at moderate strength (never more than one PP3 level). CADD thresholds are evaluated only when no REVEL score is available for the variant; a REVEL score at or below 0.644 does not fall through to CADD.

SpliceAI-based PP3 applies only to variants with SPLICE_SITE or MISSENSE consequence near splice junctions.

**Required data:** REVEL, CADD, and/or SpliceAI scores. When none is available, missing sources are recorded.

**Previous behavior (v0.13.0):** PP3 fired at supporting level only, with REVEL > 0.7. The ClinGen-calibrated thresholds in v0.14.0 lower the supporting threshold to 0.644 and add a moderate tier at 0.773; the strong tier (REVEL > 0.932) was added in v0.18.3.

### PP5 (Supporting or Strong)

Reputable source (ClinVar) reports the variant as Pathogenic.

Fires when the variant has a ClinVar Pathogenic assertion and no conflicting Benign or Likely Benign assertion exists in ClinVar for the same variant.

**Strength modulation by review status:** when the local ClinVar reference has a `review_status` column (see [ClinVar](reference-files.md#clinvar)), PP5 strength tracks the assertion's review level:

| Review status | PP5 strength |
| ------------- | ------------ |
| Practice guideline | Strong (PP5_Strong) |
| Reviewed by expert panel | Strong (PP5_Strong) |
| Criteria provided, multiple submitters, no conflicts | Supporting |
| Criteria provided, single submitter | Supporting |
| No assertion criteria provided | Does not fire |
| Conflicting interpretations | Does not fire |

When the reference has no `review_status` column, or a record's value is empty or unrecognized, a Pathogenic assertion fires PP5 at Supporting. API mode does not pass ClinVar review status to the classifier, so PP5 fires at Supporting there.

**Required data:** ClinVar annotations; the extended format with a review-status column for strength modulation.

## Benign criteria

### BA1 (Standalone)

Allele frequency is above 5% in any gnomAD population.

This is standalone evidence: BA1 alone classifies a variant as Benign without needing any other criteria. It represents a hard frequency ceiling above which pathogenicity is implausible for Mendelian disease. BA1 overrides unconditionally: when BA1 fires, the classification is Benign regardless of any co-occurring pathogenic evidence (PVS1, PM2, etc.). BA1 short-circuits to Benign before the point total is evaluated.

Uses population-specific frequencies. If the highest population-specific AF (AFR, AMR, ASJ, EAS, FIN, NFE, SAS) exceeds 5%, BA1 fires. The global AF is used only when no population-specific value exists.

**Required data:** gnomAD allele frequencies.

### BS1 (Strong)

Allele frequency is above 1% in any population.

Only evaluated when BA1 did not fire (BA1 already covers frequencies above 5%). BS1 catches variants that are too common for rare disease but below the standalone threshold.

**Required data:** gnomAD allele frequencies.

### BS2 (Strong)

Observed in a healthy control at a frequency inconsistent with a fully penetrant dominant disorder.

Implemented in v0.19.0. Fires when all of the following hold:

1. The gnomAD homozygote count for the variant is greater than zero.
2. The gene is associated with a dominant (AD) disorder in the gene-disease knowledge base.

A homozygous observation of an allegedly dominant-pathogenic variant in a healthy-control database argues strongly against pathogenicity. BS2 does not fire for recessive disorders, where homozygous carriers are expected. It is applicable only when a dominant association is known: for a gene with no dominant association the criterion is not applicable and nothing is recorded. When the gene is dominant but the homozygote count is unavailable, `gnomAD_homozygotes` is recorded as a missing source.

**Required data:** gnomAD homozygote counts (nhomalt / AC_Hom, from the gnomAD VCF or an extended frequency source) and gene-disease inheritance mode.

### BP1 (Supporting)

Missense variant in a gene for which primarily truncating variants are known to cause disease.

ACMG/AMP 2015 BP1 provides supporting benign evidence (-1 point) for missense changes in genes where loss-of-function (truncating) alterations are the established mechanism of disease, and missense variants are not known to be pathogenic.

Fires when:

1. Consequence is Missense.
2. The gene has an established loss-of-function disease mechanism (present in the ClinGen-curated `lof_gene_list`). Without a gene list, `lof_mechanism_genes` is recorded as a missing source.
3. Missense variants in this gene are not an established pathogenic mechanism:
   - ClinVar protein index contains no pathogenic missense variants for this gene.
   - The query variant itself is not reported Pathogenic/Likely Pathogenic in ClinVar.
   - The gene is not missense-constrained (gnomAD $mis\_z \le 0.0$).
4. PM1, PS1, PM5 and PP3 (at any strength) did not fire for the variant.

BP1 needs a loaded ClinVar protein index. Without one it is not assigned and `ClinVar_protein_index` is recorded as a missing source.

**Required data:** ClinGen LoF-mechanism gene set (bundled) and a ClinVar protein index. gnomAD gene constraint is optional: it suppresses BP1 only when it is present and marks the gene as missense-constrained (`mis_z` > 0). When constraint data is absent, BP1 can still fire and no missing source is recorded.

### BP3 (Supporting)

In-frame deletions/insertions in a repetitive region without a known function.

ACMG/AMP 2015 BP3 provides supporting benign evidence (-1 point) for in-frame insertions and deletions that occur in repetitive sequence regions (such as short tandem repeats or homopolymers) where length variation is tolerated and does not disrupt an established functional domain.

When BP3 fires, pathogenic length-change evidence (PM4) is suppressed so the variant does not simultaneously claim pathogenic and benign length-variation evidence.

Fires when:

1. Consequence is In_Frame_Insertion or In_Frame_Deletion.
2. Variant is annotated as falling in a repetitive sequence region (`REPEAT`, `IN_REPEAT`, `REPETITIVE`, `SIMPLE_REPEAT`, `STR`, `RMSK` in VCF INFO, set to true or 1).
3. Variant does not overlap a missense-constrained domain (PM1) and has no computational pathogenic prediction (PP3).

**Required data:** In-frame indel consequence and VCF repeat annotations. BP3 is assigned only when a repeat flag is present; missing annotations are not recorded as a missing source.

### BP4 (Supporting / Moderate)

Computational evidence supports no impact on gene or gene product.

ClinGen-calibrated thresholds (Pejaver et al., 2022):

| Strength | Condition | Rationale |
| -------- | --------- | --------- |
| Moderate | Missense + REVEL < 0.183 | Odds of pathogenicity < 0.23 (moderate benign) |
| Supporting | Missense + REVEL < 0.290 | Odds of pathogenicity < 0.48 (supporting benign) |
| Supporting | CADD Phred < 10.0 | ClinGen SVI calibrated supporting benign evidence (missense: only when no REVEL score is available; other consequences except nonsense, frameshift, stop-loss and in-frame indels: CADD alone) |

Only the strongest applicable level fires. Does not apply to nonsense, frameshift, stop-loss or in-frame insertion/deletion variants (low computational scores on a null or protein-length-changing variant are not meaningful benign evidence; in-frame indels and stop-loss variants are evaluated under PM4 or BP3 instead).

**Required data:** REVEL scores or CADD scores.

**Previous behavior (v0.13.0):** BP4 fired at supporting level only, with REVEL < 0.15. The ClinGen-calibrated thresholds raise the supporting boundary to 0.290 and add a moderate tier at 0.183.

### BP7 (Supporting)

Synonymous variant with no predicted splice impact.

Fires when:

1. Consequence is SYNONYMOUS
2. SpliceAI max delta < 0.1

The logic: a synonymous change that doesn't affect splicing has no plausible mechanism of pathogenicity.

**Required data:** SpliceAI scores. When unavailable, BP7 is not assigned.

## Combining rules

Evidence tags combine into a final classification through the ClinGen SVI point system (Tavtigian et al. 2018, 2020). Each criterion contributes a signed point value by strength; the classifier sums them and maps the total through the Tavtigian threshold ladder.

### Point values

| Strength | Pathogenic | Benign |
| -------- | ---------- | ------ |
| Supporting | +1 | -1 |
| Moderate | +2 | -2 |
| Strong | +4 | -4 |
| Very Strong | +8 | -8 |

### Threshold ladder

| Summed points | Classification |
| ------------- | -------------- |
| >= 10 | Pathogenic |
| 6 to 9 | Likely Pathogenic |
| 0 to 5 | VUS |
| -6 to -1 | Likely Benign |
| <= -7 | Benign |

BA1 is a standalone benign override: when it fires the classification is Benign regardless of any co-occurring pathogenic evidence.

Worked examples:

- PVS1 (8) + PM2 (1) = 9 -> Likely Pathogenic
- PVS1 (8) alone = 8 -> Likely Pathogenic
- PM2 (1) + PP3_Strong (4) = 5 -> VUS (absence plus a strong computational score does not reach Likely Pathogenic on its own)
- PS1 (4) + PM1 (2) = 6 -> Likely Pathogenic (a Strong plus a Moderate criterion reaches the band)
- BS1 (-4) + BP4 (-1) = -5 -> Likely Benign; BS1 (-4) + BP4_Moderate (-2) = -6 -> Likely Benign
- BP7 (-1) alone = -1 -> Likely Benign

### Conflicting evidence

Opposing evidence resolves by arithmetic: a variant carrying both pathogenic and benign criteria takes its signed total through the threshold ladder rather than being forced to VUS whenever both signs are present. `has_conflicting_evidence` remains as a reporting-only annotation. BA1 is the one exception, overriding all pathogenic evidence.

### VUS (default)

Any evidence total from 0 to 5 results in VUS. This includes:

- Single supporting pathogenic evidence (PM2 alone, +1)
- Net-zero evidence (for example PM2 +1 and BP7 -1)
- No evidence at all (when all data sources are missing)

A single supporting benign criterion (for example BP7 alone, -1) already reaches Likely Benign.

## Enabling PS1/PM5

PS1 and PM5 require two things: a reference FASTA (for codon resolution) and a ClinVar protein index file.

### Step 1: Reference FASTA

Provide an indexed reference genome FASTA. This enables codon-level consequence calling, which determines the exact amino acid change for each variant.

```bash
# Download GRCh38 reference (if you don't have one)
wget https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
samtools faidx Homo_sapiens.GRCh38.dna.primary_assembly.fa
```

### Step 2: ClinVar protein index

The protein index is a TSV of ClinVar pathogenic missense variants annotated with their amino acid changes. It's keyed by (gene, amino acid position) for fast lookup.

**Generate the index:**

```bash
python scripts/prepare_clinvar_protein_index.py \
  --clinvar-vcf clinvar_20240101.vcf.gz \
  --reference-fasta GRCh38.fa \
  --gene-annotation gencode.v44.gtf \
  --output clinvar_protein_index.tsv
```

The script filters ClinVar for Pathogenic/Likely Pathogenic missense variants, resolves their amino acid changes using the reference FASTA, and writes the index.

**TSV format:**

<!-- markdownlint-disable MD010 -->
```text
gene	position	ref_aa	alt_aa	chrom	pos	ref	alt	significance
BRCA1	1775	M	R	chr17	43091429	T	G	Pathogenic
TP53	175	R	H	chr17	7675088	G	A	Pathogenic
```
<!-- markdownlint-enable MD010 -->

### Step 3: Run with both

```bash
vartriage \
  --vcf patient.vcf.gz \
  --output report.json \
  --reference-fasta GRCh38.fa \
  --clinvar-protein-index clinvar_protein_index.tsv \
  --gene-annotation gencode.v46.gtf \
  --gnomad gnomad.v4.sites.tsv \
  --clinvar clinvar.tsv \
  --revel-scores revel.tsv
```

`--clinvar-protein-index` needs `--gene-annotation`, because the criteria read the gene from the consequence annotation. A file that cannot be read stops the run with an error, rather than running without PS1, PM5 and BP1. In the Python API the same setting is `AnnotationConfig(clinvar_protein_index_path=...)`.

### Python API

```python
from pathlib import Path
from vartriage import ACMGClassifier
from vartriage.annotation.clinvar_protein_index import ClinVarProteinIndex

# Load the protein index
protein_index = ClinVarProteinIndex()
protein_index.load(Path("clinvar_protein_index.tsv"))

# Create classifier with PS1/PM5 enabled
classifier = ACMGClassifier(protein_index=protein_index)

# Classify variants (from your pipeline's scored variant stream)
for classified in classifier.classify(scored_variants):
    print(
        f"{classified.scored.annotated.variant}: "
        f"{classified.classification.value} "
        f"[{', '.join(t.value for t in classified.evidence_tags)}]"
    )
```

### Without the protein index

When no protein index is provided, PS1, PM5 and BP1 are omitted. The classifier records "ClinVar_protein_index" in `missing_data_sources` for any missense variant that could have been evaluated. The cohort subcommand takes no protein index, so cohort runs do not assign these criteria.

## gnomAD API for population frequencies

In API mode or when local gnomAD files are unavailable, the gnomAD GraphQL client provides per-population allele frequencies directly from gnomAD v4.

```bash
# API mode: gnomAD frequencies via GraphQL
vartriage --vcf panel.vcf --output results.json --mode api
```

The client queries `gnomad.broadinstitute.org/api` with a GraphQL variant lookup. It returns frequencies for all 7 ancestry groups (AFR, AMR, ASJ, EAS, FIN, NFE, SAS) plus global AF. Responses are cached in the local SQLite database at `~/.vartriage/api_cache.db`.

See [API Mode Guide](api-mode.md) for full configuration.

## Migration from v0.13.0

### Threshold changes

| Criterion | v0.13.0 | v0.14.0 |
| --------- | ------- | ------- |
| PP3 (Supporting) | REVEL > 0.7 | REVEL > 0.644 |
| PP3 (Moderate) | not available | REVEL > 0.773 |
| BP4 (Supporting) | REVEL < 0.15 | REVEL < 0.290 |
| BP4 (Moderate) | not available | REVEL < 0.183 |

### Impact on existing analyses

Variants with REVEL between 0.644 and 0.7 now receive PP3 (previously they did not). This means some VUS variants may shift to Likely Pathogenic if they already had other moderate or strong pathogenic evidence.

Variants with REVEL between 0.15 and 0.290 now receive BP4 (previously they did not). Some VUS variants may shift to Likely Benign if they also carry strong benign evidence (BS1).

To see the impact: re-run your existing analyses with v0.14.0 and diff the classification column.

### New criteria (additive)

PS1 and PM5 only fire when a protein index is provided (`--clinvar-protein-index`). Without it they are omitted and `ClinVar_protein_index` is recorded as a missing source; the rest of classification is unaffected.

## Evidence strength map

Complete mapping of tags to strength tiers in vartriage:

| Tag | Strength | Direction | Status |
| --- | -------- | --------- | ------ |
| PVS1 | Very Strong | Pathogenic | Evaluated |
| PVS1_Strong | Strong | Pathogenic | Evaluated (v0.17.0) |
| PVS1_Moderate | Moderate | Pathogenic | Evaluated |
| PS1 | Strong | Pathogenic | Evaluated |
| PM1 | Moderate | Pathogenic | Evaluated (v0.17.0) |
| PM2 | Supporting | Pathogenic | Evaluated |
| PM4 | Moderate | Pathogenic | Evaluated (v0.17.0) |
| PM5 | Moderate | Pathogenic | Evaluated |
| PP3 | Supporting | Pathogenic | Evaluated |
| PP3_MODERATE | Moderate | Pathogenic | Evaluated |
| PP3_STRONG | Strong | Pathogenic | Evaluated (v0.18.3) |
| PP5 | Supporting | Pathogenic | Evaluated |
| PP5_Strong | Strong | Pathogenic | Evaluated (v0.19.0) |
| BA1 | Standalone | Benign | Evaluated |
| BS1 | Strong | Benign | Evaluated |
| BS2 | Strong | Benign | Evaluated (v0.19.0) |
| BP1 | Supporting | Benign | Evaluated |
| BP3 | Supporting | Benign | Evaluated |
| BP4 | Supporting | Benign | Evaluated |
| BP4_MODERATE | Moderate | Benign | Evaluated |
| BP7 | Supporting | Benign | Evaluated |

### Criteria not implemented

The following ACMG/AMP 2015 criteria are among those not evaluated (the list is not exhaustive; PS2, PS3, PS4, PM6, PP4, BS4, BP2, BP5 and BP6 are not evaluated either):

| Criterion | Reason |
| --------- | ------ |
| PM3 | Requires phase data (detected in trans with pathogenic variant) |
| PP1 | Requires pedigree cosegregation data |
| PP2 | Requires per-gene benign missense rate data |
| BS3 | Requires functional assay data |

## Missing data handling

The classifier tracks which data sources were unavailable for each variant. This is useful for interpreting VUS results: a VUS with three missing sources may warrant re-analysis once those sources become available.

Common missing data patterns:

| Missing source | Criteria affected | How to resolve |
| -------------- | ----------------- | -------------- |
| gnomAD | PM2, BA1, BS1 | Provide gnomAD frequencies (local or API) |
| gnomAD_constraint | PM1 | Provide gene knowledge data (`--hpo-terms`, `--inheritance-mode`, `--flag-actionable`, `--filter-actionable-only` or `--knowledge-dir`) |
| gnomAD_homozygotes | BS2 | Provide gnomAD homozygote counts (nhomalt / AC_Hom) |
| transcript_structure | PVS1 NMD-escape downgrade | Provide the GTF annotation (loaded for consequence calling) |
| REVEL | PP3 (only when no REVEL, SpliceAI or CADD score exists), BP4 (missense with neither REVEL nor CADD) | Provide REVEL scores TSV |
| SpliceAI | PVS1 (splice), PP3 (only when no REVEL, SpliceAI or CADD score exists) | Provide SpliceAI scores TSV |
| CADD | PP3 (only when no REVEL, SpliceAI or CADD score exists) | Provide CADD scores TSV or `--cadd-remote` |
| ClinVar | PP5 | Provide ClinVar annotation file |
| ClinVar_protein_index | PS1, PM5, BP1 | Generate the protein index and pass `--clinvar-protein-index` |
| codon_resolution | PS1, PM5 | Provide reference FASTA |

## Conflicting evidence resolution

When both pathogenic and benign evidence criteria are present for the same variant, opposing evidence resolves through the ClinGen SVI Bayesian point framework: the variant takes its net signed point total through the classification threshold ladder rather than being forced to VUS. The classifier records `has_conflicting_evidence = True` as an auditable metadata flag to distinguish variants with balanced or opposing evidence from variants with no evidence. The flag is a column in CSV output and a field in JSON output, and the clinical HTML, PDF and DOCX reports add an advisory note to the evidence card of each variant that carries it.

## Limitations and assumptions

**Multiallelic input:** vartriage expects biallelic VCF input. Multiallelic sites must be decomposed upstream (e.g., via `bcftools norm -m-`). Passing multiallelic records may produce incorrect annotation lookups.

**Genome build:** Coordinates are build-agnostic internally. Reference files (GTF, gnomAD, ClinVar, CADD, SpliceAI) must match the VCF's genome build. The library ships GRCh38 presets and bundles; GRCh37 is supported with user-supplied references.

**Mitochondrial haplogroup context:** Haplogroup assignment is not performed. Variants defining rare haplogroups may appear rare in HelixMTdb and receive false-positive pathogenicity scores. Manual haplogroup confirmation is recommended for ambiguous mtDNA results.

**PP5 review status:** ClinVar entries vary in review quality, from expert-panel assertions to single-submitter claims. When the ClinVar reference supplies a review status, PP5 strength tracks it (expert panel to Strong, no-criteria does not fire); see the PP5 section. The library stores a single assertion per variant, so a variant with genuinely conflicting multi-lab interpretations is represented by whichever assertion the reference file provides.

**Disease-specific thresholds:** PM2, BA1, and BS1 use fixed population-frequency thresholds by default. When disease-aware thresholds are enabled (`PipelineConfig(use_disease_thresholds=True)`; there is no CLI flag) and the gene-disease knowledge base supplies an inheritance mode, the gates are selected per variant: a dominant disorder uses stricter thresholds (BA1 at 0.001, BS1 at 0.0003, PM2 at 0.00001) than a recessive one (BA1 at 0.05, BS1 at 0.01, PM2 at 0.0001). A gene with no known inheritance mode uses the fixed defaults.

## References

- Richards S, et al. Standards and guidelines for the interpretation of sequence variants. Genet Med. 2015;17(5):405-424.
- Pejaver V, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. Am J Hum Genet. 2022;109(12):2163-2177.
- Riggs ER, et al. Technical standards for the interpretation and reporting of constitutional copy-number variants. Genet Med. 2020;22(2):245-257.
- Tayoun AN, et al. Recommendations for interpreting the loss of function PVS1 ACMG/AMP variant criterion. Hum Mutat. 2018;39(11):1517-1524.
