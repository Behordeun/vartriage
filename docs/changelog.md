# Changelog

All notable changes to vartriage are documented here.

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versioning follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- **Hybrid mode reads local files**: `--mode hybrid` now reads the `--gnomad` and `--clinvar` files before the APIs, as `docs/api-mode.md` described. Before, it ran exactly like `--mode api` and never opened them. A local gnomAD record wins over the VEP frequency and VEP fills the variants the file lacks; a variant absent from both counts as absent from gnomAD, as in local mode. The ClinVar API is asked only about variants missing from the local ClinVar file, and a local `review_status` column sets PP5 strength. `APIConfig` gains `local_gnomad_path` and `local_clinvar_path`, accepted only in hybrid mode, and `Pipeline` checks that they exist. The CLI prints a note when `--gene-annotation` is given in `api` or `hybrid` mode, or `--gnomad` or `--clinvar` in `api` mode, since those files are not read there. `build_frequency_db` and `build_clinvar_db` in `vartriage.annotation.engine` expose the local backend selection.

- **Zygosity and sample quality**: runs with `--sample` or a trio now set `AnnotatedVariant.zygosity` and `quality_metrics` from the named sample's GT, GQ, DP and AD, as `docs/pipeline-stages.md` described; before, both stayed at their defaults. A split multi-allelic record reads the genotype and AD for each allele's own ALT. The parser now reads FORMAT DP. JSON output adds `zygosity`, `sample_depth`, `sample_genotype_quality` and `sample_allele_balance` together for the nuclear findings of these runs and is unchanged for runs without a named sample.

- **Bundles in the Python API**: `Pipeline` now applies `PipelineConfig.use_bundles`, filling empty reference paths from the installed bundles for `genome_build`, as the CLI and cohort runner already did. Before, the two fields were read only by the CLI and cohort runner, so the Python API examples with `use_bundles=True` (including the trio example with `compound_het`) ran without bundled references or failed validation. Paths set in the config are kept, and an `AnnotationConfig` is built from the GENCODE bundle when none is given. The three entry points share one resolver, `vartriage.bundle.resolve`. `Pipeline` rejects a `genome_build` other than `grch37` or `grch38`, or one that differs from `APIConfig.genome_build`, with `ValueError`, and `--genome-build` accepts only `grch37` and `grch38` (exit status 2 otherwise). A SpliceAI bundle is not looked up when `spliceai_db_path` is set.

- **Phenotype boost sets the ranking**: with `--hpo-terms`, the reports are now ordered by the phenotype-adjusted rank, `composite_rank * (1 + phenotype_match_score)`, as `docs/gene-disease-linkage.md` describes. Before, the boost multiplied `prioritization_score` but the order came from the unboosted `composite_rank`. The JSON, CSV and PDF reports re-rank within each scoring batch, the same scope as the existing sort, and the clinical report ranks by the adjusted value within each classification tier and shows it in the findings table when the boost changed it. `composite_rank` still holds the unboosted score, the annotated VCF keeps input record order, and ACMG classifications do not change. Runs without `--hpo-terms` keep their order. `PrioritizationEngine.batch_size` is now public, `GeneKnowledgeAnnotator.boost_scores` takes an optional batch size, and `phenotype_adjusted_rank` in `vartriage.knowledge.registry` computes the ranking value.

- **PP5 strength from the local ClinVar file**: the dict and polars ClinVar loaders read an optional `review_status` column and return it through `lookup_batch_review_status`, so PP5 fires at Strong for expert-panel and practice-guideline assertions and does not fire for no-criteria or conflicting ones, as `docs/acmg-criteria.md` describes. Both the `variant_summary.txt` and VCF `CLNREVSTAT` spellings are accepted. A file without the column classifies as before. The polars parquet cache now stores review status, so a cache written by an earlier version is rebuilt on the first run.

- **REVEL from a tabix-indexed table**: when `--revel-scores` (`PrioritizationConfig.revel_scores_path`) names a bgzipped file (`.gz` or `.bgz`) with a `.tbi` or `.csi` index, the prioritization engine reads the rows around each batch of variants through `TabixScoreTable` instead of loading the table into a dict. On a 26,895-variant exome, peak memory goes from 14.3 GB to 6.1 GB and wall time from 57 to 23 seconds, with output identical record for record. On the eRepo benchmark the counts match `validation/expected_erepo.json` exactly. A file without an index is rejected with the command to build one, and a plain `.tsv` loads as before. The README gives the recipe for indexing the published GRCh38 table, which has rows without a GRCh38 position and a few out-of-order positions.
- **Confirmation for large API-mode runs**: in `api` and `hybrid` mode the CLI counts the input variants, one per ALT allele as the pipeline splits them, and above 1,000 asks before querying Ensembl VEP and NCBI ClinVar. The prompt is written to stderr, so it stays visible when stdout is redirected, and appears only on an interactive terminal; without one the run goes ahead with a note on stderr. `--no-confirm` skips the check. The flag was accepted before but had no prompt to skip.
- **Conflicting-evidence advisory in clinical reports**: the evidence card of a variant with both pathogenic and benign criteria carries an advisory note in the clinical HTML, PDF and DOCX reports. `EvidenceCardData` gains `has_conflicting_evidence` (default `False`).
- **`--clinvar-protein-index`**: the CLI flag and `AnnotationConfig.clinvar_protein_index_path` load the ClinVar pathogenic missense index built by `scripts/prepare_clinvar_protein_index.py` into the pipeline's classifier, so PS1 and PM5 (which also need `--reference-fasta`) and BP1 can fire in CLI and `Pipeline` runs. Before, the index reached the classifier only when `ACMGClassifier(protein_index=...)` was built by hand. The flag needs `--gene-annotation` and exits with status 2 without it. The flag is accepted in local mode only (exit 2 in `api` and `hybrid` mode, where annotations carry no protein change). A configured file that is missing fails at pipeline construction, and one with a malformed row or no entries raises `ReferenceFileError`. `scripts/prepare_clinvar_protein_index.py` writes the index to a `.partial` file and renames it when complete. The index is listed with the other reference files in the audit checksums. Runs without the flag classify as before.

### Changed

- **ClinVar request rate without an API key**: `APIConfig.effective_clinvar_rate_limit` caps ClinVar requests at 3 per second when no NCBI API key is set, which is NCBI's limit for keyless use. With a key the configured `clinvar_rate_limit` (default 10) applies. The API rate limiter's default burst is now the per-second rate rounded up, as its docstring states, instead of one more than the rate, so a fresh limiter cannot exceed the rate in its first second.
- **Proband heteroplasmy in multi-sample runs**: in a trio run, or with `--sample`, mitochondrial heteroplasmy comes from the named sample's FORMAT `AD` or `AF` before any INFO value. The INFO `AF` of a multi-sample VCF is the allele frequency across samples and was read first before. `MitochondrialPipeline.run` and `MitoClassifier.classify` take an optional `sample_name`. Runs without a named sample read the same fields in the same order as before. Each allele split from a multi-allelic record carries its ALT position in `info["_alt_index"]`, and heteroplasmy reads that allele's own `AD` depth or `AF` value instead of the first ALT's.
- **SV report suffix**: the SV report written next to the main report takes the suffix of its own format, `_sv.json` or `_sv.csv`, instead of the main report's suffix, so a clinical HTML run writes `report_sv.csv` rather than CSV text in `report_sv.html`, and a VCF run writes `calls_sv.json`.

- **Smaller GTF cache in memory**: the pyranges consequence annotator keeps only the columns it reads (coordinates, strand, feature type, gene_id, gene_name, transcript_id), stores the feature type and identifiers as categoricals, and keeps only coordinates and strand for the splice check's exon frame. The cache tag changes to `pyranges-slim`, so a cache written with every attribute column is rebuilt on the first run. With the tabix-indexed REVEL table, the 26,895-variant HG002 exome peaks at 1.4 GB instead of 6.1 GB and takes 21 seconds, and the eRepo benchmark with a local gnomAD file peaks at 1.7 GB. A first run that builds the cache peaks at 6.6 GB. Output is identical record for record, and Stage 3, eRepo and the eRepo gnomAD SpliceAI benchmark match their expected files exactly.

### Documentation

- **Memory model**: `docs/architecture.md` lists which reference inputs are held in memory and which are read per batch, and ties the figures to the measured runs in `docs/validation.md`. The 0.1.0 figure of a 4M-variant genome under 2 GB RSS (left unchanged in that entry below) was measured before FASTA codon resolution, the transcript index, the splice checks and the later reference inputs were added, and is no longer given as a current bound. The README memory bullet states the scope of the measured figures.

## [1.7.0] - 2027-01-01

### Added

- **Cache-only global gnomAD lookup**: `RemoteTabixGnomAD.lookup_batch_cached_resolutions` returns the global-frequency results the cache already holds, without a remote query.

### Documentation

- **Runtime and memory**: `docs/validation.md` has measured wall time and peak memory for a GIAB HG002 exome, a slice of it with remote gnomAD from an empty and a warm cache, and the eRepo benchmark with local and remote gnomAD. The README's memory bullet states the measured peaks, and the remote tabix section says which inputs remote gnomAD suits and what remote and API lookups reveal to the server.

### Changed

- **One remote gnomAD fetch per range**: when the frequency backend provides per-population results (`RemoteTabixGnomAD`), the annotation engine now takes the global allele frequency and its lookup state from the per-population map of the same gnomAD record, with the same genomes fallback. It no longer calls `lookup_batch_resolutions` separately, so each range is fetched once instead of twice, and a range that fails during an outage goes through the deferred retry passes once. Output is unchanged: Stage 3, eRepo and the eRepo gnomAD SpliceAI benchmark match their expected files exactly. On an Apple M3 Pro, the eRepo benchmark from an empty gnomAD cache took 37 minutes, against 77 minutes for the same run on 1.6.0. Where the population lookup fails, the engine reads the global-frequency cache for those variants through the new `RemoteTabixGnomAD.lookup_batch_cached_resolutions`, which makes no remote query, so a result cached only under the global id is kept. Backends without both per-population methods keep the separate global lookup.

## [1.6.0] - 2026-12-31

### Added

- **Reproducible eRepo benchmark**: `scripts/reproduce_benchmark.py --benchmark erepo` runs a 22,113-variant ClinVar expert-panel benchmark from the same pinned inputs as Stage 3 and compares every count with `validation/expected_erepo.json`. The truth set is the Stage 3 set plus the 3,947 expert-panel VUS assertions, committed under `validation/erepo_truth_set/` and rebuilt byte for byte by `rebuild-truth --benchmark erepo`. Two runs from an empty gnomAD cache gave identical results.
- **VUS tier and per-consequence results in the benchmark runner**: a truth label of `vus` is kept out of TP, FP, TN and FN, so the binary metrics do not change. The report adds how expert VUS were called, a PPV that counts P/LP calls on expert VUS as unsupported, and a three-tier kappa. `run_benchmark.py --stratify` adds sensitivity and benign recall by consequence.
- **`build_truth_set.py --include-vus`**: keeps expert-panel `Uncertain_significance` assertions as a third tier. Without the flag the output is unchanged.
- **SpliceAI from gnomAD records**: `--spliceai-from-gnomad` (`PrioritizationConfig.spliceai_from_gnomad`) reads the per-site `spliceai_ds_max` that gnomAD v4.1 publishes from the gnomAD records a run already fetches, and uses it for PVS1 on splice variants, PP3 and BP7 when no SpliceAI file or database is configured. A configured SpliceAI source always wins. The score is taken only from single-ALT records, non-finite values count as missing, and variants without a gnomAD record get none. The CLI exits with status 2 when the flag cannot get any score: without `--gnomad-remote`, with a local `--gnomad` file, in API or hybrid mode, and for cohort runs. A library run that sets the option without a per-population gnomAD backend logs a warning. Off by default, so default output is unchanged.
- **`erepo-gnomad-spliceai` benchmark**: `scripts/reproduce_benchmark.py --benchmark erepo-gnomad-spliceai` runs the eRepo benchmark with `--spliceai-from-gnomad` and compares the result with `validation/expected_erepo_gnomad_spliceai.json`. With the PVS1 changes below, sensitivity is 0.552 (0.544 without SpliceAI), splice-site sensitivity 0.364 (0.285) and PPV 0.999 (8 false positives in 6,939 pathogenic calls). `run_benchmark.py` accepts the same flag.

### Changed

- **PVS1 for canonical splice-site variants**: a splice-site variant that touches the first two or last two intronic bases of an intron between two coding exons of its gene now earns PVS1 without a SpliceAI score. Before, every splice-site variant needed a SpliceAI score above 0.8. The strength follows the exon-skipping branch of the ClinGen PVS1 decision tree, read from the transcript's CDS structure: Very Strong when the skipped exon shifts the reading frame and more than 50 nt of CDS lie before the last exon, so NMD is possible; Strong when the skip removes more than 10% of the protein; Moderate when it removes less, or skips the start-codon exon. A gene not established as loss-of-function mechanism is capped at Strong. An insertion or deletion counts only when it changes a base of the site, not when only its VCF anchor base touches it. The new `PVS1_Moderate` tag carries the Moderate strength. The position of the new stop codon is approximated from the exon lengths, and the tree's check for a critical functional region is not applied. Other splice-region variants keep the SpliceAI rule. `ACMGClassifier(splice_decision_tree=False)` rates every canonical variant like a nonsense variant in the same gene, and `canonical_splice_pvs1=False` restores the SpliceAI-only rule. This changes default output. On the eRepo benchmark, sensitivity goes from 0.517 to 0.548, splice-site sensitivity from 0.000 to 0.285, false positives from 6 to 8 of 6,878 pathogenic calls (PPV 0.999), and expert VUS called P/LP from 95 to 109. `validation/expected_erepo.json` and `validation/expected_stage3.json` carry the new counts.
- **SpliceAI score validation**: a NaN SpliceAI score from any source is now rejected with a `ScoreValidationWarning`, like an out-of-range score. Before, NaN passed the 0 to 1 range check.
- **gnomAD population cache id**: per-population gnomAD maps are now cached under an id ending in `|pop2`, because the maps now carry the SpliceAI score. Maps cached by earlier releases are not deleted but are no longer read, so the first run after upgrading queries those variants again.

### Fixed

- **PVS1 NMD-escape window**: the 50-nt rule for nonsense and frameshift variants now counts coding bases before the last exon-exon junction. It measured genomic distance to the start of the last exon, which includes the intron, so a stop codon near the end of the penultimate exon kept PVS1 at Very Strong. The check also used the 1-based VCF position against the 0-based transcript index, and placed an indel at its unchanged anchor base. It now uses the 0-based first changed base, as the canonical splice rule does. This changes default output. On the eRepo benchmark 47 frameshift and nonsense variants move from PVS1 to PVS1_Strong and from Likely Pathogenic to VUS: sensitivity goes from 0.548 to 0.544, false positives stay at 8, and expert VUS called P/LP go from 109 to 102. The three expected files carry the new counts.
- **Gzipped GTF annotation**: the transcript CDS index, the codon index and the structural-variant gene loader now read a gzip-compressed GTF (`.gtf.gz`), as the consequence stage already did. They opened the file as plain text, so with a gzipped GTF the canonical splice-site PVS1 rule, the NMD-escape check and codon resolution were switched off with only a warning. Every GTF reader, the two consequence indexes included, now reads the format from the file's first bytes rather than its name, through one file handle, and reports a truncated or corrupt gzip stream as `OSError`.
- **Compound-heterozygote inheritance**: a run with `compound_het` in the inheritance patterns now completes. The compound-het step returned annotated variants into the quality filter and the annotation stage, which expect raw variants, so the run stopped with an `AttributeError`. The step now annotates once with the pipeline's own annotation engine, local (with remote gnomAD) or API, then pairs variants by gene. API mode now supports `compound_het`. Each variant carries its annotation through the inheritance filter, so the path streams one gene at a time and keeps every annotation field, including the population frequencies, protein change, ClinVar review status and gnomAD SpliceAI score. The region filter runs after pairing, so a partner outside the regions still completes a pair.
- **Remote gnomAD lookups through a transient outage**: a per-population gnomAD lookup whose remote query failed used to return the same value as a variant absent from gnomAD. The classifier then read the variant as having no population data and applied BA1, BS1 and PM2 from the global frequency alone, with nothing marking the gap. The lookup now reports `lookup_failed`, the annotated variant carries `population_frequency_state`, PM2 is withheld with `gnomAD_populations` recorded as a missing source, and the annotation stage logs the number of affected variants. Ranges that still fail at the end of a batch are retried in deferred passes (`RemoteTabixConfig.deferred_retry_passes`, default 2, and `deferred_retry_delay`, default 45 seconds), which applies to global-frequency lookups as well. Circuit-breaker skips are logged at WARNING. Before a lookup is reported as failed the cache is checked again, so a result another run sharing it completed is used. The gnomAD v4 presets declare that the release has no mitochondrial file (`PresetEntry.has_mitochondrial_file`), so those variants are not queried. `RemoteTabixGnomAD.lookup_batch_population_resolutions` returns the tri-state results, and `lookup_batch_populations` keeps returning a map or None.
- **Benchmark completeness**: `scripts/reproduce_benchmark.py run` now counts the classified variants whose remote gnomAD lookup failed, from the run's own results, records it as `remote_lookup_failures` in the metrics and manifest, and exits with code 4 when it is not zero, with the metrics saved as `metrics.incomplete.json`. An incomplete run no longer writes figures that look complete.

### Removed

- `scripts/validate_clingen_erepo.py`, `scripts/validate_erepo.py` and `scripts/erepo_validation.sh`. They no longer ran against the classifier API, and the eRepo benchmark now runs through the harness.

### Documentation

- **eRepo figures replaced**: the README and docs now report the reproducible eRepo benchmark, with the PVS1 changes in this release (PPV 0.999, or 0.984 counting P/LP calls on expert VUS as unsupported; sensitivity 0.544; missense 0.062; splice site 0.285 without SpliceAI). The v1.2.0 figures (PPV 0.916, sensitivity 0.473) move to the historical runs, marked as not reproducible. The run leaves out SpliceAI, the ClinVar protein index and ClinVar annotation, and the docs say why.
- **Accuracy pass**: corrected the supported versions in `SECURITY.md`; the `--flag-actionable` examples, which do not filter; the frequency-filter wording, since no frequency gate runs; the bundle config example, which listed keys nothing reads; the remote cache ids since v1.5.0; the PP3 and BP4 missing-source table; the BA1 note; the PS1 and PM5 migration note; the cache API in `architecture.md`, which named a function that does not exist; the `runtime_checkable` claim; the QC default, BED error type, config signatures and the missing `PP5_Strong` row in `pipeline-stages.md`; the mitochondrial component names; the GIAB full-genome command and output names; and docstrings that still described PM2 as Moderate, PVS1 as pLI-gated and the VUS point band as -5 to 5.

## [1.5.0] - 2026-12-28

### Added

- **Reproducible Stage 3 benchmark**: `scripts/reproduce_benchmark.py` checks every input against the SHA-256 hashes in `validation/benchmark_lock.json`, runs the 18,166-variant benchmark and writes `metrics.json` and `manifest.json`. The manifest records the vartriage version from the installed package and from `pyproject.toml`, the git commit and tree state, package versions, input hashes and the command line. The counts are compared with `validation/expected_stage3.json`, and the script exits non-zero when any count differs. `scripts/fetch_benchmark_references.py` downloads the pinned references, resumes interrupted transfers and accepts a file only when its byte size and SHA-256 match. The truth set (`validation/truth_set/`) and the gene knowledge files (`validation/knowledge/`) are now committed. See [Reproducing the benchmarks](reproducing-benchmarks.md).

### Fixed

- **Bundle registry checksums**: the REVEL v1.3 and GENCODE v46 entries now carry the real byte size and SHA-256 of their archives. The checksum fields were empty, so `--strict-checksums` could not verify these two downloads and the size values were placeholders.
- **gnomAD cache and the genomes fallback**: a remote gnomAD lookup that runs the genomes fallback now stores its results under its own cache id (`gnomad-remote:gnomad-exomes-v4-grch38+fallback:gnomad-genomes-v4-grch38`). Before, it shared the exomes id with releases that queried exomes only, so an empty result those releases had cached was read back as "absent from exomes and genomes", and the fallback never ran for that variant. On the 18,166-variant Stage 3 truth set, a cache written by earlier releases held such an entry for 1,175 variants that do have a genomes frequency. Existing caches are not deleted. Their old entries are no longer read, so the first run after upgrading queries these variants again.
- **Failed genomes fallback**: when the exomes query succeeds and the genomes fallback query fails, the per-population lookup no longer caches the variant as absent. The next run queries it again.

### Documentation

- **Stage 3 benchmark figures**: the documented figures were recorded at v1.4.0 and no longer matched the code. The correction to minus-strand codon resolution released in v1.4.1 changes them: sensitivity is 0.517 (was 0.492) and PPV 0.999 (6 false positives in 6,488 pathogenic calls, was 8 in 6,175). The benign side was also understated. The recorded run read gnomAD frequencies from a shared cache holding empty entries from releases that queried exomes only, which skipped the genomes fallback for 1,175 truth variants. With an empty cache, specificity is 0.997 (2,240 true negatives, was 1,356) and NPV 0.270. The v1.4.0 figures are kept under the historical runs with that caveat. The gene knowledge files used by the benchmark are a 22-gene seed set plus the gnomAD constraint table, and the docs now say so.

## [1.4.4] - 2026-12-28

### Fixed

- **ACMG SF v3.2 gene list**: the bundled list had 71 genes although v3.2 has 81. It was missing ACVRL1, BAG3, CALM1, CALM2, CALM3, DES, ENG, GAA, HNF1A, RBM20, TMEM127 and TNNC1, and it included POLD1 and POLE, which are not on the v3.2 list. The list now matches Table 1 of Miller et al., Genet Med 2023. Variants in the 12 added genes are now flagged as secondary findings (`--secondary-findings`) and variants in POLD1 and POLE no longer are. The list was checked against Table 1 of the paper and against NCBI ClinVar's ACMG page, which agree gene for gene.

### Changed

- **Empty clinical report text**: when no variants pass triage, the clinical report's findings table now reads "No variants meeting triage criteria were identified within the requested panel target areas." It no longer says "clinically significant". Output text only; no classification changes.

### Documentation

- **Claims corrected to match the evidence**: the README and docs no longer call vartriage "audited" or describe it as a tool for "clinical and research" pipelines; it is described as a research-use computational triage pre-filter. `docs/validation.md` no longer calls the 91.6% PPV "diagnostic certainty" (it is agreement with ClinGen eRepo expert-panel assertions), no longer calls GIAB "the gold standard" for this benchmark, and drops "safe", "hazardous" and "mathematically and clinically sound" for VUS holding. The Stage 3 figure of 8 false calls in 6,175 P/LP calls is now labelled a false discovery rate (0.13%), with the false-positive rate among resolved benign calls (8 / 1,364 = 0.59%) stated beside it. The MkDocs site description now says research-use.
- **Accuracy pass over the docs**: removed references to CLI flags that do not exist (`--skip-annotation`, `--clinvar-protein-index`); removed the frequency gate that the prioritization engine no longer applies; stated that gene knowledge is active only when one of its flags is given, that PS1, PM5 and BP1 need a protein index the CLI cannot load, and that CADD is a PP3 fallback when REVEL is missing; corrected the circuit-breaker values, the proxy-variable precedence, the audit-sidecar contents and the QC verdict rule; fixed import and `Path` errors in examples, the tab-separated cohort manifest example, the sample-output descriptions, the historical eRepo split and the workflow file name; added `secondary_findings` to the configuration table; replaced the placeholder `SECURITY.md`.
- **eRepo headline figures**: the docs now say they were recorded from one-off scripts that are not in the repository and have not been independently reproduced. `scripts/validate_clingen_erepo.py` no longer runs against the current classifier API and was not changed in this release.
- **Benchmark figures are unchanged.**

## [1.4.3] - 2026-12-25

### Changed

- **Package description**: the PyPI summary now reads "research-use variant interpretation library" instead of "clinical-grade", matching the README and docs, which state that vartriage is research software not validated for clinical use. Metadata only; no behavior change.

## [1.4.2] - 2026-12-03

### Added

- **`validate_giab.sh --reference-fasta FILE`**: optional, off by default (results are unchanged without it). Passes the FASTA to the pipeline for codon-level consequences and records the choice in `results/reference_fasta_<timestamp>.txt`, so a GIAB result can later be tied to the exact setting.

### Fixed

- **`vartriage bundle download --strict-checksums` fails before downloading**: the bundled registry records no SHA-256 digests, so strict mode always rejected the file, but only after downloading it (which can be gigabytes). A single download now exits 1 up front, and `--all` skips bundles without a digest, installs any that have one and exits 1. Without the flag, behaviour is unchanged.
- **`gnomad-sv` bundle now works**: its registry entry named a transform (`sv_vcf_to_bed`) that did not exist, so the bundle could not be installed with the default settings. The transform is implemented: it converts the gnomAD-SV sites VCF to the `chrom, start, end, sv_type, af` BED that `--gnomad-sv` reads, dropping breakends, inter-chromosomal records and records without `AF`. `bundle download --all` no longer skips it.
- **`--secondary-findings` now does something**: it was accepted but never read. Variants in ACMG SF v3.2 genes are now kept when `--gene-list` would exclude them and are marked `secondary_finding: true` in JSON output. The mark is not shown in CSV, VCF or clinical reports, which still have no secondary findings section. `AnnotatedVariant` gains a `secondary_finding` field and `PipelineConfig` gains `secondary_findings` (both default off).
- **Mitochondrial maternal inheritance check is now run**: `vartriage/mito/maternal.py` existed but nothing called it, so `--proband`, `--mother` and `--father` had no effect on chrM variants. With a trio, each chrM variant the proband carries now gets a `maternal_status` (`maternal`, `de_novo`, `paternal_unexpected` or `unknown`) and `maternal_note` in the JSON `mitochondrial_findings`, and a `maternal_status` column in the CSV mitochondrial section. Clinical reports do not show it. `MitoClassifiedVariant` gains an optional `maternal_inheritance` field.
- **Silently ignored bundle settings now warn**: `auto_verify = false` and a non-empty `[bundle.proxy]` value in `~/.vartriage/config.toml` are parsed but never used, so a configured proxy looked active when it was not. Loading such a file now logs a warning that names the setting and points to the `HTTP_PROXY` and `HTTPS_PROXY` environment variables, which downloads do honour. Default values (`auto_verify = true`, empty proxies) stay quiet.

## [1.4.1] - 2026-12-03

### Added

- **Missense regression check**: `python -m vartriage.validation.missense_regression` summarises the Missense subset of a pipeline JSON (P/LP rate, PP3 and BP4 rates, REVEL coverage) and compares it with a stored baseline, so predictor or threshold changes have a measurable before/after delta on GIAB.

### Changed

- **Coverage gate raised from 75% to 85%**: `vartriage/cli.py`, `vartriage/bundle/cli.py`, `vartriage/annotation/codon_resolver.py`, the `vartriage/api/` modules, `clinvar_polars.py`, `consequence_pyranges.py` and `frequency_polars.py` are no longer excluded from coverage. New tests run every subcommand (`main`, `qc`, `sv`, `cohort`, `remote`, `bundle`) against small VCFs in `tests/fixtures/` with a stub bundle registry, downloader and transformer, exercise `CodonResolver` against a synthetic FASTA (forward and reverse strand, split codons, frame offset, mitochondrial code, failure paths), and cover the API clients with mocked transports (network errors, retry exhaustion, unusable `Retry-After` values, CADD response parsing). The existing tests already covered the optional backends at 83-90%; the dev environment installs polars and pyranges. Measured total is 85.32%, so `fail_under` goes from 75 to 85.

### Fixed

- **`vartriage sv --sv-types ""`**: an empty value was treated as not given, so the filter was silently skipped and every SV type was reported. It now exits with code 2, like a value of `,`.
- **Bundle download with an unknown transform type**: `vartriage bundle download` ended in an unhandled `ValueError` after the download when a registry entry named a transform that does not exist, as the bundled `gnomad-sv` entry does (`sv_vcf_to_bed`). Both `--bundle` and `--all` now check the transform before downloading: a single bundle exits 1 with an error and downloads nothing, and `--all` skips that bundle, installs the rest and exits 1. `--no-transform` still fetches the raw file. The `gnomad-sv` bundle still has no working transform, so its raw VCF is not usable by `--gnomad-sv`.
- **`vartriage sv` filters ignored**: `--max-sv-size` and `--sv-types` were parsed but never applied, so every SV was triaged regardless. Both now take effect; an unknown type, or a value that names no types, exits with code 2. `SVTriageConfig` gains an `sv_types` field, where `None` means no filter and an empty set keeps nothing.
- **`vartriage bundle download --dest`**: an absolute or escaping path (including with `--all`) crashed with a `ValueError` traceback. It now prints the error and exits with code 1.
- **Clinical output without patient metadata**: `--output-format clinical-*` without `--patient-id` or `--panel-name` crashed with a `ValueError` traceback. It now prints a one-line error and exits with code 2, as the code comment already claimed.
- **Minus-strand codon resolution**: `CodonResolver` reverse-complemented codons that were already collected in CDS order, so every minus-strand SNV was resolved against a scrambled codon (for example `ATG` read as `GTA`), giving wrong amino acid changes and synonymous/nonsense calls. Codons are now complemented without reversal. This only affects runs given a reference FASTA (`--reference-fasta` / `reference_fasta_path`); without one the positional heuristic is used and nothing changes. The published v1.2.0 eRepo run and `scripts/validate_giab.sh` passed no FASTA, so their numbers are unaffected.
- **Contig missing from the reference FASTA**: `CodonResolver.resolve` now returns `None` instead of raising `KeyError`, as its docstring promises.

### Documentation

- `docs/architecture.md` lists the `validation/` package, and `CONTRIBUTING.md` now names `ruff format` (the formatter pre-commit runs) instead of Black and no longer quotes a fixed passing-test count.
- Per-consequence sensitivity and benign recall for the v1.2.0 eRepo benchmark, with the missense ceiling explained (PP3 Strong +4 plus PM2 Supporting +1 is a VUS) and the AlphaMissense/ESM1b evaluation status.
- Corrected the missense sample size from 3,922 to 3,319 in the README and validation guide. Replaced the unsupported "Truncating 91.1% (n = 1,805)" figure with the stored Nonsense (81.5%, n = 2,134) and Splice-Site (77.5%, n = 918) sensitivities; 1,805 is the PVS1-rescued variant count, not a sensitivity.
- Exact effect of the 1.1.0 change that applies PM2 at Supporting strength, measured on 2026-10-08 on a cohort of 20,160 evaluable eRepo variants with 12,203 matched expert Pathogenic and Likely Pathogenic variants (not the 15,334-variant cohort of the v1.2.0 headline benchmark), by classifying the committed evidence tags of the 20,160 evaluable eRepo variants (18,151 carry PM2) through `classify_by_points` at both strengths: 1,814 variants (9.0%) move one tier toward the benign end, 1,384 Likely Pathogenic to VUS and 430 VUS to Likely Benign. No variant moves toward a more pathogenic call, and the Pathogenic and Benign tiers are unchanged. Joined to the 12,203 matched expert Pathogenic and Likely Pathogenic variants, pathogenic sensitivity falls from 0.58 to 0.50, a 7.7 point decrease (935 fewer detected). The 1.1.0 entry below states this shift as "roughly 8%", which is an approximation of the 9.0% transition rate, and an earlier measurement that showed no detection loss used a narrower cohort and is superseded. The strength is still overridable per call with `strength_overrides`.
- Corrections to the published 1.4.0 entry (left unchanged below): the CADD BP4 threshold is CADD Phred < 10.0 (strict), not $\le 10.0$. CADD is used for PP3 and for missense BP4 only when no REVEL score is available for the variant (it is not used when a REVEL score exists but falls below the PP3 cutoff), and SpliceAI is not part of the BP4 path. For other consequences BP4 uses CADD alone, except for nonsense, frameshift, stop-loss and in-frame indel variants, which never receive BP4.
- Corrections to the published 1.4.0 Stage 3 entry: the 18,166-variant truth set covers chr1-7, chr9-22, chrX and chrM, with no chr8 or chrY variants. The 99.9% PPV and 99.4% specificity are computed over resolved calls only and sit next to a pathogenic sensitivity of 49.2% (6,167 of 12,545); 4,257 of the 5,621 benign truth variants were held at VUS, so benign recall is 24.1%. See `docs/validation.md`.
- `docs/acmg-criteria.md`, `docs/pipeline-stages.md` and `docs/validation.md` now state the point-system ladder as VUS 0 to 5, Likely Benign -6 to -1 (a lone supporting benign criterion is Likely Benign), list PP3 Strong (REVEL > 0.932), PM1 and PM4, and label the cohort and data stack of each benchmark (v1.2.0 headline: 15,334 variants, PPV n 3,344; Stage 3: 18,166 variants). They also state that `--secondary-findings` is accepted but not applied by the pipeline and that `composite_rank` has no removal version.

## [1.4.0] - 2026-11-11

### Added

- **Calibrated CADD ACMG Evidence Thresholds**: Extended in-silico predictor evaluation for ACMG criteria PP3 and BP4 using CADD phred scores calibrated against ClinGen SVI odds of pathogenicity. CADD scores now trigger PP3 at Moderate strength ($\ge 28.1$), PP3 at Supporting strength ($\ge 22.7$), and BP4 at Supporting strength ($\le 10.0$) when REVEL or SpliceAI scores are uninformative or unavailable.
- **gnomAD v4 Composite Preset and Dynamic Genomes Fallback**: Introduced the `gnomad-v4-grch38` composite preset for `RemoteTabixGnomAD`. Lookups query gnomAD v4.1.1 exomes first and automatically fall back to gnomAD v4.1.1 genomes for unobserved variants, sharing the local cache across tiers and expanding population frequency coverage across non-coding and uncaptured genomic regions.
- **Mitochondrial Population Frequency Integration**: Integrated `HelixMTdbDatabase` into the mitochondrial variant triage pipeline, providing bundled population allele frequencies for `chrM` variants with multi-population frequency resolution and missing data source audit tracking.
- **Explicit Actionability Filtering Flag**: Added `--filter-actionable-only` CLI flag and `filter_actionable: bool = False` configuration in `KnowledgeBaseConfig` to explicitly filter variants to ClinGen actionable genes when desired, while `--flag-actionable` preserves all variants in the stream and annotates actionability context.
- **Stage 3 Full-Genome Validation Benchmark**: Validated the complete pipeline against a frozen benchmark truth set of 18,166 ClinVar variants on GRCh38 across all autosomes and sex chromosomes, achieving 99.9% Positive Predictive Value (PPV: 0.999 [95% CI: 0.997, 0.999], $n=6,175$) and 99.4% Specificity (0.994 [95% CI: 0.988, 0.997], $n=1,364$) with only 8 false-positive calls out of 6,175 pathogenic classifications.

### Changed

- **Disentangled Actionability Semantics**: Realigned `flag_actionable` semantics across `KnowledgeBaseConfig`, `GeneKnowledgeAnnotator`, and CLI options. Setting `flag_actionable=True` now non-destructively tags actionable variants with their clinical intervention status without filtering the variant stream. True exclusion filtering is exclusively controlled by `filter_actionable=True` (`--filter-actionable-only`).
- **Prioritization Scoring Warning Hygiene**: Refactored warning management during variant prioritization scoring. Added `warning_sink` parameter and `emit_warnings: bool | None` control to `score_variants` and `PrioritizationEngine`, suppressing duplicate stderr warnings when an upstream accumulator collects missing data warnings.
- **Bounded Coordinate Grouping in Remote Tabix**: Updated `_group_by_window` in `RemoteTabixGnomAD` to strictly enforce the configured `batch_window_bp` maximum span from the group anchor rather than an unbounded chained sliding-window, preventing multi-kilobase range queries that trigger upstream network read timeouts.

### Fixed

- **Thread-Safe Remote Tabix Timeout Disposal**: Resolved a thread race condition and use-after-free in `RemoteTabixGnomAD` where remote query read timeouts previously closed active `pysam.TabixFile` handles while worker threads were still reading inside C-level `htslib`/`libcurl` buffers. Timed-out connections are now safely detached from the active pool and deferred to a `Future.add_done_callback` handler that closes the handle only after the thread exits.
- **Independent Connect-Timeout and Query Retry Loops**: Separated connection establishment from record fetch retry logic in `RemoteTabixGnomAD`, preventing uninitialized local handle access (`UnboundLocalError`) on connect timeouts and cleanly recycling connection attempts.
- **Clean In-Silico Missing Sources Cleanup in PP3**: Resolved an edge-case in `_evaluate_pp3` where missing predictor sources were inadvertently recorded when an alternative predictor evaluated below threshold.

## [1.3.0] - 2026-11-09

### Added

- **ACMG Benign Criteria BP1 and BP3**: Implemented ACMG/AMP 2015 criteria BP1 (missense variant in an established loss-of-function disease mechanism gene) and BP3 (in-frame insertion or deletion in a repetitive sequence region) under the ClinGen SVI Bayesian point framework at Supporting strength (-1 point each). BP1 is strictly gated on the curated LoF mechanism gene set, absence of pathogenic missense variation in ClinVar at the gene level (via `ClinVarProteinIndex`), and missense tolerance (`mis_z <= 0.0`), failing closed to `missing_sources` when the ClinVar protein index is not loaded. BP3 evaluates in-frame indels within repetitive sequence contexts (e.g., homopolymers, STRs, repeat masks), and suppresses redundant length-change PM4 tags.
- **Per-Population Allele Frequency Resolution in TabixFrequencyDatabase**: Added ancestry-aware population frequency lookup to the bgzipped tabix frequency backend. `TabixFrequencyDatabase` now extracts population-stratified allele frequencies (e.g. `AF_afr`, `AF_eas`, `AF_nfe`, `AF_asj`, `AF_amr`, `AF_fin`, `AF_sas`) and homozygote counts directly from INFO fields matching configured population mappings, enabling full multi-population BA1, BS1, BS2, and PM2 calibration on indexed local references without loading the database into memory.
- **Strict Data Bundle Checksum Verification and Digest Tracking**: Hardened data bundle management with mandatory SHA-256 integrity verification across bundle manifests, downloading pipelines, and extraction stages. Transformed local reference files compute and record persistent digest metadata, preventing silent reference corruption and enforcing reproducible clinical execution.

### Changed

- **Tri-State Frequency Resolution Model**: Refactored variant population frequency resolution across all annotation backends (`DictFrequencyDatabase`, `PolarsFrequencyDatabase`, `TabixFrequencyDatabase`, and API client) from an ambiguous nullable float to an explicit tri-state model: `FOUND` (variant present with valid allele frequency), `CONFIRMED_ABSENT` (genomic region successfully queried and variant confirmed absent, setting `frequency_unknown=True` for PM2 eligibility), and `LOOKUP_FAILED` (backend not loaded, unrepresented chromosome, parse error, or network timeout).
- **Repositioning to Audited Computational Triage Pre-Filter**: Realigned VarTriage's clinical positioning from a standalone diagnostic classifier to an audited computational triage pre-filter and VUS stratifier. Updated `README.md`, `docs/index.md`, `docs/getting-started.md`, and `docs/validation.md` with measured v1.2.0 ClinGen eRepo expert benchmark figures (91.6% PPV, 47.3% sensitivity across 6,476 expert P/LP variants), clarifying the clinical missense bottleneck under the ClinGen SVI framework where unobserved missense changes are safely held at VUS rather than inflating computational calls. *(Withdrawn in 1.4.4: vartriage does not claim to be audited. It is research-use software; see the 1.4.4 entry.)*

### Fixed

- **Defused Fail-Open PM2 on Unconsulted Frequency Data**: Resolved a critical clinical safety gap where variants in unconsulted frequency backends, unrepresented chromosomes, or failed API queries could inherit `frequency_unknown=True` and falsely fire PM2. Unqueried states now map to `LOOKUP_FAILED`, recording the missing data source and suppressing PM2.
- **Fail-Closed Protein Index Evaluation for BP1**: Removed single-variant assertion fallback when `ClinVarProteinIndex` is missing or unconfigured. The classifier now explicitly records `"ClinVar_protein_index"` in `missing_sources` and skips BP1 evaluation to prevent unverified benign point assignment.
- **Case-Insensitive Value-Aware Repeat Flag Evaluation**: Upgraded `_is_repeat_region` to evaluate repeat keys (`repeat`, `in_repeat`, `repetitive`, `simple_repeat`, `str`, `rmsk`) case-insensitively and truth-sensitively. Explicitly falsy values (e.g., `"0"`, `0`, `False`, `"false"`, `"no"`) are recognized as non-repeats, properly preserving PM4 eligibility and preventing false BP3 assignments.
- **Documentation Build and CI Pinning**: Pinned `pymdown-extensions<12.0` in `pyproject.toml` and pinned runner environments to `ubuntu-22.04` in `.github/workflows/ci.yml`, ensuring stable, warning-free documentation compilation and CI execution.

## [1.2.0] - 2026-10-09

### Changed

- **PVS1 Very Strong is gated on an established loss-of-function disease mechanism, not population constraint**: a null variant (nonsense, frameshift) reaches PVS1 Very Strong only when the gene has an established LoF disease mechanism, determined from a curated gene set bundled with the package (`vartriage/data/lof_mechanism_genes.tsv`). The set is derived from the ClinGen gene curation list: a gene qualifies when its Haploinsufficiency Score is 3 (sufficient evidence for dominant haploinsufficiency) or 30 (gene associated with an autosomal recessive phenotype), both of which encode an established LoF mechanism per the ClinGen PVS1 decision tree (Abou Tayoun et al. 2018). A gene not on the set fails closed to Strong. gnomAD pLI/LOEUF are no longer used to grant Very Strong: those metrics measure intolerance to heterozygous loss of function in the population, which under-weights truncating variants in recessive and viable-carrier disease genes such as BRCA1, BRCA2, CFTR, the mismatch-repair genes, and PAH, where loss of function is nonetheless the definitive mechanism. On the ClinGen eRepo cohort (strict point-system combining, full evidence, 6,476 expert Pathogenic/Likely-Pathogenic variants) the shipped configuration (PM2 at Supporting with this gate) reaches 47.3 percent pathogenic sensitivity at 91.6 percent PPV. The gate change itself is close to sensitivity-neutral: holding PM2 at Moderate, correcting the gate moves sensitivity 69.6 to 67.1 percent, because at Moderate most truncating variants already clear the Likely-Pathogenic threshold through PM2's point. Its effect is on the evidence trail, not the headline count: 1,805 truncating variants (96 percent of them expert Pathogenic or Likely Pathogenic, in BRCA1/2, the mismatch-repair genes, CFTR, PAH and other established LoF genes) now reach Very Strong through the correct mechanism rather than through population constraint. A lab may supply its own `lof_gene_list` to the classifier to override the bundled set with a VCEP-curated mechanism list; the applied list is explicit and traceable.

### Added

- **Curated LoF-mechanism gene set and loader**: `vartriage.knowledge.lof_mechanism.LofMechanismGeneSet` loads the bundled set, and `default_lof_mechanism_path()` resolves its packaged location. `scripts/derive_lof_mechanism_genes.py` reproduces the set deterministically from the ClinGen gene curation list. The pipeline wires the bundled set into the classifier automatically, so mechanism-gated PVS1 is active in normal runs.

### Known limitation

- ClinGen dosage curation is not exhaustive. A small number of genuine LoF-disease genes that ClinGen has not yet dosage-curated (for example GAA, ITGA2B, RPGR) are absent from the bundled set and so fail closed to PVS1 Strong rather than Very Strong. Supply a `lof_gene_list` to extend coverage for a specific panel.

## [1.1.0] - 2026-10-07

> **Known issue, fixed in 1.2.0 — upgrade recommended.** This release pairs PM2 at Supporting (below) with a PVS1 Very Strong gate still keyed to gnomAD pLI. The two together under-call truncating variants in recessive and viable-carrier LoF-disease genes (BRCA1/2, CFTR, the mismatch-repair genes, PAH): with PM2 contributing one point, a null variant that pLI fails to raise to Very Strong no longer clears the Likely-Pathogenic threshold and lands at VUS. The effect is concentrated in exactly the genes where loss of function is the definitive mechanism, so cohort results from 1.1.0 systematically under-report pathogenic calls in those genes. 1.2.0 gates PVS1 on an established LoF mechanism (a ClinGen-curated gene set) instead, which restores those calls. Run `pip install --upgrade vartriage>=1.2.0`; results produced on 1.1.0 should be re-run on 1.2.0 before use.

### Changed

- **PM2 (absence/rarity) is applied at Supporting strength by default**: PM2 now contributes one point rather than two, following the ClinGen SVI 2020 recommendation that absence from population databases is Supporting-strength evidence. Absence is weak standalone evidence of pathogenicity, and in an Expert Panel cohort PM2 fires on the large majority of variants, so Supporting is the calibrated weight. On the ClinGen eRepo cohort this moves roughly 8% of variants one tier more conservatively (Likely Pathogenic to VUS, or VUS to Likely Benign); the confident Pathogenic and Benign tiers are unchanged, so the shift only ever moves toward uncertainty, never toward a more confident pathogenic call. A rare missense supported only by a strong computational score plus PM2 now classifies as VUS rather than Likely Pathogenic. The point engine (`score_points`, `classify_by_points`, `combine_evidence`) accepts an optional `strength_overrides` mapping so a caller can substitute a different weight for a specific criterion, for example a gene-specific VCEP specification; the weight applied to any result is therefore traceable to either the documented default map or an explicit per-call override.

## [1.0.2] - 2026-10-07

### Changed

- **Batch annotation iterates join hits as columns, not row Series**: the variant-to-gene-model join produces roughly twenty hits per variant, and the three batch annotation methods (`assign_batch`, `gene_names_batch`, `cds_overlaps_batch`) now read each hit column once as an array rather than constructing a pandas Series per hit row. Annotation calls are byte-identical to the prior path, verified on 3,000 eRepo variants, and a scaling guard test fails if per-row iteration returns. On a 2,000-variant batch the annotation stage drops from 5.6s to 1.8s.
- **Splice-site detection resolves the whole batch in one interval join**: the pyranges consequence index evaluates the donor and acceptor windows for a batch through a single join against the exon model rather than rescanning exon windows per variant, so the cost scales with the join rather than with variants times exon boundaries. Splice-site calls are unchanged.

### Fixed

- **Confirmed-absent gnomAD results are cached on the global-AF path**: when a successful remote tabix query finds no record for a variant, that confirmed absence is now stored in a dedicated `remote_score_absences` table and served as a cache hit on later runs, instead of re-querying the remote server every time. This brings the scalar global-frequency path in line with the per-population path, which already cached confirmed absences. The absence is recorded only on a successful query: a transient read failure is never stored as an absence, so an unreachable variant is re-queried rather than pinned, preserving clinical reproducibility under `--remote-cache-ttl -1`. On a cohort enriched for rare variants (where most variants are genuinely absent from gnomAD), a fully warmed re-run issues zero network fetches and completes in seconds rather than tens of minutes.

## [1.0.1] - 2026-10-05

### Fixed

- **Reference-cache compatibility across backend upgrades**: the on-disk cache for parsed reference data (notably the GENCODE gene-model used for consequence assignment) now stamps and checks the versions of its serialization-backend libraries (pandas, pyranges, polars) alongside the vartriage version, Python version, and source mtime it already validated. A cache written under one backend version is rejected and transparently rebuilt rather than deserialized into an object a newer backend mishandles. No behaviour change when the cache is fresh or absent.
- **Reference-cache namespacing per backend**: the pyranges consequence backend and the pure-Python interval-tree backend serialize incompatible payloads but previously shared one `.vartriage.cache` filename per source, so whichever ran last could leave a cache the other could not read. Each backend now tags its cache file, so both can coexist for the same source and switching backends between runs no longer corrupts the read path.
- **Vectorized consequence path degrades instead of aborting**: if the pyranges vectorized overlap raises at run time, the affected batch now falls back to the pure-Python consequence annotator (same rules, same result) for that batch rather than failing the whole classification run. Makes the optional accelerated path (`vartriage[accelerated]`) robust to backend hiccups.

## [1.0.0] - 2026-10-04

### Added

- **Quantified full-genome accuracy validation**: v1.0.0 is the first release with release-grade accuracy figures measured against an expert-curated truth set of 18,166 pinned-ClinVar variants (12,545 Pathogenic/Likely Pathogenic, 5,621 Benign/Likely Benign) on GRCh38. On the Pathogenic/Likely Pathogenic call the classifier reaches a PPV of 0.999 (95% CI [0.997, 0.999], n=8,062) with specificity 0.990 (95% CI [0.982, 0.994]); pathogenic sensitivity is 0.642 (95% CI [0.633, 0.650]). The thresholds and their interpretation were pre-registered before any figure existed. Judged against that rule, v1.0.0 is a research-grade computational-triage tool: the PPV lower bound clears the clinical bar, while sensitivity below 0.70 keeps it short of clinical-grade. Full detail, coverage boundaries, and the path to clinical-grade are in the validation guide (docs/validation.md).
- **Remote gnomAD per-population frequency cache**: the ancestry-aware population lookup backing BA1, BS1, BS2 and PM2 is now cached on disk with the same TTL and clinical-pinning semantics as the scalar score cache, storing each variant's global and per-population allele frequencies and homozygote count. The first run over a cohort populates and pins the cache; subsequent runs read from it rather than re-querying the remote server. Results persist per query-group, so an interrupted run resumes from the last completed group.
- **Benchmark runner and truth-set builder**: `vartriage/validation/benchmark.py` computes PPV, sensitivity, specificity, NPV, Cohen's kappa and a five-class confusion matrix, each binomial metric with a Wilson confidence interval; `scripts/build_truth_set.py` builds the normalized truth set deterministically from a pinned ClinVar release.

### Changed

- **Remote tabix queries are robust to transient failures**: a remote gnomAD range query now treats a transient read failure (a timeout, a socket error, or a truncated block) as a retryable event and degrades to no frequency for that one range after exhausting retries, and the index open is bounded by a connect timeout. A single stalled or failed range read can no longer abort a genome-wide run.

### Internal

- The test suite redirects its temporary base to a filesystem that can host a WAL SQLite database when the inherited `TMPDIR` cannot, so cache-backed tests exercise the code rather than the environment's filesystem limits.

## [0.19.0] - 2026-10-03

### Added

- **BS2 evaluator (observed in healthy controls)**: the classifier now fires BS2 at Strong benign strength when a variant is observed homozygous in gnomAD (homozygote count above zero) and the gene is associated with a dominant disorder in the gene-disease knowledge base. A homozygous observation of a dominant-pathogenic candidate in a healthy-control database is strong evidence against pathogenicity. BS2 does not fire for recessive disorders, where homozygous carriers are expected, and is applicable only when a dominant association is known. Homozygote counts are read from the gnomAD `nhomalt` / `AC_Hom` field; when a dominant gene lacks that count, `gnomAD_homozygotes` is recorded as a missing source.
- **PP5 strength tracks ClinVar review status**: when the ClinVar reference supplies a review-status column, a Pathogenic assertion reviewed by an expert panel contributes PP5 at Strong (PP5_Strong), while single-submitter and multiple-submitter assertions contribute PP5 at Supporting, and an assertion with no criteria or with conflicting interpretations does not contribute PP5. A reference in the basic format without a review-status column fires PP5 at Supporting for every Pathogenic assertion, matching prior behavior. `PP5_Strong` is a new evidence tag scored at the Strong tier by the SVI point engine.
- **Disease-specific frequency thresholds for PM2, BA1, and BS1**: with disease-aware thresholds enabled, the benign frequency gates are selected per variant from the gene's inheritance mode. A dominant disorder uses stricter thresholds (BA1 at 0.001, BS1 at 0.0003, PM2 at 0.00001) than a recessive one (BA1 at 0.05, BS1 at 0.01, PM2 at 0.0001). A gene with no known inheritance mode, or a run with the feature disabled, uses the fixed defaults, so existing output is unchanged until a disease context is supplied.

### Changed

- **PVS1 is downgraded to Strong for variants that escape nonsense-mediated decay**: when the transcript CDS structure is available, a Very Strong PVS1 for a nonsense or frameshift variant becomes Strong (PVS1_Strong) if the variant falls in the last exon, within 50 nt of the final exon-exon junction, or in a single-exon gene, because such a truncating variant may still produce a partially functional protein. The transcript structure is derived from the GTF annotation already loaded for consequence calling, so no new reference file is required. The downgrade only ever lowers strength and never affects a non-null variant; when no transcript structure is available the strength is unchanged and `transcript_structure` is recorded as a missing source for a Very Strong PVS1.
- **PVS1 without gene-constraint data resolves to Strong rather than Very Strong**: a null variant whose gene has no pLI constraint record is assigned PVS1 at Strong, since loss of function cannot be confirmed as the disease mechanism from absence of data. The gene-list and pLI routes to Very Strong are unchanged. (Documentation for this behavior, shipped in the 0.17.x line, is corrected in this release.)
- **The trio inheritance filter recognizes consanguineous recessive transmission**: a homozygous-recessive variant in the proband now classifies as recessive when at least one parent is heterozygous and the other parent is heterozygous, homozygous-alt, or unavailable, rather than requiring both parents heterozygous. A parent confirmed homozygous-reference still rejects the call.
- **The trio inheritance filter integrates gene-disease inheritance mode**: when a gene-inheritance map is supplied, inheritance calls incompatible with the gene's expected mode are dropped — a dominant-only gene keeps dominant and de novo calls, a recessive gene keeps recessive and compound-het calls, an X-linked gene keeps X-linked calls. A gene absent from the map, or no map at all, leaves all patterns in place.

### Internal

- `AnnotatedVariant` carries an optional `clinvar_review_status`; `PopulationFrequencies` carries an optional `hom_count`. The annotation engine populates both when the backend exposes them, through optional backend methods that leave existing backends unchanged.

## [0.18.5] - 2026-09-21

### Changed

- **Structural-variant classification thresholds are calibrated to the evidence scale**: the copy-number classifier maps its accumulated ClinGen Section 1-4 evidence score to the five-tier verdict at thresholds that match the additive strength of the evidence lines it evaluates (a strong line contributes about 0.45, moderate 0.25, supporting 0.10). Pathogenic is reached by two independent strong lines, Likely Pathogenic by one; the benign side is symmetric, so one strong benign line reaches Likely Benign and two reach Benign. This makes every tier, including the benign tiers, reachable from evidence the pipeline accumulates.
- **A clearly common structural variant is strong benign evidence on its own**: a gnomAD-SV population frequency at or above 5 percent now contributes a strong benign score line, enough to reach Likely Benign without any other evidence, and enough to reach Benign when combined with a benign-region overlap. The 1 percent, 0.5 percent, and 0.1 percent bands are unchanged.
- **Missing structural-variant annotation resolves to neutral evidence**: an SV with no gnomAD-SV frequency match now scores neutral for the frequency component rather than the maximum pathogenic-direction value, and a gene overlap with no ClinGen dosage record scores neutral rather than a partial-pathogenic default. Absence of a lookup result is treated as absence of evidence, not as evidence of rarity or dosage sensitivity, matching the point-variant path.


## [0.18.4] - 2026-09-20

### Performance

- **Splice-site consequence check is vectorized over exons**: the pyranges consequence index evaluates the donor and acceptor splice-site windows as a NumPy boolean mask across a chromosome's exon boundaries, rather than iterating exon rows in Python once per variant. Annotation cost stays flat as exon count grows; a full chr22 run that previously took over an hour now completes in minutes, with identical splice-site calls.

## [0.18.3] - 2026-09-18

### Added

- **ClinGen SVI Bayesian point engine** (`vartriage.classification.points`): a pure scoring function that assigns each ACMG evidence criterion a signed point value by strength (Supporting 1, Moderate 2, Strong 4, Very Strong 8; benign criteria negated), sums them, and maps the total through the Tavtigian threshold ladder (Pathogenic at 10, Likely Pathogenic 6 to 9, Likely Benign minus 6 to minus 1, Benign at minus 7), with BA1 as a stand-alone Benign override. `combine_evidence` delegates to this engine.
- **PP3_Strong for high-confidence missense (REVEL > 0.932)**: the PP3 computational-evidence ladder now escalates to Strong at the ClinGen-calibrated REVEL threshold of 0.932 (Pejaver et al. 2022), above the existing Moderate (> 0.773) and Supporting (> 0.644) tiers. Under the SVI point system a missense variant absent from gnomAD (PM2, Moderate) with a REVEL score above 0.932 (PP3_Strong) now reaches Likely Pathogenic on computational and frequency evidence alone, which the Moderate ceiling could not express.
- **Tri-state lookup resolution type** (`vartriage.models.Resolution`): a value resolved from an external source (allele frequency, CADD score, gene constraint) now carries one of three states, `FOUND`, `CONFIRMED_ABSENT`, or `LOOKUP_FAILED`, so a source that was consulted and returned nothing is distinguishable from a source that could not be consulted. The type is additive; existing lookups are unchanged until later work routes them through it.

### Changed

- **Evidence combining uses the ClinGen SVI point system**: `combine_evidence` now sums the signed points for a variant's evidence tags and maps the total through the Tavtigian threshold ladder, replacing the combinatorial rule table. Opposing evidence resolves by arithmetic (a pathogenic and a benign criterion net to their difference) rather than by forcing VUS whenever both signs are present; `has_conflicting_evidence` remains as a reporting-only annotation. This corrects tier assignments the rule table produced, most notably that two Moderate criteria sum to 4 points and classify as VUS rather than Likely Pathogenic, and that a single Very Strong criterion (8 points) reaches Likely Pathogenic. Across the 1,023 pathogenic-side tag combinations, 31 percent change tier under the point system.
- **PM2 requires consulted population data**: the "absent from or rare in controls" criterion now fires only when the population database was consulted, either an observed allele frequency below the rarity threshold in every available population, or a confirmed gnomAD miss recorded during annotation. A variant with no frequency data and no record of a completed lookup is treated as missing data rather than as evidence of rarity.
- **PVS1 strength reflects the loss-of-function mechanism evidence**: a null variant (nonsense or frameshift) reaches Very Strong only when loss of function is an established mechanism for the gene, shown by membership of a supplied LoF gene list or by gnomAD constraint (pLI greater than 0.9). When no such evidence is available the mechanism is unknown, and the criterion fires at Strong rather than Very Strong. The gene-list and constraint routes to Very Strong are unchanged.
- **BP4 has a CADD fallback for missense variants**: when a missense variant carries no REVEL score, a low CADD Phred (below 10) now supports BP4, mirroring the CADD path already used for other consequence classes and the SpliceAI fallback the pathogenic PP3 criterion uses. A missense variant with neither REVEL nor CADD records REVEL as a missing source. The REVEL-driven BP4 and BP4_Moderate calls are unchanged and still take precedence when REVEL is present.
- **Coding single-base variants are classified from their resolved codon**: a substitution inside a coding region is refined to NONSENSE (stop gained), STOP_LOSS (stop removed), or SYNONYMOUS (same amino acid) using the codon the annotation engine resolves, instead of the interval backend's base "coding SNV maps to missense" call. The refinement runs at the engine level, so the pyranges and pure-Python backends now return the same amino-acid-level consequence for the same variant. Variants whose codon cannot be resolved keep their base call.
- **Multi-allelic records are split into one variant per ALT**: a VCF line carrying several comma-separated ALT alleles now yields one variant per allele, each sharing the record's CHROM, POS, REF, QUAL, FILTER, and INFO, so every alternate allele is triaged instead of only the first.
- **ClinVar significance parsing handles compound and qualified terms**: significance strings are normalized (whitespace, case) and parsed for compound assertions joined by "/" or "|" (the more clinically significant component wins), a trailing qualifier after a comma, and the "Conflicting interpretations of pathogenicity" category (treated as uncertain). A recognized assertion such as "Pathogenic/Likely pathogenic" is no longer discarded as unknown. Both the pure-Python and polars ClinVar loaders share one parser.
- **Per-population gnomAD frequencies are threaded through annotation**: when the frequency backend can return ancestry-group frequencies, the annotation engine now populates the variant's per-population frequencies (the global AF plus each `AF_<pop>`) rather than only the single global number. BA1, BS1, and PM2 can then reason about a variant that is common in one ancestry but globally rare. Backends that expose only the global lookup are unchanged and leave the per-population frequencies unset.
- **Remote score cache is isolated by reference build, version, and dataset**: cached gnomAD and CADD scores are now keyed by a source id derived from the resolved preset (which encodes build, version, and dataset kind, for example `gnomad-genomes-v4-grch38`) or, for a raw URL, a stable hash of that URL. A GRCh37 run and a GRCh38 run, or an exomes run and a genomes run, no longer share cache rows.
- **Installed bundles are checksum-verified on load**: when a bundle manifest records a checksum for its transformed file, the on-disk file is verified before the pipeline uses it and a mismatch raises rather than being used silently. A manifest with no recorded checksum skips verification unchanged.
- **Knowledge-library loaders validate their TSV header on load**: the OMIM, HPO, ClinGen validity, actionability, and gnomAD constraint loaders now check that their required columns are present and raise an error naming the file and the missing columns, instead of a renamed or missing column loading zero rows with only an informational log.
- **QC warns instead of passing when a metric cannot be evaluated**: a sample with no genotype calls (the het/hom ratio) or no indels (the ins/del ratio) is now reported as a warning rather than a pass, so an empty or sites-only input no longer clears strict QC on those axes silently.
- **Cohort config rejects the singleton recurrence inversion**: `include_singletons=True` with `min_recurrence` greater than 2 is refused, because it would keep variants seen in one sample while dropping variants seen in two. Use `include_singletons=False`, or a `min_recurrence` of 1 or 2.
- **Mitochondrial routing recognizes chrMT and the RefSeq mtDNA accession**: the mitochondrial check now matches the "chr" prefix as a literal and recognizes chrM, chrMT, MT, M, and NC_012920, so mtDNA is routed to the mitochondrial classifier and an unrelated contig is not misrouted.
- **Heteroplasmy data is available in the default mitochondrial run**: per-sample allele-depth and allele-fraction fields are now extracted whenever mitochondrial analysis is active, not only when an inheritance or single-sample selection is configured, so the mitochondrial classifier's heteroplasmy axis is populated in the common single-sample run.

### Fixed

- **A maternal no-call no longer produces a de novo mtDNA call**: maternal inheritance now carries the three-state parental genotype, so an all-missing maternal genotype resolves to unknown rather than being read as absence. A de novo call requires a confirmed reference genotype in the mother.
- **A systematic client error trips the API circuit breaker**: a non-retryable 4xx response (a revoked key, a moved endpoint, a schema mismatch) now records a circuit-breaker failure instead of a success, so a run of them opens the breaker rather than leaving a misconfigured upstream looking healthy while every call fails. Successful (2xx and 3xx) responses still reset the breaker as before.
- **INFO extraction tolerates a single malformed field**: reading a per-record INFO field whose stored value is inconsistent with the VCF header (which pysam signals by raising) now skips that one field instead of dropping the record's entire INFO dictionary, so the remaining INFO fields are preserved.
- **SV parser tolerates VCFs that declare only the INFO fields they use**: the structural variant parser probes caller-specific END/SVLEN/copy-number/mate fields (END2, CHR2_POS, INSLEN, HOMLEN, CN, ...) to support multiple SV callers. It now checks the VCF header before reading each field, so a file that declares only standard fields parses cleanly instead of aborting. This matches pysam 0.24's behaviour of raising on access to an undeclared INFO key.

### Performance

- **gnomAD absence is cached across runs**: when the gnomAD GraphQL API reports a variant as absent (a "Variant not found" response), the remote client now records that absence in the response cache alongside frequency hits. A repeated lookup for an absent variant is served from the cache instead of issuing a fresh rate-limited request, so a validation pass over tens of thousands of variants pays the per-request cost once rather than on every run. Other GraphQL errors (rate limit, timeout, schema drift) remain uncached and are retried on the next run.


## [0.18.2] - 2026-09-15

### Added

- **Per-population gnomAD allele frequencies (remote backend)**: `RemoteTabixGnomAD.lookup_batch_populations` returns the global `AF` plus each ancestry-group subfield (`AF_afr`, `AF_amr`, `AF_asj`, `AF_eas`, `AF_fin`, `AF_nfe`, `AF_sas`) for a batch of variants, indexed per alternate allele on multi-allelic records. Missing or `.`-valued subfields are omitted from the returned map rather than read as zero. The existing global-only `lookup_batch` and its `FrequencyDatabase` contract are unchanged.

### Fixed

- **SV report version field**: the structural variant JSON report stamps the installed package version, read from `vartriage.__version__` at write time, so the recorded version tracks the release that produced the report.

## [0.18.1] - 2026-09-14

### Performance

- **Logarithmic gene-model overlap and splice-site checks**: the pure-Python interval index answers each overlap query through a max-end segment tree over the start-sorted intervals, visiting only the candidate prefix and pruning subtrees whose maximum end falls at or below the query start (O(log n + k) per query). Splice-site membership is resolved by binary search over precomputed 4 bp donor/acceptor windows rather than a per-call scan of every exon boundary. Annotation now scales with the variant count instead of variants times features; GIAB HG002 chr22 (50,284 variants) drops from tens of minutes to ~20-27 s on the in-memory backend with byte-identical classification output. The segment tree is rebuilt transparently when a chromosome index is restored from an older on-disk cache.

### Added

- **gnomAD genomes remote preset** (`gnomad-genomes-v4-grch38`): named remote-tabix preset for the public gnomAD genomes v4.1.1 per-chromosome VCFs, alongside the existing exomes preset. Query the genomes release by name via `--gnomad-remote gnomad-genomes-v4-grch38` or `RemoteTabixConfig(gnomad_remote_url=...)` over HTTP byte-range. Returns the global allele frequency; per-population subfields are not yet parsed by the remote backend.

## [0.18.0] - 2026-08-27

### Added

- **VCF quality control** (`vartriage/qc/`): pre-flight sample QC computed in a single streaming pass before annotation. Metrics: Ti/Tv ratio, het/hom ratio, total variant count, ins/del ratio, and per-chromosome counts. Each metric is validated against assay-specific ranges (`wgs`, `wes`, `panel`) and reported as PASS, WARN, or FAIL with an overall verdict.
- **`vartriage qc` subcommand**: standalone QC-only mode with no annotation. Supports `--sample`, `--assay-type`, `--output-json`, `--strict`, `--expected-titv`, and `--expected-het-hom`.
- **QC pipeline gate**: `--strict-qc` halts the pipeline with exit code 3 when any metric reaches FAIL, before annotation runs. `--skip-qc` bypasses QC. `--assay-type` selects the threshold preset. `--expected-titv` and `--expected-het-hom` override warn-level ranges.
- **QCConfig**: new config dataclass with startup validation and a `[qc]` TOML section (`~/.vartriage/config.toml`) for threshold overrides. CLI values take precedence over TOML.
- **PipelineConfig.qc**: new field wiring QC into `Pipeline.run()`. The QC report is exposed via the `Pipeline.qc_report` property.
- **QC computation uses no additional dependencies**: counts are basic arithmetic over variant records; no scipy or numpy required for the QC pass.
- **Sample Quality Control section in clinical reports**: `clinical-html`, `clinical-pdf`, and `clinical-docx` now render the QC metric table under the executive summary. A WARN or FAIL verdict also adds a note to the limitations section.

### Fixed

- **Clinical PDF dependencies**: the `clinical` and `all` extras require `weasyprint>=69.0,<71.0` with `pydyf>=0.11,<0.13`. This pairing carries the WeasyPrint SSRF hardening for the URL fetcher (CVE-2025-68616, addressed in 69.0) and keeps `write_pdf` compatible with the matching pydyf API. The lockfile resolves WeasyPrint to 70.0.

### Notes

- QC edge cases are handled without false failures: a VCF with no indels or no genotype calls reports the affected ratio but does not count it against the verdict. Single-sample VCFs auto-detect the sample for het/hom.

## [0.17.5] - 2026-08-25

### Added

- **SpliceAI SQLite backend** (`--spliceai-db`): query precomputed delta scores directly from the OpenCRAVAT SQLite database (1.7 GB, all chromosomes). Eliminates the need to pre-filter scores into per-analysis TSV files. Returns max(ds_ag, ds_al, ds_dg, ds_dl) per variant. Mutually exclusive with `--spliceai-scores` (TSV).
- **PrioritizationConfig.spliceai_db_path**: new field with mutual exclusion validation against `spliceai_scores_path`.
- **SpliceAISQLiteLoader** class (`vartriage/prioritization/spliceai_db.py`): read-only connection, chromosome normalization, batch lookups grouped by chromosome, context manager protocol.

### Fixed

- **Remote tabix timeout enforcement**: `pysam.TabixFile.fetch()` previously blocked indefinitely on stalled S3 connections (gnomAD). Now wrapped in a `ThreadPoolExecutor` with `future.result(timeout=read_timeout)`. TimeoutError triggers retry with backoff and records circuit breaker failures. Prevents the 6+ hour hang observed during eRepo validation.

### Validation Results

eRepo (21,506 classified variants, SpliceAI SQLite + remote gnomAD):

| Metric | v0.17.3 (no SpliceAI) | v0.17.5 (SpliceAI SQLite) |
| -------- | ------------------------ | --------------------------- |
| Pathogenic sensitivity | 65.6% | 70.5% |
| Splice-site sensitivity | 9.8% | 55.9% |
| Pathogenic PPV | 99.2% | 99.2% |
| Missense sensitivity | 46.9% | 46.9% |
| Frameshift sensitivity | 99.7% | 99.7% |

## [0.17.4] - 2026-08-24

### Changed

- **README**: updated criteria count from 10 to 13+ (PM1, PM4, BS2, PVS1_Strong added). Updated benchmark table to v0.17.2 GIAB numbers (50,284 variants, 26s, 670 MB). Added validation summary table with eRepo results. Added known limitations section documenting splice sensitivity gap and missing benign criteria.
- **docs/pipeline-stages.md**: pipeline flow diagram now includes GeneKnowledgeAnnotator and PhenotypeBoost stages. ACMG section updated with PM1, PM4, BS2, PVS1_Strong criteria. Combining rules updated to reflect Bayesian-adapted LP rules (2M=LP, 1M+4Sup=LP). BA1 standalone override documented.
- **docs/architecture.md**: package tree updated with mito/ (v0.15.0), remote/ (v0.16.0), data/knowledge/, and data/mito/ directories.
- **docs/tutorial.md**: pipeline flow shows optional GeneKnowledgeAnnotator and PhenotypeBoost stages. Example JSON output uses `prioritization_score` as primary ranking field; `composite_rank` marked deprecated.
- **docs/configuration.md**: PipelineConfig table includes `mito` and `remote` fields. Added full MitoConfig and RemoteTabixConfig documentation sections.- **docs/validation.md**: renamed from "GIAB Validation" to "Validation". Added summary table. Added complete ClinVar eRepo validation section with stratified metrics, interpretation, tool comparison, and provenance.
- **docs/examples/README.md**: added sections 13 (mitochondrial, v0.15.0) and 14 (remote tabix, v0.16.0). Updated sample output file descriptions to document `prioritization_score`.
- **docs/examples/sample_pipeline_output.json**: added `prioritization_score` field. Updated evidence tags (PM1, BS1, BP4, BA1, BP7) and classifications (Likely_Benign, Benign) to reflect current criteria.
- **docs/examples/sample_pipeline_output.csv**: added `prioritization_score` column. Same tag and classification updates.

## [0.17.3] - 2026-08-23

### Fixed

- **PM2 fires on absent-from-gnomAD variants**: previously, variants absent from gnomAD (AF=None) were treated as "data unavailable" and PM2 was withheld. Per ACMG/AMP 2015, "absent from controls" satisfies PM2. With gnomAD v4.1.1 covering 730K+ exomes, absence is strong evidence of rarity. This fix improved eRepo pathogenic sensitivity from 17.6% to 65.6%.
- **BA1 standalone override**: BA1 (AF > 5%) now returns Benign unconditionally before conflict detection, per ACMG Table 5. Previously, BA1 + any pathogenic tag produced VUS (conflicting evidence).

### Added

- **Bayesian-adapted LP rules** (Tavtigian et al. 2018): 2 Moderate = Likely Pathogenic, 1 Moderate + 4 Supporting = Likely Pathogenic. These are standard ClinGen-accepted extensions.
- **eRepo validation script** (`scripts/validate_erepo.py`): end-to-end ClinGen Expert Panel concordance validation. Extracts expert-panel variants from ClinVar, filters REVEL, runs the pipeline, reports sensitivity/PPV/per-consequence metrics.
- **GTF annotation pickle caching**: first GTF load parses the file (~70s); subsequent loads deserialize the cache (~2s). Cache validated by source file mtime and size.
- **REVEL cache fingerprint validation**: filtered REVEL file is only reused when a SHA-256 sidecar matches the current variant set and REVEL source mtime.

### Validation Results

eRepo (21,928 input variants, 21,614 classified after filtering, gnomAD v4.1.1 remote):

| Metric | Value |
| -------- | ------- |
| Pathogenic sensitivity | 65.6% |
| Pathogenic PPV | 99.2% |
| Frameshift sensitivity | 99.7% |
| In-frame deletion | 99.1% |
| In-frame insertion | 100% |
| Missense sensitivity | 46.9% |
| Splice-site sensitivity | 9.8% |
| Benign sensitivity | 6.0% |

## [0.17.2] - 2026-08-21

### Changed

- **70x performance improvement**: replaced polars per-batch DataFrame joins (O(n*m) per batch) with pre-materialized Python dict lookups (O(1) per variant) for gnomAD and ClinVar annotation backends. chr22 (50,284 variants) now completes in ~26s, down from 30+ minutes.
- **Pickle caching for reference data**: gnomAD and ClinVar DataFrames are serialized to disk on first load; subsequent runs skip TSV parsing entirely (~0.3s load from cache vs ~30s parse).

### Fixed

- **PyPI publishing**: versions 0.10.0-0.17.1 were never published to PyPI due to version mismatch between pyproject.toml and git tags. Fixed version management and added CI gate (tests must pass before publish).

## [0.17.1] - 2026-08-15

### Fixed

- **BP4 no longer fires for in-frame indels**: IN_FRAME_INSERTION and IN_FRAME_DELETION are now excluded from BP4 computational benign evidence. These variants fire PM4 (moderate pathogenic); awarding BP4 simultaneously created logically contradictory evidence and an incorrect conflicting-evidence VUS.

## [0.17.0] - 2026-08-15

### Added

- **PVS1 LoF constraint gating**: PVS1 strength now depends on whether loss-of-function is the established disease mechanism. Genes with pLI > 0.9 get PVS1 at Very Strong; genes with pLI < 0.9 get PVS1_Strong (Strong). An optional `lof_gene_list` parameter allows labs to curate an explicit gene list.
- **PM1 evaluator**: fires for missense variants in genes with gnomAD missense constraint (mis_z > 3.09), indicating functional domain intolerance.
- **PM4 evaluator**: fires for in-frame insertions, in-frame deletions, and stop-loss variants.
- **`STOP_LOSS`** consequence type added to `FunctionalConsequence` enum.
- **`PVS1_STRONG`** evidence tag with Strong strength for downgraded PVS1 in LoF-tolerant genes.
- **`has_conflicting_evidence`** field on `ClassifiedVariant`: True when both pathogenic and benign tags are present. Distinguishes "VUS due to insufficient evidence" from "VUS due to conflicting evidence."
- **`2 VS = Pathogenic`** combining rule per ACMG 2015 Table 5.
- **Limitations documentation**: `docs/acmg-criteria.md` now includes an explicit table of evaluated vs. placeholder criteria, documented limitations (PVS1 scope, multiallelic handling, genome build, haplogroup context, PP5 model).

### Changed

- **CADD normalization unified**: `compute_prioritization_score` now divides by 99.0 (matching `normalize_cadd_scores`) instead of the previous inconsistent 60.0. Variants with CADD Phred 35 now get a prioritization score of 0.354 (was 0.583). This may change relative rankings for variants where CADD is the only available score.
- **Mitochondrial Rule 4**: now requires MITOMAP `confirmed` status for Likely Pathogenic classification. Previously, any MITOMAP entry (including unconfirmed reports) triggered LP. Unconfirmed entries now classify as VUS with a reason noting "requires validation."
- `ACMGClassifier` constructor accepts optional `lof_gene_list: frozenset[str]` parameter.
- `_assign_tags` now evaluates PM1 and PM4 in addition to existing criteria.

### Migration Notes

- **Breaking for CADD-dependent rankings**: variants scored primarily by CADD will shift in prioritization order. Re-run existing analyses to see the impact. Classification (ACMG tiers) is not affected since CADD drives PP3/BP4 via REVEL thresholds, not directly.
- **PVS1 strength change**: variants in genes with pLI < 0.9 that previously received PVS1 (Very Strong) now receive PVS1_Strong (Strong). This may downgrade some variants from Pathogenic to Likely Pathogenic when PVS1 was the only very-strong evidence. Users who don't provide gene-disease linkage data (no `--knowledge-dir` or bundles) see no change (benefit of the doubt applies).
- **Mito LP reclassification**: variants previously classified LP based on unconfirmed MITOMAP entries are now VUS.

## [0.16.0] - 2026-08-14

### Added

- **Remote tabix CADD backend**: query CADD Phred scores from the 80+ GB pre-scored file via HTTP byte-range requests using `pysam.TabixFile`. No local download required. Activate with `--cadd-remote cadd-v1.7-grch38` or pass a full URL.
- **Remote tabix gnomAD backend**: query gnomAD allele frequencies from per-chromosome tabix-indexed VCFs hosted on public cloud storage. Activate with `--gnomad-remote gnomad-exomes-v4-grch38`.
- **Named presets**: 4 bundled presets (`cadd-v1.7-grch38`, `cadd-v1.7-grch37`, `cadd-v1.7-indels-grch38`, `gnomad-exomes-v4-grch38`) so users don't need to memorize download URLs. List with `vartriage remote list-presets`.
- **Score cache** (`~/.vartriage/remote_cache.db`): SQLite cache stores fetched scores locally with configurable TTL (default 30 days). Pinned mode (`--remote-cache-ttl -1`) for clinical reproducibility.
- **Batch query optimization**: variants within 10 kb on the same chromosome are grouped into a single range query, reducing HTTP round-trips for gene panels and WGS.
- **Circuit breaker**: after 5 consecutive network failures within 60 seconds, remote queries are disabled for the remainder of the run. The pipeline continues with scores marked as unavailable rather than crashing.
- **CLI flags**: `--cadd-remote`, `--gnomad-remote`, `--remote-cache-ttl`.
- **`vartriage remote list-presets`** subcommand: displays all named presets with source, genome build, and description.
- **Priority rules**: local file (`--cadd-scores`) always takes precedence over remote tabix (`--cadd-remote`), which takes precedence over REST API (`--mode api`).
- **`RemoteTabixConfig`** dataclass: configures URLs, cache path/TTL, connect/read timeouts, retry count, and batch window size.
- **User guide**: `docs/remote-tabix.md` with CLI examples, Python API, caching details, and configuration reference.

### Changed

- `AnnotationConfig.gnomad_path` is now optional (`Path | None`). When `None` and remote gnomAD is configured, the pipeline injects the remote backend automatically.
- `AnnotationEngine` gained `set_frequency_db()` and `has_frequency_db` for runtime backend injection.
- `PrioritizationEngine` accepts an optional `remote_config` parameter. When no local CADD file is available, it uses `RemoteTabixCADD` for batch lookups.
- `PipelineConfig` gained a `remote: RemoteTabixConfig | None` field.

### Performance Targets

| Workload            | Variants | Target (cold cache) | Target (warm cache) |
| ------------------- | -------- | ------------------- | ------------------- |
| Gene panel          | 500      | < 30 seconds        | < 5 seconds         |
| chr22 WGS           | 42,000   | < 10 minutes        | < 10 seconds        |

### Migration Notes

- No existing CLI flags or config fields changed behavior. Users who don't specify `--cadd-remote` or `--gnomad-remote` see zero difference.
- No new pip dependencies. `pysam` already supports remote tabix URLs via HTSlib's libcurl integration. Cache uses stdlib `sqlite3`.

## [0.15.0] - 2026-08-07

### Added

- **Mitochondrial variant support**: automatic detection and classification of chrM/MT variants using mtDNA-specific criteria separate from the nuclear ACMG/AMP 2015 framework.
- **Mitochondrial genetic code**: vertebrate mitochondrial codon table (4 differences from standard). CodonResolver auto-selects the correct table based on chromosome.
- **Heteroplasmy extraction**: computes alternate allele fraction from AD or AF fields with 5-level classification (homoplasmic/high/moderate/low/sub-threshold).
- **MITOMAP database**: bundled pathogenic mutations (~60 entries) with disease association and confirmation status lookups.
- **HelixMTdb frequency**: bundled population allele frequencies (~125 entries) for distinguishing haplogroup markers from rare variants.
- **MT gene map**: all 37 mitochondrial genes with coordinate-based annotation (protein_coding/tRNA/rRNA/control_region/intergenic).
- **MitochondrialClassifier**: rule-based classification (Pathogenic/Likely Pathogenic/VUS/Likely Benign/Benign) using MITOMAP confirmation, heteroplasmy level, and population frequency.
- **Maternal inheritance check**: when trio data is available, verifies maternal transmission and flags potential de novo mtDNA mutations.
- **CLI flags**: `--skip-mito` to bypass mitochondrial analysis, `--mt-min-heteroplasmy` to set the reporting threshold (default 1.0%).
- **JSON/CSV output**: mitochondrial findings section with heteroplasmy_level, mitomap_disease, mt_classification, and gene context fields.
- **Clinical report**: "Mitochondrial Findings" section with variant table and methodology note about mtDNA-specific criteria.
- **Data update scripts**: `scripts/download_mitomap.py` and `scripts/download_helixmtdb.py` for refreshing bundled reference data.

### Changed

- `Pipeline.run()` now splits chrM/MT variants to a dedicated MitochondrialPipeline and merges results at the report stage.
- `PipelineConfig` gained a `mito` field (optional `MitoConfig`).
- VCFParser sample extraction is now enabled when mitochondrial analysis is active (needed for heteroplasmy AD field access).

## [0.14.0] - 2026-08-02

### Added

- **PS1 criterion** (Strong pathogenic): fires when a different nucleotide change at the same codon produces the same amino acid substitution as a known ClinVar Pathogenic variant. Requires a ClinVar protein index file and reference FASTA for codon resolution.
- **PM5 criterion** (Moderate pathogenic): fires when a novel missense change occurs at an amino acid position where a different pathogenic missense is established in ClinVar. Shares the same protein index as PS1.
- **PP3_Moderate** and **BP4_Moderate** evidence tags: ClinGen SVI strength-modulated computational evidence (Pejaver et al. 2022). PP3 now fires at two strength levels; BP4 fires at two strength levels.
- **gnomAD GraphQL API client** (`vartriage.api.gnomad_client.GnomADClient`): queries gnomAD v4 directly for per-population allele frequencies. Returns `PopulationFrequencies` with all 7 ancestry groups. Cached in the same SQLite database as other API responses.
- **ClinVar protein index** (`vartriage.annotation.clinvar_protein_index`): loads a TSV of ClinVar pathogenic missense variants keyed by (gene, amino acid position) for O(1) PS1/PM5 lookups.
- **`ProteinChange` dataclass** on `AnnotatedVariant`: stores resolved amino acid substitution (gene, position, ref_aa, alt_aa) from codon resolution. Enables PS1/PM5 without re-running codon analysis at classification time.

### Changed

- **PP3 threshold** updated to ClinGen-calibrated values: REVEL > 0.644 (supporting), REVEL > 0.773 (moderate). Previously used REVEL > 0.7 (supporting only).
- **BP4 threshold** updated to ClinGen-calibrated values: REVEL < 0.290 (supporting), REVEL < 0.183 (moderate). Previously used REVEL < 0.15 (supporting only).
- **Benign combining rules** now handle moderate-level benign evidence: 1 BS + 1 BM = Likely Benign, 2 BM = Likely Benign, 1 BM + 2 BP = Likely Benign.
- `ACMGClassifier` constructor accepts an optional `protein_index` parameter for PS1/PM5 evaluation.
- `EvidenceTag` enum expanded with `PS1`, `PM5`, `PP3_MODERATE`, `BP4_MODERATE` members.
- `EVIDENCE_STRENGTH_MAP` updated with strength assignments for all new tags.

### Migration Notes

- **Breaking for threshold-sensitive analyses:** variants with REVEL between 0.644-0.7 now receive PP3 (previously they didn't). Variants with REVEL between 0.15-0.290 now receive BP4 (previously they didn't). This means some variants will shift classification. Re-run existing analyses to see the impact.
- PS1/PM5 are additive: they fire only when a protein index is provided. Without it, behavior is identical to 0.13.0 (the criteria are simply omitted).
- The gnomAD API client is optional: it's available under `pip install vartriage[api]` and activates only when explicitly used.

## [0.13.0] - 2026-07-31

### Added

- **Structural variant triage pipeline** (`vartriage/structural/`): complete SV analysis from VCF parsing through ClinGen-based classification.
  - `SVParser`: streams SV records from VCF via pysam. Handles SVTYPE, END/SVLEN, CIPOS/CIEND, BND bracket notation, copy number. Supports Manta, DELLY, GATK-SV, GRIDSS, and LUMPY INFO field conventions.
  - `SVAnnotator`: determines gene overlap (whole-gene vs partial), attaches ClinGen dosage sensitivity (HI/TS scores), and matches gnomAD-SV population frequencies via reciprocal overlap.
  - `SVScorer`: composite pathogenicity score from gene impact (35%), dosage sensitivity (30%), population frequency rarity (20%), and SV size (15%).
  - `SVClassifier`: implements ACMG/ClinGen Technical Standards for CNV interpretation (Riggs et al. 2020). Evaluates Sections 1-4, maps accumulated evidence to 5-tier classification.
  - `SVTriagePipeline`: orchestrates all stages, validates config at construction, writes JSON/CSV reports.
  - `SVReportBuilder`: clinical report section with findings table, summary stats, and per-SV evidence narratives.
  - `merge_findings()`: combines SNV ClassifiedVariants + SV ClassifiedSVs into unified ranked output.
- **CLI `vartriage sv` subcommand** with `--sv-vcf`, `--min-sv-size`, `--max-sv-size`, `--sv-types`, `--dosage-sensitivity`, `--gnomad-sv`, `--pathogenic-regions`, `--benign-regions`, `--reciprocal-overlap`, `--whole-gene-threshold`, `--include-benign` flags.
- **Integrated SV mode**: `--sv-vcf` flag on the main `vartriage` command runs both SNV and SV pipelines, producing separate output files.
- **Syndrome name resolution**: pathogenic region matches return the associated syndrome name (e.g., "22q11.2 deletion syndrome") in classification output.
- **Bundled reference data**: `clingen_dosage.tsv` (54 genes), `clingen_pathogenic_regions.bed` (16 syndromes), `clingen_benign_regions.bed` (18 regions).
- **gnomAD-SV bundle**: `gnomad-sv` entry in the bundle registry for automated download.
- **Download script**: `scripts/download_clingen_dosage.py` fetches latest ClinGen dosage data from FTP.
- `SVTriageConfig` frozen dataclass with startup validation for all parameters.
- Data models: `StructuralVariant`, `AnnotatedSV`, `ScoredSV`, `ClassifiedSV`, `GeneOverlap`, `Breakpoint`.
- Enums: `SVType` (6 types), `SVConsequence` (8 levels), `SVClassification` (5 tiers), `SVEvidenceCategory` (ClinGen sections 1-5).
- 60 new unit/integration tests covering parser, annotator, frequency matching, classifier, and end-to-end 22q11.2 deletion scenario.
- `docs/structural-variants.md` user guide with CLI reference, Python API, and output format documentation.

## [0.12.0] - 2026-07-29

### Added

- **Gene-disease linkage knowledge base** (`vartriage/knowledge/`): connects variants to their clinical context via gene-level annotations from OMIM, ClinGen, HPO, and gnomAD constraint data.
  - `OMIMDatabase`: gene-disease associations with MIM numbers and inheritance modes (AD, AR, XL, XLD, XLR, MT).
  - `HPODatabase`: gene-to-HPO phenotype term mappings for overlap scoring.
  - `ClinGenValidityDB`: gene-disease validity levels (Definitive, Strong, Moderate, Limited, Disputed, Refuted).
  - `ConstraintDB`: gnomAD constraint metrics (pLI, LOEUF, mis_z) per gene.
  - `ActionabilityDB`: ClinGen actionability curations with intervention types.
  - `GeneKnowledgeRegistry`: flyweight-cached composite lookup (O(1) per gene). Owns phenotype overlap scoring internally.
  - `GeneKnowledgeAnnotator`: pipeline stage enriching variants with `GeneContext`. Filters by inheritance mode and actionability. Provides `boost_scores()` for prioritization.
  - `apply_phenotype_boost()`: stateless utility applying `score * (1 + overlap)` bounded at 2.0.
- **Phenotype-driven prioritization** (`--hpo-terms HP:0001250,HP:0001249`): computes overlap between patient HPO terms and each gene's phenotype annotations. Variants in phenotype-matching genes receive a multiplicative score boost (1.0-2.0) applied to `prioritization_score` between scoring and ACMG classification. Tier isolation preserved: boost operates within classification tiers only.
- **Inheritance mode filtering** (`--inheritance-mode AD|AR|XL|XLD|XLR|MT`): filters variants to genes matching the specified OMIM inheritance pattern. Intergenic variants and genes without OMIM data pass through unfiltered.
- **Actionability filtering** (`--flag-actionable`): when set, only variants in ClinGen-curated medically actionable genes (plus intergenic) pass through. Actionability annotation is always populated when knowledge base is active.
- **Gene context in output** (JSON and CSV): `disease_associations` (with MIM numbers and inheritance mode), `clingen_validity`, `gene_constraint` (pLI/LOEUF/mis_z), `is_actionable`, and `phenotype_match_score` fields added to classified variant output.
- **Custom knowledge directory** (`--knowledge-dir`): override the bundled data with custom pre-processed TSV files.
- **Bundled knowledge data**: pre-processed TSV files for 22 clinically relevant genes (BRCA1, BRCA2, TP53, CFTR, SCN1A, MECP2, NF2, etc.) shipped as package data.
- `KnowledgeBaseConfig` dataclass with HPO term format validation and inheritance mode validation.
- `GeneContext` dataclass attached to `AnnotatedVariant` for variant-facing gene knowledge.
- `gene_context` field on `AnnotatedVariant`.
- Spike-in validation script (`scripts/validate_affected_patient.py`): injects pathogenic NF2 variants into GIAB HG002 and validates end-to-end gene-disease linkage.
- 73 new tests: 56 unit tests for all knowledge modules + 17 clinical scenario integration tests (Dravet syndrome patient simulation).
- `docs/gene-disease-linkage.md` user guide.

### Changed

- `PipelineConfig` gains `knowledge: KnowledgeBaseConfig | None` field.
- `GeneKnowledgeAnnotator` is constructed once at `Pipeline.__init__` (not per-run) to avoid repeated TSV reloads.
- CSV `disease_associations` column now includes MIM numbers: `"Disease name [MIM:123456] (AD)"`.
- Pipeline stage order: `AnnotationEngine → [GeneFilter] → [GeneKnowledgeAnnotator] → PrioritizationEngine → [PhenotypeBoost] → ACMGClassifier`.
- Package version bumped to 0.12.0.

## [0.11.1] - 2026-07-28

### Documentation

- Document CADD score normalization: composite uses Phred/99.0, prioritization_score uses Phred/60.0, both capped at 1.0.
- Add ACMG evidence strength column (Very Strong, Moderate, Supporting, Standalone, Strong) to classification table.
- Clarify cohort parallel mode uses ThreadPoolExecutor with GIL-releasing pysam I/O.
- Add API mode Python snippet showing programmatic `APIConfig.load()` usage.

## [0.11.0] - 2026-07-19

### Added

- **Multi-sample cohort analysis** (`vartriage cohort`): process multiple VCF files together to find shared variants, compute cross-sample recurrence frequencies, and produce per-gene burden tables.
  - `CohortConfig` dataclass with validation (min 2 samples, AF threshold, recurrence threshold, parallel options).
  - `CohortAggregator`: merges classified variants by coordinate `(chrom, pos, ref, alt)` across samples. Filters by population AF before aggregation. Resolves most-severe classification and consequence when a variant appears in multiple samples.
  - `CohortStatistics`: per-gene burden (variant count, pathogenic count, penetrance), recurrence distribution, per-sample counts, classification and consequence breakdowns.
  - `CohortReportGenerator`: writes three output files per run (variants, gene burden, summary) in JSON or CSV format.
  - `CohortPipeline`: orchestrates per-sample Pipeline execution then aggregates. Supports sequential and parallel (ThreadPoolExecutor) processing modes.
- CLI subcommand `vartriage cohort` with `--manifest` (tab-separated, optional labels column) or `--vcf` (multiple paths). Options: `--min-recurrence`, `--max-af`, `--no-singletons`, `--parallel`, `--max-workers`, `--cohort-name`, `--output-format`. Accepts all standard reference file flags.
- `CohortVariant` dataclass with `cohort_frequency`, `is_singleton`, `is_universal` computed properties.
- `GeneBurden` dataclass with `penetrance` property (fraction of cohort samples affected).
- `CohortSummary` dataclass aggregating top-level cohort metrics.
- Public API exports: `CohortPipeline`, `CohortAggregator`, `CohortReportGenerator`, `CohortStatistics`, `CohortConfig`, `CohortVariant`, `CohortSummary`, `GeneBurden`.

### Changed

- Package version bumped to 0.11.0.
- `__init__.py` exports expanded with all cohort public classes.
- README updated with cohort CLI usage, Python API examples, and `CohortConfig` reference table.

## [0.10.0] - 2026-07-18

### Added

- **Zygosity model**: `Zygosity` enum (HETEROZYGOUS, HOMOZYGOUS_ALT, HEMIZYGOUS, UNKNOWN) and `zygosity` field on `AnnotatedVariant`. Ready for population from VCF FORMAT GT field.
- **Variant quality metrics**: `VariantQualityMetrics` dataclass (depth, genotype_quality, allele_balance, is_low_confidence) and `quality_metrics` field on `AnnotatedVariant`.
- **ACMG Secondary Findings (SF v3.2)**: shipped 71-gene list as package data (`vartriage/data/acmg_sf_v3.2.txt`). `SecondaryFindingsFilter` class with `is_secondary_finding()` and `split_stream()`. CLI flag `--secondary-findings`.
- **Computational-only disclaimer**: clinical reports now display a prominent banner after the header citing ACMG/AMP 2015 (Richards et al.) and stating that all findings require review by a clinical geneticist.

### Notes

- Zygosity extraction from VCF FORMAT fields and quality metrics population planned for v0.10.1 (requires VCFParser changes for FORMAT field access).
- HGVS nomenclature generation planned for v0.10.1 (requires CodonContext pipeline integration).

## [0.9.0] - 2026-07-17

### Added

- **Benign evidence criteria**: the pipeline can now classify variants as Benign or Likely Benign for the first time.
  - BA1: any gnomAD population AF > 5% = standalone Benign
  - BS1: any population AF > 1% = strong benign evidence
  - BP4: low computational predictor scores (REVEL < 0.15 for missense, CADD Phred < 10 for non-missense)
  - BP7: synonymous variant with SpliceAI < 0.1 (no splice impact)
- **Population-specific frequency model** (`PopulationFrequencies` dataclass): stores per-population gnomAD AFs (AFR, AMR, ASJ, EAS, FIN, NFE, SAS) with `max_population_af`, `any_exceeds()`, and `all_below()` helpers.
- **Updated combining rules** (ACMG Table 5): BA1 standalone = Benign, 2 BS = Benign, 1 BS + 1 BP = Likely Benign, conflicting pathogenic + benign = VUS.
- `STANDALONE` strength tier in `EvidenceStrength` enum for BA1.
- 9 new `EvidenceTag` enum members: PS1, PM1, PM4, PM5 (pathogenic, evaluators planned for v0.9.1), BA1, BS1, BS2, BP4, BP7 (benign, evaluators active).
- `has_conflicting_evidence()` helper in combining module.
- `population_frequencies` field on `AnnotatedVariant`.
- 24 unit tests for benign criteria covering positive/negative/edge cases.

### Changed

- PM2 now checks ALL population-specific frequencies below threshold (not just global AF). Falls back to global AF when per-population data is absent.
- `EVIDENCE_STRENGTH_MAP` expanded from 4 to 13 entries covering all new tags.
- `combine_evidence()` rewritten: separates pathogenic and benign evidence, detects conflicts, applies benign combining rules.
- README links converted to absolute GitHub URLs (fixes dead links on PyPI).

### Notes

- PS1, PM1, PM4, PM5 evaluators are not yet implemented (tags exist in the enum, evaluators planned for v0.9.1 when ClinVar amino acid index and functional domain data are available).
- BS2 tag exists but evaluator requires gnomAD homozygote count data not currently parsed (planned for v0.9.1).

## [0.8.0] - 2026-07-16

### Added

- **Codon-level consequence calling** (`--reference-fasta`): SNVs in CDS regions now use actual amino acid comparison instead of the positional heuristic. Requires an indexed reference FASTA. Correctly distinguishes synonymous, missense, and nonsense changes by extracting the reference codon, substituting the variant base, and translating both codons.
- **Variant normalization**: left-align and trim indels before gnomAD/ClinVar/score lookups using the reference FASTA (Tan et al. 2015 algorithm). Reduces silent lookup failures caused by representation differences between VCF callers and reference databases.
- **Prioritization score** (`prioritization_score` output field): literature-backed scoring using REVEL directly for missense (validated 0.7 threshold), SpliceAI for splice-adjacent, CADD Phred/60 for non-missense. Replaces the unvalidated 0.4/0.6 weighted average as the recommended ranking method.
- `TranscriptCDSIndex`: per-transcript CDS exon map built from GTF, enabling genomic-to-CDS position mapping for forward and reverse strand genes.
- `CodonResolver`: FASTA-backed codon extraction with split-codon-at-exon-junction handling and negative-strand reverse complement.
- `VariantNormalizer`: three-step normalization (right-trim, left-trim, left-align) with 1000-iteration safety cap.
- `compute_prioritization_score()` function in scoring module.
- Standard genetic code table (`_internal/genetic_code.py`) with `translate_codon()` and `reverse_complement()`.
- 36 unit tests covering genetic code, transcript index, normalizer, and prioritization score.
- 3 live VEP concordance integration tests (marked `@pytest.mark.slow`).

### Changed

- `ScoredVariant` now carries both `composite_rank` (legacy) and `prioritization_score` (new). Both synced via `__post_init__` when only one is set.
- JSON output includes `prioritization_score` field alongside `composite_rank`.
- `_determine_consequence()` accepts optional `codon_resolver` parameter; uses it for SNVs in CDS when available, falls back to positional heuristic without FASTA.
- `AnnotationConfig` gains `reference_fasta_path: Optional[Path]` field.
- GTF parsing now populates a `TranscriptCDSIndex` from CDS features (frame column extracted).

### Notes

- Without `--reference-fasta`, all behavior is unchanged from v0.7.0 (backward compatible).
- The positional heuristic ("SNV in CDS = Missense") remains as a fallback. To get correct consequence calling, provide the reference FASTA.
- `composite_rank` is deprecated in favor of `prioritization_score`. Both are present in output for backward compatibility. `composite_rank` will be removed in v1.0.0.

## [0.7.0] - 2026-07-14

### Added

- **API annotation mode** (`--mode api|hybrid`): query Ensembl VEP, ClinVar E-utilities, CADD, and SpliceAI via HTTP instead of local reference files. Zero-config variant triage for gene panels and exploratory analysis.
- **Ensembl VEP client**: batch POST annotation (200 variants/request) with consequence, gene symbol, gnomAD frequency, and CADD Phred extraction. VEP Sequence Ontology terms mapped to FunctionalConsequence enum across 14 severity ranks. GRCh37 and GRCh38 support.
- **ClinVar E-utilities client**: esearch + esummary lookups with clinical significance mapping, review status ranking for conflicting interpretations, and NCBI API key support for higher rate limits.
- **CADD REST API client**: position-based Phred score lookups with ref/alt allele filtering. Used as fallback when VEP's CADD plugin has no pre-computed score.
- **SpliceAI Lookup client**: max delta score extraction with consequence-based smart filtering (only queries splice-relevant variants to conserve rate limit).
- **API annotation engine**: composes VEP + ClinVar into the same `annotate()` interface as the local engine. Concurrent ClinVar lookups via ThreadPoolExecutor.
- **API score provider**: CADD score hierarchy (VEP plugin first, standalone API fallback) and SpliceAI lookups. Documents REVEL limitation (no API exists).
- **Response caching**: SQLite-backed at `~/.vartriage/api_cache.db` with configurable TTL (7 days default, 30 days for ClinVar). Pinned mode (`cache_ttl_days = -1`) for clinical reproducibility.
- **Resilience stack**: token bucket rate limiter (per-service with daily caps), circuit breaker (CLOSED/OPEN/HALF_OPEN with 60s recovery), exponential backoff retry (1s/2s/4s, max 3), Retry-After header parsing.
- **VCF-to-VEP notation converter**: handles SNVs, deletions, insertions, MNVs, complex indels, and chr prefix stripping.
- CLI flags: `--mode` (local/api/hybrid), `--api-key` (NCBI), `--no-confirm` (skip large-run prompt).
- HTTP proxy support via `HTTPS_PROXY`/`HTTP_PROXY` env vars and `[api.proxy]` TOML config.
- User-Agent header on all requests identifying vartriage version and project URL.
- `docs/api-mode.md` user guide.
- `pip install vartriage[api]` optional dependency group (httpx).

### Changed

- `PipelineConfig` accepts an optional `api` field for API backend configuration.
- `Pipeline.run()` routes to `APIAnnotationEngine` when API mode is active.
- `pyproject.toml`: added `api` and updated `all` optional dependency groups.

## [0.6.0] - 2026-07-13

### Added

- **Score bundle downloader** (`vartriage bundle`): automated downloading, transformation, and management of reference files. Supported bundles: ClinVar, gnomAD exomes (chr22), REVEL, GENCODE, SpliceAI. Subcommands: `download`, `list`, `verify`, `status`, `update-registry`.
- **Bundle-aware pipeline** (`--use-bundles`, `--genome-build`): auto-resolve reference file paths from installed bundles. Explicit CLI paths take precedence. No configuration needed after `vartriage bundle download`.
- HTTP download engine with resume support (Range header), atomic `.partial` files, exponential backoff retry (1s, 2s, 4s) for 429/5xx errors, and streaming progress bar on stderr.
- Post-download transformers: VCF-to-TSV (bcftools with pysam fallback), ClinVar normalizer (adds `chr` prefix + CLNSIG mapping), CSV-to-TSV (REVEL), SpliceAI max-delta extractor, and passthrough (gz decompression).
- Per-bundle manifests tracking version, checksums, download timestamps, and source URLs.
- Configurable storage layout at `~/.vartriage/bundles/` with env var override (`VARTRIAGE_BUNDLE_STORAGE`).
- TOML configuration file support (`~/.vartriage/config.toml`) for default build, concurrency, and proxy settings.
- Disk space pre-flight validation before downloads.
- SHA-256 checksum verification for downloaded and transformed files.
- `use_bundles` and `genome_build` fields on `PipelineConfig`.
- `docs/bundles.md` user guide with command reference and storage layout documentation.

### Changed

- `pyproject.toml`: added `tomli` and `tomllib` to mypy ignore list for Python 3.10 compatibility.

## [0.5.0] - 2026-07-13

### Added

- **Clinical report generation** (`--output-format clinical-html|clinical-pdf|clinical-docx`): produces structured, sign-off-ready clinical variant reports from ClassifiedVariant data. Per-variant evidence narratives with plain-language ACMG criteria explanations. Structured sections: Header, Executive Summary, Findings Table, Evidence Cards, Limitations, Methodology, Sign-off. JSON audit trail sidecar (`.audit.json`) with run manifest and per-variant decision log.
- CLI flags `--patient-id` and `--panel-name` for clinical report metadata. Required when using any `clinical-*` output format.
- `ClinicalReportConfig` dataclass: `patient_id`, `panel_name`, `output_format`, `report_template`.
- Self-contained HTML output (all CSS inlined, no JavaScript, no external dependencies).
- PDF rendering via WeasyPrint (optional dependency). DOCX rendering via python-docx (optional dependency).
- Atomic file writing for clinical reports (temp file + rename).
- Findings table sorted by classification tier (Pathogenic > Likely_Pathogenic > VUS), then by composite rank descending within each tier.
- Empty variant set produces a valid report with zero counts and a negative-finding statement.

### Dependencies

- `weasyprint` (optional, for `clinical-pdf`)
- `python-docx` (optional, for `clinical-docx`)

## [0.4.0] - 2026-07-12

### Added

- **Trio-based inheritance pattern classification** (`--proband`, `--mother`, `--father`): classifies variants into Mendelian inheritance patterns (de novo, dominant, recessive, compound heterozygous, X-linked) based on family genotypes. Multi-label: a single variant can carry multiple patterns when criteria overlap. Compound het uses gene-aware buffering to detect trans inheritance. Replaces SampleExtractor when trio mode is active. Mutually exclusive with `--sample`.
- **SpliceAI score integration** (`--spliceai-scores`): third pathogenicity predictor alongside CADD and REVEL. Dynamic weight redistribution in the composite formula (0.5/0.3/0.2 when all three present, proportional fallback for any two, single-score identity). PP3 now also fires when SpliceAI > 0.5 on splice-site or missense variants. PVS1 fires for SPLICE_SITE + SpliceAI > 0.8. Fully backward-compatible: existing two-score behavior unchanged when SpliceAI is not configured.
- **VCF output format** (`--output-format vcf`): produces an annotated bgzipped VCF (.vcf.gz) with a tabix index (.tbi). Re-reads the source VCF, injects VARTRIAGE_CONSEQUENCE, VARTRIAGE_AF, VARTRIAGE_RANK, VARTRIAGE_ACMG, and VARTRIAGE_TAGS INFO fields for classified variants, and writes all records (matched or not) to output. Directly loadable in IGV and queryable with bcftools.
- **Gene list filtering** (`--gene-list`): restrict analysis to variants in a user-supplied gene panel file. One gene symbol per line, case-insensitive matching. Genes in the list with zero matching variants produce a logged WARNING so you can catch typos or outdated nomenclature.
- `gene_name` field on `AnnotatedVariant` populated during consequence annotation.

## [0.3.0] - 2026-07-12

### Added

- **BED-based region filtering** (`--regions`): target analysis to specific genomic intervals from a BED file.
- **Multi-sample VCF support** (`--sample`, `--min-gq`): extract a single sample from multi-sample VCFs with optional genotype quality filtering.
- `RegionFilterConfig`, `SampleConfig` configuration dataclasses.
- `GeneFilterConfig`, `RegionFilterConfig`, `SampleConfig` configuration dataclasses.
- **VCF output format** (`--output-format vcf`): produces an annotated bgzipped VCF (.vcf.gz) with a tabix index (.tbi). Re-reads the source VCF, injects VARTRIAGE_CONSEQUENCE, VARTRIAGE_AF, VARTRIAGE_RANK, VARTRIAGE_ACMG, and VARTRIAGE_TAGS INFO fields for classified variants, and writes all records (matched or not) to output. Directly loadable in IGV and queryable with bcftools.
- **SpliceAI score integration** (`--spliceai-scores`): third pathogenicity predictor alongside CADD and REVEL. Dynamic weight redistribution in the composite formula (0.5/0.3/0.2 when all three present, proportional fallback for any two, single-score identity). PP3 now also fires when SpliceAI > 0.5 on splice-site or missense variants. PVS1 fires for SPLICE_SITE + SpliceAI > 0.8. Fully backward-compatible: existing two-score behavior unchanged when SpliceAI is not configured.

## [0.2.0] - 2026-07-10

### Added

- **Vectorized batch annotation** in `PyRangesConsequenceAnnotator`: `assign_batch` now performs a single PyRanges join instead of per-variant loops. 680x speedup (7 variants/sec to 4,749 variants/sec).
- **Reference file caching** (`_internal/cache.py`): GTF interval trees, CADD score dicts, and REVEL score dicts are serialized to pickle after first parse. Subsequent runs skip parsing entirely. Cache invalidation uses source file mtime and a version stamp. Writes are atomic (write-to-temp then rename). Cache files sit next to their source with a `.vartriage.cache` suffix.
- **TabixFrequencyDatabase** (`annotation/frequency_tabix.py`): queries bgzipped+tabix-indexed gnomAD VCFs on the fly via pysam. Zero memory footprint for the reference file. Auto-selected when `gnomad_path` ends with `.vcf.bgz` or `.vcf.gz`.
- **Extension-based backend routing** in `AnnotationEngine`: `.vcf.bgz`/`.vcf.gz` paths route to the tabix backend; `.tsv`/`.tsv.gz` paths use the existing polars/dict backends.

### Performance

- chr22 full annotation benchmark (130K variants + GENCODE + 4.8M gnomAD entries): 36.3s wall time, ~2 GB peak RSS
- With 100K gnomAD subset: 19.5s wall time, 453 MB peak RSS

## [0.1.1] - 2026-07-10

### Fixed

- Frequency loader now treats `'.'` in the af column as null instead of raising a parse error (gnomAD files use `'.'` for missing values)

### Added

- CLI entry point: `vartriage --vcf ... --output ...` with full argument parsing
- Streaming report generation: JSON and CSV write directly from iterators, no full-variant buffering
- `ScoreLoader` class for loading CADD/REVEL TSV files into coordinate-keyed dicts
- `VarTriageWarning` base class for the warning hierarchy; `ScoreValidationWarning` and `MissingDataSummaryWarning` inherit from it
- `py.typed` marker for PEP 561 compliance
- Typed Protocol return values in annotation engine (removed all `Any` from return annotations)
- `assign_batch` method on the `IntervalIndex` Protocol
- Upper bounds on all dependency version specs (pysam <1.0, numpy <3.0, polars <2.0, etc.)
- GitHub Actions CI workflow (Python 3.10, 3.11, 3.12)
- Automated PyPI publishing via trusted publisher workflow
- `CONTRIBUTING.md`
- `LICENSE` file (MIT)

## [0.1.0] - 2026-07-09

Initial release on PyPI.

### Added

- VCF parsing via pysam with streaming iteration
- Quality filtering on FILTER field and QUAL score threshold
- Annotation engine with auto-detected backends:
  - Functional consequence via GTF/GFF gene models
  - Population frequency via gnomAD
  - Clinical significance via ClinVar
- Prioritization: allele frequency gate + composite CADD/REVEL scoring
- ACMG/AMP 2015 evidence classification (PVS1, PM2, PP3, PP5)
- Report generation in JSON, CSV, and PDF
- Protocol-based backend system with pure-Python fallbacks
- Memory-bounded processing for whole-genome scale data (4M+ variants under 2 GB RSS)
- Optional extras: `[accelerated]` (polars, pyranges), `[pdf]` (reportlab), `[all]`
