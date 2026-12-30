# Reproducing the benchmarks

The Stage 3 benchmark runs 18,166 expert-curated ClinVar variants through the full pipeline. This page shows how to rerun it from pinned inputs and check that your counts match the published ones. Every input has a SHA-256 in `validation/benchmark_lock.json`, the truth set and gene knowledge files are committed under `validation/`, and the run writes a manifest that records exactly what produced the numbers.

## What is pinned

| Input | Where it comes from | Pinned by |
| --- | --- | --- |
| Truth set (`truth_set.vcf`, `truth_labels.tsv`) | Committed in `validation/truth_set/`. Built from the ClinVar release of 2026-09-28 with `scripts/build_truth_set.py`. | SHA-256 of both files and of the ClinVar archive |
| GENCODE v46 GTF | EBI download, decompressed | SHA-256 of the download and of the GTF |
| GRCh38 primary assembly FASTA | GENCODE v46 download, decompressed | SHA-256 of the download and of the FASTA |
| REVEL v1.3 | Zenodo record 7072866, converted with the bundle transformer | SHA-256 of the archive and of the converted TSV |
| Gene knowledge files | Committed in `validation/knowledge/` | SHA-256 of each file |
| gnomAD v4.1.1 frequencies | Public gnomAD release, read by HTTP range query | Preset name `gnomad-v4-grch38` |

The gene knowledge files change the result. In a run on a shared cache, dropping every file except the gnomAD constraint table changed the counts (6,483 true positives instead of 6,482, and 151 fewer true negatives), so keep the committed files as they are.

## Run it

Install the repository in a clean environment, then fetch and check the references. You need about 11 GB of free disk space.

```bash
uv sync
uv run python scripts/fetch_benchmark_references.py --references-dir data/references
uv run python scripts/reproduce_benchmark.py verify --references-dir data/references
```

The fetch step resumes interrupted downloads and accepts a file only when its byte size and SHA-256 match the lock. The verify step hashes every input and prints `ok`, `MISSING` or `HASH MISMATCH` for each one.

Run the benchmark:

```bash
uv run python scripts/reproduce_benchmark.py run \
  --references-dir data/references \
  --out-dir validation_results/reproduce
```

`--benchmark` picks the benchmark: `stage3` (the default), `erepo`, or `erepo-gnomad-spliceai`, which is the eRepo benchmark with SpliceAI read from the gnomAD records (`--spliceai-from-gnomad`) and its own expected file, `validation/expected_erepo_gnomad_spliceai.json`. `--truth-dir` and `--expected` default to that benchmark's files in `validation/`. `--skip-verify` continues after an input mismatch and records the mismatch in the manifest.

The first run builds annotation caches for the GTF and REVEL files and takes longer than later runs. The gnomAD lookups go over the network and are stored in `remote_cache.db` inside the output directory. A new output directory therefore starts with an empty cache, so the counts cannot depend on what earlier runs left in `~/.vartriage/remote_cache.db`. Pass `--remote-cache <path>` to reuse a cache from an earlier run of this benchmark, which makes a repeat run work offline.

The script exits with one of these codes:

| Code | Meaning |
| --- | --- |
| 0 | The run finished and every count matches the selected benchmark's expected file (`validation/expected_stage3.json` or `validation/expected_erepo.json`) |
| 1 | Bad or missing arguments, a missing expected-counts file or a pipeline error |
| 2 | An input is missing or its SHA-256 differs from the lock |
| 3 | The run finished but the counts differ from the expected values |
| 4 | A remote gnomAD lookup the run used did not complete, so the counts are not compared and the metrics are saved as `metrics.incomplete.json` |

## What the run writes

`metrics.json` holds the PPV, sensitivity, specificity and NPV with Wilson intervals, the confusion matrix and the raw counts. `manifest.json` sits next to it and records the vartriage version from the installed package and from `pyproject.toml`, the git commit and whether the tree had uncommitted changes, the Python and package versions, the SHA-256 of each input, the lock file hash, the command line and the run time.

Counts are compared exactly, including the VUS-tier and per-consequence results for `erepo`. A missing expected-counts file is an error; pass `--no-compare` to run without the comparison. Results from an earlier run in the same output directory are removed before the new run starts, so a failed run never leaves files that look like its output. Use a separate `--out-dir` for each run. The pipeline is deterministic for fixed inputs once every remote gnomAD lookup has completed, and the run checks that: it counts the variants it classified whose global-frequency or population lookup failed (mitochondrial variants are left out, because gnomAD v4 has no chrM file). The count comes from the run's own results, so another run sharing the cache cannot hide it. It is recorded as `remote_lookup_failures` in the manifest and the metrics, and a non-zero count ends the run with exit code 4 before any comparison, with the metrics renamed to `metrics.incomplete.json`, so a remote outage cannot produce figures. Failed lookups are not cached, so rerunning with the same `--out-dir` queries only those variants again. The expected Stage 3 figures are TP 6,870, FP 8, TN 2,240 and FN 5,675.

## When the counts change on purpose

A code change that alters classifications moves these counts. The v1.4.1 release is an example: the fix for minus-strand codon resolution added 315 true positives and removed 2 false positives. After such a change, rerun the benchmark, review the difference, then replace `validation/expected_stage3.json` with the new `metrics.json` in the same pull request and explain the change in the changelog.

## Rebuilding the truth set

The committed truth set can be rebuilt byte for byte from the pinned ClinVar archive. The command downloads the archive, checks its size and SHA-256 against the lock, runs `scripts/build_truth_set.py` and compares both generated files with the committed ones:

```bash
uv run python scripts/reproduce_benchmark.py rebuild-truth --work-dir /tmp/truth_work
uv run python scripts/reproduce_benchmark.py rebuild-truth --benchmark erepo --work-dir /tmp/truth_work
```

Each file is reported as `identical` or `DIFFERS`, and the exit code is 2 when the archive or either file does not match.

## Limits

- The 127 chrM truth variants have no population frequency because the gnomAD v4.1.1 exomes release has no chrM file.
- The gnomAD frequencies come from a remote service. The release is fixed, but a run with an empty cache depends on the service being reachable and is slow on a slow link.
- The `knowledge` files are a seed set of 22 genes for ClinGen validity, HPO and OMIM (15 for actionability), plus the gnomAD v4.0 constraint table for all genes. They are not the full resources.
- The eRepo benchmark (`--benchmark erepo`) leaves out SpliceAI, the ClinVar protein index and ClinVar annotation. SpliceAI scores cannot be pinned for anyone who reruns, and the other two come from ClinVar, which also supplies the truth labels.
- The v1.2.0 eRepo figures kept in [Validation](validation.md) as history come from earlier one-off scripts and are not reproducible.
