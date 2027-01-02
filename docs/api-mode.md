# API Annotation Mode

Query remote services (Ensembl VEP, ClinVar, CADD, SpliceAI) instead of maintaining local reference files. Useful for gene panels, exploratory triage, and environments where downloading 100+ GB of reference data is impractical.

## Installation

```bash
pip install vartriage[api]
```

This pulls in `httpx` (HTTP/1.1 with connection pooling).

## Quick Start

```bash
# Annotate a gene panel with zero local reference files
vartriage --vcf panel.vcf --output results.json --mode api

# Use an NCBI API key for higher ClinVar rate limits
vartriage --vcf panel.vcf --output results.json --mode api --api-key YOUR_KEY

# Hybrid: local gnomAD and ClinVar first, API for the rest
vartriage --vcf panel.vcf --output results.json --mode hybrid --gnomad local_gnomad.tsv --clinvar clinvar.tsv
```

A run in `api` or `hybrid` mode with more than 1,000 variants asks for confirmation on an interactive terminal first. When stdin is not a terminal, as in a script or a workflow manager, the run goes ahead and prints a note on stderr instead. Pass `--no-confirm` to skip the check.

## Modes

| Mode | Behavior |
| ------ | ---------- |
| `local` (default) | File-based backends only. Requires local reference files. |
| `api` | All annotation via remote APIs. No local files needed (except REVEL for PP3). |
| `hybrid` | VEP for consequence and gene. Local `--gnomad` and `--clinvar` files are read first, and the APIs fill the variants they do not list. |

### How hybrid mode combines sources

Hybrid mode reads the files given with `--gnomad` and `--clinvar` (or `APIConfig.local_gnomad_path` and `local_clinvar_path`), in any format local mode accepts.

- **Frequency:** a local gnomAD record wins over the VEP frequency. For a variant the local file does not list, the VEP frequency is used. When neither has one, the variant counts as absent from gnomAD, as in local mode, so PM2 can apply. Without a local gnomAD file, a missing VEP frequency stays a failed lookup and PM2 is not assigned.
- **ClinVar:** the ClinVar API is asked only about variants the local file does not list. A local file with a `review_status` column sets PP5 strength; assertions from the ClinVar API carry no review status.
- **Consequence and gene:** always from VEP. `--gene-annotation` is not read in `api` or `hybrid` mode, and the CLI prints a note when it is given. In `api` mode, `--gnomad` and `--clinvar` are not read either, with the same note.

## What Each API Provides

| Service | Data | Rate Limit |
| --------- | ------ | ------------ |
| Ensembl VEP | Consequence, gene name, gnomAD frequency, CADD (plugin) | 15 req/sec, 55K/day |
| ClinVar E-utilities | Clinical significance, review status | 10 req/sec default; NCBI allows only 3 req/sec without an API key, so set `clinvar_rate_limit = 3` when running without one |
| CADD API | Phred score (fallback when VEP plugin has no data) | 2 req/sec |
| SpliceAI Lookup | Delta scores for splice-relevant variants | 5 req/min |

## gnomAD API Client (v0.14.0+)

Queries the gnomAD GraphQL endpoint directly for per-population allele frequencies. More reliable than VEP's colocated_variants field, which doesn't always return frequency data.

This is a standalone library class. `--mode api` and `--mode hybrid` do not call it: the pipeline takes allele frequency from the VEP response.

```python
from pathlib import Path
from vartriage.api.gnomad_client import GnomADClient
from vartriage.api._cache import ResponseCache
from vartriage.api._circuit_breaker import CircuitBreaker
from vartriage.api._rate_limiter import RateLimiter

client = GnomADClient(
    rate_limiter=RateLimiter(tokens_per_second=5.0),
    cache=ResponseCache(db_path=Path("~/.vartriage/api_cache.db")),
    circuit_breaker=CircuitBreaker(),
    dataset="gnomad_r4",
    prefer_source="combined",  # picks exome or genome based on sample size
)

# Returns PopulationFrequencies with global_af, afr, amr, asj, eas, fin, nfe, sas
freq = client.lookup_frequency("chr17", 43091429, "T", "G")
if freq:
    print(f"Global AF: {freq.global_af}")
    print(f"NFE AF: {freq.nfe}")
```

### Dataset versions

| Dataset ID | Description |
| ------------ | ------------- |
| `gnomad_r4` | gnomAD v4 (807K individuals, default) |
| `gnomad_r3` | gnomAD v3.1.2 (genomes only) |
| `gnomad_r2_1` | gnomAD v2.1.1 (legacy, exomes + genomes) |

### Source preference

The `prefer_source` parameter controls which gnomAD data source is used when both exome and genome data exist for a variant:

- `"combined"` (default): picks whichever source has more alleles (higher AN)
- `"exome"`: prefer exome data (larger sample size for coding variants)
- `"genome"`: prefer genome data (better for non-coding variants)

### Rate limits and caching

gnomAD's public API doesn't officially document rate limits but empirically handles ~10 requests/second without throttling. The client caches all responses in the same SQLite database as other API clients. For 1,000 variants, expect ~2 minutes on first run and < 1 second on cached re-runs.

## REVEL Limitation

REVEL has no public API. In pure API mode, PP3 evidence from REVEL is unavailable. To get REVEL-based PP3:

```bash
vartriage --vcf panel.vcf --output results.json --mode api --revel-scores revel_scores.tsv
```

## Response Caching

All API responses are cached locally in SQLite at `~/.vartriage/api_cache.db`. Cached variants skip the network entirely on subsequent runs.

Default TTL: 7 days for VEP/CADD/SpliceAI (set by `cache_ttl_days`), 30 days for ClinVar (fixed).

### Cache Management

There is no cache sub-command. To clear the cache, stop any running vartriage processes and then delete `~/.vartriage/api_cache.db`. A process that already has the cache open keeps reading the old file.

### Pinned Cache (Clinical Reproducibility)

Set `cache_ttl_days = -1` in config to disable expiry for VEP, CADD and SpliceAI responses, which then persist indefinitely. ClinVar responses always expire after 30 days, even in pinned mode, so pinned runs are not guaranteed to be bit-identical when ClinVar is queried.

```toml
# ~/.vartriage/config.toml
[api]
cache_ttl_days = -1
```

## Configuration

Settings load from (highest priority wins):

1. CLI flags (`--mode`, `--api-key`)
2. Environment variables (`NCBI_API_KEY`, `HTTPS_PROXY`)
3. TOML config file (`~/.vartriage/config.toml`)
4. Built-in defaults

The proxy is the exception: a `[api.proxy] url` in the TOML file takes precedence over `HTTPS_PROXY` and `HTTP_PROXY`. `--mode` and `--genome-build` always come from the command line (defaults `local` and `grch38`), so `mode` and `genome_build` in the TOML file have no effect when running `vartriage`.
### TOML Configuration

```toml
# ~/.vartriage/config.toml
[api]
ncbi_api_key = ""
cache_ttl_days = 7
vep_batch_size = 200

# requests per second
[api.rate_limits]
vep_rate_limit = 15
clinvar_rate_limit = 10
cadd_rate_limit = 2
spliceai_rate_limit = 0.08  # 5 requests per minute

[api.timeouts]
connect_seconds = 10
read_seconds = 30

[api.proxy]
url = "http://proxy.hospital.internal:8080"
```

### Environment Variables

| Variable | Purpose |
| ---------- | --------- |
| `NCBI_API_KEY` | NCBI API key. NCBI allows 10 req/sec with a key and 3 without; the default `clinvar_rate_limit` is 10 either way, so set it to 3 when running without a key |
| `HTTPS_PROXY` | HTTP proxy for outbound connections |
| `HTTP_PROXY` | Fallback proxy (HTTPS_PROXY takes priority) |

## Performance Expectations

| Workload | Approximate Time |
| ---------- | ----------------- |
| Gene panel (50 variants) | < 30 seconds |
| Targeted sequencing (500 variants) | 2-3 minutes |
| Exome subset (5,000 variants) | ~15 minutes |
| Cached re-run (any size) | < 5 seconds |

API mode is 20-130x slower than local mode. For whole-exome or whole-genome scale, use local mode with the bundle downloader:

```bash
vartriage bundle download --all
vartriage --vcf wgs.vcf --output results.json --use-bundles
```

See [Score Bundles](bundles.md) for downloading reference bundles.

## Error Handling

- **Rate limiting**: the client respects each service's limits automatically and waits when throttled.
- **Circuit breaker**: after 5 consecutive failures to a service, that source is skipped for 60 seconds. Remaining sources continue.
- **Retry**: transient errors (5xx, timeouts) are attempted up to 3 times in total, with 1s, 2s and 4s waits after each failed attempt.
- **Graceful degradation**: if a service is unreachable, variants are annotated with available sources. Missing sources appear in the clinical report limitations section.

## Output Differences vs Local Mode

API mode uses Ensembl VEP for consequence calling, which is more granular than the local positional heuristic. Expect:

- ~10% of variants may get a different consequence (VEP uses full codon-level analysis)
- Gene names may differ slightly (VEP picks the canonical transcript differently)
- Allele frequencies match >99% (same gnomAD source, possible version skew)
- ClinVar assertions match >99% (live query vs monthly snapshot)

These differences mean API mode is generally **more accurate** for consequence calling.

## Genome Build Support

Both GRCh38 (default) and GRCh37 are supported:

```bash
vartriage --vcf hg19_data.vcf --output results.json --mode api --genome-build grch37
```

GRCh37 queries use `grch37.rest.ensembl.org` instead of the default endpoint.
