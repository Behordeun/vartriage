# Remote Tabix Score Backend

Query CADD and gnomAD databases directly from their public HTTP servers using tabix byte-range requests. No local download, no disk quota issues, no rate limits.

## Quick Start

```bash
# CADD scores via remote tabix (named preset)
vartriage --vcf panel.vcf --output results.json \
  --gene-annotation gencode.gtf \
  --cadd-remote cadd-v1.7-grch38

# gnomAD frequencies via remote tabix (composite exomes with genomes fallback)
vartriage --vcf panel.vcf --output results.json \
  --gene-annotation gencode.gtf \
  --gnomad-remote gnomad-v4-grch38

# Both together
vartriage --vcf patient.vcf.gz --output report.json \
  --gene-annotation gencode.gtf --clinvar clinvar.tsv \
  --cadd-remote cadd-v1.7-grch38 \
  --gnomad-remote gnomad-v4-grch38
```

## How It Works

Pathogenicity databases like CADD (80+ GB) and gnomAD (15+ GB per chromosome) publish their data as bgzipped, tabix-indexed files on public HTTP servers. The tabix index maps genomic coordinates to byte offsets in the compressed file.

`pysam.TabixFile` natively supports opening remote URLs. It downloads only the index (`.tbi`) and the specific compressed blocks needed for each query region via HTTP byte-range requests. A gene panel query fetching 500 scores might transfer a few hundred KB total instead of 80 GB.

The pipeline:

1. Resolves the preset name (or uses the raw URL)
2. Checks the local SQLite cache for each variant
3. Groups uncached variants by chromosome, then batches nearby variants (within 10 kb) into range queries
4. Queries the remote tabix file for each batch
5. Parses the returned records and matches to requested variants
6. Caches results locally for future runs

## Named Presets

List available presets:

```bash
vartriage remote list-presets
```

```text
Name                           Source   Build    Description
--------------------------------------------------------------------------------
cadd-v1.7-grch37               cadd     grch37   CADD v1.7 all possible SNVs, GRCh37
cadd-v1.7-grch38               cadd     grch38   CADD v1.7 all possible SNVs, GRCh38
cadd-v1.7-indels-grch38        cadd     grch38   CADD v1.7 pre-scored gnomAD indels, GRCh38
gnomad-exomes-v4-grch38        gnomad   grch38   gnomAD exomes v4.1.1 per-chromosome VCF, GRCh38
gnomad-genomes-v4-grch38       gnomad   grch38   gnomAD genomes v4.1.1 per-chromosome VCF, GRCh38
gnomad-v4-grch38               gnomad   grch38   gnomAD v4.1.1 composite exomes with genomes fallback, GRCh38
```

The `gnomad-v4-grch38` preset queries exomes first, and for variants unobserved in exomes, automatically queries gnomAD v4.1.1 genomes. The `gnomad-exomes-v4-grch38` preset (or any URL containing `gnomad.exomes.v4`) behaves the same way: it also falls back to genomes, so there is no exomes-only mode. Use `gnomad-genomes-v4-grch38` for genomes only. Both presets cache their results under one id, `gnomad-remote:gnomad-exomes-v4-grch38+fallback:gnomad-genomes-v4-grch38`, so switching between them, or between a preset name and its URL, reuses the same entries.

Filter by source:

```bash
vartriage remote list-presets --source cadd
vartriage remote list-presets --source gnomad
```

You can also pass a full URL directly:

```bash
--cadd-remote "https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"
```

## CLI Reference

| Flag | Description |
| ------ | ------------- |
| `--cadd-remote <preset-or-url>` | Remote CADD score source. Ignored when `--cadd-scores` is set (local takes priority). |
| `--gnomad-remote <preset-or-url>` | Remote gnomAD frequency source. Ignored when `--gnomad` is set. |
| `--remote-cache-ttl <days>` | Cache TTL in days (default: 30). Use `-1` for pinned mode (never expire). |

### Priority Rules

When multiple score sources are available:

1. **Local file** (`--cadd-scores /path/to/file.tsv`): always preferred
2. **Remote tabix** (`--cadd-remote cadd-v1.7-grch38`): used when no local file
3. **REST API** (`--mode api`): lowest priority for CADD

If both `--cadd-scores` and `--cadd-remote` are specified, the local file wins and a log message notes the override.

## SpliceAI from gnomAD records

gnomAD v4 site records carry `spliceai_ds_max`, the SpliceAI maximum delta score. With `--spliceai-from-gnomad` (or `PrioritizationConfig(spliceai_from_gnomad=True)`) vartriage uses that value as the SpliceAI score, read from the same remote queries that supply frequencies, so no SpliceAI download is needed. A SpliceAI file or database, when configured, takes precedence.

Limits:

- Only variants present in gnomAD get a score. Many rare pathogenic splice variants are absent from gnomAD, so they still get none.
- The field is per site (`Number=1`), so a multi-allelic record's value is not assigned to any of its alleles.
- It needs remote gnomAD frequencies (`--gnomad-remote`) in `--mode local`. A local gnomAD file does not carry the score and disables the remote backend, so the CLI exits with an error in that case, in API or hybrid mode, and for cohort runs. A library run that sets the option without a per-population gnomAD backend logs a warning.
- Non-finite values (`nan`, `inf`) are treated as missing.
- The scores come from Illumina's SpliceAI. Illumina makes its precomputed annotations free for academic and not-for-profit use and asks for a commercial licence otherwise, so check those terms before using the option in other settings.

## Caching

Scores are cached in a SQLite database at `~/.vartriage/remote_cache.db`.

**Default TTL:** 30 days. CADD scores don't change between version releases, so a month of caching is safe.

**Pinned mode:** `--remote-cache-ttl -1` disables expiry entirely. Use this in clinical settings where bit-identical reproducibility across runs is required.

**Cache schema:** `(source, chrom, pos, ref, alt)` compound primary key with `score` and `fetched_at` columns. A parallel `remote_score_absences` table, keyed the same way, records variants that a successful remote query confirmed are absent from the source. The per-population frequency maps live in their own `remote_population_scores` table. All three tables share the TTL and clinical-pinning semantics.

**Cache ids:** each entry is stored under a source id built from the preset name, or from a hash of a raw URL. When the genomes fallback is active, the id also names the fallback source. Before v1.5.0 the fallback results were stored under the plain exomes id that older exomes-only releases also used, so an empty entry from one of those releases stopped the fallback for that variant. Those old entries are no longer read; the first run after upgrading queries the affected variants again. Per-population maps are also stored under a versioned id (suffix `|pop2`) because they now carry the SpliceAI score, so maps cached before that change are queried again once.

**Confirmed-absence caching:** when a successful remote query returns no record for a variant, that confirmed absence is cached so later runs serve it as a hit returning no frequency, rather than re-querying the remote server every time. A variant genuinely missing from gnomAD (common in clinical cohorts enriched for rare disease) is therefore fetched once, not on every run. The absence is recorded only when the query itself succeeded: a transient read failure (timeout, socket error, truncated block) is never stored as an absence, so a variant that was merely unreachable is re-queried on the next run rather than silently pinned as absent. The same holds for the genomes fallback: if the exomes query succeeds and the genomes query fails, the variant is not cached as absent. Under `--remote-cache-ttl -1` this boundary matters for clinical reproducibility: a network hiccup cannot leave a variant permanently recorded as absent.

**Warm cache performance:** A gene panel (500 variants) with warm cache completes in under 5 seconds. A chr22 WGS (42K variants) with warm cache completes in under 10 seconds. A fully warmed cohort re-run issues zero network fetches. A cold run of the 18,166-variant Stage 3 benchmark took about an hour of gnomAD queries on a slow connection.

## Outages and the circuit breaker

Each range query is tried up to `max_retries + 1` times with a short exponential backoff (1, 2 and 4 seconds by default). A remote outage can last longer than that, so the ranges that still failed at the end of a batch are retried in deferred passes: `deferred_retry_passes` more attempts (default 2), each after `deferred_retry_delay` seconds (default 45). Only the variants that failed are queried again.

After 5 consecutive failures within 60 seconds the circuit breaker opens and lookups are deferred, with a WARNING that gives the number of variants. After a 30-second recovery period the breaker lets one probe through, and a successful query closes it. The default deferred delay is longer than that recovery period, so each deferred pass can probe the remote.

A variant whose lookup still fails after the last pass is reported as `lookup_failed`, never as absent from gnomAD, and is not cached, so the next run queries it again:

- A failed global-frequency lookup withholds PM2 and records `gnomAD` as a missing source.
- A failed per-population lookup sets `population_frequency_state` to `LOOKUP_FAILED` on the annotated variant, adds a `gnomAD_populations` missing-data warning, and withholds PM2, because the global frequency alone cannot show rarity in every population. BA1 and BS1 still use the global frequency.
- The annotation stage logs one WARNING per run with the number of variants that have no population frequencies.

The gnomAD v4 presets declare that the release has no mitochondrial file, so mitochondrial variants are reported as `lookup_failed` without a network request and are never retried. Every other failure, including a failed first open of a chromosome file, stays eligible for the deferred passes. Before a variant is reported as failed, the cache is checked once more, so a result another run sharing the cache completed in the meantime is used. The pipeline continues in every case.

## Python API

```python
from vartriage.remote.config import RemoteTabixConfig
from vartriage.remote.cadd import RemoteTabixCADD
from vartriage.remote.gnomad import RemoteTabixGnomAD

# Configure
config = RemoteTabixConfig(
    cadd_remote_url="cadd-v1.7-grch38",
    gnomad_remote_url="gnomad-exomes-v4-grch38",
    cache_ttl_days=30,
)

# CADD lookups
cadd = RemoteTabixCADD(config)
scores = cadd.lookup_batch(
    [
        ("chr22", 28695868, "A", "G"),
        ("chr22", 28695869, "C", "T"),
    ]
)
# Returns: {("chr22", 28695868, "A", "G"): 23.5, ...}
cadd.close()

# gnomAD lookups (satisfies FrequencyDatabase protocol)
gnomad = RemoteTabixGnomAD(config)
frequencies = gnomad.lookup_batch(
    [
        ("chr22", 28695868, "A", "G"),
    ]
)
# Returns: [0.00032]  (positional list, None for not found)
gnomad.close()
```

### Presets API

```python
from vartriage.remote.presets import resolve_preset, list_presets

# Resolve a name to URL
url = resolve_preset("cadd-v1.7-grch38")

# List all presets
for preset in list_presets():
    print(f"{preset.name}: {preset.description}")

# Filter by source
cadd_presets = list_presets(source="cadd")
```

## Configuration File

Remote tabix settings are not read from `~/.vartriage/config.toml`. On the command line only `--cadd-remote`, `--gnomad-remote` and `--remote-cache-ttl` are available. The other settings are `RemoteTabixConfig` fields for the Python API, with these defaults:

| Field | Default |
| ----- | ------- |
| `cache_path` | `~/.vartriage/remote_cache.db` |
| `connect_timeout` | 10.0 seconds |
| `read_timeout` | 30.0 seconds |
| `max_retries` | 3 |
| `batch_window_bp` | 10000 |
| `deferred_retry_passes` | 2 |
| `deferred_retry_delay` | 45.0 seconds |
| `gnomad_genomes_remote_url` | None (set it to override the genomes fallback resource) |

## Performance

| Workload | Variants | Cold Cache | Warm Cache |
| ---------- | ---------- | ------------ | ------------ |
| Gene panel | 500 | < 30 seconds | < 5 seconds |
| chr22 WGS | 42,000 | < 10 minutes | < 10 seconds |

Cold cache times depend on network latency and server response time. The batch window optimization (grouping variants within 10 kb) reduces round-trips significantly for sorted VCF input.

**Memory:** Peak memory increase from remote tabix is under 10 MB regardless of variant count. Scores are fetched per-region (streaming) and cached on-disk.

## Limitations

- **Remote REVEL/SpliceAI:** No public tabix-indexed files exist for these databases. Use local files or API mode.
- **Offline use:** Remote tabix requires network access. Use `--remote-cache-ttl -1` to pin the cache, then subsequent offline runs use cached scores.
- **Concurrency:** Queries are serial with batched range optimization. Parallel queries add complexity without proportional gain since HTTP pipelining is more effective.
- **Custom self-hosted files:** Any URL that pysam can open works automatically. Pass the full URL to `--cadd-remote` or `--gnomad-remote`.

## Troubleshooting

**"Unknown preset" error:**
Check available presets with `vartriage remote list-presets`. Preset names are case-sensitive.

**Slow first run:**
Cold cache queries are network-bound. Subsequent runs with warm cache are fast. Consider running a priming pass on a representative gene panel to populate the cache.

**Circuit breaker activating:**
Check network connectivity to the remote server. The CADD server (`krishna.gs.washington.edu`) and gnomAD S3 bucket must be reachable. Firewalls blocking HTTPS outbound on port 443 will trigger the breaker.

**Cache growing large:**
Check the size of `~/.vartriage/remote_cache.db` (for example with `ls -lh`). Each cached score is ~100 bytes. A full WGS (5M variants) uses approximately 500 MB of cache.
