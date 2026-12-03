# Score Bundles

vartriage requires reference files (gnomAD, ClinVar, CADD, REVEL, SpliceAI, GENCODE) for annotation and classification. The bundle system automates downloading, transforming, and managing ClinVar, GENCODE, REVEL, SpliceAI, gnomAD (chr22 exomes only) and gnomAD-SV. CADD has no bundle: use `--cadd-scores` or `--cadd-remote`.

## Quick start

```bash
# List available bundles
vartriage bundle list

# Download ClinVar (~80 MB)
vartriage bundle download --bundle clinvar

# Run pipeline using installed bundles
vartriage --vcf input.vcf.gz --output results.json --use-bundles
```

## Available bundles

| Bundle | Source | Size | Builds |
| -------- | -------- | ------ | -------- |
| `clinvar` | NCBI ClinVar | ~80 MB | GRCh37, GRCh38 |
| `gnomad-exomes-chr22` | gnomAD v4.1.1 | ~4.7 GB | GRCh38 |
| `revel` | REVEL v1.3 | ~2 GB | GRCh38 |
| `gencode` | GENCODE v46 | ~50 MB | GRCh38 |
| `spliceai` | SpliceAI (Illumina) | ~30 GB | GRCh38 (GRCh37 is listed in the registry but has no download URL) |
| `gnomad-sv` | gnomAD-SV v4.1 | ~1 GB | GRCh38 |

## Commands

### `vartriage bundle download`

Download and transform a reference bundle.

```bash
vartriage bundle download --bundle clinvar --build grch38
vartriage bundle download --bundle gnomad-exomes-chr22
vartriage bundle download --bundle revel --no-progress
```

Options:

- `--bundle NAME` - bundle to download (required unless `--all` is given). `--bundle gnomad-sv` exits with code 1 before downloading anything, because its transform type is unknown; add `--no-transform` to fetch the raw file
- `--all` - download every bundle available for the build, skipping those already installed, using `download_concurrency` parallel downloads. `--dest` and the other options apply as for a single bundle. `gnomad-sv` has no working transform, so without `--no-transform` the run prints "Skipping 'gnomad-sv': Unknown transform type: sv_vcf_to_bed ...", installs the other bundles and exits with code 1. With `--no-transform` it also fetches the raw gnomAD-SV VCF, which is not usable as a reference
- `--build BUILD` - genome build, default from config (grch38)
- `--dest DIR` - custom storage directory, given as a path relative to the configured storage root (absolute paths and paths that escape the root are rejected with exit code 1)
- `--no-transform` - download raw file only, skip TSV conversion
- `--no-progress` - suppress progress bar
- `--strict-checksums` - enforce download checksum verification, rejecting bundles lacking recorded SHA-256 digests

### `vartriage bundle list`

Show available bundles and their installation status.

```bash
vartriage bundle list
vartriage bundle list --build grch37
vartriage bundle list --json
```

### `vartriage bundle verify`

Check cryptographic integrity of installed bundles (validates both raw downloads and transformed reference tables).

```bash
vartriage bundle verify
vartriage bundle verify --bundle clinvar
vartriage bundle verify --strict
```

Options:

- `--bundle NAME` - specific bundle to verify
- `--build BUILD` - target genome assembly build
- `--strict` - fail verification if any raw or transformed checksum is missing from the bundle manifest

### `vartriage bundle status`

Show installed bundles, versions, and disk usage.

```bash
vartriage bundle status
```

### `vartriage bundle update-registry`

Print the version, update date and bundle count of the registry bundled with the package. It does not contact the network; remote registry updates are not implemented.

```bash
vartriage bundle update-registry
```

## Using bundles with the pipeline

Pass `--use-bundles` to auto-resolve reference paths from installed bundles:

```bash
vartriage \
  --vcf patient.vcf.gz \
  --output report.json \
  --use-bundles
```

Explicitly passed paths always take precedence over bundles:

```bash
# Uses bundle for gnomAD but a custom ClinVar file
vartriage \
  --vcf patient.vcf.gz \
  --output report.json \
  --use-bundles \
  --clinvar /path/to/my/clinvar.tsv
```

## Storage layout

Bundles are stored at `~/.vartriage/bundles/` by default:

```text
~/.vartriage/
  bundles/
    grch38/
      clinvar/
        raw/clinvar.vcf.gz    # Original download
        clinvar.tsv           # Transformed output
        manifest.json         # Version, checksums, timestamps
      gnomad-exomes-chr22/
        raw/gnomad.exomes.v4.1.1.sites.chr22.vcf.bgz
        gnomad-exomes-chr22.tsv
        manifest.json
```

Override with an environment variable. `--use-bundles` reads bundles only from `~/.vartriage/bundles/` or `$VARTRIAGE_BUNDLE_STORAGE`. The `storage_path` setting in config.toml and `bundle download --dest` affect only the `vartriage bundle` subcommands.

```bash
export VARTRIAGE_BUNDLE_STORAGE=/data/vartriage/bundles
```

## Configuration

Create `~/.vartriage/config.toml` for persistent settings:

```toml
[bundle]
default_build = "grch38"
download_concurrency = 2
storage_path = "~/.vartriage/bundles"
strict_checksums = false
```

The loader also parses `auto_verify` and `[bundle.proxy]` keys, but nothing reads them, so they have no effect. Downloads use Python's urllib, which honours the standard `HTTP_PROXY` and `HTTPS_PROXY` environment variables.

When `strict_checksums` is enabled (or `VARTRIAGE_STRICT_CHECKSUMS=1`), `bundle download` and `bundle verify` require valid, non-empty SHA-256 digests. Strict mode is not applied when `--use-bundles` resolves paths for the pipeline. The bundled registry currently records no raw SHA-256 digests, so strict downloads of registry bundles are refused. The refusal happens before anything is downloaded: `bundle download --bundle NAME` exits 1 with an error, and `--all` skips each bundle without a digest and exits 1. Omit `--strict-checksums` to download without verification.

## Chromosome naming

The bundle transformers automatically handle chromosome name normalization:

- **ClinVar**: Adds `chr` prefix (ClinVar GRCh38 VCF uses bare names)
- **gnomAD**: Already uses `chr` prefix in GRCh38 builds
- **GENCODE**: Already uses `chr` prefix

No manual normalization needed when using bundles.

## Requirements

- `bcftools` (for VCF-to-TSV transformation) OR `pysam` (Python fallback)
- No download tool is needed: downloads use Python's built-in urllib
- Sufficient disk space (check with `vartriage bundle list` before downloading)
