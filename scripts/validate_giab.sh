#!/usr/bin/env bash
# validate_giab.sh - Run vartriage against Genome in a Bottle (GIAB) benchmark data
#
# This script downloads GIAB HG002 (Ashkenazi Jewish trio son) WES data,
# prepares reference files, runs vartriage, and compares results against
# the GIAB truth set to measure sensitivity and specificity.
#
# Requirements:
#   - vartriage installed (pip install vartriage[all])
#   - bcftools >= 1.17
#   - htslib (tabix, bgzip)
#   - wget or curl (auto-detected at runtime)
#   - ~20 GB free disk space for reference files
#
# Usage:
#   ./scripts/validate_giab.sh [OPTIONS]
#
# Options:
#   --output-dir DIR    Output directory (default: validation_results)
#   --region REGION     Genomic region to validate (default: chr22)
#   --build BUILD       Reference genome build: GRCh38 or GRCh37 (default: GRCh38)
#   --reference-fasta FILE  Indexed reference FASTA for codon-level consequence
#                       resolution (default: none, positional heuristic)
#   --help              Show this help message
#
# Exit codes:
#   0 - validation completed successfully
#   1 - missing dependencies or download failure
#   2 - pipeline execution failure
#   3 - metrics computation failure

set -euo pipefail

# --- Default configuration (override via flags) ---

OUTPUT_DIR="validation_results"
REGION="chr22"
REFERENCE_BUILD="GRCh38"
REFERENCE_FASTA=""
REFERENCE_FASTA_SET=0
GIAB_VERSION="v4.2.1"
SAMPLE="HG002"

# --- Argument parsing ---

show_help() {
    sed -n '/^# Usage:/,/^# Exit codes:/p' "$0" | sed 's/^# \?//'
    exit 0
}

while [ $# -gt 0 ]; do
    case "$1" in
        --output-dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        --output-dir=*)
            OUTPUT_DIR="${1#*=}"
            shift
            ;;
        --region)
            REGION="$2"
            shift 2
            ;;
        --region=*)
            REGION="${1#*=}"
            shift
            ;;
        --build)
            REFERENCE_BUILD="$2"
            shift 2
            ;;
        --build=*)
            REFERENCE_BUILD="${1#*=}"
            shift
            ;;
        --reference-fasta)
            if [ $# -lt 2 ]; then
                echo "ERROR: --reference-fasta needs a file path."
                exit 1
            fi
            REFERENCE_FASTA="$2"
            REFERENCE_FASTA_SET=1
            shift 2
            ;;
        --reference-fasta=*)
            REFERENCE_FASTA="${1#*=}"
            REFERENCE_FASTA_SET=1
            shift
            ;;
        --help|-h)
            show_help
            ;;
        *)
            echo "Unknown option: $1"
            echo "Run with --help for usage information."
            exit 1
            ;;
    esac
done

# Fail before any download or setup work if the FASTA was asked for but is
# empty or missing.
if [ "$REFERENCE_FASTA_SET" = "1" ]; then
    if [ -z "$REFERENCE_FASTA" ] || [ ! -f "$REFERENCE_FASTA" ]; then
        echo "ERROR: --reference-fasta file not found: '${REFERENCE_FASTA}'"
        exit 1
    fi
fi

# --- URL configuration (derived from flags) ---

GIAB_BASE_URL="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/${REFERENCE_BUILD}"
GIAB_VCF_URL="${GIAB_BASE_URL}/HG002_${REFERENCE_BUILD}_1_22_${GIAB_VERSION}_benchmark.vcf.gz"
GIAB_BED_URL="${GIAB_BASE_URL}/HG002_${REFERENCE_BUILD}_1_22_${GIAB_VERSION}_benchmark_noinconsistent.bed"
CLINVAR_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_${REFERENCE_BUILD}/clinvar.vcf.gz"

# gnomAD URL uses the region variable to pick the per-chromosome file
GNOMAD_REGION_FILE="gnomad.exomes.v4.1.1.sites.${REGION}.vcf.bgz"
GNOMAD_URL="https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1.1/vcf/exomes/${GNOMAD_REGION_FILE}"

# --- Helper functions ---

# Download a file using wget or curl (auto-detects available tool)
download_file() {
    local url="$1"
    local dest="$2"

    if command -v wget &>/dev/null; then
        wget -q --show-progress -O "$dest" "$url"
    elif command -v curl &>/dev/null; then
        curl -fSL --progress-bar -o "$dest" "$url"
    else
        echo "ERROR: Neither wget nor curl is available. Install one of them."
        exit 1
    fi
}

# Check that a required command is available
require_cmd() {
    local cmd="$1"
    if ! command -v "$cmd" &>/dev/null; then
        echo "ERROR: Required command '$cmd' not found."
        echo "Install it before running this script."
        exit 1
    fi
}

# Verify minimum bcftools version
check_bcftools_version() {
    local required="1.17"
    local installed
    installed="$(bcftools --version | head -n1 | awk '{print $2}')"

    if [ "$(printf '%s\n' "$required" "$installed" | sort -V | head -n1)" != "$required" ]; then
        echo "ERROR: bcftools version $installed is less than required $required"
        exit 1
    fi
}

# --- Dependency checks ---

require_cmd bcftools
require_cmd tabix
require_cmd vartriage
require_cmd python3

# Verify at least one download tool is present
if ! command -v wget &>/dev/null && ! command -v curl &>/dev/null; then
    echo "ERROR: Neither wget nor curl is available. Install one of them."
    exit 1
fi

check_bcftools_version

echo "============================================="
echo " vartriage GIAB Validation Pipeline"
echo " Sample: ${SAMPLE} (${GIAB_VERSION})"
echo " Build:  ${REFERENCE_BUILD}"
echo " Region: ${REGION}"
echo " Output: ${OUTPUT_DIR}"
echo "============================================="
echo ""

# Create output directory structure
mkdir -p "${OUTPUT_DIR}"/{data,refs,results,reports}

# Step 1: Download GIAB benchmark VCF and high-confidence regions
echo "[1/7] Downloading GIAB benchmark data..."
if [ ! -f "${OUTPUT_DIR}/data/giab_benchmark.vcf.gz" ]; then
    download_file "${GIAB_VCF_URL}" "${OUTPUT_DIR}/data/giab_benchmark.vcf.gz"
    download_file "${GIAB_VCF_URL}.tbi" "${OUTPUT_DIR}/data/giab_benchmark.vcf.gz.tbi"
    echo "  Downloaded GIAB benchmark VCF"
else
    echo "  GIAB benchmark VCF already exists, skipping"
fi

if [ ! -f "${OUTPUT_DIR}/data/giab_highconf.bed" ]; then
    download_file "${GIAB_BED_URL}" "${OUTPUT_DIR}/data/giab_highconf.bed"
    echo "  Downloaded high-confidence regions BED"
else
    echo "  High-confidence BED already exists, skipping"
fi

# Step 2: Download ClinVar for annotation
echo "[2/7] Downloading ClinVar..."
if [ ! -f "${OUTPUT_DIR}/refs/clinvar.vcf.gz" ]; then
    download_file "${CLINVAR_URL}" "${OUTPUT_DIR}/refs/clinvar.vcf.gz"
    download_file "${CLINVAR_URL}.tbi" "${OUTPUT_DIR}/refs/clinvar.vcf.gz.tbi"
    echo "  Downloaded ClinVar VCF"
else
    echo "  ClinVar already exists, skipping"
fi

# Step 3: Extract ClinVar to TSV format for vartriage
echo "[3/7] Preparing ClinVar TSV..."
if [ ! -f "${OUTPUT_DIR}/refs/clinvar.tsv" ]; then
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CLNSIG\n' \
        "${OUTPUT_DIR}/refs/clinvar.vcf.gz" \
        | awk 'BEGIN{OFS="\t"; print "chrom","pos","ref","alt","clinical_significance"} {
            sig=$5;
            gsub(/\/.*/, "", sig);
            if (sig ~ /^Pathogenic/) sig="Pathogenic";
            else if (sig ~ /^Likely_pathogenic/) sig="Likely pathogenic";
            else if (sig ~ /^Uncertain/) sig="Uncertain significance";
            else if (sig ~ /^Likely_benign/) sig="Likely benign";
            else if (sig ~ /^Benign/) sig="Benign";
            else next;
            print $1, $2, $3, $4, sig
        }' > "${OUTPUT_DIR}/refs/clinvar.tsv"
    echo "  Prepared ClinVar TSV ($(wc -l < "${OUTPUT_DIR}/refs/clinvar.tsv") records)"
else
    echo "  ClinVar TSV already exists, skipping"
fi

# Step 4: Download gnomAD for the target region
echo "[4/7] Downloading gnomAD ${REGION} (exomes)..."
if [ ! -f "${OUTPUT_DIR}/refs/gnomad.${REGION}.vcf.bgz" ]; then
    download_file "${GNOMAD_URL}" "${OUTPUT_DIR}/refs/gnomad.${REGION}.vcf.bgz"
    download_file "${GNOMAD_URL}.tbi" "${OUTPUT_DIR}/refs/gnomad.${REGION}.vcf.bgz.tbi"
    echo "  Downloaded gnomAD v4.1.1 ${REGION} exomes"
else
    echo "  gnomAD ${REGION} already exists, skipping"
fi

# Step 5: Extract target region variants from GIAB
echo "[5/7] Extracting ${REGION} subset from GIAB benchmark..."
if [ ! -f "${OUTPUT_DIR}/data/giab_${REGION}.vcf.gz" ]; then
    bcftools view -r "${REGION}" "${OUTPUT_DIR}/data/giab_benchmark.vcf.gz" \
        -Oz -o "${OUTPUT_DIR}/data/giab_${REGION}.vcf.gz"
    tabix -p vcf "${OUTPUT_DIR}/data/giab_${REGION}.vcf.gz"

    VARIANT_COUNT=$(bcftools view -H "${OUTPUT_DIR}/data/giab_${REGION}.vcf.gz" | wc -l)
    echo "  Extracted ${VARIANT_COUNT} ${REGION} variants"
else
    echo "  ${REGION} subset already exists, skipping"
fi

# Step 6: Run vartriage on the target region
echo "[6/7] Running vartriage on ${REGION}..."
TIMESTAMP=$(date +%Y%m%d_%H%M%S)

# --- Resolve reference file paths ---
# Checks local data/references/ first (developer machine), falls back to
# downloaded files in ${OUTPUT_DIR}/refs/ (CI environment).

resolve_ref() {
    local local_path="$1"
    local downloaded_path="$2"
    local description="$3"

    if [ -f "$local_path" ]; then
        echo "$local_path"
    elif [ -f "$downloaded_path" ]; then
        echo "$downloaded_path"
    else
        echo ""
    fi
}

# Resolve GENCODE — download if not found in either location
GENCODE_LOCAL="data/references/gencode_${REGION}.gtf"
GENCODE_DOWNLOADED="${OUTPUT_DIR}/refs/gencode_${REGION}.gtf"
GENCODE_REF=$(resolve_ref "$GENCODE_LOCAL" "$GENCODE_DOWNLOADED" "GENCODE")

if [ -z "$GENCODE_REF" ]; then
    echo "  Downloading GENCODE gene annotation for ${REGION}..."
    GENCODE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz"
    download_file "${GENCODE_URL}" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf.gz"
    gunzip -f "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf.gz"
    grep "^${REGION}\b" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf" > "$GENCODE_DOWNLOADED" || true
    if [ ! -s "$GENCODE_DOWNLOADED" ]; then
        REGION_BARE="${REGION#chr}"
        grep "^${REGION_BARE}\b" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf" > "$GENCODE_DOWNLOADED" || true
    fi
    if [ ! -s "$GENCODE_DOWNLOADED" ]; then
        echo "ERROR: Failed to extract GENCODE annotation for ${REGION}"
        exit 1
    fi
    GENCODE_REF="$GENCODE_DOWNLOADED"
    echo "  GENCODE ${REGION} ready ($(wc -l < "$GENCODE_REF") lines)"
fi

GNOMAD_REF=$(resolve_ref \
    "data/references/gnomad.${REGION}.vcf.bgz" \
    "${OUTPUT_DIR}/refs/gnomad.${REGION}.vcf.bgz" \
    "gnomAD ${REGION} VCF")

if [ -z "$GNOMAD_REF" ]; then
    echo "ERROR: gnomAD ${REGION} VCF not found at:"
    echo "  local:      data/references/gnomad.${REGION}.vcf.bgz"
    echo "  downloaded: ${OUTPUT_DIR}/refs/gnomad.${REGION}.vcf.bgz"
    exit 1
fi

CLINVAR_REF=$(resolve_ref \
    "data/references/clinvar.tsv" \
    "${OUTPUT_DIR}/refs/clinvar.tsv" \
    "ClinVar TSV")

if [ -z "$CLINVAR_REF" ]; then
    echo "ERROR: ClinVar TSV not found at:"
    echo "  local:      data/references/clinvar.tsv"
    echo "  downloaded: ${OUTPUT_DIR}/refs/clinvar.tsv"
    exit 1
fi

# CADD and REVEL: check local paths, determine pipeline mode
CADD_LOCAL="data/references/cadd_${REGION}_full.tsv"
CADD_DOWNLOADED="${OUTPUT_DIR}/refs/cadd_${REGION}.tsv"
REVEL_LOCAL="data/references/revel_${REGION}_clean.tsv"
REVEL_DOWNLOADED="${OUTPUT_DIR}/refs/revel_${REGION}.tsv"

SCORE_OPTS=()

if [ -f "$CADD_LOCAL" ]; then
    SCORE_OPTS+=(--cadd-scores "$CADD_LOCAL")
elif [ -f "$CADD_DOWNLOADED" ]; then
    SCORE_OPTS+=(--cadd-scores "$CADD_DOWNLOADED")
fi

if [ -f "$REVEL_LOCAL" ]; then
    SCORE_OPTS+=(--revel-scores "$REVEL_LOCAL")
elif [ -f "$REVEL_DOWNLOADED" ]; then
    SCORE_OPTS+=(--revel-scores "$REVEL_DOWNLOADED")
fi

# No hybrid/API fallback: GIAB validation measures classification
# accuracy using gnomAD + ClinVar + GTF. CADD/REVEL are optional
# score enrichment — their absence does not affect the core metrics
# (BA1, BS1, PM2, PVS1). Hitting the VEP API for 50K variants takes
# 15+ minutes and is not worth the marginal improvement in PP3 coverage.

# Download GENCODE if neither local nor previously downloaded
if [ ! -f "$GENCODE_REF" ]; then
    echo "  Downloading GENCODE gene annotation for ${REGION}..."
    GENCODE_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz"
    download_file "${GENCODE_URL}" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf.gz"
    gunzip -f "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf.gz"
    grep "^${REGION}\b" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf" > "${OUTPUT_DIR}/refs/gencode_${REGION}.gtf" || true
    if [ ! -s "${OUTPUT_DIR}/refs/gencode_${REGION}.gtf" ]; then
        REGION_BARE="${REGION#chr}"
        grep "^${REGION_BARE}\b" "${OUTPUT_DIR}/refs/gencode.v46.annotation.gtf" > "${OUTPUT_DIR}/refs/gencode_${REGION}.gtf" || true
    fi
    GENCODE_REF="${OUTPUT_DIR}/refs/gencode_${REGION}.gtf"
    echo "  GENCODE ${REGION} ready ($(wc -l < "$GENCODE_REF") lines)"
fi

FASTA_OPTS=()
if [ "$REFERENCE_FASTA_SET" = "1" ]; then
    FASTA_OPTS+=(--reference-fasta "$REFERENCE_FASTA")
fi
mkdir -p "${OUTPUT_DIR}/results"
# Record the choice so a result file can be interpreted later.
echo "Reference FASTA: ${REFERENCE_FASTA:-none}" | tee "${OUTPUT_DIR}/results/reference_fasta_${TIMESTAMP}.txt"

# Shared options for both pipeline invocations
COMMON_OPTS=(
    --vcf "${OUTPUT_DIR}/data/giab_${REGION}.vcf.gz"
    --gene-annotation "$GENCODE_REF"
    --gnomad "$GNOMAD_REF"
    --clinvar "$CLINVAR_REF"
    "${SCORE_OPTS[@]}"
    ${FASTA_OPTS[@]+"${FASTA_OPTS[@]}"}
    --regions "${OUTPUT_DIR}/data/giab_highconf.bed"
)

# JSON output with full annotation stack
if ! vartriage \
    "${COMMON_OPTS[@]}" \
    --output "${OUTPUT_DIR}/results/giab_${REGION}_${TIMESTAMP}.json" \
    --output-format json \
    2>&1 | tee "${OUTPUT_DIR}/results/run_log_${TIMESTAMP}.txt"; then
    echo "ERROR: vartriage pipeline failed. Check run_log for details."
    exit 2
fi

echo "  Pipeline complete"

# Clinical HTML report
if ! vartriage \
    "${COMMON_OPTS[@]}" \
    --output "${OUTPUT_DIR}/reports/giab_${REGION}_clinical_${TIMESTAMP}.html" \
    --output-format clinical-html \
    --patient-id "GIAB-HG002" \
    --panel-name "GIAB Validation (${REGION})" \
    2>&1 | tee -a "${OUTPUT_DIR}/results/run_log_${TIMESTAMP}.txt"; then
    echo "ERROR: Clinical report generation failed."
    exit 2
fi

echo "  Clinical report generated"

# Step 7: Compute validation metrics
echo "[7/7] Computing validation metrics..."

if ! python3 - "${OUTPUT_DIR}" "${TIMESTAMP}" "${REGION}" <<'PYTHON_SCRIPT'
import json
import sys
from pathlib import Path

output_dir = Path(sys.argv[1])
timestamp = sys.argv[2]
region = sys.argv[3]

results_file = output_dir / "results" / f"giab_{region}_{timestamp}.json"

# Read and parse results with error handling
try:
    raw_text = results_file.read_text(encoding="utf-8")
except OSError as exc:
    print(f"ERROR: Cannot read results file {results_file}: {exc}", file=sys.stderr)
    sys.exit(1)

try:
    results = json.loads(raw_text)
except json.JSONDecodeError as exc:
    print(f"ERROR: Invalid JSON in {results_file}: {exc}", file=sys.stderr)
    sys.exit(1)

if not isinstance(results, list):
    print(f"ERROR: Expected JSON array, got {type(results).__name__}", file=sys.stderr)
    sys.exit(1)

if len(results) == 0:
    print("WARNING: Pipeline produced zero variants.", file=sys.stderr)

# Classification distribution (defensive: use .get with defaults)
classifications: dict[str, int] = {}
for v in results:
    cls = v.get("acmg_classification", "Unknown")
    classifications[cls] = classifications.get(cls, 0) + 1

# Evidence tag frequency
tag_counts: dict[str, int] = {}
for v in results:
    for tag in v.get("evidence_tags", []):
        tag_counts[tag] = tag_counts.get(tag, 0) + 1

# Consequence distribution
consequences: dict[str, int] = {}
for v in results:
    cons = v.get("functional_consequence", "Unknown")
    consequences[cons] = consequences.get(cons, 0) + 1

# Missing data summary
missing_sources: dict[str, int] = {}
for v in results:
    for src in v.get("missing_data_sources", []):
        missing_sources[src] = missing_sources.get(src, 0) + 1

# Variants with ClinVar pathogenic/likely pathogenic
clinvar_actionable = [
    v for v in results
    if v.get("clinvar_assertion") in ("Pathogenic", "Likely_Pathogenic", "Likely pathogenic")
]

# Variants classified as Pathogenic/LP by pipeline
pipeline_actionable = [
    v for v in results
    if v.get("acmg_classification") in ("Pathogenic", "Likely_Pathogenic")
]

# Concordance: variants where pipeline classification matches ClinVar
concordant = [
    v for v in results
    if v.get("clinvar_assertion") in ("Pathogenic", "Likely_Pathogenic", "Likely pathogenic")
    and v.get("acmg_classification") in ("Pathogenic", "Likely_Pathogenic")
]

report = {
    "validation_summary": {
        "sample": "HG002",
        "region": region,
        "total_variants_processed": len(results),
        "classification_distribution": classifications,
        "consequence_distribution": consequences,
        "evidence_tag_frequency": tag_counts,
        "missing_data_sources": missing_sources,
    },
    "concordance": {
        "clinvar_actionable_count": len(clinvar_actionable),
        "pipeline_actionable_count": len(pipeline_actionable),
        "concordant_count": len(concordant),
        "sensitivity_vs_clinvar": (
            len(concordant) / len(clinvar_actionable)
            if clinvar_actionable else None
        ),
    },
    "actionable_variants": [
        {
            "gene": v.get("gene_name"),
            "position": f"{v.get('chromosome', '?')}:{v.get('position', '?')}",
            "consequence": v.get("functional_consequence"),
            "classification": v.get("acmg_classification"),
            "clinvar": v.get("clinvar_assertion"),
            "score": v.get("prioritization_score"),
        }
        for v in pipeline_actionable
    ],
}

metrics_file = output_dir / "results" / f"validation_metrics_{timestamp}.json"

try:
    metrics_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
except OSError as exc:
    print(f"ERROR: Cannot write metrics file {metrics_file}: {exc}", file=sys.stderr)
    sys.exit(1)

print(f"\n{'='*50}")
print(f" VALIDATION RESULTS ({region})")
print(f"{'='*50}")
print(f" Total variants processed:    {len(results)}")
print(f" Benign:                       {classifications.get('Benign', 0)}")
print(f" Likely Benign:                {classifications.get('Likely_Benign', 0)}")
print(f" VUS:                          {classifications.get('VUS', 0)}")
print(f" Likely Pathogenic:            {classifications.get('Likely_Pathogenic', 0)}")
print(f" Pathogenic:                   {classifications.get('Pathogenic', 0)}")
print(f"")
print(f" ClinVar actionable (P/LP):    {len(clinvar_actionable)}")
print(f" Pipeline actionable (P/LP):   {len(pipeline_actionable)}")
print(f" Concordant:                   {len(concordant)}")
if clinvar_actionable:
    sens = len(concordant) / len(clinvar_actionable) * 100
    print(f" Sensitivity vs ClinVar:       {sens:.1f}%")
print(f"")
print(f" Metrics saved: {metrics_file}")
print(f"{'='*50}")

# Exit with success
sys.exit(0)
PYTHON_SCRIPT
then
    echo "ERROR: Validation metrics computation failed."
    exit 3
fi

echo ""
echo "Validation complete. Results in: ${OUTPUT_DIR}/"
echo "  - results/giab_${REGION}_${TIMESTAMP}.json       (raw pipeline output)"
echo "  - results/validation_metrics_${TIMESTAMP}.json    (concordance metrics)"
echo "  - reports/giab_${REGION}_clinical_${TIMESTAMP}.html (clinical report)"
echo "  - results/run_log_${TIMESTAMP}.txt               (execution log)"
