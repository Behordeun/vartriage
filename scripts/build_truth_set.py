"""Build a ClinVar expert-curated truth set for validation benchmarking.

Implements the truth-set construction stage of the validation-benchmarks
spec: filter a ClinVar GRCh38 VCF to the two highest-confidence review
tiers, exclude conflicting interpretations, split into a pathogenic
(P/LP) positive set and a benign (B/LB) negative set, normalize each
variant through the pipeline's own normalizer, and emit a truth VCF plus
a labels TSV.

The ClinVar release is pinned by filename (clinvar_YYYYMMDD.vcf.gz) and
recorded in the provenance sidecar for reproducibility.

Usage:
    python scripts/build_truth_set.py \
        --clinvar /path/to/clinvar_20260928.vcf.gz \
        --out-dir validation_results/truth_set
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import TextIO

from vartriage._internal.normalizer import VariantNormalizer

# The two review tiers that constitute an expert-curated truth set.
_TRUTH_REVIEW_STATUSES: frozenset[str] = frozenset(
    {
        "reviewed_by_expert_panel",
        "practice_guideline",
    }
)

# CLNSIG tokens that place a variant in the positive (pathogenic) set.
_POSITIVE_SIG: frozenset[str] = frozenset(
    {
        "Pathogenic",
        "Likely_pathogenic",
        "Pathogenic/Likely_pathogenic",
    }
)

# CLNSIG tokens that place a variant in the negative (benign) set.
_NEGATIVE_SIG: frozenset[str] = frozenset(
    {
        "Benign",
        "Likely_benign",
        "Benign/Likely_benign",
    }
)

# CLNSIG token for the optional expert-VUS tier (--include-vus).
_VUS_SIG = "Uncertain_significance"


@dataclass
class _Counters:
    """Running tally of filtering decisions for the provenance record."""

    total: int = 0
    wrong_review_status: int = 0
    conflicting: int = 0
    unmapped_significance: int = 0
    positive: int = 0
    negative: int = 0
    vus: int = 0
    normalization_failed: int = 0
    dropped_reasons: dict[str, int] = field(default_factory=dict)


def _parse_info(info: str) -> dict[str, str]:
    """Parse a VCF INFO column into a flat key->value dict (flags map to '')."""
    fields: dict[str, str] = {}
    for item in info.split(";"):
        if "=" in item:
            key, _, value = item.partition("=")
            fields[key] = value
        else:
            fields[item] = ""
    return fields


def _review_status_ok(info: dict[str, str]) -> bool:
    """True when CLNREVSTAT is one of the truth-set review tiers."""
    return info.get("CLNREVSTAT", "") in _TRUTH_REVIEW_STATUSES


def _classify_significance(
    info: dict[str, str], include_vus: bool = False
) -> str | None:
    """Map CLNSIG to 'positive', 'negative', 'vus' or None (not a truth label).

    'vus' is returned only when ``include_vus`` is set, so the default truth
    set keeps its two tiers.

    A record carrying a conflicting classification is rejected here, since
    the review-status filter already excludes the conflicting tier but a
    CLNSIGCONF field is a second guard.
    """
    if info.get("CLNSIGCONF"):
        return None
    sig = info.get("CLNSIG", "")
    if sig in _POSITIVE_SIG:
        return "positive"
    if sig in _NEGATIVE_SIG:
        return "negative"
    if include_vus and sig == _VUS_SIG:
        return "vus"
    return None


def _gene_symbol(info: dict[str, str]) -> str:
    """Extract the first gene symbol from GENEINFO (symbol:id|symbol:id)."""
    geneinfo = info.get("GENEINFO", "")
    if not geneinfo:
        return ""
    return geneinfo.split("|")[0].split(":")[0]


def _open_maybe_gzip(path: Path):
    """Open a plain or gzipped text file transparently."""
    if path.suffix == ".gz" or path.suffix == ".bgz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def _read_contigs(fasta_path: Path) -> list[tuple[str, int]]:
    """Read (contig, length) pairs from the FASTA .fai index.

    The truth VCF declares these contigs so pysam parses it without a
    tabix index and the records survive header validation. Returns an
    empty list when the index is absent, in which case the VCF simply
    carries no contig lines.
    """
    fai = Path(str(fasta_path) + ".fai")
    if not fai.exists():
        return []
    contigs: list[tuple[str, int]] = []
    with open(fai, encoding="utf-8") as handle:
        for line in handle:
            cols = line.split("\t")
            if len(cols) >= 2:
                try:
                    contigs.append((cols[0], int(cols[1])))
                except ValueError:
                    continue
    return contigs


def _normalise_chrom(chrom: str) -> str:
    """Convert bare ClinVar chromosome names to chr-prefixed form."""
    if chrom.startswith("chr"):
        return chrom
    return "chrM" if chrom == "MT" else f"chr{chrom}"


def _process_record(
    cols: list[str],
    counters: _Counters,
    normalizer: VariantNormalizer,
    include_vus: bool,
) -> tuple[str, int, str, str, str, str, str] | None:
    """Validate, filter and normalise one VCF record.

    Returns ``(chrom, pos, ref, alt, vid, clnsig, label)`` on success,
    or ``None`` when the record should be skipped.
    """
    chrom = _normalise_chrom(cols[0])
    pos, vid, ref, alt = cols[1], cols[2], cols[3], cols[4]

    if alt in (".", "") or "," in alt:
        counters.dropped_reasons["multiallelic_or_no_alt"] = (
            counters.dropped_reasons.get("multiallelic_or_no_alt", 0) + 1
        )
        return None

    info = _parse_info(cols[7])

    if not _review_status_ok(info):
        counters.wrong_review_status += 1
        return None

    if info.get("CLNSIGCONF"):
        counters.conflicting += 1
        return None

    label = _classify_significance(info, include_vus)
    if label is None:
        counters.unmapped_significance += 1
        return None

    try:
        chrom, pos, ref, alt = normalizer.normalize(chrom, int(pos), ref, alt)
    except (ValueError, TypeError, KeyError):
        counters.normalization_failed += 1
        return None

    return chrom, pos, ref, alt, vid, info.get("CLNSIG", ""), label


def _write_record(
    vcf_fh: TextIO,
    labels_fh: TextIO,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    vid: str,
    clnsig: str,
    label: str,
    gene: str,
    revstat: str,
) -> None:
    """Write one truth record to the VCF and the labels TSV."""
    vcf_fh.write(
        f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t"
        f"100\tPASS\tCLNSIG={clnsig};CLNREVSTAT={revstat}\n"
    )
    labels_fh.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{gene}\t{clnsig}\t{label}\n")


def _increment_label_counter(counters: _Counters, label: str) -> None:
    """Count one written record under its truth label."""
    if label == "positive":
        counters.positive += 1
    elif label == "vus":
        counters.vus += 1
    else:
        counters.negative += 1


def build_truth_set(
    clinvar_path: Path,
    out_dir: Path,
    fasta_path: Path,
    include_vus: bool = False,
) -> _Counters:
    """Construct the truth set from a ClinVar VCF; write VCF + labels + provenance.

    With ``include_vus`` the expert-panel VUS assertions are kept as a third
    tier labelled 'vus'. Without it the output is the two-tier set.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    normalizer = VariantNormalizer(fasta_path)
    counters = _Counters()

    vcf_out = out_dir / "truth_set.vcf"
    labels_out = out_dir / "truth_labels.tsv"
    # Write to temporary names and rename at the end, so an interrupted build
    # never leaves a truncated truth set under the final names.
    vcf_tmp = out_dir / "truth_set.vcf.partial"
    labels_tmp = out_dir / "truth_labels.tsv.partial"

    try:
        _write_truth_files(
            clinvar_path,
            fasta_path,
            normalizer,
            counters,
            include_vus,
            vcf_tmp,
            labels_tmp,
        )
    except BaseException:
        vcf_tmp.unlink(missing_ok=True)
        labels_tmp.unlink(missing_ok=True)
        raise
    vcf_tmp.replace(vcf_out)
    labels_tmp.replace(labels_out)

    _write_provenance(clinvar_path, out_dir, counters, include_vus)
    return counters


def _write_truth_files(
    clinvar_path: Path,
    fasta_path: Path,
    normalizer: VariantNormalizer,
    counters: _Counters,
    include_vus: bool,
    vcf_out: Path,
    labels_out: Path,
) -> None:
    """Stream the ClinVar VCF and write the truth VCF and labels TSV."""
    with (
        _open_maybe_gzip(clinvar_path) as source,
        open(vcf_out, "w", encoding="utf-8") as vcf_fh,
        open(labels_out, "w", encoding="utf-8") as labels_fh,
    ):
        vcf_fh.write("##fileformat=VCFv4.2\n")
        vcf_fh.write(f"##source=build_truth_set.py from {clinvar_path.name}\n")
        for contig, length in _read_contigs(fasta_path):
            vcf_fh.write(f"##contig=<ID={contig},length={length}>\n")
        vcf_fh.write(
            '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="truth sig">\n'
        )
        vcf_fh.write(
            '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="review status">\n'
        )
        vcf_fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        labels_fh.write("chrom\tpos\tref\talt\tgene\tclinvar_class\tlabel\n")

        for line in source:
            if line.startswith("#"):
                continue
            counters.total += 1
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            result = _process_record(cols, counters, normalizer, include_vus)
            if result is None:
                continue
            chrom, pos, ref, alt, vid, clnsig, label = result
            info = _parse_info(cols[7])
            _write_record(
                vcf_fh,
                labels_fh,
                chrom,
                pos,
                ref,
                alt,
                vid,
                clnsig,
                label,
                _gene_symbol(info),
                info.get("CLNREVSTAT", ""),
            )
            _increment_label_counter(counters, label)


def _write_provenance(
    clinvar_path: Path,
    out_dir: Path,
    counters: _Counters,
    include_vus: bool = False,
) -> None:
    """Record the pinned release and exact filters for reproducibility."""
    provenance: dict[str, object] = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "clinvar_source": clinvar_path.name,
        "reference": "GRCh38",
        "filters": {
            "review_status": sorted(_TRUTH_REVIEW_STATUSES),
            "positive_significance": sorted(_POSITIVE_SIG),
            "negative_significance": sorted(_NEGATIVE_SIG),
            "conflicting_excluded": True,
            "multiallelic_excluded": True,
        },
        "counts": {
            "total_records": counters.total,
            "positive": counters.positive,
            "negative": counters.negative,
            "truth_set_size": counters.positive + counters.negative,
            "rejected_wrong_review_status": counters.wrong_review_status,
            "rejected_conflicting": counters.conflicting,
            "rejected_unmapped_significance": counters.unmapped_significance,
            "rejected_normalization_failed": counters.normalization_failed,
            "dropped_reasons": counters.dropped_reasons,
        },
    }
    if include_vus:
        # Added only for the three-tier set, so the two-tier provenance file
        # keeps its existing shape.
        provenance["filters"]["vus_significance"] = [_VUS_SIG]  # type: ignore[index]
        provenance["counts"]["vus"] = counters.vus  # type: ignore[index]
        provenance["counts"]["truth_set_size"] += counters.vus  # type: ignore[index]
    (out_dir / "truth_set_provenance.json").write_text(
        json.dumps(provenance, indent=2), encoding="utf-8"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build a ClinVar truth set.")
    parser.add_argument(
        "--clinvar", required=True, type=Path, help="Pinned ClinVar GRCh38 VCF."
    )
    parser.add_argument("--out-dir", required=True, type=Path, help="Output directory.")
    parser.add_argument(
        "--fasta",
        type=Path,
        default=Path("data/references/GRCh38.primary_assembly.genome.fa"),
        help="Indexed GRCh38 reference FASTA used for left-alignment.",
    )
    parser.add_argument(
        "--include-vus",
        action="store_true",
        help="Keep expert-panel VUS assertions as a third tier labelled 'vus'.",
    )
    args = parser.parse_args(argv)

    if not args.clinvar.exists():
        print(f"error: ClinVar file not found: {args.clinvar}", file=sys.stderr)
        return 1
    if not args.fasta.exists():
        print(f"error: reference FASTA not found: {args.fasta}", file=sys.stderr)
        return 1

    counters = build_truth_set(args.clinvar, args.out_dir, args.fasta, args.include_vus)
    size = counters.positive + counters.negative + counters.vus
    print(f"Truth set written to {args.out_dir}")
    print(f"  positive (P/LP): {counters.positive}")
    print(f"  negative (B/LB): {counters.negative}")
    if args.include_vus:
        print(f"  vus:             {counters.vus}")
    print(f"  total:           {size}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
