"""Run the classifier over a truth-set VCF and report accuracy metrics.

Driver for the validation-benchmarks runner. Builds a pipeline config from
the given reference files, runs the truth VCF through classification, and
feeds the result to BenchmarkRunner. Writes a JSON metrics summary.

Scope note: with chr22-only gnomAD/CADD this is a HARNESS CHECK, not a
release figure. The release figures come from the full-genome run with
genome-wide references.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Iterable, Iterator
from pathlib import Path

from vartriage.mito.genetic_code import is_mitochondrial
from vartriage.models.config import (
    AnnotationConfig,
    PipelineConfig,
    PrioritizationConfig,
)
from vartriage.models.resolution import ResolutionState
from vartriage.models.variant import ClassifiedVariant
from vartriage.pipeline import Pipeline
from vartriage.validation.benchmark import BenchmarkReport, BenchmarkRunner


class LookupFailureCounter:
    """Counts classified variants whose remote gnomAD lookup failed.

    Mitochondrial variants are not counted: the gnomAD v4 release has no
    chrM file, so their lookups never reach the remote.
    """

    def __init__(self) -> None:
        self.count = 0

    def watch(
        self, classified: Iterable[ClassifiedVariant]
    ) -> Iterator[ClassifiedVariant]:
        """Yield ``classified`` unchanged, counting failed lookups on the way."""
        failed = ResolutionState.LOOKUP_FAILED
        for item in classified:
            annotated = item.scored.annotated
            lookup_failed = (
                annotated.frequency_state is failed
                or annotated.population_frequency_state is failed
            )
            if lookup_failed and not is_mitochondrial(annotated.variant.chrom):
                self.count += 1
            yield item


def _report_to_dict(report: BenchmarkReport, scope: str) -> dict:
    def metric(m):
        return {
            "value": round(m.value, 4),
            "ci_low": round(m.low, 4),
            "ci_high": round(m.high, 4),
            "n": m.denominator,
            "underpowered": m.underpowered,
        }

    return {
        "scope": scope,
        "truth_total": report.truth_total,
        "matched": report.matched,
        "unmatched_truth": report.unmatched_truth,
        "metrics": {
            "ppv": metric(report.ppv),
            "sensitivity": metric(report.sensitivity),
            "specificity": metric(report.specificity),
            "npv": metric(report.npv),
        },
        "cohen_kappa": round(report.cohen_kappa, 4),
        "counts": report.counts,
        "confusion": report.confusion,
        **({"vus_tier": report.vus_tier} if report.vus_tier is not None else {}),
        **(
            {"by_consequence": report.by_consequence}
            if report.by_consequence is not None
            else {}
        ),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Benchmark against a truth set.")
    parser.add_argument("--truth-vcf", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--gnomad", type=Path, default=None)
    parser.add_argument("--revel", type=Path, default=None)
    parser.add_argument("--cadd", type=Path, default=None)
    parser.add_argument("--fasta", type=Path, default=None)
    parser.add_argument(
        "--gnomad-remote",
        default=None,
        help="Remote gnomAD preset name or URL (e.g. gnomad-exomes-v4-grch38). "
        "Supplies allele frequencies by HTTP range query when no local "
        "--gnomad is given, so BA1/BS1/BS2/PM2 fire genome-wide.",
    )
    parser.add_argument(
        "--remote-cache",
        type=Path,
        default=None,
        help="SQLite file for cached remote lookups. Defaults to ~/.vartriage/"
        "remote_cache.db. Give a fresh path for a run that must not depend on "
        "earlier cache contents.",
    )
    parser.add_argument(
        "--cadd-remote",
        default=None,
        help="Remote CADD preset name or URL (e.g. cadd-v1.7-grch38).",
    )
    parser.add_argument(
        "--knowledge-dir",
        type=Path,
        default=None,
        help="Optional path to directory containing knowledge base TSVs.",
    )
    parser.add_argument(
        "--spliceai-from-gnomad",
        action="store_true",
        help="Use the SpliceAI score carried on gnomAD records (needs --gnomad-remote).",
    )
    parser.add_argument(
        "--stratify",
        action="store_true",
        help="Add per-consequence sensitivity and benign recall to the output.",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--scope", default="harness")
    args = parser.parse_args(argv)

    for label, path in [
        ("truth VCF", args.truth_vcf),
        ("labels", args.labels),
        ("GTF", args.gtf),
    ]:
        if not path.exists():
            print(f"error: {label} not found: {path}", file=sys.stderr)
            return 1

    remote = None
    if args.gnomad_remote is not None or args.cadd_remote is not None:
        from vartriage.remote.config import RemoteTabixConfig

        cache_options = (
            {"cache_path": args.remote_cache} if args.remote_cache is not None else {}
        )
        remote = RemoteTabixConfig(
            gnomad_remote_url=args.gnomad_remote,
            cadd_remote_url=args.cadd_remote,
            cache_ttl_days=-1,
            **cache_options,
        )

    knowledge = None
    if args.knowledge_dir is not None:
        from vartriage.knowledge.config import KnowledgeBaseConfig

        knowledge = KnowledgeBaseConfig(data_dir=args.knowledge_dir)

    config = PipelineConfig(
        vcf_path=args.truth_vcf,
        output_path=args.out.with_suffix(".classified.json"),
        annotation=AnnotationConfig(
            gene_annotation_path=args.gtf,
            gnomad_path=args.gnomad,
            reference_fasta_path=args.fasta,
        ),
        prioritization=PrioritizationConfig(
            revel_scores_path=args.revel,
            cadd_scores_path=args.cadd,
            spliceai_from_gnomad=args.spliceai_from_gnomad,
        ),
        remote=remote,
        knowledge=knowledge,
    )

    pipeline = Pipeline(config)
    runner = BenchmarkRunner(args.labels, stratify=args.stratify)
    counter = LookupFailureCounter()
    report = runner.evaluate(counter.watch(pipeline.run_to_classification()))

    result = _report_to_dict(report, args.scope)
    # Counted from this run's own classifications, so a cache shared with
    # another run cannot hide a lookup this run used without completing.
    result["remote_lookup_failures"] = counter.count if remote is not None else None
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2), encoding="utf-8")

    ppv = report.ppv
    sens = report.sensitivity
    spec = report.specificity
    npv = report.npv
    print(f"[{args.scope}] matched {report.matched}/{report.truth_total}")
    print(
        f"  PPV         {ppv.value:.3f}  95% CI [{ppv.low:.3f}, {ppv.high:.3f}]"
        f"  n={ppv.denominator}"
    )
    print(
        f"  sensitivity {sens.value:.3f}  95% CI [{sens.low:.3f}, {sens.high:.3f}]"
        f"  n={sens.denominator}"
    )
    print(
        f"  specificity {spec.value:.3f}  95% CI [{spec.low:.3f}, {spec.high:.3f}]"
        f"  n={spec.denominator}"
    )
    print(
        f"  NPV         {npv.value:.3f}  95% CI [{npv.low:.3f}, {npv.high:.3f}]"
        f"  n={npv.denominator}"
    )
    print(f"  Cohen kappa {report.cohen_kappa:.3f}")
    print(f"  counts      {report.counts}")
    print(f"  written to  {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
