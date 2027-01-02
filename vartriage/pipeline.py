"""Top-level pipeline orchestrator for variant prioritization.

Connects all processing stages: VCF ingestion → quality filtering →
annotation → prioritization → ACMG classification → report generation.
Manages configuration validation at construction (fail-fast), warning
accumulation across stages, and batch-based memory management.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, Any, Protocol, cast

from vartriage._internal.path_safety import resolve_path
from vartriage._internal.warning_accumulator import WarningAccumulator
from vartriage.annotation.clinvar_protein_index import ClinVarProteinIndex
from vartriage.annotation.engine import AnnotationEngine
from vartriage.annotation.genotype import attach_genotype_fields
from vartriage.classification.acmg import ACMGClassifier
from vartriage.filter.quality_filter import QualityFilter
from vartriage.io.exceptions import ReferenceFileError
from vartriage.io.vcf_parser import VCFParser
from vartriage.knowledge.lof_mechanism import (
    LofMechanismGeneSet,
    default_lof_mechanism_path,
)
from vartriage.mito.genetic_code import is_mitochondrial
from vartriage.models.config import (
    SUPPORTED_GENOME_BUILDS,
    AnnotationConfig,
    PipelineConfig,
    PrioritizationConfig,
)
from vartriage.models.variant import AnnotatedVariant, ClassifiedVariant, Variant
from vartriage.prioritization.engine import PrioritizationEngine
from vartriage.reporting.generator import ReportGenerator

if TYPE_CHECKING:
    from vartriage.filter.inheritance_filter import InheritanceFilter
    from vartriage.knowledge.annotator import GeneKnowledgeAnnotator  # noqa: F401

logger = logging.getLogger(__name__)

# Private info key under which a variant carries its own annotation through
# the inheritance filter on the compound-het path. The leading underscore
# matches _pysam_samples, another key that never reaches the report.
_CARRIED_ANNOTATION_KEY = "_annotated_variant"


class VariantAnnotator(Protocol):
    """Annotation stage interface shared by the local and API engines."""

    def annotate(self, variants: Iterator[Variant]) -> Iterator[AnnotatedVariant]:
        """Annotate a variant stream."""
        ...


class Pipeline:
    """Top-level orchestrator for the variant prioritization pipeline.

    Connects all stages and manages configuration validation, streaming
    variants through the pipeline while maintaining memory bounds suitable
    for whole-genome scale datasets (4M+ variants, <2GB RSS).

    The pipeline validates all configuration parameters at construction
    time (fail-fast). The ``run`` method then executes the full processing
    chain: parsing → filtering → annotation → prioritization →
    classification → report generation.

    Parameters
    ----------
    config : PipelineConfig
        Complete configuration for all pipeline stages.

    Raises
    ------
    ValueError
        If any configuration parameter is invalid (out-of-range thresholds,
        invalid batch sizes, unsupported formats).
    FileNotFoundError
        If any required reference file is missing.
    """

    def __init__(self, config: PipelineConfig) -> None:
        if config.use_bundles:
            # Deferred import: the bundle package pulls in the downloader.
            from vartriage.bundle.resolve import apply_bundles

            config = apply_bundles(config)
        self._config = config
        self._warning_accumulator = WarningAccumulator(config.missing_data)
        self._validate_config(config)

        # NMD-escape lookup is built lazily from the GTF and cached. The
        # sentinel False means "not yet built"; None means "built, unavailable".
        self._nmd_lookup_cached: object | bool | None = False

        # Gene-disease linkage annotator: constructed once, reused across runs
        self._gene_knowledge_annotator = None  # type: GeneKnowledgeAnnotator | None
        if config.knowledge is not None:
            from vartriage.knowledge.annotator import (
                GeneKnowledgeAnnotator,
            )

            self._gene_knowledge_annotator = GeneKnowledgeAnnotator(config.knowledge)

    @property
    def _mito_enabled(self) -> bool:
        """Whether mitochondrial analysis is active."""
        if self._config.mito is not None:
            return self._config.mito.enabled
        # Auto-enabled by default (no explicit config needed)
        return True

    @property
    def mito_results(self) -> list[Any] | None:
        """Access mitochondrial classification results from the last run.

        Returns None if mitochondrial analysis was disabled or no chrM
        variants were present in the input.
        """
        return getattr(self, "_mito_results", None)

    @property
    def warning_accumulator(self) -> WarningAccumulator:
        """Access the warning accumulator tracking MissingDataWarnings.

        Returns
        -------
        WarningAccumulator
            The shared warning accumulator for the current pipeline run.
        """
        return self._warning_accumulator

    def _build_stages(
        self,
    ) -> tuple[
        QualityFilter,
        AnnotationEngine | None,
        object,
        PrioritizationEngine,
        ACMGClassifier,
        ReportGenerator,
    ]:
        """Construct all pipeline stage objects."""
        quality_filter = QualityFilter(self._config.quality_filter)

        annotation_engine: AnnotationEngine | None = None
        api_annotation_engine = None

        if self._config.api is not None:
            api_annotation_engine = self._build_api_annotation_engine()

        if api_annotation_engine is None and self._config.annotation is not None:
            annotation_engine = AnnotationEngine(self._config.annotation)

        # Inject remote gnomAD backend when no local gnomAD and remote is configured
        self._inject_remote_gnomad(annotation_engine)
        self._warn_if_gnomad_spliceai_unavailable(annotation_engine)

        prioritization_engine = PrioritizationEngine(
            self._config.prioritization, remote_config=self._config.remote
        )
        acmg_classifier = self._build_acmg_classifier()
        report_generator = ReportGenerator(
            self._config.report,
            clinical_config=self._config.clinical_report,
            reference_checksums=(
                self._compute_reference_checksums()
                if self._config.clinical_report is not None
                else None
            ),
        )
        return (
            quality_filter,
            annotation_engine,
            api_annotation_engine,
            prioritization_engine,
            acmg_classifier,
            report_generator,
        )

    def _run_qc_pass(self, vcf_path: Path) -> Any:
        """Run the QC pre-flight pass if configured.

        Reads the VCF independently (separate file handle) to compute
        population-level summary statistics. When --strict-qc is active,
        raises SystemExit(3) on any FAIL-level metric.

        Returns the QCReport or None if QC is skipped.
        """
        qc_config = self._config.qc
        if qc_config is None or qc_config.skip:
            self._qc_report = None
            return None

        from vartriage.qc.metrics import compute_qc_metrics
        from vartriage.qc.report import print_qc_stderr
        from vartriage.qc.validator import QCStatus, QCValidator

        sample_id = qc_config.sample_id
        if sample_id is None and self._config.sample is not None:
            sample_id = self._config.sample.sample_name

        logger.info("Running QC pre-flight pass (assay: %s)", qc_config.assay_type)
        metrics = compute_qc_metrics(vcf_path, sample_id=sample_id)

        validator = QCValidator(qc_config)
        report = validator.validate(metrics)

        print_qc_stderr(report)
        self._qc_report = report

        if qc_config.strict and report.overall_status == QCStatus.FAIL:
            failed_checks = [c for c in report.checks if c.status == QCStatus.FAIL]
            fail_msg = "; ".join(c.message for c in failed_checks)
            logger.error("QC FAIL (strict mode): %s", fail_msg)
            import sys

            print(
                f"Error: QC pre-flight FAILED (strict mode): {fail_msg}",
                file=sys.stderr,
            )
            sys.exit(3)

        return report

    @property
    def qc_report(self) -> Any:
        """Access the QC report from the last run. None if QC was skipped."""
        return getattr(self, "_qc_report", None)

    def _generate_report(
        self,
        report_generator: ReportGenerator,
        classified: Iterator[ClassifiedVariant],
        output_path: Path,
        vcf_path: Path,
        mito_results: list[Any] | None = None,
    ) -> Path:
        """Dispatch report generation for VCF and non-VCF formats.

        When mito_results are present, uses mito-aware writers routed
        through ReportGenerator's atomic write logic (temp file + rename).
        """
        self._mito_results = mito_results
        fmt = self._config.report.output_format

        if fmt == "vcf":
            return report_generator.generate(classified, output_path, vcf_path)

        # For JSON/CSV with mito results, use mito-aware writers via
        # the atomic write strategy (temp file + os.replace)
        if mito_results and fmt in ("json", "csv"):
            return self._generate_mito_report(
                classified, output_path, fmt, mito_results
            )

        # Clinical formats always carry the QC report (when QC ran) so the
        # Sample Quality Control section renders regardless of mito presence.
        if fmt.startswith("clinical-"):
            return report_generator.generate(
                classified,
                output_path,
                mito_results=mito_results,
                qc_report=self.qc_report,
            )

        return report_generator.generate(classified, output_path)

    def _generate_mito_report(
        self,
        classified: Iterator[ClassifiedVariant],
        output_path: Path,
        fmt: str,
        mito_results: list[Any],
    ) -> Path:
        """Write mito-aware JSON/CSV with atomic temp-file strategy."""
        import os
        import tempfile

        from vartriage._internal.path_safety import resolve_path as _rp

        resolved = _rp(output_path)
        resolved.parent.mkdir(parents=True, exist_ok=True)

        tmp_fd, tmp_name = tempfile.mkstemp(
            dir=resolved.parent,
            prefix=".report_mito_",
            suffix=f".{fmt}.tmp",
        )
        os.close(tmp_fd)
        tmp_path = Path(tmp_name)

        try:
            if fmt == "json":
                from vartriage.reporting.json_writer import write_json_with_mito

                write_json_with_mito(classified, tmp_path, mito_results)
            else:
                from vartriage.reporting.csv_writer import write_csv_with_mito

                write_csv_with_mito(classified, tmp_path, mito_results)

            os.replace(str(tmp_path), str(resolved))
        except Exception:
            tmp_path.unlink(missing_ok=True)
            raise

        return resolved

    def run(
        self, vcf_path: Path | None = None, output_path: Path | None = None
    ) -> Path:
        """Execute the full variant prioritization pipeline.

        Wires stages sequentially: VCFParser → QualityFilter →
        AnnotationEngine → PrioritizationEngine → ACMGClassifier →
        ReportGenerator. Processes data in batches to maintain peak RSS
        below 2GB for whole-genome scale files (4M+ variants).

        Parameters
        ----------
        vcf_path : Path, optional
            Path to the input VCF file (.vcf or .vcf.gz). If None, uses
            the path from config.
        output_path : Path, optional
            Path for the output report. If None, uses the path from config.

        Returns
        -------
        Path
            Path to the generated output report file.

        Raises
        ------
        FileNotFoundError
            If the VCF file or any reference file is missing.
        ParseError
            If the VCF file has malformed headers or data lines.
        IOError
            If report generation fails due to a write error.
        """
        effective_vcf_path = vcf_path or self._config.vcf_path
        effective_output_path = output_path or self._config.output_path

        self._warning_accumulator.reset()

        logger.info(
            "Starting pipeline run: %s → %s", effective_vcf_path, effective_output_path
        )

        # QC pre-flight pass (reads VCF independently before annotation).
        # Result is stored on self._qc_report for report generation and
        # programmatic access via the qc_report property.
        self._run_qc_pass(effective_vcf_path)

        if self._config.clinical_report is not None:
            self._check_reference_checksums()

        (
            quality_filter,
            annotation_engine,
            api_annotation_engine,
            prioritization_engine,
            acmg_classifier,
            report_generator,
        ) = self._build_stages()

        # Per-sample AD/AF are needed for heteroplasmy and maternal
        # inheritance, so extract them whenever mito analysis is active, not
        # only when an inheritance or single-sample selection is configured.
        extract_samples = (
            self._config.inheritance is not None
            or self._config.sample is not None
            or self._mito_enabled
        )

        with VCFParser(
            effective_vcf_path,
            extract_samples=extract_samples,
        ) as parser:
            mito_variants, nuclear_iter = self._split_mito_variants(parser)

            annotated = self._build_annotated_stream(
                nuclear_iter,
                quality_filter,
                annotation_engine,
                api_annotation_engine,
                sample_names=parser.sample_names,
            )
            if self._config.sample is not None or self._config.inheritance is not None:
                annotated = attach_genotype_fields(annotated)

            annotated = self._apply_gene_stages(annotated)

            if self._gene_knowledge_annotator is not None:
                annotated = self._gene_knowledge_annotator.annotate(annotated)

            scored = prioritization_engine.prioritize(annotated)

            if self._gene_knowledge_annotator is not None:
                scored = self._gene_knowledge_annotator.boost_scores(
                    scored, prioritization_engine.batch_size
                )

            classified = acmg_classifier.classify(scored)

            try:
                if self._mito_enabled:
                    classified_list = list(classified)
                    mito_results = self._run_mito_pipeline(mito_variants)
                    result_path = self._generate_report(
                        report_generator,
                        iter(classified_list),
                        effective_output_path,
                        effective_vcf_path,
                        mito_results=mito_results,
                    )
                else:
                    result_path = self._generate_report(
                        report_generator,
                        classified,
                        effective_output_path,
                        effective_vcf_path,
                        mito_results=None,
                    )

                if annotation_engine is not None:
                    self._warning_accumulator.add_batch(annotation_engine.warnings)
                self._warning_accumulator.add_batch(prioritization_engine.warnings)
            finally:
                prioritization_engine.close()

        logger.info(
            "Pipeline completed. Missing data warnings: %d",
            self._warning_accumulator.total_count,
        )
        logger.info("Report written to: %s", result_path)
        return result_path

    def _split_mito_variants(
        self, parser: VCFParser
    ) -> tuple[list[Variant], Iterator[Variant]]:
        """Partition parser variants into mitochondrial and nuclear streams.

        Collects chrM variants into a list (small, typically <1000) while
        yielding nuclear variants lazily via a generator to avoid buffering
        millions of nuclear variants in memory.
        """
        if not self._mito_enabled:
            return [], iter(parser)

        mito: list[Variant] = []

        def _nuclear_generator() -> Iterator[Variant]:
            for variant in parser:
                if is_mitochondrial(variant.chrom):
                    mito.append(variant)
                else:
                    yield variant

        return mito, _nuclear_generator()

    def _run_mito_pipeline(self, mito_variants: list[Variant]) -> list[Any] | None:
        """Run the mitochondrial pipeline if variants are present.

        Caches the MitochondrialPipeline instance on first use so
        repeated calls (e.g. in cohort mode) don't reload TSV data.
        """
        if not (self._mito_enabled and mito_variants):
            return None
        from vartriage.mito.config import MitoConfig
        from vartriage.mito.pipeline import MitochondrialPipeline

        if not hasattr(self, "_mito_pipeline_instance"):
            mito_config = self._config.mito or MitoConfig()
            self._mito_pipeline_instance = MitochondrialPipeline(mito_config)

        trio = self._config.inheritance
        sample = self._config.sample
        proband = (
            trio.proband
            if trio is not None
            else (sample.sample_name if sample is not None else None)
        )
        results = self._mito_pipeline_instance.run(iter(mito_variants), proband)
        logger.info("Mitochondrial pipeline: %d variants classified", len(results))
        if trio is not None:
            from dataclasses import replace

            from vartriage.mito.maternal import annotate_maternal_inheritance

            results = [
                replace(classified, maternal_inheritance=check)
                for classified, check in annotate_maternal_inheritance(
                    results, trio.proband, trio.mother, trio.father
                )
            ]
        return results

    def run_to_classification(
        self, vcf_path: Path | None = None
    ) -> Iterator[ClassifiedVariant]:
        """Execute the pipeline through classification without report generation.

        Runs VCF parsing, quality filtering, annotation, prioritization,
        and ACMG classification, yielding ClassifiedVariant objects. Skips
        report writing entirely. Used by CohortPipeline to collect per-sample
        results without generating throw-away files.

        Stage limitations vs full run():
            - SampleExtractor is not applied (cohort mode processes
              each VCF as a single-sample file already).
            - InheritanceFilter is not applied (trio analysis is a
              single-proband concern, not meaningful per-sample in a
              cohort where each VCF represents one individual).
            - SecondaryFindingsFilter runs only when ``secondary_findings``
              is set on the config; the cohort CLI does not set it.

        These stages are intentionally excluded because cohort analysis
        operates on pre-separated per-sample VCFs. If your workflow
        requires sample extraction or inheritance filtering, run the
        full single-sample pipeline first and feed ClassifiedVariant
        results to CohortAggregator directly.

        Parameters
        ----------
        vcf_path : Path, optional
            Path to the input VCF file. If None, uses the path from config.

        Yields
        ------
        ClassifiedVariant
            Classified variants from the pipeline stages.
        """
        effective_vcf_path = vcf_path or self._config.vcf_path

        quality_filter = QualityFilter(self._config.quality_filter)

        annotation_engine: AnnotationEngine | None = None
        if self._config.annotation is not None:
            annotation_engine = AnnotationEngine(self._config.annotation)

        # Inject remote gnomAD for cohort mode
        self._inject_remote_gnomad(annotation_engine)

        prioritization_engine = PrioritizationEngine(
            self._config.prioritization, remote_config=self._config.remote
        )
        acmg_classifier = self._build_acmg_classifier()

        try:
            with VCFParser(effective_vcf_path) as parser:
                stream: Iterator[Variant] = iter(parser)

                if self._config.region_filter is not None:
                    from vartriage.filter.region_filter import RegionFilter

                    region_filter = RegionFilter(self._config.region_filter)
                    stream = region_filter.apply(stream)

                filtered = quality_filter.apply(stream)

                if annotation_engine is not None:
                    annotated = annotation_engine.annotate(filtered)
                else:
                    annotated = self._passthrough_annotation(filtered)

                annotated = self._apply_gene_stages(annotated)

                # Gene-disease linkage in run_to_classification path
                if self._gene_knowledge_annotator is not None:
                    annotated = self._gene_knowledge_annotator.annotate(annotated)

                scored = prioritization_engine.prioritize(annotated)

                # Apply phenotype boost in classification path too
                if self._gene_knowledge_annotator is not None:
                    scored = self._gene_knowledge_annotator.boost_scores(
                        scored, prioritization_engine.batch_size
                    )

                yield from acmg_classifier.classify(scored)
        finally:
            prioritization_engine.close()

    def _apply_gene_stages(
        self, annotated: Iterator[AnnotatedVariant]
    ) -> Iterator[AnnotatedVariant]:
        """Apply the gene list filter and secondary findings flagging.

        With ``secondary_findings`` on, variants in ACMG SF genes are flagged
        and kept even when they fall outside the gene list.
        """
        sf_filter = None
        if self._config.secondary_findings:
            from vartriage.filter.secondary_findings import SecondaryFindingsFilter

            sf_filter = SecondaryFindingsFilter()

        if self._config.gene_filter is not None:
            from vartriage.filter.gene_filter import GeneFilter

            annotated = GeneFilter(self._config.gene_filter).apply(
                annotated,
                bypass=sf_filter.is_secondary_finding_variant if sf_filter else None,
            )
        if sf_filter is None:
            return annotated
        return (
            replace(v, secondary_finding=True)
            if sf_filter.is_secondary_finding_variant(v)
            else v
            for v in annotated
        )

    def _build_nmd_lookup(self) -> object | None:
        """Build the NMD-escape transcript lookup from the GTF annotation.

        PVS1 NMD-escape downgrades need only CDS exon coordinates, which the
        GTF supplies without a reference FASTA. Returns None when no GTF is
        configured (API mode, or annotation disabled), in which case PVS1
        keeps its current strength and records transcript_structure missing.
        The index is built once and cached on the instance.
        """
        if self._nmd_lookup_cached is not False:
            return self._nmd_lookup_cached
        lookup: object | None = None
        annotation = self._config.annotation
        if annotation is not None and annotation.gene_annotation_path is not None:
            try:
                from vartriage.annotation.transcript_index import TranscriptCDSIndex

                lookup = TranscriptCDSIndex.build_from_gtf(
                    str(annotation.gene_annotation_path)
                )
            except (OSError, ValueError) as exc:
                logger.warning("NMD lookup unavailable: %s", exc)
                lookup = None
        self._nmd_lookup_cached = lookup
        return lookup

    def _build_acmg_classifier(self) -> ACMGClassifier:
        """Construct the ACMG classifier with the v0.19.0 refinements wired in.

        Supplies the NMD-escape lookup (from the GTF), the disease-threshold
        flag (from config), and the curated LoF-mechanism gene set that gates
        PVS1 Very Strong, so PVS1 NMD downgrades, disease-specific PM2/BA1/BS1
        thresholds, and mechanism-based PVS1 strength are active in normal
        pipeline runs, not only when a caller constructs the classifier directly.
        """
        lof_genes = LofMechanismGeneSet(default_lof_mechanism_path()).genes
        return ACMGClassifier(
            nmd_lookup=self._build_nmd_lookup(),  # type: ignore[arg-type]
            use_disease_thresholds=self._config.use_disease_thresholds,
            lof_gene_list=lof_genes if lof_genes else None,
            protein_index=self._load_protein_index(),
        )

    def _load_protein_index(self) -> ClinVarProteinIndex | None:
        """Load the ClinVar protein index for PS1, PM5 and BP1 when configured.

        A configured index that fails to load, has a malformed row, or has no
        entries raises ReferenceFileError. A
        run that silently dropped those criteria would look like one where
        no variant met them.
        """
        annotation = self._config.annotation
        if annotation is None or annotation.clinvar_protein_index_path is None:
            return None
        # Strict loading: a truncated or hand-edited index with skipped rows
        # would omit PS1 and PM5 and assign BP1 in genes it no longer lists.
        index = ClinVarProteinIndex()
        index.load(annotation.clinvar_protein_index_path, strict=True)
        if index.variant_count == 0:
            raise ReferenceFileError(
                f"{annotation.clinvar_protein_index_path}: ClinVar protein index "
                "has no entries; rebuild it with "
                "scripts/prepare_clinvar_protein_index.py"
            )
        return index

    def _inject_remote_gnomad(self, annotation_engine: AnnotationEngine | None) -> None:
        """Inject remote gnomAD tabix backend if configured and needed."""
        if (
            annotation_engine is not None
            and self._config.remote is not None
            and self._config.remote.is_gnomad_active
            and not annotation_engine.has_frequency_db
        ):
            from vartriage.remote.gnomad import RemoteTabixGnomAD

            annotation_engine.set_frequency_db(RemoteTabixGnomAD(self._config.remote))
            logger.info(
                "Remote gnomAD tabix backend active: %s",
                self._config.remote.gnomad_remote_url,
            )

    def _warn_if_gnomad_spliceai_unavailable(
        self, annotation_engine: AnnotationEngine | None
    ) -> None:
        """Warn when spliceai_from_gnomad is set but nothing can supply it.

        The score comes only from a frequency backend that returns
        per-population gnomAD maps. In API mode, or with a backend that
        returns global AF only, every variant would get no score, which
        is indistinguishable from the option being off.
        """
        pri = self._config.prioritization
        if not pri.spliceai_from_gnomad:
            return
        if pri.spliceai_db_path is not None or pri.spliceai_scores_path is not None:
            return
        if annotation_engine is not None and annotation_engine.has_population_lookup:
            return
        logger.warning(
            "spliceai_from_gnomad is set but the annotation stage has no "
            "per-population gnomAD backend, so no variant will get a SpliceAI "
            "score. Configure remote gnomAD (--gnomad-remote) in local mode."
        )

    def run_with_sv(self) -> None:
        """Execute the main pipeline and SV triage when sv_vcf_path is set.

        Runs the standard SNV pipeline via run(), then if sv_vcf_path is
        configured, also runs the SV triage pipeline and writes a combined
        findings file alongside the main report.
        """
        self.run()

        sv_path = self._config.sv_vcf_path
        if sv_path is None or not sv_path.exists():
            return

        from vartriage.structural.config import SVTriageConfig
        from vartriage.structural.pipeline import SVTriagePipeline

        # The SV report is only ever JSON or CSV, so its suffix follows its
        # own format rather than the main report's (.vcf, .pdf, .html, .docx).
        sv_format = (
            "json"
            if self._config.report.output_format in ("json", "vcf", "pdf")
            else "csv"
        )
        main_output = self._config.output_path
        sv_output = main_output.parent / f"{main_output.stem}_sv.{sv_format}"

        sv_config = SVTriageConfig(
            vcf_path=sv_path,
            output_path=sv_output,
            gene_annotation_path=(
                self._config.annotation.gene_annotation_path
                if self._config.annotation is not None
                else None
            ),
            output_format=sv_format,
        )

        sv_pipeline = SVTriagePipeline(sv_config)
        sv_pipeline.run()

        logger.info("SV triage report written to: %s", sv_output)

    def _check_reference_checksums(self) -> None:
        """Log reference file checksums using AuditTrailWriter.

        Delegates SHA-256 computation to
        ``AuditTrailWriter.compute_file_checksum`` so there is a
        single checksum implementation across the codebase.
        """
        from vartriage.reporting.clinical.audit import AuditTrailWriter

        audit_writer = AuditTrailWriter()

        for ref_path in self._collect_reference_paths():
            if not ref_path.exists():
                continue
            try:
                checksum = audit_writer.compute_file_checksum(ref_path)
                logger.debug(
                    "Reference file %s checksum: %s",
                    ref_path,
                    checksum,
                )
            except OSError as exc:
                logger.warning(
                    "Could not compute checksum for %s: %s",
                    ref_path,
                    exc,
                )

    def _collect_reference_paths(self) -> list[Path]:
        """Collect all configured reference file paths.

        Returns
        -------
        list[Path]
            Paths to annotation and prioritization reference files
            that are configured (non-None).
        """
        ref_paths: list[Path] = []
        if self._config.annotation is not None:
            ref_paths.append(self._config.annotation.gene_annotation_path)
            if self._config.annotation.gnomad_path is not None:
                ref_paths.append(self._config.annotation.gnomad_path)
            if self._config.annotation.clinvar_path is not None:
                ref_paths.append(self._config.annotation.clinvar_path)
            if self._config.annotation.clinvar_protein_index_path is not None:
                ref_paths.append(self._config.annotation.clinvar_protein_index_path)
        pri = self._config.prioritization
        if pri.cadd_scores_path is not None:
            ref_paths.append(pri.cadd_scores_path)
        if pri.revel_scores_path is not None:
            ref_paths.append(pri.revel_scores_path)
        if pri.spliceai_scores_path is not None:
            ref_paths.append(pri.spliceai_scores_path)
        if pri.spliceai_db_path is not None:
            ref_paths.append(pri.spliceai_db_path)
        return ref_paths

    def _compute_reference_checksums(self) -> dict[str, str]:
        """Compute SHA-256 checksums for all reference files.

        Uses ``AuditTrailWriter.compute_file_checksum`` as the
        single checksum implementation. Files that do not exist or
        cannot be read are skipped with a warning.

        Returns
        -------
        dict[str, str]
            Mapping of file path strings to SHA-256 hex digests.
        """
        from vartriage.reporting.clinical.audit import AuditTrailWriter

        audit_writer = AuditTrailWriter()
        checksums: dict[str, str] = {}

        for ref_path in self._collect_reference_paths():
            if not ref_path.exists():
                continue
            try:
                checksums[str(ref_path)] = audit_writer.compute_file_checksum(ref_path)
            except OSError as exc:
                logger.warning(
                    "Could not compute checksum for %s: %s",
                    ref_path,
                    exc,
                )

        return checksums

    def _build_annotated_stream(
        self,
        parser: VCFParser | Iterator[Variant],
        quality_filter: QualityFilter,
        annotation_engine: AnnotationEngine | None,
        api_annotation_engine: object = None,
        sample_names: list[str] | None = None,
    ) -> Iterator[AnnotatedVariant]:
        """Build the filtered and annotated variant stream."""
        stream: Iterator[Variant] = iter(parser)

        # Compound het groups variants by gene, so it needs the annotation
        # before inheritance filtering and returns annotated variants.
        annotator = self._select_annotator(annotation_engine, api_annotation_engine)
        if self._is_compound_het_active() and annotator is not None:
            return self._compound_het_stream(
                stream, parser, sample_names, quality_filter, annotator
            )

        # Sample extraction or inheritance (mutually exclusive)
        if self._config.inheritance is not None:
            stream = self._apply_inheritance_filter(stream, parser, sample_names)
        elif self._config.sample is not None:
            stream = self._apply_sample_extraction(stream, parser, sample_names)

        filtered = quality_filter.apply(self._apply_region_filter(stream))
        if annotation_engine is not None:
            return annotation_engine.annotate(filtered)
        if api_annotation_engine is not None:
            return api_annotation_engine.annotate(filtered)  # type: ignore[attr-defined,no-any-return]
        return self._passthrough_annotation(filtered)

    def _apply_region_filter(self, stream: Iterator[Variant]) -> Iterator[Variant]:
        """Apply the optional region filter, which runs before quality filtering."""
        if self._config.region_filter is None:
            return stream
        from vartriage.filter.region_filter import RegionFilter

        return RegionFilter(self._config.region_filter).apply(stream)

    @staticmethod
    def _select_annotator(
        annotation_engine: AnnotationEngine | None,
        api_annotation_engine: object,
    ) -> VariantAnnotator | None:
        """Return the annotation engine this run uses, local or API."""
        if annotation_engine is not None:
            return annotation_engine
        if api_annotation_engine is not None:
            return cast("VariantAnnotator", api_annotation_engine)
        return None

    def _is_compound_het_active(self) -> bool:
        """True when the inheritance config asks for compound heterozygotes."""
        inheritance = self._config.inheritance
        return inheritance is not None and "compound_het" in inheritance.patterns

    def _resolve_sample_names(
        self,
        parser: VCFParser | Iterator[Variant],
        sample_names: list[str] | None,
    ) -> list[str]:
        """Resolve sample names from parameter or parser, raising on failure."""
        names = sample_names
        if names is None and hasattr(parser, "sample_names"):
            names = parser.sample_names
        if not names:
            raise ValueError(
                "Sample names required but none available. Ensure the VCF "
                "contains a sample column or pass sample_names explicitly."
            )
        return names

    def _apply_inheritance_filter(
        self,
        stream: Iterator[Variant],
        parser: VCFParser | Iterator[Variant],
        sample_names: list[str] | None,
    ) -> Iterator[Variant]:
        """Apply trio inheritance filtering to the variant stream."""
        return self._build_inheritance_filter(parser, sample_names).apply(stream)

    def _build_inheritance_filter(
        self,
        parser: VCFParser | Iterator[Variant],
        sample_names: list[str] | None,
    ) -> InheritanceFilter:
        """Construct the trio inheritance filter for the configured samples."""
        from vartriage.filter.inheritance_filter import InheritanceFilter

        names = self._resolve_sample_names(parser, sample_names)
        return InheritanceFilter(
            self._config.inheritance,  # type: ignore[arg-type]
            names,
        )

    def _compound_het_stream(
        self,
        stream: Iterator[Variant],
        parser: VCFParser | Iterator[Variant],
        sample_names: list[str] | None,
        quality_filter: QualityFilter,
        annotator: VariantAnnotator,
    ) -> Iterator[AnnotatedVariant]:
        """Annotate, filter by inheritance with gene grouping, keep annotations.

        Uses the pipeline's own annotation engine, local or API, so the same
        frequency source (including remote gnomAD) annotates every variant,
        and the stream is annotated once. The inheritance filter needs the
        gene of each variant to pair compound heterozygotes, which only
        annotation supplies, so it runs after annotation here.

        The stream stays lazy: the inheritance filter buffers one gene at a
        time, and each variant carries its own annotation through it. The
        region filter runs after pairing, as on the other inheritance path,
        so a partner outside the regions still counts toward the pair. That
        means variants outside the regions are annotated too.
        """
        inheritance_filter = self._build_inheritance_filter(parser, sample_names)
        annotated = annotator.annotate(quality_filter.apply(stream))
        inherited = inheritance_filter.apply(self._variants_with_gene_info(annotated))
        return self._reattach_annotations(self._apply_region_filter(inherited))

    def _apply_sample_extraction(
        self,
        stream: Iterator[Variant],
        parser: VCFParser | Iterator[Variant],
        sample_names: list[str] | None,
    ) -> Iterator[Variant]:
        """Apply single-sample extraction to the variant stream."""
        from vartriage.filter.sample_extractor import SampleExtractor

        names = self._resolve_sample_names(parser, sample_names)
        sample_extractor = SampleExtractor(
            self._config.sample,  # type: ignore[arg-type]
            names,
        )
        return sample_extractor.apply(stream)

    def _build_api_annotation_engine(self) -> object:
        """Construct the API annotation engine from config.

        Deferred import to avoid pulling httpx into the core module.
        """
        from vartriage.api.annotation_engine import APIAnnotationEngine

        return APIAnnotationEngine(self._config.api)  # type: ignore[arg-type]

    def _validate_config(self, config: PipelineConfig) -> None:
        """Validate all configuration at construction time (fail-fast).

        Checks that reference file paths exist and all sub-config
        parameters are within valid ranges.

        Parameters
        ----------
        config : PipelineConfig
            Configuration to validate.

        Raises
        ------
        ValueError
            If any parameter is out of range.
        FileNotFoundError
            If any required reference file does not exist.
        """
        if config.genome_build not in SUPPORTED_GENOME_BUILDS:
            raise ValueError(
                f"genome_build must be one of {sorted(SUPPORTED_GENOME_BUILDS)}, "
                f"got {config.genome_build!r}"
            )

        for attribute, label in (
            ("local_gnomad_path", "Hybrid-mode gnomAD file"),
            ("local_clinvar_path", "Hybrid-mode ClinVar file"),
        ):
            local_path = getattr(config.api, attribute, None)
            if local_path is not None:
                self._check_path(local_path, label)

        api_build = getattr(config.api, "genome_build", None)
        if api_build is not None and api_build != config.genome_build:
            # Bundled score tables are picked by PipelineConfig.genome_build
            # while API annotation uses APIConfig.genome_build; a mismatch
            # would look up one assembly's coordinates in the other's tables.
            raise ValueError(
                f"APIConfig.genome_build ({api_build!r}) must match "
                f"PipelineConfig.genome_build ({config.genome_build!r})"
            )

        if config.annotation is not None:
            self._validate_annotation_config(config.annotation)

        self._validate_prioritization_config(config.prioritization)

        if (
            config.api is not None
            and config.annotation is not None
            and config.annotation.clinvar_protein_index_path is not None
        ):
            # API annotations carry no protein change, so PS1 and PM5 could
            # never fire and the index would look used when it was not.
            raise ValueError(
                "clinvar_protein_index_path requires local annotation; API and "
                "hybrid mode annotate through the API engine, which does not "
                "resolve protein changes for PS1 and PM5"
            )

        if config.gene_filter is not None:
            self._check_path(
                config.gene_filter.gene_list_path,
                "Gene list file",
            )

        if config.region_filter is not None:
            self._check_path(
                config.region_filter.bed_path,
                "BED file",
            )

        if (
            config.inheritance is not None
            and "compound_het" in config.inheritance.patterns
            and config.annotation is None
            and config.api is None
        ):
            raise ValueError(
                "compound_het pattern requires annotation "
                "configuration (gene annotation reference or API mode). "
                "Either provide --gene-annotation and --gnomad, use API "
                "annotation, or remove compound_het from the patterns list."
            )

    def _validate_annotation_config(
        self,
        ann_config: AnnotationConfig,
    ) -> None:
        """Validate annotation reference file paths exist."""
        self._check_path(ann_config.gene_annotation_path, "Gene annotation file")
        if ann_config.gnomad_path is not None:
            self._check_path(ann_config.gnomad_path, "gnomAD reference file")
        if ann_config.clinvar_path is not None:
            self._check_path(ann_config.clinvar_path, "ClinVar reference file")
        if ann_config.clinvar_protein_index_path is not None:
            self._check_path(
                ann_config.clinvar_protein_index_path, "ClinVar protein index file"
            )

    def _validate_prioritization_config(
        self,
        pri_config: PrioritizationConfig,
    ) -> None:
        """Validate prioritization score file paths exist."""
        if pri_config.cadd_scores_path is not None:
            self._check_path(pri_config.cadd_scores_path, "CADD scores file")
        if pri_config.revel_scores_path is not None:
            self._check_path(pri_config.revel_scores_path, "REVEL scores file")
        if pri_config.spliceai_scores_path is not None:
            self._check_path(pri_config.spliceai_scores_path, "SpliceAI scores file")
        if pri_config.spliceai_db_path is not None:
            self._check_path(pri_config.spliceai_db_path, "SpliceAI SQLite database")

    def _reattach_annotations(
        self, inherited_variants: Iterator[Variant]
    ) -> Iterator[AnnotatedVariant]:
        """Re-attach annotation data to variants after inheritance filtering.

        Each variant carries its own annotation through the inheritance
        filter (see ``_variants_with_gene_info``), so matching is by
        identity rather than by coordinates, and no lookup over the whole
        stream is held.

        Parameters
        ----------
        inherited_variants : Iterator[Variant]
            Variants that passed inheritance filtering (with
            inheritance_pattern in info).

        Yields
        ------
        AnnotatedVariant
            The original annotation with every field kept, holding the
            variant that carries the inheritance metadata.

        Raises
        ------
        ValueError
            If a variant reaches this step without its annotation.
        """
        for variant in inherited_variants:
            info = dict(variant.info)
            original = info.pop(_CARRIED_ANNOTATION_KEY, None)
            if not isinstance(original, AnnotatedVariant):
                raise ValueError(
                    f"{variant.chrom}:{variant.pos} {variant.ref}>{variant.alt} "
                    "left the inheritance filter without its annotation; "
                    "compound-het input must come from _variants_with_gene_info"
                )
            yield replace(original, variant=replace(variant, info=info))

    def _variants_with_gene_info(
        self, annotated: Iterator[AnnotatedVariant]
    ) -> Iterator[Variant]:
        """Extract Variant objects with gene_name copied into info dict.

        Used when compound_het needs gene grouping from annotation
        data. Copies gene_name into info["gene"] so the
        InheritanceFilter can group variants by gene, and stores the
        annotated variant under a private info key so it can be
        re-attached after filtering.

        Parameters
        ----------
        annotated : Iterator[AnnotatedVariant]
            Annotated variant stream.

        Yields
        ------
        Variant
            Raw variants with gene info attached.
        """
        for av in annotated:
            new_info = dict(av.variant.info)
            if av.gene_name is not None:
                new_info["gene"] = av.gene_name
            new_info[_CARRIED_ANNOTATION_KEY] = av
            yield replace(av.variant, info=new_info)

    def _passthrough_annotation(
        self, variants: Iterator[Variant]
    ) -> Iterator[AnnotatedVariant]:
        """Create AnnotatedVariant wrappers when no annotation config exists.

        Used when the pipeline is run without annotation references. Each
        variant gets an Intergenic consequence, null frequency, and null
        ClinVar assertion, allowing downstream stages to function.

        Parameters
        ----------
        variants : Iterator[Variant]
            Filtered variant stream.

        Yields
        ------
        AnnotatedVariant
            Minimally annotated variant records.
        """
        from vartriage.models.variant import AnnotatedVariant, FunctionalConsequence

        for variant in variants:
            yield AnnotatedVariant(
                variant=variant,
                consequence=FunctionalConsequence.INTERGENIC,
                allele_frequency=None,
                clinvar_assertion=None,
                frequency_unknown=False,
                clinvar_unknown=True,
            )

    @staticmethod
    def _check_path(path: Path, label: str) -> None:
        """Verify a file path exists, raising FileNotFoundError if not.

        Resolves the path to its canonical form before checking, which
        eliminates directory traversal sequences and follows symlinks.

        Parameters
        ----------
        path : Path
            The filesystem path to validate.
        label : str
            Human-readable description used in the error message.

        Raises
        ------
        FileNotFoundError
            If the path does not exist.
        """
        resolved = resolve_path(path)
        if not resolved.exists():
            raise FileNotFoundError(f"{label} not found: {path}")
