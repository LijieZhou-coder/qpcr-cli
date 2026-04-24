"""qPCR relative quantification analysis pipeline with blocking gates."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from math import exp, log

from qpcr_cli.analysis.models import (
    AnalysisIssue,
    AnalysisRunMetadata,
    AnalysisRunResult,
    BlockedComparisonAuditRow,
    BlockedTargetAuditRow,
    BlockingScope,
    ComparisonEligibilityDecision,
    DeltaCtRecord,
    DeltaDeltaCtRecord,
    EffectDirection,
    EligibilityStatus,
    GroupSummaryRecord,
    ProjectEligibilityDecision,
    ReferenceAggregateRecord,
    ReferenceComponentRecord,
    RelativeExpressionRecord,
    ReplicateCtSummary,
    StatsResultRecord,
    TargetEligibilityDecision,
)
from qpcr_cli.analysis.statistics import build_group_summary, run_significance_tests
from qpcr_cli.config.analysis_models import (
    AnalysisConfig,
    PlateCorrectionMode,
    ReferenceAggregationMode,
)
from qpcr_cli.models.canonical import CanonicalRecord
from qpcr_cli.models.raw import IssueSeverity
from qpcr_cli.services.project_runner import ProjectRunResult


@dataclass(frozen=True)
class AnalysisDatasetRow:
    """Prepared analysis row with resolved metadata fields."""

    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    target_gene: str
    ct_value: float
    source_scope: str
    plate_id: str | None
    run_id: str | None
    batch_id: str | None


@dataclass(frozen=True)
class AnalysisDataset:
    """Analysis-ready dataset and preparation issues."""

    rows: list[AnalysisDatasetRow]
    issues: list[AnalysisIssue]


TargetKey = tuple[str, str]


def run_analysis(project_result: ProjectRunResult, config: AnalysisConfig) -> AnalysisRunResult:
    """Run the configured analysis on project combined records."""
    issues: list[AnalysisIssue] = []
    project_block_reasons: list[str] = []

    if config.plate_correction_mode == PlateCorrectionMode.INTER_PLATE_CALIBRATOR:
        message = (
            "inter_plate_calibrator mode is declared but not safely implemented; "
            "analysis is disabled in this version"
        )
        project_block_reasons.append(message)
        issues.append(
            _issue(
                IssueSeverity.ERROR,
                "project_gate",
                message,
                field="plate_correction_mode",
            )
        )

    dataset = build_analysis_dataset(project_result, config)
    issues.extend(dataset.issues)
    if not dataset.rows:
        message = "canonical analysis dataset is empty; project-level analysis cannot proceed"
        project_block_reasons.append(message)
        issues.append(
            _issue(
                IssueSeverity.ERROR,
                "project_gate",
                message,
            )
        )

    summarized = summarize_technical_replicates(dataset.rows)
    present_groups = {row.sample_group for row in summarized if row.sample_group}
    statistical_control_group = config.statistical_control_group or config.calibrator_groups[0]
    if statistical_control_group not in present_groups:
        message = (
            "statistical_control_group is not present in project dataset; "
            "global statistical framework is invalid"
        )
        project_block_reasons.append(message)
        issues.append(
            _issue(
                IssueSeverity.ERROR,
                "project_gate",
                message,
                field="statistical_control_group",
            )
        )

    reference_components, component_issues = build_reference_components(summarized, config)
    reference_aggregates, aggregate_issues = aggregate_reference_baseline(
        reference_components,
        config,
    )
    delta_ct_records, delta_ct_issues = compute_delta_ct(summarized, reference_aggregates, config)
    delta_delta_records, delta_delta_issues = compute_delta_delta_ct(delta_ct_records, config)
    relative_expression_records = compute_relative_expression(delta_delta_records)
    issues.extend(component_issues)
    issues.extend(aggregate_issues)
    issues.extend(delta_ct_issues)
    issues.extend(delta_delta_issues)

    if project_block_reasons:
        return _build_result(
            project_result=project_result,
            config=config,
            project_decision=_project_decision(EligibilityStatus.BLOCKED, project_block_reasons),
            target_decisions=[],
            comparison_decisions=[],
            eligible_relative=[],
            eligible_summary=[],
            eligible_stats=[],
            blocked_comparison_stats=[],
            blocked_target_rows=[],
            blocked_comparison_rows=[],
            reference_components=reference_components,
            reference_aggregates=reference_aggregates,
            delta_ct_records=delta_ct_records,
            delta_delta_records=delta_delta_records,
            issues=issues,
            multiplicity_method="none",
        )

    target_decisions = evaluate_target_eligibility(
        delta_ct_records=delta_ct_records,
        relative_expression_records=relative_expression_records,
        delta_ct_issues=delta_ct_issues,
        delta_delta_issues=delta_delta_issues,
        calibrator_groups=config.calibrator_groups,
        statistical_control_group=statistical_control_group,
    )

    eligible_keys = {
        (decision.target_gene, decision.calibrator_group)
        for decision in target_decisions
        if decision.status == EligibilityStatus.ELIGIBLE
    }
    blocked_target_rows = [
        BlockedTargetAuditRow(
            target_gene=decision.target_gene,
            calibrator_group=decision.calibrator_group,
            blocking_reasons="; ".join(decision.blocking_reasons),
            blocked_stage="target_gate",
        )
        for decision in target_decisions
        if decision.status == EligibilityStatus.BLOCKED
    ]

    eligible_relative = [
        row
        for row in relative_expression_records
        if (row.target_gene, row.calibrator_group) in eligible_keys
    ]
    summary_records, summary_issues, stats_input_rows = build_group_summary(
        eligible_relative,
        error_bar_type="sd",
    )
    issues.extend(summary_issues)

    comparison_decisions, blocked_comparison_rows = evaluate_comparison_eligibility(
        all_relative_expression_records=relative_expression_records,
        target_decisions=target_decisions,
        control_group=statistical_control_group,
    )
    stats_results, stats_issues, _posthoc_method, multiplicity_method = run_significance_tests(
        stats_input_rows,
        comparison_decisions,
        config,
    )
    issues.extend(stats_issues)

    eligible_comparison_keys = {
        (decision.target_gene, decision.calibrator_group, decision.comparison)
        for decision in comparison_decisions
        if decision.eligible_for_stats_results
    }
    treatment_stats_keys = {
        (
            row.target_gene,
            row.calibrator_group,
            f"{row.control_group}_vs_{row.treatment_group or 'none'}",
        )
        for row in stats_results
        if row.comparison_scope == "treatment_vs_control"
    }
    if treatment_stats_keys != eligible_comparison_keys:
        raise RuntimeError(
            "internal contract violation: run_significance_tests output does not "
            "match decision-layer eligible comparison set"
        )
    eligible_stats = list(stats_results)
    blocked_comparison_stats = build_blocked_comparison_stats(comparison_decisions)

    return _build_result(
        project_result=project_result,
        config=config,
        project_decision=_project_decision(EligibilityStatus.ELIGIBLE, []),
        target_decisions=target_decisions,
        comparison_decisions=comparison_decisions,
        eligible_relative=eligible_relative,
        eligible_summary=summary_records,
        eligible_stats=eligible_stats,
        blocked_comparison_stats=blocked_comparison_stats,
        blocked_target_rows=blocked_target_rows,
        blocked_comparison_rows=blocked_comparison_rows,
        reference_components=reference_components,
        reference_aggregates=reference_aggregates,
        delta_ct_records=delta_ct_records,
        delta_delta_records=delta_delta_records,
        issues=issues,
        multiplicity_method=multiplicity_method,
    )


def build_analysis_dataset(
    project_result: ProjectRunResult,
    config: AnalysisConfig,
) -> AnalysisDataset:
    """Prepare canonical records for analysis and attach plate-aware metadata."""
    rows: list[AnalysisDatasetRow] = []
    issues: list[AnalysisIssue] = []
    for file_result in project_result.files:
        for record in file_result.records:
            if config.drop_invalid_records and not record.is_valid:
                continue
            if record.ct_value is None:
                continue
            if record.sample_id is None:
                issues.append(
                    _issue(
                        IssueSeverity.WARNING,
                        "dataset",
                        "sample_id is missing; record is dropped from analysis",
                        source=file_result.file_id,
                        field="sample_id",
                    )
                )
                continue
            if record.gene_id is None:
                issues.append(
                    _issue(
                        IssueSeverity.WARNING,
                        "dataset",
                        "gene_id is missing; record is dropped from analysis",
                        source=file_result.file_id,
                        field="gene_id",
                        sample_id=record.sample_id,
                        sample_group=record.sample_group,
                    )
                )
                continue

            plate_id = _extract_metadata_field(record, config.plate_id_field)
            run_id = _extract_metadata_field(record, config.run_id_field)
            batch_id = _extract_metadata_field(record, config.batch_id_field)
            rows.append(
                AnalysisDatasetRow(
                    sample_id=record.sample_id,
                    sample_group=record.sample_group,
                    bio_replicate=record.bio_replicate,
                    target_gene=record.gene_id,
                    ct_value=record.ct_value,
                    source_scope=file_result.file_id,
                    plate_id=plate_id,
                    run_id=run_id,
                    batch_id=batch_id,
                )
            )
    return AnalysisDataset(rows=rows, issues=issues)


def summarize_technical_replicates(rows: list[AnalysisDatasetRow]) -> list[ReplicateCtSummary]:
    """Summarize Ct means per sample, bio replicate, and target gene."""
    grouped: dict[
        tuple[str, str | None, str | None, str, str | None, str | None, str | None, str],
        list[float],
    ] = defaultdict(list)
    for row in rows:
        key = (
            row.sample_id,
            row.sample_group,
            row.bio_replicate,
            row.target_gene,
            row.plate_id,
            row.run_id,
            row.batch_id,
            row.source_scope,
        )
        grouped[key].append(row.ct_value)

    summaries: list[ReplicateCtSummary] = []
    for key, values in grouped.items():
        summaries.append(
            ReplicateCtSummary(
                sample_id=key[0],
                sample_group=key[1],
                bio_replicate=key[2],
                target_gene=key[3],
                ct_mean=sum(values) / len(values),
                n_tech_reps=len(values),
                plate_id=key[4],
                run_id=key[5],
                batch_id=key[6],
                source_scope=key[7],
            )
        )
    return summaries


def build_reference_components(
    summaries: list[ReplicateCtSummary],
    config: AnalysisConfig,
) -> tuple[list[ReferenceComponentRecord], list[AnalysisIssue]]:
    """Build per-reference component records and completeness issues."""
    issues: list[AnalysisIssue] = []
    reference_set = {gene.upper() for gene in config.reference_genes}
    components: list[ReferenceComponentRecord] = []
    by_sample: dict[
        tuple[str, str | None, str | None, str | None, str | None, str | None, str],
        set[str],
    ] = defaultdict(set)

    for summary in summaries:
        sample_key = (
            summary.sample_id,
            summary.sample_group,
            summary.bio_replicate,
            summary.plate_id,
            summary.run_id,
            summary.batch_id,
            summary.source_scope,
        )
        _ = by_sample[sample_key]

    for summary in summaries:
        gene_upper = summary.target_gene.upper()
        sample_key = (
            summary.sample_id,
            summary.sample_group,
            summary.bio_replicate,
            summary.plate_id,
            summary.run_id,
            summary.batch_id,
            summary.source_scope,
        )
        if summary.n_tech_reps < 2:
            issues.append(
                _issue(
                    IssueSeverity.WARNING,
                    "replicate_summary",
                    "technical replicate count is below 2",
                    source=summary.source_scope,
                    sample_id=summary.sample_id,
                    sample_group=summary.sample_group,
                    target_gene=summary.target_gene,
                    field="n_tech_reps",
                )
            )
        if gene_upper not in reference_set:
            continue
        by_sample[sample_key].add(gene_upper)
        components.append(
            ReferenceComponentRecord(
                sample_id=summary.sample_id,
                sample_group=summary.sample_group,
                bio_replicate=summary.bio_replicate,
                reference_gene=summary.target_gene,
                ct_mean=summary.ct_mean,
                n_tech_reps=summary.n_tech_reps,
                normalization_mode=config.normalization_mode,
                plate_id=summary.plate_id,
                run_id=summary.run_id,
                batch_id=summary.batch_id,
                source_scope=summary.source_scope,
            )
        )

    for sample_key, present_refs in by_sample.items():
        missing = sorted(reference_set - present_refs)
        if missing:
            issues.append(
                _issue(
                    IssueSeverity.ERROR,
                    "reference_components",
                    f"reference genes missing for sample: {', '.join(missing)}",
                    source=sample_key[6],
                    sample_id=sample_key[0],
                    sample_group=sample_key[1],
                    field="reference_genes",
                )
            )
    return components, issues


def aggregate_reference_baseline(
    components: list[ReferenceComponentRecord],
    config: AnalysisConfig,
) -> tuple[list[ReferenceAggregateRecord], list[AnalysisIssue]]:
    """Aggregate reference components by configured normalization mode."""
    grouped: dict[
        tuple[str, str | None, str | None, str | None, str | None, str | None, str],
        list[ReferenceComponentRecord],
    ] = defaultdict(list)
    for component in components:
        key = (
            component.sample_id,
            component.sample_group,
            component.bio_replicate,
            component.plate_id,
            component.run_id,
            component.batch_id,
            component.source_scope,
        )
        grouped[key].append(component)

    profile_id = _reference_profile_id(config.normalization_mode, config.reference_genes)
    aggregates: list[ReferenceAggregateRecord] = []
    for key, rows in grouped.items():
        if config.normalization_mode == ReferenceAggregationMode.EXPRESSION_GEOMEAN:
            expressions = [2 ** (-row.ct_mean) for row in rows]
            baseline_expression = exp(sum(log(value) for value in expressions) / len(expressions))
            baseline_ct = -log(baseline_expression, 2)
        else:
            baseline_ct = sum(row.ct_mean for row in rows) / len(rows)
            baseline_expression = None
        aggregates.append(
            ReferenceAggregateRecord(
                sample_id=key[0],
                sample_group=key[1],
                bio_replicate=key[2],
                reference_profile_id=profile_id,
                normalization_mode=config.normalization_mode,
                reference_baseline_ct=baseline_ct,
                reference_baseline_expression=baseline_expression,
                n_tech_reps_reference=sum(row.n_tech_reps for row in rows),
                plate_id=key[3],
                run_id=key[4],
                batch_id=key[5],
                source_scope=key[6],
            )
        )
    return aggregates, []


def compute_delta_ct(
    summaries: list[ReplicateCtSummary],
    aggregates: list[ReferenceAggregateRecord],
    config: AnalysisConfig,
) -> tuple[list[DeltaCtRecord], list[AnalysisIssue]]:
    """Compute deltaCt values for non-reference targets."""
    issues: list[AnalysisIssue] = []
    reference_set = {gene.upper() for gene in config.reference_genes}
    aggregate_map = {
        (
            row.sample_id,
            row.sample_group,
            row.bio_replicate,
            row.plate_id,
            row.run_id,
            row.batch_id,
            row.source_scope,
        ): row
        for row in aggregates
    }
    delta_rows: list[DeltaCtRecord] = []
    for summary in summaries:
        if summary.target_gene.upper() in reference_set:
            continue
        key = (
            summary.sample_id,
            summary.sample_group,
            summary.bio_replicate,
            summary.plate_id,
            summary.run_id,
            summary.batch_id,
            summary.source_scope,
        )
        aggregate = aggregate_map.get(key)
        if aggregate is None:
            issues.append(
                _issue(
                    IssueSeverity.ERROR,
                    "delta_ct",
                    "missing reference baseline for sample",
                    source=summary.source_scope,
                    sample_id=summary.sample_id,
                    sample_group=summary.sample_group,
                    target_gene=summary.target_gene,
                    field="reference_baseline",
                )
            )
            continue

        delta_ct = summary.ct_mean - aggregate.reference_baseline_ct

        delta_rows.append(
            DeltaCtRecord(
                target_gene=summary.target_gene,
                sample_id=summary.sample_id,
                sample_group=summary.sample_group,
                bio_replicate=summary.bio_replicate,
                normalization_mode=config.normalization_mode,
                reference_profile_id=aggregate.reference_profile_id,
                plate_id=summary.plate_id,
                run_id=summary.run_id,
                batch_id=summary.batch_id,
                target_ct_mean=summary.ct_mean,
                reference_baseline_ct=aggregate.reference_baseline_ct,
                delta_ct=delta_ct,
                n_tech_reps_target=summary.n_tech_reps,
                n_tech_reps_reference=aggregate.n_tech_reps_reference,
                source_scope=summary.source_scope,
            )
        )
    return delta_rows, issues


def compute_delta_delta_ct(
    delta_ct_records: list[DeltaCtRecord],
    config: AnalysisConfig,
) -> tuple[list[DeltaDeltaCtRecord], list[AnalysisIssue]]:
    """Expand calibrators and compute deltaDeltaCt records."""
    issues: list[AnalysisIssue] = []
    calibrator_map: dict[tuple[str, str], float] = {}
    by_group_gene: dict[tuple[str, str], list[float]] = defaultdict(list)
    present_groups = {row.sample_group for row in delta_ct_records}
    for calibrator_group in config.calibrator_groups:
        if calibrator_group not in present_groups:
            issues.append(
                _issue(
                    IssueSeverity.ERROR,
                    "calibrator",
                    "calibrator group not found in data",
                    calibrator_group=calibrator_group,
                    field="calibrator_groups",
                )
            )
        for row in delta_ct_records:
            if row.sample_group == calibrator_group:
                by_group_gene[(calibrator_group, row.target_gene)].append(row.delta_ct)

    for key, values in by_group_gene.items():
        calibrator_map[key] = sum(values) / len(values)

    expanded: list[DeltaDeltaCtRecord] = []
    for row in delta_ct_records:
        for calibrator_group in config.calibrator_groups:
            calibrator_delta = calibrator_map.get((calibrator_group, row.target_gene))
            if calibrator_delta is None:
                issues.append(
                    _issue(
                        IssueSeverity.ERROR,
                        "calibrator",
                        "calibrator baseline missing for target gene",
                        source=row.source_scope,
                        sample_id=row.sample_id,
                        sample_group=row.sample_group,
                        target_gene=row.target_gene,
                        calibrator_group=calibrator_group,
                        field="calibrator_delta_ct",
                    )
                )
                continue
            delta_delta = row.delta_ct - calibrator_delta
            expanded.append(
                DeltaDeltaCtRecord(
                    target_gene=row.target_gene,
                    sample_id=row.sample_id,
                    sample_group=row.sample_group,
                    bio_replicate=row.bio_replicate,
                    calibrator_group=calibrator_group,
                    normalization_mode=row.normalization_mode,
                    reference_profile_id=row.reference_profile_id,
                    plate_id=row.plate_id,
                    run_id=row.run_id,
                    batch_id=row.batch_id,
                    target_ct_mean=row.target_ct_mean,
                    reference_baseline_ct=row.reference_baseline_ct,
                    delta_ct=row.delta_ct,
                    calibrator_delta_ct=calibrator_delta,
                    delta_delta_ct=delta_delta,
                    n_tech_reps_target=row.n_tech_reps_target,
                    n_tech_reps_reference=row.n_tech_reps_reference,
                    source_scope=row.source_scope,
                )
            )
    return expanded, issues


def compute_relative_expression(
    delta_delta_records: list[DeltaDeltaCtRecord],
) -> list[RelativeExpressionRecord]:
    """Compute fold change from deltaDeltaCt records."""
    return [
        RelativeExpressionRecord(
            target_gene=row.target_gene,
            sample_id=row.sample_id,
            sample_group=row.sample_group,
            bio_replicate=row.bio_replicate,
            calibrator_group=row.calibrator_group,
            normalization_mode=row.normalization_mode,
            reference_profile_id=row.reference_profile_id,
            plate_id=row.plate_id,
            run_id=row.run_id,
            batch_id=row.batch_id,
            target_ct_mean=row.target_ct_mean,
            reference_baseline_ct=row.reference_baseline_ct,
            delta_ct=row.delta_ct,
            calibrator_delta_ct=row.calibrator_delta_ct,
            delta_delta_ct=row.delta_delta_ct,
            fold_change=2 ** (-row.delta_delta_ct),
            n_tech_reps_target=row.n_tech_reps_target,
            n_tech_reps_reference=row.n_tech_reps_reference,
            source_scope=row.source_scope,
        )
        for row in delta_delta_records
    ]


def evaluate_target_eligibility(
    *,
    delta_ct_records: list[DeltaCtRecord],
    relative_expression_records: list[RelativeExpressionRecord],
    delta_ct_issues: list[AnalysisIssue],
    delta_delta_issues: list[AnalysisIssue],
    calibrator_groups: list[str],
    statistical_control_group: str,
) -> list[TargetEligibilityDecision]:
    """Evaluate eligibility at minimal blocking scope: target_gene x calibrator_group."""
    target_genes = sorted({row.target_gene for row in delta_ct_records})
    keys: set[TargetKey] = {(target, cal) for target in target_genes for cal in calibrator_groups}
    keys.update((row.target_gene, row.calibrator_group) for row in relative_expression_records)
    reasons_by_key: dict[TargetKey, set[str]] = {key: set() for key in keys}

    for issue in delta_ct_issues:
        if issue.message == "missing reference baseline for sample" and issue.target_gene:
            for calibrator in calibrator_groups:
                reasons_by_key.setdefault((issue.target_gene, calibrator), set()).add(
                    "missing_reference_baseline"
                )

    for issue in delta_delta_issues:
        if issue.message == "calibrator baseline missing for target gene":
            if issue.target_gene and issue.calibrator_group:
                reasons_by_key.setdefault(
                    (issue.target_gene, issue.calibrator_group), set()
                ).add("missing_calibrator_baseline")

    rows_by_key: dict[TargetKey, list[RelativeExpressionRecord]] = defaultdict(list)
    for row in relative_expression_records:
        rows_by_key[(row.target_gene, row.calibrator_group)].append(row)

    for key in keys:
        rows = rows_by_key.get(key, [])
        if not rows:
            reasons_by_key.setdefault(key, set()).add("no_eligible_records_for_target_calibrator")
            continue
        group_counts: dict[str, int] = defaultdict(int)
        for row in rows:
            if row.sample_group is None or row.bio_replicate is None:
                continue
            group_counts[row.sample_group] += 1

        if statistical_control_group not in group_counts:
            reasons_by_key.setdefault(key, set()).add("required_control_group_missing")

    decisions: list[TargetEligibilityDecision] = []
    for target_gene, calibrator_group in sorted(keys):
        reasons = sorted(reasons_by_key.get((target_gene, calibrator_group), set()))
        blocked = bool(reasons)
        decisions.append(
            TargetEligibilityDecision(
                scope=BlockingScope.TARGET,
                status=EligibilityStatus.BLOCKED if blocked else EligibilityStatus.ELIGIBLE,
                blocking_reasons=reasons,
                target_gene=target_gene,
                calibrator_group=calibrator_group,
                allow_summary_export=not blocked,
                allow_stats_export=not blocked,
                allow_plotting=not blocked,
                allow_significance_annotation=not blocked,
            )
        )
    return decisions


def evaluate_comparison_eligibility(
    *,
    all_relative_expression_records: list[RelativeExpressionRecord],
    target_decisions: list[TargetEligibilityDecision],
    control_group: str,
) -> tuple[
    list[ComparisonEligibilityDecision],
    list[BlockedComparisonAuditRow],
]:
    """Build decision-first comparison eligibility independently from stats outputs."""
    decisions: list[ComparisonEligibilityDecision] = []
    blocked_rows: list[BlockedComparisonAuditRow] = []
    by_target_key: dict[TargetKey, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    observed_groups: dict[TargetKey, set[str]] = defaultdict(set)
    for row in all_relative_expression_records:
        if row.sample_group is None:
            continue
        key = (row.target_gene, row.calibrator_group)
        observed_groups[key].add(row.sample_group)
        if row.bio_replicate is not None:
            by_target_key[key][row.sample_group].add(row.bio_replicate)

    for target_decision in sorted(
        target_decisions,
        key=lambda decision: (decision.calibrator_group, decision.target_gene),
    ):
        key = (target_decision.target_gene, target_decision.calibrator_group)
        groups = sorted(observed_groups.get(key, set()))
        treatments: list[str | None] = [group for group in groups if group != control_group]
        if not treatments:
            treatments = [None]

        for treatment_group in treatments:
            reason_codes: list[str] = []
            if target_decision.status == EligibilityStatus.BLOCKED:
                reason_codes.append("target_blocked_context")

            control_count = len(by_target_key.get(key, {}).get(control_group, set()))
            treatment_count = (
                len(by_target_key.get(key, {}).get(treatment_group, set()))
                if treatment_group is not None
                else 0
            )

            if control_count == 0:
                reason_codes.append("control_group_missing_for_target_calibrator")
            if treatment_group is None:
                reason_codes.append("insufficient_groups_for_comparison")
            elif treatment_count == 0:
                reason_codes.append("treatment_group_missing_for_target_calibrator")

            if control_count < 2 or (treatment_group is not None and treatment_count < 2):
                reason_codes.append("insufficient_replicates")

            # Preserve stable order and deduplicate.
            deduped_reasons: list[str] = []
            for reason in reason_codes:
                if reason not in deduped_reasons:
                    deduped_reasons.append(reason)

            blocked = len(deduped_reasons) > 0
            status = EligibilityStatus.BLOCKED if blocked else EligibilityStatus.ELIGIBLE
            comparison = f"{control_group}_vs_{treatment_group or 'none'}"
            reason_text = "; ".join(deduped_reasons) if deduped_reasons else None
            decision = ComparisonEligibilityDecision(
                scope=BlockingScope.COMPARISON,
                status=status,
                comparison_status=status,
                blocking_reasons=deduped_reasons,
                blocking_reason_codes=deduped_reasons,
                blocking_reason_text=reason_text,
                target_gene=target_decision.target_gene,
                calibrator_group=target_decision.calibrator_group,
                comparison=comparison,
                control_group=control_group,
                treatment_group=treatment_group,
                blocked_stage="comparison_gate" if blocked else None,
                eligible_for_stats_results=not blocked,
                decision_source="analysis.comparison_gate.v2",
                allow_summary_export=target_decision.allow_summary_export,
                allow_stats_export=not blocked,
                allow_plotting=target_decision.allow_plotting,
                allow_significance_annotation=not blocked,
            )
            decisions.append(decision)
            if blocked:
                blocked_rows.append(
                    BlockedComparisonAuditRow(
                        target_gene=decision.target_gene,
                        calibrator_group=decision.calibrator_group,
                        comparison=decision.comparison,
                        control_group=decision.control_group,
                        treatment_group=decision.treatment_group,
                        blocking_reasons=decision.blocking_reason_text or "blocked_for_stats",
                        blocked_stage="comparison_gate",
                    )
                )

    return decisions, blocked_rows


def build_blocked_comparison_stats(
    comparison_decisions: list[ComparisonEligibilityDecision],
) -> list[StatsResultRecord]:
    """Build transitional blocked-comparison detail rows from decisions."""
    rows: list[StatsResultRecord] = []
    for decision in comparison_decisions:
        if decision.eligible_for_stats_results:
            continue
        rows.append(
            StatsResultRecord(
                target_gene=decision.target_gene,
                calibrator_group=decision.calibrator_group,
                comparison_scope="treatment_vs_control",
                control_group=decision.control_group,
                treatment_group=decision.treatment_group,
                group_count=2 if decision.treatment_group is not None else 1,
                n_bio_reps_control=None,
                n_bio_reps_treatment=None,
                test_name="not_run_blocked_by_decision",
                posthoc_method="none",
                multiplicity_method="none",
                statistical_space="delta_ct",
                statistic_value=None,
                raw_p_value=None,
                adjusted_p_value=None,
                significance_label="blocked",
                effect_direction=EffectDirection.UNKNOWN,
                notes=decision.blocking_reason_text or "blocked_for_stats",
            )
        )
    return rows


def _build_result(
    *,
    project_result: ProjectRunResult,
    config: AnalysisConfig,
    project_decision: ProjectEligibilityDecision,
    target_decisions: list[TargetEligibilityDecision],
    comparison_decisions: list[ComparisonEligibilityDecision],
    eligible_relative: list[RelativeExpressionRecord],
    eligible_summary: list[GroupSummaryRecord],
    eligible_stats: list[StatsResultRecord],
    blocked_comparison_stats: list[StatsResultRecord],
    blocked_target_rows: list[BlockedTargetAuditRow],
    blocked_comparison_rows: list[BlockedComparisonAuditRow],
    reference_components: list[ReferenceComponentRecord],
    reference_aggregates: list[ReferenceAggregateRecord],
    delta_ct_records: list[DeltaCtRecord],
    delta_delta_records: list[DeltaDeltaCtRecord],
    issues: list[AnalysisIssue],
    multiplicity_method: str,
) -> AnalysisRunResult:
    metadata = AnalysisRunMetadata(
        normalization_mode=config.normalization_mode,
        reference_genes=config.reference_genes,
        calibrator_groups=config.calibrator_groups,
        plate_correction_mode=config.plate_correction_mode,
        project_id=project_result.project_config.project.id,
        analysis_config_source=(
            str(config.analysis_config_source) if config.analysis_config_source else None
        ),
        calibrator_baseline_definition="mean_delta_ct_within_calibrator_group",
        statistical_space="delta_ct",
        error_bar_type="sd",
        omnibus_test="welch_t_test_or_one_way_anova",
        posthoc_scope="treatment_vs_control_only",
        multiplicity_method=multiplicity_method,
        biological_replicate_required_for_stats=True,
        biological_replicate_inference="explicit_only",
        statistical_control_group=config.statistical_control_group or config.calibrator_groups[0],
        relative_expression_is_biological_replicate_table=True,
    )
    return AnalysisRunResult(
        project_decision=project_decision,
        target_decisions=target_decisions,
        comparison_decisions=comparison_decisions,
        eligible_relative_expression_records=eligible_relative,
        eligible_group_summary_records=eligible_summary,
        eligible_stats_results=eligible_stats,
        blocked_comparison_stats_rows=blocked_comparison_stats,
        blocked_target_audit_rows=blocked_target_rows,
        blocked_comparison_audit_rows=blocked_comparison_rows,
        reference_components=reference_components,
        reference_aggregates=reference_aggregates,
        delta_ct_records=delta_ct_records,
        delta_delta_ct_records=delta_delta_records,
        issues=issues,
        metadata=metadata,
    )


def _project_decision(
    status: EligibilityStatus,
    blocking_reasons: list[str],
) -> ProjectEligibilityDecision:
    blocked = status == EligibilityStatus.BLOCKED
    return ProjectEligibilityDecision(
        scope=BlockingScope.PROJECT,
        status=status,
        blocking_reasons=blocking_reasons,
        allow_summary_export=not blocked,
        allow_stats_export=not blocked,
        allow_plotting=not blocked,
        allow_significance_annotation=not blocked,
    )


def _extract_metadata_field(record: CanonicalRecord, field_name: str | None) -> str | None:
    if field_name is None:
        return None
    value = record.metadata.get(field_name)
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _reference_profile_id(mode: ReferenceAggregationMode, reference_genes: list[str]) -> str:
    genes = "|".join(sorted(gene.upper() for gene in reference_genes))
    return f"{mode.value}:{genes}"


def _issue(
    severity: IssueSeverity,
    stage: str,
    message: str,
    *,
    field: str | None = None,
    source: str | None = None,
    sample_id: str | None = None,
    sample_group: str | None = None,
    target_gene: str | None = None,
    calibrator_group: str | None = None,
) -> AnalysisIssue:
    return AnalysisIssue(
        severity=severity,
        stage=stage,
        message=message,
        field=field,
        source=source,
        sample_id=sample_id,
        sample_group=sample_group,
        target_gene=target_gene,
        calibrator_group=calibrator_group,
    )
