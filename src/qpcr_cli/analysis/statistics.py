"""Biological replicate-aware summary and significance analysis."""

from __future__ import annotations

from collections import defaultdict
from math import sqrt

from scipy import stats

from qpcr_cli.analysis.models import (
    AnalysisIssue,
    ComparisonEligibilityDecision,
    EffectDirection,
    GroupSummaryRecord,
    RelativeExpressionRecord,
    StatsResultRecord,
)
from qpcr_cli.config.analysis_models import AnalysisConfig
from qpcr_cli.models.raw import IssueSeverity


def build_group_summary(
    rows: list[RelativeExpressionRecord],
    *,
    error_bar_type: str = "sd",
) -> tuple[list[GroupSummaryRecord], list[AnalysisIssue], list[RelativeExpressionRecord]]:
    """Summarize per target-gene/group/calibrator from bio replicate-level rows."""
    issues: list[AnalysisIssue] = []
    eligible_rows: list[RelativeExpressionRecord] = []
    grouped: dict[tuple[str, str, str, str, str], list[RelativeExpressionRecord]] = defaultdict(
        list
    )
    for row in rows:
        if row.bio_replicate is None:
            issues.append(
                _issue(
                    IssueSeverity.WARNING,
                    "stats_input",
                    "bio_replicate is missing; row is excluded from statistical summary",
                    sample_id=row.sample_id,
                    sample_group=row.sample_group,
                    target_gene=row.target_gene,
                    calibrator_group=row.calibrator_group,
                    source=row.source_scope,
                    field="bio_replicate",
                )
            )
            continue
        if row.sample_group is None:
            issues.append(
                _issue(
                    IssueSeverity.WARNING,
                    "stats_input",
                    "sample_group is missing; row is excluded from statistical summary",
                    sample_id=row.sample_id,
                    target_gene=row.target_gene,
                    calibrator_group=row.calibrator_group,
                    source=row.source_scope,
                    field="sample_group",
                )
            )
            continue
        eligible_rows.append(row)
        key = (
            row.target_gene,
            row.sample_group,
            row.calibrator_group,
            row.normalization_mode.value,
            row.reference_profile_id,
        )
        grouped[key].append(row)

    summaries: list[GroupSummaryRecord] = []
    for key, group_rows in grouped.items():
        delta_ct_values = [row.delta_ct for row in group_rows]
        fold_values = [row.fold_change for row in group_rows]
        mean_delta = _mean(delta_ct_values)
        mean_fold = _mean(fold_values)
        sd_delta = _sample_sd(delta_ct_values)
        sd_fold = _sample_sd(fold_values)
        se_delta = _se(sd_delta, len(delta_ct_values))
        se_fold = _se(sd_fold, len(fold_values))
        summaries.append(
            GroupSummaryRecord(
                target_gene=key[0],
                sample_group=key[1],
                calibrator_group=key[2],
                normalization_mode=group_rows[0].normalization_mode,
                reference_profile_id=key[4],
                n_bio_reps=len(group_rows),
                mean_delta_ct=mean_delta,
                sd_delta_ct=sd_delta,
                se_delta_ct=se_delta,
                mean_fold_change=mean_fold,
                sd_fold_change=sd_fold,
                se_fold_change=se_fold,
                error_bar_type=error_bar_type,
                source_statistical_space="delta_ct",
                source_scope_summary=_join_source_scope(group_rows),
            )
        )
    return summaries, issues, eligible_rows


def run_significance_tests(
    rows: list[RelativeExpressionRecord],
    comparison_decisions: list[ComparisonEligibilityDecision],
    config: AnalysisConfig,
) -> tuple[list[StatsResultRecord], list[AnalysisIssue], str, str]:
    """Run per-target significance tests in deltaCt space for eligible comparisons."""
    issues: list[AnalysisIssue] = []
    results: list[StatsResultRecord] = []

    grouped_by_target: dict[tuple[str, str], list[RelativeExpressionRecord]] = defaultdict(list)
    for row in rows:
        grouped_by_target[(row.target_gene, row.calibrator_group)].append(row)

    decision_map: dict[tuple[str, str], list[ComparisonEligibilityDecision]] = defaultdict(list)
    for decision in comparison_decisions:
        decision_map[(decision.target_gene, decision.calibrator_group)].append(decision)

    overall_has_multiplicity = False
    for (target_gene, calibrator_group), target_rows in grouped_by_target.items():
        group_to_values: dict[str, list[float]] = defaultdict(list)
        for row in target_rows:
            if row.sample_group is None:
                continue
            group_to_values[row.sample_group].append(row.delta_ct)

        decisions_for_key = [
            decision
            for decision in decision_map.get((target_gene, calibrator_group), [])
            if decision.treatment_group is not None
        ]
        eligible_decisions = [
            decision for decision in decisions_for_key if decision.eligible_for_stats_results
        ]
        if not eligible_decisions:
            continue

        control_groups = {decision.control_group for decision in eligible_decisions}
        if len(control_groups) != 1:
            raise RuntimeError(
                "internal contract violation: multiple control_group values found for "
                f"eligible comparisons in target={target_gene}, calibrator={calibrator_group}: "
                f"{sorted(control_groups)}"
            )
        control_group = next(iter(control_groups))
        if control_group not in group_to_values:
            # This should not happen under decision-first gating; keep as defensive issue.
            issues.append(
                _issue(
                    IssueSeverity.ERROR,
                    "stats",
                    "eligible comparison missing control-group values in stats input",
                    target_gene=target_gene,
                    calibrator_group=calibrator_group,
                    field="statistical_control_group",
                )
            )
            continue

        treatment_groups = sorted(
            {
                decision.treatment_group
                for decision in eligible_decisions
                if decision.treatment_group is not None
            }
        )
        if not treatment_groups:
            continue

        if len(treatment_groups) == 1:
            treatment_group = treatment_groups[0]
            treatment_values = group_to_values.get(treatment_group, [])
            control_values = group_to_values.get(control_group, [])
            if len(control_values) < 2 or len(treatment_values) < 2:
                issues.append(
                    _issue(
                        IssueSeverity.ERROR,
                        "stats",
                        "eligible comparison has insufficient replicate values at stats execution",
                        target_gene=target_gene,
                        calibrator_group=calibrator_group,
                        field="n_bio_reps",
                    )
                )
                continue
            results.append(
                _two_group_result(
                    target_gene=target_gene,
                    calibrator_group=calibrator_group,
                    group_to_values=group_to_values,
                    control_group=control_group,
                    treatment_group=treatment_group,
                )
            )
            continue

        overall_row = _anova_overall_row(
            target_gene=target_gene,
            calibrator_group=calibrator_group,
            group_to_values=group_to_values,
            control_group=control_group,
            treatment_groups=treatment_groups,
        )
        if overall_row is not None:
            results.append(overall_row)

        pair_rows: list[StatsResultRecord] = []
        raw_pvals: list[float] = []
        pval_indices: list[int] = []
        for group_name in treatment_groups:
            pair_row = _treatment_vs_control_pair(
                target_gene=target_gene,
                calibrator_group=calibrator_group,
                group_to_values=group_to_values,
                control_group=control_group,
                treatment_group=group_name,
            )
            pair_rows.append(pair_row)
            if pair_row.raw_p_value is not None:
                pval_indices.append(len(pair_rows) - 1)
                raw_pvals.append(pair_row.raw_p_value)

        if raw_pvals:
            overall_has_multiplicity = len(raw_pvals) > 1
            adjusted = _holm_adjust(raw_pvals)
            for i, adj in zip(pval_indices, adjusted, strict=True):
                old = pair_rows[i]
                pair_rows[i] = StatsResultRecord(
                    target_gene=old.target_gene,
                    calibrator_group=old.calibrator_group,
                    comparison_scope=old.comparison_scope,
                    control_group=old.control_group,
                    treatment_group=old.treatment_group,
                    group_count=old.group_count,
                    n_bio_reps_control=old.n_bio_reps_control,
                    n_bio_reps_treatment=old.n_bio_reps_treatment,
                    test_name=old.test_name,
                    posthoc_method=old.posthoc_method,
                    multiplicity_method="holm" if len(raw_pvals) > 1 else "none",
                    statistical_space=old.statistical_space,
                    statistic_value=old.statistic_value,
                    raw_p_value=old.raw_p_value,
                    adjusted_p_value=adj,
                    significance_label=_significance_label(adj),
                    effect_direction=old.effect_direction,
                    notes=old.notes,
                )
        results.extend(pair_rows)

    multiplicity_method = "holm" if overall_has_multiplicity else "none"
    posthoc_method = "treatment_vs_control_pairwise"
    return results, issues, posthoc_method, multiplicity_method


def _two_group_result(
    *,
    target_gene: str,
    calibrator_group: str,
    group_to_values: dict[str, list[float]],
    control_group: str,
    treatment_group: str,
) -> StatsResultRecord:
    control_values = group_to_values[control_group]
    treatment_values = group_to_values[treatment_group]

    stat = stats.ttest_ind(treatment_values, control_values, equal_var=False)
    effect_direction = _effect_direction(control_values, treatment_values)
    return StatsResultRecord(
        target_gene=target_gene,
        calibrator_group=calibrator_group,
        comparison_scope="treatment_vs_control",
        control_group=control_group,
        treatment_group=treatment_group,
        group_count=2,
        n_bio_reps_control=len(control_values),
        n_bio_reps_treatment=len(treatment_values),
        test_name="welch_t_test",
        posthoc_method="none",
        multiplicity_method="none",
        statistical_space="delta_ct",
        statistic_value=float(stat.statistic),
        raw_p_value=float(stat.pvalue),
        adjusted_p_value=float(stat.pvalue),
        significance_label=_significance_label(float(stat.pvalue)),
        effect_direction=effect_direction,
        notes=None,
    )


def _anova_overall_row(
    *,
    target_gene: str,
    calibrator_group: str,
    group_to_values: dict[str, list[float]],
    control_group: str,
    treatment_groups: list[str],
) -> StatsResultRecord | None:
    ordered_groups = [control_group, *treatment_groups]
    min_n = min(len(group_to_values.get(group, [])) for group in ordered_groups)
    if min_n < 2:
        return None

    arrays = [group_to_values[group] for group in ordered_groups]
    stat = stats.f_oneway(*arrays)
    return StatsResultRecord(
        target_gene=target_gene,
        calibrator_group=calibrator_group,
        comparison_scope="overall_group_effect",
        control_group=control_group,
        treatment_group=None,
        group_count=len(group_to_values),
        n_bio_reps_control=len(group_to_values.get(control_group, [])),
        n_bio_reps_treatment=None,
        test_name="one_way_anova",
        posthoc_method="none",
        multiplicity_method="none",
        statistical_space="delta_ct",
        statistic_value=float(stat.statistic),
        raw_p_value=float(stat.pvalue),
        adjusted_p_value=float(stat.pvalue),
        significance_label=_significance_label(float(stat.pvalue)),
        effect_direction=EffectDirection.UNKNOWN,
        notes=None,
    )


def _treatment_vs_control_pair(
    *,
    target_gene: str,
    calibrator_group: str,
    group_to_values: dict[str, list[float]],
    control_group: str,
    treatment_group: str,
) -> StatsResultRecord:
    control_values = group_to_values[control_group]
    treatment_values = group_to_values[treatment_group]
    stat = stats.ttest_ind(treatment_values, control_values, equal_var=False)
    effect_direction = _effect_direction(control_values, treatment_values)
    p_value = float(stat.pvalue)
    return StatsResultRecord(
        target_gene=target_gene,
        calibrator_group=calibrator_group,
        comparison_scope="treatment_vs_control",
        control_group=control_group,
        treatment_group=treatment_group,
        group_count=len(group_to_values),
        n_bio_reps_control=len(control_values),
        n_bio_reps_treatment=len(treatment_values),
        test_name="pairwise_welch_after_anova",
        posthoc_method="treatment_vs_control_pairwise",
        multiplicity_method="holm",
        statistical_space="delta_ct",
        statistic_value=float(stat.statistic),
        raw_p_value=p_value,
        adjusted_p_value=p_value,
        significance_label=_significance_label(p_value),
        effect_direction=effect_direction,
        notes=None,
    )


def _mean(values: list[float]) -> float:
    return sum(values) / len(values)


def _sample_sd(values: list[float]) -> float | None:
    if len(values) < 2:
        return None
    mean_value = _mean(values)
    variance = sum((value - mean_value) ** 2 for value in values) / (len(values) - 1)
    return sqrt(variance)


def _se(sd_value: float | None, n: int) -> float | None:
    if sd_value is None or n < 2:
        return None
    return sd_value / sqrt(n)


def _holm_adjust(raw_p_values: list[float]) -> list[float]:
    m = len(raw_p_values)
    indexed = sorted(enumerate(raw_p_values), key=lambda item: item[1])
    adjusted_sorted: list[float] = [0.0] * m
    running_max = 0.0
    for rank, (_, p_value) in enumerate(indexed, start=1):
        candidate = (m - rank + 1) * p_value
        running_max = max(running_max, candidate)
        adjusted_sorted[rank - 1] = min(running_max, 1.0)

    adjusted: list[float] = [0.0] * m
    for (original_index, _), adj in zip(indexed, adjusted_sorted, strict=True):
        adjusted[original_index] = adj
    return adjusted


def _significance_label(p_value: float | None) -> str:
    if p_value is None:
        return "na"
    if p_value <= 0.001:
        return "***"
    if p_value <= 0.01:
        return "**"
    if p_value <= 0.05:
        return "*"
    return "ns"


def _effect_direction(
    control_values: list[float],
    treatment_values: list[float],
) -> EffectDirection:
    control_mean = _mean(control_values)
    treatment_mean = _mean(treatment_values)
    difference = treatment_mean - control_mean
    if abs(difference) <= 1e-12:
        return EffectDirection.NO_CHANGE
    # deltaCt lower than control implies higher relative expression.
    if treatment_mean < control_mean:
        return EffectDirection.UP
    return EffectDirection.DOWN


def _join_source_scope(rows: list[RelativeExpressionRecord]) -> str:
    scopes = sorted({row.source_scope for row in rows})
    return "|".join(scopes)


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
