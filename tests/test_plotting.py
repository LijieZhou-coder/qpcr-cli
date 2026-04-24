from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from qpcr_cli.analysis.models import (
    AnalysisRunResult,
    BlockingScope,
    ComparisonEligibilityDecision,
    EffectDirection,
    EligibilityStatus,
    StatsResultRecord,
)
from qpcr_cli.analysis.pipeline import run_analysis
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.reporting.plotting import (
    PlannedReplicatePoint,
    PlotPlan,
    _visible_data_top,
    build_plot_plans,
)
from qpcr_cli.services.project_runner import run_project


def test_blocked_comparison_never_gets_annotation(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_comparison_blocked.yaml",
        analysis_config="analysis_comparison_blocked.yaml",
    )

    plan = _find_plan(result, target_gene="TARGET", calibrator_group="Control")
    annotated = {item.comparison for item in plan.annotations}

    assert "Control_vs_DrugB" not in annotated
    assert "Control_vs_DrugB" in set(plan.blocked_comparisons)


def test_allowed_comparison_with_stats_gets_annotation(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )

    plan = _find_plan(result, target_gene="TARGET", calibrator_group="Control")
    annotated = {item.comparison for item in plan.annotations}
    assert "Control_vs_Treated" in annotated
    assert any(
        row.target_gene == "TARGET"
        and row.calibrator_group == "Control"
        and row.comparison_scope == "treatment_vs_control"
        and row.control_group == "Control"
        and row.treatment_group == "Treated"
        for row in result.eligible_stats_results
    )


def test_plotting_uses_only_eligible_group_summary(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_blocking_targets.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    plans = build_plot_plans(result)
    target_genes = {plan.target_gene for plan in plans}
    assert "TARGET_OK" in target_genes
    assert "TARGET_BAD" not in target_genes
    assert all(point.sample_group is not None for plan in plans for point in plan.replicate_points)


def test_plotting_does_not_infer_permission_from_stats_presence(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_comparison_blocked.yaml",
        analysis_config="analysis_comparison_blocked.yaml",
    )
    fake_stats = StatsResultRecord(
        target_gene="TARGET",
        calibrator_group="Control",
        comparison_scope="treatment_vs_control",
        control_group="Control",
        treatment_group="DrugB",
        group_count=2,
        n_bio_reps_control=3,
        n_bio_reps_treatment=1,
        test_name="fake_test",
        posthoc_method="none",
        multiplicity_method="none",
        statistical_space="delta_ct",
        statistic_value=0.0,
        raw_p_value=0.001,
        adjusted_p_value=0.001,
        significance_label="***",
        effect_direction=EffectDirection.UP,
        notes="synthetic row to test permission source",
    )
    tampered_result = replace(
        result,
        eligible_stats_results=[*result.eligible_stats_results, fake_stats],
    )

    plan = _find_plan(tampered_result, target_gene="TARGET", calibrator_group="Control")
    annotated = {item.comparison for item in plan.annotations}
    assert "Control_vs_DrugB" not in annotated
    assert plan.replicate_points


def test_group_order_prefers_control_group_over_calibrator_group(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    mutated_decisions = []
    for decision in result.comparison_decisions:
        if (
            decision.target_gene == "TARGET"
            and decision.calibrator_group == "Control"
            and decision.comparison == "Control_vs_Treated"
        ):
            mutated_decisions.append(
                replace(
                    decision,
                    control_group="Treated",
                    comparison="Treated_vs_Control",
                )
            )
        else:
            mutated_decisions.append(decision)
    mutated_result = replace(result, comparison_decisions=mutated_decisions)

    plan = _find_plan(mutated_result, target_gene="TARGET", calibrator_group="Control")
    assert plan.group_order[0] == "Treated"


def test_multiple_control_groups_for_same_plot_key_raises(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    extra_decision = ComparisonEligibilityDecision(
        scope=BlockingScope.COMPARISON,
        status=EligibilityStatus.BLOCKED,
        comparison_status=EligibilityStatus.BLOCKED,
        blocking_reasons=["synthetic_multiple_controls"],
        blocking_reason_codes=["synthetic_multiple_controls"],
        blocking_reason_text="synthetic_multiple_controls",
        target_gene="TARGET",
        calibrator_group="Control",
        comparison="AltControl_vs_Treated",
        control_group="AltControl",
        treatment_group="Treated",
        blocked_stage="comparison_gate",
        eligible_for_stats_results=False,
        decision_source="test",
        allow_summary_export=True,
        allow_stats_export=False,
        allow_plotting=True,
        allow_significance_annotation=False,
    )
    mutated_result = replace(
        result,
        comparison_decisions=[*result.comparison_decisions, extra_decision],
    )

    try:
        build_plot_plans(mutated_result)
    except RuntimeError as exc:
        assert "multiple control groups found for plot key" in str(exc)
    else:
        raise AssertionError("Expected RuntimeError for multiple control groups")


def test_non_drawable_label_is_excluded_from_annotations(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    mutated_stats = []
    for row in result.eligible_stats_results:
        if (
            row.target_gene == "TARGET"
            and row.calibrator_group == "Control"
            and row.comparison_scope == "treatment_vs_control"
            and row.control_group == "Control"
            and row.treatment_group == "Treated"
        ):
            mutated_stats.append(replace(row, significance_label="na"))
        else:
            mutated_stats.append(row)
    mutated_result = replace(result, eligible_stats_results=mutated_stats)

    plan = _find_plan(mutated_result, target_gene="TARGET", calibrator_group="Control")
    annotated = {item.comparison for item in plan.annotations}
    assert "Control_vs_Treated" not in annotated
    assert "Control_vs_Treated" in set(plan.skipped_allowed_without_stats)


def test_duplicate_decision_key_raises(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    duplicate = None
    for decision in result.comparison_decisions:
        if (
            decision.target_gene == "TARGET"
            and decision.calibrator_group == "Control"
            and decision.comparison == "Control_vs_Treated"
        ):
            duplicate = decision
            break
    assert duplicate is not None
    mutated_result = replace(
        result,
        comparison_decisions=[*result.comparison_decisions, duplicate],
    )

    try:
        build_plot_plans(mutated_result)
    except RuntimeError as exc:
        assert "duplicate comparison decision key" in str(exc)
    else:
        raise AssertionError("Expected RuntimeError for duplicate comparison decision key")


def test_replicate_points_align_with_plot_key(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_multi_calibrator.yaml",
        analysis_config="analysis_multi_calibrator.yaml",
    )
    plan = _find_plan(result, target_gene="TARGET", calibrator_group="ControlA")
    groups = {point.sample_group for point in plan.replicate_points}
    assert groups <= set(plan.group_order)
    assert "ControlA" in groups


def test_group_without_replicates_keeps_bar_but_no_points(fixtures_dir: Path) -> None:
    result = _run_result(
        fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
    )
    filtered = [
        row
        for row in result.eligible_relative_expression_records
        if not (
            row.target_gene == "TARGET"
            and row.calibrator_group == "Control"
            and row.sample_group == "Treated"
        )
    ]
    mutated = replace(result, eligible_relative_expression_records=filtered)

    plan = _find_plan(mutated, target_gene="TARGET", calibrator_group="Control")
    assert "Treated" in plan.group_order
    assert all(point.sample_group != "Treated" for point in plan.replicate_points)
    # Annotation permission contract remains decision-first.
    assert any(item.comparison == "Control_vs_Treated" for item in plan.annotations)


def test_visible_data_top_accounts_for_replicate_points() -> None:
    top = _visible_data_top(
        y_values=[1.0, 1.2],
        error_values=[0.1, 0.1],
        replicate_points=[
            PlannedReplicatePoint(
                sample_group="Treated",
                fold_change=1.9,
                sample_id="S1",
                bio_replicate="1",
            )
        ],
    )
    assert top > 1.3


def _run_result(
    fixtures_dir: Path,
    *,
    project_config: str,
    analysis_config: str,
) -> AnalysisRunResult:
    project_result = run_project(fixtures_dir / "configs" / project_config)
    config = load_analysis_config(fixtures_dir / "analysis" / analysis_config)
    return run_analysis(project_result, config)


def _find_plan(
    result: AnalysisRunResult,
    *,
    target_gene: str,
    calibrator_group: str,
) -> PlotPlan:
    plans = build_plot_plans(result)
    matches = [
        plan
        for plan in plans
        if plan.target_gene == target_gene and plan.calibrator_group == calibrator_group
    ]
    assert matches
    return matches[0]
