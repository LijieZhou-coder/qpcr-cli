from __future__ import annotations

from pathlib import Path

from qpcr_cli.analysis.models import (
    BlockingScope,
    ComparisonEligibilityDecision,
    EligibilityStatus,
    RelativeExpressionRecord,
)
from qpcr_cli.analysis.pipeline import run_analysis
from qpcr_cli.analysis.statistics import build_group_summary, run_significance_tests
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.config.analysis_models import ReferenceAggregationMode
from qpcr_cli.models.raw import IssueSeverity
from qpcr_cli.services.project_runner import run_project


def test_bio_replicate_is_explicit_only_and_not_inferred() -> None:
    rows = [
        RelativeExpressionRecord(
            target_gene="TARGET",
            sample_id="Control_X",
            sample_group="Control",
            bio_replicate=None,
            calibrator_group="Control",
            normalization_mode=ReferenceAggregationMode.CT_ARITHMETIC_MEAN,
            reference_profile_id="ct_arithmetic_mean:REF",
            plate_id="P1",
            run_id="R1",
            batch_id="B1",
            target_ct_mean=25.0,
            reference_baseline_ct=20.0,
            delta_ct=5.0,
            calibrator_delta_ct=5.0,
            delta_delta_ct=0.0,
            fold_change=1.0,
            n_tech_reps_target=3,
            n_tech_reps_reference=3,
            source_scope="synthetic",
        )
    ]

    summaries, issues, eligible_rows = build_group_summary(rows)
    assert summaries == []
    assert eligible_rows == []
    assert any(
        issue.stage == "stats_input"
        and issue.severity == IssueSeverity.WARNING
        and "bio_replicate is missing" in issue.message
        for issue in issues
    )


def test_two_group_path_uses_welch_t_test(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_single_ref.yaml")
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    rows = [
        row
        for row in result.eligible_stats_results
        if row.comparison_scope == "treatment_vs_control"
    ]
    assert len(rows) == 1
    row = rows[0]
    assert row.test_name == "welch_t_test"
    assert row.group_count == 2
    assert row.statistical_space == "delta_ct"
    assert row.adjusted_p_value is not None
    assert row.significance_label in {"ns", "*", "**", "***"}


def test_three_group_path_runs_anova_then_control_only_posthoc(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_stats_three_groups.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_stats_three_groups.yaml")
    result = run_analysis(project_result, config)

    overall_rows = [
        row
        for row in result.eligible_stats_results
        if row.comparison_scope == "overall_group_effect"
    ]
    assert len(overall_rows) == 1
    assert overall_rows[0].test_name == "one_way_anova"
    assert overall_rows[0].raw_p_value is not None

    pair_rows = [
        row
        for row in result.eligible_stats_results
        if row.comparison_scope == "treatment_vs_control"
    ]
    assert {row.treatment_group for row in pair_rows} == {"DrugA", "DrugB"}
    assert all(row.test_name == "pairwise_welch_after_anova" for row in pair_rows)
    assert all(row.multiplicity_method == "holm" for row in pair_rows)
    assert result.metadata.multiplicity_method == "holm"
    assert result.metadata.posthoc_scope == "treatment_vs_control_only"
    assert result.metadata.statistical_space == "delta_ct"
    assert result.metadata.biological_replicate_inference == "explicit_only"


def test_target_level_blocking_missing_reference_baseline(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_missing_reference.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    blocked = [
        decision
        for decision in result.target_decisions
        if decision.target_gene == "TARGET_REFMISS"
        and decision.calibrator_group == "Control"
        and decision.status.value == "blocked"
    ]
    assert blocked
    assert "missing_reference_baseline" in blocked[0].blocking_reasons
    assert all(row.target_gene != "TARGET_REFMISS" for row in result.eligible_group_summary_records)


def test_target_level_blocking_missing_calibrator_baseline(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_blocking_targets.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    blocked = [
        decision
        for decision in result.target_decisions
        if decision.target_gene == "TARGET_BAD"
        and decision.calibrator_group == "Control"
        and decision.status.value == "blocked"
    ]
    assert blocked
    assert "missing_calibrator_baseline" in blocked[0].blocking_reasons
    assert all(row.target_gene != "TARGET_BAD" for row in result.eligible_stats_results)


def test_blocked_target_does_not_block_other_eligible_target(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_blocking_targets.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    assert any(
        decision.target_gene == "TARGET_BAD" and decision.status.value == "blocked"
        for decision in result.target_decisions
    )
    assert any(
        decision.target_gene == "TARGET_OK" and decision.status.value == "eligible"
        for decision in result.target_decisions
    )
    assert any(row.target_gene == "TARGET_OK" for row in result.eligible_group_summary_records)


def test_comparison_level_blocked_has_no_significance_star(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_comparison_blocked.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_comparison_blocked.yaml")
    result = run_analysis(project_result, config)

    blocked_comparisons = [
        row
        for row in result.blocked_comparison_stats_rows
        if row.comparison_scope == "treatment_vs_control"
        and row.treatment_group == "DrugB"
    ]
    assert blocked_comparisons
    row = blocked_comparisons[0]
    assert row.significance_label == "blocked"
    assert row.raw_p_value is None
    assert row.adjusted_p_value is None
    assert all(
        not (
            stats_row.comparison_scope == "treatment_vs_control"
            and stats_row.treatment_group == "DrugB"
        )
        for stats_row in result.eligible_stats_results
    )
    blocked_decisions = [
        decision
        for decision in result.comparison_decisions
        if decision.treatment_group == "DrugB"
    ]
    assert blocked_decisions
    decision = blocked_decisions[0]
    assert decision.status.value == "blocked"
    assert decision.comparison_status.value == "blocked"
    assert decision.allow_stats_export is False
    assert decision.allow_significance_annotation is False
    assert decision.eligible_for_stats_results is False
    assert decision.blocking_reason_codes == ["insufficient_replicates"]
    assert decision.blocked_stage == "comparison_gate"


def test_control_only_does_not_trigger_target_blocking(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_control_only.yaml")
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    target_decisions = [
        decision
        for decision in result.target_decisions
        if decision.target_gene == "TARGET" and decision.calibrator_group == "Control"
    ]
    assert target_decisions
    assert target_decisions[0].status.value == "eligible"
    assert any(row.target_gene == "TARGET" for row in result.eligible_group_summary_records)
    assert not any(
        row.target_gene == "TARGET" and row.comparison_scope == "treatment_vs_control"
        for row in result.eligible_stats_results
    )
    control_only_decisions = [
        decision
        for decision in result.comparison_decisions
        if decision.target_gene == "TARGET"
        and decision.calibrator_group == "Control"
        and decision.comparison == "Control_vs_none"
    ]
    assert control_only_decisions
    assert control_only_decisions[0].allow_significance_annotation is False
    assert control_only_decisions[0].eligible_for_stats_results is False
    assert any(
        row.target_gene == "TARGET"
        and row.comparison_scope == "treatment_vs_control"
        and row.significance_label == "blocked"
        and row.raw_p_value is None
        and row.adjusted_p_value is None
        for row in result.blocked_comparison_stats_rows
    )


def test_stats_space_and_explicit_bio_inference_metadata(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_single_ref.yaml")
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    result = run_analysis(project_result, config)

    assert result.metadata.statistical_space == "delta_ct"
    assert result.metadata.biological_replicate_inference == "explicit_only"


def test_comparison_decisions_are_single_annotation_permission_source(
    fixtures_dir: Path,
) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_comparison_blocked.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_comparison_blocked.yaml")
    result = run_analysis(project_result, config)

    # Decision layer is the annotation authority.
    permission_map = {
        (d.target_gene, d.calibrator_group, d.comparison): d.allow_significance_annotation
        for d in result.comparison_decisions
    }
    stats_keys = {
        (
            row.target_gene,
            row.calibrator_group,
            f"{row.control_group}_vs_{row.treatment_group or 'none'}",
        )
        for row in result.eligible_stats_results
        if row.comparison_scope == "treatment_vs_control"
    }
    assert stats_keys == {key for key, allowed in permission_map.items() if allowed}
    assert all(
        not allowed
        for key, allowed in permission_map.items()
        if key not in stats_keys
    )


def test_run_significance_tests_raises_when_eligible_decisions_have_multiple_controls() -> None:
    rows = [
        RelativeExpressionRecord(
            target_gene="TARGET",
            sample_id="Control_A_B1",
            sample_group="ControlA",
            bio_replicate="1",
            calibrator_group="ControlA",
            normalization_mode=ReferenceAggregationMode.CT_ARITHMETIC_MEAN,
            reference_profile_id="ct_arithmetic_mean:REF",
            plate_id="P1",
            run_id="R1",
            batch_id="B1",
            target_ct_mean=25.0,
            reference_baseline_ct=20.0,
            delta_ct=5.0,
            calibrator_delta_ct=5.0,
            delta_delta_ct=0.0,
            fold_change=1.0,
            n_tech_reps_target=3,
            n_tech_reps_reference=3,
            source_scope="synthetic",
        ),
        RelativeExpressionRecord(
            target_gene="TARGET",
            sample_id="Drug_A_B1",
            sample_group="DrugA",
            bio_replicate="1",
            calibrator_group="ControlA",
            normalization_mode=ReferenceAggregationMode.CT_ARITHMETIC_MEAN,
            reference_profile_id="ct_arithmetic_mean:REF",
            plate_id="P1",
            run_id="R1",
            batch_id="B1",
            target_ct_mean=24.5,
            reference_baseline_ct=20.0,
            delta_ct=4.5,
            calibrator_delta_ct=5.0,
            delta_delta_ct=-0.5,
            fold_change=1.41,
            n_tech_reps_target=3,
            n_tech_reps_reference=3,
            source_scope="synthetic",
        ),
    ]
    decisions = [
        ComparisonEligibilityDecision(
            scope=BlockingScope.COMPARISON,
            status=EligibilityStatus.ELIGIBLE,
            comparison_status=EligibilityStatus.ELIGIBLE,
            blocking_reasons=[],
            blocking_reason_codes=[],
            blocking_reason_text=None,
            target_gene="TARGET",
            calibrator_group="ControlA",
            comparison="ControlA_vs_DrugA",
            control_group="ControlA",
            treatment_group="DrugA",
            blocked_stage=None,
            eligible_for_stats_results=True,
            decision_source="test",
            allow_summary_export=True,
            allow_stats_export=True,
            allow_plotting=True,
            allow_significance_annotation=True,
        ),
        ComparisonEligibilityDecision(
            scope=BlockingScope.COMPARISON,
            status=EligibilityStatus.ELIGIBLE,
            comparison_status=EligibilityStatus.ELIGIBLE,
            blocking_reasons=[],
            blocking_reason_codes=[],
            blocking_reason_text=None,
            target_gene="TARGET",
            calibrator_group="ControlA",
            comparison="ControlB_vs_DrugA",
            control_group="ControlB",
            treatment_group="DrugA",
            blocked_stage=None,
            eligible_for_stats_results=True,
            decision_source="test",
            allow_summary_export=True,
            allow_stats_export=True,
            allow_plotting=True,
            allow_significance_annotation=True,
        ),
    ]
    config = load_analysis_config(
        Path("tests/fixtures/analysis/analysis_comparison_blocked.yaml")
    )

    try:
        run_significance_tests(rows, decisions, config)
    except RuntimeError as exc:
        assert "multiple control_group values found" in str(exc)
    else:
        raise AssertionError("Expected RuntimeError for multiple control groups")
