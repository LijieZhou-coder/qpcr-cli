from __future__ import annotations

from dataclasses import asdict
from pathlib import Path

import pandas as pd

from qpcr_cli.analysis import pipeline as pipeline_module
from qpcr_cli.analysis.models import (
    AnalysisRunResult,
    BlockedComparisonAuditRow,
    ComparisonEligibilityDecision,
    EffectDirection,
    EligibilityStatus,
    BlockingScope,
    StatsResultRecord,
)
from qpcr_cli.analysis.pipeline import (
    AnalysisDatasetRow,
    build_reference_components,
    run_analysis,
    summarize_technical_replicates,
)
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.models.raw import IssueSeverity
from qpcr_cli.services.project_runner import run_project


def test_single_reference_pipeline_matches_golden(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_single_ref.yaml")
    analysis_config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")

    result = run_analysis(project_result, analysis_config)

    actual = _relative_expression_df(result).sort_values(["sample_id"]).reset_index(drop=True)
    expected = pd.read_csv(
        fixtures_dir / "analysis" / "expected" / "single_ref_relative_expression.csv"
    ).sort_values(["sample_id"]).reset_index(drop=True)
    actual["bio_replicate"] = actual["bio_replicate"].astype(str)
    expected["bio_replicate"] = expected["bio_replicate"].astype(str)

    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-9, atol=1e-9)
    assert result.metadata.normalization_mode.value == "ct_arithmetic_mean"
    assert (
        result.metadata.calibrator_baseline_definition
        == "mean_delta_ct_within_calibrator_group"
    )


def test_inter_plate_mode_reports_missing_plate_metadata(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_single_ref.yaml")
    analysis_config = load_analysis_config(
        fixtures_dir / "analysis" / "analysis_inter_plate_missing_metadata.yaml"
    )

    result = run_analysis(project_result, analysis_config)

    assert any(
        issue.severity == IssueSeverity.ERROR
        and "not safely implemented" in issue.message
        for issue in result.issues
    )
    assert result.project_decision.status.value == "blocked"
    assert result.eligible_relative_expression_records == []


def test_reference_completeness_warns_when_all_references_missing(fixtures_dir: Path) -> None:
    analysis_config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")
    rows = [
        AnalysisDatasetRow(
            sample_id="SampleX_B1",
            sample_group="SampleX",
            bio_replicate="1",
            target_gene="TARGET",
            ct_value=22.0,
            source_scope="synthetic",
            plate_id="P1",
            run_id="R1",
            batch_id="B1",
        )
    ]
    summaries = summarize_technical_replicates(rows)

    _components, issues = build_reference_components(summaries, analysis_config)

    assert any(
        issue.stage == "reference_components"
        and issue.severity == IssueSeverity.ERROR
        and "reference genes missing for sample" in issue.message
        and issue.sample_id == "SampleX_B1"
        for issue in issues
    )


def test_pipeline_uses_stats_output_without_business_refilter(
    fixtures_dir: Path,
    monkeypatch,
) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_single_ref.yaml")
    analysis_config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref.yaml")

    def _fake_eval(
        *,
        all_relative_expression_records,
        target_decisions,
        control_group,
    ) -> tuple[list[ComparisonEligibilityDecision], list[BlockedComparisonAuditRow]]:
        _ = all_relative_expression_records, target_decisions, control_group
        return [], []

    def _fake_stats(rows, comparison_decisions, config):
        _ = rows, comparison_decisions, config
        return (
            [
                StatsResultRecord(
                    target_gene="TARGET1",
                    calibrator_group="Control",
                    comparison_scope="treatment_vs_control",
                    control_group="Control",
                    treatment_group="DrugA",
                    group_count=2,
                    n_bio_reps_control=3,
                    n_bio_reps_treatment=3,
                    test_name="welch_t_test",
                    posthoc_method="none",
                    multiplicity_method="none",
                    statistical_space="delta_ct",
                    statistic_value=1.23,
                    raw_p_value=0.12,
                    adjusted_p_value=0.12,
                    significance_label="ns",
                    effect_direction=EffectDirection.NO_CHANGE,
                    notes=None,
                )
            ],
            [],
            "none",
            "none",
        )

    monkeypatch.setattr(
        pipeline_module,
        "evaluate_comparison_eligibility",
        _fake_eval,
    )
    monkeypatch.setattr(
        pipeline_module,
        "run_significance_tests",
        _fake_stats,
    )

    try:
        run_analysis(project_result, analysis_config)
    except RuntimeError as exc:
        assert "internal contract violation" in str(exc)
    else:
        raise AssertionError("Expected internal contract violation on stats/decision mismatch")


def _relative_expression_df(result: AnalysisRunResult) -> pd.DataFrame:
    records = result.relative_expression_records
    rows = []
    for record in records:
        row = asdict(record)
        row["normalization_mode"] = record.normalization_mode.value
        rows.append(row)
    return pd.DataFrame(rows)
