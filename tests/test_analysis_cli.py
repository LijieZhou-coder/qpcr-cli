from __future__ import annotations

import shutil
from pathlib import Path
from uuid import uuid4

import yaml
from typer.testing import CliRunner

from qpcr_cli.cli import app


def test_analyze_project_cli_outputs_files_and_metadata(fixtures_dir: Path) -> None:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_analysis_output_{uuid4().hex}"
    try:
        result = runner.invoke(
            app,
            [
                "analyze-project",
                str(fixtures_dir / "configs" / "project_analysis_single_ref.yaml"),
                "--analysis-config",
                str(fixtures_dir / "analysis" / "analysis_single_ref.yaml"),
                "--output",
                str(output_dir),
            ],
        )

        assert result.exit_code == 0
        assert (output_dir / "project_decision.json").exists()
        assert (output_dir / "target_decisions.csv").exists()
        assert (output_dir / "comparison_decisions.csv").exists()
        assert (output_dir / "blocked_target_audit.csv").exists()
        assert (output_dir / "blocked_comparison_audit.csv").exists()
        assert (output_dir / "blocked_comparison_stats.csv").exists()
        assert (output_dir / "analysis_workbook.xlsx").exists()
        assert (output_dir / "plots").exists()
        assert (output_dir / "plots" / "plot_manifest.csv").exists()
        assert (output_dir / "relative_expression.csv").exists()
        assert (output_dir / "biological_replicate_expression.csv").exists()
        assert (output_dir / "reference_components.csv").exists()
        assert (output_dir / "group_summary.csv").exists()
        assert (output_dir / "stats_results.csv").exists()
        assert (output_dir / "analysis_issues.jsonl").exists()
        assert (output_dir / "analysis_metadata.yaml").exists()

        metadata = yaml.safe_load(
            (output_dir / "analysis_metadata.yaml").read_text(encoding="utf-8")
        )
        assert metadata["normalization_mode"] == "ct_arithmetic_mean"
        assert metadata["calibrator_groups"] == ["Control"]
        assert (
            metadata["calibrator_baseline_definition"]
            == "mean_delta_ct_within_calibrator_group"
        )
        assert metadata["statistical_control_group"] == "Control"
        assert metadata["statistical_space"] == "delta_ct"
        assert metadata["posthoc_scope"] == "treatment_vs_control_only"
        assert metadata["biological_replicate_inference"] == "explicit_only"
        assert "Analysis issues:" in result.output
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_analyze_project_cli_project_level_blocking_exits_1(fixtures_dir: Path) -> None:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_analysis_output_blocked_{uuid4().hex}"
    try:
        result = runner.invoke(
            app,
            [
                "analyze-project",
                str(fixtures_dir / "configs" / "project_analysis_single_ref.yaml"),
                "--analysis-config",
                str(fixtures_dir / "analysis" / "analysis_inter_plate_missing_metadata.yaml"),
                "--output",
                str(output_dir),
            ],
        )
        assert result.exit_code == 1
        assert (output_dir / "project_decision.json").exists()
        assert (output_dir / "target_decisions.csv").exists()
        assert (output_dir / "comparison_decisions.csv").exists()
        assert (output_dir / "blocked_target_audit.csv").exists()
        assert (output_dir / "blocked_comparison_audit.csv").exists()
        assert (output_dir / "blocked_comparison_stats.csv").exists()
        assert (output_dir / "analysis_issues.jsonl").exists()
        assert (output_dir / "analysis_metadata.yaml").exists()
        assert (output_dir / "analysis_workbook.xlsx").exists()
        assert not (output_dir / "plots").exists()
        assert not (output_dir / "relative_expression.csv").exists()
        assert not (output_dir / "biological_replicate_expression.csv").exists()
        assert not (output_dir / "reference_components.csv").exists()
        assert not (output_dir / "group_summary.csv").exists()
        assert not (output_dir / "stats_results.csv").exists()
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_analyze_project_cli_target_blocking_still_exits_0(fixtures_dir: Path) -> None:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_analysis_output_target_blocked_{uuid4().hex}"
    try:
        result = runner.invoke(
            app,
            [
                "analyze-project",
                str(fixtures_dir / "configs" / "project_analysis_blocking_targets.yaml"),
                "--analysis-config",
                str(fixtures_dir / "analysis" / "analysis_single_ref.yaml"),
                "--output",
                str(output_dir),
            ],
        )
        assert result.exit_code == 0
        assert (output_dir / "analysis_workbook.xlsx").exists()
        assert (output_dir / "relative_expression.csv").exists()
        assert (output_dir / "group_summary.csv").exists()
        assert "Blocked target contexts:" in result.output
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_analyze_project_cli_comparison_blocked_warns_but_exits_0(fixtures_dir: Path) -> None:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_analysis_output_comp_blocked_{uuid4().hex}"
    try:
        result = runner.invoke(
            app,
            [
                "analyze-project",
                str(fixtures_dir / "configs" / "project_analysis_comparison_blocked.yaml"),
                "--analysis-config",
                str(fixtures_dir / "analysis" / "analysis_comparison_blocked.yaml"),
                "--output",
                str(output_dir),
            ],
        )
        assert result.exit_code == 0
        assert (output_dir / "analysis_workbook.xlsx").exists()
        assert (output_dir / "relative_expression.csv").exists()
        assert (output_dir / "group_summary.csv").exists()
        assert (output_dir / "stats_results.csv").exists()
        assert (output_dir / "blocked_comparison_stats.csv").exists()
        assert "blocked for stats: insufficient_replicates" in result.output
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)
