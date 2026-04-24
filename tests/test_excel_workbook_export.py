from __future__ import annotations

import shutil
from pathlib import Path
from uuid import uuid4

import pandas as pd
from typer.testing import CliRunner

from qpcr_cli.cli import app

_PRISM_WARNING_TEXT = (
    "WARNING: This sheet is formatted solely for GraphPad Prism copy-pasting. "
    "For statistical truth and data auditing, please refer to the Stats_Summary "
    "and QC_Audit_Log sheets."
)


def test_analysis_workbook_created_with_required_sheets(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
        suffix="wb_single",
    )
    try:
        assert result.exit_code == 0
        workbook_path = output_dir / "analysis_workbook.xlsx"
        assert workbook_path.exists()
        with pd.ExcelFile(workbook_path) as workbook:
            assert set(workbook.sheet_names) >= {
                "metadata",
                "raw_ct_long",
                "tech_rep_summary",
                "reference_baseline",
                "template_audit_long",
                "group_summary",
                "stats_results",
                "prism_ready_notes",
                "audit_log",
                "blocked_comparison_stats",
            }
            prism_sheets = _prism_sheet_names(workbook.sheet_names)
            assert len(prism_sheets) >= 1
            assert "prism_ready_wide" not in workbook.sheet_names
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_comparison_blocked_workbook_semantics(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_comparison_blocked.yaml",
        analysis_config="analysis_comparison_blocked.yaml",
        suffix="wb_comp_blocked",
    )
    try:
        assert result.exit_code == 0
        workbook_path = output_dir / "analysis_workbook.xlsx"
        stats_df = pd.read_excel(workbook_path, sheet_name="stats_results")
        blocked_stats_df = pd.read_excel(workbook_path, sheet_name="blocked_comparison_stats")
        prism_notes_df = pd.read_excel(workbook_path, sheet_name="prism_ready_notes")
        audit_log_df = pd.read_excel(workbook_path, sheet_name="audit_log")

        if not stats_df.empty:
            assert "blocked" not in set(stats_df["significance_label"].astype(str))

        assert not blocked_stats_df.empty
        assert "blocked" in set(blocked_stats_df["significance_label"].astype(str))
        assert blocked_stats_df["raw_p_value"].isna().all()
        assert blocked_stats_df["adjusted_p_value"].isna().all()
        assert "comparison" in set(audit_log_df["audit_scope"].astype(str))
        assert not prism_notes_df.empty
        assert prism_notes_df["has_blocked_comparisons"].astype(bool).any()
        assert prism_notes_df["note"].str.contains(
            "does not imply that all comparisons are statistically eligible",
            regex=False,
        ).all()
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_project_blocked_still_generates_audit_first_workbook(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_inter_plate_missing_metadata.yaml",
        suffix="wb_project_blocked",
    )
    try:
        assert result.exit_code == 1
        workbook_path = output_dir / "analysis_workbook.xlsx"
        assert workbook_path.exists()
        metadata_df = pd.read_excel(workbook_path, sheet_name="metadata")
        group_df = pd.read_excel(workbook_path, sheet_name="group_summary")
        stats_df = pd.read_excel(workbook_path, sheet_name="stats_results")

        assert not metadata_df.empty
        assert group_df.empty
        assert stats_df.empty

        with pd.ExcelFile(workbook_path) as workbook:
            assert not _prism_sheet_names(workbook.sheet_names)
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_workbook_multi_reference_and_multi_calibrator_support(fixtures_dir: Path) -> None:
    # Multi-reference coverage
    output_dir_ref, result_ref = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_multi_ref.yaml",
        analysis_config="analysis_multi_ref_ct.yaml",
        suffix="wb_multi_ref",
    )
    try:
        assert result_ref.exit_code == 0
        ref_df = pd.read_excel(
            output_dir_ref / "analysis_workbook.xlsx",
            sheet_name="reference_baseline",
        )
        assert {"REF1", "REF2"}.issubset(set(ref_df["reference_gene"].astype(str)))
    finally:
        if output_dir_ref.exists():
            shutil.rmtree(output_dir_ref)

    # Multi-calibrator coverage: one prism sheet per calibrator.
    output_dir_cal, result_cal = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_multi_calibrator.yaml",
        analysis_config="analysis_multi_calibrator.yaml",
        suffix="wb_multi_calibrator",
    )
    try:
        assert result_cal.exit_code == 0
        workbook_path = output_dir_cal / "analysis_workbook.xlsx"
        with pd.ExcelFile(workbook_path) as workbook:
            prism_sheets = _prism_sheet_names(workbook.sheet_names)
            assert len(prism_sheets) >= 2

        notes_df = pd.read_excel(workbook_path, sheet_name="prism_ready_notes")
        assert {"ControlA", "ControlB"}.issubset(set(notes_df["calibrator_group"].astype(str)))
        assert notes_df["prism_sheet_name"].notna().all()
    finally:
        if output_dir_cal.exists():
            shutil.rmtree(output_dir_cal)


def test_prism_sheet_has_warning_and_grouped_layout(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
        suffix="wb_prism_layout",
    )
    try:
        assert result.exit_code == 0
        workbook_path = output_dir / "analysis_workbook.xlsx"
        with pd.ExcelFile(workbook_path) as workbook:
            prism_sheet = _prism_sheet_names(workbook.sheet_names)[0]
        warning_row = pd.read_excel(workbook_path, sheet_name=prism_sheet, header=None, nrows=1)
        assert str(warning_row.iloc[0, 0]) == _PRISM_WARNING_TEXT

        # Table starts at row 3 (header index 2).
        prism_df = pd.read_excel(workbook_path, sheet_name=prism_sheet, header=2)
        assert not prism_df.empty
        assert prism_df.columns[0] == "target_gene"
        assert any("__rep" in str(column) for column in prism_df.columns[1:])
        forbidden_cols = {"p_value", "raw_p_value", "adjusted_p_value", "significance_label"}
        assert not (forbidden_cols & set(prism_df.columns.astype(str)))
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_template_audit_uses_summarized_techrep_level(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_single_ref.yaml",
        analysis_config="analysis_single_ref.yaml",
        suffix="wb_template_granularity",
    )
    try:
        assert result.exit_code == 0
        template_df = pd.read_excel(
            output_dir / "analysis_workbook.xlsx",
            sheet_name="template_audit_long",
        )
        assert not template_df.empty
        assert set(template_df["audit_granularity"].astype(str)) == {"summarized_techrep_level"}
        assert "audit_stat_basis" in template_df.columns
        assert set(template_df["audit_stat_basis"].astype(str)) == {
            "summarized_relative_expression_rows"
        }
        assert "fold_change_mean_within_exported_audit_rows" in template_df.columns
        assert "fold_change_sd_within_exported_audit_rows" in template_df.columns
        assert template_df["audit_note"].str.contains(
            "No reliable target/reference per-well pairing",
            regex=False,
        ).all()
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def test_prism_sheets_use_eligible_data_only(fixtures_dir: Path) -> None:
    output_dir, result = _run_analyze(
        fixtures_dir=fixtures_dir,
        project_config="project_analysis_blocking_targets.yaml",
        analysis_config="analysis_single_ref.yaml",
        suffix="wb_prism_eligible",
    )
    try:
        assert result.exit_code == 0
        workbook_path = output_dir / "analysis_workbook.xlsx"
        with pd.ExcelFile(workbook_path) as workbook:
            prism_sheets = _prism_sheet_names(workbook.sheet_names)
        assert prism_sheets

        for prism_sheet in prism_sheets:
            prism_df = pd.read_excel(workbook_path, sheet_name=prism_sheet, header=2)
            assert "TARGET_BAD" not in set(prism_df["target_gene"].astype(str))
            assert "TARGET_OK" in set(prism_df["target_gene"].astype(str))
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)


def _prism_sheet_names(sheet_names: list[str]) -> list[str]:
    return sorted(
        [
            name
            for name in sheet_names
            if name.startswith("prism_") and name != "prism_ready_notes"
        ]
    )


def _run_analyze(
    *,
    fixtures_dir: Path,
    project_config: str,
    analysis_config: str,
    suffix: str,
) -> tuple[Path, object]:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_{suffix}_{uuid4().hex}"
    result = runner.invoke(
        app,
        [
            "analyze-project",
            str(fixtures_dir / "configs" / project_config),
            "--analysis-config",
            str(fixtures_dir / "analysis" / analysis_config),
            "--output",
            str(output_dir),
        ],
    )
    return output_dir, result
