"""Excel workbook export for analysis audit and reporting handoff."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Any

import pandas as pd

from qpcr_cli.analysis.models import (
    AnalysisRunResult,
    ReferenceAggregateRecord,
    RelativeExpressionRecord,
)
from qpcr_cli.analysis.pipeline import build_analysis_dataset, summarize_technical_replicates
from qpcr_cli.config.analysis_models import AnalysisConfig
from qpcr_cli.models.canonical import CanonicalRecord
from qpcr_cli.services.project_runner import ProjectRunResult

_PRISM_WARNING_TEXT = (
    "WARNING: This sheet is formatted solely for GraphPad Prism copy-pasting. "
    "For statistical truth and data auditing, please refer to the Stats_Summary "
    "and QC_Audit_Log sheets."
)


def write_analysis_workbook(
    *,
    analysis_result: AnalysisRunResult,
    project_result: ProjectRunResult,
    analysis_config: AnalysisConfig,
    output_path: Path,
) -> None:
    """Write a traceable analysis workbook without changing analysis contracts."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    prism_records = analysis_result.eligible_relative_expression_records
    calibrator_groups = sorted({record.calibrator_group for record in prism_records})
    prism_sheet_map = _build_prism_sheet_map(calibrator_groups)
    prism_sheet_frames = _prism_grouped_sheet_frames(prism_records)

    sheet_frames: list[tuple[str, pd.DataFrame, int, str | None]] = [
        ("metadata", _metadata_df(analysis_result), 0, None),
        (
            "raw_ct_long",
            _raw_ct_long_df(project_result, analysis_config.reference_genes),
            0,
            None,
        ),
        ("tech_rep_summary", _tech_rep_summary_df(project_result, analysis_config), 0, None),
        ("reference_baseline", _reference_baseline_df(analysis_result), 0, None),
        ("template_audit_long", _template_audit_long_df(analysis_result), 0, None),
        (
            "group_summary",
            _dataclass_list_df(analysis_result.eligible_group_summary_records),
            0,
            None,
        ),
        ("stats_results", _dataclass_list_df(analysis_result.eligible_stats_results), 0, None),
        (
            "blocked_comparison_stats",
            _dataclass_list_df(analysis_result.blocked_comparison_stats_rows),
            0,
            None,
        ),
    ]

    for calibrator in calibrator_groups:
        sheet_name = prism_sheet_map[calibrator]
        frame = prism_sheet_frames.get(sheet_name, pd.DataFrame(columns=["target_gene"]))
        sheet_frames.append((sheet_name, frame, 2, _PRISM_WARNING_TEXT))

    sheet_frames.extend(
        [
            (
                "prism_ready_notes",
                _prism_ready_notes_df(analysis_result, prism_sheet_map),
                0,
                None,
            ),
            ("audit_log", _audit_log_df(analysis_result), 0, None),
        ]
    )

    with pd.ExcelWriter(output_path, engine="xlsxwriter") as writer:
        for sheet_name, frame, start_row, warning_text in sheet_frames:
            _write_sheet(
                writer,
                sheet_name=sheet_name,
                frame=frame,
                start_row=start_row,
                warning_text=warning_text,
            )
        _apply_xlsxwriter_layout(writer, sheet_frames)


def _metadata_df(result: AnalysisRunResult) -> pd.DataFrame:
    metadata = result.metadata_dump()
    metadata_rows: list[dict[str, str]] = [
        {"field": "project_id", "value": str(metadata.get("project_id"))},
        {"field": "normalization_mode", "value": str(metadata.get("normalization_mode"))},
        {"field": "reference_genes", "value": ", ".join(metadata.get("reference_genes", []))},
        {
            "field": "calibrator_groups",
            "value": ", ".join(metadata.get("calibrator_groups", [])),
        },
        {
            "field": "statistical_control_group",
            "value": str(metadata.get("statistical_control_group")),
        },
        {"field": "statistical_space", "value": str(metadata.get("statistical_space"))},
        {
            "field": "biological_replicate_inference",
            "value": str(metadata.get("biological_replicate_inference")),
        },
        {"field": "multiplicity_method", "value": str(metadata.get("multiplicity_method"))},
        {"field": "analysis_config_source", "value": str(metadata.get("analysis_config_source"))},
        {"field": "plate_correction_mode", "value": str(metadata.get("plate_correction_mode"))},
        {
            "field": "prism_sheet_layout",
            "value": "grouped_table_graph_by_row",
        },
        {"field": "prism_sheet_split_by", "value": "calibrator_group"},
        {"field": "prism_sheet_rows", "value": "target_gene"},
        {"field": "prism_sheet_datasets", "value": "sample_group"},
        {"field": "prism_sheet_subcolumns", "value": "biological_replicates"},
        {
            "field": "prism_output_design_note",
            "value": (
                "Prism-ready output is split into one sheet per calibrator_group to "
                "reduce copy/paste mistakes and align with GraphPad Prism grouped-table workflow."
            ),
        },
        {
            "field": "stats_results_role",
            "value": "statistical summary and significance eligibility layer",
        },
        {"field": "audit_log_role", "value": "QC/audit overview layer"},
        {
            "field": "workbook_generation_note",
            "value": (
                "Workbook is an audit/reporting intermediate artifact. "
                "Main result sheets contain eligible data only."
            ),
        },
        {
            "field": "audit_granularity_note",
            "value": (
                "template_audit_long currently exports summarized_techrep_level. "
                "Paired well-level target/reference mapping is not inferred."
            ),
        },
        {
            "field": "prism_wide_sheet_note",
            "value": (
                "Prism-ready sheets are convenience-oriented and derived from "
                "eligible data only."
            ),
        },
        {
            "field": "contract_note_1",
            "value": (
                "Main result sheets contain eligible data only. "
                "Blocked contexts are reported separately in the audit sheet."
            ),
        },
        {
            "field": "contract_note_2",
            "value": (
                "Prism-ready sheets are downstream convenience exports and do not redefine "
                "analysis eligibility or statistical validity."
            ),
        },
    ]
    return pd.DataFrame(metadata_rows)


def _raw_ct_long_df(project_result: ProjectRunResult, reference_genes: list[str]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    reference_set = {gene.upper() for gene in reference_genes}
    for file_result in project_result.files:
        for record in file_result.records:
            rows.append(_raw_ct_row(record, file_result.file_id, reference_set))
    df = pd.DataFrame(rows)
    return _sorted_df(
        df,
        ["source_scope", "sample_group", "sample_id", "bio_replicate", "target_gene", "row_index"],
    )


def _raw_ct_row(
    record: CanonicalRecord,
    source_scope: str,
    reference_set: set[str],
) -> dict[str, Any]:
    target_gene = record.gene_id
    target_upper = target_gene.upper() if target_gene else ""
    return {
        "source_scope": source_scope,
        "source_file": str(record.source_file),
        "row_index": record.row_index,
        "sample_id": record.sample_id,
        "sample_group": record.sample_group,
        "bio_replicate": record.bio_replicate,
        "target_gene": target_gene,
        "is_reference_gene": target_upper in reference_set if target_gene else False,
        "ct_value": record.ct_value,
        "ct_metric": record.ct_metric.value,
        "plate_id": _metadata_text(record.metadata, "Plate"),
        "run_id": _metadata_text(record.metadata, "Run"),
        "batch_id": _metadata_text(record.metadata, "Batch"),
        "well": record.well,
        "raw_name": record.sample_raw,
        "parsed_name": record.sample_id,
        "is_valid": record.is_valid,
        "exclude_reason": record.exclude_reason,
    }


def _tech_rep_summary_df(project_result: ProjectRunResult, config: AnalysisConfig) -> pd.DataFrame:
    dataset = build_analysis_dataset(project_result, config)
    summaries = summarize_technical_replicates(dataset.rows)
    reference_set = {gene.upper() for gene in config.reference_genes}
    rows = []
    for summary in summaries:
        rows.append(
            {
                "sample_id": summary.sample_id,
                "sample_group": summary.sample_group,
                "bio_replicate": summary.bio_replicate,
                "target_gene": summary.target_gene,
                "is_reference_gene": summary.target_gene.upper() in reference_set,
                "ct_mean": summary.ct_mean,
                "ct_sd": None,
                "n_tech_reps": summary.n_tech_reps,
                "plate_id": summary.plate_id,
                "run_id": summary.run_id,
                "batch_id": summary.batch_id,
                "source_scope": summary.source_scope,
            }
        )
    df = pd.DataFrame(rows)
    return _sorted_df(
        df,
        ["source_scope", "sample_group", "sample_id", "bio_replicate", "target_gene"],
    )


def _reference_baseline_df(result: AnalysisRunResult) -> pd.DataFrame:
    aggregate_map: dict[
        tuple[str, str | None, str | None, str | None, str | None, str | None, str],
        ReferenceAggregateRecord,
    ] = {}
    for aggregate_record in result.reference_aggregates:
        key = (
            aggregate_record.sample_id,
            aggregate_record.sample_group,
            aggregate_record.bio_replicate,
            aggregate_record.plate_id,
            aggregate_record.run_id,
            aggregate_record.batch_id,
            aggregate_record.source_scope,
        )
        aggregate_map[key] = aggregate_record

    rows: list[dict[str, Any]] = []
    for component in result.reference_components:
        key = (
            component.sample_id,
            component.sample_group,
            component.bio_replicate,
            component.plate_id,
            component.run_id,
            component.batch_id,
            component.source_scope,
        )
        aggregate = aggregate_map.get(key)
        rows.append(
            {
                "sample_id": component.sample_id,
                "sample_group": component.sample_group,
                "bio_replicate": component.bio_replicate,
                "reference_gene": component.reference_gene,
                "component_ct_mean": component.ct_mean,
                "reference_profile_id": aggregate.reference_profile_id if aggregate else None,
                "normalization_mode": component.normalization_mode.value,
                "reference_baseline_ct": aggregate.reference_baseline_ct if aggregate else None,
                "reference_baseline_expression": (
                    aggregate.reference_baseline_expression if aggregate else None
                ),
                "n_tech_reps_reference": aggregate.n_tech_reps_reference if aggregate else None,
                "plate_id": component.plate_id,
                "run_id": component.run_id,
                "batch_id": component.batch_id,
                "source_scope": component.source_scope,
            }
        )
    df = pd.DataFrame(rows)
    return _sorted_df(
        df,
        ["source_scope", "sample_group", "sample_id", "bio_replicate", "reference_gene"],
    )


def _template_audit_long_df(result: AnalysisRunResult) -> pd.DataFrame:
    rows = []
    grouped_fold: dict[tuple[str, str, str], list[float]] = {}
    for record in result.eligible_relative_expression_records:
        key = (record.sample_id, record.target_gene, record.calibrator_group)
        grouped_fold.setdefault(key, []).append(record.fold_change)

    for record in result.eligible_relative_expression_records:
        key = (record.sample_id, record.target_gene, record.calibrator_group)
        fold_values = grouped_fold[key]
        mean_fold = sum(fold_values) / len(fold_values)
        fold_sd = None
        if len(fold_values) >= 2:
            center = mean_fold
            fold_sd = (
                sum((value - center) ** 2 for value in fold_values)
                / (len(fold_values) - 1)
            ) ** 0.5

        rows.append(
            {
                "sample_id": record.sample_id,
                "sample_group": record.sample_group,
                "bio_replicate": record.bio_replicate,
                "target_gene": record.target_gene,
                "calibrator_group": record.calibrator_group,
                "technical_replicate_index": None,
                "audit_granularity": "summarized_techrep_level",
                "audit_note": (
                    "No reliable target/reference per-well pairing is reconstructed "
                    "from current canonical records; exported at summarized technical-"
                    "replicate level."
                ),
                "target_ct": record.target_ct_mean,
                "reference_ct_component_or_paired": None,
                "reference_baseline_ct_for_sample": record.reference_baseline_ct,
                "delta_ct_value": record.delta_ct,
                "mean_delta_ct_for_sample_target": record.delta_ct,
                "delta_delta_ct_relative_to_sample_mean": record.delta_delta_ct,
                "fold_change_value": record.fold_change,
                "fold_change_mean_within_exported_audit_rows": mean_fold,
                "fold_change_sd_within_exported_audit_rows": fold_sd,
                "audit_stat_basis": "summarized_relative_expression_rows",
                "n_tech_reps_target": record.n_tech_reps_target,
                "n_tech_reps_reference": record.n_tech_reps_reference,
                "normalization_mode": record.normalization_mode.value,
                "reference_profile_id": record.reference_profile_id,
                "source_scope": record.source_scope,
            }
        )

    df = pd.DataFrame(rows)
    return _sorted_df(
        df,
        [
            "calibrator_group",
            "target_gene",
            "sample_group",
            "sample_id",
            "bio_replicate",
            "technical_replicate_index",
        ],
    )


def _prism_grouped_sheet_frames(
    records: list[RelativeExpressionRecord],
) -> dict[str, pd.DataFrame]:
    if not records:
        return {}

    by_calibrator: dict[str, list[RelativeExpressionRecord]] = {}
    for record in records:
        by_calibrator.setdefault(record.calibrator_group, []).append(record)

    sheet_map = _build_prism_sheet_map(sorted(by_calibrator))
    sheet_frames: dict[str, pd.DataFrame] = {}
    for calibrator in sorted(by_calibrator):
        sheet_frames[sheet_map[calibrator]] = _build_single_calibrator_prism_table(
            by_calibrator[calibrator],
        )
    return sheet_frames


def _build_single_calibrator_prism_table(
    records: list[RelativeExpressionRecord],
) -> pd.DataFrame:
    calibrator_group = records[0].calibrator_group
    target_genes = sorted({row.target_gene for row in records})
    sample_groups = sorted(
        {row.sample_group for row in records if row.sample_group is not None}
    )
    if calibrator_group in sample_groups:
        sample_groups = [calibrator_group, *[g for g in sample_groups if g != calibrator_group]]

    by_target_group: dict[tuple[str, str], list[RelativeExpressionRecord]] = {}
    for record in records:
        if record.sample_group is None:
            continue
        key = (record.target_gene, record.sample_group)
        by_target_group.setdefault(key, []).append(record)

    for _key, group_rows in by_target_group.items():
        group_rows.sort(
            key=lambda row: (
                row.bio_replicate is None,
                str(row.bio_replicate),
                row.sample_id,
            )
        )

    max_slots_by_group = {
        group: max(
            (len(by_target_group.get((target_gene, group), [])) for target_gene in target_genes),
            default=0,
        )
        for group in sample_groups
    }

    columns = ["target_gene"]
    for group in sample_groups:
        slots = max_slots_by_group[group]
        for slot in range(1, slots + 1):
            columns.append(f"{group}__rep{slot}")

    rows: list[dict[str, Any]] = []
    for target_gene in target_genes:
        row: dict[str, Any] = {"target_gene": target_gene}
        for group in sample_groups:
            group_rows = by_target_group.get((target_gene, group), [])
            for slot in range(1, max_slots_by_group[group] + 1):
                column_name = f"{group}__rep{slot}"
                row[column_name] = (
                    group_rows[slot - 1].fold_change if slot <= len(group_rows) else None
                )
        rows.append(row)
    return pd.DataFrame(rows, columns=columns)


def _build_prism_sheet_map(calibrator_groups: list[str]) -> dict[str, str]:
    used: set[str] = set()
    mapping: dict[str, str] = {}
    for calibrator in calibrator_groups:
        base = f"prism_{_sanitize_sheet_token(calibrator)}"
        sheet_name = base[:31] or "prism"
        suffix = 1
        while sheet_name in used:
            suffix_text = f"_{suffix}"
            max_base = 31 - len(suffix_text)
            sheet_name = f"{base[:max_base]}{suffix_text}"
            suffix += 1
        mapping[calibrator] = sheet_name
        used.add(sheet_name)
    return mapping


def _sanitize_sheet_token(value: str) -> str:
    cleaned = "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in value.strip())
    compact = "_".join(part for part in cleaned.split("_") if part)
    return compact or "calibrator"


def _prism_ready_notes_df(
    result: AnalysisRunResult,
    prism_sheet_map: dict[str, str],
) -> pd.DataFrame:
    rows = []
    blocked_map: dict[str, set[str]] = {}
    for row in result.blocked_comparison_audit_rows:
        blocked_map.setdefault(row.calibrator_group, set()).add(row.comparison)

    calibrators = sorted(set(prism_sheet_map) | set(blocked_map))
    for calibrator in calibrators:
        blocked_list = sorted(blocked_map.get(calibrator, set()))
        has_blocked = len(blocked_list) > 0
        rows.append(
            {
                "calibrator_group": calibrator,
                "prism_sheet_name": prism_sheet_map.get(calibrator),
                "has_blocked_comparisons": has_blocked,
                "blocked_comparison_list": "; ".join(blocked_list) if blocked_list else None,
                "note": (
                    "Prism-ready sheets are formatted for GraphPad Prism grouped-table import. "
                    "Presence in a Prism-ready sheet does not imply that all comparisons are "
                    "statistically eligible for significance annotation. "
                    "See stats_results and audit_log for statistical eligibility and "
                    "blocking details."
                ),
            }
        )
    return pd.DataFrame(rows)


def _audit_log_df(result: AnalysisRunResult) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for target in result.blocked_target_audit_rows:
        rows.append(
            {
                "audit_scope": "target",
                "blocked_stage": target.blocked_stage,
                "severity": "error",
                "target_gene": target.target_gene,
                "calibrator_group": target.calibrator_group,
                "comparison": None,
                "control_group": None,
                "treatment_group": None,
                "sample_id": None,
                "sample_group": None,
                "reason_type": "target_blocked",
                "reason_text": target.blocking_reasons,
                "source_scope": None,
                "actionability_note": (
                    "Inspect blocked_target_audit and upstream reference/calibrator context."
                ),
            }
        )
    for comparison in result.blocked_comparison_audit_rows:
        rows.append(
            {
                "audit_scope": "comparison",
                "blocked_stage": comparison.blocked_stage,
                "severity": "warning",
                "target_gene": comparison.target_gene,
                "calibrator_group": comparison.calibrator_group,
                "comparison": comparison.comparison,
                "control_group": comparison.control_group,
                "treatment_group": comparison.treatment_group,
                "sample_id": None,
                "sample_group": None,
                "reason_type": "comparison_blocked",
                "reason_text": comparison.blocking_reasons,
                "source_scope": None,
                "actionability_note": (
                    "Comparison is not eligible for p-value/significance annotation."
                ),
            }
        )
    for issue in result.issues:
        rows.append(
            {
                "audit_scope": "issue",
                "blocked_stage": issue.stage,
                "severity": issue.severity.value,
                "target_gene": issue.target_gene,
                "calibrator_group": issue.calibrator_group,
                "comparison": None,
                "control_group": None,
                "treatment_group": None,
                "sample_id": issue.sample_id,
                "sample_group": issue.sample_group,
                "reason_type": issue.field,
                "reason_text": issue.message,
                "source_scope": issue.source,
                "actionability_note": None,
            }
        )
    df = pd.DataFrame(rows)
    return _sorted_df(
        df,
        ["audit_scope", "calibrator_group", "target_gene", "severity", "sample_id"],
    )


def _dataclass_list_df(items: list[Any]) -> pd.DataFrame:
    if not items:
        return pd.DataFrame()
    rows = []
    for item in items:
        row = asdict(item)
        for key, value in list(row.items()):
            row[key] = value.value if hasattr(value, "value") else value
        rows.append(row)
    return pd.DataFrame(rows)


def _sorted_df(df: pd.DataFrame, sort_keys: list[str]) -> pd.DataFrame:
    if df.empty:
        return df
    available = [key for key in sort_keys if key in df.columns]
    if available:
        return df.sort_values(available, kind="stable").reset_index(drop=True)
    return df.reset_index(drop=True)


def _metadata_text(metadata: dict[str, Any], field: str) -> str | None:
    value = metadata.get(field)
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _write_sheet(
    writer: pd.ExcelWriter,
    *,
    sheet_name: str,
    frame: pd.DataFrame,
    start_row: int,
    warning_text: str | None,
) -> None:
    frame.to_excel(writer, sheet_name=sheet_name, index=False, startrow=start_row)
    if warning_text is None:
        return
    workbook = writer.book
    worksheet = writer.sheets[sheet_name]
    warning_format = workbook.add_format(
        {
            "bold": True,
            "bg_color": "#FFE699",
            "font_color": "#9C0006",
            "text_wrap": True,
            "valign": "top",
        }
    )
    last_col = max(len(frame.columns) - 1, 0)
    worksheet.merge_range(0, 0, 0, last_col, warning_text, warning_format)


def _apply_xlsxwriter_layout(
    writer: pd.ExcelWriter,
    sheet_frames: list[tuple[str, pd.DataFrame, int, str | None]],
) -> None:
    workbook = writer.book
    float_format = workbook.add_format({"num_format": "0.0000"})
    int_format = workbook.add_format({"num_format": "0"})

    for sheet_name, frame, start_row, warning_text in sheet_frames:
        worksheet = writer.sheets[sheet_name]
        if frame.empty:
            worksheet.freeze_panes(1, 0)
            continue

        header_row = start_row
        first_data_row = header_row + 1
        if warning_text is not None:
            worksheet.freeze_panes(first_data_row, 1)
        else:
            worksheet.freeze_panes(first_data_row, 0)

        last_row = header_row + len(frame)
        last_col = len(frame.columns) - 1
        if last_col >= 0:
            worksheet.autofilter(header_row, 0, last_row, last_col)

        for col_idx, column in enumerate(frame.columns):
            column_name = str(column)
            width = _column_width(column_name)
            fmt = _column_format(frame[column], column_name, int_format, float_format)
            if fmt is None:
                worksheet.set_column(col_idx, col_idx, width)
            else:
                worksheet.set_column(col_idx, col_idx, width, fmt)


def _column_width(column_name: str) -> int:
    lower_name = column_name.lower()
    if "note" in lower_name or "reason" in lower_name or "message" in lower_name:
        return 52
    if "comparison" in lower_name:
        return 28
    if "target" in lower_name or "group" in lower_name:
        return 22
    return 18


def _column_format(
    series: pd.Series,
    column_name: str,
    int_format: Any,
    float_format: Any,
) -> Any | None:
    lower_name = column_name.lower()
    if not pd.api.types.is_numeric_dtype(series):
        return None

    int_like_terms = ("n_", "_count", "_slot", "row_index", "replicate_index")
    if any(term in lower_name for term in int_like_terms):
        return int_format

    float_like_terms = (
        "ct",
        "delta",
        "fold",
        "p_value",
        "statistic",
        "sd",
        "se",
        "mean",
        "expression",
    )
    if any(term in lower_name for term in float_like_terms):
        return float_format

    if pd.api.types.is_integer_dtype(series):
        return int_format
    if pd.api.types.is_float_dtype(series):
        return float_format
    return None
