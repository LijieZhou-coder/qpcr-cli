"""Typer command-line interface."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from enum import Enum
from pathlib import Path
from typing import Annotated, Any

import pandas as pd
import typer
import yaml

from qpcr_cli.analysis.models import AnalysisIssue
from qpcr_cli.analysis.pipeline import run_analysis
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.config.loader import ConfigLoadError, load_config
from qpcr_cli.models.canonical import CanonicalRecord
from qpcr_cli.models.raw import IssueSeverity, ValidationIssue
from qpcr_cli.parsers.registry import ParserRegistryError, get_parser, register_builtin_parsers
from qpcr_cli.reporting.excel_export import write_analysis_workbook
from qpcr_cli.reporting.plotting import write_expression_plots
from qpcr_cli.services.config_merge import effective_config_dump
from qpcr_cli.services.normalize import normalize_records_with_issues
from qpcr_cli.services.project_runner import ProjectRunResult, run_project

app = typer.Typer(help="Configuration-driven qPCR parsing and normalization CLI.")


@dataclass(frozen=True)
class PipelinePreview:
    """Records and issues produced by parse plus normalize."""

    records: list[CanonicalRecord]
    issues: list[ValidationIssue]


@app.command("validate-config")
def validate_config(
    config_path: Annotated[Path, typer.Argument(help="Path to YAML configuration file.")],
) -> None:
    """Validate a qPCR YAML configuration file."""
    try:
        config = load_config(config_path)
    except ConfigLoadError as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from exc
    typer.secho(
        f"Config is valid: parser={config.instrument.parser}, version={config.version}",
        fg=typer.colors.GREEN,
    )


@app.command()
def inspect(
    input_path: Annotated[Path, typer.Argument(help="Raw qPCR export path.")],
    config_path: Annotated[Path, typer.Argument(help="Path to YAML configuration file.")],
    rows: Annotated[int, typer.Option("--rows", "-n", help="Number of rows to preview.")] = 5,
    json_lines: Annotated[
        bool,
        typer.Option("--json-lines", help="Emit JSON lines preview."),
    ] = False,
) -> None:
    """Preview normalized canonical records."""
    preview_result = _parse_and_normalize(input_path, config_path)
    preview = preview_result.records[:rows]
    if json_lines:
        for record in preview:
            typer.echo(json.dumps(_record_dump(record), ensure_ascii=False))
        _print_issue_summary(preview_result.issues, err=True)
        return

    if not preview:
        typer.echo("No records parsed.")
        _print_issue_summary(preview_result.issues)
        return
    data_frame = pd.DataFrame([_record_dump(record) for record in preview])
    typer.echo(data_frame.to_string(index=False))
    _print_issue_summary(preview_result.issues)


@app.command()
def parse(
    input_path: Annotated[Path, typer.Argument(help="Raw qPCR export path.")],
    config_path: Annotated[Path, typer.Argument(help="Path to YAML configuration file.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="Output canonical CSV path.")],
) -> None:
    """Parse and normalize input data into canonical CSV."""
    parse_result = _parse_and_normalize(input_path, config_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    data_frame = pd.DataFrame([_record_dump(record) for record in parse_result.records])
    data_frame.to_csv(output, index=False)
    typer.secho(
        f"Wrote {len(parse_result.records)} canonical records to {output}",
        fg=typer.colors.GREEN,
    )
    _print_issue_summary(parse_result.issues)


@app.command("inspect-project")
def inspect_project(
    project_config_path: Annotated[Path, typer.Argument(help="Path to project YAML config.")],
) -> None:
    """Inspect a project-level multi-file qPCR run."""
    try:
        result = run_project(project_config_path)
    except (ConfigLoadError, ParserRegistryError) as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from exc

    _print_project_summary(result)
    if _has_error(result.combined_issues):
        raise typer.Exit(code=1)


@app.command("parse-project")
def parse_project(
    project_config_path: Annotated[Path, typer.Argument(help="Path to project YAML config.")],
    output: Annotated[Path, typer.Option("--output", "-o", help="Output directory.")],
) -> None:
    """Parse all project files and write combined canonical outputs."""
    try:
        result = run_project(project_config_path)
    except (ConfigLoadError, ParserRegistryError) as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from exc

    output.mkdir(parents=True, exist_ok=True)
    combined_path = output / "combined_canonical.csv"
    issues_path = output / "issues.jsonl"
    effective_dir = output / "effective_configs"
    effective_dir.mkdir(parents=True, exist_ok=True)

    pd.DataFrame([_record_dump(record) for record in result.combined_records]).to_csv(
        combined_path,
        index=False,
    )
    _write_issues_jsonl(issues_path, result.combined_issues)
    for file_result in result.files:
        config_path = effective_dir / f"{file_result.file_id}.yaml"
        config_path.write_text(
            yaml.safe_dump(
                effective_config_dump(file_result.effective_config),
                sort_keys=False,
                allow_unicode=True,
            ),
            encoding="utf-8",
        )

    typer.secho(f"Wrote combined canonical CSV to {combined_path}", fg=typer.colors.GREEN)
    typer.secho(f"Wrote issue log to {issues_path}", fg=typer.colors.GREEN)
    typer.secho(f"Wrote effective configs to {effective_dir}", fg=typer.colors.GREEN)
    _print_project_summary(result)
    if _has_error(result.combined_issues):
        raise typer.Exit(code=1)


@app.command("analyze-project")
def analyze_project(
    project_config_path: Annotated[Path, typer.Argument(help="Path to project YAML config.")],
    analysis_config_path: Annotated[
        Path,
        typer.Option("--analysis-config", help="Path to analysis YAML config."),
    ],
    output: Annotated[Path, typer.Option("--output", "-o", help="Output directory.")],
) -> None:
    """Run analysis on project canonical records."""
    try:
        project_result = run_project(project_config_path)
        analysis_config = load_analysis_config(analysis_config_path)
    except (ConfigLoadError, ParserRegistryError) as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from exc

    analysis_result = run_analysis(project_result, analysis_config)
    output.mkdir(parents=True, exist_ok=True)
    project_decision_path = output / "project_decision.json"
    target_decisions_path = output / "target_decisions.csv"
    comparison_decisions_path = output / "comparison_decisions.csv"
    blocked_target_audit_path = output / "blocked_target_audit.csv"
    blocked_comparison_audit_path = output / "blocked_comparison_audit.csv"
    blocked_comparison_stats_path = output / "blocked_comparison_stats.csv"
    relative_path = output / "relative_expression.csv"
    bio_path = output / "biological_replicate_expression.csv"
    components_path = output / "reference_components.csv"
    summary_path = output / "group_summary.csv"
    stats_path = output / "stats_results.csv"
    analysis_issues_path = output / "analysis_issues.jsonl"
    metadata_path = output / "analysis_metadata.yaml"
    workbook_path = output / "analysis_workbook.xlsx"
    plots_dir = output / "plots"

    relative_rows = [
        _analysis_row_dump(row) for row in analysis_result.eligible_relative_expression_records
    ]
    component_rows = [_analysis_row_dump(row) for row in analysis_result.reference_components]
    summary_rows = [
        _analysis_row_dump(row) for row in analysis_result.eligible_group_summary_records
    ]
    stats_rows = [_analysis_row_dump(row) for row in analysis_result.eligible_stats_results]
    blocked_stats_rows = [
        _analysis_row_dump(row) for row in analysis_result.blocked_comparison_stats_rows
    ]
    target_decision_rows = [_analysis_row_dump(row) for row in analysis_result.target_decisions]
    comparison_decision_rows = [
        _analysis_row_dump(row) for row in analysis_result.comparison_decisions
    ]
    blocked_target_rows = [
        _analysis_row_dump(row) for row in analysis_result.blocked_target_audit_rows
    ]
    blocked_comparison_rows = [
        _analysis_row_dump(row) for row in analysis_result.blocked_comparison_audit_rows
    ]
    issue_rows = [issue.model_dump(mode="json") for issue in analysis_result.issues]

    project_decision_path.write_text(
        json.dumps(
            {
                "scope": analysis_result.project_decision.scope.value,
                "status": analysis_result.project_decision.status.value,
                "blocking_reasons": analysis_result.project_decision.blocking_reasons,
                "allow_summary_export": analysis_result.project_decision.allow_summary_export,
                "allow_stats_export": analysis_result.project_decision.allow_stats_export,
                "allow_plotting": analysis_result.project_decision.allow_plotting,
                "allow_significance_annotation": (
                    analysis_result.project_decision.allow_significance_annotation
                ),
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    pd.DataFrame(target_decision_rows).to_csv(target_decisions_path, index=False)
    pd.DataFrame(comparison_decision_rows).to_csv(comparison_decisions_path, index=False)
    pd.DataFrame(blocked_target_rows).to_csv(blocked_target_audit_path, index=False)
    pd.DataFrame(blocked_comparison_rows).to_csv(blocked_comparison_audit_path, index=False)
    pd.DataFrame(blocked_stats_rows).to_csv(blocked_comparison_stats_path, index=False)
    _write_jsonl(analysis_issues_path, issue_rows)
    metadata_path.write_text(
        yaml.safe_dump(analysis_result.metadata_dump(), sort_keys=False, allow_unicode=True),
        encoding="utf-8",
    )
    write_analysis_workbook(
        analysis_result=analysis_result,
        project_result=project_result,
        analysis_config=analysis_config,
        output_path=workbook_path,
    )
    plot_result = None
    if analysis_result.project_decision.status.value == "eligible":
        plot_result = write_expression_plots(
            analysis_result=analysis_result,
            output_dir=plots_dir,
        )

    if analysis_result.project_decision.status.value == "eligible":
        pd.DataFrame(relative_rows).to_csv(
            relative_path,
            index=False,
        )
        pd.DataFrame(component_rows).to_csv(
            components_path,
            index=False,
        )
        pd.DataFrame(relative_rows).to_csv(
            bio_path,
            index=False,
        )
        pd.DataFrame(summary_rows).to_csv(
            summary_path,
            index=False,
        )
        pd.DataFrame(stats_rows).to_csv(
            stats_path,
            index=False,
        )

    if analysis_result.project_decision.status.value == "eligible":
        typer.secho(f"Wrote relative expression CSV to {relative_path}", fg=typer.colors.GREEN)
        typer.secho(
            f"Wrote biological replicate expression CSV to {bio_path}",
            fg=typer.colors.GREEN,
        )
        typer.secho(f"Wrote reference components CSV to {components_path}", fg=typer.colors.GREEN)
        typer.secho(f"Wrote group summary CSV to {summary_path}", fg=typer.colors.GREEN)
        typer.secho(f"Wrote stats results CSV to {stats_path}", fg=typer.colors.GREEN)
    else:
        typer.secho(
            "Project-level analysis blocking detected; skipped main result exports.",
            fg=typer.colors.RED,
            err=True,
        )
        for reason in analysis_result.project_decision.blocking_reasons:
            typer.secho(f"Blocking reason: {reason}", fg=typer.colors.RED, err=True)

    blocked_targets = [
        decision
        for decision in analysis_result.target_decisions
        if decision.status.value == "blocked"
    ]
    if blocked_targets:
        typer.secho(
            f"Blocked target contexts: {len(blocked_targets)} (target_gene x calibrator_group)",
            fg=typer.colors.YELLOW,
        )
        for decision in blocked_targets:
            reason_text = "; ".join(decision.blocking_reasons)
            typer.secho(
                f"- {decision.target_gene} | {decision.calibrator_group}: {reason_text}",
                fg=typer.colors.YELLOW,
            )

    typer.secho(f"Wrote project decision to {project_decision_path}", fg=typer.colors.GREEN)
    typer.secho(f"Wrote target decisions to {target_decisions_path}", fg=typer.colors.GREEN)
    typer.secho(
        f"Wrote comparison decisions to {comparison_decisions_path}",
        fg=typer.colors.GREEN,
    )
    typer.secho(
        f"Wrote blocked target audit to {blocked_target_audit_path}",
        fg=typer.colors.GREEN,
    )
    typer.secho(
        f"Wrote blocked comparison audit to {blocked_comparison_audit_path}",
        fg=typer.colors.GREEN,
    )
    typer.secho(
        f"Wrote blocked comparison stats to {blocked_comparison_stats_path}",
        fg=typer.colors.GREEN,
    )
    typer.secho(f"Wrote analysis issues to {analysis_issues_path}", fg=typer.colors.GREEN)
    typer.secho(f"Wrote analysis metadata to {metadata_path}", fg=typer.colors.GREEN)
    typer.secho(f"Wrote analysis workbook to {workbook_path}", fg=typer.colors.GREEN)
    if plot_result is not None:
        typer.secho(
            f"Wrote {len(plot_result.plot_files)} QC preview plot PNG files to {plots_dir}",
            fg=typer.colors.GREEN,
        )
        typer.secho(
            f"Wrote QC preview plot manifest to {plot_result.manifest_path}",
            fg=typer.colors.GREEN,
        )
    typer.secho(
        "Workbook main sheets contain eligible data only.",
        fg=typer.colors.GREEN,
    )
    typer.secho(
        "Unified audit log contains blocked contexts and issues.",
        fg=typer.colors.GREEN,
    )
    typer.secho(
        "Prism-ready sheets (one per calibrator_group) are included for downstream plotting.",
        fg=typer.colors.GREEN,
    )
    _print_analysis_issue_summary(analysis_result.issues)
    for row in analysis_result.blocked_comparison_stats_rows:
        comparison = f"{row.control_group}_vs_{row.treatment_group or 'none'}"
        reason = row.notes or "blocked_for_stats"
        typer.secho(
            "WARNING: "
            f"target={row.target_gene} calibrator={row.calibrator_group} "
            f"comparison={comparison} blocked for stats: {reason}",
            fg=typer.colors.YELLOW,
            err=True,
        )
    if analysis_result.project_decision.status.value == "blocked":
        typer.secho(
            "Workbook generated in audit-first mode for failure diagnosis.",
            fg=typer.colors.YELLOW,
            err=True,
        )
        raise typer.Exit(code=1)


def _parse_and_normalize(input_path: Path, config_path: Path) -> PipelinePreview:
    try:
        config = load_config(config_path)
        register_builtin_parsers()
        parser = get_parser(config.instrument.parser)
        parse_result = parser.parse(input_path, config)
    except (ConfigLoadError, ParserRegistryError) as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1) from exc

    errors = [issue for issue in parse_result.issues if issue.severity == IssueSeverity.ERROR]
    if errors:
        for issue in errors:
            typer.secho(issue.message, fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1)

    normalization = normalize_records_with_issues(parse_result.records, config)
    return PipelinePreview(
        records=normalization.records,
        issues=[*parse_result.issues, *normalization.issues],
    )


def _print_issue_summary(issues: list[ValidationIssue], *, err: bool = False) -> None:
    info_count = sum(issue.severity == IssueSeverity.INFO for issue in issues)
    warning_count = sum(issue.severity == IssueSeverity.WARNING for issue in issues)
    error_count = sum(issue.severity == IssueSeverity.ERROR for issue in issues)
    summary = (
        f"Issues: {info_count} info, {warning_count} warning, {error_count} error"
    )
    color = typer.colors.YELLOW if warning_count else typer.colors.GREEN
    typer.secho(summary, fg=color, err=err)
    for issue in issues:
        if issue.severity == IssueSeverity.WARNING:
            typer.secho(f"Warning: {issue.message}", fg=typer.colors.YELLOW, err=err)


def _record_dump(record: CanonicalRecord) -> dict[str, Any]:
    return record.model_dump(mode="json")


def _print_project_summary(result: ProjectRunResult) -> None:
    typer.echo(f"Project: {result.project_config.project.id}")
    for file_result in result.files:
        typer.echo(
            f"- {file_result.file_id}: {len(file_result.records)} records, "
            f"{_issue_summary_text(file_result.issues)}"
        )
    typer.echo(f"Combined records: {len(result.combined_records)}")
    _print_issue_summary(result.combined_issues)


def _issue_summary_text(issues: list[ValidationIssue]) -> str:
    info_count = sum(issue.severity == IssueSeverity.INFO for issue in issues)
    warning_count = sum(issue.severity == IssueSeverity.WARNING for issue in issues)
    error_count = sum(issue.severity == IssueSeverity.ERROR for issue in issues)
    return f"{info_count} info, {warning_count} warning, {error_count} error"


def _has_error(issues: list[ValidationIssue]) -> bool:
    return any(issue.severity == IssueSeverity.ERROR for issue in issues)


def _write_issues_jsonl(path: Path, issues: list[ValidationIssue]) -> None:
    with path.open("w", encoding="utf-8") as output_file:
        for issue in issues:
            output_file.write(json.dumps(issue.model_dump(mode="json"), ensure_ascii=False))
            output_file.write("\n")


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as output_file:
        for row in rows:
            output_file.write(json.dumps(row, ensure_ascii=False))
            output_file.write("\n")


def _print_analysis_issue_summary(issues: list[AnalysisIssue]) -> None:
    info_count = sum(issue.severity == IssueSeverity.INFO for issue in issues)
    warning_count = sum(issue.severity == IssueSeverity.WARNING for issue in issues)
    error_count = sum(issue.severity == IssueSeverity.ERROR for issue in issues)
    if error_count:
        color = typer.colors.RED
    elif warning_count:
        color = typer.colors.YELLOW
    else:
        color = typer.colors.GREEN
    typer.secho(
        f"Analysis issues: {info_count} info, {warning_count} warning, {error_count} error",
        fg=color,
    )


def _analysis_row_dump(row: Any) -> dict[str, Any]:
    dumped = asdict(row)
    return {
        key: value.value if isinstance(value, Enum) else value
        for key, value in dumped.items()
    }


if __name__ == "__main__":
    app()
