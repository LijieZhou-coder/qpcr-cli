"""Project-level multi-file parse and normalize runner."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.config.project_loader import load_project_config
from qpcr_cli.config.project_models import QpcrProjectConfig
from qpcr_cli.models.canonical import CanonicalRecord
from qpcr_cli.models.raw import IssueSeverity, ValidationIssue
from qpcr_cli.parsers.registry import get_parser, register_builtin_parsers
from qpcr_cli.services.config_merge import (
    build_effective_config,
    resolve_project_file_path,
)
from qpcr_cli.services.normalize import normalize_records_with_issues


@dataclass(frozen=True)
class ProjectFileResult:
    """Result for one project input file."""

    file_id: str
    source_path: Path
    effective_config: QpcrConfig
    records: list[CanonicalRecord]
    issues: list[ValidationIssue]


@dataclass(frozen=True)
class ProjectRunResult:
    """Aggregated project run output."""

    project_config: QpcrProjectConfig
    files: list[ProjectFileResult]

    @property
    def combined_records(self) -> list[CanonicalRecord]:
        return [record for file_result in self.files for record in file_result.records]

    @property
    def combined_issues(self) -> list[ValidationIssue]:
        return [issue for file_result in self.files for issue in file_result.issues]


def run_project(project_config_path: str | Path) -> ProjectRunResult:
    """Run parse plus normalize for every file in a project config."""
    project_config = load_project_config(project_config_path)
    register_builtin_parsers()
    file_results: list[ProjectFileResult] = []

    for file_entry in project_config.files:
        effective_config = build_effective_config(project_config, file_entry)
        source_path = resolve_project_file_path(project_config, file_entry)
        parser = get_parser(effective_config.instrument.parser)
        parse_result = parser.parse(source_path, effective_config)
        parser_issues = [_with_source(issue, file_entry.id) for issue in parse_result.issues]
        if any(issue.severity == IssueSeverity.ERROR for issue in parser_issues):
            file_results.append(
                ProjectFileResult(
                    file_id=file_entry.id,
                    source_path=source_path,
                    effective_config=effective_config,
                    records=[],
                    issues=parser_issues,
                )
            )
            continue

        normalization = normalize_records_with_issues(parse_result.records, effective_config)
        normalize_issues = [_with_source(issue, file_entry.id) for issue in normalization.issues]
        file_results.append(
            ProjectFileResult(
                file_id=file_entry.id,
                source_path=source_path,
                effective_config=effective_config,
                records=normalization.records,
                issues=[*parser_issues, *normalize_issues],
            )
        )

    return ProjectRunResult(project_config=project_config, files=file_results)


def _with_source(issue: ValidationIssue, source: str) -> ValidationIssue:
    return issue.model_copy(update={"source": source})
