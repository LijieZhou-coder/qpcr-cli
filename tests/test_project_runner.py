from __future__ import annotations

from pathlib import Path

from qpcr_cli.models.raw import IssueSeverity
from qpcr_cli.services.project_runner import run_project


def test_project_runner_processes_two_files(fixtures_dir: Path) -> None:
    result = run_project(fixtures_dir / "configs" / "project_valid.yaml")

    assert [file_result.file_id for file_result in result.files] == ["plate_csv", "plate_tab"]
    assert len(result.files[0].records) == 4
    assert len(result.files[1].records) == 2
    assert len(result.combined_records) == 6


def test_project_runner_combines_issues(fixtures_dir: Path) -> None:
    result = run_project(fixtures_dir / "configs" / "project_valid.yaml")

    assert any(issue.severity == IssueSeverity.WARNING for issue in result.combined_issues)
    assert all(issue.source in {"plate_csv", "plate_tab"} for issue in result.combined_issues)


def test_project_runner_collects_file_errors_without_crashing(fixtures_dir: Path) -> None:
    result = run_project(fixtures_dir / "configs" / "project_missing_required_column.yaml")
    bad_file = result.files[1]

    assert len(result.files) == 2
    assert len(result.files[0].records) == 4
    assert bad_file.records == []
    assert any(issue.severity == IssueSeverity.ERROR for issue in bad_file.issues)
