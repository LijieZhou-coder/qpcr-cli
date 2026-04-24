from __future__ import annotations

from pathlib import Path

from qpcr_cli.config.loader import load_config
from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.models.raw import IssueSeverity, RawRecord, ValidationIssue
from qpcr_cli.services.normalize import normalize_record_with_issues


def test_missing_sample_raw_produces_warning(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    raw = RawRecord(
        source_file=Path("missing.csv"),
        source_format="generic_csv",
        row_index=0,
        values={"Gene Name": "EF1A", "Ct": "18.4"},
    )

    result = normalize_record_with_issues(raw, config)

    assert result.record.sample_raw is None
    assert _has_issue(result.issues, IssueSeverity.WARNING, "sample_raw")


def test_missing_gene_raw_produces_warning(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    raw = RawRecord(
        source_file=Path("missing.csv"),
        source_format="generic_csv",
        row_index=1,
        values={"Sample Name": "Control_B1", "Ct": "18.4"},
    )

    result = normalize_record_with_issues(raw, config)

    assert result.record.gene_raw is None
    assert _has_issue(result.issues, IssueSeverity.WARNING, "gene_raw")


def test_regex_fallback_produces_info(fixtures_dir: Path) -> None:
    base = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = base.model_dump(mode="json")
    data["naming"]["sample_pattern"] = "^Sample-(?P<sample_id>.*)$"
    config = QpcrConfig.model_validate(data)
    raw = RawRecord(
        source_file=Path("fallback.csv"),
        source_format="generic_csv",
        row_index=2,
        values={"Sample Name": "Control_B1", "Gene Name": "EF1A", "Ct": "18.4"},
    )

    result = normalize_record_with_issues(raw, config)

    assert result.record.sample_id == "Control_B1"
    assert _has_issue(result.issues, IssueSeverity.INFO, "sample_id")


def test_invalid_ct_produces_issue_and_record_is_kept(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    raw = RawRecord(
        source_file=Path("invalid.csv"),
        source_format="generic_csv",
        row_index=3,
        values={"Sample Name": "Control_B1", "Gene Name": "IL6", "Ct": "NA"},
    )

    result = normalize_record_with_issues(raw, config)

    assert result.record.is_valid is False
    assert result.record.ct_value is None
    assert _has_issue(result.issues, IssueSeverity.WARNING, "ct_value")


def test_sample_group_pattern_miss_produces_warning(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")
    raw = RawRecord(
        source_file=Path("group.csv"),
        source_format="generic_csv",
        row_index=4,
        values={"Sample Name": "NoGroupFormat", "Gene Name": "IL6", "Ct": "25.0"},
    )

    result = normalize_record_with_issues(raw, config)

    assert result.record.sample_group is None
    assert _has_issue(result.issues, IssueSeverity.WARNING, "sample_group")


def _has_issue(issues: list[ValidationIssue], severity: IssueSeverity, field: str) -> bool:
    return any(issue.severity == severity and issue.field == field for issue in issues)
