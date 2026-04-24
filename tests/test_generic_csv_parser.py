from __future__ import annotations

from pathlib import Path

from qpcr_cli.config.loader import load_config
from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.models.canonical import TargetType
from qpcr_cli.models.raw import IssueSeverity
from qpcr_cli.parsers.registry import get_parser, register_builtin_parsers
from qpcr_cli.services.normalize import normalize_records


def test_generic_csv_parser_reads_expected_rows(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")
    register_builtin_parsers()
    parser = get_parser("generic_csv")

    result = parser.parse(fixtures_dir / "raw" / "generic_qpcr.csv", config)
    records = normalize_records(result.records, config)

    assert result.issues == []
    assert len(records) == 4
    assert records[0].sample_id == "Control_B1"
    assert records[0].sample_group == "Control"
    assert records[0].gene_id == "EF1A"
    assert records[0].ct_value == 18.4
    assert records[3].is_valid is False


def test_name_only_csv_keeps_sample_raw_and_allows_missing_gene(fixtures_dir: Path) -> None:
    base = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = base.model_dump(mode="json")
    data["columns"]["sample_name"] = None
    data["columns"]["gene_name"] = None
    data["columns"]["name"] = "Name"
    data["columns"]["well"] = None
    data["naming"]["sample_from"] = {"source": "name"}
    data["naming"]["gene_from"] = {"source": "none"}
    config = QpcrConfig.model_validate(data)

    register_builtin_parsers()
    parser = get_parser("generic_csv")
    result = parser.parse(fixtures_dir / "raw" / "generic_qpcr_name_only.csv", config)
    records = normalize_records(result.records, config)

    assert len(records) == 2
    assert records[0].sample_raw == "Control_B1_IL6_R1"
    assert records[0].sample_id == "Control_B1_IL6_R1"
    assert records[0].gene_id is None
    assert records[0].ct_value == 24.1


def test_generic_csv_missing_required_column_returns_error_issue(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")
    data = config.model_dump(mode="json")
    data["columns"]["gene_name"] = "Missing Gene"
    missing_column_config = QpcrConfig.model_validate(data)
    register_builtin_parsers()
    parser = get_parser("generic_csv")

    result = parser.parse(fixtures_dir / "raw" / "generic_qpcr.csv", missing_column_config)

    assert result.records == []
    assert len(result.issues) == 1
    assert result.issues[0].severity == IssueSeverity.ERROR
    assert "Missing Gene" in result.issues[0].message


def test_parser_and_normalize_boundary(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")
    register_builtin_parsers()
    parser = get_parser("generic_csv")

    result = parser.parse(fixtures_dir / "raw" / "generic_qpcr.csv", config)

    assert result.records[0].values["Gene Name"] == "EF1A"
    records = normalize_records(result.records, config)
    assert records[0].target_type == TargetType.REFERENCE
    assert records[3].is_valid is False
