from __future__ import annotations

from pathlib import Path

from qpcr_cli.config.loader import load_config
from qpcr_cli.models.canonical import TargetType
from qpcr_cli.models.raw import RawRecord
from qpcr_cli.services.normalize import normalize_record


def test_can_normalize_raw_record(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    raw = RawRecord(
        source_file=Path("example.csv"),
        source_format="generic_csv",
        row_index=0,
        values={"Well": "A01", "Sample Name": "Control_B1", "Gene Name": "EF1A", "Ct": "18.4"},
    )

    record = normalize_record(raw, config)

    assert record.sample_id == "Control_B1"
    assert record.gene_id == "EF1A"
    assert record.ct_value == 18.4
    assert record.target_type == TargetType.REFERENCE
    assert record.metadata["Well"] == "A01"


def test_invalid_ct_values_mark_record_invalid(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    raw = RawRecord(
        source_file=Path("example.csv"),
        source_format="generic_csv",
        row_index=1,
        values={
            "Well": "A02",
            "Sample Name": "Control_B1",
            "Gene Name": "IL6",
            "Ct": "Undetermined",
        },
    )

    record = normalize_record(raw, config)

    assert record.ct_value is None
    assert record.is_valid is False
    assert record.exclude_reason == "Invalid Ct value: 'Undetermined'"
