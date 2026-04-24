from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from qpcr_cli.config.loader import load_config
from qpcr_cli.parsers.registry import get_parser, register_builtin_parsers
from qpcr_cli.services.normalize import normalize_records


def test_generic_csv_canonical_key_fields_match_golden(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")
    register_builtin_parsers()
    parser = get_parser("generic_csv")

    result = parser.parse(fixtures_dir / "raw" / "generic_qpcr.csv", config)
    records = normalize_records(result.records, config)

    actual = [_key_fields(record.model_dump(mode="json")) for record in records]
    expected_path = fixtures_dir / "expected" / "canonical_generic_qpcr_key_fields.jsonl"
    expected = [
        json.loads(line)
        for line in expected_path.read_text(encoding="utf-8").splitlines()
        if line
    ]

    assert actual == expected


def _key_fields(record: dict[str, Any]) -> dict[str, Any]:
    keys = [
        "row_index",
        "sample_id",
        "sample_group",
        "gene_id",
        "target_type",
        "ct_value",
        "is_valid",
        "exclude_reason",
        "bio_replicate",
    ]
    return {key: record[key] for key in keys}
