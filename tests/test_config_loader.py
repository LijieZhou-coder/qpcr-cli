from __future__ import annotations

from pathlib import Path

import pytest
from pydantic import ValidationError

from qpcr_cli.config.loader import ConfigLoadError, load_config
from qpcr_cli.config.models import QpcrConfig


def test_valid_yaml_loads(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")

    assert config.version == 1
    assert config.instrument.parser == "generic_csv"
    assert config.columns.ct_column == ("Ct", "ct")


def test_missing_ct_cq_cp_fails(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="exactly one Ct-like source"):
        load_config(fixtures_dir / "configs" / "invalid_missing_ct.yaml")


def test_ct_cq_ambiguity_fails(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="configured: ct, cq"):
        load_config(fixtures_dir / "configs" / "invalid_ct_ambiguous.yaml")


def test_invalid_source_value_fails(fixtures_dir: Path) -> None:
    data = {
        "version": 1,
        "instrument": {"id": "generic_csv", "parser": "generic_csv"},
        "input": {"delimiter": ",", "encoding": "utf-8", "header_row": 0},
        "columns": {"sample_name": "Sample Name", "gene_name": "Gene Name", "ct": "Ct"},
        "naming": {
            "sample_from": {"source": "made_up"},
            "gene_from": {"source": "gene_name"},
        },
        "semantics": {
            "reference_genes": ["EF1A"],
            "control_groups": [],
            "invalid_ct_values": [0, "Undetermined"],
        },
    }

    with pytest.raises(ValidationError, match="made_up"):
        QpcrConfig.model_validate(data)


def test_constant_source_requires_value(fixtures_dir: Path) -> None:
    base = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = base.model_dump(mode="json")
    data["naming"]["sample_from"] = {"source": "constant"}

    with pytest.raises(ValidationError, match="constant naming sources require a value"):
        QpcrConfig.model_validate(data)


def test_name_source_requires_name_column(fixtures_dir: Path) -> None:
    base = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = base.model_dump(mode="json")
    data["columns"]["name"] = None
    data["naming"]["sample_from"] = {"source": "name"}

    with pytest.raises(ValidationError, match="source 'name' requires columns.name"):
        QpcrConfig.model_validate(data)


def test_invalid_regex_fails_during_config_load(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="naming.sample_pattern contains invalid regex"):
        load_config(fixtures_dir / "configs" / "invalid_regex.yaml")


def test_sample_group_pattern_validates(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")

    assert config.naming.sample_group_pattern == "^(?P<sample_group>[A-Za-z]+)_B\\d+$"
