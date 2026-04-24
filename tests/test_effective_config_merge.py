from __future__ import annotations

from pathlib import Path

from qpcr_cli.config.project_loader import load_project_config
from qpcr_cli.services.config_merge import build_effective_config


def test_file_inherits_defaults_when_no_override(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    effective = build_effective_config(config, config.files[0])

    assert effective.instrument.parser == "generic_csv"
    assert effective.input.delimiter == ","
    assert effective.columns.ct_column == ("Ct", "ct")


def test_file_override_updates_columns_naming_and_input(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    effective = build_effective_config(config, config.files[1])

    assert effective.instrument.parser == "delimited_text"
    assert effective.input.delimiter == "\t"
    assert effective.columns.ct_column == ("Cq", "cq")
    assert effective.columns.name == "Name"
    assert effective.naming.gene_pattern is not None


def test_unoverridden_fields_remain_from_defaults(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    effective = build_effective_config(config, config.files[1])

    assert effective.semantics.reference_genes == ["EF1A", "ACTIN", "18S"]
    assert effective.parse.keep_raw_columns is True


def test_override_does_not_pollute_other_files(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    first = build_effective_config(config, config.files[0])
    second = build_effective_config(config, config.files[1])

    assert first.columns.ct_column == ("Ct", "ct")
    assert first.columns.name is None
    assert second.columns.ct_column == ("Cq", "cq")
    assert second.columns.name == "Name"
