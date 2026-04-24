from __future__ import annotations

from pathlib import Path

import pytest

from qpcr_cli.config.loader import ConfigLoadError
from qpcr_cli.config.project_loader import load_project_config
from qpcr_cli.services.config_merge import build_effective_config, resolve_project_file_path


def test_valid_project_config_loads(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    assert config.project.id == "demo-project"
    assert len(config.files) == 2


def test_file_override_keeps_exactly_one_ct_source(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    effective = build_effective_config(config, config.files[1])

    assert effective.columns.ct_column == ("Cq", "cq")


def test_ambiguous_ct_after_override_fails_project_load(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="exactly one Ct-like source"):
        load_project_config(fixtures_dir / "configs" / "project_invalid_ct_ambiguous.yaml")


def test_relative_path_resolves_against_project_config(fixtures_dir: Path) -> None:
    config = load_project_config(fixtures_dir / "configs" / "project_valid.yaml")

    resolved = resolve_project_file_path(config, config.files[0])

    assert resolved.parent.name == "raw"
    assert resolved.name == "generic_qpcr.csv"


def test_unknown_override_field_fails(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="made_up"):
        load_project_config(fixtures_dir / "configs" / "project_unknown_override.yaml")
