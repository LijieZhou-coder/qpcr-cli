"""Load and validate project-level qPCR configuration files."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from qpcr_cli.config.loader import ConfigLoadError
from qpcr_cli.config.project_models import QpcrProjectConfig
from qpcr_cli.services.config_merge import build_effective_config


def load_project_config(path: str | Path) -> QpcrProjectConfig:
    """Load a project YAML file and validate all effective file configs."""
    config_path = Path(path)
    try:
        raw_text = config_path.read_text(encoding="utf-8")
    except OSError as exc:
        msg = f"Could not read project config file '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    try:
        data: Any = yaml.safe_load(raw_text)
    except yaml.YAMLError as exc:
        msg = f"Could not parse YAML project config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    if not isinstance(data, dict):
        msg = f"Project config '{config_path}' must contain a YAML mapping at the top level"
        raise ConfigLoadError(msg)

    try:
        project_config = QpcrProjectConfig.model_validate(data)
    except ValidationError as exc:
        msg = f"Invalid qPCR project config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    project_config.config_path = config_path
    for file_entry in project_config.files:
        try:
            build_effective_config(project_config, file_entry)
        except ValueError as exc:
            msg = (
                f"Invalid effective config for project file '{file_entry.id}' "
                f"in '{config_path}': {exc}"
            )
            raise ConfigLoadError(msg) from exc
    return project_config
