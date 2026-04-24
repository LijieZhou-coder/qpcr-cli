"""Load and validate YAML qPCR configuration files."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from qpcr_cli.config.models import QpcrConfig


class ConfigLoadError(ValueError):
    """Raised when a configuration file cannot be loaded or validated."""


def load_config(path: str | Path) -> QpcrConfig:
    """Load a YAML configuration file into a validated config model."""
    config_path = Path(path)
    try:
        raw_text = config_path.read_text(encoding="utf-8")
    except OSError as exc:
        msg = f"Could not read config file '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    try:
        data: Any = yaml.safe_load(raw_text)
    except yaml.YAMLError as exc:
        msg = f"Could not parse YAML config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    if not isinstance(data, dict):
        msg = f"Config '{config_path}' must contain a YAML mapping at the top level"
        raise ConfigLoadError(msg)

    try:
        return QpcrConfig.model_validate(data)
    except ValidationError as exc:
        msg = f"Invalid qPCR config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc
