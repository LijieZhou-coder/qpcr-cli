"""Load and validate analysis YAML configuration."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from pydantic import ValidationError

from qpcr_cli.config.analysis_models import AnalysisConfig
from qpcr_cli.config.loader import ConfigLoadError


def load_analysis_config(path: str | Path) -> AnalysisConfig:
    """Load an analysis config from YAML."""
    config_path = Path(path)
    try:
        raw_text = config_path.read_text(encoding="utf-8")
    except OSError as exc:
        msg = f"Could not read analysis config file '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    try:
        data: Any = yaml.safe_load(raw_text)
    except yaml.YAMLError as exc:
        msg = f"Could not parse YAML analysis config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc

    if not isinstance(data, dict):
        msg = f"Analysis config '{config_path}' must contain a YAML mapping at the top level"
        raise ConfigLoadError(msg)

    try:
        config = AnalysisConfig.model_validate(data)
    except ValidationError as exc:
        msg = f"Invalid analysis config '{config_path}': {exc}"
        raise ConfigLoadError(msg) from exc
    config.analysis_config_source = config_path
    return config
