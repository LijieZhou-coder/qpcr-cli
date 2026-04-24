"""Build effective per-file qPCR configs from project defaults and overrides."""

from __future__ import annotations

from pathlib import Path
from typing import TypeVar

from pydantic import BaseModel, ValidationError

from qpcr_cli.config.models import (
    ColumnsConfig,
    InputConfig,
    InstrumentConfig,
    NamingConfig,
    OutputConfig,
    ParseConfig,
    QpcrConfig,
    SemanticsConfig,
)
from qpcr_cli.config.project_models import (
    ProjectFileConfig,
    QpcrProjectConfig,
)

ModelT = TypeVar("ModelT", bound=BaseModel)
OverrideT = TypeVar("OverrideT", bound=BaseModel)


def build_effective_config(
    project_config: QpcrProjectConfig,
    file_entry: ProjectFileConfig,
) -> QpcrConfig:
    """Merge project defaults with one file's controlled overrides."""
    defaults = project_config.defaults
    overrides = file_entry.overrides

    instrument = _merge_model(defaults.instrument, overrides.instrument, InstrumentConfig)
    if file_entry.parser is not None:
        instrument = instrument.model_copy(update={"parser": file_entry.parser})

    try:
        return QpcrConfig(
            version=1,
            instrument=instrument,
            input=_merge_model(defaults.input, overrides.input, InputConfig),
            columns=_merge_model(defaults.columns, overrides.columns, ColumnsConfig),
            naming=_merge_model(defaults.naming, overrides.naming, NamingConfig),
            semantics=_merge_model(defaults.semantics, overrides.semantics, SemanticsConfig),
            parse=_merge_model(defaults.parse, overrides.parse, ParseConfig),
            output=_merge_model(defaults.output, overrides.output, OutputConfig),
        )
    except ValidationError as exc:
        msg = str(exc)
        raise ValueError(msg) from exc


def resolve_project_file_path(
    project_config: QpcrProjectConfig,
    file_entry: ProjectFileConfig,
) -> Path:
    """Resolve file paths relative to the project config file location."""
    if file_entry.path.is_absolute():
        return file_entry.path
    base_dir = Path.cwd()
    if project_config.config_path is not None:
        base_dir = project_config.config_path.parent
    return base_dir / file_entry.path


def effective_config_dump(config: QpcrConfig) -> dict[str, object]:
    """Return a serializable effective config snapshot."""
    return config.model_dump(mode="json")


def _merge_model(
    base: ModelT,
    override: OverrideT | None,
    model_cls: type[ModelT],
) -> ModelT:
    if override is None:
        return base.model_copy(deep=True)
    update = override.model_dump(exclude_unset=True)
    merged = base.model_dump(mode="python")
    merged.update(update)
    return model_cls.model_validate(merged)
