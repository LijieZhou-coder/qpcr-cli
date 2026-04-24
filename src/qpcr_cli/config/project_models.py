"""Project-level qPCR configuration models."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from qpcr_cli.config.models import (
    ColumnsConfig,
    InputConfig,
    InstrumentConfig,
    NamingConfig,
    NamingFieldConfig,
    OutputConfig,
    ParseConfig,
    QpcrConfig,
    SemanticsConfig,
)


class ProjectMetadata(BaseModel):
    """Project identity shown in CLI summaries."""

    model_config = ConfigDict(extra="forbid")

    id: str
    name: str | None = None


class ProjectDefaults(BaseModel):
    """Default single-file qPCR configuration for every project file."""

    model_config = ConfigDict(extra="forbid")

    instrument: InstrumentConfig
    input: InputConfig
    columns: ColumnsConfig
    naming: NamingConfig
    semantics: SemanticsConfig
    parse: ParseConfig = Field(default_factory=ParseConfig)
    output: OutputConfig = Field(default_factory=OutputConfig)

    def to_qpcr_config(self) -> QpcrConfig:
        """Build the default effective single-file configuration."""
        return QpcrConfig(
            version=1,
            instrument=self.instrument,
            input=self.input,
            columns=self.columns,
            naming=self.naming,
            semantics=self.semantics,
            parse=self.parse,
            output=self.output,
        )


class InstrumentOverride(BaseModel):
    """Allowed instrument overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    id: str | None = None
    parser: str | None = None


class InputOverride(BaseModel):
    """Allowed input parsing overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    delimiter: str | None = None
    encoding: str | None = None
    header_row: int | None = None


class ColumnsOverride(BaseModel):
    """Allowed raw column mapping overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    sample_name: str | None = None
    gene_name: str | None = None
    name: str | None = None
    ct: str | None = None
    cq: str | None = None
    cp: str | None = None
    well: str | None = None


class NamingOverride(BaseModel):
    """Allowed naming overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    sample_from: NamingFieldConfig | None = None
    gene_from: NamingFieldConfig | None = None
    sample_pattern: str | None = None
    sample_group_pattern: str | None = None
    gene_pattern: str | None = None
    tech_replicate_pattern: str | None = None
    bio_replicate_pattern: str | None = None

    @field_validator(
        "sample_pattern",
        "sample_group_pattern",
        "gene_pattern",
        "tech_replicate_pattern",
        "bio_replicate_pattern",
    )
    @classmethod
    def regex_patterns_must_compile(cls, value: str | None) -> str | None:
        if value is None:
            return value
        try:
            re.compile(value)
        except re.error as exc:
            msg = f"file override naming pattern contains invalid regex: {exc}"
            raise ValueError(msg) from exc
        return value


class SemanticsOverride(BaseModel):
    """Allowed semantic overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    reference_genes: list[str] | None = None
    control_groups: list[str] | None = None
    invalid_ct_values: list[object] | None = None


class ParseOverride(BaseModel):
    """Allowed parse behavior overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    keep_raw_columns: bool | None = None
    strip_whitespace: bool | None = None


class OutputOverride(BaseModel):
    """Allowed output behavior overrides for one file."""

    model_config = ConfigDict(extra="forbid")

    drop_invalid_rows: bool | None = None


class FileOverrides(BaseModel):
    """Controlled per-file override surface."""

    model_config = ConfigDict(extra="forbid")

    instrument: InstrumentOverride | None = None
    input: InputOverride | None = None
    columns: ColumnsOverride | None = None
    naming: NamingOverride | None = None
    semantics: SemanticsOverride | None = None
    parse: ParseOverride | None = None
    output: OutputOverride | None = None


class ProjectFileConfig(BaseModel):
    """One raw input file in a qPCR project."""

    model_config = ConfigDict(extra="forbid")

    id: str
    path: Path
    parser: str | None = None
    overrides: FileOverrides = Field(default_factory=FileOverrides)


class QpcrProjectConfig(BaseModel):
    """Versioned project-level qPCR workflow configuration."""

    model_config = ConfigDict(extra="forbid")

    version: Literal[1]
    project: ProjectMetadata
    defaults: ProjectDefaults
    files: list[ProjectFileConfig]
    config_path: Path | None = Field(default=None, exclude=True)

    @field_validator("files")
    @classmethod
    def require_at_least_one_file(
        cls,
        value: list[ProjectFileConfig],
    ) -> list[ProjectFileConfig]:
        if not value:
            msg = "project config must include at least one file"
            raise ValueError(msg)
        return value
