"""Versioned YAML configuration schema."""

from __future__ import annotations

import re
from enum import StrEnum
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, ValidationInfo, field_validator, model_validator


class NamingSource(StrEnum):
    """Supported sources for sample and gene identifiers."""

    SAMPLE_NAME = "sample_name"
    GENE_NAME = "gene_name"
    NAME = "name"
    CONSTANT = "constant"
    NONE = "none"


class InstrumentConfig(BaseModel):
    """Instrument identity and parser choice."""

    model_config = ConfigDict(extra="forbid")

    id: str
    parser: str


class InputConfig(BaseModel):
    """Delimited input file options."""

    model_config = ConfigDict(extra="forbid")

    delimiter: str = ","
    encoding: str = "utf-8"
    header_row: int = Field(default=0, ge=0)

    @field_validator("delimiter")
    @classmethod
    def delimiter_must_not_be_empty(cls, value: str) -> str:
        if not value:
            msg = "input.delimiter must not be empty"
            raise ValueError(msg)
        return value


class ColumnsConfig(BaseModel):
    """Raw column names used by a parser."""

    model_config = ConfigDict(extra="forbid")

    sample_name: str | None = None
    gene_name: str | None = None
    name: str | None = None
    ct: str | None = None
    cq: str | None = None
    cp: str | None = None
    well: str | None = None

    @model_validator(mode="after")
    def require_exactly_one_ct_source(self) -> ColumnsConfig:
        configured = [name for name in ("ct", "cq", "cp") if getattr(self, name)]
        if len(configured) != 1:
            configured_text = ", ".join(configured) if configured else "none"
            msg = (
                "columns must define exactly one Ct-like source among ct, cq, cp; "
                f"configured: {configured_text}"
            )
            raise ValueError(msg)
        return self

    @property
    def ct_column(self) -> tuple[str, str]:
        """Return configured raw Ct-like column name and canonical metric."""
        if self.ct:
            return self.ct, "ct"
        if self.cq:
            return self.cq, "cq"
        if self.cp:
            return self.cp, "cp"
        msg = "columns must define exactly one Ct-like source among ct, cq, cp"
        raise ValueError(msg)


class NamingFieldConfig(BaseModel):
    """Location of a normalized naming component."""

    model_config = ConfigDict(extra="forbid")

    source: NamingSource
    value: str | None = None

    @model_validator(mode="after")
    def require_constant_value(self) -> NamingFieldConfig:
        if self.source == NamingSource.CONSTANT and not self.value:
            msg = "constant naming sources require a value"
            raise ValueError(msg)
        return self


class NamingConfig(BaseModel):
    """Rules for deriving sample, gene, and replicate identifiers."""

    model_config = ConfigDict(extra="forbid")

    sample_from: NamingFieldConfig = Field(
        default_factory=lambda: NamingFieldConfig(source=NamingSource.SAMPLE_NAME)
    )
    gene_from: NamingFieldConfig = Field(
        default_factory=lambda: NamingFieldConfig(source=NamingSource.GENE_NAME)
    )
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
    def regex_patterns_must_compile(cls, value: str | None, info: ValidationInfo) -> str | None:
        if value is None:
            return value
        try:
            re.compile(value)
        except re.error as exc:
            msg = f"naming.{info.field_name} contains invalid regex: {exc}"
            raise ValueError(msg) from exc
        return value


class SemanticsConfig(BaseModel):
    """Biological semantics used during normalization."""

    model_config = ConfigDict(extra="forbid")

    reference_genes: list[str] = Field(default_factory=list)
    control_groups: list[str] = Field(default_factory=list)
    invalid_ct_values: list[Any] = Field(
        default_factory=lambda: [0, "0", "", "NA", "Undetermined"]
    )


class ParseConfig(BaseModel):
    """Parser behavior switches."""

    model_config = ConfigDict(extra="forbid")

    keep_raw_columns: bool = True
    strip_whitespace: bool = True


class OutputConfig(BaseModel):
    """Output behavior switches."""

    model_config = ConfigDict(extra="forbid")

    drop_invalid_rows: bool = False


class QpcrConfig(BaseModel):
    """Top-level versioned qPCR configuration."""

    model_config = ConfigDict(extra="forbid")

    version: Literal[1]
    instrument: InstrumentConfig
    input: InputConfig
    columns: ColumnsConfig
    naming: NamingConfig
    semantics: SemanticsConfig
    parse: ParseConfig = Field(default_factory=ParseConfig)
    output: OutputConfig = Field(default_factory=OutputConfig)

    @model_validator(mode="after")
    def validate_naming_sources_have_columns(self) -> QpcrConfig:
        required_sources = {
            self.naming.sample_from.source,
            self.naming.gene_from.source,
        }
        if NamingSource.SAMPLE_NAME in required_sources and not self.columns.sample_name:
            msg = "naming source 'sample_name' requires columns.sample_name"
            raise ValueError(msg)
        if NamingSource.GENE_NAME in required_sources and not self.columns.gene_name:
            msg = "naming source 'gene_name' requires columns.gene_name"
            raise ValueError(msg)
        if NamingSource.NAME in required_sources and not self.columns.name:
            msg = "naming source 'name' requires columns.name"
            raise ValueError(msg)
        return self
