"""Near-raw parser output models."""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, Field


class RawRecord(BaseModel):
    """One near-raw row read from an input file."""

    model_config = ConfigDict(extra="forbid")

    source_file: Path
    source_format: str
    row_index: int = Field(ge=0)
    values: dict[str, Any]


class IssueSeverity(StrEnum):
    """Severity levels for parse and validation issues."""

    INFO = "info"
    WARNING = "warning"
    ERROR = "error"


class ValidationIssue(BaseModel):
    """Non-fatal issue produced during parsing or normalization."""

    model_config = ConfigDict(extra="forbid")

    severity: IssueSeverity
    message: str
    row_index: int | None = None
    field: str | None = None
    source: str | None = None


class ParserContext(BaseModel):
    """Runtime context supplied to parsers."""

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    source_file: Path
    source_format: str


class ParseResult(BaseModel):
    """Parser output and issues."""

    model_config = ConfigDict(extra="forbid")

    records: list[RawRecord]
    issues: list[ValidationIssue] = Field(default_factory=list)
