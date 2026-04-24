"""Canonical long-table schema for qPCR records."""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, Field


class TargetType(StrEnum):
    """Biological target role."""

    TARGET = "target"
    REFERENCE = "reference"
    UNKNOWN = "unknown"


class CtMetric(StrEnum):
    """Raw Ct-like metric label."""

    CT = "ct"
    CQ = "cq"
    CP = "cp"
    UNKNOWN = "unknown"


class CanonicalRecord(BaseModel):
    """Standard normalized qPCR long-table row."""

    model_config = ConfigDict(extra="forbid")

    source_file: Path
    source_format: str
    row_index: int = Field(ge=0)
    well: str | None = None
    sample_raw: str | None = None
    sample_id: str | None = None
    sample_group: str | None = None
    gene_raw: str | None = None
    gene_id: str | None = None
    target_type: TargetType = TargetType.UNKNOWN
    ct_value: float | None = None
    ct_metric: CtMetric = CtMetric.UNKNOWN
    tech_replicate: str | None = None
    bio_replicate: str | None = None
    is_valid: bool = True
    exclude_reason: str | None = None
    metadata: dict[str, Any] = Field(default_factory=dict)
