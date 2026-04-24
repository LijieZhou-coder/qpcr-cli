"""Analysis configuration schema for qPCR relative quantification."""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path

from pydantic import BaseModel, ConfigDict, Field, model_validator


class ReferenceAggregationMode(StrEnum):
    """Single-run normalization mode."""

    EXPRESSION_GEOMEAN = "expression_geomean"
    CT_ARITHMETIC_MEAN = "ct_arithmetic_mean"


class PlateCorrectionMode(StrEnum):
    """Plate correction mode for analysis."""

    NONE = "none"
    INTER_PLATE_CALIBRATOR = "inter_plate_calibrator"


class AnalysisConfig(BaseModel):
    """Versioned analysis configuration."""

    model_config = ConfigDict(extra="forbid")

    version: int = 1
    reference_genes: list[str] = Field(min_length=1)
    normalization_mode: ReferenceAggregationMode
    calibrator_groups: list[str] = Field(min_length=1)
    statistical_control_group: str | None = None
    plate_id_field: str | None = None
    run_id_field: str | None = None
    batch_id_field: str | None = None
    inter_plate_calibrator_value: str | None = None
    plate_correction_mode: PlateCorrectionMode = PlateCorrectionMode.NONE
    drop_invalid_records: bool = True
    analysis_config_source: Path | None = Field(default=None, exclude=True)

    @model_validator(mode="after")
    def validate_plate_mode(self) -> AnalysisConfig:
        if self.plate_correction_mode == PlateCorrectionMode.INTER_PLATE_CALIBRATOR:
            if not self.plate_id_field:
                msg = "plate_id_field is required when plate_correction_mode=inter_plate_calibrator"
                raise ValueError(msg)
            if not self.inter_plate_calibrator_value:
                msg = (
                    "inter_plate_calibrator_value is required when "
                    "plate_correction_mode=inter_plate_calibrator"
                )
                raise ValueError(msg)
        return self

    @model_validator(mode="after")
    def normalize_gene_and_group_tokens(self) -> AnalysisConfig:
        self.reference_genes = [gene.strip() for gene in self.reference_genes if gene.strip()]
        self.calibrator_groups = [
            group.strip() for group in self.calibrator_groups if group.strip()
        ]
        if self.statistical_control_group is not None:
            self.statistical_control_group = self.statistical_control_group.strip() or None
        if not self.reference_genes:
            msg = "reference_genes must contain at least one non-empty value"
            raise ValueError(msg)
        if not self.calibrator_groups:
            msg = "calibrator_groups must contain at least one non-empty value"
            raise ValueError(msg)
        if self.statistical_control_group is None:
            if len(self.calibrator_groups) == 1:
                self.statistical_control_group = self.calibrator_groups[0]
            else:
                msg = (
                    "statistical_control_group is required when calibrator_groups contains "
                    "more than one value"
                )
                raise ValueError(msg)
        if self.statistical_control_group not in self.calibrator_groups:
            msg = "statistical_control_group must be included in calibrator_groups"
            raise ValueError(msg)
        return self
