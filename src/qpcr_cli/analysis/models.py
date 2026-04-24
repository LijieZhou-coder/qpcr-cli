"""Analysis data models, blocking decisions, and auditable result schema."""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import Any

from pydantic import BaseModel, ConfigDict

from qpcr_cli.config.analysis_models import PlateCorrectionMode, ReferenceAggregationMode
from qpcr_cli.models.raw import IssueSeverity


class AnalysisIssue(BaseModel):
    """Structured analysis issue."""

    model_config = ConfigDict(extra="forbid")

    severity: IssueSeverity
    stage: str
    message: str
    field: str | None = None
    source: str | None = None
    sample_id: str | None = None
    sample_group: str | None = None
    target_gene: str | None = None
    calibrator_group: str | None = None


class EffectDirection(StrEnum):
    """Direction of treatment effect relative to control."""

    UP = "up"
    DOWN = "down"
    NO_CHANGE = "no_change"
    UNKNOWN = "unknown"


class EligibilityStatus(StrEnum):
    """Eligibility status for each gating scope."""

    ELIGIBLE = "eligible"
    BLOCKED = "blocked"


class BlockingScope(StrEnum):
    """Blocking scope for eligibility decisions."""

    PROJECT = "project"
    TARGET = "target"
    COMPARISON = "comparison"


@dataclass(frozen=True)
class ProjectEligibilityDecision:
    """Project-level blocking decision."""

    scope: BlockingScope
    status: EligibilityStatus
    blocking_reasons: list[str]
    allow_summary_export: bool
    allow_stats_export: bool
    allow_plotting: bool
    allow_significance_annotation: bool


@dataclass(frozen=True)
class TargetEligibilityDecision:
    """Target-level (target_gene x calibrator_group) blocking decision."""

    scope: BlockingScope
    status: EligibilityStatus
    blocking_reasons: list[str]
    target_gene: str
    calibrator_group: str
    allow_summary_export: bool
    allow_stats_export: bool
    allow_plotting: bool
    allow_significance_annotation: bool


@dataclass(frozen=True)
class ComparisonEligibilityDecision:
    """Comparison-level audit decision (not minimal blocking unit)."""

    scope: BlockingScope
    status: EligibilityStatus
    comparison_status: EligibilityStatus
    blocking_reasons: list[str]
    blocking_reason_codes: list[str]
    blocking_reason_text: str | None
    target_gene: str
    calibrator_group: str
    comparison: str
    control_group: str
    treatment_group: str | None
    blocked_stage: str | None
    eligible_for_stats_results: bool
    decision_source: str
    allow_summary_export: bool
    allow_stats_export: bool
    allow_plotting: bool
    allow_significance_annotation: bool


@dataclass(frozen=True)
class BlockedTargetAuditRow:
    """Audit row for blocked target_gene x calibrator_group contexts."""

    target_gene: str
    calibrator_group: str
    blocking_reasons: str
    blocked_stage: str


@dataclass(frozen=True)
class BlockedComparisonAuditRow:
    """Audit row for blocked comparison-level stats contexts."""

    target_gene: str
    calibrator_group: str
    comparison: str
    control_group: str
    treatment_group: str | None
    blocking_reasons: str
    blocked_stage: str


@dataclass(frozen=True)
class ReplicateCtSummary:
    """Technical replicate summary for a gene within one sample scope."""

    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    target_gene: str
    ct_mean: float
    n_tech_reps: int
    source_scope: str
    plate_id: str | None
    run_id: str | None
    batch_id: str | None


@dataclass(frozen=True)
class ReferenceComponentRecord:
    """Per-reference component baseline row."""

    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    reference_gene: str
    ct_mean: float
    n_tech_reps: int
    normalization_mode: ReferenceAggregationMode
    plate_id: str | None
    run_id: str | None
    batch_id: str | None
    source_scope: str


@dataclass(frozen=True)
class ReferenceAggregateRecord:
    """Aggregated reference baseline row for one sample scope."""

    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    reference_profile_id: str
    normalization_mode: ReferenceAggregationMode
    reference_baseline_ct: float
    reference_baseline_expression: float | None
    n_tech_reps_reference: int
    plate_id: str | None
    run_id: str | None
    batch_id: str | None
    source_scope: str


@dataclass(frozen=True)
class DeltaCtRecord:
    """deltaCt row prior to calibrator expansion."""

    target_gene: str
    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    normalization_mode: ReferenceAggregationMode
    reference_profile_id: str
    plate_id: str | None
    run_id: str | None
    batch_id: str | None
    target_ct_mean: float
    reference_baseline_ct: float
    delta_ct: float
    n_tech_reps_target: int
    n_tech_reps_reference: int
    source_scope: str


@dataclass(frozen=True)
class DeltaDeltaCtRecord:
    """deltaDeltaCt row for one calibrator expansion."""

    target_gene: str
    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    calibrator_group: str
    normalization_mode: ReferenceAggregationMode
    reference_profile_id: str
    plate_id: str | None
    run_id: str | None
    batch_id: str | None
    target_ct_mean: float
    reference_baseline_ct: float
    delta_ct: float
    calibrator_delta_ct: float
    delta_delta_ct: float
    n_tech_reps_target: int
    n_tech_reps_reference: int
    source_scope: str


@dataclass(frozen=True)
class RelativeExpressionRecord:
    """Final relative expression long-table row."""

    target_gene: str
    sample_id: str
    sample_group: str | None
    bio_replicate: str | None
    calibrator_group: str
    normalization_mode: ReferenceAggregationMode
    reference_profile_id: str
    plate_id: str | None
    run_id: str | None
    batch_id: str | None
    target_ct_mean: float
    reference_baseline_ct: float
    delta_ct: float
    calibrator_delta_ct: float
    delta_delta_ct: float
    fold_change: float
    n_tech_reps_target: int
    n_tech_reps_reference: int
    source_scope: str


@dataclass(frozen=True)
class GroupSummaryRecord:
    """Group-level summary built from biological replicate rows."""

    target_gene: str
    sample_group: str
    calibrator_group: str
    normalization_mode: ReferenceAggregationMode
    reference_profile_id: str
    n_bio_reps: int
    mean_delta_ct: float
    sd_delta_ct: float | None
    se_delta_ct: float | None
    mean_fold_change: float
    sd_fold_change: float | None
    se_fold_change: float | None
    error_bar_type: str
    source_statistical_space: str
    source_scope_summary: str | None


@dataclass(frozen=True)
class StatsResultRecord:
    """Significance analysis output for one target/comparison row."""

    target_gene: str
    calibrator_group: str
    comparison_scope: str
    control_group: str
    treatment_group: str | None
    group_count: int
    n_bio_reps_control: int | None
    n_bio_reps_treatment: int | None
    test_name: str
    posthoc_method: str
    multiplicity_method: str
    statistical_space: str
    statistic_value: float | None
    raw_p_value: float | None
    adjusted_p_value: float | None
    significance_label: str
    effect_direction: EffectDirection
    notes: str | None


@dataclass(frozen=True)
class AnalysisRunMetadata:
    """Run metadata required for provenance."""

    normalization_mode: ReferenceAggregationMode
    reference_genes: list[str]
    calibrator_groups: list[str]
    plate_correction_mode: PlateCorrectionMode
    project_id: str | None
    analysis_config_source: str | None
    calibrator_baseline_definition: str
    statistical_space: str
    error_bar_type: str
    omnibus_test: str
    posthoc_scope: str
    multiplicity_method: str
    biological_replicate_required_for_stats: bool
    biological_replicate_inference: str
    statistical_control_group: str
    relative_expression_is_biological_replicate_table: bool


@dataclass(frozen=True)
class AnalysisRunResult:
    """End-to-end analysis output with blocking-aware exports."""

    project_decision: ProjectEligibilityDecision
    target_decisions: list[TargetEligibilityDecision]
    comparison_decisions: list[ComparisonEligibilityDecision]
    eligible_relative_expression_records: list[RelativeExpressionRecord]
    eligible_group_summary_records: list[GroupSummaryRecord]
    eligible_stats_results: list[StatsResultRecord]
    blocked_comparison_stats_rows: list[StatsResultRecord]
    blocked_target_audit_rows: list[BlockedTargetAuditRow]
    blocked_comparison_audit_rows: list[BlockedComparisonAuditRow]
    reference_components: list[ReferenceComponentRecord]
    reference_aggregates: list[ReferenceAggregateRecord]
    delta_ct_records: list[DeltaCtRecord]
    delta_delta_ct_records: list[DeltaDeltaCtRecord]
    issues: list[AnalysisIssue]
    metadata: AnalysisRunMetadata

    # Backward-compatible aliases (now always eligible-only surfaces).
    @property
    def relative_expression_records(self) -> list[RelativeExpressionRecord]:
        return self.eligible_relative_expression_records

    @property
    def group_summary_records(self) -> list[GroupSummaryRecord]:
        return self.eligible_group_summary_records

    @property
    def stats_results(self) -> list[StatsResultRecord]:
        return self.eligible_stats_results

    def metadata_dump(self) -> dict[str, Any]:
        """Return metadata as a serializable mapping."""
        return {
            "normalization_mode": self.metadata.normalization_mode.value,
            "reference_genes": self.metadata.reference_genes,
            "calibrator_groups": self.metadata.calibrator_groups,
            "plate_correction_mode": self.metadata.plate_correction_mode.value,
            "project_id": self.metadata.project_id,
            "analysis_config_source": self.metadata.analysis_config_source,
            "calibrator_baseline_definition": self.metadata.calibrator_baseline_definition,
            "statistical_space": self.metadata.statistical_space,
            "error_bar_type": self.metadata.error_bar_type,
            "omnibus_test": self.metadata.omnibus_test,
            "posthoc_scope": self.metadata.posthoc_scope,
            "multiplicity_method": self.metadata.multiplicity_method,
            "biological_replicate_required_for_stats": (
                self.metadata.biological_replicate_required_for_stats
            ),
            "biological_replicate_inference": self.metadata.biological_replicate_inference,
            "statistical_control_group": self.metadata.statistical_control_group,
            "relative_expression_is_biological_replicate_table": (
                self.metadata.relative_expression_is_biological_replicate_table
            ),
            "project_decision": {
                "scope": self.project_decision.scope.value,
                "status": self.project_decision.status.value,
                "blocking_reasons": self.project_decision.blocking_reasons,
            },
        }
