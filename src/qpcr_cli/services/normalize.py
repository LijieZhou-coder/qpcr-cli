"""Normalize near-raw qPCR rows into canonical records."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.models.canonical import CanonicalRecord, CtMetric, TargetType
from qpcr_cli.models.raw import IssueSeverity, RawRecord, ValidationIssue
from qpcr_cli.services.naming import (
    derive_bio_replicate,
    derive_gene_id,
    derive_sample_group,
    derive_sample_id,
    derive_tech_replicate,
    pattern_matches,
    raw_from_source,
    value_from_column,
)


@dataclass(frozen=True)
class NormalizationResult:
    """Canonical records plus structured normalization issues."""

    records: list[CanonicalRecord]
    issues: list[ValidationIssue]


def normalize_records(records: list[RawRecord], config: QpcrConfig) -> list[CanonicalRecord]:
    """Normalize raw records and return only records for legacy callers."""
    return normalize_records_with_issues(records, config).records


def normalize_records_with_issues(
    records: list[RawRecord],
    config: QpcrConfig,
) -> NormalizationResult:
    """Normalize raw records and return records plus normalization issues."""
    normalized_records: list[CanonicalRecord] = []
    issues: list[ValidationIssue] = []
    for record in records:
        result = normalize_record_with_issues(record, config)
        if result.record.is_valid or not config.output.drop_invalid_rows:
            normalized_records.append(result.record)
        issues.extend(result.issues)
    return NormalizationResult(records=normalized_records, issues=issues)


@dataclass(frozen=True)
class RecordNormalizationResult:
    """One canonical record plus issues from deriving it."""

    record: CanonicalRecord
    issues: list[ValidationIssue]


def normalize_record(record: RawRecord, config: QpcrConfig) -> CanonicalRecord:
    """Normalize one near-raw record and return only the canonical record."""
    return normalize_record_with_issues(record, config).record


def normalize_record_with_issues(
    record: RawRecord,
    config: QpcrConfig,
) -> RecordNormalizationResult:
    """Normalize one near-raw record and return structured issues."""
    ct_column, ct_metric = config.columns.ct_column
    raw_ct = value_from_column(record.values, ct_column)
    ct_value, is_ct_valid, exclude_reason = _parse_ct(raw_ct, config.semantics.invalid_ct_values)

    sample_raw = raw_from_source(record.values, config.naming.sample_from, config)
    gene_raw = raw_from_source(record.values, config.naming.gene_from, config)
    name_raw = value_from_column(record.values, config.columns.name)

    sample_id = derive_sample_id(sample_raw, config.naming)
    gene_id = derive_gene_id(gene_raw, config.naming)
    replicate_source = name_raw or sample_raw
    tech_replicate = derive_tech_replicate(replicate_source, config.naming)
    bio_replicate = derive_bio_replicate(replicate_source, config.naming)
    sample_group = derive_sample_group(sample_raw, config.naming)

    target_type = _target_type(gene_id, config.semantics.reference_genes)

    metadata = dict(record.values) if config.parse.keep_raw_columns else {}

    canonical = CanonicalRecord(
        source_file=record.source_file,
        source_format=record.source_format,
        row_index=record.row_index,
        well=_optional_str(
            value_from_column(record.values, config.columns.well)
        ),
        sample_raw=_optional_str(sample_raw),
        sample_id=_optional_str(sample_id),
        sample_group=_optional_str(sample_group),
        gene_raw=_optional_str(gene_raw),
        gene_id=_optional_str(gene_id),
        target_type=target_type,
        ct_value=ct_value,
        ct_metric=CtMetric(ct_metric),
        tech_replicate=_optional_str(tech_replicate),
        bio_replicate=_optional_str(bio_replicate),
        is_valid=is_ct_valid,
        exclude_reason=exclude_reason,
        metadata=metadata,
    )
    return RecordNormalizationResult(
        record=canonical,
        issues=_normalization_issues(
            record=record,
            config=config,
            sample_raw=sample_raw,
            gene_raw=gene_raw,
            sample_id=sample_id,
            gene_id=gene_id,
            sample_group=sample_group,
            is_ct_valid=is_ct_valid,
            exclude_reason=exclude_reason,
            target_type=target_type,
        ),
    )


def _parse_ct(raw_value: Any, invalid_values: list[Any]) -> tuple[float | None, bool, str | None]:
    normalized_raw = "" if raw_value is None else str(raw_value).strip()
    invalid_tokens = {"" if value is None else str(value).strip() for value in invalid_values}
    if normalized_raw in invalid_tokens:
        return None, False, f"Invalid Ct value: {normalized_raw!r}"
    try:
        return float(normalized_raw), True, None
    except ValueError:
        return None, False, f"Non-numeric Ct value: {normalized_raw!r}"


def _target_type(gene_id: str | None, reference_genes: list[str]) -> TargetType:
    if gene_id is None:
        return TargetType.UNKNOWN
    reference_lookup = {gene.upper() for gene in reference_genes}
    if gene_id.upper() in reference_lookup:
        return TargetType.REFERENCE
    return TargetType.TARGET


def _normalization_issues(
    *,
    record: RawRecord,
    config: QpcrConfig,
    sample_raw: str | None,
    gene_raw: str | None,
    sample_id: str | None,
    gene_id: str | None,
    sample_group: str | None,
    is_ct_valid: bool,
    exclude_reason: str | None,
    target_type: TargetType,
) -> list[ValidationIssue]:
    issues: list[ValidationIssue] = []
    source = str(record.source_file)
    if sample_raw is None:
        issues.append(
            _issue(
                IssueSeverity.WARNING,
                "sample_raw is missing",
                record.row_index,
                "sample_raw",
                source,
            )
        )
    if gene_raw is None:
        issues.append(
            _issue(
                IssueSeverity.WARNING,
                "gene_raw is missing",
                record.row_index,
                "gene_raw",
                source,
            )
        )
    if (
        config.naming.sample_pattern
        and sample_raw is not None
        and not pattern_matches(sample_raw, config.naming.sample_pattern)
    ):
        issues.append(
            _issue(
                IssueSeverity.INFO,
                f"sample_pattern did not match; using fallback sample_id {sample_id!r}",
                record.row_index,
                "sample_id",
                source,
            )
        )
    if (
        config.naming.gene_pattern
        and gene_raw is not None
        and not pattern_matches(gene_raw, config.naming.gene_pattern)
    ):
        issues.append(
            _issue(
                IssueSeverity.INFO,
                f"gene_pattern did not match; using fallback gene_id {gene_id!r}",
                record.row_index,
                "gene_id",
                source,
            )
        )
    if (
        config.naming.sample_group_pattern
        and sample_raw is not None
        and sample_group is None
    ):
        issues.append(
            _issue(
                IssueSeverity.WARNING,
                "sample_group_pattern did not match; sample_group is missing",
                record.row_index,
                "sample_group",
                source,
            )
        )
    if not is_ct_valid:
        issues.append(
            _issue(
                IssueSeverity.WARNING,
                exclude_reason or "Ct value is invalid",
                record.row_index,
                "ct_value",
                source,
            )
        )
    if target_type == TargetType.UNKNOWN:
        issues.append(
            _issue(
                IssueSeverity.INFO,
                "target_type is unknown",
                record.row_index,
                "target_type",
                source,
            )
        )
    return issues


def _issue(
    severity: IssueSeverity,
    message: str,
    row_index: int,
    field: str,
    source: str,
) -> ValidationIssue:
    return ValidationIssue(
        severity=severity,
        message=message,
        row_index=row_index,
        field=field,
        source=source,
    )


def _optional_str(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value)
    return text if text else None
