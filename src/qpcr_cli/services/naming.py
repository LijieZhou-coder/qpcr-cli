"""Explicit naming derivation helpers."""

from __future__ import annotations

import re
from collections.abc import Sequence
from typing import Any

from qpcr_cli.config.models import NamingConfig, NamingFieldConfig, NamingSource, QpcrConfig


def raw_from_source(
    values: dict[str, Any],
    source_config: NamingFieldConfig,
    config: QpcrConfig,
) -> str | None:
    """Read a raw naming value from the configured source without derivation."""
    match source_config.source:
        case NamingSource.SAMPLE_NAME:
            return value_from_column(values, config.columns.sample_name)
        case NamingSource.GENE_NAME:
            return value_from_column(values, config.columns.gene_name)
        case NamingSource.NAME:
            return value_from_column(values, config.columns.name)
        case NamingSource.CONSTANT:
            return source_config.value
        case NamingSource.NONE:
            return None


def derive_sample_id(sample_raw: str | None, naming: NamingConfig) -> str | None:
    """Derive sample_id; regex miss falls back to the raw sample value."""
    return extract_pattern_value(
        sample_raw,
        naming.sample_pattern,
        preferred_group_names=("sample_id",),
        fallback=sample_raw,
    )


def derive_gene_id(gene_raw: str | None, naming: NamingConfig) -> str | None:
    """Derive gene_id; regex miss falls back to the raw gene value."""
    return extract_pattern_value(
        gene_raw,
        naming.gene_pattern,
        preferred_group_names=("gene_id",),
        fallback=gene_raw,
    )


def derive_sample_group(sample_raw: str | None, naming: NamingConfig) -> str | None:
    """Derive sample_group only from sample_group_pattern; failures return None."""
    return extract_pattern_value(
        sample_raw,
        naming.sample_group_pattern,
        preferred_group_names=("sample_group", "group"),
        fallback=None,
    )


def derive_tech_replicate(raw_name: str | None, naming: NamingConfig) -> str | None:
    """Derive technical replicate from the configured technical replicate pattern."""
    return extract_pattern_value(
        raw_name,
        naming.tech_replicate_pattern,
        preferred_group_names=("tech_replicate", "tech"),
        fallback=None,
    )


def derive_bio_replicate(raw_name: str | None, naming: NamingConfig) -> str | None:
    """Derive biological replicate from the configured biological replicate pattern."""
    return extract_pattern_value(
        raw_name,
        naming.bio_replicate_pattern,
        preferred_group_names=("bio_replicate", "bio"),
        fallback=None,
    )


def extract_pattern_value(
    raw_value: str | None,
    pattern: str | None,
    *,
    preferred_group_names: Sequence[str],
    fallback: str | None,
) -> str | None:
    """Extract a configured regex value using explicit semantic group names.

    If no pattern or no match exists, return fallback. Named-group patterns only
    return a value when one of the caller-provided preferred names is present.
    Positional-group patterns return the first capture group.
    """
    if raw_value is None or pattern is None:
        return fallback
    match = re.search(pattern, raw_value)
    if not match:
        return fallback

    groupdict = match.groupdict()
    for group_name in preferred_group_names:
        value = groupdict.get(group_name)
        if value is not None:
            return value
    if groupdict:
        return fallback
    if match.groups():
        return match.group(1)
    return match.group(0)


def pattern_matches(raw_value: str, pattern: str) -> bool:
    """Return whether a configured pattern matches a raw naming value."""
    return re.search(pattern, raw_value) is not None


def value_from_column(values: dict[str, Any], column: str | None) -> str | None:
    """Return a string value from a raw row, or None when the column/value is missing."""
    if column is None:
        return None
    value = values.get(column)
    if value is None:
        return None
    return str(value)
