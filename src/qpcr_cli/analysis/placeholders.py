"""Interfaces reserved for future qPCR analysis stages."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol

from qpcr_cli.models.canonical import CanonicalRecord


@dataclass(frozen=True)
class AnalysisInput:
    """Canonical records plus analysis parameters."""

    records: list[CanonicalRecord]
    reference_genes: list[str]
    control_groups: list[str]


class AnalysisStep(Protocol):
    """Future analysis step interface."""

    def run(self, analysis_input: AnalysisInput) -> object:
        """Run an analysis step and return a structured result."""


def delta_ct_not_implemented(_analysis_input: AnalysisInput) -> None:
    """Placeholder for future deltaCt implementation."""
    msg = "deltaCt analysis is intentionally not implemented in the infrastructure release"
    raise NotImplementedError(msg)
