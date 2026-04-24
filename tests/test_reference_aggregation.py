from __future__ import annotations

from pathlib import Path

from qpcr_cli.analysis.models import ReferenceAggregateRecord
from qpcr_cli.analysis.pipeline import run_analysis
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.services.project_runner import run_project


def test_reference_baseline_ct_semantics_are_consistent_across_modes(
    fixtures_dir: Path,
) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_multi_ref.yaml")
    expression_cfg = load_analysis_config(
        fixtures_dir / "analysis" / "analysis_multi_ref_expression.yaml"
    )
    ct_cfg = load_analysis_config(fixtures_dir / "analysis" / "analysis_multi_ref_ct.yaml")

    expression_result = run_analysis(project_result, expression_cfg)
    ct_result = run_analysis(project_result, ct_cfg)

    expression_by_key = {
        _agg_key(record): record for record in expression_result.reference_aggregates
    }
    ct_by_key = {_agg_key(record): record for record in ct_result.reference_aggregates}
    assert set(expression_by_key) == set(ct_by_key)

    for key, expression_record in expression_by_key.items():
        ct_record = ct_by_key[key]
        # Main field semantics are always Ct-equivalent baseline.
        assert (
            abs(expression_record.reference_baseline_ct - ct_record.reference_baseline_ct)
            < 1e-12
        )
        assert expression_record.reference_baseline_expression is not None
        assert ct_record.reference_baseline_expression is None

    assert expression_result.metadata.normalization_mode.value == "expression_geomean"
    assert ct_result.metadata.normalization_mode.value == "ct_arithmetic_mean"
    assert (
        expression_result.metadata.calibrator_baseline_definition
        == "mean_delta_ct_within_calibrator_group"
    )
    assert (
        ct_result.metadata.calibrator_baseline_definition
        == "mean_delta_ct_within_calibrator_group"
    )


def test_delta_ct_definition_is_uniform_across_modes(fixtures_dir: Path) -> None:
    project_result = run_project(fixtures_dir / "configs" / "project_analysis_multi_ref.yaml")
    expression_cfg = load_analysis_config(
        fixtures_dir / "analysis" / "analysis_multi_ref_expression.yaml"
    )
    ct_cfg = load_analysis_config(fixtures_dir / "analysis" / "analysis_multi_ref_ct.yaml")

    expression_result = run_analysis(project_result, expression_cfg)
    ct_result = run_analysis(project_result, ct_cfg)

    for record in expression_result.delta_ct_records:
        assert abs(record.delta_ct - (record.target_ct_mean - record.reference_baseline_ct)) < 1e-12
    for record in ct_result.delta_ct_records:
        assert abs(record.delta_ct - (record.target_ct_mean - record.reference_baseline_ct)) < 1e-12

    # Under classic 2^(-delta-delta-Ct) with uniform efficiency assumptions, equality is acceptable.
    expression_pairs = sorted(
        (record.sample_id, record.target_gene, record.delta_ct)
        for record in expression_result.delta_ct_records
    )
    ct_pairs = sorted(
        (record.sample_id, record.target_gene, record.delta_ct)
        for record in ct_result.delta_ct_records
    )
    assert expression_pairs == ct_pairs


def _agg_key(record: ReferenceAggregateRecord) -> tuple[str, str | None, str | None]:
    return record.sample_id, record.sample_group, record.bio_replicate

