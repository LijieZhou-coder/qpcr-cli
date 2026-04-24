from __future__ import annotations

from pathlib import Path

from qpcr_cli.analysis.pipeline import run_analysis
from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.services.project_runner import run_project


def test_multi_calibrator_contexts_can_be_independently_evaluated(fixtures_dir: Path) -> None:
    project_result = run_project(
        fixtures_dir / "configs" / "project_analysis_multi_calibrator.yaml"
    )
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_multi_calibrator.yaml")

    result = run_analysis(project_result, config)
    eligible = [
        decision for decision in result.target_decisions if decision.status.value == "eligible"
    ]
    assert eligible
    assert set(decision.calibrator_group for decision in eligible) == {"ControlA", "ControlB"}
