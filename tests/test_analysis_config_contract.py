from __future__ import annotations

from pathlib import Path

import pytest

from qpcr_cli.config.analysis_loader import load_analysis_config
from qpcr_cli.config.loader import ConfigLoadError


def test_multi_calibrator_requires_explicit_statistical_control(fixtures_dir: Path) -> None:
    with pytest.raises(ConfigLoadError, match="statistical_control_group is required"):
        load_analysis_config(
            fixtures_dir / "analysis" / "analysis_multi_calibrator_no_control.yaml"
        )


def test_single_calibrator_defaults_statistical_control_group(fixtures_dir: Path) -> None:
    config = load_analysis_config(fixtures_dir / "analysis" / "analysis_single_ref_no_control.yaml")
    assert config.statistical_control_group == "Control"
