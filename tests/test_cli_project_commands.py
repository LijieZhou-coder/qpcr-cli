from __future__ import annotations

import shutil
from pathlib import Path
from uuid import uuid4

from typer.testing import CliRunner

from qpcr_cli.cli import app


def test_inspect_project_runs(fixtures_dir: Path) -> None:
    runner = CliRunner()

    result = runner.invoke(
        app,
        ["inspect-project", str(fixtures_dir / "configs" / "project_valid.yaml")],
    )

    assert result.exit_code == 0
    assert "Combined records: 6" in result.output
    assert "Issues:" in result.output


def test_parse_project_writes_outputs(fixtures_dir: Path) -> None:
    runner = CliRunner()
    output_dir = fixtures_dir.parent / f"tmp_cli_project_output_{uuid4().hex}"

    try:
        result = runner.invoke(
            app,
            [
                "parse-project",
                str(fixtures_dir / "configs" / "project_valid.yaml"),
                "--output",
                str(output_dir),
            ],
        )

        assert result.exit_code == 0
        assert (output_dir / "combined_canonical.csv").exists()
        assert (output_dir / "issues.jsonl").exists()
        assert (output_dir / "effective_configs" / "plate_csv.yaml").exists()
        assert "Wrote combined canonical CSV" in result.output
    finally:
        if output_dir.exists():
            shutil.rmtree(output_dir)
