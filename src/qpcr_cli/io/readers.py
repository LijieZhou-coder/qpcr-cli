"""Delimited file readers."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from qpcr_cli.config.models import InputConfig


def read_delimited(path: str | Path, input_config: InputConfig) -> pd.DataFrame:
    """Read a delimited qPCR export as strings while preserving empty cells."""
    return pd.read_csv(
        Path(path),
        sep=input_config.delimiter,
        encoding=input_config.encoding,
        header=input_config.header_row,
        dtype=str,
        keep_default_na=False,
    )
