"""Generic delimited text parser."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.io.readers import read_delimited
from qpcr_cli.models.raw import IssueSeverity, ParseResult, RawRecord, ValidationIssue
from qpcr_cli.parsers.base import BaseParser


class DelimitedTextParser(BaseParser):
    """Read configured delimited text files without instrument-specific logic."""

    name = "delimited_text"

    def parse(self, path: str | Path, config: QpcrConfig) -> ParseResult:
        source_path = Path(path)
        data_frame = read_delimited(source_path, config.input)
        issues: list[ValidationIssue] = []
        required_columns = self._required_columns(config)
        missing_columns = [
            column for column in required_columns if column not in data_frame.columns
        ]
        if missing_columns:
            issues.append(
                ValidationIssue(
                    severity=IssueSeverity.ERROR,
                    message=f"Missing required columns: {', '.join(missing_columns)}",
                )
            )
            return ParseResult(records=[], issues=issues)

        records = [
            RawRecord(
                source_file=source_path,
                source_format=config.instrument.parser,
                row_index=int(index),
                values=self._clean_values(row.to_dict(), config),
            )
            for index, row in data_frame.iterrows()
        ]
        return ParseResult(records=records, issues=issues)

    def _required_columns(self, config: QpcrConfig) -> set[str]:
        ct_column, _metric = config.columns.ct_column
        columns = {ct_column}
        for column in [
            config.columns.sample_name,
            config.columns.gene_name,
            config.columns.name,
            config.columns.well,
        ]:
            if column:
                columns.add(column)
        return columns

    def _clean_values(self, values: dict[str, Any], config: QpcrConfig) -> dict[str, Any]:
        if not config.parse.strip_whitespace:
            return values
        return {
            key: value.strip() if isinstance(value, str) else value
            for key, value in values.items()
        }
