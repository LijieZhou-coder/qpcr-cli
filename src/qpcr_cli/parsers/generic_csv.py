"""Generic CSV parser."""

from __future__ import annotations

from qpcr_cli.parsers.delimited_text import DelimitedTextParser


class GenericCsvParser(DelimitedTextParser):
    """CSV parser using the shared delimited text implementation."""

    name = "generic_csv"
