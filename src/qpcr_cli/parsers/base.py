"""Parser protocol and base class."""

from __future__ import annotations

from abc import ABC, abstractmethod
from pathlib import Path

from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.models.raw import ParseResult


class BaseParser(ABC):
    """Base class for qPCR input parsers."""

    name: str

    @abstractmethod
    def parse(self, path: str | Path, config: QpcrConfig) -> ParseResult:
        """Parse an input file into near-raw records."""
