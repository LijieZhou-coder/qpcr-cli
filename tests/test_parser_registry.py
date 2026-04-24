from __future__ import annotations

import pytest

from qpcr_cli.config.models import QpcrConfig
from qpcr_cli.models.raw import ParseResult
from qpcr_cli.parsers.base import BaseParser
from qpcr_cli.parsers.delimited_text import DelimitedTextParser
from qpcr_cli.parsers.generic_csv import GenericCsvParser
from qpcr_cli.parsers.registry import (
    ParserRegistryError,
    clear_registry_for_tests,
    get_parser,
    register_builtin_parsers,
    register_parser,
)


class DummyParser(BaseParser):
    name = "dummy_parser_for_test"

    def parse(self, path: str, config: QpcrConfig) -> ParseResult:
        return ParseResult(records=[])


def setup_function() -> None:
    clear_registry_for_tests()


def test_can_register_and_get_parser() -> None:
    register_parser(DummyParser.name, DummyParser)

    parser = get_parser(DummyParser.name)

    assert isinstance(parser, DummyParser)


def test_unregistered_parser_has_clear_error() -> None:
    with pytest.raises(ParserRegistryError, match="not registered"):
        get_parser("not_registered")


def test_builtin_parsers_are_not_available_before_explicit_registration() -> None:
    with pytest.raises(ParserRegistryError, match="Available parsers: <none>"):
        get_parser("generic_csv")


def test_register_builtin_parsers_registers_expected_parsers() -> None:
    register_builtin_parsers()

    assert isinstance(get_parser("generic_csv"), GenericCsvParser)
    assert isinstance(get_parser("delimited_text"), DelimitedTextParser)
