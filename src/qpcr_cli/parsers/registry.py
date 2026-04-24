"""Parser registry."""

from __future__ import annotations

from qpcr_cli.parsers.base import BaseParser


class ParserRegistryError(LookupError):
    """Raised when parser lookup or registration fails."""


_PARSERS: dict[str, type[BaseParser]] = {}


def register_parser(name: str, parser_cls: type[BaseParser]) -> None:
    """Register a parser class by name."""
    if not name:
        msg = "Parser name must not be empty"
        raise ParserRegistryError(msg)
    if not issubclass(parser_cls, BaseParser):
        msg = f"Parser '{name}' must inherit from BaseParser"
        raise ParserRegistryError(msg)
    _PARSERS[name] = parser_cls


def get_parser(name: str) -> BaseParser:
    """Return a parser instance by registered name."""
    try:
        parser_cls = _PARSERS[name]
    except KeyError as exc:
        known = ", ".join(sorted(_PARSERS)) or "<none>"
        msg = f"Parser '{name}' is not registered. Available parsers: {known}"
        raise ParserRegistryError(msg) from exc
    return parser_cls()


def register_builtin_parsers() -> None:
    """Register parser implementations shipped with this package."""
    from qpcr_cli.parsers.delimited_text import DelimitedTextParser
    from qpcr_cli.parsers.generic_csv import GenericCsvParser

    register_parser(DelimitedTextParser.name, DelimitedTextParser)
    register_parser(GenericCsvParser.name, GenericCsvParser)


def clear_registry_for_tests() -> None:
    """Clear registered parsers for tests that assert registry behavior."""
    _PARSERS.clear()
