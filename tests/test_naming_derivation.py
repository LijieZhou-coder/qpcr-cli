from __future__ import annotations

from pathlib import Path

from qpcr_cli.config.loader import load_config
from qpcr_cli.config.models import NamingSource, QpcrConfig
from qpcr_cli.services.naming import (
    derive_bio_replicate,
    derive_gene_id,
    derive_sample_group,
    derive_sample_id,
    derive_tech_replicate,
    raw_from_source,
)


def test_sample_pattern_extracts_sample_id(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = config.model_dump(mode="json")
    data["naming"]["sample_pattern"] = "^(?P<sample_id>[A-Za-z]+_B\\d+)_.*$"
    config = QpcrConfig.model_validate(data)

    assert derive_sample_id("Control_B1_IL6_R1", config.naming) == "Control_B1"


def test_sample_pattern_fallback_on_no_match(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = config.model_dump(mode="json")
    data["naming"]["sample_pattern"] = "^does-not-match-(?P<sample_id>.*)$"
    config = QpcrConfig.model_validate(data)

    assert derive_sample_id("Control_B1", config.naming) == "Control_B1"


def test_gene_pattern_extracts_gene_id(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = config.model_dump(mode="json")
    data["naming"]["gene_pattern"] = "^gene:(?P<gene_id>[A-Za-z0-9]+)$"
    config = QpcrConfig.model_validate(data)

    assert derive_gene_id("gene:IL6", config.naming) == "IL6"


def test_replicate_patterns_extract_values(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = config.model_dump(mode="json")
    data["naming"]["tech_replicate_pattern"] = "_R(?P<tech>\\d+)$"
    data["naming"]["bio_replicate_pattern"] = "_B(?P<bio>\\d+)_"
    config = QpcrConfig.model_validate(data)

    assert derive_tech_replicate("Control_B2_IL6_R3", config.naming) == "3"
    assert derive_bio_replicate("Control_B2_IL6_R3", config.naming) == "2"


def test_sample_group_pattern_extracts_group(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "instrument_generic_csv.yaml")

    assert derive_sample_group("Treated_B1", config.naming) == "Treated"


def test_gene_from_none_yields_missing_gene_id(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")
    data = config.model_dump(mode="json")
    data["naming"]["gene_from"] = {"source": "none"}
    config = QpcrConfig.model_validate(data)

    raw_gene = raw_from_source(
        {"Gene Name": "EF1A"},
        config.naming.gene_from,
        config,
    )

    assert config.naming.gene_from.source == NamingSource.NONE
    assert raw_gene is None
    assert derive_gene_id(raw_gene, config.naming) is None


def test_missing_raw_source_does_not_crash(fixtures_dir: Path) -> None:
    config = load_config(fixtures_dir / "configs" / "minimal_valid.yaml")

    sample_raw = raw_from_source({}, config.naming.sample_from, config)

    assert sample_raw is None
    assert derive_sample_id(sample_raw, config.naming) is None
