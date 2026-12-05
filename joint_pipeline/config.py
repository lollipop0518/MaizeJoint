from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import yaml


class ConfigError(ValueError):
    pass


REQUIRED_PATHS = (
    "input_dir",
    "reference_fasta",
    "output_root",
    "work_root",
    "tmp_root",
    "gatk",
    "bcftools",
    "samtools",
    "bgzip",
    "tabix",
)


def load_config(path: Path) -> tuple[dict[str, Any], str]:
    if not path.is_file():
        raise ConfigError(f"Config file does not exist: {path}")
    raw = path.read_bytes()
    try:
        cfg = yaml.safe_load(raw) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"Invalid YAML in {path}: {exc}") from exc
    if not isinstance(cfg, dict):
        raise ConfigError("Config.yml must contain a YAML mapping at its root")
    return cfg, hashlib.sha256(raw).hexdigest()


def validate_config(cfg: dict[str, Any]) -> None:
    for section in (
        "project",
        "paths",
        "input",
        "resources",
        "sharding",
        "validation",
        "workflow",
        "site_filters",
        "genotype_filters",
        "analysis_profiles",
    ):
        if not isinstance(cfg.get(section), dict):
            raise ConfigError(f"Missing or invalid section: {section}")

    for key in REQUIRED_PATHS:
        if not cfg["paths"].get(key):
            raise ConfigError(f"paths.{key} is required")

    run_id = str(cfg["project"].get("run_id", ""))
    if not run_id or "/" in run_id or "\\" in run_id or run_id in {".", ".."}:
        raise ConfigError("project.run_id must be a non-empty directory-safe name")

    chromosomes = [str(x) for x in cfg["input"].get("chromosomes", [])]
    if not chromosomes or len(chromosomes) != len(set(chromosomes)):
        raise ConfigError("input.chromosomes must be a non-empty unique list")
    if int(cfg["input"].get("expected_sample_count", 0)) < 1:
        raise ConfigError("input.expected_sample_count must be positive")

    sharding = cfg["sharding"]
    if int(sharding.get("window_size_bp", 0)) < 1000000:
        raise ConfigError("sharding.window_size_bp must be at least 1,000,000")
    for key in (
        "max_parallel_imports",
        "max_parallel_genotypes",
        "max_parallel_gathers",
    ):
        if int(sharding.get(key, 0)) < 1:
            raise ConfigError(f"sharding.{key} must be positive")

    profiles = cfg["analysis_profiles"]
    if not profiles:
        raise ConfigError("At least one analysis profile is required")
    for name, profile in profiles.items():
        if not isinstance(profile, dict):
            raise ConfigError(f"analysis_profiles.{name} must be a mapping")
        maf = float(profile.get("minimum_MAF", -1))
        missing = float(profile.get("maximum_missing_fraction", -1))
        if not 0 <= maf <= 0.5:
            raise ConfigError(f"analysis_profiles.{name}.minimum_MAF must be in [0, 0.5]")
        if not 0 <= missing <= 1:
            raise ConfigError(
                f"analysis_profiles.{name}.maximum_missing_fraction must be in [0, 1]"
            )


def path_value(cfg: dict[str, Any], key: str) -> Path:
    return Path(str(cfg["paths"][key])).expanduser().resolve()
