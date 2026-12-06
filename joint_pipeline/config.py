from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

import yaml

VALID_VARIANT_TYPES = frozenset({"snps", "indels", "mnps", "other"})


class ConfigError(ValueError):
    pass


def normalize_variant_type(value: Any) -> str:
    raw = str("snps" if value is None else value).strip().lower()
    if raw == "all":
        return "all"
    tokens = [part.strip() for part in raw.split(",") if part.strip()]
    if not tokens or any(token not in VALID_VARIANT_TYPES for token in tokens):
        raise ConfigError(
            f"Invalid variant_type {value!r}; expected 'all' or comma-separated {sorted(VALID_VARIANT_TYPES)}"
        )
    return ",".join(dict.fromkeys(tokens))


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


def scientific_config_hash(cfg: dict[str, Any]) -> str:
    """Hash only settings that affect scientific outputs or stage validity.

    Runtime resource budgets, tool executable paths, retry flags and intermediate
    retention settings are intentionally excluded so interrupted runs can adjust
    operational limits and resume without invalidating completed stages.
    """
    inp = cfg.get("input") if isinstance(cfg.get("input"), dict) else {}
    sharding = cfg.get("sharding") if isinstance(cfg.get("sharding"), dict) else {}
    workflow = cfg.get("workflow") if isinstance(cfg.get("workflow"), dict) else {}
    scientific = {
        "input": {
            "index_suffix": str(inp.get("index_suffix", ".tbi")),
            "expected_ploidy": int(inp.get("expected_ploidy", 2)),
        },
        "sharding": {
            "window_size_bp": sharding.get("window_size_bp"),
        },
        "validation": cfg.get("validation"),
        "workflow": {
            "include_non_variant_sites": bool(
                workflow.get("include_non_variant_sites", False)
            ),
        },
        "site_filters": cfg.get("site_filters"),
        "genotype_filters": cfg.get("genotype_filters"),
        "analysis_profiles": cfg.get("analysis_profiles"),
    }
    encoded = json.dumps(scientific, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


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
    try:
        digest = scientific_config_hash(cfg)
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"Invalid configuration values in {path}: {exc}") from exc
    return cfg, digest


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
    index_suffix = str(cfg["input"].get("index_suffix", ".tbi"))
    if index_suffix not in {".tbi", ".csi"}:
        raise ConfigError("input.index_suffix must be '.tbi' or '.csi'")

    resources = cfg["resources"]
    for key in (
        "minimum_free_gib",
        "minimum_free_fraction_of_input",
        "abort_below_free_gib_during_run",
    ):
        if float(resources.get(key, 0)) < 0:
            raise ConfigError(f"resources.{key} must be non-negative")
    for key in (
        "max_open_files",
        "genomicsdb_java_heap_gib",
        "genotype_java_heap_gib",
        "utility_java_heap_gib",
        "genomicsdb_reader_threads",
        "genomicsdb_batch_size",
        "validation_workers",
        "qc_workers",
        "qc_threads",
    ):
        if key in resources and int(resources[key]) < 1:
            raise ConfigError(f"resources.{key} must be positive")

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

    genotype_filters = cfg["genotype_filters"]
    for key in ("minimum_GQ", "minimum_DP"):
        if int(genotype_filters.get(key, -1)) < 0:
            raise ConfigError(f"genotype_filters.{key} must be non-negative")

    profiles = cfg["analysis_profiles"]
    if not profiles:
        raise ConfigError("At least one analysis profile is required")
    for name, profile in profiles.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", str(name)):
            raise ConfigError(f"Invalid analysis profile name: {name!r}")
        if not isinstance(profile, dict):
            raise ConfigError(f"analysis_profiles.{name} must be a mapping")
        normalize_variant_type(profile.get("variant_type", "snps"))
        if not isinstance(profile.get("biallelic_only", True), bool):
            raise ConfigError(f"analysis_profiles.{name}.biallelic_only must be a boolean")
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
