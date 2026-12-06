from __future__ import annotations

import concurrent.futures
import datetime as dt
import gzip
import hashlib
import json
import platform
import re
import resource
import shlex
import shutil
import subprocess
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from .config import normalize_variant_type, path_value
from .utils import (
    CommandRunner,
    atomic_write_text,
    backup_existing,
    chromosome_label,
    ensure_executable,
    human_gib,
    md5_file,
    move_vcf_bundle,
    natural_key,
    partial_vcf,
    quote_command,
    remove_generated,
    sha256_file,
    write_json,
)

STAGES = (
    "prepare-reference",
    "preflight",
    "validate",
    "prepare-shards",
    "import",
    "genotype",
    "gather-chromosomes",
    "gather",
    "filter",
    "qc",
)


@dataclass
class Context:
    cfg: dict[str, Any]
    config_hash: str
    config_path: Path
    runner: CommandRunner
    matrix: dict[str, dict[str, Path]]
    force: bool = False

    def __post_init__(self) -> None:
        self.run_id = str(self.cfg["project"]["run_id"])
        self.input_dir = path_value(self.cfg, "input_dir")
        self.reference = path_value(self.cfg, "reference_fasta")
        self.output_dir = path_value(self.cfg, "output_root") / self.run_id
        self.work_dir = path_value(self.cfg, "work_root") / self.run_id
        self.tmp_dir = path_value(self.cfg, "tmp_root") / self.run_id
        self.vcf_dir = self.output_dir / "vcf"
        self.qc_dir = self.output_dir / "qc"
        self.report_dir = self.output_dir / "reports"
        self.state_dir = self.output_dir / ".state"
        self.map_dir = self.work_dir / "sample_maps"
        self.db_dir = self.work_dir / "genomicsdb"
        self.chromosomes = [str(x) for x in self.cfg["input"]["chromosomes"]]
        self.selected_shards: list[str] | None = None
        self.tools = {
            name: path_value(self.cfg, name)
            for name in ("gatk", "bcftools", "samtools", "bgzip", "tabix")
        }
        digest = hashlib.sha256()
        source_paths = sorted(Path(__file__).parent.glob("*.py"))
        source_paths.append(Path(__file__).parent.parent / "maizejoint.py")
        for source in source_paths:
            digest.update(source.name.encode("utf-8"))
            digest.update(source.read_bytes())
        self.workflow_hash = digest.hexdigest()
        for path in (
            self.output_dir,
            self.work_dir,
            self.tmp_dir,
            self.vcf_dir,
            self.qc_dir,
            self.report_dir,
            self.state_dir,
            self.map_dir,
            self.db_dir,
        ):
            path.mkdir(parents=True, exist_ok=True)

    @property
    def create_md5(self) -> bool:
        return bool(self.cfg["workflow"].get("create_md5", True))

    def marker(self, stage: str, chromosome: str | None = None) -> Path:
        suffix = f".{chromosome}" if chromosome else ""
        return self.state_dir / f"{stage}{suffix}.done.json"

    def is_done(
        self, stage: str, outputs: list[Path], chromosome: str | None = None
    ) -> bool:
        marker = self.marker(stage, chromosome)
        if not marker.is_file() or not all(path.exists() for path in outputs):
            return False
        try:
            state = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return False
        return (
            state.get("config_sha256") == self.config_hash
            and state.get("workflow_sha256") == self.workflow_hash
        )

    def mark_done(
        self, stage: str, outputs: list[Path], chromosome: str | None = None
    ) -> None:
        if self.runner.dry_run:
            return
        missing = [str(path) for path in outputs if not path.exists()]
        if missing:
            raise RuntimeError(f"Cannot complete {stage}; missing outputs: {', '.join(missing)}")
        write_json(
            self.marker(stage, chromosome),
            {
                "stage": stage,
                "chromosome": chromosome,
                "completed_at": dt.datetime.now().isoformat(timespec="seconds"),
                "config_sha256": self.config_hash,
                "workflow_sha256": self.workflow_hash,
                "outputs": [str(path) for path in outputs],
            },
        )

    def require_done(self, stage: str, chromosome: str | None = None) -> None:
        if self.runner.dry_run:
            return
        marker = self.marker(stage, chromosome)
        valid = False
        if marker.is_file():
            try:
                state = json.loads(marker.read_text(encoding="utf-8"))
                valid = (
                    state.get("config_sha256") == self.config_hash
                    and state.get("workflow_sha256") == self.workflow_hash
                    and all(Path(p).exists() for p in state.get("outputs", []))
                )
            except (OSError, json.JSONDecodeError):
                valid = False
        if not valid:
            suffix = f" for chromosome {chromosome}" if chromosome else ""
            raise RuntimeError(
                f"Required stage '{stage}'{suffix} is absent or stale"
            )

    def prepare_output(self, path: Path) -> None:
        related = [
            path,
            Path(str(path) + ".tbi"),
            Path(str(path) + ".csi"),
            Path(str(path) + ".md5"),
        ]
        existing = [item for item in related if item.exists()]
        if not existing:
            return
        if not (self.force or self.cfg["workflow"].get("overwrite", False)):
            raise RuntimeError(
                f"Output exists without a valid completion marker: {path}"
            )
        for item in existing:
            backup = backup_existing(item)
            self.runner.log(f"BACKUP {item} -> {backup}")


def dict_path(reference: Path) -> Path:
    if reference.suffix.lower() in {".fa", ".fna", ".fasta"}:
        return reference.with_suffix(".dict")
    return Path(str(reference) + ".dict")


def java_options(heap_gib: int, tmp_dir: Path) -> str:
    options = f"-XX:ActiveProcessorCount=2 -Xms512m -Xmx{heap_gib}g"
    # The GATK launcher splits this argument on whitespace.
    if not any(char.isspace() for char in str(tmp_dir)):
        options += f" -Djava.io.tmpdir={tmp_dir}"
    return options


def require_working_space(ctx: Context, label: str) -> None:
    free = shutil.disk_usage(path_value(ctx.cfg, "output_root")).free
    minimum = int(
        float(
            ctx.cfg["resources"]["abort_below_free_gib_during_run"]
        )
        * 1024**3
    )
    ctx.runner.log(f"DISK {label} free={human_gib(free)}")
    if free < minimum:
        raise RuntimeError(
            f"Refusing {label}: free space {human_gib(free)} is below "
            f"the configured emergency floor {human_gib(minimum)}"
        )


def read_vcf_header(
    path: Path,
) -> tuple[str, dict[str, int], int | None]:
    contigs: dict[str, int] = {}
    ploidy: int | None = None
    pattern = re.compile(r"^##contig=<ID=([^,>]+).*?length=([0-9]+)")
    ploidy_pattern = re.compile(r"--sample-ploidy\s+([0-9]+)")
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith("##contig="):
                    match = pattern.match(line)
                    if match:
                        contigs[match.group(1)] = int(match.group(2))
                elif (
                    line.startswith("##GATKCommandLine=")
                    and "ID=HaplotypeCaller" in line
                ):
                    match = ploidy_pattern.search(line)
                    if match:
                        ploidy = int(match.group(1))
                elif line.startswith("#CHROM"):
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != 10:
                        raise RuntimeError(
                            f"Expected one sample in {path}; found {max(0, len(fields)-9)}"
                        )
                    return fields[9], contigs, ploidy
    except (OSError, EOFError) as exc:
        raise RuntimeError(f"Cannot read BGZF/VCF header {path}: {exc}") from exc
    raise RuntimeError(f"Missing #CHROM header in {path}")


def read_fai(path: Path) -> dict[str, int]:
    result: dict[str, int] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) >= 2:
            result[fields[0]] = int(fields[1])
    return result


def prepare_reference(ctx: Context, _: list[str]) -> None:
    if not ctx.reference.is_file():
        raise RuntimeError(f"Reference FASTA does not exist: {ctx.reference}")
    for label, path in ctx.tools.items():
        ensure_executable(path, label)
    fai = Path(str(ctx.reference) + ".fai")
    dictionary = dict_path(ctx.reference)
    if ctx.is_done("prepare-reference", [fai, dictionary]):
        ctx.runner.log("SKIP prepare-reference")
        return
    if not fai.exists():
        temporary = fai.with_name(f"{fai.name}.{uuid.uuid4().hex}.partial")
        ctx.runner.run(
            [
                ctx.tools["samtools"],
                "faidx",
                "--fai-idx",
                temporary,
                ctx.reference,
            ]
        )
        if not ctx.runner.dry_run:
            temporary.replace(fai)
    if not dictionary.exists():
        temporary = dictionary.with_name(
            dictionary.stem + f".{uuid.uuid4().hex}.partial" + dictionary.suffix
        )
        ctx.runner.run(
            [
                ctx.tools["gatk"],
                "--java-options",
                java_options(
                    int(ctx.cfg["resources"]["utility_java_heap_gib"]), ctx.tmp_dir
                ),
                "CreateSequenceDictionary",
                "-R",
                ctx.reference,
                "-O",
                temporary,
            ]
        )
        if not ctx.runner.dry_run:
            temporary.replace(dictionary)
    if not ctx.runner.dry_run:
        lengths = read_fai(fai)
        missing = [chrom for chrom in ctx.chromosomes if chrom not in lengths]
        if missing:
            raise RuntimeError(
                f"Reference lacks configured chromosomes: {', '.join(missing)}"
            )
    ctx.mark_done("prepare-reference", [fai, dictionary])


def preflight(ctx: Context, _: list[str]) -> None:
    ctx.require_done("prepare-reference")
    manifest = ctx.report_dir / "gvcf_manifest.tsv"
    sample_order = ctx.report_dir / "sample_order.txt"
    provenance = ctx.report_dir / "software_provenance.txt"
    maps = [
        ctx.map_dir / f"{chromosome_label(chrom)}.sample_map.tsv"
        for chrom in ctx.chromosomes
    ]
    outputs = [manifest, sample_order, provenance, *maps]
    if ctx.is_done("preflight", outputs):
        ctx.runner.log("SKIP preflight")
        return

    matrix = ctx.matrix
    expected = int(ctx.cfg["input"]["expected_sample_count"])
    if len(matrix) != expected:
        raise RuntimeError(f"Expected {expected} samples, found {len(matrix)}")

    fai = read_fai(Path(str(ctx.reference) + ".fai"))
    samples = sorted(matrix, key=natural_key)
    rows = [
        "sample\tchromosome\tgvcf\tindex\tgvcf_bytes\tindex_bytes"
        "\theader_sample\tdeclared_ploidy"
    ]
    failures: list[str] = []
    counted = set()
    total_size = 0
    expected_ploidy = int(ctx.cfg["input"]["expected_ploidy"])
    for sample in samples:
        missing = [
            chrom for chrom in ctx.chromosomes if chrom not in matrix[sample]
        ]
        if missing:
            failures.append(f"{sample}: missing {','.join(missing)}")
            continue
        for chromosome in ctx.chromosomes:
            gvcf = matrix[sample][chromosome]
            index = Path(
                str(gvcf) + str(ctx.cfg["input"]["index_suffix"])
            )
            if not index.is_file() or index.stat().st_size == 0:
                failures.append(f"{gvcf.name}: missing or empty index")
                continue
            header_sample, contigs, declared_ploidy = read_vcf_header(gvcf)
            if header_sample != sample:
                failures.append(
                    f"{gvcf.name}: header sample {header_sample} != {sample}"
                )
            if declared_ploidy is not None and declared_ploidy != expected_ploidy:
                failures.append(
                    f"{gvcf.name}: declared ploidy {declared_ploidy} "
                    f"!= expected {expected_ploidy}"
                )
            if contigs.get(chromosome) != fai.get(chromosome):
                failures.append(
                    f"{gvcf.name}: chr{chromosome} length "
                    f"{contigs.get(chromosome)} != {fai.get(chromosome)}"
                )
            size = gvcf.stat().st_size
            if gvcf not in counted:
                total_size += size
                counted.add(gvcf)
            rows.append(
                f"{sample}\t{chromosome}\t{gvcf}\t{index}\t{size}\t"
                f"{index.stat().st_size}\t{header_sample}\t{declared_ploidy}"
            )
    if failures:
        report = ctx.report_dir / "preflight_failures.txt"
        atomic_write_text(report, "\n".join(failures) + "\n")
        raise RuntimeError(
            f"Preflight found {len(failures)} error(s); see {report}"
        )

    free = shutil.disk_usage(path_value(ctx.cfg, "output_root")).free
    minimum = int(
        float(ctx.cfg["resources"]["minimum_free_gib"]) * 1024**3
    )
    fraction = float(
        ctx.cfg["resources"]["minimum_free_fraction_of_input"]
    )
    required = max(minimum, int(total_size * fraction))
    if free < required:
        raise RuntimeError(
            f"Free space {human_gib(free)} is below required "
            f"{human_gib(required)}"
        )

    atomic_write_text(manifest, "\n".join(rows) + "\n")
    atomic_write_text(sample_order, "\n".join(samples) + "\n")
    version_commands = (
        ("gatk", [ctx.tools["gatk"], "--version"]),
        ("bcftools", [ctx.tools["bcftools"], "--version"]),
        ("samtools", [ctx.tools["samtools"], "--version"]),
        ("bgzip", [ctx.tools["bgzip"], "--version"]),
    )
    version_lines = [
        f"pipeline_version={ctx.cfg['project']['version']}",
        f"workflow_sha256={ctx.workflow_hash}",
        f"config_sha256={ctx.config_hash}",
        f"python={platform.python_version()}",
        f"platform={platform.platform()}",
    ]
    for name, command in version_commands:
        text = ctx.runner.capture(command).strip().replace("\n", " | ")
        version_lines.append(f"{name}={text}")
    atomic_write_text(provenance, "\n".join(version_lines) + "\n")
    for chromosome in ctx.chromosomes:
        lines = [
            f"{sample}\t{matrix[sample][chromosome]}" for sample in samples
        ]
        atomic_write_text(
            ctx.map_dir / f"{chromosome_label(chromosome)}.sample_map.tsv",
            "\n".join(lines) + "\n",
        )
    write_json(
        ctx.report_dir / "preflight_summary.json",
        {
            "samples": len(samples),
            "chromosomes": len(ctx.chromosomes),
            "gvcfs": len(counted),
            "input_size_bytes": total_size,
            "free_space_bytes": free,
            "required_free_bytes": required,
            "reference": str(ctx.reference),
            "config_sha256": ctx.config_hash,
            "workflow_sha256": ctx.workflow_hash,
        },
    )
    ctx.runner.log(
        f"PREFLIGHT OK samples={len(samples)} "
        f"gVCFs={len(counted)} "
        f"input={human_gib(total_size)} free={human_gib(free)}"
    )
    ctx.mark_done("preflight", outputs)


def gatk_validation_command(ctx: Context, gvcf: Path) -> list[object]:
    command: list[object] = [
        ctx.tools["gatk"],
        "--java-options",
        java_options(
            int(ctx.cfg["resources"]["utility_java_heap_gib"]), ctx.tmp_dir
        ),
        "ValidateVariants",
        "-R",
        ctx.reference,
        "-V",
        gvcf,
        "-gvcf",
    ]
    for exclusion in ctx.cfg["validation"].get(
        "gatk_validation_exclusions", []
    ):
        command.extend(["--validation-type-to-exclude", exclusion])
    return command


def validate_inputs(ctx: Context, _: list[str]) -> None:
    ctx.require_done("preflight")
    report = ctx.report_dir / "validation.tsv"
    progress = ctx.report_dir / "validation.progress.tsv"
    if ctx.is_done("validate", [report]):
        ctx.runner.log("SKIP validate")
        return
    manifest = ctx.report_dir / "gvcf_manifest.tsv"
    paths = [
        Path(line.split("\t")[2])
        for line in manifest.read_text(encoding="utf-8").splitlines()[1:]
    ]
    paths = list(dict.fromkeys(paths))
    checks: list[tuple[str, Callable[[Path], list[object]]]] = []
    if ctx.cfg["validation"].get("test_bgzip_stream", True):
        checks.append(
            ("bgzip", lambda path: [ctx.tools["bgzip"], "-t", path])
        )
    if ctx.cfg["validation"].get("test_tabix_index", True):
        checks.append(
            (
                "index",
                lambda path: [ctx.tools["tabix"], "-l", path],
            )
        )
    if ctx.cfg["validation"].get("gatk_validate_variants", False):
        checks.append(
            ("gatk", lambda path: gatk_validation_command(ctx, path))
        )
    if not checks:
        raise RuntimeError("No validation checks are enabled in Config.yml")
    if ctx.runner.dry_run:
        for name, builder in checks:
            ctx.runner.log(
                f"DRY-RUN validate {name}: "
                f"{quote_command(builder(paths[0]))} (x {len(paths)})"
            )
        return

    def run_one(
        path: Path, name: str, command: list[object]
    ) -> tuple[str, str, str, str]:
        process = subprocess.run(
            [str(x) for x in command],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        message = (process.stderr or process.stdout).strip()
        message = message.replace("\t", " ").replace("\n", " | ")[-1000:]
        status = "PASS" if process.returncode == 0 else "FAIL"
        return str(path), name, status, message

    completed: dict[tuple[str, str], tuple[str, str, str, str]] = {}
    if progress.is_file():
        for line in progress.read_text(
            encoding="utf-8", errors="replace"
        ).splitlines()[1:]:
            fields = line.split("\t", 3)
            if len(fields) == 4:
                completed[(fields[0], fields[1])] = tuple(fields)  # type: ignore[assignment]
    tasks = [
        (path, name, builder(path))
        for path in paths
        for name, builder in checks
        if completed.get((str(path), name), ("", "", "", ""))[2]
        != "PASS"
    ]
    ctx.runner.log(
        f"VALIDATE resume_pass={len(completed) - sum(1 for x in completed.values() if x[2] != 'PASS')} "
        f"remaining={len(tasks)} total={len(paths) * len(checks)}"
    )
    workers = int(ctx.cfg["resources"].get("validation_workers", 1))
    if not progress.exists():
        atomic_write_text(
            progress, "gvcf\tcheck\tstatus\tmessage\n"
        )
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=workers
    ) as pool:
        futures = [
            pool.submit(run_one, path, name, command)
            for path, name, command in tasks
        ]
        with progress.open("a", encoding="utf-8") as progress_handle:
            for index, future in enumerate(
                concurrent.futures.as_completed(futures), 1
            ):
                result = future.result()
                completed[(result[0], result[1])] = result
                progress_handle.write("\t".join(result) + "\n")
                progress_handle.flush()
                if index % 250 == 0:
                    ctx.runner.log(
                        f"VALIDATE {index}/{len(futures)} new checks complete"
                    )
    expected_keys = {
        (str(path), name) for path in paths for name, _ in checks
    }
    absent = expected_keys.difference(completed)
    failures = [
        result for key, result in completed.items()
        if key in expected_keys and result[2] != "PASS"
    ]
    rows = ["gvcf\tcheck\tstatus\tmessage"]
    rows.extend(
        "\t".join(completed[key]) for key in sorted(expected_keys)
        if key in completed
    )
    atomic_write_text(report, "\n".join(rows) + "\n")
    if absent or failures:
        if absent:
            ctx.runner.log(
                f"VALIDATE missing {len(absent)} expected check result(s)"
            )
        if failures:
            ctx.runner.log(
                f"VALIDATE failed {len(failures)} check(s)"
            )
        raise RuntimeError(
            "Input validation is incomplete or failed; "
            f"see {report} and {progress}"
        )
    ctx.mark_done("validate", [report])


def gather(ctx: Context, _: list[str]) -> None:
    for chromosome in ctx.chromosomes:
        ctx.require_done("gather-chromosomes", chromosome)
    output = ctx.vcf_dir / f"{ctx.run_id}.raw.vcf.gz"
    required = [output, Path(str(output) + ".tbi")]
    if ctx.is_done("gather", required):
        ctx.runner.log("SKIP gather")
        return
    ctx.prepare_output(output)
    temporary = partial_vcf(output)
    command: list[object] = [
        ctx.tools["gatk"],
        "--java-options",
        java_options(
            int(ctx.cfg["resources"]["utility_java_heap_gib"]),
            ctx.tmp_dir,
        ),
        "GatherVcfs",
    ]
    for chromosome in ctx.chromosomes:
        command.extend(
            ["-I", ctx.vcf_dir / f"{chromosome_label(chromosome)}.raw.vcf.gz"]
        )
    command.extend(
        [
            "-O",
            temporary,
            "--CREATE_INDEX",
            "true",
            "--CREATE_MD5_FILE",
            str(ctx.create_md5).lower(),
        ]
    )
    ctx.runner.run(command)
    if not ctx.runner.dry_run:
        move_vcf_bundle(temporary, output, ctx.create_md5)
    if not Path(str(output) + ".tbi").exists():
        index_vcf(ctx, output)
    ctx.mark_done("gather", required)


def comparison(field: str, operator: str, value: float) -> str:
    if field == "QUAL":
        return f"QUAL{operator}{value}"
    return (
        f'(INFO/{field}!="." && INFO/{field}{operator}{value})'
    )


def site_filter_expression(cfg: dict[str, Any]) -> str:
    snp = cfg["site_filters"]["snp"]
    indel = cfg["site_filters"]["indel"]
    snp_parts = [
        comparison("QUAL", "<", float(snp["QUAL_min"])),
        comparison("QD", "<", float(snp["QD_min"])),
        comparison("FS", ">", float(snp["FS_max"])),
        comparison("SOR", ">", float(snp["SOR_max"])),
        comparison("MQ", "<", float(snp["MQ_min"])),
        comparison(
            "MQRankSum", "<", float(snp["MQRankSum_min"])
        ),
        comparison(
            "ReadPosRankSum",
            "<",
            float(snp["ReadPosRankSum_min"]),
        ),
    ]
    indel_parts = [
        comparison("QUAL", "<", float(indel["QUAL_min"])),
        comparison("QD", "<", float(indel["QD_min"])),
        comparison("FS", ">", float(indel["FS_max"])),
        comparison("SOR", ">", float(indel["SOR_max"])),
        comparison(
            "ReadPosRankSum",
            "<",
            float(indel["ReadPosRankSum_min"]),
        ),
    ]
    return (
        '((TYPE~"snp") && (' + " || ".join(snp_parts) + ")) || "
        '((TYPE~"indel") && (' + " || ".join(indel_parts) + "))"
    )


def index_vcf(ctx: Context, path: Path) -> None:
    ctx.runner.run(
        [ctx.tools["bcftools"], "index", "--tbi", "--force", path]
    )


def profile_output_path(
    ctx: Context, name: str, profile: dict[str, Any]
) -> Path:
    variant_type = normalize_variant_type(profile.get("variant_type", "snps"))
    biallelic_only = bool(profile.get("biallelic_only", True))
    vlabel = variant_type.replace(",", "_")
    tag = f"biallelic_{vlabel}" if biallelic_only else vlabel
    return ctx.vcf_dir / f"{ctx.run_id}.{name}.{tag}.vcf.gz"


def _clean_partial_vcf(temporary: Path) -> None:
    for candidate in (
        temporary,
        Path(str(temporary) + ".tbi"),
        Path(str(temporary) + ".csi"),
        Path(str(temporary) + ".md5"),
    ):
        remove_generated(candidate)


def _ensure_vcf_sidecars(
    ctx: Context, path: Path, *, create_md5: bool
) -> None:
    if ctx.runner.dry_run:
        return
    tbi = Path(str(path) + ".tbi")
    if not tbi.is_file() or tbi.stat().st_mtime_ns < path.stat().st_mtime_ns:
        index_vcf(ctx, path)
    md5 = Path(str(path) + ".md5")
    if create_md5 and (
        not md5.is_file() or md5.stat().st_mtime_ns < path.stat().st_mtime_ns
    ):
        atomic_write_text(md5, md5_file(path) + "  " + path.name + "\n")


def _finalize_vcf(
    ctx: Context, temporary: Path, final: Path, *, create_md5: bool
) -> None:
    if ctx.runner.dry_run:
        return
    index_vcf(ctx, temporary)
    move_vcf_bundle(temporary, final, create_md5)


def filter_outputs(ctx: Context, _: list[str]) -> None:
    ctx.require_done("gather")
    raw = ctx.vcf_dir / f"{ctx.run_id}.raw.vcf.gz"
    normalized = ctx.vcf_dir / f"{ctx.run_id}.normalized.vcf.gz"
    hardfiltered = (
        ctx.vcf_dir / f"{ctx.run_id}.hardfiltered.vcf.gz"
    )
    masked = ctx.vcf_dir / f"{ctx.run_id}.masked.vcf.gz"
    profiles = {
        name: profile
        for name, profile in ctx.cfg["analysis_profiles"].items()
        if profile.get("enabled", True)
    }
    profile_outputs = {
        name: profile_output_path(ctx, name, profile)
        for name, profile in profiles.items()
    }
    expected = [
        hardfiltered,
        Path(str(hardfiltered) + ".tbi"),
    ]
    for output in profile_outputs.values():
        expected.extend([output, Path(str(output) + ".tbi")])
    if ctx.is_done("filter", expected):
        ctx.runner.log("SKIP filter")
        return
    require_working_space(ctx, "VCF normalization/filtering")

    keep_normalized = bool(
        ctx.cfg["workflow"].get("keep_normalized_vcf", True)
    )
    keep_masked = bool(
        ctx.cfg["workflow"].get("keep_masked_vcf", False)
    )
    overwrite_existing = ctx.force or bool(
        ctx.cfg["workflow"].get("overwrite", False)
    )
    if overwrite_existing:
        for target in (normalized, hardfiltered, masked, *profile_outputs.values()):
            ctx.prepare_output(target)

    if normalized.exists():
        ctx.runner.log(f"REUSE {normalized}")
        _ensure_vcf_sidecars(
            ctx, normalized, create_md5=ctx.create_md5 and keep_normalized
        )
    else:
        norm_tmp = partial_vcf(normalized)
        _clean_partial_vcf(norm_tmp)
        # Left-align and normalize alleles against the reference WITHOUT '-m -any'.
        # Splitting multiallelic or spanning-deletion ('*') sites with '-m -any'
        # recodes deleted ('2/2') or alternate-allele genotypes as '0/0' (hom-ref)
        # and lets split multiallelic coordinates pass '-m2 -M2 -v snps'.
        ctx.runner.run(
            [
                ctx.tools["bcftools"],
                "norm",
                "-f",
                ctx.reference,
                "-Oz",
                "-o",
                norm_tmp,
                raw,
            ]
        )
        _finalize_vcf(
            ctx,
            norm_tmp,
            normalized,
            create_md5=ctx.create_md5 and keep_normalized,
        )

    if hardfiltered.exists():
        ctx.runner.log(f"REUSE {hardfiltered}")
        _ensure_vcf_sidecars(ctx, hardfiltered, create_md5=ctx.create_md5)
    else:
        hard_tmp = partial_vcf(hardfiltered)
        _clean_partial_vcf(hard_tmp)
        if ctx.cfg["site_filters"].get("enabled", True):
            ctx.runner.run(
                [
                    ctx.tools["bcftools"],
                    "filter",
                    "--soft-filter",
                    "HARD_FILTER",
                    "--exclude",
                    site_filter_expression(ctx.cfg),
                    "-Oz",
                    "-o",
                    hard_tmp,
                    normalized,
                ]
            )
        else:
            ctx.runner.run(
                [
                    ctx.tools["bcftools"],
                    "view",
                    "-Oz",
                    "-o",
                    hard_tmp,
                    normalized,
                ]
            )
        _finalize_vcf(
            ctx, hard_tmp, hardfiltered, create_md5=ctx.create_md5
        )

    gq = int(ctx.cfg["genotype_filters"]["minimum_GQ"])
    dp = int(ctx.cfg["genotype_filters"]["minimum_DP"])
    need_masked = keep_masked or any(
        not output.exists() for output in profile_outputs.values()
    )
    if need_masked:
        if masked.exists():
            ctx.runner.log(f"REUSE {masked}")
            _ensure_vcf_sidecars(
                ctx, masked, create_md5=ctx.create_md5 and keep_masked
            )
        else:
            masked_tmp = partial_vcf(masked)
            _clean_partial_vcf(masked_tmp)
            # 注意：绝不要用双竖线 "||" 连接 FORMAT 字段条件（在 bcftools 中 "||" 为位点级或，
            # 任一样本命中即整位点全部样本置为缺失）；单竖线 "|" 才是样本内逻辑或，可在单次
            # +setGT 进程中同时掩码低质量与缺失型 GQ="." / DP="."，避免二次流式编解码。
            mask_clauses: list[str] = []
            if gq > 0:
                mask_clauses.append(f'FMT/GQ<{gq} | FMT/GQ="."')
            if dp > 0:
                mask_clauses.append(f'FMT/DP<{dp} | FMT/DP="."')
            if mask_clauses:
                ctx.runner.run(
                    [
                        ctx.tools["bcftools"],
                        "+setGT",
                        hardfiltered,
                        "-Oz",
                        "-o",
                        masked_tmp,
                        "--",
                        "-t",
                        "q",
                        "-n",
                        ".",
                        "-i",
                        " | ".join(mask_clauses),
                    ]
                )
            else:
                ctx.runner.run(
                    [
                        ctx.tools["bcftools"],
                        "view",
                        "-Oz",
                        "-o",
                        masked_tmp,
                        hardfiltered,
                    ]
                )
            _finalize_vcf(
                ctx,
                masked_tmp,
                masked,
                create_md5=ctx.create_md5 and keep_masked,
            )

    for name, profile in profiles.items():
        output = profile_outputs[name]
        if output.exists():
            ctx.runner.log(f"REUSE {output}")
            _ensure_vcf_sidecars(ctx, output, create_md5=ctx.create_md5)
            continue
        temporary = partial_vcf(output)
        _clean_partial_vcf(temporary)
        variant_type = normalize_variant_type(
            profile.get("variant_type", "snps")
        )
        biallelic_only = bool(profile.get("biallelic_only", True))
        maf = float(profile["minimum_MAF"])
        missing = float(profile["maximum_missing_fraction"])
        fill = (
            f"{shlex.quote(str(ctx.tools['bcftools']))} "
            f"+fill-tags {shlex.quote(str(masked))} -Ou -- "
            "-t MAF,F_MISSING"
        )
        expr_parts: list[str] = []
        if biallelic_only:
            expr_parts.append('ALT!="*"')
        expr_parts.extend(
            [f"INFO/MAF>={maf}", f"INFO/F_MISSING<={missing}"]
        )
        expression = " && ".join(expr_parts)
        view_flags = ["-f PASS"]
        if biallelic_only:
            view_flags.append("-m2 -M2")
        if variant_type != "all":
            view_flags.append(f"-v {shlex.quote(variant_type)}")
        view = (
            f"{shlex.quote(str(ctx.tools['bcftools']))} view "
            f"{' '.join(view_flags)} "
            f"-i {shlex.quote(expression)} -Oz "
            f"-o {shlex.quote(str(temporary))}"
        )
        ctx.runner.run_shell(f"{fill} | {view}")
        _finalize_vcf(
            ctx, temporary, output, create_md5=ctx.create_md5
        )

    if not ctx.runner.dry_run:
        if not keep_normalized:
            for path in (
                normalized,
                Path(str(normalized) + ".tbi"),
                Path(str(normalized) + ".md5"),
            ):
                remove_generated(path)
        if not keep_masked:
            for path in (
                masked,
                Path(str(masked) + ".tbi"),
                Path(str(masked) + ".md5"),
            ):
                remove_generated(path)
    ctx.mark_done("filter", expected)


def qc(ctx: Context, _: list[str]) -> None:
    ctx.require_done("filter")
    summary = ctx.qc_dir / "final_qc_summary.tsv"
    checksum = ctx.qc_dir / "checksums.sha256"
    if ctx.is_done("qc", [summary, checksum]):
        ctx.runner.log("SKIP qc")
        return
    outputs = [
        ctx.vcf_dir / f"{ctx.run_id}.raw.vcf.gz",
        ctx.vcf_dir / f"{ctx.run_id}.hardfiltered.vcf.gz",
    ]
    outputs.extend(
        profile_output_path(ctx, name, profile)
        for name, profile in ctx.cfg["analysis_profiles"].items()
        if profile.get("enabled", True)
    )
    expected_samples = int(
        ctx.cfg["input"]["expected_sample_count"]
    )
    # qc 阶段要对 raw(约 385 GB) 与 hardfiltered(约 257 GB) 各做一次全量
    # bcftools stats，串行执行需要十几小时。各文件之间彼此独立，故改为多文件
    # 并行（文件内部仍用 --threads 并行解压）；输出内容与行序保持完全不变。
    workers = max(
        1, int(ctx.cfg.get("resources", {}).get("qc_workers", 4))
    )
    threads = max(
        1, int(ctx.cfg.get("resources", {}).get("qc_threads", 4))
    )

    if ctx.runner.dry_run:
        for output in outputs:
            ctx.runner.log(f"DRY-RUN QC {output}")
        ctx.mark_done("qc", [summary, checksum])
        return

    def inspect_output(output: Path) -> tuple[str, list[str]]:
        stats = ctx.qc_dir / f"{output.name}.bcftools_stats.txt"
        sample_names = ctx.runner.capture(
            [ctx.tools["bcftools"], "query", "-l", output]
        ).splitlines()
        if len(sample_names) != expected_samples or set(sample_names) != set(ctx.matrix):
            raise RuntimeError(
                f"{output}: expected {expected_samples} samples, "
                f"found {len(sample_names)}; verify sample identities"
            )
        stats_text = ctx.runner.capture(
            [
                ctx.tools["bcftools"],
                "stats",
                "--threads",
                str(threads),
                output,
            ]
        )
        records = ""
        for line in stats_text.splitlines():
            fields = line.split("\t")
            if (
                len(fields) >= 4
                and fields[0] == "SN"
                and fields[2] == "number of records:"
            ):
                records = fields[3]
                break
        if not records.isdigit():
            raise RuntimeError(
                f"Cannot obtain record count from bcftools stats: {output}"
            )
        atomic_write_text(stats, stats_text)
        entries = [f"{sha256_file(output)}  {output.name}"]
        index = Path(str(output) + ".tbi")
        if index.exists():
            entries.append(f"{sha256_file(index)}  {index.name}")
        return (
            f"{output}\t{len(sample_names)}\t{records}\t{stats}",
            entries,
        )

    rows = ["file\tsamples\trecords\tstats_file"]
    checksums: list[str] = []
    ctx.runner.log(
        f"QC parallel files={len(outputs)} workers={workers} "
        f"threads_per_file={threads}"
    )
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=workers
    ) as pool:
        for row, entries in pool.map(inspect_output, outputs):
            rows.append(row)
            checksums.extend(entries)
    atomic_write_text(summary, "\n".join(rows) + "\n")
    atomic_write_text(checksum, "\n".join(checksums) + "\n")
    ctx.mark_done("qc", [summary, checksum])


from .sharded import (  # noqa: E402
    gather_chromosomes,
    genotype_shards,
    import_shards,
    prepare_shards,
)


STAGE_FUNCTIONS: dict[
    str, Callable[[Context, list[str]], None]
] = {
    "prepare-reference": prepare_reference,
    "preflight": preflight,
    "validate": validate_inputs,
    "prepare-shards": prepare_shards,
    "import": import_shards,
    "genotype": genotype_shards,
    "gather-chromosomes": gather_chromosomes,
    "gather": gather,
    "filter": filter_outputs,
    "qc": qc,
}


def set_open_file_limit(ctx: Context) -> None:
    requested = int(
        ctx.cfg["resources"].get("max_open_files", 65536)
    )
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    target = min(requested, hard)
    if soft < target:
        resource.setrlimit(resource.RLIMIT_NOFILE, (target, hard))
    current = resource.getrlimit(resource.RLIMIT_NOFILE)
    ctx.runner.log(
        f"RLIMIT_NOFILE soft={current[0]} hard={current[1]}"
    )


def run_stages(
    ctx: Context, selected: str, chromosomes: list[str]
) -> None:
    set_open_file_limit(ctx)
    stages = list(STAGES) if selected == "all" else [selected]
    for stage in stages:
        ctx.runner.log(f"STAGE START {stage}")
        STAGE_FUNCTIONS[stage](ctx, chromosomes)
        ctx.runner.log(f"STAGE END {stage}")
