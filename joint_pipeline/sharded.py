from __future__ import annotations

import concurrent.futures
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, TypeVar

from .resources import GIB, capacity
from .utils import (
    CommandRunner,
    atomic_write_text,
    backup_existing,
    chromosome_label,
    move_vcf_bundle,
    partial_vcf,
)


@dataclass(frozen=True)
class Shard:
    shard_id: str
    chromosome: str
    start: int
    end: int

    @property
    def interval(self) -> str:
        return f"{self.chromosome}:{self.start}-{self.end}"


def shard_manifest(ctx) -> Path:
    return ctx.report_dir / "shards.tsv"


def prepare_shards(ctx, _: list[str]) -> None:
    from .pipeline import read_fai

    output = shard_manifest(ctx)
    if ctx.is_done("prepare-shards", [output]):
        ctx.runner.log("SKIP prepare-shards")
        return
    lengths = read_fai(Path(str(ctx.reference) + ".fai"))
    window = int(ctx.cfg["sharding"]["window_size_bp"])
    rows = ["shard_id\tchromosome\tstart\tend\tlength"]
    total = 0
    for chromosome in ctx.chromosomes:
        length = lengths.get(chromosome)
        if not length:
            raise RuntimeError(f"Chromosome absent from FASTA index: {chromosome}")
        for start in range(1, length + 1, window):
            end = min(start + window - 1, length)
            label = f"chr{int(chromosome):02d}" if chromosome.isdecimal() else chromosome
            shard_id = f"{label}_{start:09d}_{end:09d}"
            rows.append(
                f"{shard_id}\t{chromosome}\t{start}\t{end}\t{end-start+1}"
            )
            total += 1
    atomic_write_text(output, "\n".join(rows) + "\n")
    ctx.runner.log(f"SHARDS prepared={total} window_bp={window}")
    ctx.mark_done("prepare-shards", [output])


def load_shards(
    ctx, chromosomes: list[str], *, respect_selection: bool = True
) -> list[Shard]:
    path = shard_manifest(ctx)
    if not path.is_file():
        raise RuntimeError(f"Shard manifest does not exist: {path}")
    all_shards: list[Shard] = []
    for line in path.read_text(encoding="utf-8").splitlines()[1:]:
        shard_id, chromosome, start, end, _ = line.split("\t")
        all_shards.append(Shard(shard_id, chromosome, int(start), int(end)))
    known = {item.shard_id for item in all_shards}
    selected_ids = set(getattr(ctx, "selected_shards", None) or [])
    unknown = selected_ids.difference(known)
    if unknown:
        raise RuntimeError(f"Unknown shard ID(s): {', '.join(sorted(unknown))}")
    return [
        item
        for item in all_shards
        if item.chromosome in chromosomes
        and (
            not respect_selection
            or not selected_ids
            or item.shard_id in selected_ids
        )
    ]


def _archive_incomplete(ctx, paths: Iterable[Path]) -> None:
    allow_archive = (
        ctx.force
        or bool(ctx.cfg["workflow"].get("overwrite", False))
        or bool(ctx.cfg["sharding"].get("archive_incomplete_on_retry", True))
    )
    for path in paths:
        if not path.exists():
            continue
        if not allow_archive:
            raise RuntimeError(f"Incomplete output exists: {path}; rerun with --force")
        backup = backup_existing(path)
        ctx.runner.log(f"ARCHIVE incomplete {path} -> {backup}")


T = TypeVar("T")


def _run_parallel(
    ctx,
    label: str,
    items: list[T],
    workers: int,
    function: Callable[[T], None],
    *,
    heap_gib: int | None = None,
) -> None:
    if not items:
        ctx.runner.log(f"{label}: no selected work")
        return
    required_heap = int(
        heap_gib
        if heap_gib is not None
        else ctx.cfg["resources"]["utility_java_heap_gib"]
    )

    def guarded(item):
        # Recheck at each dispatch because other workloads can start mid-run.
        _, free = capacity()
        if free < (required_heap + 2) * GIB:
            raise RuntimeError(
                f"Memory pressure before {label}: {free / GIB:.1f} GiB available "
                f"(need >= {required_heap + 2} GiB); resume after freeing memory"
            )
        function(item)

    workers = min(workers, len(items))
    stop_after_failure = bool(
        ctx.cfg["sharding"].get("stop_scheduling_after_failure", True)
    )
    ctx.runner.log(f"{label}: items={len(items)} parallel={workers}")
    failures: list[tuple[T, BaseException]] = []
    iterator = iter(items)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        active: dict[concurrent.futures.Future[None], T] = {}
        for _ in range(workers):
            try:
                item = next(iterator)
            except StopIteration:
                break
            active[pool.submit(guarded, item)] = item
        completed = 0
        while active:
            done, _ = concurrent.futures.wait(
                active, return_when=concurrent.futures.FIRST_COMPLETED
            )
            for future in done:
                item = active.pop(future)
                try:
                    future.result()
                except BaseException as exc:
                    failures.append((item, exc))
                    ctx.runner.log(f"{label}: FAILED {item}: {exc}")
                else:
                    completed += 1
                    ctx.runner.log(
                        f"{label}: completed={completed}/{len(items)} item={item}"
                    )
                if not (failures and stop_after_failure):
                    try:
                        next_item = next(iterator)
                    except StopIteration:
                        continue
                    active[pool.submit(guarded, next_item)] = next_item
    if failures:
        details = "; ".join(f"{item}: {exc}" for item, exc in failures[:5])
        raise RuntimeError(f"{label} failed for {len(failures)} item(s): {details}")


def import_shards(ctx, chromosomes: list[str]) -> None:
    from .pipeline import java_options, require_working_space

    ctx.require_done("preflight")
    ctx.require_done("validate")
    ctx.require_done("prepare-shards")
    shards = load_shards(ctx, chromosomes)
    if not shards:
        ctx.runner.log("IMPORT_SHARDS: no selected work")
        return
    pending = [
        shard
        for shard in shards
        if not ctx.is_done("import", [ctx.db_dir / "shards" / shard.shard_id], shard.shard_id)
    ]
    if not pending:
        ctx.runner.log(f"SKIP import ({len(shards)} shard(s) already done)")
        return
    if len(pending) < len(shards):
        ctx.runner.log(
            f"IMPORT_SHARDS: skipping {len(shards) - len(pending)} completed shard(s)"
        )
    require_working_space(ctx, "parallel GenomicsDBImport")
    resources = ctx.cfg["resources"]
    heap_gib = int(resources["genomicsdb_java_heap_gib"])

    def one(shard: Shard) -> None:
        workspace = ctx.db_dir / "shards" / shard.shard_id
        building = workspace.with_name(workspace.name + ".building")
        if ctx.is_done("import", [workspace], shard.shard_id):
            return
        _archive_incomplete(ctx, (workspace, building))
        building.parent.mkdir(parents=True, exist_ok=True)
        sample_map = ctx.map_dir / f"{chromosome_label(shard.chromosome)}.sample_map.tsv"
        tmp = ctx.tmp_dir / "shards" / shard.shard_id / "import"
        tmp.mkdir(parents=True, exist_ok=True)
        log = ctx.output_dir / "logs" / "shards" / "import" / f"{shard.shard_id}.log"
        runner = CommandRunner(log, dry_run=ctx.runner.dry_run)
        runner.run(
            [
                ctx.tools["gatk"],
                "--java-options",
                java_options(int(resources["genomicsdb_java_heap_gib"]), tmp),
                "GenomicsDBImport",
                "--genomicsdb-workspace-path",
                building,
                "--sample-name-map",
                sample_map,
                "--batch-size",
                int(resources["genomicsdb_batch_size"]),
                "--reader-threads",
                int(resources["genomicsdb_reader_threads"]),
                "--tmp-dir",
                tmp,
                "-L",
                shard.interval,
            ]
        )
        if not ctx.runner.dry_run:
            building.replace(workspace)
        ctx.mark_done("import", [workspace], shard.shard_id)

    _run_parallel(
        ctx,
        "IMPORT_SHARDS",
        pending,
        int(ctx.cfg["sharding"]["max_parallel_imports"]),
        one,
        heap_gib=heap_gib,
    )


def genotype_shards(ctx, chromosomes: list[str]) -> None:
    from .pipeline import java_options, require_working_space

    ctx.require_done("prepare-shards")
    shards = load_shards(ctx, chromosomes)
    if not shards:
        ctx.runner.log("GENOTYPE_SHARDS: no selected work")
        return
    for shard in shards:
        ctx.require_done("import", shard.shard_id)
    pending = [
        shard
        for shard in shards
        if not ctx.is_done(
            "genotype",
            [
                ctx.vcf_dir / "shards" / f"{shard.shard_id}.raw.vcf.gz",
                ctx.vcf_dir / "shards" / f"{shard.shard_id}.raw.vcf.gz.tbi",
            ],
            shard.shard_id,
        )
    ]
    if not pending:
        ctx.runner.log(f"SKIP genotype ({len(shards)} shard(s) already done)")
        return
    if len(pending) < len(shards):
        ctx.runner.log(
            f"GENOTYPE_SHARDS: skipping {len(shards) - len(pending)} completed shard(s)"
        )
    require_working_space(ctx, "parallel GenotypeGVCFs")
    resources = ctx.cfg["resources"]
    heap_gib = int(resources["genotype_java_heap_gib"])
    include_non_variant = bool(
        ctx.cfg["workflow"].get("include_non_variant_sites", False)
    )

    def one(shard: Shard) -> None:
        ctx.require_done("import", shard.shard_id)
        workspace = ctx.db_dir / "shards" / shard.shard_id
        output = ctx.vcf_dir / "shards" / f"{shard.shard_id}.raw.vcf.gz"
        output.parent.mkdir(parents=True, exist_ok=True)
        required = [output, Path(str(output) + ".tbi")]
        if ctx.is_done("genotype", required, shard.shard_id):
            return
        temporary = partial_vcf(output)
        _archive_incomplete(
            ctx,
            (
                output,
                Path(str(output) + ".tbi"),
                Path(str(output) + ".md5"),
                temporary,
                Path(str(temporary) + ".tbi"),
                Path(str(temporary) + ".md5"),
            ),
        )
        tmp = ctx.tmp_dir / "shards" / shard.shard_id / "genotype"
        tmp.mkdir(parents=True, exist_ok=True)
        log = (
            ctx.output_dir
            / "logs"
            / "shards"
            / "genotype"
            / f"{shard.shard_id}.log"
        )
        runner = CommandRunner(log, dry_run=ctx.runner.dry_run)
        command: list[object] = [
            ctx.tools["gatk"],
            "--java-options",
            java_options(int(resources["genotype_java_heap_gib"]), tmp),
            "GenotypeGVCFs",
            "-R",
            ctx.reference,
            "-V",
            f"gendb://{workspace}",
            "-L",
            shard.interval,
            "-O",
            temporary,
            "--create-output-variant-index",
            "true",
            "--create-output-variant-md5",
            str(ctx.create_md5).lower(),
            "--tmp-dir",
            tmp,
        ]
        if include_non_variant:
            command.extend(["--include-non-variant-sites", "true"])
        runner.run(command)
        if not ctx.runner.dry_run:
            move_vcf_bundle(temporary, output, ctx.create_md5)
        ctx.mark_done("genotype", required, shard.shard_id)

    _run_parallel(
        ctx,
        "GENOTYPE_SHARDS",
        pending,
        int(ctx.cfg["sharding"]["max_parallel_genotypes"]),
        one,
        heap_gib=heap_gib,
    )


def gather_chromosomes(ctx, chromosomes: list[str]) -> None:
    from .pipeline import java_options, require_working_space

    ctx.require_done("prepare-shards")
    if not chromosomes:
        ctx.runner.log("GATHER_CHROMOSOMES: no selected work")
        return
    all_shards = load_shards(ctx, ctx.chromosomes, respect_selection=False)
    by_chromosome = {
        chromosome: [s for s in all_shards if s.chromosome == chromosome]
        for chromosome in chromosomes
    }
    for chromosome in chromosomes:
        for shard in by_chromosome[chromosome]:
            ctx.require_done("genotype", shard.shard_id)
    pending = [
        chromosome
        for chromosome in chromosomes
        if not ctx.is_done(
            "gather-chromosomes",
            [
                ctx.vcf_dir / f"{chromosome_label(chromosome)}.raw.vcf.gz",
                ctx.vcf_dir / f"{chromosome_label(chromosome)}.raw.vcf.gz.tbi",
            ],
            chromosome,
        )
    ]
    if not pending:
        ctx.runner.log(
            f"SKIP gather-chromosomes ({len(chromosomes)} chromosome(s) already done)"
        )
        return
    if len(pending) < len(chromosomes):
        ctx.runner.log(
            f"GATHER_CHROMOSOMES: skipping {len(chromosomes) - len(pending)} completed chromosome(s)"
        )
    require_working_space(ctx, "chromosome shard gathering")
    heap_gib = int(ctx.cfg["resources"]["utility_java_heap_gib"])

    def one(chromosome: str) -> None:
        shards = by_chromosome[chromosome]
        for shard in shards:
            ctx.require_done("genotype", shard.shard_id)
        output = ctx.vcf_dir / f"{chromosome_label(chromosome)}.raw.vcf.gz"
        required = [output, Path(str(output) + ".tbi")]
        if ctx.is_done("gather-chromosomes", required, chromosome):
            return
        temporary = partial_vcf(output)
        _archive_incomplete(
            ctx,
            (
                output,
                Path(str(output) + ".tbi"),
                Path(str(output) + ".md5"),
                temporary,
                Path(str(temporary) + ".tbi"),
                Path(str(temporary) + ".md5"),
            ),
        )
        tmp = ctx.tmp_dir / "gather" / f"{chromosome_label(chromosome)}"
        tmp.mkdir(parents=True, exist_ok=True)
        log = (
            ctx.output_dir
            / "logs"
            / "gather_chromosomes"
            / f"{chromosome_label(chromosome)}.log"
        )
        runner = CommandRunner(log, dry_run=ctx.runner.dry_run)
        command: list[object] = [
            ctx.tools["gatk"],
            "--java-options",
            java_options(int(ctx.cfg["resources"]["utility_java_heap_gib"]), tmp),
            "GatherVcfs",
        ]
        for shard in shards:
            command.extend(
                ["-I", ctx.vcf_dir / "shards" / f"{shard.shard_id}.raw.vcf.gz"]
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
        runner.run(command)
        if not ctx.runner.dry_run:
            move_vcf_bundle(temporary, output, ctx.create_md5)
        if not required[1].exists():
            runner.run([ctx.tools["bcftools"], "index", "--tbi", output])
        ctx.mark_done("gather-chromosomes", required, chromosome)

    _run_parallel(
        ctx,
        "GATHER_CHROMOSOMES",
        pending,
        int(ctx.cfg["sharding"]["max_parallel_gathers"]),
        one,
        heap_gib=heap_gib,
    )
