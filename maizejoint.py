#!/usr/bin/env python3
"""MaizeJoint command-line entry point."""
import argparse
import fcntl
import hashlib
import json
import platform
import re
import shutil
import sys
from pathlib import Path

from joint_pipeline import __version__
from joint_pipeline.config import ConfigError, load_config, validate_config
from joint_pipeline.discovery import discover
from joint_pipeline.pipeline import Context, STAGES, run_stages
from joint_pipeline.resources import GIB, capacity, plan
from joint_pipeline.utils import CommandRunner, atomic_write_text, timestamp


def parser():
    p = argparse.ArgumentParser(prog="MaizeJoint", description="Joint genotype indexed single-sample maize gVCFs.")
    p.add_argument("--version", action="version", version=f"MaizeJoint {__version__}")
    p.add_argument("--list-stages", action="version", version="\n".join(STAGES))
    p.add_argument("--reference-version", required=True, help="Assembly label, e.g. B73v5")
    p.add_argument("--reference", type=Path, required=True, help="Uncompressed FASTA")
    p.add_argument("--gvcf-dir", type=Path, required=True, help="Search directory recursively")
    p.add_argument("--output-dir", type=Path, required=True, help="Parent directory for this run")
    p.add_argument("--run-id", help="Output subdirectory (default: MaizeJoint-<reference-version>)")
    p.add_argument("--config", "-c", type=Path, default=Path(__file__).with_name("Config.yml"))
    p.add_argument("--contigs", nargs="+", help="Analysis targets (default: maize chromosomes 1–10)")
    p.add_argument("--chromosomes", nargs="+", help="Execution subset for import, genotype or gather-chromosomes")
    p.add_argument("--shards", nargs="+", help="Shard IDs for import or genotype")
    p.add_argument("--expected-samples", type=int, help="Require an independent expected cohort size")
    p.add_argument("--jobs", type=int, help="Upper bound on parallel JVMs")
    p.add_argument("--memory-gib", type=int, help="Cap available memory before reserving headroom")
    p.add_argument("--stage", choices=(*STAGES, "all"), default="all")
    p.add_argument("--force", action="store_true", help="Archive incomplete outputs where required")
    p.add_argument("--dry-run", action="store_true", help="Inspect inputs, capacity and tool availability without writing outputs")
    return p


def compute_run_identity(settings_hash, signature, root, reference_version, contigs):
    source = Path(__file__).resolve()
    code = hashlib.sha256()
    for module in [source, *sorted((source.parent / "joint_pipeline").glob("*.py"))]:
        code.update(module.read_bytes())
    identity = [settings_hash, signature, code.hexdigest(), str(root), reference_version, contigs]
    return hashlib.sha256(json.dumps(identity).encode()).hexdigest()


def execute(args):
    cfg, settings_hash = load_config(args.config)
    fasta, folder, root = [p.expanduser().resolve() for p in (args.reference, args.gvcf_dir, args.output_dir)]
    run = args.run_id or f"MaizeJoint-{args.reference_version}"
    if not args.reference_version.strip() or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", run):
        raise ConfigError("Provide an assembly label and a directory-safe --run-id")
    if not fasta.is_file() or not folder.is_dir() or root.is_relative_to(folder):
        raise ConfigError("Check FASTA and input directory; choose an output root outside the gVCF tree")
    cfg["paths"].update(reference_fasta=str(fasta), input_dir=str(folder), output_root=str(root),
                        work_root=str(root / "work"), tmp_root=str(root / "tmp"))
    if run in ("work", "tmp"):
        raise ConfigError("Run ID conflicts with reserved output directory")
    cfg["project"].update(reference_version=args.reference_version, run_id=run)
    matrix, contigs, count, size, signature = discover(folder, fasta, args.contigs or cfg["input"]["chromosomes"])
    if args.expected_samples is not None and args.expected_samples != len(matrix):
        raise ConfigError(f"Expected {args.expected_samples} samples, found {len(matrix)}")
    cfg["input"].update(expected_sample_count=len(matrix), chromosomes=contigs)
    selected = args.chromosomes or contigs
    if set(selected) - set(contigs) or (args.chromosomes and args.stage not in ("import", "genotype", "gather-chromosomes")):
        raise ConfigError("--chromosomes requires selected contig names and a chromosome-level stage")
    if args.shards and args.stage not in ("import", "genotype"):
        raise ConfigError("--shards requires --stage import or genotype")
    cpus, available = capacity()
    print(f"MaizeJoint {__version__} | {platform.system()} {platform.machine()} | {cpus} CPUs | {available/GIB:.1f} GiB available")
    print(f"Assembly: {args.reference_version} ({fasta})\nInputs: {folder}\nOutput: {root / run}")
    print(f"{len(matrix)} samples, {count} gVCFs, {size/GIB:.2f} GiB; contigs: {', '.join(contigs)}")
    for sample in sorted(matrix)[:3]:
        print(f"  {sample} / {contigs[0]} <- {matrix[sample][contigs[0]].name}")
    heap, jobs = plan(cpus, available, args.memory_gib, args.jobs)
    batch = min(len(matrix), 50, heap * 4)
    cfg["resources"].update(genomicsdb_java_heap_gib=heap, genotype_java_heap_gib=heap, utility_java_heap_gib=heap,
                            genomicsdb_reader_threads=1, genomicsdb_batch_size=batch, validation_workers=min(jobs, 4),
                            qc_workers=min(jobs, 4), qc_threads=1)
    cfg["sharding"].update(max_parallel_imports=jobs, max_parallel_genotypes=jobs, max_parallel_gathers=min(2, jobs))
    print(f"Selected plan: {jobs} concurrent JVM(s), {heap} GiB heap each, import batch {batch}, 1 reader/JVM")
    print(f"Stage: {args.stage}; chromosomes: {', '.join(selected)}; shards: {args.shards or 'all'}")
    problems = []
    for tool in ("gatk", "bcftools", "samtools", "bgzip", "tabix"):
        exe = shutil.which(str(cfg["paths"][tool]))
        if exe:
            cfg["paths"][tool] = exe
        else:
            problems.append(f"Missing executable: {cfg['paths'][tool]}")
    validate_config(cfg)
    digest = compute_run_identity(settings_hash, signature, root, args.reference_version, contigs)
    dest = root / run
    stamp = dest / ".run-identity"
    resuming = (
        stamp.is_file()
        and stamp.read_text(encoding="utf-8") == digest
        and (dest / ".state" / "preflight.done.json").is_file()
    )
    ancestor = root
    while not ancestor.exists():
        ancestor = ancestor.parent
    free = shutil.disk_usage(ancestor).free / GIB
    if resuming:
        needed = float(cfg["resources"]["abort_below_free_gib_during_run"])
        print(f"Disk: {free:.1f} GiB free, {needed:.1f} GiB required (resume floor)")
    else:
        needed = max(cfg["resources"]["minimum_free_gib"], size/GIB * cfg["resources"]["minimum_free_fraction_of_input"],
                     cfg["resources"]["abort_below_free_gib_during_run"])
        print(f"Disk: {free:.1f} GiB free, {needed:.1f} GiB required")
    if free < needed:
        problems.append("Insufficient output disk space")
    if problems:
        raise ConfigError("\n".join(problems))
    if args.dry_run:
        return
    dest.mkdir(parents=True, exist_ok=True)
    with (dest / ".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ConfigError(f"Another process owns {dest}") from exc
        stamp = dest / ".run-identity"
        if stamp.exists() and stamp.read_text() != digest:
            raise ConfigError("Inputs, workflow code or settings changed; use a new --run-id")
        if not stamp.exists() and any(p.name != ".lock" for p in dest.iterdir()):
            raise ConfigError("Output directory is occupied; choose a fresh --run-id")
        atomic_write_text(stamp, digest)
        runner = CommandRunner(dest / "logs" / f"{args.stage}_{timestamp()}.log")
        ctx = Context(cfg, digest, args.config, runner, matrix, force=args.force)
        runner.log(f"Resources: {jobs} JVM(s), {heap} GiB heap each, batch {batch}")
        ctx.selected_shards = args.shards
        run_stages(ctx, args.stage, selected)


if __name__ == "__main__":
    try:
        execute(parser().parse_args())
    except (ValueError, RuntimeError, OSError) as error:
        sys.exit(f"ERROR: {error}")
