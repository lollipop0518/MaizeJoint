from __future__ import annotations

from collections import namedtuple
import copy
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import maizejoint
from joint_pipeline.config import ConfigError, load_config, validate_config
from joint_pipeline.pipeline import Context, filter_outputs
from joint_pipeline.resources import GIB, cgroup_capacity
from joint_pipeline.sharded import (
    gather_chromosomes,
    genotype_shards,
    import_shards,
    prepare_shards,
)
from joint_pipeline.utils import CommandRunner, atomic_write_text
from test_inputs import fixture

PROJECT = Path(__file__).resolve().parents[1]
DiskUsage = namedtuple("DiskUsage", ["total", "used", "free"])


def _base_runtime_cfg(root: Path, fasta: Path, inputs: Path) -> tuple[dict, str, Path]:
    cfg_path = PROJECT / "Config.yml"
    cfg, digest = load_config(cfg_path)
    cfg = copy.deepcopy(cfg)
    out_root = root / "results"
    cfg["project"].update(reference_version="pilot", run_id="MaizeJoint-pilot")
    cfg["paths"].update(
        input_dir=str(inputs),
        reference_fasta=str(fasta),
        output_root=str(out_root),
        work_root=str(out_root / "work"),
        tmp_root=str(out_root / "tmp"),
        bcftools=shutil.which("bcftools") or "bcftools",
        bgzip=shutil.which("bgzip") or "bgzip",
        tabix=shutil.which("tabix") or "tabix",
        gatk=shutil.which("gatk") or "/usr/bin/true",
        samtools=shutil.which("samtools") or "/usr/bin/true",
    )
    cfg["input"].update(chromosomes=["chr1"], expected_sample_count=4)
    cfg["resources"].update(
        minimum_free_gib=0.01,
        abort_below_free_gib_during_run=0.01,
        genomicsdb_java_heap_gib=8,
        genotype_java_heap_gib=6,
        utility_java_heap_gib=2,
        genomicsdb_reader_threads=1,
        genomicsdb_batch_size=4,
    )
    cfg["sharding"].update(
        max_parallel_imports=2,
        max_parallel_genotypes=2,
        max_parallel_gathers=1,
    )
    validate_config(cfg)
    return cfg, digest, cfg_path


class P0Regressions(unittest.TestCase):
    @unittest.skipUnless(
        shutil.which("bcftools") and shutil.which("bgzip"),
        "requires bcftools and bgzip",
    )
    def test_filter_outputs_strict_biallelic_and_spanning_deletions(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "inputs"
            inputs.mkdir()
            fasta = root / "ref.fa"
            fasta.write_text(">chr1\n" + "A" * 19 + "G" + "A" * 4 + "AT" + "A" * 74 + "\n")
            cfg, digest, cfg_path = _base_runtime_cfg(root, fasta, inputs)
            log_path = root / "results/MaizeJoint-pilot/logs/test.log"
            matrix = {s: {"chr1": inputs / f"{s}.g.vcf.gz"} for s in ("S1", "S2", "S3", "S4")}
            ctx = Context(cfg, digest, cfg_path, CommandRunner(log_path), matrix)

            raw_plain = root / "raw.vcf"
            raw_plain.write_text(
                "\n".join(
                    [
                        "##fileformat=VCFv4.2",
                        "##contig=<ID=chr1,length=100>",
                        '##ALT=<ID=*,Description="Represents allele(s) other than observed">',
                        '##INFO=<ID=QD,Number=1,Type=Float,Description="QD">',
                        '##INFO=<ID=FS,Number=1,Type=Float,Description="FS">',
                        '##INFO=<ID=SOR,Number=1,Type=Float,Description="SOR">',
                        '##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">',
                        '##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="MQRankSum">',
                        '##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="ReadPosRankSum">',
                        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
                        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
                        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">',
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4",
                        # Genuine biallelic SNP (MAF = 3/8 = 0.375, F_MISSING = 0) -> keep
                        "chr1\t5\t.\tA\tG\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t0/1:20:60\t0/0:20:60",
                        # High-QUAL SNP overlapping spanning deletion '*' -> preserve 2/2 in hardfiltered, exclude from biallelic panels
                        "chr1\t10\t.\tA\tC,*\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t2/2:20:60\t2/2:20:60",
                        # Low-QUAL SNP overlapping spanning deletion '*' -> must receive HARD_FILTER
                        "chr1\t12\t.\tA\tC,*\t10\t.\tQD=1.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t2/2:20:60\t0/0:20:60",
                        # Pure spanning deletion '*' -> exclude from SNP panels
                        "chr1\t15\t.\tA\t*\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t0/1:20:60\t0/0:20:60",
                        # Triallelic SNP -> must not split into duplicate POS=20 rows in biallelic panels
                        "chr1\t20\t.\tG\tT,A\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t2/2:20:60\t0/0:20:60",
                    ]
                )
                + "\n"
            )
            raw_gz = ctx.vcf_dir / f"{ctx.run_id}.raw.vcf.gz"
            with raw_gz.open("wb") as handle:
                subprocess.run([cfg["paths"]["bgzip"], "-c", str(raw_plain)], stdout=handle, check=True)
            subprocess.run([cfg["paths"]["bcftools"], "index", "--tbi", str(raw_gz)], check=True)
            ctx.mark_done("gather", [raw_gz, Path(str(raw_gz) + ".tbi")])

            filter_outputs(ctx, ["chr1"])

            hard = ctx.vcf_dir / f"{ctx.run_id}.hardfiltered.vcf.gz"
            hard_rows = subprocess.check_output(
                [cfg["paths"]["bcftools"], "query", "-f", "%POS\t%ALT\t%FILTER\t[%GT,]\n", str(hard)],
                text=True,
            ).splitlines()
            by_pos = {row.split("\t")[0]: row.split("\t") for row in hard_rows}
            # Spanning deletion genotypes stay 2/2 (not recoded as 0/0)
            self.assertEqual(by_pos["10"][1], "C,*")
            self.assertEqual(by_pos["10"][3], "0/0,1/1,2/2,2/2,")
            # Low-quality mixed SNP+'*' site is caught by TYPE~"snp" hard filter
            self.assertEqual(by_pos["12"][2], "HARD_FILTER")

            for panel in ("gwas", "haplotype_ld"):
                panel_vcf = ctx.vcf_dir / f"{ctx.run_id}.{panel}.biallelic_snps.vcf.gz"
                positions = subprocess.check_output(
                    [cfg["paths"]["bcftools"], "query", "-f", "%POS\t%REF\t%ALT\n", str(panel_vcf)],
                    text=True,
                ).splitlines()
                self.assertEqual(positions, ["5\tA\tG"])

    def test_scientific_config_hash_and_resume_disk_floor(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fixture(root, "A", "A.gvcf.gz")
            inputs, fasta = fixture(root, "B", "B.gvcf.gz")

            raw_cfg = yaml.safe_load((PROJECT / "Config.yml").read_text())
            c1 = root / "c1.yml"
            c2 = root / "c2.yml"
            c3 = root / "c3.yml"
            c1.write_text(yaml.safe_dump(raw_cfg))

            tuned = copy.deepcopy(raw_cfg)
            tuned["resources"]["minimum_free_gib"] = 50
            tuned["resources"]["abort_below_free_gib_during_run"] = 20
            tuned["paths"]["gatk"] = "/opt/custom/gatk"
            tuned["workflow"]["keep_normalized_vcf"] = False
            c2.write_text("# comment added on resume\n" + yaml.safe_dump(tuned))

            scientific_changed = copy.deepcopy(tuned)
            scientific_changed["analysis_profiles"]["gwas"]["minimum_MAF"] = 0.10
            c3.write_text(yaml.safe_dump(scientific_changed))

            _, h1 = load_config(c1)
            _, h2 = load_config(c2)
            _, h3 = load_config(c3)
            self.assertEqual(h1, h2)
            self.assertNotEqual(h1, h3)

            out_dir = root / "out"
            base_argv = [
                "--config",
                str(c1),
                "--reference-version",
                "pilot",
                "--reference",
                str(fasta),
                "--gvcf-dir",
                str(inputs),
                "--output-dir",
                str(out_dir),
                "--contigs",
                "1",
                "--jobs",
                "1",
                "--dry-run",
            ]
            # 300 GiB free: below startup reserve (500 GiB), above runtime floor (150 GiB)
            with (
                mock.patch("shutil.which", side_effect=lambda exe: f"/usr/bin/{Path(exe).name}"),
                mock.patch("shutil.disk_usage", return_value=DiskUsage(1000 * GIB, 700 * GIB, 300 * GIB)),
                mock.patch("joint_pipeline.resources.capacity", return_value=(8, 32 * GIB)),
                mock.patch("maizejoint.capacity", return_value=(8, 32 * GIB)),
            ):
                with self.assertRaisesRegex(ConfigError, "Insufficient output disk space"):
                    maizejoint.execute(maizejoint.parser().parse_args(base_argv))

                # Simulate an existing run past preflight with matching run identity
                dest = out_dir.resolve() / "MaizeJoint-pilot"
                (dest / ".state").mkdir(parents=True)
                _, contigs, _, _, signature = maizejoint.discover(
                    inputs.resolve(), fasta.resolve(), ["1"]
                )
                digest = maizejoint.compute_run_identity(
                    h1, signature, out_dir.resolve(), "pilot", contigs
                )
                atomic_write_text(dest / ".run-identity", digest)
                atomic_write_text(dest / ".state" / "preflight.done.json", "{}")

                # Resume succeeds under 300 GiB free (uses 150 GiB runtime floor)
                maizejoint.execute(maizejoint.parser().parse_args(base_argv))
                # Resume ALSO succeeds when operational config c2 is passed (same scientific hash)
                tuned_argv = [str(c2) if x == str(c1) else x for x in base_argv]
                maizejoint.execute(maizejoint.parser().parse_args(tuned_argv))

    def test_cgroup_v2_and_v1_page_cache_subtraction(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            # 1) cgroup v2: 64 GiB max, 63 GiB current, 45 GiB file cache (3 GiB shmem) -> 42 GiB reclaimable -> 43 GiB free
            v2_root = root / "v2"
            v2_slice = v2_root / "user.slice" / "job"
            v2_slice.mkdir(parents=True)
            (v2_slice / "memory.max").write_text(f"{64 * GIB}\n")
            (v2_slice / "memory.current").write_text(f"{63 * GIB}\n")
            (v2_slice / "memory.stat").write_text(
                f"anon {20 * GIB}\nfile {45 * GIB}\nshmem {3 * GIB}\ninactive_file {30 * GIB}\n"
            )
            (v2_slice / "cpu.max").write_text("400000 100000\n")
            v2_proc = root / "proc_v2"
            v2_proc.write_text("0::/user.slice/job\n")
            cpus, avail = cgroup_capacity(16, 100 * GIB, root=v2_root, membership=v2_proc)
            self.assertEqual(cpus, 4)
            self.assertEqual(avail, 43 * GIB)

            # 2) cgroup v2 genuine anon pressure: 64 GiB max, 62 GiB current, only 2 GiB file -> 4 GiB free
            (v2_slice / "memory.current").write_text(f"{62 * GIB}\n")
            (v2_slice / "memory.stat").write_text(f"anon {60 * GIB}\nfile {2 * GIB}\nshmem 0\n")
            _, avail_tight = cgroup_capacity(16, 100 * GIB, root=v2_root, membership=v2_proc)
            self.assertEqual(avail_tight, 4 * GIB)

            # 3) cgroup v1: 64 GiB limit, 60 GiB usage, 35+5=40 GiB file LRU -> 44 GiB free
            v1_root = root / "v1"
            v1_mem = v1_root / "memory" / "slurm" / "job1"
            v1_cpu = v1_root / "cpu" / "slurm" / "job1"
            v1_mem.mkdir(parents=True)
            v1_cpu.mkdir(parents=True)
            (v1_mem / "memory.limit_in_bytes").write_text(f"{64 * GIB}\n")
            (v1_mem / "memory.usage_in_bytes").write_text(f"{60 * GIB}\n")
            (v1_mem / "memory.stat").write_text(
                f"cache {42 * GIB}\ntotal_inactive_file {35 * GIB}\ntotal_active_file {5 * GIB}\n"
            )
            (v1_cpu / "cpu.cfs_quota_us").write_text("600000\n")
            (v1_cpu / "cpu.cfs_period_us").write_text("100000\n")
            v1_proc = root / "proc_v1"
            v1_proc.write_text("2:memory:/slurm/job1\n3:cpu:/slurm/job1\n")
            cpus_v1, avail_v1 = cgroup_capacity(32, 100 * GIB, root=v1_root, membership=v1_proc)
            self.assertEqual(cpus_v1, 6)
            self.assertEqual(avail_v1, 44 * GIB)

    def test_sharded_skips_done_items_under_low_memory_and_checks_stage_heap(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "inputs"
            inputs.mkdir()
            fasta = root / "ref.fa"
            fasta.write_text(">chr1\n" + "A" * 100 + "\n")
            Path(str(fasta) + ".fai").write_text("chr1\t100\t6\t100\t101\n")
            cfg, digest, cfg_path = _base_runtime_cfg(root, fasta, inputs)
            log_path = root / "results/MaizeJoint-pilot/logs/sharded.log"
            ctx = Context(cfg, digest, cfg_path, CommandRunner(log_path), {"S1": {"chr1": inputs / "S1.g.vcf.gz"}})

            for stage in ("preflight", "validate"):
                dummy = ctx.report_dir / f"{stage}.ok"
                dummy.write_text("ok\n")
                ctx.mark_done(stage, [dummy])
            prepare_shards(ctx, ["chr1"])
            shard_id = "chr1_000000001_000000100"

            # Pending shard with 6 GiB free: passes utility heap (2+2=4 GiB) if wrong key used,
            # but MUST fail genomicsdb_java_heap_gib (8+2=10 GiB).
            with mock.patch("joint_pipeline.sharded.capacity", return_value=(4, 6 * GIB)):
                with self.assertRaisesRegex(RuntimeError, r"need >= 10 GiB"):
                    import_shards(ctx, ["chr1"])

            # Mark import, genotype, and gather-chromosomes done; all three must SKIP even at 1 GiB free
            ws = ctx.db_dir / "shards" / shard_id
            ws.mkdir(parents=True)
            ctx.mark_done("import", [ws], shard_id)

            shard_vcf = ctx.vcf_dir / "shards" / f"{shard_id}.raw.vcf.gz"
            shard_tbi = Path(str(shard_vcf) + ".tbi")
            shard_vcf.parent.mkdir(parents=True, exist_ok=True)
            shard_vcf.write_bytes(b"vcf")
            shard_tbi.write_bytes(b"tbi")
            ctx.mark_done("genotype", [shard_vcf, shard_tbi], shard_id)

            chr_vcf = ctx.vcf_dir / "chr1.raw.vcf.gz"
            chr_tbi = Path(str(chr_vcf) + ".tbi")
            chr_vcf.write_bytes(b"vcf")
            chr_tbi.write_bytes(b"tbi")
            ctx.mark_done("gather-chromosomes", [chr_vcf, chr_tbi], "chr1")

            with mock.patch("joint_pipeline.sharded.capacity", return_value=(4, 1 * GIB)):
                import_shards(ctx, ["chr1"])
                genotype_shards(ctx, ["chr1"])
                gather_chromosomes(ctx, ["chr1"])


if __name__ == "__main__":
    unittest.main()
