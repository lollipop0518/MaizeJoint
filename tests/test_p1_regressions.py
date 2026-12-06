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

import pysam
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import maizejoint
from joint_pipeline.config import ConfigError, validate_config
from joint_pipeline.discovery import discover
from joint_pipeline.pipeline import Context, filter_outputs, qc
from joint_pipeline.resources import GIB
from joint_pipeline.sharded import _archive_incomplete
from joint_pipeline.utils import CommandRunner, backup_existing
from test_p0_regressions import _base_runtime_cfg

PROJECT = Path(__file__).resolve().parents[1]
DiskUsage = namedtuple("DiskUsage", ["total", "used", "free"])


class P1Regressions(unittest.TestCase):
    @unittest.skipUnless(
        shutil.which("bcftools") and shutil.which("bgzip"),
        "requires bcftools and bgzip",
    )
    def test_profiles_missing_gq_dp_masking_md5_and_reuse_force(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "inputs"
            inputs.mkdir()
            fasta = root / "ref.fa"
            fasta.write_text(">chr1\n" + "A" * 24 + "AT" + "A" * 74 + "\n")
            cfg, digest, cfg_path = _base_runtime_cfg(root, fasta, inputs)
            cfg["workflow"]["create_md5"] = True
            cfg["workflow"]["keep_normalized_vcf"] = True
            cfg["workflow"]["keep_masked_vcf"] = False
            cfg["analysis_profiles"] = {
                "gwas": {
                    "enabled": True,
                    "variant_type": "snps",
                    "biallelic_only": True,
                    "minimum_MAF": 0.05,
                    "maximum_missing_fraction": 0.60,
                },
                "indel_multi": {
                    "enabled": True,
                    "variant_type": "indels",
                    "biallelic_only": False,
                    "minimum_MAF": 0.05,
                    "maximum_missing_fraction": 0.50,
                },
            }
            validate_config(cfg)

            log_path = root / "results/MaizeJoint-pilot/logs/p1.log"
            matrix = {s: {"chr1": inputs / f"{s}.g.vcf.gz"} for s in ("S1", "S2", "S3", "S4")}
            ctx = Context(cfg, digest, cfg_path, CommandRunner(log_path), matrix)

            raw_plain = root / "raw.vcf"
            raw_plain.write_text(
                "\n".join(
                    [
                        "##fileformat=VCFv4.2",
                        "##contig=<ID=chr1,length=100>",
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
                        # S3 has GQ=. and S4 has DP=. -> both MUST be masked to ./. (F_MISSING becomes 0.50, MAF=0.50)
                        "chr1\t5\t.\tA\tG\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t1/1:20:.\t0/1:.:60",
                        # Multiallelic indel -> excluded from biallelic gwas SNPs, kept in indel_multi (biallelic_only=False)
                        "chr1\t25\t.\tAT\tA,ATT\t100\t.\tQD=15.0;FS=1.0;SOR=0.5;MQ=60.0\tGT:DP:GQ\t0/0:20:60\t1/1:20:60\t2/2:20:60\t0/0:20:60",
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
            qc(ctx, ["chr1"])

            gwas_vcf = ctx.vcf_dir / f"{ctx.run_id}.gwas.biallelic_snps.vcf.gz"
            indel_vcf = ctx.vcf_dir / f"{ctx.run_id}.indel_multi.indels.vcf.gz"
            norm_vcf = ctx.vcf_dir / f"{ctx.run_id}.normalized.vcf.gz"
            hard_vcf = ctx.vcf_dir / f"{ctx.run_id}.hardfiltered.vcf.gz"
            masked_vcf = ctx.vcf_dir / f"{ctx.run_id}.masked.vcf.gz"

            # Check single-pass +setGT (no piped second +setGT) and missing GQ/DP masked to ./.
            log_text = log_path.read_text(encoding="utf-8")
            self.assertIn("+setGT", log_text)
            self.assertNotIn("| /", log_text.split("+fill-tags")[0])
            gwas_gt = subprocess.check_output(
                [cfg["paths"]["bcftools"], "query", "-f", "%POS\t[%GT,]\n", str(gwas_vcf)],
                text=True,
            ).strip()
            self.assertEqual(gwas_gt, "5\t0/0,1/1,./.,./.,")

            # Multiallelic indel panel output
            indel_rows = subprocess.check_output(
                [cfg["paths"]["bcftools"], "query", "-f", "%POS\t%REF\t%ALT\n", str(indel_vcf)],
                text=True,
            ).splitlines()
            self.assertEqual(indel_rows, ["25\tAT\tA,ATT"])

            # MD5 sidecars exist for kept deliverables, absent for deleted masked intermediate
            for kept in (norm_vcf, hard_vcf, gwas_vcf, indel_vcf):
                self.assertTrue(Path(str(kept) + ".md5").is_file(), f"missing md5 for {kept}")
            self.assertFalse(masked_vcf.exists())
            self.assertFalse(Path(str(masked_vcf) + ".md5").exists())

            # QC summary includes dynamic indel_multi profile
            qc_rows = (ctx.qc_dir / "final_qc_summary.tsv").read_text(encoding="utf-8").splitlines()[1:]
            self.assertEqual(len(qc_rows), 4)
            self.assertTrue(any(row.startswith(str(indel_vcf) + "\t") for row in qc_rows))

            # Simulate interrupted state (remove filter.done.json and one profile):
            # retry WITHOUT --force reuses normalized/hardfiltered/gwas without re-indexing them
            ctx.marker("filter").unlink()
            indel_vcf.unlink()
            retry_log = root / "results/MaizeJoint-pilot/logs/retry.log"
            ctx_retry = Context(cfg, digest, cfg_path, CommandRunner(retry_log), matrix, force=False)
            filter_outputs(ctx_retry, ["chr1"])
            retry_text = retry_log.read_text(encoding="utf-8")
            self.assertIn(f"REUSE {norm_vcf}", retry_text)
            self.assertIn(f"REUSE {hard_vcf}", retry_text)
            self.assertIn(f"REUSE {gwas_vcf}", retry_text)
            self.assertNotIn(str(norm_vcf) + "\n", [l for l in retry_text.splitlines() if "index" in l])
            self.assertNotIn(f"index --tbi --force {norm_vcf}", retry_text)
            self.assertNotIn(f"index --tbi --force {hard_vcf}", retry_text)
            self.assertNotIn(f"index --tbi --force {gwas_vcf}", retry_text)

            # And if all deliverables already exist while marker is absent, zero bcftools commands run
            ctx.marker("filter").unlink()
            noop_log = root / "results/MaizeJoint-pilot/logs/noop_retry.log"
            ctx_noop = Context(cfg, digest, cfg_path, CommandRunner(noop_log), matrix, force=False)
            filter_outputs(ctx_noop, ["chr1"])
            noop_text = noop_log.read_text(encoding="utf-8")
            self.assertNotIn("index --tbi", noop_text)
            self.assertNotIn("+setGT", noop_text)

            # Retry WITH --force archives existing deliverables and rebuilds
            ctx.marker("filter").unlink()
            force_log = root / "results/MaizeJoint-pilot/logs/force.log"
            ctx_force = Context(cfg, digest, cfg_path, CommandRunner(force_log), matrix, force=True)
            filter_outputs(ctx_force, ["chr1"])
            force_text = force_log.read_text(encoding="utf-8")
            self.assertIn("BACKUP", force_text)
            self.assertTrue(list(ctx.vcf_dir.glob("*.backup_*")))

    def test_sharded_force_archive_and_same_second_backup_collision(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "inputs"
            inputs.mkdir()
            fasta = root / "ref.fa"
            fasta.write_text(">chr1\n" + "A" * 100 + "\n")
            cfg, digest, cfg_path = _base_runtime_cfg(root, fasta, inputs)
            cfg["sharding"]["archive_incomplete_on_retry"] = False

            log_path = root / "results/MaizeJoint-pilot/logs/archive.log"
            ctx_no_force = Context(cfg, digest, cfg_path, CommandRunner(log_path), {"S1": {"chr1": fasta}}, force=False)
            incomplete = root / "ws.building"
            incomplete.mkdir()
            (incomplete / "tile.db").write_text("partial")

            with self.assertRaisesRegex(RuntimeError, "rerun with --force"):
                _archive_incomplete(ctx_no_force, [incomplete])

            ctx_force = Context(cfg, digest, cfg_path, CommandRunner(log_path), {"S1": {"chr1": fasta}}, force=True)
            with mock.patch("joint_pipeline.utils.timestamp", return_value="20261206_225000"):
                _archive_incomplete(ctx_force, [incomplete])
                self.assertFalse(incomplete.exists())
                # Second archive in the exact same second on a non-empty directory must not collide
                incomplete.mkdir()
                (incomplete / "tile2.db").write_text("partial2")
                b2 = backup_existing(incomplete)
                self.assertTrue(b2.name.endswith(".backup_20261206_225000_1"))

    def test_custom_resource_overrides_and_csi_index_suffix(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            inputs = root / "inputs"
            inputs.mkdir()
            fasta = root / "ref.fa"
            fasta.write_text(">chr1\n" + "A" * 100 + "\n")
            for sample in ("S1", "S2", "S3"):
                plain = root / f"{sample}.vcf"
                plain.write_text(
                    "\n".join(
                        [
                            "##fileformat=VCFv4.2",
                            "##contig=<ID=chr1,length=100>",
                            '##ALT=<ID=NON_REF,Description="Symbolic">',
                            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample,
                            "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT\t0/0",
                        ]
                    )
                    + "\n"
                )
                gz = inputs / f"{sample}.g.vcf.gz"
                pysam.tabix_compress(str(plain), str(gz))
                pysam.tabix_index(str(gz), preset="vcf", csi=True)

            # Default .tbi fails when only .csi exists, whereas index_suffix=".csi" succeeds
            with self.assertRaisesRegex(ConfigError, "tabix index"):
                discover(inputs, fasta, ["1"])
            matrix, contigs, count, *_ = discover(inputs, fasta, ["1"], index_suffix=".csi")
            self.assertEqual((len(matrix), contigs, count), (3, ["chr1"], 3))

            raw_cfg = yaml.safe_load((PROJECT / "Config.yml").read_text())
            raw_cfg["input"]["index_suffix"] = ".csi"
            raw_cfg["resources"].update(
                minimum_free_gib=0.1,
                abort_below_free_gib_during_run=0.1,
                qc_threads=6,
                genomicsdb_reader_threads=3,
                genomicsdb_batch_size=2,
            )
            raw_cfg["sharding"]["max_parallel_gathers"] = 3
            custom_yml = root / "custom.yml"
            custom_yml.write_text(yaml.safe_dump(raw_cfg))

            captured_cfg = {}
            orig_validate = maizejoint.validate_config

            def spy_validate(c):
                orig_validate(c)
                captured_cfg.update(copy.deepcopy(c))

            argv = [
                "-c",
                str(custom_yml),
                "--reference-version",
                "pilot",
                "--reference",
                str(fasta),
                "--gvcf-dir",
                str(inputs),
                "--output-dir",
                str(root / "out"),
                "--contigs",
                "1",
                "--jobs",
                "2",
                "--dry-run",
            ]
            with (
                mock.patch("shutil.which", side_effect=lambda exe: f"/usr/bin/{Path(exe).name}"),
                mock.patch("shutil.disk_usage", return_value=DiskUsage(100 * GIB, 10 * GIB, 90 * GIB)),
                mock.patch("maizejoint.capacity", return_value=(16, 64 * GIB)),
                mock.patch("maizejoint.validate_config", side_effect=spy_validate),
            ):
                maizejoint.execute(maizejoint.parser().parse_args(argv))

            self.assertEqual(captured_cfg["resources"]["qc_threads"], 6)
            self.assertEqual(captured_cfg["resources"]["genomicsdb_reader_threads"], 3)
            self.assertEqual(captured_cfg["resources"]["genomicsdb_batch_size"], 2)
            # --jobs 2 caps max_parallel_gathers from 3 down to 2
            self.assertEqual(captured_cfg["sharding"]["max_parallel_gathers"], 2)


if __name__ == "__main__":
    unittest.main()
