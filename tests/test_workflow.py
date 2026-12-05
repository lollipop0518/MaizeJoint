"""Optional full-stack regression for indexed gathered VCFs and clean resume."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import yaml
from test_inputs import fixture

PROJECT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(os.environ.get("MAIZEJOINT_INTEGRATION") == "1", "requires GATK and HTS executables")
class Workflow(unittest.TestCase):
    def test_full_run_and_resume(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixture(root, "A", "unknown.gvcf.gz")
            inputs, fasta = fixture(root, "B", "B.1.GATK_HC.g.vcf.bgz")
            cfg = yaml.safe_load((PROJECT / "Config.yml").read_text())
            cfg["resources"].update(minimum_free_gib=0.1, abort_below_free_gib_during_run=0.1)
            config = root / "pilot.yml"
            config.write_text(yaml.safe_dump(cfg))
            output = root / "results"
            command = [sys.executable, str(PROJECT / "maizejoint.py"), "-c", str(config),
                       "--reference-version", "pilot", "--reference", str(fasta), "--gvcf-dir", str(inputs),
                       "--output-dir", str(output), "--contigs", "1", "--jobs", "1", "--expected-samples", "2"]

            def run(*extra):
                result = subprocess.run([*command, *extra], capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                return result.stdout

            self.assertIn("2 samples, 2 gVCFs", run("--dry-run"))
            self.assertFalse(output.exists())
            self.assertFalse(Path(str(fasta) + ".fai").exists())
            run()
            dest = output / "MaizeJoint-pilot"
            self.assertTrue((dest / "vcf/MaizeJoint-pilot.raw.vcf.gz.tbi").is_file())
            rows = (dest / "qc/final_qc_summary.tsv").read_text().splitlines()[1:]
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[0].split("\t")[1:3], ["2", "1"])
            self.assertIn("SKIP gather\n", run())
