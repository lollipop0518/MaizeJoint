import sys
import tempfile
import unittest
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from joint_pipeline.discovery import discover
from joint_pipeline.resources import GIB, plan


def fixture(root, sample, filename):
    inputs = root / "inputs"
    inputs.mkdir(exist_ok=True)
    fasta = root / "ref.fa"
    fasta.write_text(">chr1\n" + "A" * 100 + "\n")
    header = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=100>",
        '##ALT=<ID=NON_REF,Description="Represents any possible alternative allele">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample,
        "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=49\tGT:DP:GQ:PL\t0/0:20:60:0,60,600",
        "chr1\t50\t.\tA\tC,<NON_REF>\t100\t.\tDP=24\tGT:DP:AD:GQ:PL\t0/1:24:12,12,0:99:120,0,120,140,140,240",
        "chr1\t51\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:DP:GQ:PL\t0/0:20:60:0,60,600",
    ]
    plain = root / "fixture.vcf"
    plain.write_text("\n".join(header) + "\n")
    dest = inputs / filename
    pysam.tabix_compress(str(plain), str(dest))
    pysam.tabix_index(str(dest), preset="vcf")
    return inputs, fasta


class Inputs(unittest.TestCase):
    def test_arbitrary_names_and_duplicate(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fixture(root, "line-A", "legacy.1.GATK_HC.g.vcf.bgz")
            inputs, ref = fixture(root, "line_B", "renamed.gvcf.gz")
            matrix, contigs, count, *_ = discover(inputs, ref, ["1"])
            self.assertEqual((set(matrix), contigs, count), ({"line-A", "line_B"}, ["chr1"], 2))
            fixture(root, "line-A", "duplicate.vcf.gz")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                discover(inputs, ref, ["1"])

    def test_memory_budget(self):
        self.assertEqual(plan(64, 128 * GIB, 16, 3), (6, 1))
        with self.assertRaisesRegex(ValueError, "Insufficient"):
            plan(64, 4 * GIB, None, None)

    def test_missing_index(self):
        with tempfile.TemporaryDirectory() as folder:
            inputs, ref = fixture(Path(folder), "A", "unknown.gvcf.gz")
            next(inputs.glob("*.tbi")).unlink()
            with self.assertRaisesRegex(ValueError, "tabix index"):
                discover(inputs, ref, ["chr1"])

    def test_missing_contig(self):
        with tempfile.TemporaryDirectory() as folder:
            inputs, ref = fixture(Path(folder), "A", "unknown.gvcf.gz")
            with ref.open("a") as stream:
                stream.write(">chr2\nAA\n")
            with self.assertRaisesRegex(ValueError, "missing indexed contigs"):
                discover(inputs, ref, ["chr1", "chr2"])
