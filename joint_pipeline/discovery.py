"""Identify samples from VCF headers and represented contigs from tabix indexes."""
from pathlib import Path
import hashlib
import re

import pysam

from .config import ConfigError
from .utils import chromosome_label

SUFFIXES = tuple(f"{kind}.{compression}" for kind in (".g.vcf", ".gvcf", ".vcf")
                 for compression in ("gz", "bgz", "bgzf"))


def reference_lengths(fasta):
    index = Path(str(fasta) + ".fai")
    if index.exists():
        if index.stat().st_mtime_ns < fasta.stat().st_mtime_ns:
            raise ConfigError(f"Reference index predates FASTA; rebuild {index}")
        with index.open() as stream:
            return {row[0]: int(row[1]) for row in (line.split() for line in stream)}
    lengths = {}
    name = None
    with fasta.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                if name in lengths:
                    raise ConfigError(f"Duplicate FASTA contig {name}")
                lengths[name] = 0
            elif name is None:
                raise ConfigError(f"Expected uncompressed FASTA in {fasta}")
            else:
                lengths[name] += len(line.strip())
    return lengths


def discover(folder, fasta, requested, index_suffix=".tbi"):
    lengths = reference_lengths(fasta)
    selected = []
    for name in requested:
        aliases = [key for key in lengths if key.lower().removeprefix("chr") == name.lower().removeprefix("chr")]
        if name in lengths:
            selected.append(name)
        elif len(aliases) == 1:
            selected.extend(aliases)
        else:
            raise ConfigError(f"Cannot resolve reference contig {name!r}")
    if len(set(selected)) != len(selected) or any(not re.fullmatch(r"[\w.-]+", c) for c in selected):
        raise ConfigError("Contig names must be unique, filesystem-safe identifiers")
    labels = [chromosome_label(c).casefold() for c in selected]
    if len(set(labels)) != len(labels):
        raise ConfigError("Selected contigs would generate conflicting output names")
    selected = [key for key in lengths if key in selected]
    matrix = {}
    digest = hashlib.sha256()
    count = size = 0
    def fingerprint(path):
        stat = path.stat()
        digest.update(repr((str(path), stat.st_size, stat.st_mtime_ns)).encode())
    fingerprint(fasta)
    for path in sorted(folder.rglob("*")):
        if not path.is_file() or not path.name.lower().endswith(SUFFIXES):
            continue
        index = Path(str(path) + str(index_suffix))
        if not index.is_file() or index.stat().st_mtime_ns < path.stat().st_mtime_ns:
            kind = "tabix index" if index_suffix == ".tbi" else f"index ({index_suffix})"
            raise ConfigError(f"Missing or stale {kind}: {index}")
        with pysam.TabixFile(str(path), index=str(index)) as indexed:
            headers = list(indexed.header)
            columns = headers[-1].split("\t") if headers else []
            if len(columns) != 10 or columns[0] != "#CHROM":
                raise ConfigError(f"Expected single-sample gVCF: {path}")
            if not any(h.startswith(("##ALT=<ID=NON_REF,", "##ALT=<ID=*,"))
                       for h in headers):
                raise ConfigError(f"Missing gVCF symbolic reference allele declaration: {path}")
            sample = columns[-1]
            if not sample.strip() or any(c in str(path) for c in "\t\r\n"):
                raise ConfigError(f"Invalid sample or path in {path}")
            declared = dict(re.findall(r"^##contig=<ID=([^,>]+).*?length=(\d+)", "\n".join(headers), re.M))
            row = matrix.setdefault(sample, {})
            for contig in indexed.contigs:
                if contig not in selected:
                    continue
                if declared.get(contig) != str(lengths[contig]):
                    raise ConfigError(f"{path}: contig {contig} length differs from FASTA")
                if contig in row:
                    raise ConfigError(f"Duplicate {sample}/{contig}: {row[contig]} and {path}")
                row[contig] = path
        fingerprint(path)
        fingerprint(index)
        count += 1
        size += path.stat().st_size
    if not matrix:
        raise ConfigError(f"No indexed gVCFs found in {folder}")
    for sample, row in matrix.items():
        missing = set(selected) - row.keys()
        if missing:
            raise ConfigError(f"{sample}: missing indexed contigs {sorted(missing)}")
    return matrix, selected, count, size, digest.hexdigest()
