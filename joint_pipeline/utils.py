from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Iterable, Sequence


def timestamp() -> str:
    return dt.datetime.now().strftime("%Y%m%d_%H%M%S")


def natural_key(value: str) -> list[object]:
    import re

    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", value)]


def chromosome_label(contig: str) -> str:
    return contig if contig.lower().startswith("chr") else f"chr{contig}"


def human_gib(size: int) -> str:
    return f"{size / 1024**3:.2f} GiB"


def ensure_executable(path: Path, label: str) -> None:
    if not path.is_file() or not os.access(path, os.X_OK):
        raise RuntimeError(f"{label} is missing or not executable: {path}")


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def md5_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def quote_command(command: Sequence[object]) -> str:
    return shlex.join([str(x) for x in command])


class CommandRunner:
    def __init__(self, log_path: Path, dry_run: bool = False):
        self.log_path = log_path
        self.dry_run = dry_run
        log_path.parent.mkdir(parents=True, exist_ok=True)

    def log(self, message: str) -> None:
        line = f"[{dt.datetime.now().isoformat(timespec='seconds')}] {message}"
        print(line, flush=True)
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(line + "\n")

    def run(
        self,
        command: Sequence[object],
        *,
        cwd: Path | None = None,
        env: dict[str, str] | None = None,
    ) -> None:
        rendered = quote_command(command)
        self.log(f"RUN {rendered}")
        if self.dry_run:
            return
        merged_env = os.environ.copy()
        if env:
            merged_env.update(env)
        with self.log_path.open("a", encoding="utf-8") as log:
            process = subprocess.run(
                [str(x) for x in command],
                cwd=cwd,
                env=merged_env,
                stdout=log,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
        if process.returncode:
            raise RuntimeError(f"Command failed with exit code {process.returncode}: {rendered}")

    def run_shell(self, command: str) -> None:
        self.log(f"RUN /bin/bash -o pipefail -c {shlex.quote(command)}")
        if self.dry_run:
            return
        with self.log_path.open("a", encoding="utf-8") as log:
            process = subprocess.run(
                ["/bin/bash", "-o", "pipefail", "-c", command],
                stdout=log,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
        if process.returncode:
            raise RuntimeError(f"Pipeline failed with exit code {process.returncode}: {command}")

    def capture(self, command: Sequence[object]) -> str:
        rendered = quote_command(command)
        self.log(f"CHECK {rendered}")
        process = subprocess.run(
            [str(x) for x in command],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if process.returncode:
            raise RuntimeError(
                f"Command failed with exit code {process.returncode}: {rendered}\n{process.stderr.strip()}"
            )
        return process.stdout


def partial_vcf(path: Path) -> Path:
    if path.name.endswith(".vcf.gz"):
        return path.with_name(path.name[:-7] + ".partial.vcf.gz")
    return path.with_name(path.name + ".partial")


def move_vcf_bundle(temporary: Path, final: Path, create_md5: bool) -> None:
    temporary.replace(final)
    for suffix in (".tbi", ".csi"):
        source = Path(str(temporary) + suffix)
        if source.exists():
            source.replace(Path(str(final) + suffix))
    source_md5 = Path(str(temporary) + ".md5")
    if source_md5.exists():
        source_md5.replace(Path(str(final) + ".md5"))
    elif create_md5:
        atomic_write_text(
            Path(str(final) + ".md5"),
            md5_file(final) + "  " + final.name + "\n",
        )


def backup_existing(path: Path) -> Path:
    base = f"{path.name}.backup_{timestamp()}"
    backup = path.with_name(base)
    counter = 1
    while backup.exists():
        backup = path.with_name(f"{base}_{counter}")
        counter += 1
    path.replace(backup)
    return backup


def remove_generated(path: Path) -> None:
    if path.is_dir():
        shutil.rmtree(path)
    elif path.exists():
        path.unlink()


def write_json(path: Path, data: dict[str, object]) -> None:
    atomic_write_text(path, json.dumps(data, indent=2, sort_keys=True) + "\n")


def die(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(2)


def joined(items: Iterable[object]) -> str:
    return ", ".join(str(x) for x in items)
