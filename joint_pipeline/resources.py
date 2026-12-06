"""Budget simultaneous JVMs against available memory and CPU allocation."""
from pathlib import Path
import os
import psutil

GIB = 1024**3


def _parse_memory_stat(stat_file: Path) -> dict[str, int]:
    stats: dict[str, int] = {}
    try:
        for line in stat_file.read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) == 2:
                try:
                    stats[parts[0]] = int(parts[1])
                except ValueError:
                    continue
    except OSError:
        pass
    return stats


def _reclaimable_page_cache(directory: Path, v2: bool, usage: int) -> int:
    stats = _parse_memory_stat(directory / "memory.stat")
    if not stats:
        return 0
    if v2:
        if "file" in stats:
            reclaimable = max(0, stats["file"] - stats.get("shmem", 0))
        else:
            reclaimable = stats.get("inactive_file", 0)
    else:
        total_file = stats.get("total_inactive_file", 0) + stats.get("total_active_file", 0)
        local_file = stats.get("inactive_file", 0) + stats.get("active_file", 0)
        if total_file and total_file <= usage:
            reclaimable = total_file
        elif local_file:
            reclaimable = local_file
        elif "total_cache" in stats and stats["total_cache"] <= usage:
            reclaimable = max(0, stats["total_cache"] - stats.get("total_shmem", 0))
        elif "cache" in stats:
            reclaimable = max(0, stats["cache"] - stats.get("shmem", 0))
        else:
            reclaimable = 0
    return min(usage, max(0, reclaimable))


def cgroup_capacity(
    cpus: int,
    available: int,
    root: Path = Path("/sys/fs/cgroup"),
    membership: Path = Path("/proc/self/cgroup"),
) -> tuple[int, int]:
    if not membership.exists():
        return cpus, available
    try:
        lines = membership.read_text(encoding="utf-8").splitlines()
    except OSError:
        return cpus, available
    for line in lines:
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        _, controllers, relative = parts
        v2 = not controllers
        for controller in ([""] if v2 else controllers.split(",")):
            if controller not in ("", "cpu", "memory"):
                continue
            bases = [root] if v2 else [root / controller, root / controllers]
            for base in bases:
                group = base / relative.strip("/")
                for directory in (group, *group.parents):
                    if not directory.is_relative_to(base):
                        break
                    limit = directory / ("memory.max" if v2 else "memory.limit_in_bytes")
                    usage = directory / ("memory.current" if v2 else "memory.usage_in_bytes")
                    if limit.is_file() and usage.is_file():
                        try:
                            value = limit.read_text(encoding="utf-8").strip()
                            if value != "max":
                                raw_usage = int(usage.read_text(encoding="utf-8").strip())
                                reclaimable = _reclaimable_page_cache(directory, v2, raw_usage)
                                effective_usage = max(0, raw_usage - reclaimable)
                                available = min(available, max(0, int(value) - effective_usage))
                        except (OSError, ValueError):
                            pass
                    quota = directory / ("cpu.max" if v2 else "cpu.cfs_quota_us")
                    if quota.is_file():
                        try:
                            fields = quota.read_text(encoding="utf-8").split()
                            if fields and fields[0] not in ("max", "-1"):
                                period = (
                                    fields[1]
                                    if v2
                                    else (directory / "cpu.cfs_period_us").read_text(encoding="utf-8")
                                )
                                cpus = min(cpus, max(1, int(fields[0]) // int(period)))
                        except (OSError, ValueError, IndexError, ZeroDivisionError):
                            pass
    return cpus, available


def capacity():
    available = psutil.virtual_memory().available
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    return cgroup_capacity(cpus, available)


def plan(cpus, available, memory_cap, jobs_cap):
    if min(cpus, memory_cap or 1, jobs_cap or 1) < 1 or memory_cap == 0 or jobs_cap == 0:
        raise ValueError("Resource caps must be positive")
    budget = int(min(available / GIB, memory_cap or float("inf")) * 0.75)
    if budget < 4:
        raise ValueError("Insufficient available memory: need at least 6 GiB for one JVM with native headroom")
    heap = min(8, budget // 2)
    jobs = min(max(1, cpus // 2), budget // (2 * heap), jobs_cap or 20, 20)
    return heap, jobs
