"""Budget simultaneous JVMs against available memory and CPU allocation."""
from pathlib import Path
import os
import psutil

GIB = 1024**3


def capacity():
    available = psutil.virtual_memory().available
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    root = Path("/sys/fs/cgroup")
    membership = Path("/proc/self/cgroup")
    if not membership.exists():
        return cpus, available
    for line in membership.read_text().splitlines():
        _, controllers, relative = line.split(":", 2)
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
                        value = limit.read_text().strip()
                        if value != "max":
                            available = min(available, max(0, int(value) - int(usage.read_text())))
                    quota = directory / ("cpu.max" if v2 else "cpu.cfs_quota_us")
                    if quota.is_file():
                        fields = quota.read_text().split()
                        if fields[0] not in ("max", "-1"):
                            period = fields[1] if v2 else (directory / "cpu.cfs_period_us").read_text()
                            cpus = min(cpus, max(1, int(fields[0]) // int(period)))
    return cpus, available


def plan(cpus, available, memory_cap, jobs_cap):
    if min(cpus, memory_cap or 1, jobs_cap or 1) < 1 or memory_cap == 0 or jobs_cap == 0:
        raise ValueError("Resource caps must be positive")
    budget = int(min(available / GIB, memory_cap or float("inf")) * 0.75)
    if budget < 4:
        raise ValueError("Insufficient available memory: need at least 6 GiB for one JVM with native headroom")
    heap = min(8, budget // 2)
    jobs = min(max(1, cpus // 2), budget // (2 * heap), jobs_cap or 20, 20)
    return heap, jobs
