# Worker counts and a plain thread pool for SeqKit and BLAST.
# The old duty-cycle CPU cap and the pause-when-busy worker gate are gone.
from __future__ import annotations

import os
import signal
import subprocess
import sys
from collections.abc import Callable, Sequence
from typing import TypeVar

T = TypeVar("T")
R = TypeVar("R")


def processor_count() -> int:
    """Logical processors available to this process."""
    count = None
    process_count = getattr(os, "process_cpu_count", None)
    if process_count is not None:
        count = process_count()
    if not count:
        count = os.cpu_count()
    return max(1, int(count or 1))


def worker_count(resources: dict | None, *keys: str) -> int:
    """A worker count from config, or one per processor when that key is absent.

    A positive number is used as written. ``0`` and a missing key both mean
    the processor count, so a config can leave the machine size unset.
    """
    data = resources or {}
    names = keys or ("workers",)
    for name in names:
        if name not in data or data[name] in (None, ""):
            continue
        value = int(data[name])
        if value > 0:
            return value
    return processor_count()


def _process_tree_pids(root_pid: int) -> list[int]:
    """Return ``root_pid`` plus descendants via ``ps`` (macOS/Linux)."""
    try:
        output = subprocess.check_output(
            ["ps", "-axo", "pid=,ppid="],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return [root_pid]

    children: dict[int, list[int]] = {}
    for line in output.splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            pid = int(parts[0])
            ppid = int(parts[1])
        except ValueError:
            continue
        children.setdefault(ppid, []).append(pid)

    ordered: list[int] = []
    stack = [root_pid]
    while stack:
        pid = stack.pop()
        if pid in ordered:
            continue
        ordered.append(pid)
        stack.extend(children.get(pid, ()))
    return ordered or [root_pid]


def stop_process_tree(pid: int) -> None:
    """Stop a pipeline process and the tools it started."""
    if pid <= 0:
        return
    if sys.platform == "win32":
        subprocess.run(
            ["taskkill", "/T", "/F", "/PID", str(pid)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=False,
        )
        return
    for target in _process_tree_pids(pid):
        try:
            os.kill(target, signal.SIGTERM)
        except OSError:
            continue


def run_adaptive_pool(
    jobs: Sequence[T],
    worker_fn: Callable[[T], R],
    *,
    max_workers: int,
    on_progress: Callable[[int, int], None] | None = None,
    progress_total: int | None = None,
    progress_units: Callable[[R], int] | None = None,
    skip: Callable[[T], bool] | None = None,
    on_result: Callable[[R], None] | None = None,
    **_ignored: object,
) -> list[R]:
    """Run jobs on up to ``max_workers`` threads.

    ``on_result`` sees each result as it completes. ``skip`` is checked just
    before a job would start, so it can drop jobs made pointless by earlier
    results. A skipped job produces no result and counts as one progress unit.
    Extra keyword arguments are ignored. They used to configure a CPU pause.
    """
    from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

    total_jobs = len(jobs)
    units_total = max(1, int(progress_total) if progress_total is not None else total_jobs)
    if total_jobs == 0:
        if on_progress is not None:
            on_progress(0, units_total)
        return []

    parallel = max(1, min(int(max_workers), total_jobs))
    results: list[R] = []
    job_index = 0
    step_units = 0

    if on_progress is not None:
        on_progress(0, units_total)

    def _units_for(result: R) -> int:
        if progress_units is None:
            return 1
        return max(0, int(progress_units(result)))

    def _skip_ahead() -> None:
        nonlocal job_index, step_units
        if skip is None:
            return
        skipped = 0
        while job_index < total_jobs and skip(jobs[job_index]):
            job_index += 1
            skipped += 1
        if skipped:
            step_units += skipped
            if on_progress is not None:
                on_progress(min(step_units, units_total), units_total)

    def _fill(pool: ThreadPoolExecutor, in_flight: set) -> None:
        nonlocal job_index
        while len(in_flight) < parallel and job_index < total_jobs:
            _skip_ahead()
            if job_index >= total_jobs:
                return
            item = jobs[job_index]
            job_index += 1
            in_flight.add(pool.submit(worker_fn, item))

    with ThreadPoolExecutor(max_workers=parallel) as pool:
        in_flight: set = set()
        _fill(pool, in_flight)
        while in_flight:
            done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
            for future in done:
                result = future.result()
                results.append(result)
                if on_result is not None:
                    on_result(result)
                step_units += _units_for(result)
                if on_progress is not None:
                    on_progress(min(step_units, units_total), units_total)
            _fill(pool, in_flight)

    return results
