# cpu_limit.py - duty-cycle CPU cap via SIGSTOP/SIGCONT (cpulimit-style)
# plus adaptive worker headroom checks (process-tree CPU pause / priority pair).
#
# When process-tree CPU stays above the pause threshold for ``queue_after_seconds``
# (default 20s), adaptive pools switch from pause/resume waits to queue mode:
# in-flight concurrency is capped and remaining jobs stay queued until slots free
# or CPU recovers, instead of repeatedly blocking then stampeding.
from __future__ import annotations

import argparse
import os
import signal
import subprocess
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import TypeVar

T = TypeVar("T")
R = TypeVar("R")

# Sustained overload before adaptive pools stop pause/resume-waiting and queue.
DEFAULT_QUEUE_AFTER_SECONDS = 20.0
# How long CPU must stay under the pause threshold to leave queue mode.
DEFAULT_QUEUE_RECOVER_SECONDS = 3.0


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


def sample_pipeline_cpu_percent(pid: int | None = None) -> float | None:
    """Return process-tree CPU as a 0–100% share of all logical cores.

    ``ps`` reports %cpu per core (a fully busy 8-core tree can read ~800).
    Divide by ``os.cpu_count()`` so thresholds like 85 mean system-relative load.
    """
    root = os.getpid() if pid is None else pid
    pids = _process_tree_pids(root)
    try:
        output = subprocess.check_output(
            ["ps", "-o", "%cpu=", "-p", ",".join(str(p) for p in pids)],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return None

    total = 0.0
    saw_any = False
    for line in output.splitlines():
        text = line.strip()
        if not text:
            continue
        try:
            total += float(text)
            saw_any = True
        except ValueError:
            continue
    if not saw_any:
        return None
    cores = max(1, os.cpu_count() or 1)
    return min(100.0, total / cores)


def cpu_is_below(
    pause_at: float,
    *,
    pid: int | None = None,
    sample_fn: Callable[[], float | None] | None = None,
) -> bool:
    """Return True if process-tree CPU is below ``pause_at`` (or sampling failed).

    ``pause_at <= 0`` means "always allow" (no throttle).
    """
    if pause_at <= 0:
        return True
    sample = (
        sample_fn() if sample_fn is not None
        else sample_pipeline_cpu_percent(pid)
    )
    return sample is None or sample < pause_at


@dataclass
class CpuQueueController:
    """Track sustained overload and switch pause/resume → queue mode.

    While ``queue_mode`` is False, callers may block with ``wait_for_cpu_below``.
    After CPU stays at/above ``pause_at`` for ``queue_after_seconds``, ``queue_mode``
    becomes True: callers should cap concurrency and leave work queued instead of
    blocking in pause/resume polls. Queue mode clears once CPU stays below
    ``pause_at`` for ``recover_seconds``.
    """

    pause_at: float
    max_parallel: int
    priority_slots: int = 0
    queue_after_seconds: float = DEFAULT_QUEUE_AFTER_SECONDS
    recover_seconds: float = DEFAULT_QUEUE_RECOVER_SECONDS
    sample_fn: Callable[[], float | None] | None = None
    pid: int | None = None
    queue_mode: bool = False
    _overloaded_since: float | None = field(default=None, repr=False)
    _clear_since: float | None = field(default=None, repr=False)
    _on_mode_change: Callable[[bool], None] | None = field(default=None, repr=False)

    def _read(self) -> float | None:
        if self.sample_fn is not None:
            return self.sample_fn()
        return sample_pipeline_cpu_percent(self.pid)

    def _set_queue_mode(self, enabled: bool) -> None:
        if self.queue_mode == enabled:
            return
        self.queue_mode = enabled
        if self._on_mode_change is not None:
            self._on_mode_change(enabled)

    def observe(self, sample: float | None | object = ...) -> float | None:
        """Update queue-mode state from a CPU sample (reads one if omitted)."""
        if sample is ...:
            sample = self._read()
        now = time.monotonic()
        if self.pause_at <= 0:
            self._overloaded_since = None
            self._clear_since = None
            self._set_queue_mode(False)
            return sample  # type: ignore[return-value]

        overloaded = sample is not None and float(sample) >= self.pause_at
        if overloaded:
            self._clear_since = None
            if self._overloaded_since is None:
                self._overloaded_since = now
            elif (
                not self.queue_mode
                and self.queue_after_seconds > 0
                and (now - self._overloaded_since) >= self.queue_after_seconds
            ):
                self._set_queue_mode(True)
        else:
            self._overloaded_since = None
            if self.queue_mode:
                if self._clear_since is None:
                    self._clear_since = now
                elif (now - self._clear_since) >= max(0.0, self.recover_seconds):
                    self._clear_since = None
                    self._set_queue_mode(False)
            else:
                self._clear_since = None
        return sample  # type: ignore[return-value]

    def effective_parallel(self) -> int:
        """Max in-flight jobs allowed right now."""
        configured = max(1, int(self.max_parallel))
        if not self.queue_mode:
            return configured
        if self.priority_slots > 0:
            return max(1, min(configured, int(self.priority_slots)))
        return 1


def wait_for_cpu_below(
    pause_at: float,
    *,
    pid: int | None = None,
    poll_seconds: float = 0.5,
    sample_fn: Callable[[], float | None] | None = None,
    queue_after_seconds: float | None = None,
    controller: CpuQueueController | None = None,
) -> float | None:
    """Block until process-tree CPU is below ``pause_at`` (percent of all cores).

    Returns the last sample (or ``None`` if sampling failed). A failed sample
    does not block forever — one failed read is treated as clear to proceed.

    If ``queue_after_seconds`` is set (or ``controller`` enters queue mode), stop
    pause/resume-waiting after that sustained overload and return the latest
    sample so callers can queue work instead.
    """
    if controller is not None:
        if controller.queue_mode:
            return controller.observe()
        sample_fn = controller.sample_fn if sample_fn is None else sample_fn
        pid = controller.pid if pid is None else pid
        if queue_after_seconds is None:
            queue_after_seconds = controller.queue_after_seconds
        # Keep caller's pause_at (priority gates may use a higher threshold).
        # Queue-mode detection still uses controller.pause_at via observe().

    if pause_at <= 0:
        sample = sample_fn() if sample_fn is not None else sample_pipeline_cpu_percent(pid)
        if controller is not None:
            controller.observe(sample)
        return sample

    overloaded_since: float | None = None
    while True:
        sample = (
            sample_fn() if sample_fn is not None
            else sample_pipeline_cpu_percent(pid)
        )
        if controller is not None:
            # Track sustained overload against the pool pause threshold.
            controller.observe(sample)
            if controller.queue_mode:
                return sample
        if sample is None or sample < pause_at:
            return sample

        now = time.monotonic()
        if overloaded_since is None:
            overloaded_since = now
        elif (
            queue_after_seconds is not None
            and queue_after_seconds > 0
            and (now - overloaded_since) >= queue_after_seconds
        ):
            if controller is not None:
                controller._set_queue_mode(True)
            return sample
        time.sleep(max(0.05, poll_seconds))


def run_adaptive_pool(
    jobs: Sequence[T],
    worker_fn: Callable[[T], R],
    *,
    max_workers: int,
    priority_workers: int = 2,
    priority_pause_at: float = 95.0,
    pause_at: float = 85.0,
    on_progress: Callable[[int, int], None] | None = None,
    progress_total: int | None = None,
    progress_units: Callable[[R], int] | None = None,
    sample_fn: Callable[[], float | None] | None = None,
    queue_after_seconds: float = DEFAULT_QUEUE_AFTER_SECONDS,
    recover_seconds: float = DEFAULT_QUEUE_RECOVER_SECONDS,
    on_queue_mode_change: Callable[[bool], None] | None = None,
    skip: Callable[[T], bool] | None = None,
    on_result: Callable[[R], None] | None = None,
) -> list[R]:
    """Run jobs with a priority-pair adaptive CPU gate.

    ``on_result`` sees each result as it completes; ``skip`` is checked just
    before a job would start, so it can drop jobs made pointless by earlier
    results. A skipped job produces no result and counts as one progress unit.

    Up to ``priority_workers`` jobs submit under the lenient ``priority_pause_at``
    threshold. Extra workers only join when CPU is already below ``pause_at``.
    When a priority slot frees, the next job takes it.

    If ``priority_workers <= 0``, every submit waits on ``pause_at`` (flat throttle).

    After CPU stays at/above ``pause_at`` for ``queue_after_seconds``, the pool
    switches to queue mode: concurrency caps at the priority pair (or 1), remaining
    jobs stay queued, and submit no longer pause/resume-waits on CPU. Queue mode
    ends once CPU stays below ``pause_at`` for ``recover_seconds``.
    """
    from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

    total_jobs = len(jobs)
    if total_jobs == 0:
        if on_progress is not None:
            on_progress(0, max(1, progress_total or 1))
        return []

    parallel = max(1, min(int(max_workers), total_jobs))
    priority_slots = max(0, min(parallel, int(priority_workers)))
    units_total = max(1, int(progress_total) if progress_total is not None else total_jobs)
    results: list[R] = []
    job_index = 0
    step_units = 0
    controller = CpuQueueController(
        pause_at=float(pause_at),
        max_parallel=parallel,
        priority_slots=priority_slots,
        queue_after_seconds=float(queue_after_seconds),
        recover_seconds=float(recover_seconds),
        sample_fn=sample_fn,
        _on_mode_change=on_queue_mode_change,
    )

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

    def _submit(pool: ThreadPoolExecutor, in_flight: set, *, priority: bool):
        nonlocal job_index
        _skip_ahead()
        if job_index >= total_jobs:
            return None
        limit = controller.effective_parallel()
        if len(in_flight) >= limit:
            return None

        if controller.queue_mode:
            # Queue mode: never pause/resume-wait; only admit under the cap.
            controller.observe()
            if len(in_flight) >= controller.effective_parallel():
                return None
        elif priority:
            wait_for_cpu_below(
                priority_pause_at,
                sample_fn=sample_fn,
                queue_after_seconds=queue_after_seconds,
                controller=controller,
            )
            if controller.queue_mode and len(in_flight) >= controller.effective_parallel():
                return None
        elif priority_slots > 0:
            sample = controller.observe()
            if not (sample is None or pause_at <= 0 or sample < pause_at):
                # Extra workers: non-blocking refuse while hot (may enter queue mode).
                return None
        else:
            wait_for_cpu_below(
                pause_at,
                sample_fn=sample_fn,
                queue_after_seconds=queue_after_seconds,
                controller=controller,
            )
            if controller.queue_mode and len(in_flight) >= controller.effective_parallel():
                return None

        # CPU waits above can take a while; results that arrived meanwhile may skip this job.
        _skip_ahead()
        if job_index >= total_jobs:
            return None
        item = jobs[job_index]
        job_index += 1
        return pool.submit(worker_fn, item)

    def _fill(pool: ThreadPoolExecutor, in_flight: set) -> None:
        controller.observe()
        limit = controller.effective_parallel()
        if priority_slots <= 0:
            while len(in_flight) < limit:
                future = _submit(pool, in_flight, priority=False)
                if future is None:
                    break
                in_flight.add(future)
            return
        # Priority pair first (even in queue mode, up to the capped limit).
        priority_cap = min(limit, priority_slots)
        while len(in_flight) < priority_cap:
            future = _submit(pool, in_flight, priority=True)
            if future is None:
                break
            in_flight.add(future)
        if controller.queue_mode:
            return
        while len(in_flight) < limit:
            future = _submit(pool, in_flight, priority=False)
            if future is None:
                break
            in_flight.add(future)

    with ThreadPoolExecutor(max_workers=parallel) as pool:
        in_flight: set = set()
        _fill(pool, in_flight)
        while in_flight or job_index < total_jobs:
            if not in_flight:
                # Queued work remains but nothing in flight — wait briefly for CPU
                # recovery / queue-mode admit instead of busy-spinning.
                if job_index >= total_jobs:
                    break
                time.sleep(0.05)
                _fill(pool, in_flight)
                continue
            done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED, timeout=0.5)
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


class _StopRequested(BaseException):
    """Raised from the SIGTERM handler so the duty-cycle loop can exit."""


def _request_stop(signum: int, frame) -> None:
    del signum, frame
    raise _StopRequested


def _terminate_group(pgid: int) -> None:
    """Continue a stopped child group, then signal it to exit.

    The pipeline process group is separate from this limiter. SIGTERM on the
    limiter alone would leave GenMap, SeqKit, and BLAST running. Give the
    pipeline a moment to write run_status.json before a hard kill.
    """
    for sig in (signal.SIGCONT, signal.SIGTERM):
        try:
            os.killpg(pgid, sig)
        except ProcessLookupError:
            return
        except PermissionError:
            return
    deadline = time.monotonic() + 2.0
    while time.monotonic() < deadline:
        try:
            os.kill(pgid, 0)
        except ProcessLookupError:
            return
        time.sleep(0.05)
    try:
        os.killpg(pgid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        return


def run_with_cpu_limit(argv: list[str], percent: float, slice_seconds: float = 0.2) -> int:
    """Run argv while capping average CPU share to ``percent`` of one core.

    Works by alternating SIGSTOP / SIGCONT on the child process group.
    ``percent`` should be in (0, 100]; 95 means ~95% duty cycle.
    SIGTERM is handled like Ctrl-C: the child group is stopped cleanly.
    """
    if percent <= 0 or percent > 100:
        raise ValueError("percent must be in (0, 100]")

    work = percent / 100.0
    work_time = slice_seconds * work
    sleep_time = slice_seconds * (1.0 - work)

    previous = signal.signal(signal.SIGTERM, _request_stop)
    proc = None
    try:
        try:
            # Install the handler before the banner. Stop can arrive as soon as
            # that line is visible, and it has to reach the child group.
            proc = subprocess.Popen(argv, start_new_session=True)
            print(
                f"cpu_limit: running at ~{percent:.0f}% duty cycle: {' '.join(argv)}",
                flush=True,
            )
            while True:
                code = proc.poll()
                if code is not None:
                    return code

                if sleep_time <= 0:
                    time.sleep(slice_seconds)
                    continue

                time.sleep(work_time)
                if proc.poll() is not None:
                    return proc.wait()

                try:
                    os.killpg(proc.pid, signal.SIGSTOP)
                except ProcessLookupError:
                    return proc.wait()
                except PermissionError:
                    # Sandbox / restricted environments: fall back to uncapped wait.
                    time.sleep(sleep_time)
                    continue

                time.sleep(sleep_time)

                try:
                    os.killpg(proc.pid, signal.SIGCONT)
                except ProcessLookupError:
                    return proc.wait()
                except PermissionError:
                    continue
        except KeyboardInterrupt:
            if proc is not None:
                _terminate_group(proc.pid)
            return 130
        except _StopRequested:
            if proc is not None:
                _terminate_group(proc.pid)
            return 143
    finally:
        signal.signal(signal.SIGTERM, previous)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run a command under a cpulimit-style duty-cycle cap"
    )
    parser.add_argument(
        "--limit",
        type=float,
        default=float(os.environ.get("CPU_LIMIT_PERCENT", "95")),
        help="CPU duty cycle percent of one core (default: 95 or CPU_LIMIT_PERCENT)",
    )
    parser.add_argument(
        "--slice",
        type=float,
        default=0.2,
        help="Duty-cycle slice length in seconds (default: 0.2)",
    )
    parser.add_argument(
        "command",
        nargs=argparse.REMAINDER,
        help="Command to run after -- ",
    )
    args = parser.parse_args(argv)

    command = list(args.command)
    if command and command[0] == "--":
        command = command[1:]
    if not command:
        parser.error("provide a command after --")

    return run_with_cpu_limit(command, args.limit, args.slice)


if __name__ == "__main__":
    raise SystemExit(main())
