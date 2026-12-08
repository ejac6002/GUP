"""Parse the pipeline's JSON progress lines. No Qt imports."""
from __future__ import annotations

import json
from collections.abc import Sequence


# Switch from the planned stage time to the stage's own pace once this much
# of it is done, or once a few items have finished (three Primer3 regions are
# enough; five percent of a long genome scan is enough).
PACE_MIN_FRACTION = 0.05
PACE_MIN_ITEMS = 3


def format_duration(seconds: float) -> str:
    """Elapsed time as ``mm:ss``, or ``h:mm:ss`` once an hour has passed."""
    seconds = max(0, int(seconds))
    hours, rem = divmod(seconds, 3600)
    minutes, secs = divmod(rem, 60)
    if hours:
        return f"{hours:d}:{minutes:02d}:{secs:02d}"
    return f"{minutes:02d}:{secs:02d}"


def stage_seconds_left(
    planned: float,
    elapsed: float,
    fraction: float,
    *,
    measured: bool,
    items_done: int = 0,
) -> float | None:
    """Seconds left in the current stage, or None when the guess has run out.

    A measured fraction (M.U.P. genomes, Primer3 regions, SeqKit jobs) replaces
    the plan. A timed guess that has already been passed stays unknown until
    real progress arrives, so the clock does not sit on zero while work continues.
    """
    planned = max(0.0, float(planned))
    elapsed = max(0.0, float(elapsed))
    fraction = max(0.0, min(1.0, float(fraction)))
    paced = measured and (
        int(items_done) >= PACE_MIN_ITEMS or fraction >= PACE_MIN_FRACTION
    )
    if paced and fraction >= 1.0:
        return 0.0
    if paced and fraction > 0.0:
        return elapsed * (1.0 - fraction) / fraction
    left = planned - elapsed
    if left > 0.0:
        return left
    return None


def run_seconds_left(
    planned: Sequence[float],
    done_stages: int,
    elapsed: float,
    fraction: float,
    *,
    measured: bool,
    items_done: int = 0,
) -> float | None:
    """Seconds left in the run: the current stage plus every stage after it."""
    planned = [max(0.0, float(value)) for value in planned]
    done = max(0, min(len(planned), int(done_stages)))
    if done >= len(planned):
        return 0.0
    current = stage_seconds_left(
        planned[done], elapsed, fraction, measured=measured, items_done=items_done,
    )
    if current is None:
        return None
    return current + sum(planned[done + 1:])


def failure_dialog_text(log: str) -> str:
    """The plain stop message from a run log, without any traceback above it."""
    marker = "The run stopped."
    start = log.rfind(marker)
    if start < 0:
        return ""
    return log[start:].strip()


def run_stats(event: dict) -> tuple[str, str, str]:
    """Elapsed time, CPU percent, and memory, each as its own display string."""
    elapsed = event.get("elapsed")
    clock = format_duration(elapsed) if isinstance(elapsed, (int, float)) else "—"
    cpu = event.get("cpu")
    cpu_text = f"{float(cpu):.0f}%" if isinstance(cpu, (int, float)) else "—"
    mem = event.get("mem_mb")
    memory = f"{round(float(mem)):,} MB" if isinstance(mem, (int, float)) else "—"
    return clock, cpu_text, memory


def parse_progress_line(line: str) -> dict | None:
    """Return a progress event, or None when the line is ordinary log text."""
    text = line.strip()
    if not text.startswith("{"):
        return None
    try:
        event = json.loads(text)
    except json.JSONDecodeError:
        return None
    if not isinstance(event, dict):
        return None
    if isinstance(event.get("panel_folders"), dict):
        return event
    if "step_frac" not in event or "stage_index" not in event or "stage_total" not in event:
        return None
    return event
