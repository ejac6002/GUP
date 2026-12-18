# --- BEGIN AGENT-ADDED CODE ---
# Author: Cursor agent (Composer/Auto session with Mohammad / Evan Jacob project)
# Notes:
#   - loading_bar() style adapted from a snippet the project owner provided in chat.
#   - StickyLoadingBar and live runtime/CPU/mem stats written for this project.
#   - Not copied from another application's source tree.
#   - See ../../ATTRIBUTION.md for third-party tool credits.
# loading_bar.py - terminal progress bar helpers
from __future__ import annotations

import json
import math
import os
import random
import select
import shutil
import signal
import subprocess
import sys
import threading
import time

try:
    import resource
except ImportError:  # Windows Python has no resource module.
    resource = None

try:
    import termios
except ImportError:  # Windows Python has no termios module.
    termios = None

try:
    import tty
except ImportError:  # Windows Python has no tty module.
    tty = None

_TTY_ERRORS: tuple[type[BaseException], ...] = (OSError, ValueError)
if termios is not None:
    _TTY_ERRORS = (termios.error, OSError, ValueError)

from collections.abc import Callable, Iterable, Iterator, Sequence
from datetime import datetime
from typing import TypeVar

from genomic_uniquity_pipeline.app.progress import format_duration, run_seconds_left

T = TypeVar("T")

# Spinner frames for the step-bar frontier (|, \, -, /).
_SPINNER_FRAMES = ("|", "\\", "-", "/")
# Soft creep is opt-in (e.g. MUP / GenMap waits): opaque waits with no real %.
# Heartbeat is 0.1s; creep every 10–55 ticks (~1–5.5s) by 0.01–0.11% and
# cap at 95% so the bar does not look finished before the real stage completes.
_SOFT_CREEP_EVERY_MIN = 10
_SOFT_CREEP_EVERY_MAX = 55
_SOFT_STEP_PCT_MIN = 0.01
_SOFT_STEP_PCT_MAX = 0.11
_SOFT_STAGE_CAP = 0.95
# Timed spans (opaque tools with a known typical duration) reach this share of
# their span at the expected time, then slow toward the end without reaching it.
_TIMED_SPAN_ON_TIME = 0.9
# Default sticky-bar redraw / spinner cadence.
_HEARTBEAT_SECONDS = 0.1
# Walking the process table is the slow part of a stats tick. Once a second
# is enough for the CPU readout and keeps the tick from stalling behind ps.
_CPU_SAMPLE_SECONDS = 1.0
_QUIT_PROMPT = 'type "QUIT" to quit: '
_INPUT_PAUSE_SECONDS = 8.0
_QUIT_COMMAND = "QUIT"
_INVALID_INPUT_TEXT = "INVALID INPUT"
_INVALID_REFRESHES = 10
# Fixed left column so step + pipeline bars share the same start column.
# Wide enough for names like "GenMap: k-mer evidence" / "Primer3 and SeqKit".
_LEFT_LABEL_WIDTH = 32
# Desktop app reads JSON progress lines. Subprogress can fire per item, so
# repeat events are held unless the step moves by 1% or this long has passed.
_UI_EVENT_INTERVAL = 0.25


def ui_events_enabled() -> bool:
    """True when the desktop app asked the pipeline for JSON progress lines."""
    return os.environ.get("GUP_UI_EVENTS", "").strip().lower() in {"1", "true", "yes"}


_event_lock = threading.Lock()


def write_ui_event(event: dict) -> None:
    """Write one progress object as a single stderr line."""
    try:
        line = json.dumps(event, separators=(",", ":")) + "\n"
    except (TypeError, ValueError):
        return
    try:
        with _event_lock:
            sys.stderr.write(line)
            sys.stderr.flush()
    except OSError:
        pass


def timed_span_fraction(elapsed: float, expected: float) -> float:
    """Share of a timed span to show after ``elapsed`` of ``expected`` seconds.

    Linear up to ``_TIMED_SPAN_ON_TIME`` at the expected time; an overrun keeps
    moving, ever slower, but never reports the span as finished.
    """
    ratio = max(0.0, float(elapsed)) / max(1e-6, float(expected))
    if ratio <= 1.0:
        return _TIMED_SPAN_ON_TIME * ratio
    return 1.0 - (1.0 - _TIMED_SPAN_ON_TIME) * math.exp(-(ratio - 1.0))


def loading_bar(
    iterable: Iterable[T],
    prefix: str = "Loading:",
    suffix: str = "Complete",
    length: int = 30,
) -> Iterator[T]:

    """Yield items while redrawing an in-place progress bar."""
    items = list(iterable)
    total = len(items)

    if total == 0:
        sys.stdout.write(f"\r{prefix} |{'█' * length}| 100.0% {suffix}\n")
        sys.stdout.flush()
        return

    for i, item in enumerate(items):

        yield item
        # Calculate progress metrics
        percent = float(i + 1) / total
        filled_length = int(length * percent)

        # Use block character '█' for the filled portion
        bar = "█" * filled_length + "-" * (length - filled_length)

        # \r brings the cursor to the front; flush=True forces immediate terminal printing
        sys.stdout.write(f"\r{prefix} |{bar}| {percent:.1%}")
        sys.stdout.flush()

    print(f" {suffix}")  # Print a newline at completion


def _rss_mb() -> float:
    if resource is None:
        return _windows_rss_mb()

    usage = resource.getrusage(resource.RUSAGE_SELF)
    # macOS reports bytes; Linux reports kilobytes.

    if sys.platform == "darwin":
        return usage.ru_maxrss / (1024 * 1024)

    return usage.ru_maxrss / 1024


def _windows_rss_mb() -> float:
    """Working set in MB. Windows has no resource.getrusage."""
    if sys.platform != "win32":
        return 0.0
    try:
        import ctypes

        class _MemoryCounters(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong),
                ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        counters = _MemoryCounters()
        counters.cb = ctypes.sizeof(counters)
        handle = ctypes.windll.kernel32.GetCurrentProcess()
        ok = ctypes.windll.psapi.GetProcessMemoryInfo(
            handle, ctypes.byref(counters), counters.cb
        )
        if not ok:
            return 0.0
        return counters.WorkingSetSize / (1024 * 1024)
    except (AttributeError, OSError):
        return 0.0


def _process_tree_pids(root_pid: int) -> list[int]:
    """Return ``root_pid`` plus all descendant PIDs (best-effort via ``ps``)."""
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
    seen: set[int] = set()
    while stack:
        pid = stack.pop()
        if pid in seen:
            continue
        seen.add(pid)
        ordered.append(pid)
        stack.extend(children.get(pid, ()))
    return ordered or [root_pid]


def _sample_cpu_percent(pid: int) -> float | None:
    """Return process-tree CPU as a 0–100% share of all logical cores.

    ``ps`` reports %cpu per core (so a fully busy 6-core tree can read ~600).
    Divide by ``os.cpu_count()`` so the sticky bar stays on a 0–100 scale.
    """
    pids = _process_tree_pids(pid)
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


class StickyLoadingBar:
    """Dual progress bars pinned to the bottom terminal rows.

    Top bar: current step fill (percent). Bottom bar: pipeline stage count
    as ``n/N`` (no percent). Optional stats + quit prompt sit below.
    """

    def __init__(
        self,
        total: int,
        prefix: str = "Pipeline:",
        suffix: str = "Complete",
        length: int | None = None,
        status: str = "",
        show_stats: bool = True,
        stats_interval: float = _HEARTBEAT_SECONDS,
        enable_quit: bool = True,
        stage_weights: Sequence[float] | None = None,
        on_quit: Callable[[], None] | None = None,
        on_event: Callable[[dict], None] | None = None,
        stage_names: Sequence[str] | None = None,
        expected_cpu: float | None = None,
    ) -> None:

        self.total = max(0, int(total))
        self.current = 0  # completed pipeline stages
        self.prefix = prefix
        self.suffix = suffix
        self._fixed_length = None if length is None else max(1, int(length))
        self.length = self._fixed_length or 30
        self.status = status
        self.show_stats = show_stats
        self.stats_interval = max(0.05, float(stats_interval))
        self._stage_weights = self._normalize_weights(stage_weights, self.total)
        self._planned = (
            [max(0.0, float(value)) for value in stage_weights]
            if stage_weights is not None and len(stage_weights) == self.total
            else []
        )
        self._stage_names = (
            [str(name) for name in stage_names]
            if stage_names is not None and len(stage_names) == self.total
            else []
        )
        self._measured = False
        self.stage_seconds: dict[str, float] = {}
        self._on_quit = on_quit
        self._on_event = on_event
        self._last_event_at = 0.0
        self._last_event_frac = -1.0
        self._last_event_stage = -1
        self._last_event_status: str | None = None
        self._last_cpu_sample_at = 0.0
        self._tty = hasattr(sys.stdout, "isatty") and sys.stdout.isatty()
        self._stdin_tty = (
            enable_quit
            and self._tty
            and hasattr(sys.stdin, "isatty")
            and sys.stdin.isatty()
        )
        self._rows = 24
        self._cols = 80
        self._active = False
        self._lock = threading.RLock()
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._input_thread: threading.Thread | None = None
        self._started = time.monotonic()
        self._step_started = self._started
        self._pid = os.getpid()
        self._cpu_percent = 0.0
        # Plan assumes this percent of the machine is busy (0–100). A lower
        # live sample stretches the countdown; item pace does not, because
        # that pace is already the machine's real speed.
        self._expected_cpu = None if expected_cpu is None else max(1.0, min(100.0, float(expected_cpu)))
        self._cpu_ewma: float | None = None
        self._cpu_samples = 0
        self._frame = 0
        self._soft_creep_in = random.randint(_SOFT_CREEP_EVERY_MIN, _SOFT_CREEP_EVERY_MAX)
        self._layout_rows = 0
        self._layout_cols = 0
        # Step bar (0..1). Soft creep only touches this, and only when enabled.
        self._step_frac = 0.0
        self._soft_creep_enabled = False
        self._soft_creep_during_subprogress = False
        self._soft_creep_floor = 0.0
        self._soft_creep_ceiling = _SOFT_STAGE_CAP
        self._subprogress_active = False
        # (started, expected_seconds, span_start, span_end) while a timed span runs.
        self._timed_span: tuple[float, float, float, float] | None = None
        self._item_done: int | None = None
        self._item_total: int | None = None
        self._item_label = ""
        self._quit_buffer = ""
        self._input_pause_until = 0.0
        self._quit_requested = False
        self._invalid_refreshes_left = 0
        self._termios_backup = None
        self._resize_pending = False
        self._prev_sigwinch = None
        # Extra rows above the sticky zone to wipe on relayout (wrapped debris).
        self._resize_clear_pad = 2

    def __enter__(self) -> "StickyLoadingBar":

        self._refresh_size_unlocked()
        self._active = True
        self._started = time.monotonic()
        self._step_started = self._started
        self._cpu_percent = _sample_cpu_percent(self._pid) or 0.0
        self._soft_creep_in = random.randint(_SOFT_CREEP_EVERY_MIN, _SOFT_CREEP_EVERY_MAX)

        if self._tty:
            self._install_sigwinch()
            # Hide cursor so resize/redraw does not leave a blinking block mid-bar.
            sys.stdout.write("\033[?25l")
            sys.stdout.flush()
            self._apply_scroll_region_unlocked(force=True)
            self._draw()
            self._thread = threading.Thread(target=self._heartbeat, name="sticky-bar-stats", daemon=True)
            self._thread.start()
            if self._stdin_tty:
                self._enable_cbreak()
                self._input_thread = threading.Thread(
                    target=self._input_loop, name="sticky-bar-quit", daemon=True
                )
                self._input_thread.start()
        elif self._on_event is not None:
            # Pipes have no terminal to redraw, but the desktop app still needs
            # timed spans and the step bar to move between real updates.
            self._thread = threading.Thread(
                target=self._heartbeat, name="sticky-bar-stats", daemon=True
            )
            self._thread.start()

        return self

    def __exit__(self, exc_type, exc, tb) -> bool:
        self._stop.set()
        self._restore_sigwinch()

        if self._thread is not None:
            self._thread.join(timeout=1.5)
            self._thread = None
        if self._input_thread is not None:
            self._input_thread.join(timeout=1.5)
            self._input_thread = None

        self._restore_tty()

        with self._lock:
            if self._active and self._tty:
                self._refresh_size_unlocked()
                # Full teardown: drop scroll region and erase sticky zone to EOS.
                sys.stdout.write("\033[r")
                sticky_start = max(1, self._rows - self._reserved_rows() + 1)
                sys.stdout.write(f"\033[{sticky_start};1H\033[0J")
                if exc_type is None and (self.total == 0 or self.current >= self.total):
                    self._step_frac = 1.0
                    self.current = self.total
                    self.status = self.suffix
                    sys.stdout.write(f"\033[{self._step_row()};1H\033[2K{self._step_line()}")
                    sys.stdout.write(f"\033[{self._pipeline_row()};1H\033[2K{self._pipeline_line()}")
                    if self.show_stats:
                        sys.stdout.write(f"\033[{self._stats_row()};1H\033[2K{self._stats_line()}")
                    if self._stdin_tty:
                        sys.stdout.write(f"\033[{self._quit_row()};1H\033[2K")
                    sys.stdout.write(f"\033[{self._pad_row()};1H\033[2K\n")
                else:
                    sys.stdout.write(f"\033[{self._pad_row()};1H\n")

                sys.stdout.write("\033[?25h")  # show cursor again
                sys.stdout.flush()
            elif self._active and exc_type is None:
                print(f"{self.prefix} {self.suffix}")

            self._active = False
        return False

    def _install_sigwinch(self) -> None:
        """Ask for an immediate relayout when the terminal size changes (chat open/close)."""
        sigwinch = getattr(signal, "SIGWINCH", None)
        if sigwinch is None:
            self._prev_sigwinch = None
            return
        try:
            self._prev_sigwinch = signal.signal(sigwinch, self._on_sigwinch)
        except (ValueError, OSError):
            # Not a main thread, or platform without SIGWINCH.
            self._prev_sigwinch = None

    def _restore_sigwinch(self) -> None:
        if self._prev_sigwinch is None:
            return
        try:
            signal.signal(signal.SIGWINCH, self._prev_sigwinch)
        except (ValueError, OSError):
            pass
        self._prev_sigwinch = None

    def _on_sigwinch(self, signum, frame) -> None:
        # Signal-safe: only set a flag. Drawing happens on the heartbeat/draw path.
        self._resize_pending = True

    def _enable_cbreak(self) -> None:
        if termios is None or tty is None:
            self._termios_backup = None
            self._stdin_tty = False
            return
        try:
            fd = sys.stdin.fileno()
            self._termios_backup = termios.tcgetattr(fd)
            tty.setcbreak(fd)
        except _TTY_ERRORS:
            self._termios_backup = None
            self._stdin_tty = False

    def _restore_tty(self) -> None:
        if self._termios_backup is None or termios is None:
            self._termios_backup = None
            return
        try:
            termios.tcsetattr(sys.stdin.fileno(), termios.TCSADRAIN, self._termios_backup)
        except _TTY_ERRORS:
            pass
        self._termios_backup = None

    def _input_paused(self) -> bool:
        return time.monotonic() < self._input_pause_until

    def _note_typing(self) -> None:
        self._input_pause_until = time.monotonic() + _INPUT_PAUSE_SECONDS

    def _input_loop(self) -> None:
        fd = sys.stdin.fileno()
        while not self._stop.is_set() and not self._quit_requested:
            try:
                ready, _, _ = select.select([fd], [], [], 0.2)
            except (OSError, ValueError):
                break
            if not ready:
                continue
            try:
                data = os.read(fd, 64)
            except OSError:
                break
            if not data:
                break
            for byte in data:
                ch = chr(byte) if 0 <= byte < 256 else ""
                payload = None
                with self._lock:
                    if not self._active or self._quit_requested:
                        return
                    if byte in (3,):
                        self._trigger_quit_unlocked()
                        return
                    if self._invalid_refreshes_left > 0:
                        continue
                    self._note_typing()
                    if byte in (10, 13):
                        submitted = self._quit_buffer.strip()
                        self._quit_buffer = ""
                        if submitted.upper() == _QUIT_COMMAND:
                            self._trigger_quit_unlocked()
                            return
                        if submitted:
                            self._invalid_refreshes_left = _INVALID_REFRESHES
                            self._input_pause_until = 0.0
                        payload = self._draw_unlocked()
                    else:
                        if byte in (127, 8):
                            self._quit_buffer = self._quit_buffer[:-1]
                        elif byte == 27:
                            self._quit_buffer = ""
                        elif ch.isprintable() and len(self._quit_buffer) < 32:
                            self._quit_buffer += ch
                        payload = self._draw_unlocked()
                self._publish(payload)

    def _trigger_quit_unlocked(self) -> None:
        if self._quit_requested:
            return
        self._quit_requested = True
        self._stop.set()
        self._quit_buffer = ""
        callback = self._on_quit
        try:
            sys.stdout.write("\033[r")
            sticky_start = max(1, self._rows - self._reserved_rows() + 1)
            sys.stdout.write(f"\033[{sticky_start};1H\033[0J")
            sys.stdout.write('QUIT received — stopping pipeline\n')
            sys.stdout.flush()
        except OSError:
            pass
        self._active = False
        backup = self._termios_backup
        self._termios_backup = None
        if backup is not None and termios is not None:
            try:
                termios.tcsetattr(sys.stdin.fileno(), termios.TCSADRAIN, backup)
            except _TTY_ERRORS:
                pass
        if callback is not None:
            try:
                callback()
            except Exception:
                pass
        try:
            os.killpg(os.getpgid(0), signal.SIGTERM)
        except AttributeError:
            # Windows has no process groups.
            os.kill(os.getpid(), signal.SIGTERM)
        except ProcessLookupError:
            os.kill(os.getpid(), signal.SIGTERM)

    def _reserved_rows(self) -> int:
        # step bar + pipeline bar + optional stats + optional quit + pad
        rows = 2 + 1
        if self.show_stats:
            rows += 1
        if self._stdin_tty:
            rows += 1
        return rows

    def _step_row(self) -> int:
        return self._rows - self._reserved_rows() + 1

    def _pipeline_row(self) -> int:
        return self._step_row() + 1

    def _stats_row(self) -> int:
        return self._pipeline_row() + 1

    def _quit_row(self) -> int:
        return self._pipeline_row() + (2 if self.show_stats else 1)

    def _pad_row(self) -> int:
        return self._rows

    def _apply_scroll_region_unlocked(self, *, force: bool = False) -> bool:
        """Re-pin the scroll region after a resize and erase orphan sticky lines.

        Opening/closing the Cursor chat (or any IDE panel) changes the terminal
        height. Absolute-positioned sticky lines from the old height become
        frozen duplicates in the log area. Wipe from the highest sticky zone
        we may have used through end-of-screen, then redraw at the new bottom.
        """
        if not self._tty:
            return False

        pending = self._resize_pending
        if pending:
            self._resize_pending = False
            force = True

        old_rows, old_cols = self._layout_rows, self._layout_cols
        # Size already refreshed by caller, or refresh here for SIGWINCH path.
        self._refresh_size_unlocked()
        changed = force or self._rows != old_rows or self._cols != old_cols
        if not changed:
            return False

        reserved = self._reserved_rows()
        # Disable scroll region so clears are not clipped.
        sys.stdout.write("\033[r")

        clear_from = max(1, self._rows - reserved + 1 - self._resize_clear_pad)
        if old_rows:
            clear_from = min(
                clear_from,
                max(1, old_rows - reserved + 1 - self._resize_clear_pad),
            )
        # Erase cursor → end of screen: kills orphan bars left at the old bottom.
        sys.stdout.write(f"\033[{clear_from};1H\033[0J")

        top_end = max(1, self._rows - reserved)
        sys.stdout.write(f"\033[1;{top_end}r")
        sys.stdout.write(f"\033[{top_end};1H")
        self._layout_rows = self._rows
        self._layout_cols = self._cols
        return True

    def _heartbeat(self) -> None:

        while not self._stop.wait(self.stats_interval):
            # Let Cursor finish panel animation before measuring size.
            if self._resize_pending:
                time.sleep(0.08)

            now = time.monotonic()
            sample = None
            if now - self._last_cpu_sample_at >= _CPU_SAMPLE_SECONDS:
                self._last_cpu_sample_at = now
                sample = _sample_cpu_percent(self._pid)

            payloads: list[dict | None] = []
            with self._lock:
                if sample is not None:
                    self._cpu_percent = sample
                    if sample >= 1.0:
                        self._cpu_samples += 1
                        if self._cpu_ewma is None:
                            self._cpu_ewma = sample
                        else:
                            self._cpu_ewma = 0.6 * self._cpu_ewma + 0.4 * sample

                showing_invalid = self._invalid_refreshes_left > 0
                if self._input_paused() and not showing_invalid and not self._resize_pending:
                    continue

                self._frame = (self._frame + 1) % len(_SPINNER_FRAMES)
                self._timed_span_tick_unlocked()
                if (
                    self._soft_creep_enabled
                    and (self._soft_creep_during_subprogress or not self._subprogress_active)
                    and not showing_invalid
                ):
                    self._soft_creep_in -= 1
                    if self._soft_creep_in <= 0:
                        self._creep_step_unlocked()
                        self._soft_creep_in = random.randint(
                            _SOFT_CREEP_EVERY_MIN, _SOFT_CREEP_EVERY_MAX
                        )

                if self._active:
                    payloads.append(self._draw_unlocked())
                    if self._invalid_refreshes_left > 0:
                        self._invalid_refreshes_left -= 1
                        if self._invalid_refreshes_left == 0:
                            payloads.append(self._draw_unlocked())
            for payload in payloads:
                self._publish(payload)

    def enable_soft_creep(
        self,
        *,
        during_subprogress: bool = False,
        floor: float | None = None,
        ceiling: float | None = None,
    ) -> None:
        """Allow fake step-bar creep (opaque tools with no progress signal).

        ``during_subprogress=True`` keeps creeping while ``set_subprogress`` is
        active (e.g. BLAST chunk waits), limited to ``[floor, ceiling]``.
        """
        with self._lock:
            self._soft_creep_enabled = True
            self._soft_creep_during_subprogress = bool(during_subprogress)
            if floor is not None:
                self._soft_creep_floor = max(0.0, min(1.0, float(floor)))
            if ceiling is not None:
                self._soft_creep_ceiling = max(
                    self._soft_creep_floor, min(1.0, float(ceiling))
                )
            else:
                self._soft_creep_ceiling = _SOFT_STAGE_CAP
            if self._step_frac < self._soft_creep_floor:
                self._step_frac = self._soft_creep_floor
            self._soft_creep_in = random.randint(_SOFT_CREEP_EVERY_MIN, _SOFT_CREEP_EVERY_MAX)

    def disable_soft_creep(self) -> None:
        """Stop fake creep on the step bar."""
        with self._lock:
            self._soft_creep_enabled = False
            self._soft_creep_during_subprogress = False
            self._soft_creep_floor = 0.0
            self._soft_creep_ceiling = _SOFT_STAGE_CAP
            self._step_frac = min(self._step_frac, _SOFT_STAGE_CAP)

    def _refresh_size_unlocked(self) -> None:
        size = shutil.get_terminal_size(fallback=(self._cols, self._rows))
        # During IDE panel animation Cursor can briefly report tiny/zero sizes.
        # Ignore those so we do not destroy the scroll region mid-transition.
        if size.lines >= 8 and size.columns >= 20:
            self._rows = size.lines
            self._cols = size.columns
        else:
            self._rows = max(8, self._rows)
            self._cols = max(20, self._cols)

        if self._fixed_length is not None:
            self.length = self._fixed_length
            return

        left_w = _LEFT_LABEL_WIDTH
        # Same bar body length for both lines; size from the wider right-hand suffix.
        right_step = len(" || 100.00%")
        right_pipe = len(f" || {self.current}/{max(self.total, 1)}")
        overhead = left_w + max(right_step, right_pipe)
        self.length = max(10, self._cols - 1 - overhead)

    def _pipeline_busy(self) -> bool:
        return self.total == 0 or self.current < self.total

    def _format_left(self, name: str) -> str:
        """Pad/truncate the name into a fixed column shared by both bars."""
        name = (name or "working").strip() or "working"
        if len(name) > _LEFT_LABEL_WIDTH:
            name = name[: max(1, _LEFT_LABEL_WIDTH - 1)] + "…"
        return name.ljust(_LEFT_LABEL_WIDTH)

    def _creep_step_unlocked(self) -> None:
        if not self._soft_creep_enabled:
            return
        if self._subprogress_active and not self._soft_creep_during_subprogress:
            return
        if not self._pipeline_busy():
            self._step_frac = 1.0
            return
        ceiling = self._soft_creep_ceiling
        if self._step_frac >= ceiling:
            return
        floor = self._soft_creep_floor
        if self._step_frac < floor:
            self._step_frac = floor
        step = random.uniform(_SOFT_STEP_PCT_MIN, _SOFT_STEP_PCT_MAX) / 100.0
        self._step_frac = min(ceiling, self._step_frac + step)

    def begin_timed_span(
        self,
        span_start: float,
        span_end: float,
        expected_seconds: float,
        status: str | None = None,
    ) -> None:
        """Move the step bar from ``span_start`` toward ``span_end`` over ~``expected_seconds``.

        For tools that print no progress but have a predictable duration. Never
        moves the bar backwards; the next ``set_subprogress`` call ends the span.
        """
        with self._lock:
            start = max(0.0, min(1.0, float(span_start)))
            end = max(start, min(1.0, float(span_end)))
            self._timed_span = (time.monotonic(), max(1.0, float(expected_seconds)), start, end)
            self._subprogress_active = True
            self._step_frac = max(self._step_frac, start * 0.999)
            if status is not None:
                self.status = status
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def _timed_span_tick_unlocked(self) -> None:
        if self._timed_span is None:
            return
        started, expected, start, end = self._timed_span
        frac = timed_span_fraction(time.monotonic() - started, expected)
        self._step_frac = max(self._step_frac, (start + (end - start) * frac) * 0.999)

    def set_subprogress(
        self,
        done: int,
        total: int,
        status: str | None = None,
        *,
        span_start: float = 0.0,
        span_end: float = 1.0,
    ) -> None:
        """Drive the top (step) bar from real work.

        Soft creep is paused unless ``enable_soft_creep(during_subprogress=True)``
        was set; then the creep floor rises with real progress.
        """
        with self._lock:
            self._timed_span = None
            self._subprogress_active = True
            self._measured = True
            total = max(1, int(total))
            frac = max(0.0, min(1.0, float(done) / float(total)))
            start = max(0.0, min(1.0, float(span_start)))
            end = max(start, min(1.0, float(span_end)))
            self._step_frac = (start + (end - start) * frac) * 0.999
            if self._soft_creep_during_subprogress:
                self._soft_creep_floor = max(self._soft_creep_floor, self._step_frac)
            if status is not None:
                self.status = status
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def end_subprogress(self, status: str | None = None) -> None:
        """Mark the current step complete on the top bar (pipeline unchanged)."""
        with self._lock:
            self._timed_span = None
            self._step_frac = 1.0
            self._subprogress_active = False
            self._item_done = None
            self._item_total = None
            self._item_label = ""
            self._soft_creep_in = random.randint(_SOFT_CREEP_EVERY_MIN, _SOFT_CREEP_EVERY_MAX)
            if status is not None:
                self.status = status
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def begin_subprogress(self, status: str | None = None) -> None:
        """Start a real-progress step on the top bar."""
        with self._lock:
            self._timed_span = None
            self._subprogress_active = True
            self._measured = False
            self._step_frac = 0.0
            if status is not None:
                self.status = status
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def set_item_progress(
        self,
        done: int,
        total: int,
        label: str = "markers",
    ) -> None:
        """Show an x/n work counter on the stats line next to the pid."""
        with self._lock:
            self._item_done = max(0, int(done))
            self._item_total = max(0, int(total))
            self._item_label = str(label or "").strip()
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def clear_item_progress(self) -> None:
        """Hide the stats-line x/n counter."""
        with self._lock:
            self._item_done = None
            self._item_total = None
            self._item_label = ""
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def _render_bar(self, *, spin: bool) -> str:
        """Step bar: ▒ fill with a |\\-/ spinner at the frontier while busy."""
        length = max(0, self.length)
        if length <= 0:
            return ""
        frac = max(0.0, min(1.0, self._step_frac))
        if frac <= 0.0:
            filled = 0
        elif frac >= 0.999:
            filled = length
        else:
            filled = max(1, min(length, int(frac * length)))
        remaining = length - filled
        if spin and remaining > 0:
            tip = _SPINNER_FRAMES[self._frame % len(_SPINNER_FRAMES)]
            return ("▒" * filled) + tip + ("-" * (remaining - 1))
        if spin and remaining == 0 and length > 0:
            tip = _SPINNER_FRAMES[self._frame % len(_SPINNER_FRAMES)]
            return ("▒" * max(0, length - 1)) + tip
        return ("▒" * filled) + ("-" * remaining)

    @staticmethod
    def _normalize_weights(weights: Sequence[float] | None, count: int) -> list[float]:
        """Return ``count`` positive weights that sum to 1.0 (equal if omitted)."""
        count = max(0, int(count))
        if count == 0:
            return []
        if weights is None or len(weights) != count:
            return [1.0 / count] * count
        cleaned = [max(0.0, float(value)) for value in weights]
        total = sum(cleaned)
        if total <= 0:
            return [1.0 / count] * count
        return [value / total for value in cleaned]

    def _segment_widths(self, count: int) -> list[int]:
        """Split the bar body into stage slots sized by ``_stage_weights``."""
        count = max(1, int(count))
        length = max(0, self.length)
        if length == 0:
            return [0] * count

        weights = self._stage_weights
        if len(weights) != count:
            weights = [1.0 / count] * count

        # Largest-remainder so slots sum exactly to ``length``.
        raw = [weight * length for weight in weights]
        widths = [int(value) for value in raw]
        leftover = length - sum(widths)
        order = sorted(
            range(count),
            key=lambda index: (raw[index] - widths[index], weights[index]),
            reverse=True,
        )
        for index in order[:leftover]:
            widths[index] += 1
        # Prefer at least 1 cell for any stage with non-zero weight when possible.
        if length >= count:
            for index, weight in enumerate(weights):
                if weight > 0 and widths[index] == 0:
                    donor = max(range(count), key=lambda i: widths[i])
                    if widths[donor] > 1:
                        widths[donor] -= 1
                        widths[index] += 1
        return widths

    def _pipeline_bar(self) -> str:
        """Pipeline bar: completed=█, current stage slot fills with ░ from step progress.

        The last cell of the active stage slot is always ``|`` so you can see where
        the current step is supposed to end without changing the bar width.
        """
        if self.total <= 0:
            return "█" * self.length

        widths = self._segment_widths(self.total)
        parts: list[str] = []
        pending_frac = max(0.0, min(1.0, self._step_frac))

        for index, width in enumerate(widths):
            if width <= 0:
                continue
            if index < self.current:
                parts.append("█" * width)
            elif index == self.current and self.current < self.total:
                # Current stage owns its weighted slice; ░ grows across it.
                filled = int(pending_frac * width)
                if pending_frac > 0 and filled == 0 and width > 0:
                    filled = 1
                if pending_frac >= 0.999:
                    filled = width
                filled = max(0, min(width, filled))
                cells = list(("░" * filled) + ("-" * (width - filled)))
                # Goal marker: end of this stage's allocated slot.
                cells[-1] = "|"
                parts.append("".join(cells))
            else:
                parts.append("-" * width)

        body = "".join(parts)
        if len(body) < self.length:
            body += "-" * (self.length - len(body))
        return body[: self.length]

    def _step_line(self) -> str:
        left = self._format_left(self.status)
        busy = self._pipeline_busy()
        bar = self._render_bar(spin=busy)
        pct = self._step_frac * 100.0
        text = f"{left} |{bar}| {pct:.2f}%"
        return text[: max(1, self._cols - 1)]

    def _pipeline_line(self) -> str:
        if self.total <= 0:
            count = "0/0"
        else:
            count = f"{self.current}/{self.total}"
        left = self._format_left(self.prefix)
        bar = self._pipeline_bar()
        text = f"{left} |{bar}| {count}"
        return text[: max(1, self._cols - 1)]

    def _stats_line(self) -> str:
        now = time.monotonic()
        elapsed = format_duration(now - self._started)
        text = (
            f"runtime {elapsed}  cpu {self._cpu_percent:.0f}%  "
            f"mem {_rss_mb():.0f}MB  pid {self._pid}"
        )
        left = self._remaining_unlocked(now)
        if left is not None:
            text += f"  left {format_duration(left)}"
        if self._item_done is not None and self._item_total is not None:
            label = f"{self._item_label} " if self._item_label else ""
            text = f"{text}  {label}{self._item_done}/{self._item_total}"
        return text[: max(1, self._cols - 1)]

    def _quit_line(self) -> str:
        if self._invalid_refreshes_left > 0:
            text = _INVALID_INPUT_TEXT
        else:
            text = f"{_QUIT_PROMPT}{self._quit_buffer}"
        return text[: max(1, self._cols - 1)]

    def _draw_unlocked(self) -> dict | None:

        if not self._active:
            return
        self._refresh_size_unlocked()

        if self._tty:
            self._apply_scroll_region_unlocked()
            sys.stdout.write(f"\033[{self._step_row()};1H\033[2K{self._step_line()}")
            sys.stdout.write(f"\033[{self._pipeline_row()};1H\033[2K{self._pipeline_line()}")
            if self.show_stats:
                sys.stdout.write(f"\033[{self._stats_row()};1H\033[2K{self._stats_line()}")
            if self._stdin_tty:
                sys.stdout.write(f"\033[{self._quit_row()};1H\033[2K{self._quit_line()}")
            sys.stdout.write(f"\033[{self._pad_row()};1H\033[2K")
            if self._stdin_tty and self._input_paused() and self._invalid_refreshes_left <= 0:
                col = min(self._cols, len(_QUIT_PROMPT) + len(self._quit_buffer) + 1)
                sys.stdout.write(f"\033[{self._quit_row()};{col}H")
            else:
                sys.stdout.write(f"\033[{max(1, self._rows - self._reserved_rows())};1H")
            sys.stdout.flush()
        else:
            # A pipe is the desktop app's log. Carriage-return bar redraws would
            # land in that log, so progress goes out through on_event instead.
            if self._on_event is None:
                sys.stdout.write(f"\r{self._step_line()} | {self._pipeline_line()}")
                sys.stdout.flush()
        return self._maybe_emit_unlocked()

    def _publish(self, payload: dict | None) -> None:
        """Deliver one progress event without holding the bar lock.

        The desktop app reads these lines from a pipe. Writing while the lock
        is held stalls every other update for as long as that pipe is full.
        """
        if not payload or self._on_event is None:
            return
        try:
            self._on_event(payload)
        except Exception:
            pass

    def _maybe_emit_unlocked(self) -> dict | None:
        """Build a progress event, throttled so per-item updates do not flood."""
        if self._on_event is None:
            return None
        now = time.monotonic()
        if (
            now - self._last_event_at < _UI_EVENT_INTERVAL
            and self.current == self._last_event_stage
            and self.status == self._last_event_status
            and abs(self._step_frac - self._last_event_frac) < 0.01
        ):
            return None
        payload = {
            "type": "progress",
            "stage": self.status,
            "stage_index": self.current,
            "stage_total": self.total,
            "step_frac": round(self._step_frac, 4),
            "elapsed": round(max(0.0, now - self._started), 1),
            "cpu": round(self._cpu_percent),
            "mem_mb": round(_rss_mb()),
        }
        left = self._remaining_unlocked(now)
        if left is not None:
            payload["remaining"] = round(left, 1)
        if self._item_done is not None and self._item_total is not None:
            payload["item_done"] = self._item_done
            payload["item_total"] = self._item_total
            payload["item_label"] = self._item_label
        self._last_event_at = now
        self._last_event_frac = self._step_frac
        self._last_event_stage = self.current
        self._last_event_status = self.status
        return payload

    def _draw(self) -> None:

        with self._lock:
            payload = self._draw_unlocked()
        self._publish(payload)

    def update(self, current: int | None = None, status: str | None = None) -> None:

        with self._lock:
            if current is not None:
                self.current = max(0, min(self.total, int(current)))
            if status is not None:
                self.status = status
                self._step_frac = 0.0
                self._subprogress_active = False
                self._measured = False
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def advance(self, status: str = "", amount: float = 1.0) -> None:
        """Complete one pipeline stage on the bottom bar."""
        del amount  # weighted amounts removed; each advance is one stage
        with self._lock:
            now = time.monotonic()
            step_elapsed = max(0.0, now - self._step_started)
            step_name = status or self.status or "step"
            self.stage_seconds[step_name] = round(step_elapsed, 1)
            stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            self.current = min(self.total, self.current + 1)
            self._timed_span = None
            self._step_frac = 0.0
            self._subprogress_active = False
            self._soft_creep_enabled = False
            self._item_done = None
            self._item_total = None
            self._item_label = ""
            if status:
                self.status = status
            self._step_started = now
            self._measured = False
            payload = self._draw_unlocked() if not self._input_paused() else None
            message = (
                f"[{stamp}] completed {step_name} "
                f"(took {format_duration(step_elapsed)}; "
                f"stage {self.current}/{self.total})"
            )
        self._publish(payload)
        self.print(message)

    def revise_stage_seconds(self, updates: dict[str, float]) -> None:
        """Replace the planned seconds of stages that have not finished yet.

        The pipeline calls this once M.U.P. knows how many regions it found,
        so Primer3 and SeqKit stop using the pair cap as a stand-in.
        """
        with self._lock:
            if not self._planned or not self._stage_names:
                return
            index = {name: slot for slot, name in enumerate(self._stage_names)}
            changed = False
            for name, seconds in updates.items():
                slot = index.get(str(name))
                if slot is None or slot < self.current:
                    continue
                self._planned[slot] = max(0.5, float(seconds))
                changed = True
            if not changed:
                return
            self._stage_weights = self._normalize_weights(self._planned, self.total)
            payload = self._draw_unlocked() if not self._input_paused() else None
        self._publish(payload)

    def _pace_stretch_unlocked(self) -> float:
        """Scale a plan-based guess when the run is getting less CPU than it counted on."""
        expected = self._expected_cpu
        observed = self._cpu_ewma
        if expected is None or observed is None or self._cpu_samples < 3 or observed < 8.0:
            return 1.0
        return min(4.0, max(0.5, float(expected) / float(observed)))

    def _remaining_unlocked(self, now: float) -> float | None:
        """Seconds left from the plan, replaced by measured progress once it exists.

        Item counts (genomes, regions, locate jobs) set the pace directly.
        Until those exist, the plan is stretched by the CPU the run is
        actually getting. Past the plan, with still no item count, a short
        tail keeps the clock moving instead of dropping it.
        """
        if not self._planned:
            return None
        elapsed = max(0.0, now - self._step_started)
        if self._item_total:
            done = self._item_done or 0
            fraction = done / self._item_total
            return run_seconds_left(
                self._planned, self.current, elapsed, fraction,
                measured=True, items_done=done,
            )
        stretch = self._pace_stretch_unlocked()
        planned = [value * stretch for value in self._planned]
        left = run_seconds_left(
            planned, self.current, elapsed, self._step_frac,
            measured=self._measured, items_done=0,
        )
        if left is not None:
            return left
        if self.current >= len(planned):
            return 0.0
        stage_plan = max(planned[self.current], 1.0)
        fraction = timed_span_fraction(elapsed, stage_plan)
        if fraction < 0.05:
            return None
        tail = elapsed * (1.0 - fraction) / fraction
        return tail + sum(planned[self.current + 1:])
    def print(self, message: str = "") -> None:
        """Print a log line above the sticky bars.

        When the shared tool-output log is enabled, the same line is mirrored
        there so Python stages (MUP, GenMap, …) show up alongside
        external-tool stdout.
        """
        try:
            from .tool_output import append_tool_output, tool_output_enabled

            if tool_output_enabled() and message:
                append_tool_output(message)
        except Exception:
            pass

        with self._lock:
            if not self._active:
                print(message)
                return

            if self._tty:
                self._refresh_size_unlocked()
                self._apply_scroll_region_unlocked()
                reserved = self._reserved_rows()
                sys.stdout.write(f"\033[{self._rows - reserved};1H")
                print(message)
                payload = self._draw_unlocked()
            else:
                print(message)
                payload = None
        self._publish(payload)


# Example usage simulating a task (python -m genomic_uniquity_pipeline.loading_bar)
if __name__ == "__main__":
    items = list(range(0, 50))

    for item in loading_bar(items):
        time.sleep(0.02)  # Simulate work

    print()
    stages = [
        "MUP",
        "coordinate_recovery",
        "GenMap",
        "filters",
        "Primer3",
        "reports",
    ]

    with StickyLoadingBar(len(stages), prefix="Pipeline:", suffix="Complete") as bar:

        for name in stages:
            bar.print(f"starting {name}")
            time.sleep(0.4)
            bar.advance(status=name)
            time.sleep(0.2)
# --- END AGENT-ADDED CODE ---
