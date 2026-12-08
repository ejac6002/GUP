# --- BEGIN AGENT-ADDED CODE ---
# tool_output.py - shared live log for external tool stdout/stderr
from __future__ import annotations

import argparse
import os
import shlex
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

_LOCK = threading.Lock()
_LOG_PATH: Path | None = None
_TOOL_OUTPUT_NAME = "tool_output.log"
_TOOL_OUTPUT_WINDOW_TITLE = "GUP tool output"
_WATCH_END_SENTINEL = "# GUP tool-output watcher stop\n"
_WAIT_INTERVAL = 0.03


def tool_output_log_name() -> str:
    return _TOOL_OUTPUT_NAME


def tool_output_enabled() -> bool:
    return _LOG_PATH is not None


def enable_tool_output_log(path: Path) -> Path:
    """Create/truncate the shared tool log and enable mirroring for this process."""
    global _LOG_PATH
    path = path.expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("# Genomic Uniquity Pipeline — live tool output\n", encoding="utf-8")
    with _LOCK:
        _LOG_PATH = path
    return path


def disable_tool_output_log() -> None:
    """Stop mirroring and signal any tool-output watcher to exit."""
    global _LOG_PATH
    with _LOCK:
        path = _LOG_PATH
        _LOG_PATH = None
    if path is None:
        return
    try:
        with path.open("a", encoding="utf-8", errors="replace") as fh:
            fh.write(_WATCH_END_SENTINEL)
            fh.flush()
    except OSError:
        pass


def append_tool_output(text: str) -> None:
    """Append text to the shared log when enabled (thread-safe)."""
    if not text:
        return
    with _LOCK:
        path = _LOG_PATH
        if path is None:
            return
        with path.open("a", encoding="utf-8", errors="replace") as fh:
            fh.write(text)
            if not text.endswith("\n"):
                fh.write("\n")
            fh.flush()


def log_command_banner(argv: list[str]) -> None:
    if not tool_output_enabled():
        return
    command = shlex.join(str(part) for part in argv)
    append_tool_output(f"\n===== {command} =====\n")


def mirror_file_to_tool_output(path: Path, *, label: str | None = None) -> None:
    """Append a finished tool output file to the live log (e.g. blastn -out)."""
    if not tool_output_enabled() or not path.is_file():
        return
    if label:
        append_tool_output(f"--- {label}: {path.name} ---")
    try:
        append_tool_output(path.read_text(encoding="utf-8", errors="replace"))
    except OSError:
        append_tool_output(f"(could not read {path})")


def _terminal_width(fallback: int = 80) -> int:
    try:
        return max(8, shutil.get_terminal_size(fallback=(fallback, 24)).columns)
    except OSError:
        return fallback


def _wait_frame_line(dot_count: int, width: int) -> str:
    """One growing line of dots: ``.``, ``..``, … up to ``width`` characters."""
    width = max(1, int(width))
    count = max(1, min(int(dot_count), width))
    return "." * count


def _clear_wait_line() -> None:
    """Erase the current wait animation without leaving it in scrollback."""
    sys.stdout.write("\r\033[2K")
    sys.stdout.flush()


def _draw_wait_line(dot_count: int, width: int) -> None:
    # Stay on one line (\r only). \033[K clears any leftover wider previous frame.
    sys.stdout.write("\r" + _wait_frame_line(dot_count, width) + "\033[K")
    sys.stdout.flush()


def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    return True


def watch_tool_output_log(
    log_path: Path,
    *,
    parent_pid: int | None = None,
    interval: float = _WAIT_INTERVAL,
) -> None:
    """Follow ``log_path`` with a single growing ``.`` / ``..`` / … wait line while idle.

    The wait line is redrawn in-place and cleared before real log text, so it is
    not left in scrollback. Exits when ``parent_pid`` dies or the end sentinel is
    written to the log.
    """
    log_path = log_path.expanduser().resolve()
    dot_count = 1
    offset = 0
    sys.stdout.write("\033[?25l")
    sys.stdout.flush()
    try:
        while True:
            if parent_pid is not None and not _pid_alive(parent_pid):
                break

            width = _terminal_width()
            try:
                size = log_path.stat().st_size
            except OSError:
                _draw_wait_line(dot_count, width)
                dot_count = 1 if dot_count >= width else dot_count + 1
                time.sleep(interval)
                continue

            if size < offset:
                offset = 0

            if size > offset:
                _clear_wait_line()
                with log_path.open("r", encoding="utf-8", errors="replace") as fh:
                    fh.seek(offset)
                    chunk = fh.read()
                    offset = fh.tell()
                if chunk:
                    if _WATCH_END_SENTINEL in chunk:
                        before, _sep, _after = chunk.partition(_WATCH_END_SENTINEL)
                        if before:
                            sys.stdout.write(before)
                            if not before.endswith("\n"):
                                sys.stdout.write("\n")
                            sys.stdout.flush()
                        break
                    sys.stdout.write(chunk)
                    if not chunk.endswith("\n"):
                        sys.stdout.write("\n")
                    sys.stdout.flush()
                dot_count = 1
                continue

            _draw_wait_line(dot_count, width)
            dot_count = 1 if dot_count >= width else dot_count + 1
            time.sleep(interval)
    except KeyboardInterrupt:
        pass
    finally:
        _clear_wait_line()
        sys.stdout.write("\033[?25h")
        sys.stdout.flush()


def open_tool_output_terminal(log_path: Path) -> str | None:
    """Open a dedicated Terminal.app window (80×30) and live-follow ``log_path``.

    Returns ``\"opened\"`` on success, or ``None`` on failure. Always opens a
    new window via ``do script``; existing Terminal windows are never closed or
    resized (only the new tab's window gets the custom title and 80×30).
    """
    log_path = log_path.expanduser().resolve()
    # Keep the venv launcher path — Path.resolve() follows symlinks to the bare
    # uv/cpython binary and drops site-packages (ModuleNotFoundError).
    python = str(Path(sys.executable))
    from .app.config_form import repo_root

    project_root = repo_root()
    package_parent = Path(__file__).resolve().parent.parent
    parent_pid = os.getpid()

    def _sh_escape(value: str) -> str:
        return value.replace("\\", "\\\\").replace('"', '\\"')

    python_q = _sh_escape(python)
    root_q = _sh_escape(str(project_root))
    source_q = _sh_escape(str(package_parent))
    log_q = _sh_escape(str(log_path))
    title_escaped = _sh_escape(_TOOL_OUTPUT_WINDOW_TITLE)
    watch_cmd = (
        f'clear; printf \'\\033]0;{title_escaped}\\007\'; '
        f'cd "{root_q}" && '
        f'PYTHONPATH="{source_q}${{PYTHONPATH:+:$PYTHONPATH}}" '
        f'"{python_q}" -m genomic_uniquity_pipeline.tool_output '
        f'--watch "{log_q}" --parent-pid {parent_pid}'
    )
    watch_cmd_as = watch_cmd.replace("\\", "\\\\").replace('"', '\\"')
    script = f'''
tell application "Terminal"
    set targetTitle to "{title_escaped}"

    activate
    set newTab to do script "{watch_cmd_as}"
    delay 0.15
    set newWin to window of newTab
    try
        set custom title of newTab to targetTitle
    end try
    try
        set custom title of newWin to targetTitle
    end try
    try
        set number of columns of newWin to 80
        set number of rows of newWin to 30
    end try
    return "opened"
end tell
'''
    try:
        result = subprocess.run(
            ["osascript", "-e", script],
            check=False,
            capture_output=True,
            text=True,
            timeout=20,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if result.returncode != 0:
        return None
    return "opened"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Genomic Uniquity tool-output helpers")
    parser.add_argument(
        "--watch",
        metavar="LOG",
        help="Follow a tool_output.log with a growing . / .. / ... wait line",
    )
    parser.add_argument(
        "--parent-pid",
        type=int,
        default=None,
        help="Exit the watcher when this pipeline PID is no longer running",
    )
    args = parser.parse_args(argv)
    if args.watch:
        watch_tool_output_log(Path(args.watch), parent_pid=args.parent_pid)
        return 0
    parser.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
# --- END AGENT-ADDED CODE ---
