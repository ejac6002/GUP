#test_adapters.py - tests safe subprocess execute() behavior
import os
import signal
import sys
import time

import pytest 

from genomic_uniquity_pipeline.adapters import execute, execute_streaming

def test_execute_writes_stdout_and_strerr_files(tmp_path):
    stdout = tmp_path / "stdout.txt"
    stderr = tmp_path / "stderr.txt"
    execute([sys.executable, "-c", "import sys; print('ok'); print('warning', file=sys.stderr)"],
            stdout = stdout, stderr = stderr)
    assert stdout.read_text(encoding = "utf-8").strip() == "ok"
    assert stderr.read_text(encoding = "utf-8").strip() == "warning"

def test_execute_reports_failed_commands():
    with pytest.raises(RuntimeError, match = "Failed"):
        execute([sys.executable, "-c", "raise SystemExit(3)"])


def test_execute_streaming_reports_a_failed_tool():
    with pytest.raises(RuntimeError, match="Failed"):
        execute_streaming(
            [sys.executable, "-c", "import sys; print('nope', flush=True); sys.exit(2)"],
            log=lambda _line: None,
        )


def test_execute_streaming_returns_when_a_child_keeps_the_pipe(tmp_path):
    """GenMap forks a version-check wget that inherits stdout and can hang.

    The stream has to end when genmap itself exits, and that leftover child
    has to be stopped so the test does not leave a sleeper behind.
    """
    pidfile = tmp_path / "child.pid"
    script = """
import os, sys, time
from pathlib import Path
print("mapped", flush=True)
pidfile = Path(sys.argv[1])
if os.fork() == 0:
    pidfile.write_text(str(os.getpid()))
    time.sleep(30)
    os._exit(0)
while not pidfile.exists():
    time.sleep(0.01)
"""
    lines: list[str] = []
    started = time.monotonic()
    execute_streaming(
        [sys.executable, "-c", script, str(pidfile)],
        log=lines.append,
    )
    elapsed = time.monotonic() - started
    child = int(pidfile.read_text(encoding="utf-8"))
    deadline = time.monotonic() + 2
    while time.monotonic() < deadline:
        try:
            os.kill(child, 0)
        except ProcessLookupError:
            break
        time.sleep(0.05)
    else:
        os.kill(child, signal.SIGKILL)
        raise AssertionError("version-check style child was still running")
    assert elapsed < 5
    assert any("mapped" in line for line in lines)

