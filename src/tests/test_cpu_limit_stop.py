"""SIGTERM on the CPU limiter stops the pipeline process group."""
import signal
import subprocess
import sys
import time


def test_sigterm_stops_the_limited_child():
    proc = subprocess.Popen(
        [
            sys.executable,
            "-m",
            "genomic_uniquity_pipeline.cpu_limit",
            "--limit",
            "100",
            "--",
            sys.executable,
            "-c",
            "import time; time.sleep(60)",
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        deadline = time.monotonic() + 5
        started = False
        assert proc.stdout is not None
        while time.monotonic() < deadline:
            line = proc.stdout.readline()
            if "cpu_limit:" in line:
                started = True
                break
        assert started, "cpu_limit did not start"
        proc.send_signal(signal.SIGTERM)
        code = proc.wait(timeout=8)
    except Exception:
        proc.kill()
        proc.wait(timeout=5)
        raise
    assert code == 143
