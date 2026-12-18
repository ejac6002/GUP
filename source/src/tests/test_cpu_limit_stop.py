"""Stopping a run stops the process that was started, including on Windows."""
from __future__ import annotations

import subprocess
import sys
import time

from genomic_uniquity_pipeline.cpu_limit import stop_process_tree


def test_stop_process_tree_ends_a_child():
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
    try:
        stop_process_tree(proc.pid)
        proc.wait(timeout=8)
    except Exception:
        proc.kill()
        proc.wait(timeout=5)
        raise
    assert proc.returncode is not None
    assert proc.poll() is not None
    time.sleep(0)
