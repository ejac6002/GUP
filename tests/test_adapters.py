#test_adapters.py - tests safe subprocess execute() behavior
import sys

import pytest 

from genomic_uniquity_pipeline.adapters import execute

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

