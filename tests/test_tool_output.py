# test_tool_output.py - shared live tool log helpers
from unittest.mock import patch

from genomic_uniquity_pipeline import tool_output
from genomic_uniquity_pipeline.adapters import execute
from genomic_uniquity_pipeline.tool_output import (
    append_tool_output,
    disable_tool_output_log,
    enable_tool_output_log,
    log_command_banner,
    mirror_file_to_tool_output,
    open_tool_output_terminal,
    tool_output_enabled,
)


def setup_function() -> None:
    disable_tool_output_log()


def teardown_function() -> None:
    disable_tool_output_log()


def test_enable_and_append(tmp_path):
    log = enable_tool_output_log(tmp_path / "tool_output.log")
    assert tool_output_enabled()
    assert log.is_file()
    append_tool_output("hello")
    log_command_banner(["echo", "hi"])
    text = log.read_text(encoding="utf-8")
    assert "hello" in text
    assert "echo hi" in text


def test_execute_tees_when_enabled(tmp_path):
    log = enable_tool_output_log(tmp_path / "tool_output.log")
    out = tmp_path / "stdout.txt"
    execute(["/bin/echo", "primer-like"], stdout=out)
    assert out.read_text(encoding="utf-8").strip() == "primer-like"
    assert "primer-like" in log.read_text(encoding="utf-8")


def test_mirror_file(tmp_path):
    log = enable_tool_output_log(tmp_path / "tool_output.log")
    blob = tmp_path / "blast.tsv"
    blob.write_text("q\ts\t100\n", encoding="utf-8")
    mirror_file_to_tool_output(blob, label="blastn")
    text = log.read_text(encoding="utf-8")
    assert "blastn" in text
    assert "q\ts\t100" in text


def test_wait_frame_is_single_growing_line():
    assert tool_output._wait_frame_line(1, 40) == "."
    assert tool_output._wait_frame_line(4, 40) == "...."
    assert tool_output._wait_frame_line(100, 40) == ("." * 40)
    assert " " not in tool_output._wait_frame_line(10, 40)


def test_disable_writes_stop_sentinel(tmp_path):
    log = enable_tool_output_log(tmp_path / "tool_output.log")
    disable_tool_output_log()
    assert not tool_output_enabled()
    assert tool_output._WATCH_END_SENTINEL in log.read_text(encoding="utf-8")


def test_open_terminal_uses_osascript(tmp_path):
    log = tmp_path / "tool_output.log"
    log.write_text("#\n", encoding="utf-8")
    with patch.object(tool_output.subprocess, "run") as run:
        run.return_value = type("R", (), {"returncode": 0, "stdout": "opened\n"})()
        assert open_tool_output_terminal(log) == "opened"
        assert run.call_args.args[0][0] == "osascript"
        script = run.call_args.args[0][2]
        assert "genomic_uniquity_pipeline.tool_output" in script
        assert "--watch" in script
        assert "--parent-pid" in script
        assert "PYTHONPATH=" in script
        assert "cd " in script
        assert "GUP tool output" in script
        assert "set newTab to do script" in script
        assert "set newWin to window of newTab" in script
        assert "number of columns of newWin to 80" in script
        assert "number of rows of newWin to 30" in script
        assert "number of columns of front window" not in script
        assert " close " not in script
        assert "tabHistory" not in script
        assert "history of t" not in script


def test_open_terminal_reports_opened_or_none(tmp_path):
    log = tmp_path / "tool_output.log"
    log.write_text("#\n", encoding="utf-8")
    with patch.object(tool_output.subprocess, "run") as run:
        run.return_value = type("R", (), {"returncode": 0, "stdout": ""})()
        assert open_tool_output_terminal(log) == "opened"
        run.return_value = type("R", (), {"returncode": 1, "stdout": ""})()
        assert open_tool_output_terminal(log) is None


def test_sticky_bar_print_mirrors_tool_output(tmp_path):
    from genomic_uniquity_pipeline.loading_bar import StickyLoadingBar

    log = enable_tool_output_log(tmp_path / "tool_output.log")
    try:
        bar = StickyLoadingBar(1, prefix="test")
        bar.print("hello from stage")
    finally:
        disable_tool_output_log()
    assert "hello from stage" in log.read_text(encoding="utf-8")
