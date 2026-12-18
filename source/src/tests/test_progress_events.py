"""JSON progress lines for the desktop window."""
import pytest

from genomic_uniquity_pipeline import loading_bar
from genomic_uniquity_pipeline.app.progress import (
    failure_dialog_text,
    parse_progress_line,
    run_seconds_left,
    run_stats,
    stage_seconds_left,
)
from genomic_uniquity_pipeline.legacy_pipeline import PipelineError, format_run_failure, read_fasta
from genomic_uniquity_pipeline.loading_bar import StickyLoadingBar


def _bar(events, monkeypatch):
    clock = {"now": 1000.0}
    monkeypatch.setattr(loading_bar.time, "monotonic", lambda: clock["now"])
    bar = StickyLoadingBar(3, enable_quit=False, show_stats=False, on_event=events.append)
    bar._active = True
    bar._tty = False
    bar._started = clock["now"]
    return bar, clock


def test_subprogress_is_throttled_until_the_step_moves(monkeypatch):
    events = []
    bar, clock = _bar(events, monkeypatch)
    bar.set_subprogress(1, 100, status="MUP")
    assert len(events) == 1
    assert events[0]["stage"] == "MUP"
    assert events[0]["stage_index"] == 0
    assert events[0]["stage_total"] == 3

    bar.set_subprogress(2, 100, status="MUP")
    assert len(events) == 1

    bar.set_subprogress(50, 100, status="MUP")
    assert len(events) == 2
    assert events[1]["step_frac"] > 0.4

    clock["now"] += 1
    bar.advance(status="MUP")
    assert events[-1]["stage_index"] == 1
    assert events[-1]["stage"] == "MUP"


def test_ui_events_do_not_write_a_carriage_return(capsys, monkeypatch):
    events = []
    bar, _clock = _bar(events, monkeypatch)
    bar.set_subprogress(1, 2, status="GenMap")
    assert "\r" not in capsys.readouterr().out
    assert events and events[0]["stage"] == "GenMap"
    assert isinstance(events[0]["cpu"], int)
    assert isinstance(events[0]["mem_mb"], int)


def test_pipe_redraws_when_the_desktop_app_is_not_listening(capsys):
    bar = StickyLoadingBar(2, enable_quit=False, show_stats=False)
    bar._active = True
    bar._tty = False
    bar.set_subprogress(1, 2, status="GenMap")
    assert "\r" in capsys.readouterr().out


def test_parse_progress_line_accepts_events_and_skips_log_text():
    event = parse_progress_line(
        '{"type":"progress","stage":"MUP","stage_index":1,"stage_total":11,"step_frac":0.5}\n'
    )
    assert event["stage"] == "MUP"
    assert event["step_frac"] == 0.5
    assert parse_progress_line("staging target and neighbor panels") is None
    assert parse_progress_line("{not json") is None
    assert parse_progress_line('{"message":"hello"}') is None


def test_a_guess_that_has_run_out_does_not_claim_zero_left():
    assert stage_seconds_left(30, 40, 0.0, measured=False) is None
    assert stage_seconds_left(30, 10, 0.0, measured=False) == 20
    assert run_seconds_left([100.0, 50.0], 0, 25, 0.25, measured=True, items_done=3) == 125.0
    assert run_seconds_left([100.0, 50.0], 2, 0, 0.0, measured=False) == 0.0


def test_remaining_follows_measured_pace_and_a_revised_plan(monkeypatch):
    events = []
    clock = {"now": 1000.0}
    monkeypatch.setattr(loading_bar.time, "monotonic", lambda: clock["now"])
    bar = StickyLoadingBar(
        2, enable_quit=False, show_stats=False, on_event=events.append,
        stage_weights=[100.0, 500.0], stage_names=["MUP", "Primer3"],
    )
    bar._active = True
    bar._tty = False
    bar._started = clock["now"]
    bar._step_started = clock["now"]
    bar.update(status="MUP")
    assert events[-1]["remaining"] == 600.0

    clock["now"] += 10
    bar.set_item_progress(3, 10, label="MUP")
    # 10s for 30% of M.U.P. leaves ~23s here, plus the 500s Primer3 plan.
    assert events[-1]["remaining"] == 523.3

    bar.revise_stage_seconds({"Primer3": 1000})
    assert round(bar._remaining_unlocked(clock["now"]), 1) == 1023.3
    # A finished stage is not rewritten, and an unknown name is ignored.
    bar.advance(status="MUP")
    bar.revise_stage_seconds({"MUP": 5, "nope": 5})
    assert bar._planned[0] == 100.0
    assert bar._planned[1] == 1000.0


def test_a_busy_machine_stretches_the_plan_until_real_items_arrive(monkeypatch):
    events = []
    clock = {"now": 1000.0}
    monkeypatch.setattr(loading_bar.time, "monotonic", lambda: clock["now"])
    bar = StickyLoadingBar(
        2, enable_quit=False, show_stats=False, on_event=events.append,
        stage_weights=[100.0, 100.0], stage_names=["MUP", "SeqKit"],
        expected_cpu=100.0,
    )
    bar._active = True
    bar._tty = False
    bar._started = clock["now"]
    bar._step_started = clock["now"]
    bar._cpu_ewma = 50.0
    bar._cpu_samples = 3
    bar.update(status="MUP")
    # Half the expected CPU doubles the plan: 200s here, plus 200s still ahead.
    assert events[-1]["remaining"] == 400.0
    # Genomes already finished set the pace, so the CPU sample is not applied again.
    clock["now"] += 10
    bar.set_item_progress(5, 10, label="genomes")
    assert events[-1]["remaining"] == 110.0


def test_a_stage_past_its_plan_keeps_a_moving_tail(monkeypatch):
    clock = {"now": 1000.0}
    monkeypatch.setattr(loading_bar.time, "monotonic", lambda: clock["now"])
    bar = StickyLoadingBar(
        2, enable_quit=False, show_stats=False, on_event=lambda _event: None,
        stage_weights=[30.0, 50.0], stage_names=["MUP", "SeqKit"],
    )
    bar._active = True
    bar._tty = False
    bar._started = clock["now"]
    bar._step_started = clock["now"]
    clock["now"] += 40
    left = bar._remaining_unlocked(clock["now"])
    assert left is not None
    assert left > 50.0


def test_a_data_error_says_what_broke_and_how_to_fix_it(tmp_path):
    bad = tmp_path / "genome.fna"
    bad.write_text(">chr1\nACGT123\n", encoding="utf-8")
    with pytest.raises(PipelineError, match="How to fix it:") as caught:
        read_fasta(bad)
    message = format_run_failure(caught.value)
    assert message.startswith("The run stopped.")
    assert "not DNA" in message
    assert "genome.fna" in message
    log = "staging panels\n" + message + "\n"
    assert failure_dialog_text(log) == message
    assert failure_dialog_text("pipeline exited with code 1") == ""


def test_run_stats_uses_clock_time_cpu_and_memory():
    assert run_stats({"elapsed": 12}) == ("00:12", "—", "—")
    assert run_stats({"elapsed": 65, "cpu": 40, "mem_mb": 180}) == ("01:05", "40%", "180 MB")
    assert run_stats({"elapsed": 3661, "cpu": 7.4, "mem_mb": 2048.2}) == ("1:01:01", "7%", "2,048 MB")
