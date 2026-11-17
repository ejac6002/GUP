"""JSON progress lines for the desktop window."""
from genomic_uniquity_pipeline import loading_bar
from genomic_uniquity_pipeline.app.progress import parse_progress_line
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
