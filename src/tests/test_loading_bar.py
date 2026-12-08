# test_loading_bar.py - pipeline bar stage-end marker + step spinner fill
from genomic_uniquity_pipeline import loading_bar
from genomic_uniquity_pipeline.loading_bar import (
    StickyLoadingBar,
    _SPINNER_FRAMES,
    timed_span_fraction,
)


def test_timed_span_fraction_is_linear_then_slows_without_finishing():
    assert timed_span_fraction(0, 100) == 0.0
    assert timed_span_fraction(50, 100) == 0.45
    assert timed_span_fraction(100, 100) == 0.9
    overrun = [timed_span_fraction(t, 100) for t in (150, 200, 400, 1000)]
    assert overrun == sorted(overrun)
    assert 0.9 < overrun[0] and overrun[-1] < 1.0


def test_timed_span_moves_bar_forward_until_real_progress(monkeypatch):
    clock = {"now": 1000.0}
    monkeypatch.setattr(loading_bar.time, "monotonic", lambda: clock["now"])
    bar = StickyLoadingBar(2, length=10, enable_quit=False, show_stats=False)

    bar.begin_timed_span(0.2, 0.6, 100, status="GenMap index (forward)")
    assert round(bar._step_frac, 3) == round(0.2 * 0.999, 3)
    assert bar.status == "GenMap index (forward)"
    clock["now"] += 50
    bar._timed_span_tick_unlocked()
    assert round(bar._step_frac, 3) == round((0.2 + 0.4 * 0.45) * 0.999, 3)

    bar.set_subprogress(7, 10)
    clock["now"] += 500
    bar._timed_span_tick_unlocked()
    assert round(bar._step_frac, 3) == round(0.7 * 0.999, 3)


def test_spinner_frames():
    assert _SPINNER_FRAMES == ("|", "\\", "-", "/")


def test_pipeline_bar_marks_current_stage_end_with_pipe():
    bar = StickyLoadingBar(4, length=20, enable_quit=False, show_stats=False)
    bar.length = 20
    bar.current = 1
    bar._step_frac = 0.5
    bar._stage_weights = [0.25, 0.25, 0.25, 0.25]

    body = bar._pipeline_bar()
    assert len(body) == 20
    # Stage 0 done (█████), stage 1 active with | as its last cell.
    assert body.count("|") == 1
    widths = bar._segment_widths(4)
    end_of_current = widths[0] + widths[1] - 1
    assert body[end_of_current] == "|"
    assert "░" in body[: end_of_current + 1]


def test_step_bar_fills_with_block_and_spinner():
    bar = StickyLoadingBar(2, length=10, enable_quit=False, show_stats=False)
    bar.length = 10
    bar._step_frac = 0.5
    bar._frame = 0

    rendered = bar._render_bar(spin=True)
    assert rendered.startswith("▒▒▒▒▒")
    assert rendered[5] == "|"
    assert rendered[6:] == "----"

    bar._frame = 1
    assert bar._render_bar(spin=True)[5] == "\\"
    bar._frame = 2
    assert bar._render_bar(spin=True)[5] == "-"
    bar._frame = 3
    assert bar._render_bar(spin=True)[5] == "/"


def test_step_bar_no_spinner_when_idle():
    bar = StickyLoadingBar(2, length=10, enable_quit=False, show_stats=False)
    bar.length = 10
    bar._step_frac = 0.5
    rendered = bar._render_bar(spin=False)
    assert rendered == "▒▒▒▒▒-----"
