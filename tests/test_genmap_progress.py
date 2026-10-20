# test_genmap_progress.py - one forward-only GenMap stage bar across index, map and target runs
from pathlib import Path

import pytest

from genomic_uniquity_pipeline.pipeline import (
    GENMAP_FORWARD_SHARE,
    GENMAP_INDEX_SECONDS_PER_GB,
    GenMapProgress,
    genmap_index_seconds,
)


class FakeBar:
    def __init__(self):
        self.shown = 0.0
        self.history: list[float] = []
        self.timed: list[tuple[float, float, float, str | None]] = []
        self.status = ""
        self.printed: list[str] = []

    def set_subprogress(self, done, total, status=None):
        self.shown = done / total
        self.history.append(self.shown)
        if status is not None:
            self.status = status

    def begin_timed_span(self, start, end, seconds, status=None):
        self.timed.append((start, end, seconds, status))
        self.history.append(start)
        if status is not None:
            self.status = status

    def update(self, status=None):
        if status is not None:
            self.status = status

    def print(self, message):
        self.printed.append(message)


INDEX_LINES = [
    "/panel/a.fna",
    "Input fits into int32_t (<2GB), algorithm will need about `6n` main memory.",
    "Create fwd Index ... done!",
    "Create bwd Index ... done!",
]


def _run(log, map_lines):
    for line in INDEX_LINES + map_lines:
        log(line)


def test_bar_only_moves_forward_through_both_genmap_runs():
    bar = FakeBar()
    progress = GenMapProgress(bar, target_index=True)
    progress.finish("stage")

    _run(progress.genmap_log("index", "map", 200.0, per_file=False), [
        "File 164 / 288. Progress: 0.05%",
        "File 164 / 288. Progress: 50%",
        "File 164 / 288. Progress: 100%",
    ])
    for done in range(1, 4):
        progress.within("load", done, 3)
    _run(progress.genmap_log("target_index", "target_map", 15.0, per_file=False), [
        "File 1 / 20. Progress: 30%",
        "File 1 / 20. Progress: 100%",
    ])
    progress.finish("target_map")

    assert bar.history == sorted(bar.history)
    assert bar.shown == pytest.approx(1.0)
    index_start, index_end = progress.spans["index"]
    forward_end = index_start + (index_end - index_start) * GENMAP_FORWARD_SHARE
    assert bar.timed[0][:3] == pytest.approx((index_start, forward_end, 200.0 * GENMAP_FORWARD_SHARE))
    assert bar.timed[1][:2] == pytest.approx((forward_end, index_end))
    assert [t[3] for t in bar.timed] == [
        "GenMap index (forward)", "GenMap index (backward)",
        "GenMap target index (forward)", "GenMap target index (backward)",
    ]
    assert all("Progress" not in line for line in bar.printed)


def test_selected_genome_position_does_not_jump_the_map():
    bar = FakeBar()
    progress = GenMapProgress(bar, target_index=False)
    log = progress.genmap_log("index", "map", 60.0, per_file=False)
    _run(log, ["File 164 / 288. Progress: 0.05%"])
    map_start, map_end = progress.spans["map"]
    assert bar.shown == pytest.approx(map_start + (map_end - map_start) * 0.0005, abs=1e-4)
    assert bar.status == "GenMap map"


def test_per_file_maps_count_finished_files():
    bar = FakeBar()
    progress = GenMapProgress(bar, target_index=False)
    _run(progress.genmap_log("index", "map", 60.0, per_file=True), ["File 2 / 4. Progress: 50%"])
    map_start, map_end = progress.spans["map"]
    assert bar.shown == pytest.approx(map_start + (map_end - map_start) * 0.375, abs=1e-4)


@pytest.mark.parametrize("target_index", [True, False])
def test_phase_spans_tile_the_stage(target_index):
    spans = GenMapProgress(FakeBar(), target_index=target_index).spans
    assert any(name.startswith("target_") for name in spans) == target_index
    edges = list(spans.values())
    assert edges[0][0] == 0.0 and edges[-1][1] == pytest.approx(1.0)
    assert all(a[1] == pytest.approx(b[0]) for a, b in zip(edges, edges[1:]))
    assert spans["index"][1] - spans["index"][0] > 0.7


def test_index_estimate_scales_with_size_and_64_bit_mode(tmp_path: Path):
    small, large = tmp_path / "small.fna", tmp_path / "large.fna"
    with open(small, "wb") as handle:
        handle.truncate(10 ** 9)
    with open(large, "wb") as handle:
        handle.truncate(3 * 10 ** 9)
    assert genmap_index_seconds([small]) == pytest.approx(GENMAP_INDEX_SECONDS_PER_GB)
    assert genmap_index_seconds([large]) == pytest.approx(6 * GENMAP_INDEX_SECONDS_PER_GB)
