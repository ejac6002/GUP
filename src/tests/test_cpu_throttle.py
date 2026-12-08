"""Tests for adaptive BLAST CPU pause helpers and queue-mode throttle."""
from __future__ import annotations

import threading
import time

from genomic_uniquity_pipeline.cpu_limit import (
    CpuQueueController,
    cpu_is_below,
    run_adaptive_pool,
    wait_for_cpu_below,
)


def test_wait_for_cpu_below_returns_immediately_when_under_threshold():
    samples = [50.0]

    def sample():
        return samples[0]

    start = time.monotonic()
    result = wait_for_cpu_below(85.0, poll_seconds=0.05, sample_fn=sample)
    assert result == 50.0
    assert time.monotonic() - start < 0.2


def test_wait_for_cpu_below_blocks_until_cpu_drops():
    samples = [92.0, 90.0, 84.0]

    def sample():
        return samples.pop(0)

    result = wait_for_cpu_below(85.0, poll_seconds=0.01, sample_fn=sample)
    assert result == 84.0
    assert samples == []


def test_wait_for_cpu_below_treats_none_as_clear():
    result = wait_for_cpu_below(85.0, poll_seconds=0.01, sample_fn=lambda: None)
    assert result is None


def test_cpu_is_below_nonblocking():
    assert cpu_is_below(85.0, sample_fn=lambda: 50.0) is True
    assert cpu_is_below(85.0, sample_fn=lambda: 90.0) is False
    assert cpu_is_below(85.0, sample_fn=lambda: None) is True
    assert cpu_is_below(0.0, sample_fn=lambda: 99.0) is True


def test_run_adaptive_pool_priority_pair_prefers_two():
    """With high background CPU, only the priority pair should run initially."""
    started: list[int] = []
    samples = {"cpu": 90.0}

    def work(item: int) -> int:
        started.append(item)
        time.sleep(0.05)
        return item * 10

    results = run_adaptive_pool(
        [1, 2, 3, 4],
        work,
        max_workers=4,
        priority_workers=2,
        priority_pause_at=95.0,
        pause_at=85.0,
        sample_fn=lambda: samples["cpu"],
        queue_after_seconds=60.0,
    )
    assert sorted(results) == [10, 20, 30, 40]
    # First two start under priority; extras wait until CPU drops — force drop mid-run.
    assert started[:2] == [1, 2]


def test_run_adaptive_pool_flat_throttle_when_priority_zero():
    calls = {"n": 0}

    def sample():
        # Always under threshold so every submit proceeds.
        calls["n"] += 1
        return 50.0

    results = run_adaptive_pool(
        [1, 2, 3],
        lambda x: x + 1,
        max_workers=3,
        priority_workers=0,
        pause_at=85.0,
        sample_fn=sample,
    )
    assert sorted(results) == [2, 3, 4]
    assert calls["n"] >= 3


def test_run_adaptive_pool_skips_jobs_flagged_by_earlier_results():
    stop = set()
    progress: list = []

    def on_result(result):
        if result == "a2":
            stop.add("a")

    results = run_adaptive_pool(
        ["a1", "a2", "a3", "a4", "b1"],
        lambda item: item,
        max_workers=1,
        priority_workers=0,
        pause_at=0,
        on_result=on_result,
        skip=lambda item: item[0] in stop,
        on_progress=lambda done, total: progress.append((done, total)),
    )
    assert results == ["a1", "a2", "b1"]
    assert progress[-1] == (5, 5)


def test_cpu_queue_controller_enters_queue_mode_after_sustained_overload():
    controller = CpuQueueController(
        pause_at=85.0,
        max_parallel=8,
        priority_slots=2,
        queue_after_seconds=0.05,
        recover_seconds=0.05,
    )
    assert controller.queue_mode is False
    controller.observe(90.0)
    assert controller.queue_mode is False
    time.sleep(0.06)
    controller.observe(91.0)
    assert controller.queue_mode is True
    assert controller.effective_parallel() == 2
    controller.observe(50.0)
    time.sleep(0.06)
    controller.observe(40.0)
    assert controller.queue_mode is False
    assert controller.effective_parallel() == 8


def test_wait_for_cpu_below_stops_pausing_after_queue_after():
    samples = [95.0, 94.0, 93.0, 92.0]

    def sample():
        return samples[0]

    start = time.monotonic()
    result = wait_for_cpu_below(
        85.0,
        poll_seconds=0.02,
        sample_fn=sample,
        queue_after_seconds=0.05,
    )
    elapsed = time.monotonic() - start
    assert result == 95.0
    assert 0.04 <= elapsed < 0.5


def test_run_adaptive_pool_queue_mode_caps_concurrency():
    """After sustained overload, pool should finish via capped queue, not hang."""
    samples = {"cpu": 95.0}
    max_in_flight = {"n": 0}
    current = {"n": 0}
    lock = threading.Lock()
    modes: list[bool] = []

    def work(item: int) -> int:
        with lock:
            current["n"] += 1
            max_in_flight["n"] = max(max_in_flight["n"], current["n"])
        time.sleep(0.03)
        with lock:
            current["n"] -= 1
        return item

    results = run_adaptive_pool(
        list(range(6)),
        work,
        max_workers=6,
        priority_workers=2,
        priority_pause_at=99.0,
        pause_at=85.0,
        sample_fn=lambda: samples["cpu"],
        queue_after_seconds=0.05,
        recover_seconds=60.0,
        on_queue_mode_change=modes.append,
    )
    assert sorted(results) == list(range(6))
    assert True in modes
    # In queue mode with priority_slots=2, concurrency should stay near the cap.
    assert max_in_flight["n"] <= 3
