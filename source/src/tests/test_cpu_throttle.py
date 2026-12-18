"""SeqKit and BLAST share a thread pool. It runs the configured workers and can skip jobs."""
from __future__ import annotations

from genomic_uniquity_pipeline.cpu_limit import run_adaptive_pool


def test_run_adaptive_pool_runs_every_job():
    results = run_adaptive_pool(
        [1, 2, 3, 4],
        lambda item: item * 10,
        max_workers=4,
        priority_workers=2,
        pause_at=85.0,
        sample_fn=lambda: 99.0,
    )
    assert sorted(results) == [10, 20, 30, 40]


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
