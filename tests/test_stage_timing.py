# test_stage_timing.py - sizing the pipeline bar from measured stage times
import json

from genomic_uniquity_pipeline.pipeline import (
    historical_stage_seconds,
    planned_stage_seconds,
    read_stage_timings,
)


def _run(archive, name, *, targets="t1", max_candidates=100, log=None, timings=None):
    run = archive / name
    run.mkdir(parents=True)
    key = {
        "uniqueness": {"targets_sha256": targets, "neighbors_sha256": "n1"},
        "design": {"max_candidates": max_candidates},
    }
    (run / "panel_fingerprint.json").write_text(json.dumps({"key": key}))
    if log is not None:
        (run / "tool_output.log").write_text(log)
    if timings is not None:
        (run / "stage_timings.json").write_text(json.dumps(timings))
    return key


def test_timings_parse_from_a_finished_runs_log(tmp_path):
    log = (
        "[2026-10-27 14:25:12] completed MUP (took 5:40; stage 2/11)\n"
        "noise line\n"
        "[2026-10-27 15:40:00] completed SeqKit (took 1:07:22; stage 9/11)\n"
        "[2026-10-27 15:50:00] completed reports (took 0:04; stage 11/11)\n"
    )
    _run(tmp_path, "run_001_clav", log=log)
    assert read_stage_timings(tmp_path / "run_001_clav") == {
        "MUP": 340.0, "SeqKit": 4042.0, "reports": 4.0,
    }
    # A run that never reached reports gives no timings.
    _run(tmp_path, "run_002_clav", log="[x] completed MUP (took 5:40; stage 2/11)\n")
    assert read_stage_timings(tmp_path / "run_002_clav") == {}


def test_history_uses_same_panels_and_rescales_for_max_candidates(tmp_path):
    def estimate(candidates):
        return {"MUP": 100.0, "SeqKit": 10.0 * candidates}

    key = _run(tmp_path, "run_001_clav", timings={"MUP": 300, "SeqKit": 1000}, max_candidates=100)
    _run(tmp_path, "run_002_clav", timings={"MUP": 999, "SeqKit": 99999}, targets="other")
    _run(tmp_path, "run_003_clav_incomplete", timings={"MUP": 1, "SeqKit": 1})
    _run(tmp_path, "run_004_other", timings={"MUP": 1, "SeqKit": 1})
    current = {**key, "design": {"max_candidates": 200}}

    history = historical_stage_seconds(tmp_path, "clav", current, estimate)

    assert history == {"MUP": 300.0, "SeqKit": 2000.0}


def test_reused_stages_shrink_to_a_sliver():
    estimate = {"MUP": 300.0, "GenMap": 600.0, "SeqKit": 3600.0, "BLAST": 400.0}
    history = {"SeqKit": 4000.0}

    assert planned_stage_seconds(estimate, history) == {
        "MUP": 300.0, "GenMap": 600.0, "SeqKit": 4000.0, "BLAST": 400.0,
    }
    assert planned_stage_seconds(estimate, history, reuse="genmap") == {
        "MUP": 1.0, "GenMap": 1.0, "SeqKit": 4000.0, "BLAST": 400.0,
    }
    assert planned_stage_seconds(estimate, history, reuse="upstream")["SeqKit"] == 1.0
