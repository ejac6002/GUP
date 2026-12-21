# test_stage_timing.py - sizing the pipeline bar from measured stage times
import json

import pytest

from genomic_uniquity_pipeline.pipeline import (
    apply_region_count,
    estimate_stage_seconds,
    forecast_genmap_bytes,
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


def test_panel_bytes_and_region_count_resize_the_long_stages(tmp_path):
    small = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
        target_bytes=10 * int(3.4e6), neighbor_bytes=10 * int(3.4e6),
    )
    # Same assembly count with no byte counts uses the 3.4 Mb reference size.
    counted = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
    )
    assert small["MUP"] == counted["MUP"]
    large = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
        target_bytes=10 * int(34e6), neighbor_bytes=10 * int(34e6),
    )
    # Ten times the bytes is ten times the work, and genomes past 15 Mb also pay a per-Mb premium.
    assert large["MUP"] == pytest.approx(small["MUP"] * 10 * (34 / 15))
    # Primer3 designs one region per core, so more workers shorten that part of the stage.
    # The shared-word walk does not divide by workers.
    wide = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=4,
        target_bytes=10 * int(3.4e6), neighbor_bytes=10 * int(3.4e6),
    )
    assert wide["Primer3"] == pytest.approx(small["Primer3"] - 0.6 * 100 * (1 - 1 / 4))
    assert wide["MUP"] == small["MUP"] / 4
    assert large["SeqKit"] > small["SeqKit"] * 5

    planned = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
        target_bytes=10 * int(34e6), neighbor_bytes=10 * int(34e6),
    )
    many = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
        target_bytes=10 * int(34e6), neighbor_bytes=10 * int(34e6),
        region_count=4000,
    )
    few = estimate_stage_seconds(
        n_targets=10, n_neighbors=10, max_candidates=100, workers=1,
        target_bytes=10 * int(34e6), neighbor_bytes=10 * int(34e6),
        region_count=10,
    )
    # Primer3 and SeqKit both stop at the pair cap, however many regions M.U.P. found.
    assert many["Primer3"] == planned["Primer3"]
    assert many["SeqKit"] == planned["SeqKit"]
    assert few["Primer3"] < planned["Primer3"]
    assert few["SeqKit"] < planned["SeqKit"]
    assert many["GenMap"] == planned["GenMap"]

    kept = apply_region_count(
        planned, {"Primer3": 9000.0, "SeqKit": 4000.0}, many,
        region_count=4000, max_candidates=100,
    )
    # Same panels were already timed, and the region count is above the pair cap.
    assert "Primer3" not in kept
    assert "SeqKit" not in kept
    shrunk = apply_region_count(
        planned, {"SeqKit": 4000.0}, few,
        region_count=10, max_candidates=100,
    )
    assert shrunk["SeqKit"] == 400.0

    reference = tmp_path / "GCF_ref.fna"
    other = tmp_path / "GCF_other.fna"
    neighbor = tmp_path / "neighbor.fna"
    reference.write_bytes(b">Zymoseptoria tritici\nACGT\n")
    other.write_bytes(b">Zymoseptoria tritici\nAC\n")
    neighbor.write_bytes(b">Pyrenophora teres\nAAAA\n")
    cfg = {
        "coordinate_reference": "GCF_ref.fna",
        "mappability": {"neighbor_index_genomes_per_species": 1, "target_index_genomes": 2},
    }
    index_bytes, target_bytes = forecast_genmap_bytes(
        cfg, [reference, other], [neighbor], None,
    )
    assert index_bytes == reference.stat().st_size + neighbor.stat().st_size
    assert target_bytes == reference.stat().st_size + other.stat().st_size


def test_a_virus_panel_with_blast_off_is_measured_in_seconds():
    quiet = estimate_stage_seconds(
        n_targets=39, n_neighbors=67, max_candidates=100, workers=8,
        seqkit_mode="per_assembly",
        target_bytes=227_000, neighbor_bytes=390_000,
        genmap_bytes=400_000, target_index_bytes=120_000,
        blast=False, region_count=15,
    )
    assert sum(quiet.values()) < 45
    assert quiet["BLAST"] == 0.5
    assert quiet["MUP"] < 5
    assert quiet["GenMap"] < 10
    # A virus genome of a few kilobases has no meaningful shared-word walk.
    assert quiet["Primer3"] == pytest.approx(0.6 * 15 / 8, abs=0.2)
    off = estimate_stage_seconds(
        n_targets=39, n_neighbors=67, max_candidates=100, workers=8,
        seqkit_mode="per_assembly",
        target_bytes=227_000, neighbor_bytes=390_000,
        genmap_bytes=400_000, target_index_bytes=120_000,
        blast=False, genmap=False, region_count=15,
    )
    assert off["GenMap"] == 0.5
    assert off["k-mer evidence"] == 0.5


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


def _bacterial_panel(mb, regions=None, workers=10, candidates=40):
    return estimate_stage_seconds(
        n_targets=8, n_neighbors=8, max_candidates=candidates, workers=workers,
        seqkit_mode="per_assembly",
        target_bytes=int(8 * mb * 1e6), neighbor_bytes=int(8 * mb * 1e6),
        genmap_bytes=int(9 * mb * 1e6), blast=False, region_count=regions,
    )


def test_primer3_follows_genome_size_not_the_region_count():
    # 38 finished runs: Primer3 time tracked the reference genome size (r = 0.62), not the
    # number of M.U.P. regions (r = -0.1), because only max_candidates regions are designed.
    assert _bacterial_panel(3.4, regions=19399)["Primer3"] == _bacterial_panel(3.4, regions=40)["Primer3"]
    assert _bacterial_panel(7.0)["Primer3"] > 2 * _bacterial_panel(1.2)["Primer3"]


def test_a_bacterial_panel_matches_the_measured_run_time():
    # Measured median for 8 targets + 8 neighbors, workers=10, max_candidates 24-40, about 5 Mb
    # genomes: 81 s per run (range roughly 25 s to 290 s across 1-8 Mb genomes).
    total = sum(_bacterial_panel(2.5, regions=40).values())
    assert 30 < total < 90
    total = sum(_bacterial_panel(5.0, regions=40).values())
    assert 60 < total < 160
    assert _bacterial_panel(5.0, regions=40)["MUP"] == pytest.approx(0.37 * 80, rel=0.15)


def test_large_fungal_genomes_cost_more_per_megabase_than_bacterial_ones():
    # Two finished 31-35 Mb fungi ran ~2x over the linear M.U.P. rate and ~2.7x over the linear
    # GenMap rate measured on 1-8 Mb bacteria. The linear range itself must not change.
    small = _bacterial_panel(5.0, regions=40)
    huge = estimate_stage_seconds(
        n_targets=4, n_neighbors=4, max_candidates=24, workers=10, seqkit_mode="per_assembly",
        target_bytes=int(4 * 34e6), neighbor_bytes=int(4 * 34e6), genmap_bytes=int(5 * 34e6),
        blast=False, region_count=24,
    )
    assert huge["MUP"] == pytest.approx(0.37 * 272 * (34 / 15), rel=0.2)
    assert huge["GenMap"] / (170 / 1000 * 390 * 1.25) > 2.0
    assert small["GenMap"] == pytest.approx(9 * 5.0 / 1000 * 390 * 1.25, rel=0.01)
