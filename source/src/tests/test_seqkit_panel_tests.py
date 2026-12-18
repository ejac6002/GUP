# test_seqkit_panel_tests.py - exact target sensitivity and the neighbor gate (seqkit_mode "per_pair")
from pathlib import Path
from types import SimpleNamespace

import pytest

import genomic_uniquity_pipeline.legacy_pipeline as legacy


def _primer(candidate_id: str, template: str | None = None, penalty: float = 0.1) -> legacy.PrimerSet:
    return legacy.PrimerSet(
        candidate_id=candidate_id,
        template_id=template or f"t_{candidate_id}",
        left="ACGTACGTACGTACGTAC",
        right="TGCATGCATGCATGCATG",
        internal=None,
        left_tm=60.0,
        right_tm=60.0,
        internal_tm=None,
        left_gc=50.0,
        right_gc=50.0,
        product_size=120,
        penalty=penalty,
        template_sequence="A" * 200,
    )


def _args(**overrides):
    base = SimpleNamespace(
        target_mismatches=3,
        neighbor_mismatches=4,
        min_target_sensitivity=1.0,
        amplicon_timeout=30,
        workers=2,
        priority_workers=0,
        priority_cpu_pause_percent=100,
        cpu_pause_percent=100,
    )
    for key, value in overrides.items():
        setattr(base, key, value)
    return base


def _panel(tmp_path: Path, n_targets: int, n_neighbors: int):
    targets = [tmp_path / f"t{i:03d}.fasta" for i in range(n_targets)]
    neighbors = [tmp_path / f"n{i:03d}.fasta" for i in range(n_neighbors)]
    for path in [*targets, *neighbors]:
        path.write_text(">x\nACGT\n", encoding="utf-8")
    return targets, neighbors


def _fake_test_one(calls, target_misses, neighbor_hits=None):
    def fake(task):
        primer, panel, assembly, levels, _out_dir, _timeout = task
        calls.append((primer.candidate_id, panel, assembly.name, tuple(levels)))
        if panel == "target":
            correct = assembly.name not in target_misses.get(primer.candidate_id, set())
        else:
            correct = assembly.name in (neighbor_hits or {}).get(primer.candidate_id, set())
        return [
            legacy.AmpliconResult(
                primer.candidate_id, panel, assembly.name, level,
                correct, (120,) if correct else (), correct, "out.fasta",
            )
            for level in levels
        ]
    return fake


def test_per_pair_is_the_default_mode(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 1, 1)
    calls: list = []
    monkeypatch.setattr(legacy, "test_one", _fake_test_one(calls, {}))
    monkeypatch.setattr(legacy, "test_assembly", lambda task: pytest.fail("per_assembly used"))
    legacy.test_primers([_primer("P1")], targets, neighbors, tmp_path, _args())
    assert len(calls) == 2


def test_unknown_seqkit_mode_is_rejected(tmp_path):
    targets, neighbors = _panel(tmp_path, 1, 1)
    with pytest.raises(legacy.PipelineError, match="seqkit_mode"):
        legacy.test_primers(
            [_primer("P1")], targets, neighbors, tmp_path, _args(seqkit_mode="fast"),
        )


def test_every_target_is_tested_and_only_gate_passers_reach_neighbors(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 3)
    calls: list = []
    monkeypatch.setattr(
        legacy, "test_one", _fake_test_one(calls, {"P_fail": {"t001.fasta"}}),
    )

    args = _args(stop_failed_pairs=False)
    results = legacy.test_primers(
        [_primer("P_fail"), _primer("P_pass")], targets, neighbors, tmp_path, args,
    )

    fail_calls = [c for c in calls if c[0] == "P_fail"]
    pass_calls = [c for c in calls if c[0] == "P_pass"]
    # Early stop off: a target miss still tests the remaining targets.
    assert sorted(c[2] for c in fail_calls) == [p.name for p in targets]
    assert all(c[1] == "target" for c in fail_calls)
    # One SeqKit run per assembly carrying the whole ladder.
    assert len(pass_calls) == len(targets) + len(neighbors)
    assert {c[3] for c in pass_calls if c[1] == "target"} == {(0, 1, 3)}
    assert {c[3] for c in pass_calls if c[1] == "neighbor"} == {(0, 2, 4)}

    rows = {
        row["candidate_id"]: row
        for row in legacy.evaluate(
            [_primer("P_fail"), _primer("P_pass")], results, targets, neighbors, args,
        )
    }
    assert rows["P_fail"]["tolerant_sensitivity"] == 0.75
    assert rows["P_fail"]["off_target_count"] is None
    assert rows["P_fail"]["specificity"] is None
    assert "neighbors not tested" in rows["P_fail"]["notes"]
    assert rows["P_fail"]["pass"] is False
    assert rows["P_pass"]["tolerant_sensitivity"] == 1.0
    assert rows["P_pass"]["off_target_count"] == 0
    assert rows["P_pass"]["pass"] is True


def test_min_target_sensitivity_allows_a_small_miss_budget(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 100, 2)
    calls: list = []
    misses = {
        "P_one_miss": {"t050.fasta"},
        "P_two_miss": {"t010.fasta", "t020.fasta"},
    }
    monkeypatch.setattr(legacy, "test_one", _fake_test_one(calls, misses))
    primers = [_primer("P_one_miss"), _primer("P_two_miss")]
    args = _args(min_target_sensitivity=0.99)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    rows = {row["candidate_id"]: row for row in legacy.evaluate(primers, results, targets, neighbors, args)}

    assert rows["P_one_miss"]["tolerant_sensitivity"] == 0.99
    assert rows["P_one_miss"]["pass"] is True
    assert legacy.result_row_class(rows["P_one_miss"]) == "pass"
    # Testing stops at the second miss, so sensitivity is only a lower bound.
    assert rows["P_two_miss"]["tolerant_sensitivity"] <= 0.98
    assert "target testing stopped early" in rows["P_two_miss"]["notes"]
    assert rows["P_two_miss"]["off_target_count"] is None
    assert rows["P_two_miss"]["pass"] is False
    assert legacy.result_row_class(rows["P_two_miss"]) == "fail"
    assert not any(c[0] == "P_two_miss" and c[1] == "neighbor" for c in calls)


def test_failed_pairs_stop_testing(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 100, 5)
    calls: list = []
    monkeypatch.setattr(legacy, "test_one", _fake_test_one(
        calls,
        {"P_misses": {"t010.fasta", "t020.fasta", "t030.fasta"}, "P_one_miss": {"t050.fasta"}},
        {"P_hit": {"n001.fasta"}},
    ))
    primers = [_primer("P_misses"), _primer("P_one_miss"), _primer("P_hit")]
    args = _args(min_target_sensitivity=0.99, workers=1)
    progress: list = []

    results = legacy.test_primers(
        primers, targets, neighbors, tmp_path, args,
        on_progress=lambda done, total: progress.append((done, total)),
    )
    tested = lambda cid, panel: [c[2] for c in calls if c[0] == cid and c[1] == panel]

    # 99% of 100 allows one miss: the second miss (t020) ends target testing.
    assert tested("P_misses", "target") == [f"t{i:03d}.fasta" for i in range(21)]
    assert tested("P_misses", "neighbor") == []
    # One miss is within budget: every target and every neighbor is tested.
    assert len(tested("P_one_miss", "target")) == 100
    assert len(tested("P_one_miss", "neighbor")) == 5
    # First neighbor hit (n001) ends neighbor testing.
    assert tested("P_hit", "neighbor") == ["n000.fasta", "n001.fasta"]
    assert progress[-1][0] == progress[-1][1]

    rows = {row["candidate_id"]: row for row in legacy.evaluate(primers, results, targets, neighbors, args)}
    assert rows["P_misses"]["pass"] is False
    assert rows["P_misses"]["tolerant_sensitivity"] == 0.19
    assert "target testing stopped early" in rows["P_misses"]["notes"]
    assert rows["P_one_miss"]["pass"] is True
    assert "stopped" not in rows["P_one_miss"]["notes"]
    assert rows["P_hit"]["pass"] is False
    assert rows["P_hit"]["off_target_count"] == 1
    assert "neighbor testing stopped at first hit" in rows["P_hit"]["notes"]


def test_siblings_are_fallbacks_and_one_row_per_region(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 3)
    calls: list = []
    monkeypatch.setattr(legacy, "test_one", _fake_test_one(
        calls, {"R_best": {"t001.fasta"}}, {"R_second": {"n002.fasta"}},
    ))
    primers = [
        _primer("R_best", "region_R", 0.1),
        _primer("R_second", "region_R", 0.2),
        _primer("R_third", "region_R", 0.3),
        _primer("R_unused", "region_R", 0.4),
        _primer("S_best", "region_S", 0.15),
        _primer("S_unused", "region_S", 0.25),
    ]
    args = _args(workers=1)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    tested = {c[0] for c in calls}

    # R_best misses a target, R_second hits a neighbor, R_third passes; S_best passes.
    assert tested == {"R_best", "R_second", "R_third", "S_best"}

    rows = legacy.evaluate(primers, results, targets, neighbors, args)
    assert [row["template_id"] for row in rows].count("region_R") == 1
    assert [row["template_id"] for row in rows].count("region_S") == 1
    by_region = {row["template_id"]: row for row in rows}
    assert by_region["region_R"]["candidate_id"] == "R_third"
    assert by_region["region_R"]["pass"] is True
    assert "best of 3 Primer3 pairs tested" in by_region["region_R"]["notes"]
    assert by_region["region_S"]["candidate_id"] == "S_best"
    assert "best of" not in by_region["region_S"]["notes"]


def test_region_with_no_passing_pair_reports_its_best_failure(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 2)
    calls: list = []
    monkeypatch.setattr(legacy, "test_one", _fake_test_one(
        calls,
        {"A": {"t000.fasta", "t001.fasta"}, "B": {"t002.fasta"}},
    ))
    primers = [_primer("A", "region", 0.1), _primer("B", "region", 0.2)]
    args = _args(workers=1, stop_failed_pairs=False)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    rows = legacy.evaluate(primers, results, targets, neighbors, args)

    assert len(rows) == 1
    assert rows[0]["candidate_id"] == "B"
    assert rows[0]["pass"] is False
    assert "best of 2 Primer3 pairs tested" in rows[0]["notes"]


def test_limit_to_regions_caps_regions_not_pairs():
    primers = [
        _primer("a1", "A", 0.1), _primer("a2", "A", 0.2), _primer("a3", "A", 0.9),
        _primer("b1", "B", 0.3), _primer("c1", "C", 0.5), _primer("c2", "C", 0.6),
    ]
    kept = legacy.limit_to_regions(primers, 2)
    assert [p.candidate_id for p in kept] == ["a1", "a2", "a3", "b1"]


def _site(contig, pattern, strand, start, mismatches):
    matched = "".join(
        ("T" if base != "T" else "A") if index < mismatches else base
        for index, base in enumerate(pattern)
    )
    end = start + len(pattern) - 1
    return f"{contig}\t{pattern}\t{pattern}\t{strand}\t{start}\t{end}\t{matched}\n"


def test_test_one_derives_ladder_from_located_sites(tmp_path, monkeypatch):
    assembly = tmp_path / "genome.fasta"
    assembly.write_text(">x\nACGT\n", encoding="utf-8")
    primer = _primer("P1")
    seen: list[dict] = []

    def fake_run_command(cmd, **kwargs):
        seen.append({"cmd": [str(part) for part in cmd], **kwargs})
        Path(kwargs["stdout"]).write_text(
            "seqID\tpatternName\tpattern\tstrand\tstart\tend\tmatched\n"
            + _site("c1", primer.left, "+", 1000, 0)
            + _site("c1", primer.right, "-", 1102, 0)     # 120 bp, exact
            + _site("c1", primer.right, "-", 1103, 2)     # 121 bp, worst site 2 mm
            + _site("c1", primer.right, "-", 1282, 3),    # 300 bp, worst site 3 mm
            encoding="utf-8",
        )

    monkeypatch.setattr(legacy, "run_command", fake_run_command)
    results = legacy.test_one((primer, "target", assembly, [0, 1, 3], tmp_path, 30))

    cmd = seen[0]["cmd"]
    assert cmd[:2] == ["seqkit", "locate"]
    assert cmd[cmd.index("-m") + 1] == "3"
    assert seen[0]["mirror_stdout"] is False
    by_level = {result.mismatches: result for result in results}
    assert by_level[0].lengths == (120,)
    assert by_level[1].lengths == (120,)
    assert by_level[3].lengths == (120, 121, 300)
    assert all(result.correct_size_hit for result in results)


def test_test_one_reports_error_at_every_level(tmp_path, monkeypatch):
    assembly = tmp_path / "genome.fasta"
    assembly.write_text(">x\nACGT\n", encoding="utf-8")

    def boom(*_args, **_kwargs):
        raise legacy.PipelineError("seqkit crashed")

    monkeypatch.setattr(legacy, "run_command", boom)
    results = legacy.test_one((_primer("P1"), "neighbor", assembly, [0, 2, 4], tmp_path, 30))

    assert [result.mismatches for result in results] == [0, 2, 4]
    assert all(result.error == "seqkit crashed" for result in results)
