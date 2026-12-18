# test_seqkit_per_assembly.py - seqkit_mode "per_assembly": one locate run per assembly, exact counts for every pair
from pathlib import Path
from types import SimpleNamespace

import pytest

import genomic_uniquity_pipeline.legacy_pipeline as legacy

LEFT = "ACGTACGTACGTACGTAC"
RIGHT = "TGCATGCATGCATGCATG"


def _primer(
    candidate_id: str,
    template: str | None = None,
    penalty: float = 0.1,
    left: str = LEFT,
    right: str = RIGHT,
) -> legacy.PrimerSet:
    return legacy.PrimerSet(
        candidate_id=candidate_id,
        template_id=template or f"t_{candidate_id}",
        left=left,
        right=right,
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
        seqkit_mode="per_assembly",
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


def _fake_test_assembly(calls, target_misses, neighbor_hits=None):
    def fake(task):
        primers, panel, assembly, levels, patterns, _out_dir, _timeout = task
        calls.append((tuple(p.candidate_id for p in primers), panel, assembly.name,
                      tuple(levels), patterns))
        results = []
        for primer in primers:
            if panel == "target":
                correct = assembly.name not in target_misses.get(primer.candidate_id, set())
            else:
                correct = assembly.name in (neighbor_hits or {}).get(primer.candidate_id, set())
            results.extend(
                legacy.AmpliconResult(
                    primer.candidate_id, panel, assembly.name, level,
                    correct, (120,) if correct else (), correct, "out.tsv",
                )
                for level in levels
            )
        return results
    return fake


def test_one_run_per_assembly_covers_every_pair(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 3)
    calls: list = []
    monkeypatch.setattr(
        legacy, "test_assembly", _fake_test_assembly(calls, {"P_fail": {"t001.fasta"}}),
    )
    primers = [_primer("P_fail"), _primer("P_pass")]
    args = _args()
    progress: list = []

    results = legacy.test_primers(
        primers, targets, neighbors, tmp_path, args,
        on_progress=lambda done, total: progress.append((done, total)),
    )

    assert len(calls) == len(targets) + len(neighbors)
    assert all(call[0] == ("P_fail", "P_pass") for call in calls)
    assert sorted(c[2] for c in calls if c[1] == "target") == [p.name for p in targets]
    assert sorted(c[2] for c in calls if c[1] == "neighbor") == [p.name for p in neighbors]
    assert {c[3] for c in calls if c[1] == "target"} == {(0, 1, 3)}
    assert {c[3] for c in calls if c[1] == "neighbor"} == {(0, 2, 4)}
    assert progress[-1] == (7, 7)

    rows = {row["candidate_id"]: row for row in legacy.evaluate(primers, results, targets, neighbors, args)}
    assert rows["P_fail"]["tolerant_sensitivity"] == 0.75
    # Failing the target gate no longer skips neighbors: the count is exact.
    assert rows["P_fail"]["off_target_count"] == 0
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
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(calls, misses))
    primers = [_primer("P_one_miss"), _primer("P_two_miss")]
    args = _args(min_target_sensitivity=0.99)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    rows = {row["candidate_id"]: row for row in legacy.evaluate(primers, results, targets, neighbors, args)}

    assert rows["P_one_miss"]["tolerant_sensitivity"] == 0.99
    assert rows["P_one_miss"]["pass"] is True
    assert legacy.result_row_class(rows["P_one_miss"]) == "pass"
    assert rows["P_two_miss"]["tolerant_sensitivity"] == 0.98
    assert rows["P_two_miss"]["off_target_count"] == 0
    assert rows["P_two_miss"]["pass"] is False
    assert legacy.result_row_class(rows["P_two_miss"]) == "exclusive"


def test_neighbor_hits_are_counted_exactly(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 3, 5)
    calls: list = []
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(
        calls, {}, {"P_hit": {"n001.fasta", "n003.fasta"}},
    ))
    primers = [_primer("P_hit")]
    args = _args()

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    [row] = legacy.evaluate(primers, results, targets, neighbors, args)

    assert row["off_target_count"] == 2
    assert row["specificity"] == 0.6
    assert row["pass"] is False
    assert "stopped" not in row["notes"]


def test_every_sibling_is_tested_and_one_row_per_region(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 3)
    calls: list = []
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(
        calls, {"R_best": {"t001.fasta"}}, {"R_second": {"n002.fasta"}},
    ))
    primers = [
        _primer("R_best", "region_R", 0.1),
        _primer("R_second", "region_R", 0.2),
        _primer("R_third", "region_R", 0.3),
        _primer("R_fourth", "region_R", 0.4),
        _primer("S_best", "region_S", 0.15),
        _primer("S_second", "region_S", 0.25),
    ]
    args = _args(workers=1)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    assert {result.candidate_id for result in results} == {p.candidate_id for p in primers}

    rows = legacy.evaluate(primers, results, targets, neighbors, args)
    assert [row["template_id"] for row in rows].count("region_R") == 1
    assert [row["template_id"] for row in rows].count("region_S") == 1
    by_region = {row["template_id"]: row for row in rows}
    # R_best misses a target and R_second hits a neighbor; R_third is the best passing pair.
    assert by_region["region_R"]["candidate_id"] == "R_third"
    assert by_region["region_R"]["pass"] is True
    assert "best of 4 Primer3 pairs tested" in by_region["region_R"]["notes"]
    assert by_region["region_S"]["candidate_id"] == "S_best"
    assert "best of 2 Primer3 pairs tested" in by_region["region_S"]["notes"]


def test_region_with_no_passing_pair_reports_its_best_failure(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 4, 2)
    calls: list = []
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(
        calls,
        {"A": {"t000.fasta", "t001.fasta"}, "B": {"t002.fasta"}},
    ))
    primers = [_primer("A", "region", 0.1), _primer("B", "region", 0.2)]
    args = _args(workers=1)

    results = legacy.test_primers(primers, targets, neighbors, tmp_path, args)
    rows = legacy.evaluate(primers, results, targets, neighbors, args)

    assert len(rows) == 1
    assert rows[0]["candidate_id"] == "B"
    assert rows[0]["pass"] is False
    assert "best of 2 Primer3 pairs tested" in rows[0]["notes"]


def test_patterns_file_lists_each_distinct_primer_once(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 1, 1)
    calls: list = []
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(calls, {}))
    shared = "GGGGCCCCAAAATTTTGG"
    primers = [
        _primer("P1", left=LEFT.lower(), right=shared),
        _primer("P2", left=LEFT, right=RIGHT),
        _primer("P3", left=shared, right=shared),
    ]

    legacy.test_primers(primers, targets, neighbors, tmp_path, _args())

    patterns = calls[0][4]
    assert patterns == tmp_path / "in_silico_tests" / "primers.fa"
    lines = patterns.read_text(encoding="utf-8").splitlines()
    assert sorted(lines[1::2]) == sorted({LEFT, RIGHT, shared})
    assert lines[0::2] == [f">{seq}" for seq in lines[1::2]]


def test_no_primers_runs_nothing(tmp_path, monkeypatch):
    targets, neighbors = _panel(tmp_path, 2, 2)
    calls: list = []
    monkeypatch.setattr(legacy, "test_assembly", _fake_test_assembly(calls, {}))
    assert legacy.test_primers([], targets, neighbors, tmp_path, _args()) == []
    assert calls == []


def _site(contig, pattern, strand, start, mismatches):
    matched = "".join(
        ("T" if base != "T" else "A") if index < mismatches else base
        for index, base in enumerate(pattern)
    )
    end = start + len(pattern) - 1
    return f"{contig}\t{pattern}\t{pattern}\t{strand}\t{start}\t{end}\t{matched}\n"


def test_test_assembly_pairs_sites_for_every_primer_pair(tmp_path, monkeypatch):
    assembly = tmp_path / "genome.fasta"
    assembly.write_text(">x\nACGT\n", encoding="utf-8")
    other_left = "CCCCGGGGAAAATTTTCC"
    p1 = _primer("P1")
    p2 = _primer("P2", left=other_left)
    p3 = _primer("P3", left="GATTACAGATTACAGATT", right="AATTCCGGAATTCCGGAA")
    patterns = legacy.write_primer_patterns([p1, p2, p3], tmp_path / "primers.fa")
    seen: list[dict] = []

    def fake_run_command(cmd, **kwargs):
        seen.append({"cmd": [str(part) for part in cmd], **kwargs})
        Path(kwargs["stdout"]).write_text(
            "seqID\tpatternName\tpattern\tstrand\tstart\tend\tmatched\n"
            + _site("c1", LEFT, "+", 1000, 0)
            + _site("c1", RIGHT, "-", 1102, 0)        # P1: 120 bp, exact
            + _site("c1", RIGHT, "-", 1103, 2)        # P1: 121 bp, worst site 2 mm
            + _site("c1", RIGHT, "-", 1282, 3)        # P1: 300 bp, worst site 3 mm
            + _site("c2", other_left, "+", 500, 1)    # P2 shares RIGHT with P1
            + _site("c2", RIGHT, "-", 602, 0),        # P2: 120 bp, worst site 1 mm
            encoding="utf-8",
        )

    monkeypatch.setattr(legacy, "run_command", fake_run_command)
    results = legacy.test_assembly(
        ((p1, p2, p3), "target", assembly, [0, 1, 3], patterns, tmp_path, 30),
    )

    cmd = seen[0]["cmd"]
    assert len(seen) == 1
    assert cmd[:2] == ["seqkit", "locate"]
    assert cmd[cmd.index("-m") + 1] == "3"
    assert cmd[cmd.index("-f") + 1] == str(patterns)
    assert "-p" not in cmd
    assert seen[0]["mirror_stdout"] is False
    by_pair = {
        (result.candidate_id, result.mismatches): result for result in results
    }
    assert len(results) == 9
    assert by_pair["P1", 0].lengths == (120,)
    assert by_pair["P1", 1].lengths == (120,)
    assert by_pair["P1", 3].lengths == (120, 121, 300)
    assert by_pair["P2", 0].hit is False
    assert by_pair["P2", 0].primers_found is False
    assert by_pair["P1", 0].primers_found is True
    assert by_pair["P2", 1].lengths == (120,) and by_pair["P2", 1].correct_size_hit
    assert by_pair["P2", 1].primers_found is True
    assert not any(by_pair["P3", level].hit for level in (0, 1, 3))
    assert not any(by_pair["P3", level].primers_found for level in (0, 1, 3))


def test_test_assembly_reports_error_for_every_pair_and_level(tmp_path, monkeypatch):
    assembly = tmp_path / "genome.fasta"
    assembly.write_text(">x\nACGT\n", encoding="utf-8")

    def boom(*_args, **_kwargs):
        raise legacy.PipelineError("seqkit crashed")

    monkeypatch.setattr(legacy, "run_command", boom)
    results = legacy.test_assembly(
        ((_primer("P1"), _primer("P2")), "neighbor", assembly, [0, 2, 4],
         tmp_path / "primers.fa", tmp_path, 30),
    )

    assert [(r.candidate_id, r.mismatches) for r in results] == [
        ("P1", 0), ("P1", 2), ("P1", 4), ("P2", 0), ("P2", 2), ("P2", 4),
    ]
    assert all(result.error == "seqkit crashed" for result in results)


def test_pass_requires_amplification_in_every_target_and_no_neighbor():
    primer = _primer("P1")
    targets = [Path("t0.fasta"), Path("t1.fasta"), Path("t2.fasta")]
    neighbors = [Path("n0.fasta")]
    args = _args(min_target_sensitivity=1.0)

    def results(t1_amplifies: bool, t2_amplifies: bool, neighbor_amplifies: bool) -> list[legacy.AmpliconResult]:
        specs = [
            # Exact primers. The product is 400 bp, not the 120 bp design.
            ("target", "t0.fasta", 0, True, False, True),
            ("target", "t1.fasta", 0, t1_amplifies, False, t1_amplifies),
            ("target", "t2.fasta", 0, t2_amplifies, t2_amplifies, True),
            # A neighbor product of the wrong length is still amplification.
            ("neighbor", "n0.fasta", 4, neighbor_amplifies, False, neighbor_amplifies),
        ]
        return [
            legacy.AmpliconResult(
                "P1", panel, assembly, level, hit, (400,) if hit else (), correct, "out.tsv",
                primers_found=found,
            )
            for panel, assembly, level, hit, correct, found in specs
        ]

    [miss] = legacy.evaluate([primer], results(False, False, False), targets, neighbors, args)
    assert miss["strict_sensitivity"] == pytest.approx(1 / 3)
    assert miss["pass"] is False
    assert miss["region_missing_targets"] == "t1; t2"
    assert "primers absent" in miss["notes"]
    assert "did not amplify" in miss["notes"]

    [still] = legacy.evaluate([primer], results(False, True, False), targets, neighbors, args)
    assert still["strict_sensitivity"] == pytest.approx(2 / 3)
    assert still["pass"] is False
    assert still["region_missing_targets"] == "t1"

    [neighbor_hit] = legacy.evaluate([primer], results(True, True, True), targets, neighbors, args)
    assert neighbor_hit["strict_sensitivity"] == 1.0
    assert neighbor_hit["off_target_count"] == 1
    assert neighbor_hit["pass"] is False

    [passed] = legacy.evaluate([primer], results(True, True, False), targets, neighbors, args)
    assert passed["strict_sensitivity"] == 1.0
    assert passed["off_target_count"] == 0
    assert passed["pass"] is True
    assert passed["region_missing_targets"] == ""
    assert legacy.result_row_class(passed) == "pass"
