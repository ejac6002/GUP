import csv
import json
import random
from pathlib import Path

import pytest

from genomic_uniquity_pipeline import legacy_pipeline as legacy
from genomic_uniquity_pipeline import pipeline, training_log
from genomic_uniquity_pipeline.legacy_pipeline import PrimerSet
from genomic_uniquity_pipeline.models import Marker


def _primer(cid: str, region: int, penalty: float) -> PrimerSet:
    return PrimerSet(
        candidate_id=cid, template_id=f"region_{region}|ctg_({region * 1000}..{region * 1000 + 119})",
        left="ACGT", right="TGCA", internal="GGGG", left_tm=60.0, right_tm=61.0, internal_tm=70.0,
        left_gc=55.0, right_gc=60.0, product_size=150, penalty=penalty,
        template_sequence="GGCCATGC" * 30,
    )


@pytest.fixture
def primers():
    # Regions 1..6, best penalty increasing with region number; two pairs per region.
    return [
        _primer(f"P{r}{k}", r, penalty=r + k / 10) for r in range(1, 7) for k in (0, 1)
    ]


def test_penalty_selection_matches_limit_to_regions(primers):
    picked, selected_by = legacy.select_regions(primers, 3)
    assert picked == legacy.limit_to_regions(primers, 3)
    assert set(selected_by.values()) == {"penalty"} and len(selected_by) == 3


def test_pair_score_reorders_regions(primers):
    scores = {p.candidate_id: (1.0 if p.template_id.startswith("region_6|") else 0.1) for p in primers}
    scores["P50"] = 0.9
    picked, selected_by = legacy.select_regions(primers, 2, pair_score=lambda p: scores[p.candidate_id])
    regions = [t.split("|")[0] for t in selected_by]
    assert regions == ["region_6", "region_5"]
    assert {p.template_id.split("|")[0] for p in picked} == {"region_6", "region_5"}
    assert len(picked) == 4
    assert set(selected_by.values()) == {"guppy"}


def test_explore_adds_random_regions_from_the_rest(primers):
    picked, selected_by = legacy.select_regions(primers, 2, explore=2, rng=random.Random(7))
    explored = [t for t, m in selected_by.items() if m == "explore"]
    assert len(explored) == 2
    assert not {t.split("|")[0] for t in explored} & {"region_1", "region_2"}
    assert len(picked) == 8
    again, again_by = legacy.select_regions(primers, 2, explore=2, rng=random.Random(7))
    assert again_by == selected_by
    _, capped = legacy.select_regions(primers, 5, explore=10, rng=random.Random(1))
    assert list(capped.values()).count("explore") == 1


def test_apply_region_selection_sets_fields_and_explore_note():
    rows = [
        {"candidate_id": "P10", "template_id": "t1", "notes": ""},
        {"candidate_id": "P20", "template_id": "t2", "notes": "best of 2"},
        {"candidate_id": "P30", "template_id": "t3", "notes": ""},
    ]
    selection = {"selected_by": {"t1": "guppy", "t2": "explore"}, "guppy_scores": {"P10": 0.81234}}
    pipeline.apply_region_selection(rows, selection, 40)
    assert rows[0]["selected_by"] == "guppy" and rows[0]["guppy_score"] == 0.812
    assert rows[1]["selected_by"] == "explore" and rows[1]["guppy_score"] == ""
    assert rows[1]["notes"].startswith("best of 2; explored region")
    assert rows[2]["selected_by"] == "penalty"


def test_write_region_selection_lists_every_region(tmp_path, primers):
    scores = {p.candidate_id: 1.0 / int(p.candidate_id[1]) for p in primers}
    _, selected_by = legacy.select_regions(primers, 2, pair_score=lambda p: scores[p.candidate_id])
    path = pipeline.write_region_selection(tmp_path, primers, selected_by, scores)
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 6
    assert [r["selected_by"] for r in rows[:3]] == ["guppy", "guppy", "not tested"]
    assert rows[0]["guppy_rank"] == "1" and rows[0]["penalty_rank"] == "1"
    assert rows[0]["pairs"] == "2"


def _write_training_log(path):
    random.seed(3)
    rows = []
    for i in range(60):
        m = random.random()
        rows.append({
            "candidate_id": f"P{i}", "template_id": f"region_{i}|ctg_({i}..{i + 119})",
            "start_pos": i, "end_pos": i + 119, "sequence": "GGCCATGC" * 15,
            "mappability_mean": m, "mup_conservation_pct": 95.0, "internal": "GGGG",
            "left_tm": 60.0, "right_tm": 61.0, "internal_tm": 70.0, "left_gc": 55.0,
            "right_gc": 60.0, "penalty": random.random(), "amplicon_length": 150,
            "template_gc_content": 0.6, "test_errors": 0, "pass": m > 0.5,
        })
    training_log.append_training_rows(path, rows, run_id="r", fingerprint="f", target_label="l")


def _write_relabeled_training_log(path, n=60):
    random.seed(3)
    rows = []
    for i in range(n):
        m = random.random()
        rows.append({
            "candidate_id": f"P{i}", "template_id": f"region_{i}|ctg_({i}..{i + 119})",
            "start_pos": i, "end_pos": i + 119, "sequence": "GGCCATGC" * 15,
            "mappability_mean": m, "mup_conservation_pct": 95.0, "internal": "GGGG",
            "left_tm": 60.0, "right_tm": 61.0, "internal_tm": 70.0, "left_gc": 55.0,
            "right_gc": 60.0, "penalty": random.random(), "amplicon_length": 150,
            "template_gc_content": 0.6, "test_errors": 0, "pass": m > 0.5,
            "strict_sensitivity": 1.0 if m > 0.5 else 0.5,
            "off_target_count": 0, "blast_off_target_hits": 0,
        })
    training_log.append_training_rows(path, rows, run_id="r", fingerprint="f", target_label="l")


def test_prepare_guppy_trains_or_falls_back(tmp_path):
    log, model = tmp_path / "log.tsv", tmp_path / "guppy.joblib"
    _write_relabeled_training_log(log)
    bundle, message = pipeline.prepare_guppy({
        "guppy": {"enabled": True, "model": str(model), "penalty_slots": 0},
        "training_log": {"enabled": True, "path": str(log)},
        "filters": {"min_target_sensitivity": 1.0, "max_blast_hits": 0},
        "resources": {"max_candidates": 100},
    })
    assert bundle is not None and bundle["model_type"] == "boosted"
    assert "trained boosted model" in message and "ranking regions" in message

    short = tmp_path / "short.tsv"
    _write_relabeled_training_log(short, n=1)
    missing = tmp_path / "none.joblib"
    bundle, message = pipeline.prepare_guppy({
        "guppy": {"enabled": True, "model": str(missing)},
        "training_log": {"enabled": True, "path": str(short)},
        "filters": {"min_target_sensitivity": 1.0, "max_blast_hits": 0},
    })
    assert bundle is None and "Primer3 penalty" in message


def test_load_guppy_and_score_pairs(tmp_path, primers):
    from genomic_uniquity_pipeline import guppy
    assert pipeline.load_guppy({"enabled": False}) == (None, "")
    bundle, msg = pipeline.load_guppy({"enabled": True, "model": str(tmp_path / "missing.joblib")})
    assert bundle is None and "Primer3 penalty" in msg
    broken = tmp_path / "broken.joblib"
    broken.write_text("not a model")
    bundle, msg = pipeline.load_guppy({"enabled": True, "model": str(broken)})
    assert bundle is None and "could not load" in msg

    log, model = tmp_path / "log.tsv", tmp_path / "guppy.joblib"
    _write_training_log(log)
    assert guppy.train(log, model)["saved"]
    bundle, msg = pipeline.load_guppy({"enabled": True, "model": str(model)})
    assert bundle is not None and msg.startswith("Guppy: ranking regions")
    marker = Marker(
        marker_id="ctg_(1000..1119)", genome_name="g", contig="ctg", start_pos=1000, end_pos=1119,
        sequence="GGCCATGC" * 15, length_bp=120, gc_content=0.625, kmer_mappability_score=0.9,
        presence_fraction_targets=0.95,
    )
    scores = pipeline.guppy_pair_scores(primers, [marker], bundle)
    assert set(scores) == {p.candidate_id for p in primers}
    assert all(0.0 <= s <= 1.0 for s in scores.values())


def _cfg():
    cfg = json.loads((Path(__file__).resolve().parents[2] / "config" / "config.json").read_text())
    cfg["targets"] = cfg.get("targets") or ["targets"]
    cfg["neighbors"] = cfg.get("neighbors") or ["neighbors"]
    return cfg


def test_region_selection_in_cache_key_only_when_used(tmp_path):
    fasta = tmp_path / "a.fna"
    fasta.write_text(">a\nACGT\n")
    cfg = _cfg()
    cfg["guppy"] = {"enabled": False, "explore_regions": 0}
    plain = pipeline.build_panel_reuse_key([fasta], [fasta], cfg)["design"]
    assert "region_selection" not in plain
    cfg["guppy"] = {"enabled": False, "explore_regions": 4}
    explored = pipeline.build_panel_reuse_key([fasta], [fasta], cfg)["design"]
    assert explored["region_selection"]["explore_regions"] == 4
    assert training_log.design_fingerprint(plain) == training_log.design_fingerprint(explored)


def test_checkpoint_round_trips_selection(tmp_path, primers):
    selection = {"selected_by": {"t1": "explore"}, "guppy_scores": {"P10": 0.5}, "explore_seed": 9}
    test = legacy.AmpliconResult(
        candidate_id="P10", panel="target", assembly="a.fna", mismatches=0, hit=True,
        lengths=(150,), correct_size_hit=True, output_file="",
    )
    pipeline.write_upstream_checkpoint(
        tmp_path, markers=[], filtered_markers=[], primers=primers[:1], tests=[test],
        kmer_rows=[], selection=selection,
    )
    assert pipeline.load_upstream_checkpoint(tmp_path)["selection"] == selection


def test_training_log_upgrades_old_header(tmp_path):
    path = tmp_path / "log.tsv"
    old_fields = [f for f in training_log.TRAINING_FIELDS if f != "guppy_score"]
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=old_fields, delimiter="\t")
        writer.writeheader()
        writer.writerow({f: ("old" if f == "run_id" else "1") for f in old_fields})
    training_log.append_training_rows(
        path, [{"candidate_id": "P1", "pass": True, "selected_by": "explore", "guppy_score": 0.4}],
        run_id="new", fingerprint="f", target_label="l",
    )
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames == training_log.TRAINING_FIELDS
        rows = list(reader)
    assert rows[0]["run_id"] == "old" and rows[0]["guppy_score"] == ""
    assert rows[1]["selected_by"] == "explore" and rows[1]["guppy_score"] == "0.4"


def test_backfill_live_output_is_not_logged_twice_after_archiving(tmp_path):
    live = tmp_path / "clavibacter"
    live.mkdir()
    (live / "results.json").write_text(json.dumps({"candidates": [{"candidate_id": "P1", "pass": True}]}))
    (live / "panel_fingerprint.json").write_text(json.dumps({"key": {"design": {}}}))
    out = tmp_path / "log.tsv"
    [(run_id, count)] = training_log.backfill([live], out)
    assert count == 1 and run_id.startswith("clavibacter_")
    archived = live.rename(tmp_path / "run_057_clavibacter")
    assert training_log.backfill([archived], out) == [(run_id, 0)]


@pytest.mark.parametrize("guppy_cfg, message", [
    ({"enabled": True, "model": ""}, "guppy.model"),
    ({"explore_regions": -1}, "explore_regions"),
    ({"explore_seed": "abc"}, "explore_seed"),
])
def test_validate_config_rejects_bad_guppy_settings(guppy_cfg, message):
    cfg = _cfg()
    cfg["guppy"] = guppy_cfg
    with pytest.raises(ValueError, match=message):
        pipeline.validate_config(cfg)


def test_penalty_slots_keep_best_penalty_regions_guppy_ranked_low(primers):
    # Guppy prefers high region numbers; penalty prefers low ones.
    scores = {p.candidate_id: int(p.candidate_id[1]) / 10 for p in primers}
    _, selected_by = legacy.select_regions(
        primers, 4, pair_score=lambda p: scores[p.candidate_id], penalty_slots=1,
    )
    by_region = {t.split("|")[0]: m for t, m in selected_by.items()}
    assert by_region == {"region_6": "guppy", "region_5": "guppy", "region_4": "guppy",
                         "region_1": "penalty"}


def test_novel_regions_get_extra_slots_capped(primers):
    scores = {p.candidate_id: int(p.candidate_id[1]) / 10 for p in primers}
    novel = {"P10", "P21", "P30"}
    _, selected_by = legacy.select_regions(
        primers, 2, pair_score=lambda p: scores[p.candidate_id],
        is_novel=lambda p: p.candidate_id in novel, novel_slots=2,
    )
    by_region = {t.split("|")[0]: m for t, m in selected_by.items()}
    assert [r for r, m in by_region.items() if m == "guppy"] == ["region_6", "region_5"]
    assert sorted(r for r, m in by_region.items() if m == "novel") == ["region_2", "region_3"]
    _, without_scores = legacy.select_regions(
        primers, 2, is_novel=lambda p: True, novel_slots=2,
    )
    assert "novel" not in without_scores.values()


def test_novel_features_flags_values_outside_training_range():
    from genomic_uniquity_pipeline import guppy
    bundle = {"feature_ranges": {"mup_length": [100.0, 200.0], "has_probe": [1.0, 1.0]}}
    assert guppy.novel_features(bundle, {"mup_length": 205, "has_probe": 1}) == []
    assert guppy.novel_features(bundle, {"mup_length": 450, "has_probe": 1}) == ["mup_length"]
    assert guppy.novel_features(bundle, {"mup_length": "", "has_probe": 0}) == ["has_probe"]
    assert guppy.novel_features({}, {"mup_length": 999}) == []


def test_kept_passing_compares_rankings():
    import numpy as np
    from genomic_uniquity_pipeline import guppy
    y = np.array([1, 1, 0, 0])
    good_scores = np.array([0.9, 0.8, 0.2, 0.1])
    penalty = np.array([4.0, 3.0, 1.0, 2.0])  # penalty prefers the failing pairs
    kept = guppy.kept_passing(y, good_scores, penalty, np.array(["a"] * 4),
                              penalty_share=0.5, fractions=(0.5,))
    assert kept["50%"] == {"guppy": 1.0, "guppy_plus_penalty": 0.5, "penalty": 0.0}


def test_recommendation_rejects_model_that_drops_more_passers():
    from genomic_uniquity_pipeline import guppy
    metrics = {"cv_auc": 0.9, "penalty_auc": 0.5,
               "kept_passing": {"50%": {"guppy": 0.6, "guppy_plus_penalty": 0.4, "penalty": 0.5}}}
    assert "keep ranking by Primer3 penalty" in guppy.recommendation(metrics)
    metrics["kept_passing"]["50%"]["guppy_plus_penalty"] = 0.7
    assert "safe to try" in guppy.recommendation(metrics)


def _log(run_id, method, passed, label="clav"):
    return {"run_id": run_id, "target_label": label, "selected_by": method, "pass": "1" if passed else "0"}


def test_selection_report_warns_when_explored_regions_pass_as_often():
    rows = [{"selected_by": "guppy", "pass": True}, {"selected_by": "explore", "pass": True}]
    log = (
        [_log("g1", "guppy", i % 2 == 0) for i in range(10)]
        + [_log("g1", "explore", i < 6) for i in range(8)]
        + [_log("p1", "penalty", True) for _ in range(5)]
        + [_log("other", "explore", False, label="x") for _ in range(20)]
    )
    report = pipeline.selection_report(rows, log, guppy_enabled=True, target_label="clav")
    assert report["all_runs"]["guppy"] == {"regions": 10, "passing": 5}
    assert report["all_runs"]["explore"] == {"regions": 8, "passing": 6}
    assert "penalty" not in report["all_runs"]
    assert report["warning"] and "75% vs 50%" in report["warning"]
    assert report["explored_passing_this_run"] == 1


def test_selection_report_needs_enough_explored_regions():
    log = [_log("p1", "penalty", True) for _ in range(10)] + [_log("p1", "explore", True)] * 3
    report = pipeline.selection_report([], log, guppy_enabled=False, target_label="clav")
    assert report["warning"] is None and "3 explored region(s)" in report["verdict"]
    log += [_log("p1", "explore", False)] * 6
    report = pipeline.selection_report([], log, guppy_enabled=False, target_label="clav")
    assert report["warning"] is None and "pass less often" in report["verdict"]


def test_selection_report_compares_explored_runs_under_the_current_pass_rule():
    def row(run_id, method, strict, logged_pass):
        return {**_log(run_id, method, logged_pass), "strict_sensitivity": str(strict),
                "off_target_count": "0", "blast_off_target_hits": "0"}

    log = (
        [row("old", "penalty", 0.995, True) for _ in range(2)]
        + [row("old", "penalty", 0.8, True) for _ in range(8)]
        + [row("old", "explore", 0.8, True) for _ in range(8)]
        + [row("unexplored", "penalty", 0.8, False) for _ in range(50)]
    )
    stale = pipeline.selection_report([], log, guppy_enabled=False, target_label="clav")
    assert stale["all_runs"]["penalty"] == {"regions": 10, "passing": 10}
    assert stale["warning"] and "100% vs 100%" in stale["warning"]

    current = pipeline.selection_report(
        [], log, guppy_enabled=False, target_label="clav", thresholds=(0.99, 0.0),
    )
    assert current["all_runs"]["penalty"] == {"regions": 10, "passing": 2}
    assert current["all_runs"]["explore"] == {"regions": 8, "passing": 0}
    assert current["warning"] is None and "pass less often" in current["verdict"]


def test_region_selection_section_in_html(tmp_path):
    report = pipeline.selection_report(
        [{"selected_by": "guppy", "pass": True}, {"selected_by": "novel", "pass": False}],
        [], guppy_enabled=True, target_label="clav",
    )
    legacy.write_reports([], [], tmp_path, region_selection=report)
    page = (tmp_path / "results.html").read_text(encoding="utf-8")
    assert "Region selection check" in page and "Unfamiliar to Guppy" in page
    assert json.loads((tmp_path / "results.json").read_text())["region_selection"]["ranked_by"] == "guppy"
