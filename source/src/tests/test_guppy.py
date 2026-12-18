import csv
import random

import pytest

from genomic_uniquity_pipeline import guppy, training_log
from genomic_uniquity_pipeline.legacy_pipeline import PrimerSet
from genomic_uniquity_pipeline.models import Marker


def _results_row(i: int, mappability: float, passed: bool, penalty: float) -> dict:
    return {
        "candidate_id": f"P{i:05d}", "template_id": f"region_{i}|ctg_({i * 1000}..{i * 1000 + 119})",
        "contig": "ctg", "start_pos": i * 1000, "end_pos": i * 1000 + 119,
        "sequence": "GGCCATGC" * 15, "mappability_mean": mappability,
        "mup_conservation_pct": 95.0, "internal": "GGGG",
        "left_tm": 60 + random.random(), "right_tm": 61 + random.random(), "internal_tm": 70.0,
        "left_gc": 55.0, "right_gc": 60.0, "penalty": penalty, "amplicon_length": 150,
        "template_gc_content": 0.62, "test_errors": 0, "strict_sensitivity": 1.0,
        "tolerant_sensitivity": 1.0 if passed else 0.5, "off_target_count": 0,
        "blast_off_target_hits": 0, "pass": passed,
    }


@pytest.fixture
def training_tsv(tmp_path):
    random.seed(1)
    rows = []
    for i in range(80):
        mappability = random.random()
        rows.append(_results_row(i, mappability, mappability > 0.5, penalty=random.random()))
    path = tmp_path / "training.tsv"
    training_log.append_training_rows(path, rows, run_id="r1", fingerprint="fp1", target_label="clav")
    return path


def test_a_virus_at_its_own_gc_target_is_not_an_unfamiliar_region():
    bacterial = guppy.center_features({"marker_gc": 70, "left_tm": 62, "mup_length": 300}, guppy.TRAINING_IDEALS)
    virus_ideals = guppy.DesignIdeals(gc=45, primer_tm=62, probe_tm=66, length=200, product=150)
    virus = guppy.center_features({"marker_gc": 45, "left_tm": 62, "mup_length": 200}, virus_ideals)
    assert bacterial["marker_gc"] == virus["marker_gc"] == 0
    assert bacterial["mup_length"] == virus["mup_length"] == 0
    bundle = {
        "feature_space": "relative",
        "ideals": {"gc": 70, "primer_tm": 62, "probe_tm": 70, "length": 300, "product": 150},
        "feature_ranges": {"marker_gc": [-15.0, 10.0], "mup_length": [-220.0, 679.0]},
    }
    assert guppy.novel_features(bundle, {"marker_gc": 45, "mup_length": 200}, virus_ideals) == []
    assert guppy.novel_features(bundle, {"marker_gc": 45, "mup_length": 200}) == ["marker_gc"]


def test_train_learns_signal_and_beats_random_penalty(training_tsv, tmp_path):
    out = tmp_path / "model.joblib"
    metrics = guppy.train(training_tsv, out)
    assert metrics["saved"] and out.exists()
    assert metrics["rows"] == 80 and metrics["markers"] == 80
    assert metrics["cv_auc"] > 0.9
    assert metrics["cv_auc"] > metrics["penalty_auc"] + guppy.MIN_AUC_GAIN
    assert guppy.load_model(out)["model_type"] == "boosted"
    assert metrics["weights"] == []
    assert "beats the penalty ordering" in metrics["recommendation"]


def test_logistic_model_reports_feature_weights(training_tsv, tmp_path):
    metrics = guppy.train(training_tsv, tmp_path / "logistic.joblib", model_type="logistic")
    assert metrics["saved"] and metrics["weights"][0][0] == "mappability_mean"


def test_boosted_model_trains(training_tsv, tmp_path):
    metrics = guppy.train(training_tsv, tmp_path / "b.joblib", model_type="boosted")
    assert metrics["saved"] and metrics["cv_auc"] > 0.8


def test_ensure_boosted_model_trains_when_the_file_is_missing(training_tsv, tmp_path):
    model = tmp_path / "guppy.joblib"
    message = guppy.ensure_boosted_model(model, training_tsv)
    assert model.is_file()
    assert "trained boosted model" in message
    assert guppy.load_model(model)["model_type"] == "boosted"
    assert guppy.ensure_boosted_model(model, training_tsv) == ""


def test_ensure_boosted_model_leaves_a_short_log_untrained(tmp_path):
    log = tmp_path / "short.tsv"
    training_log.append_training_rows(
        log, [_results_row(1, 0.9, True, 0.1)], run_id="r", fingerprint="f", target_label="l",
    )
    model = tmp_path / "missing.joblib"
    message = guppy.ensure_boosted_model(model, log)
    assert not model.exists()
    assert "Model not saved" in message


def test_too_little_data_is_not_saved(training_tsv, tmp_path):
    out = tmp_path / "model.joblib"
    metrics = guppy.train(training_tsv, out, min_rows=500)
    assert not metrics["saved"] and not out.exists()
    assert "Model not saved" in metrics["recommendation"]


def test_select_rows_filters_errors_labels_and_duplicates():
    base = {f: "1" for f in training_log.FEATURE_FIELDS}
    rows = [
        {**base, "design_fingerprint": "a", "target_label": "x", "template_id": "region_1|m1",
         "pass": "1", "test_errors": "0"},
        {**base, "design_fingerprint": "a", "target_label": "x", "template_id": "region_7|m1",
         "pass": "1", "test_errors": "0"},
        {**base, "design_fingerprint": "a", "target_label": "x", "template_id": "region_2|m2",
         "pass": "0", "test_errors": "2"},
        {**base, "design_fingerprint": "a", "target_label": "x", "template_id": "region_3|m3",
         "pass": "", "test_errors": "0"},
        {**base, "design_fingerprint": "b", "target_label": "y", "template_id": "region_1|m4",
         "pass": "0", "test_errors": "0"},
    ]
    assert len(guppy.select_rows(rows)) == 2
    assert len(guppy.select_rows(rows, fingerprints=["a"])) == 1
    assert len(guppy.select_rows(rows, target_label="y")) == 1


def test_select_rows_keeps_latest_label_for_a_repeated_pair():
    base = {f: "1" for f in training_log.FEATURE_FIELDS}
    pair = {**base, "design_fingerprint": "a", "target_label": "x", "test_errors": "0"}
    rows = [
        {**pair, "template_id": "region_4|m1", "pass": "1", "logged_at": "2026-10-02T16:07:31Z",
         "mappability_mean": "0.5776"},
        {**pair, "template_id": "region_9|m1", "pass": "0", "logged_at": "2026-10-06T16:15:29Z",
         "design_fingerprint": "b", "mappability_mean": "0.5657"},
        {**pair, "template_id": "region_2|m2", "pass": "1", "logged_at": "2026-10-02T16:07:31Z"},
    ]
    kept = guppy.select_rows(rows)
    assert [(guppy.marker_key(r["template_id"]), r["pass"]) for r in kept] == [("m1", "0"), ("m2", "1")]
    reversed_kept = {guppy.marker_key(r["template_id"]): r["pass"] for r in guppy.select_rows(rows[::-1])}
    assert reversed_kept == {"m1": "0", "m2": "1"}


@pytest.mark.parametrize("sens, off, blast, expected", [
    ("1.0", "0", "0", 1),
    ("0.985", "0", "0", 0),
    ("1.0", "2", "", 0),
    ("0.5", "0", "", 0),
    ("1.0", "0", "", None),
    ("", "0", "0", None),
    ("1.0", "0", "3", 0),
])
def test_relabel(sens, off, blast, expected):
    row = {"strict_sensitivity": sens, "off_target_count": off, "blast_off_target_hits": blast}
    assert guppy.relabel(row, 0.99, 0) == expected


def test_relabel_without_blast_limit_and_specific_label():
    row = {"strict_sensitivity": "1.0", "off_target_count": "0", "blast_off_target_hits": ""}
    assert guppy.relabel(row, 0.99, None) == 1
    assert guppy.specific_label({"off_target_count": ""}, 0) is None
    assert guppy.specific_label({"off_target_count": "1"}, 0) == 0


def test_select_rows_relabels_against_thresholds():
    base = {f: "1" for f in training_log.FEATURE_FIELDS}
    row = {**base, "template_id": "region_1|m1", "test_errors": "0", "pass": "1",
           "strict_sensitivity": "0.95", "off_target_count": "0", "blast_off_target_hits": "0"}
    assert [r["pass"] for r in guppy.select_rows([row], thresholds=(0.99, 0))] == ["0"]
    assert [r["pass"] for r in guppy.select_rows([row], thresholds=(0.9, 0))] == ["1"]
    assert guppy.select_rows([{**row, "strict_sensitivity": ""}], thresholds=(0.9, 0)) == []


def test_two_head_model_trains_saves_and_scores(tmp_path):
    random.seed(2)
    rows = []
    for i in range(120):
        mappability = random.random()
        row = _results_row(i, mappability, True, penalty=random.random())
        row["strict_sensitivity"] = round(min(1.0, 0.6 + 0.45 * mappability), 3)
        row["off_target_count"] = int(random.random() < 0.2)
        row["pass"] = row["strict_sensitivity"] >= 0.99 and not row["off_target_count"]
        rows.append(row)
    path = tmp_path / "graded.tsv"
    training_log.append_training_rows(path, rows, run_id="r", fingerprint="f", target_label="l")
    out = tmp_path / "two.joblib"
    metrics = guppy.train(path, out, model_type="two_head")
    assert metrics["saved"] and metrics["cv_auc"] > 0.8
    bundle = guppy.load_model(out)
    assert bundle["thresholds"] == list(guppy.DEFAULT_THRESHOLDS)
    logged = guppy.read_training_rows(path)[0]
    low, high = guppy.pass_probability(bundle, [{**logged, "mappability_mean": m} for m in (0.1, 0.95)])
    assert 0.0 <= low < high <= 1.0


def test_config_thresholds(tmp_path):
    path = tmp_path / "c.json"
    path.write_text('{"filters": {"min_target_sensitivity": 0.9, "max_blast_hits": 0}}')
    assert guppy.config_thresholds(path) == (0.9, 0.0)
    path.write_text('{"filters": {}}')
    assert guppy.config_thresholds(path) == (1.0, None)


def test_primer_feature_row_matches_training_log(training_tsv, tmp_path):
    seq = "GGCCATGC" * 15
    template = "AT" * 50 + seq + "AT" * 50
    primer = PrimerSet(
        candidate_id="P1", template_id="region_1|ctg_(101..220)", left="ACGT", right="TGCA",
        internal="GGGG", left_tm=60.0, right_tm=61.0, internal_tm=70.0, left_gc=55.0,
        right_gc=60.0, product_size=150, penalty=0.2, template_sequence=template,
        mup_conservation_pct=93.0,
    )
    marker = Marker(
        marker_id="ctg_(101..220)", genome_name="g", contig="ctg", start_pos=101, end_pos=220,
        sequence=seq, length_bp=120, gc_content=0.625, kmer_mappability_score=0.8,
        presence_fraction_targets=0.95,
    )
    features = guppy.primer_feature_row(primer, marker)
    assert list(features) == training_log.FEATURE_FIELDS
    assert features["mup_length"] == 120
    assert features["amplicon_length"] == 150
    assert features["mup_conservation_pct"] == 93.0

    log = tmp_path / "one.tsv"
    results_row = {**{("amplicon_length" if k == "product_size" else k): v
                      for k, v in primer.__dict__.items()},
                   "template_gc_content": (template.count("G") + template.count("C")) / len(template),
                   "start_pos": 101, "end_pos": 220, "sequence": seq, "mappability_mean": 0.8,
                   "pass": True, "test_errors": 0}
    training_log.append_training_rows(log, [results_row], run_id="r", fingerprint="f", target_label="l")
    with log.open(newline="") as fh:
        logged = next(csv.DictReader(fh, delimiter="\t"))
    assert {k: str(v) for k, v in features.items()} == {f: logged[f] for f in training_log.FEATURE_FIELDS}

    bundle = guppy.load_model(_trained(training_tsv, tmp_path))
    [p] = guppy.pass_probability(bundle, [features])
    assert 0.0 <= p <= 1.0


def test_load_model_rejects_changed_features(training_tsv, tmp_path):
    import joblib
    path = _trained(training_tsv, tmp_path)
    bundle = joblib.load(path)
    bundle["features"] = ["something_else"]
    joblib.dump(bundle, path)
    with pytest.raises(ValueError, match="different features"):
        guppy.load_model(path)


def test_design_groups_summarises_log(training_tsv):
    [group] = guppy.design_groups(guppy.read_training_rows(training_tsv))
    assert group["fingerprint"] == "fp1" and group["rows"] == 80 and group["runs"] == ["r1"]


def _trained(training_tsv, tmp_path):
    out = tmp_path / "trained.joblib"
    guppy.train(training_tsv, out)
    return out
