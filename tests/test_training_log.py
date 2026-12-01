import csv
import json

from genomic_uniquity_pipeline import training_log
from genomic_uniquity_pipeline.pipeline import validate_config


def _row(**overrides):
    row = {
        "candidate_id": "P00001", "template_id": "region_1|ctg_(11..30)", "contig": "ctg",
        "start_pos": 11, "end_pos": 30, "sequence": "GGCCAATTGGCCAATTGGCC",
        "mappability_mean": 0.8, "mup_conservation_pct": 95.0,
        "left": "ACGT", "right": "TGCA", "internal": "GGGG",
        "left_tm": 60.1, "right_tm": 61.2, "internal_tm": 70.0, "left_gc": 55.0, "right_gc": 60.0,
        "penalty": 0.5, "amplicon_length": 150, "template_gc_content": 0.625,
        "test_errors": 0, "strict_sensitivity": 0.9, "tolerant_sensitivity": 1.0,
        "off_target_count": 0, "blast_off_target_hits": 0, "pass": True,
    }
    row.update(overrides)
    return row


def _read(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_training_row_maps_features_and_label():
    out = training_log.training_row(
        _row(), run_id="r1", fingerprint="abc", target_label="clav", logged_at="t",
    )
    assert list(out) == training_log.TRAINING_FIELDS
    assert out["mup_length"] == 20
    assert out["marker_gc"] == 60.0
    assert out["template_gc"] == 62.5
    assert out["amplicon_length"] == 150
    assert out["mup_conservation_pct"] == 95.0
    assert out["mup_presence_pct"] == ""
    assert out["has_probe"] == 1
    assert out["pass"] == 1


def test_training_row_reads_older_column_names():
    old = _row(product_size=120, target_presence_pct=88.0, internal=None, **{"pass": False})
    for key in ("amplicon_length", "mup_conservation_pct", "start_pos", "end_pos"):
        old.pop(key)
    out = training_log.training_row(old, run_id="r", fingerprint="f", target_label="l", logged_at="t")
    assert out["amplicon_length"] == 120
    assert out["mup_presence_pct"] == 88.0
    assert out["mup_conservation_pct"] == ""
    assert out["mup_length"] == 20
    assert out["has_probe"] == 0
    assert out["pass"] == 0


def test_append_writes_header_once_and_skips_logged_run(tmp_path):
    path = tmp_path / "data" / "training.tsv"
    assert training_log.append_training_rows(
        path, [_row(), _row(candidate_id="P00002", **{"pass": False})],
        run_id="run_a", fingerprint="f1", target_label="clav",
    ) == 2
    assert training_log.append_training_rows(
        path, [_row()], run_id="run_a", fingerprint="f1", target_label="clav",
    ) == 0
    assert training_log.append_training_rows(
        path, [_row()], run_id="run_b", fingerprint="f2", target_label="clav",
    ) == 1
    rows = _read(path)
    assert [r["run_id"] for r in rows] == ["run_a", "run_a", "run_b"]
    assert [r["pass"] for r in rows] == ["1", "0", "1"]
    assert path.read_text().count("run_id\t") == 1


def test_design_fingerprint_ignores_key_order():
    assert training_log.design_fingerprint({"a": 1, "b": [1, 2]}) == \
        training_log.design_fingerprint({"b": [1, 2], "a": 1})
    assert training_log.design_fingerprint({"a": 1}) != training_log.design_fingerprint({"a": 2})


def test_backfill_uses_saved_run_id_and_skips_incomplete(tmp_path):
    done = tmp_path / "run_007_clavibacter"
    done.mkdir()
    (done / "results.json").write_text(json.dumps({"candidates": [_row()]}))
    (done / "panel_fingerprint.json").write_text(json.dumps({"key": {"design": {"x": 1}}}))
    (done / training_log.RUN_ID_FILE).write_text("clavibacter_20261001T200000Z\n")
    partial = tmp_path / "run_008_clavibacter_incomplete"
    partial.mkdir()
    (partial / "results.json").write_text(json.dumps({"candidates": [_row()]}))
    (partial / "panel_fingerprint.json").write_text(json.dumps({"key": {"design": {"x": 1}}}))
    out = tmp_path / "training.tsv"

    assert training_log.backfill([done, partial], out) == [("clavibacter_20261001T200000Z", 1)]
    row = _read(out)[0]
    assert row["target_label"] == "clavibacter"
    assert row["design_fingerprint"] == training_log.design_fingerprint({"x": 1})
    assert training_log.backfill([done], out) == [("clavibacter_20261001T200000Z", 0)]


def test_validate_config_requires_path_when_enabled():
    cfg = json.loads(open("config/config.json").read())
    cfg["targets"] = cfg.get("targets") or ["targets"]
    cfg["neighbors"] = cfg.get("neighbors") or ["neighbors"]
    validate_config(cfg)
    cfg["training_log"] = {"enabled": True, "path": ""}
    try:
        validate_config(cfg)
    except ValueError as exc:
        assert "training_log.path" in str(exc)
    else:
        raise AssertionError("expected ValueError")
