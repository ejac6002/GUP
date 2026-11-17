"""Config form round-trip: edited fields change, everything else stays."""
import json

from genomic_uniquity_pipeline.app.config_form import (
    RunForm,
    apply_run_form,
    blast_db_prefix,
    default_config_path,
    load_config,
)
from genomic_uniquity_pipeline.pipeline import note_stopped, validate_config, write_run_status


def test_unchanged_form_keeps_hidden_settings():
    cfg = load_config(default_config_path())
    updated = apply_run_form(cfg, RunForm.from_config(cfg))
    validate_config(updated)
    for key in ("guppy", "scoring", "resources", "training_log", "mappability", "coordinate_reference"):
        assert updated[key] == cfg[key]
    assert updated["uniqueness"] == cfg["uniqueness"]
    assert updated["filters"] == cfg["filters"]
    assert updated["primer3"] == cfg["primer3"]
    assert updated["blast"] == cfg["blast"]
    assert updated["targets"] == cfg["targets"]
    assert cfg["uniqueness"]["min_target_fraction"] == 0.75


def test_edits_touch_only_the_requested_fields():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    form.min_target_fraction = 0.5
    form.blast_enabled = False
    form.targets = "/tmp/targets"
    updated = apply_run_form(cfg, form)
    assert updated["uniqueness"]["min_target_fraction"] == 0.5
    assert updated["uniqueness"]["k"] == cfg["uniqueness"]["k"]
    assert updated["uniqueness"]["method"] == "kmer"
    assert updated["blast"]["enabled"] is False
    assert updated["blast"]["broader_db"] == cfg["blast"]["broader_db"]
    assert updated["blast"]["task"] == cfg["blast"]["task"]
    assert updated["targets"] == ["/tmp/targets"]
    assert updated["guppy"] == cfg["guppy"]
    validate_config(updated)


def test_extra_panel_folders_stay_until_the_first_changes():
    cfg = load_config(default_config_path())
    cfg["targets"] = [cfg["targets"][0], "/tmp/extra"]
    form = RunForm.from_config(cfg)
    assert apply_run_form(cfg, form)["targets"] == cfg["targets"]
    form.targets = "/tmp/only"
    assert apply_run_form(cfg, form)["targets"] == ["/tmp/only"]


def test_blast_dialog_suffix_is_stripped():
    assert blast_db_prefix("/data/plant_pathogen_excl_panel.nal") == "/data/plant_pathogen_excl_panel"
    assert blast_db_prefix("/data/plant_pathogen_excl_panel") == "/data/plant_pathogen_excl_panel"


def test_note_stopped_marks_a_running_job_and_keeps_quit(tmp_path):
    write_run_status(tmp_path, "running")
    note_stopped(tmp_path)
    status = json.loads((tmp_path / "run_status.json").read_text(encoding="utf-8"))
    assert status == {"status": "incomplete", "reason": "stopped"}

    write_run_status(tmp_path, "incomplete", reason="quit")
    note_stopped(tmp_path)
    status = json.loads((tmp_path / "run_status.json").read_text(encoding="utf-8"))
    assert status["reason"] == "quit"

    write_run_status(tmp_path, "complete")
    note_stopped(tmp_path)
    status = json.loads((tmp_path / "run_status.json").read_text(encoding="utf-8"))
    assert status == {"status": "complete"}
