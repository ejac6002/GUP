"""Config form round-trip: edited fields change, everything else stays."""
import json

from genomic_uniquity_pipeline.app.config_form import (
    RunForm,
    apply_run_form,
    blast_db_prefix,
    default_config,
    default_config_path,
    ensure_default_config,
    ensure_starter_config,
    guppy_train_args,
    load_config,
    preflight_message,
    run_flag_args,
    save_config,
)
from genomic_uniquity_pipeline.pipeline import note_stopped, validate_config, write_run_status


def _runnable(cfg: dict) -> dict:
    """The starter config leaves the genome folders blank. Validation needs some."""
    ready = json.loads(json.dumps(cfg))
    ready["targets"] = ready.get("targets") or ["targets"]
    ready["neighbors"] = ready.get("neighbors") or ["neighbors"]
    return ready


def test_a_windows_save_turns_genmap_off(monkeypatch):
    monkeypatch.setattr("genomic_uniquity_pipeline.app.config_form.sys.platform", "win32")
    cfg = default_config()
    cfg["mappability"]["enabled"] = True
    form = RunForm.from_config(cfg)
    form.genmap_enabled = True
    form.genmap_index = ""
    updated = apply_run_form(cfg, form)
    assert updated["mappability"]["enabled"] is False


def test_unchanged_form_keeps_hidden_settings():
    cfg = load_config(default_config_path())
    updated = apply_run_form(cfg, RunForm.from_config(cfg))
    validate_config(_runnable(updated))
    for key in ("guppy", "scoring", "resources", "training_log", "training_pool"):
        assert updated[key] == cfg[key]
    expected_map = dict(cfg["mappability"])
    expected_map["enabled"] = bool(cfg["mappability"].get("enabled", True))
    assert updated["mappability"] == expected_map
    assert updated.get("coordinate_reference", "") == (cfg.get("coordinate_reference") or "")
    assert updated["uniqueness"] == cfg["uniqueness"]
    assert updated["filters"] == cfg["filters"]
    assert updated["primer3"] == cfg["primer3"]
    assert updated["blast"] == cfg["blast"]
    assert updated["identity_check"] == cfg["identity_check"]
    assert updated["targets"] == cfg["targets"]
    assert updated["resources"]["max_candidates"] == cfg["resources"]["max_candidates"]


def test_edits_touch_only_the_requested_fields():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    form.min_target_fraction = 0.5
    form.blast_enabled = False
    form.targets = "/tmp/targets"
    updated = apply_run_form(cfg, form)
    assert updated["uniqueness"]["min_target_fraction"] == 0.5
    assert updated["uniqueness"]["max_gap"] == cfg["uniqueness"]["max_gap"]
    assert updated["uniqueness"]["k"] == cfg["uniqueness"]["k"]
    assert updated["uniqueness"]["method"] == "kmer"
    assert updated["blast"]["enabled"] is False
    assert updated["blast"]["broader_db"] == cfg["blast"]["broader_db"]
    assert updated["blast"]["task"] == cfg["blast"]["task"]
    assert updated["targets"] == ["/tmp/targets"]
    assert updated["guppy"] == cfg["guppy"]
    validate_config(_runnable(updated))


def test_new_organism_settings_from_the_form_are_enough_to_run():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    form.targets = "/data/fungus/targets"
    form.neighbors = "/data/fungus/neighbors"
    form.output_prefix = "/data/fungus/output"
    form.archive_label = "fusarium"
    form.target_species = "Fusarium oxysporum"
    form.identity_enabled = False
    form.local_identity = False
    form.coordinate_reference = ""
    form.gc_min = 35
    form.gc_max = 65
    form.genmap_index = "/data/fungus/genmap_index"
    form.max_scored_contigs = 0
    form.exclude_target = False
    form.broader_db = "/data/fungus/blast/fungi"
    form.min_target_fraction = 0.6
    updated = apply_run_form(cfg, form)
    validate_config(_runnable(updated))
    assert updated["targets"] == ["/data/fungus/targets"]
    assert updated["neighbors"] == ["/data/fungus/neighbors"]
    assert updated["output_prefix"] == "/data/fungus/output"
    assert updated["archive_label"] == "fusarium"
    assert updated["identity_check"]["enabled"] is False
    assert updated["identity_check"]["target_species"] == "Fusarium oxysporum"
    assert updated["identity_check"]["local_check"]["enabled"] is False
    assert updated["identity_check"]["local_check"]["min_ani"] == cfg["identity_check"]["local_check"]["min_ani"]
    assert "coordinate_reference" not in updated
    assert updated["filters"]["gc_range"] == [35, 65]
    assert updated["filters"]["max_scored_target_contigs"] == 0
    assert updated["filters"]["min_length"] == cfg["filters"]["min_length"]
    assert updated["mappability"]["index"] == "/data/fungus/genmap_index"
    assert updated["mappability"]["k"] == cfg["mappability"]["k"]
    assert updated["mappability"]["e"] == cfg["mappability"]["e"]
    assert updated["guppy"]["enabled"] is True
    assert updated["training_log"]["enabled"] is True
    assert updated["blast"]["exclude_target"] is False
    assert updated["blast"]["broader_db"] == "/data/fungus/blast/fungi"
    assert updated["blast"]["task"] == cfg["blast"]["task"]
    assert updated["uniqueness"]["min_target_fraction"] == 0.6
    assert updated["scoring"]["weights"] == cfg["scoring"]["weights"]
    assert updated["scoring"]["length"] == cfg["scoring"]["length"]
    assert updated["scoring"]["gc"]["min"] == 35
    assert updated["scoring"]["gc"]["max"] == 65
    assert updated["scoring"]["gc"]["ideal"] == cfg["scoring"]["gc"]["ideal"]
    assert updated["primer3"]["probe_min_tm"] == cfg["primer3"]["probe_min_tm"]

    form.genmap_enabled = True
    form.genmap_index = "  "
    try:
        apply_run_form(cfg, form)
    except ValueError as exc:
        assert "GenMap index" in str(exc)
    else:
        raise AssertionError("a blank GenMap index should be rejected")

    form.genmap_enabled = False
    updated = apply_run_form(cfg, form)
    assert updated["mappability"]["enabled"] is False
    validate_config(_runnable(updated))


def test_extra_panel_folders_stay_until_the_first_changes():
    cfg = load_config(default_config_path())
    cfg["targets"] = [(cfg.get("targets") or ["/tmp/first"])[0], "/tmp/extra"]
    form = RunForm.from_config(cfg)
    assert apply_run_form(cfg, form)["targets"] == cfg["targets"]
    form.targets = "/tmp/only"
    assert apply_run_form(cfg, form)["targets"] == ["/tmp/only"]


def test_results_count_and_guppy_round_trip():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    assert form.max_candidates == cfg["resources"]["max_candidates"]
    assert form.guppy_enabled is True
    assert form.explore_seed == ""
    assert form.training_path == cfg["training_log"]["path"]
    assert form.pool_enabled is bool(cfg["training_pool"]["enabled"])
    assert form.pool_repo == cfg["training_pool"]["repo"]
    assert form.pool_contribute is bool(cfg["training_pool"]["contribute"])
    form.max_candidates = 40
    form.explore_regions = 3
    form.penalty_slots = 2
    form.novel_slots = 1
    form.explore_seed = "7"
    updated = apply_run_form(cfg, form)
    assert updated["resources"]["max_candidates"] == 40
    assert updated["resources"].get("workers") == cfg["resources"].get("workers")
    assert updated["guppy"]["enabled"] is True
    assert updated["guppy"]["explore_regions"] == 3
    assert updated["guppy"]["penalty_slots"] == 2
    assert updated["guppy"]["novel_slots"] == 1
    assert updated["guppy"]["explore_seed"] == 7
    assert updated["guppy"]["model"] == cfg["guppy"]["model"]
    assert updated["training_log"]["enabled"] is True
    assert updated["training_log"]["path"] == cfg["training_log"]["path"]
    form.pool_enabled = True
    form.pool_repo = "lab/guppy-pool"
    form.pool_contribute = False
    pooled = apply_run_form(updated, form)
    assert pooled["training_pool"]["enabled"] is True
    assert pooled["training_pool"]["repo"] == "lab/guppy-pool"
    assert pooled["training_pool"]["contribute"] is False
    assert pooled["training_pool"]["branch"] == "main"
    validate_config(_runnable(pooled))

    form.explore_seed = ""
    cleared = apply_run_form(updated, form)
    assert cleared["guppy"]["explore_seed"] is None
    form.training_path = "/tmp/training.tsv"
    form.guppy_model = "/tmp/guppy.joblib"
    args = guppy_train_args(form, default_config_path())
    assert args[1:4] == ["genomic_uniquity_pipeline.guppy", "train", form.training_path]
    assert args[args.index("--out") + 1] == form.guppy_model
    assert args[args.index("--penalty-share") + 1] == "0.05"
    form.training_path = ""
    try:
        guppy_train_args(form, default_config_path())
    except ValueError as exc:
        assert "training data" in str(exc)
    else:
        raise AssertionError("missing training data should be rejected")


def test_run_flags_follow_the_checkboxes():
    cfg = load_config(default_config_path())
    for key in ("reuse_unchanged_panels", "dry_run", "show_tool_output", "open_results_in_browser"):
        cfg.pop(key, None)
    form = RunForm.from_config(cfg)
    assert form.fresh is False
    assert form.dry_run is False
    assert form.open_results is False
    updated = apply_run_form(cfg, form)
    assert "reuse_unchanged_panels" not in updated
    assert "dry_run" not in updated
    assert "show_tool_output" not in updated
    assert updated["open_results_in_browser"] is False
    assert run_flag_args(form) == ["--no-open-results", "--no-show-tool-output"]

    form.fresh = True
    form.dry_run = True
    form.open_results = True
    form.show_tool_output = True
    updated = apply_run_form(cfg, form)
    assert updated["reuse_unchanged_panels"] is False
    assert updated["dry_run"] is True
    assert updated["open_results_in_browser"] is True
    assert updated["show_tool_output"] is True
    validate_config(_runnable(updated))
    assert run_flag_args(form) == [
        "--fresh",
        "--dry-run",
        "--open-results",
        "--show-tool-output",
    ]


def test_a_missing_starter_file_is_written_once(tmp_path):
    path = tmp_path / "default.json"
    assert ensure_starter_config(path) == path
    assert load_config(path) == default_config()
    save_config(path, {"targets": ["kept"]})
    ensure_starter_config(path)
    assert load_config(path)["targets"] == ["kept"]


def test_a_missing_config_file_is_written_from_the_defaults(tmp_path):
    path = tmp_path / "config.json"
    assert ensure_default_config(path) == path
    written = load_config(path)
    assert written == default_config()
    written["targets"] = ["/tmp/targets"]
    save_config(path, written)
    ensure_default_config(path)
    assert load_config(path)["targets"] == ["/tmp/targets"]


def test_accession_list_round_trip():
    cfg = default_config()
    cfg["targets"] = {"accessions": ["GCF_000219625.1", "NC_001886.1"]}
    cfg["neighbors"] = ["neighbors"]
    form = RunForm.from_config(cfg)
    assert form.targets_kind == "accessions"
    assert form.targets_accessions == "GCF_000219625.1\nNC_001886.1"
    assert form.neighbors_kind == "folder"
    updated = apply_run_form(cfg, form)
    assert updated["targets"] == {"accessions": ["GCF_000219625.1", "NC_001886.1"]}
    assert updated["neighbors"] == ["neighbors"]
    form.targets_kind = "folder"
    form.targets = "/tmp/targets"
    assert apply_run_form(cfg, form)["targets"] == ["/tmp/targets"]


def test_folder_panel_round_trip():
    cfg = default_config()
    cfg["targets"] = ["/data/targets", "/data/extra"]
    cfg["neighbors"] = ["/data/neighbors"]
    form = RunForm.from_config(cfg)
    assert form.targets_kind == "folder"
    assert form.targets == "/data/targets"
    assert apply_run_form(cfg, form)["targets"] == ["/data/targets", "/data/extra"]
    form.neighbors = "/data/other"
    assert apply_run_form(cfg, form)["neighbors"] == ["/data/other"]


def test_probe_tm_and_genmap_caps_round_trip():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    assert form.probe_min_tm == cfg["primer3"]["probe_min_tm"]
    assert form.probe_opt_tm == cfg["primer3"]["probe_opt_tm"]
    assert form.probe_max_tm == cfg["primer3"]["probe_max_tm"]
    assert form.neighbor_per_species == cfg["mappability"]["neighbor_index_genomes_per_species"]
    assert form.target_index_genomes == cfg["mappability"]["target_index_genomes"]
    form.probe_min_tm = 64
    form.neighbor_per_species = 1
    form.target_index_genomes = 5
    form.max_gap = 4
    form.template_flank = 80
    form.min_site_conservation = 0.4
    form.genmap_k = 21
    form.target_mismatches = 1
    form.neighbor_mismatches = 3
    form.include_probe = False
    updated = apply_run_form(cfg, form)
    assert updated["primer3"]["probe_min_tm"] == 64
    assert updated["primer3"]["probe_opt_tm"] == cfg["primer3"]["probe_opt_tm"]
    assert updated["mappability"]["neighbor_index_genomes_per_species"] == 1
    assert updated["mappability"]["target_index_genomes"] == 5
    assert updated["mappability"]["k"] == 21
    assert updated["mappability"]["e"] == cfg["mappability"]["e"]
    assert updated["uniqueness"]["max_gap"] == 4
    assert updated["primer3"]["template_flank"] == 80
    assert updated["primer3"]["min_site_conservation"] == 0.4
    assert updated["primer3"]["min_size"] == cfg["primer3"]["min_size"]
    assert updated["resources"]["target_mismatches"] == 1
    assert updated["resources"]["neighbor_mismatches"] == 3
    assert updated["resources"].get("workers") == cfg["resources"].get("workers")
    assert updated["blast"]["include_probe"] is False
    assert updated["blast"]["task"] == cfg["blast"]["task"]


def test_scoring_gc_follows_the_filters():
    cfg = load_config(default_config_path())
    form = RunForm.from_config(cfg)
    form.gc_min = 50
    form.gc_max = 60
    updated = apply_run_form(cfg, form)
    assert updated["filters"]["gc_range"] == [50, 60]
    assert updated["scoring"]["gc"]["min"] == 50
    assert updated["scoring"]["gc"]["max"] == 60
    assert updated["scoring"]["gc"]["ideal"] == 55
    assert updated["scoring"]["weights"] == cfg["scoring"]["weights"]
    assert updated["scoring"]["length"] == cfg["scoring"]["length"]


def test_preflight_explains_an_empty_folder_and_a_missing_tool(tmp_path):
    targets = tmp_path / "targets"
    neighbors = tmp_path / "neighbors"
    targets.mkdir()
    neighbors.mkdir()
    (neighbors / "neighbor.fna").write_text(">n\nACGT\n", encoding="utf-8")
    (targets / "compressed.fna.gz").write_text("not fasta", encoding="utf-8")
    cfg = default_config()
    cfg["targets"] = [str(targets)]
    cfg["neighbors"] = [str(neighbors)]
    cfg["output_prefix"] = str(tmp_path / "output")
    message = preflight_message(cfg, missing_tools=[])
    assert "How to fix it" in message
    assert "no FASTA" in message
    assert ".gz" in message

    (targets / "target.fna").write_text(">t\nACGT\n", encoding="utf-8")
    ready = preflight_message(cfg, missing_tools=[])
    assert ready == ""
    missing = preflight_message(cfg, missing_tools=["genmap"])
    assert "How to fix it" in missing
    assert "GenMap" in missing
    assert "run_app.sh" in missing

    cfg["coordinate_reference"] = "missing.fna"
    reference = preflight_message(cfg, missing_tools=[])
    assert "How to fix it" in reference
    assert "missing.fna" in reference


def test_preflight_stops_when_the_disk_is_nearly_full(tmp_path, monkeypatch):
    targets = tmp_path / "targets"
    neighbors = tmp_path / "neighbors"
    targets.mkdir()
    neighbors.mkdir()
    (targets / "target.fna").write_text(">t\nACGT\n", encoding="utf-8")
    (neighbors / "neighbor.fna").write_text(">n\nTTTT\n", encoding="utf-8")
    cfg = default_config()
    cfg["targets"] = [str(targets)]
    cfg["neighbors"] = [str(neighbors)]
    cfg["output_prefix"] = str(tmp_path / "output")
    monkeypatch.setattr(
        "genomic_uniquity_pipeline.disk_cache.free_bytes",
        lambda _path: 1024,
    )
    message = preflight_message(cfg, missing_tools=[])
    assert "free" in message
    assert "Clear cache" in message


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
