"""Offscreen smoke test: the window loads config and moves its progress bars."""
import json
import os
import time

import pytest
from PySide6.QtCore import Qt  # noqa: E402

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import (  # noqa: E402
    QApplication,
    QGroupBox,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QToolButton,
)

from genomic_uniquity_pipeline.app.config_form import (  # noqa: E402
    apply_run_form,
    default_config,
)
from genomic_uniquity_pipeline.app.window import MainWindow  # noqa: E402
from genomic_uniquity_pipeline.pipeline import validate_config  # noqa: E402


@pytest.fixture(scope="module")
def qapp():
    return QApplication.instance() or QApplication([])


def test_window_loads_config_and_applies_progress(qapp):
    del qapp
    window = MainWindow()
    try:
        assert "FASTA" in window.targets.toolTip()
        assert ".fna" in window.targets.toolTip()
        assert "off-target" in window.neighbors.toolTip()
        assert ".nal" in window.broader_db.toolTip()
        assert window.findChildren(QLabel, "field-info")
        titles = [
            box.title()
            for i in range(window._form_host.layout().count())
            if isinstance((box := window._form_host.layout().itemAt(i).widget()), QGroupBox)
        ]
        assert titles.index("M.U.P.") < titles.index("Filters")
        assert titles.index("Filters") < titles.index("Guppy")
        assert titles.index("Guppy") < titles.index("Primer3")
        assert titles.index("Guppy") < titles.index("Flags")
        assert titles[-1] == "Flags"
        assert window.fresh_run.text().startswith("Fresh run")
        assert window.fresh_run.isChecked() is not bool(
            window._raw.get("reuse_unchanged_panels", True)
        )
        assert window.max_candidates.value() == window._raw["resources"]["max_candidates"]
        assert "unique regions" in window.max_candidates.toolTip()
        assert not hasattr(window, "_train")
        assert "ranks regions automatically" in window.guppy_note.text()
        assert "Primer3 penalty" in window.guppy_note.text()
        assert "do not want public" in window.pool_disclaimer.text()
        assert "selected pool is public" in window.pool_disclaimer.text()
        assert "default pool is public" not in window.pool_disclaimer.text()
        assert window._read_form().guppy_enabled is True
        assert window._read_form().training_enabled is True
        assert "--fresh" in window.fresh_run.toolTip()
        advanced = window.findChildren(QToolButton, "advanced-toggle")
        assert len(advanced) == 8
        assert all(not toggle.isChecked() for toggle in advanced)
        assert {toggle.text() for toggle in advanced} == {"Advanced"}
        assert window.pool_enabled.isChecked() is bool(
            (window._raw.get("training_pool") or {}).get("enabled", True)
        )
        assert window.pool_repo.text() == (
            (window._raw.get("training_pool") or {}).get("repo") or "ejac6002/GUP-training"
        )
        assert "private pool" in window.pool_token.toolTip()
        assert window.pool_token.echoMode() == window.pool_token.EchoMode.Password
        assert "anyone can read" in window.pool_disclaimer.text()
        assert not window.pool_disclaimer.isHidden()
        assert not window.pool_enabled.isHidden()
        assert not window.pool_repo.isHidden()
        assert not window.pool_contribute.isHidden()
        assert not window.pool_token.isHidden()
        assert not window.pool_pull.isHidden()
        assert not window.pool_push.isHidden()
        guppy_box = next(
            box
            for i in range(window._form_host.layout().count())
            if isinstance((box := window._form_host.layout().itemAt(i).widget()), QGroupBox)
            and box.title() == "Guppy"
        )
        assert window.pool_disclaimer in guppy_box.findChildren(QLabel)
        assert window.pool_contribute.isChecked() is bool(
            (window._raw.get("training_pool") or {}).get("contribute", True)
        )
        assert window.k.value() == window._raw["uniqueness"]["k"]
        assert window.max_gap.value() == window._raw["uniqueness"]["max_gap"]
        assert window.template_flank.value() == window._raw["primer3"]["template_flank"]
        assert window.min_site_conservation.value() == window._raw["primer3"]["min_site_conservation"]
        assert window.genmap_k.value() == window._raw["mappability"]["k"]
        assert window.target_mismatches.value() == window._raw["resources"]["target_mismatches"]
        assert window.neighbor_mismatches.value() == window._raw["resources"]["neighbor_mismatches"]
        assert window.target_species.text() == window._raw["identity_check"]["target_species"]
        assert window.identity_enabled.isChecked() is bool(window._raw["identity_check"]["enabled"])
        assert window.local_identity.isChecked() is bool(
            window._raw["identity_check"]["local_check"]["enabled"]
        )
        assert window.coordinate_reference.text() == (window._raw.get("coordinate_reference") or "")
        assert window.genmap_index.text() == window._raw["mappability"]["index"]
        assert window.genmap_enabled.isChecked() is bool(window._raw["mappability"].get("enabled", True))
        assert "mappability cutoff" in window.genmap_enabled.toolTip()
        assert window.targets_kind.currentText() == "Folder"
        assert window.targets_note.text()
        assert window.probe_min_tm.value() == window._raw["primer3"]["probe_min_tm"]
        assert window.neighbor_per_species.value() == (
            window._raw["mappability"]["neighbor_index_genomes_per_species"]
        )
        assert "slow" in window.neighbor_per_species.toolTip()
        assert window.max_scored_contigs.value() == window._raw["filters"]["max_scored_target_contigs"]
        assert "Saccharomycotina" in window.identity_enabled.toolTip()
        assert "virus" in window.identity_enabled.toolTip()
        assert "longest target" in window.coordinate_reference.toolTip()
        assert window.blast_enabled.isChecked() is bool(window._raw["blast"]["enabled"])
        assert window.exclude_target.isChecked() is bool(window._raw["blast"]["exclude_target"])
        assert "plant_pathogen_excl_panel" in window.exclude_target.toolTip()
        form = window._read_form()
        updated = apply_run_form(window._raw, form)
        ready = dict(updated)
        ready["targets"] = updated.get("targets") or ["targets"]
        ready["neighbors"] = updated.get("neighbors") or ["neighbors"]
        validate_config(ready)
        assert updated["guppy"] == window._raw["guppy"]
        assert updated["resources"]["max_candidates"] == window._raw["resources"]["max_candidates"]
        assert updated["training_log"] == window._raw["training_log"]
        assert updated["training_pool"]["repo"] == window._raw["training_pool"]["repo"]
        assert updated["training_pool"]["enabled"] == window._raw["training_pool"]["enabled"]
        assert updated["identity_check"] == window._raw["identity_check"]
        expected_map = dict(window._raw["mappability"])
        expected_map["enabled"] = bool(window._raw["mappability"].get("enabled", True))
        assert updated["mappability"] == expected_map
        assert updated.get("coordinate_reference", "") == (window._raw.get("coordinate_reference") or "")
        assert updated["filters"]["max_scored_target_contigs"] == window._raw["filters"]["max_scored_target_contigs"]
        assert updated["uniqueness"]["k"] == window._raw["uniqueness"]["k"]
        assert updated["uniqueness"]["min_target_fraction"] == window._raw["uniqueness"]["min_target_fraction"]
        window._apply_event(
            {
                "stage": "MUP",
                "stage_index": 1,
                "stage_total": 11,
                "step_frac": 0.5,
                "elapsed": 12,
                "item_done": 3,
                "item_total": 10,
                "item_label": "MUP",
            }
        )
        assert window._step.value() == 500
        assert window._pipeline.value() == 1
        assert window._pipeline.format() == "1/11"
        assert "MUP" in window._stage.text()
        assert "3/10" in window._stage.text()
        assert "00:12" not in window._stage.text()
        window._apply_event(
            {
                "stage": "GenMap",
                "stage_index": 2,
                "stage_total": 11,
                "step_frac": 0.2,
                "elapsed": 65,
                "cpu": 40,
                "mem_mb": 180,
                "remaining": 125,
            }
        )
        assert window._time.text() == "01:05"
        assert window._left.text() == "02:05"
        assert window._cpu.text() == "40%"
        assert window._memory.text() == "180 MB"
        assert window._log.maximumBlockCount() == 2000
        window._python_running = lambda: True
        now = time.monotonic()
        window._elapsed_at = now - 5.4
        window._remaining_at = now - 4.4
        window._tick_clock()
        assert window._time.text() == "01:10"
        assert window._left.text() == "02:00"
    finally:
        window.close()


def test_virus_choice_loosens_within_species_limits(qapp):
    del qapp
    window = MainWindow()
    try:
        window.diversity.setCurrentText("Virus")
        assert window.min_target_fraction.value() == 0.5
        assert window.min_site_conservation.value() == 0.5
        assert window.min_target_sensitivity.value() == 0.8
        assert window.max_gap.value() == 5
        assert window.genmap_enabled.isChecked() is False
        assert window.identity_enabled.isChecked() is False
        assert window._read_form().diversity == "virus"
        window.diversity.setCurrentText("Conserved")
        assert window.min_target_fraction.value() == 0.75
        assert window.min_site_conservation.value() == 0.85
        assert window._read_form().diversity == "conserved"
    finally:
        window.close()


def test_reset_writes_the_starter_over_the_open_config(qapp, tmp_path):
    del qapp
    window = MainWindow()
    try:
        assert window._reset.text() == "Reset to default"
        assert window._clear_cache.text() == "Clear cache"
        assert "GenMap indexes" in window._clear_cache.toolTip()
        live = tmp_path / "config.json"
        live.write_text('{"targets": ["keep-me"], "uniqueness": {"k": 11}}\n')
        window._config_path = live
        window.k.setValue(11)
        window._apply_starter()
        written = json.loads(live.read_text())
        assert written["targets"] == ["test_data/TESTDATA/targets"]
        assert written["output_prefix"] == "output/TESTDATA"
        assert written["uniqueness"]["k"] == default_config()["uniqueness"]["k"]
        assert window.k.value() == default_config()["uniqueness"]["k"]
        assert window.targets.text() == "test_data/TESTDATA/targets"
        assert "reset" in window._log.toPlainText()
    finally:
        window.close()


def test_windows_window_keeps_genmap_values_without_showing_them(qapp, monkeypatch):
    """Windows has no GenMap. Hiding those rows must not delete the Qt controls."""
    del qapp
    monkeypatch.setattr("sys.platform", "win32")
    monkeypatch.setattr(
        "genomic_uniquity_pipeline.app.window.shutil.which",
        lambda name: name,
    )
    window = MainWindow()
    try:
        form = window._read_form()
        assert form.genmap_enabled is False
        assert form.genmap_k == window.genmap_k.value()
        assert window.genmap_enabled.isHidden()
        assert not window.genmap_index.isVisible()
        assert window.mappability_threshold.isHidden()
        assert window.findChildren(QLabel, "field-info")
        titles = [
            box.title()
            for i in range(window._form_host.layout().count())
            if isinstance((box := window._form_host.layout().itemAt(i).widget()), QGroupBox)
        ]
        assert "Panels" in titles
        assert {toggle.text() for toggle in window.findChildren(QToolButton, "advanced-toggle")} == {
            "Advanced",
        }
    finally:
        window.close()


def test_stopping_the_run_does_not_blame_the_genome_files(qapp, monkeypatch):
    del qapp
    window = MainWindow()
    warnings = []
    monkeypatch.setattr(
        "genomic_uniquity_pipeline.app.window.QMessageBox.warning",
        lambda *args: warnings.append(args),
    )
    try:
        window._phase = "pipeline"
        window._stop_requested = True
        window._on_finished(15, 0)
        assert window._stage.text() == "Stopped"
        assert "run stopped" in window._log.toPlainText()
        assert "FASTA" not in window._log.toPlainText()
        assert warnings == []

        window._log.clear()
        window._phase = "pipeline"
        window._on_finished(1, 0)
        assert window._stage.text() == "Stopped"
        assert warnings == []
    finally:
        window.close()


def test_clear_cache_dialog_scrolls_a_long_file_list(qapp, monkeypatch):
    """A long cache list stays in a fixed window and scrolls."""
    del qapp
    window = MainWindow()
    seen = {}
    listing = "Would clear 12 GB.\n" + "\n".join(
        f"  NCBI cache: test_data/ncbi/run_{i} — 1 MB" for i in range(80)
    )

    def fake_exec(dialog):
        box = dialog.findChild(QPlainTextEdit, "cache-listing")
        seen["size"] = (dialog.width(), dialog.height())
        seen["text"] = box.toPlainText() if box is not None else ""
        seen["readonly"] = bool(box is not None and box.isReadOnly())
        seen["scroll"] = (
            box.verticalScrollBarPolicy() if box is not None else None
        )
        dialog.reject()
        return 0

    monkeypatch.setattr(
        "genomic_uniquity_pipeline.app.window.QDialog.exec",
        fake_exec,
    )
    try:
        assert window._confirm_clear_cache(listing) is False
        assert seen["readonly"] is True
        assert "run_79" in seen["text"]
        assert seen["size"][0] <= 640
        assert seen["size"][1] <= 420
        assert seen["scroll"] != Qt.ScrollBarPolicy.ScrollBarAlwaysOff
    finally:
        window.close()


def test_upload_is_the_highlighted_pool_choice(qapp, monkeypatch):
    """Start highlights upload. Keeping the run local is the opt-out."""
    del qapp
    window = MainWindow()
    seen = {}

    def fake_exec(box):
        default = box.defaultButton()
        seen["default"] = default.text() if default is not None else ""
        seen["roles"] = {
            button.text(): box.buttonRole(button)
            for button in box.buttons()
        }
        for button in box.buttons():
            if button.text() == "Upload after the run":
                button.click()
        return 0

    monkeypatch.setattr(
        "genomic_uniquity_pipeline.app.window.QMessageBox.exec",
        fake_exec,
    )
    try:
        cfg = {
            "training_pool": {
                "enabled": True,
                "contribute": True,
                "repo": "ejac6002/GUP-training",
            }
        }
        assert window._confirm_pool_contribute(cfg) is True
        assert window._skip_pool_contribute is False
        assert seen["default"] == "Upload after the run"
        assert seen["roles"]["Upload after the run"] == QMessageBox.ButtonRole.AcceptRole
        assert seen["roles"]["Keep this run local"] == QMessageBox.ButtonRole.ActionRole
    finally:
        window.close()


def test_a_download_event_switches_the_panel_to_the_folder(qapp):
    del qapp
    window = MainWindow()
    try:
        window._raw = {"targets": {"accessions": ["NC_1"]}, "neighbors": ["neighbors"]}
        window._adopt_downloaded_panels({"targets": "test_data/ncbi/targets"})
        assert window.targets_kind.currentText() == "Folder"
        assert window.targets.text() == "test_data/ncbi/targets"
        assert window._raw["targets"] == ["test_data/ncbi/targets"]
        assert window._raw["neighbors"] == ["neighbors"]
        assert "test_data/ncbi/targets" in window._log.toPlainText()
    finally:
        window.close()
