"""Offscreen smoke test: the window loads config and moves its progress bars."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication, QGroupBox, QLabel  # noqa: E402

from genomic_uniquity_pipeline.app.config_form import apply_run_form  # noqa: E402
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
        assert titles.index("M.U.P.") < titles.index("Primer3")
        assert window.k.value() == 31
        assert "Clavibacter" in window.target_species.text()
        assert window.blast_enabled.isChecked()
        form = window._read_form()
        updated = apply_run_form(window._raw, form)
        validate_config(updated)
        assert updated["guppy"] == window._raw["guppy"]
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
    finally:
        window.close()
