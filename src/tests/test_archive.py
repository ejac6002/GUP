# test_archive.py - previous-run archiving into run_NNN_<virus>
import json
import os
from pathlib import Path

from genomic_uniquity_pipeline.pipeline import (
    archive_existing_output,
    archive_slug,
    is_incomplete_run,
    next_archive_run_number,
    write_run_status,
)


def test_archive_slug_uses_short_label():
    output = Path("/tmp/output/cmichiganensis_casj009")
    assert archive_slug({}, output) == "cmichiganensis"
    assert archive_slug({"archive_label": "Nebraskensis"}, output) == "nebraskensis"


def test_archive_moves_prior_run_with_incrementing_number(tmp_path):
    output = tmp_path / "cmichiganensis_casj009"
    archive = tmp_path / "archive"
    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    write_run_status(output, "complete")

    first = archive_existing_output(output, archive, "cmichiganensis")
    assert first == archive / "run_001_cmichiganensis"
    assert first.is_dir()
    assert (first / "results.html").exists()
    assert not output.exists()

    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    write_run_status(output, "complete")
    second = archive_existing_output(output, archive, "cmichiganensis")
    assert second == archive / "run_002_cmichiganensis"
    assert next_archive_run_number(archive) == 3


def test_archive_labels_incomplete_runs(tmp_path):
    output = tmp_path / "cmichiganensis_casj009"
    archive = tmp_path / "archive"
    output.mkdir()
    (output / "markers.json").write_text("[]\n", encoding="utf-8")
    assert is_incomplete_run(output)

    dest = archive_existing_output(output, archive, "cmichiganensis")
    assert dest == archive / "run_001_cmichiganensis_incomplete"
    assert (dest / "markers.json").exists()


def test_archive_labels_quit_status_as_incomplete(tmp_path):
    output = tmp_path / "run"
    archive = tmp_path / "archive"
    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    write_run_status(output, "incomplete", reason="quit")
    assert is_incomplete_run(output)
    dest = archive_existing_output(output, archive, "virus")
    assert dest == archive / "run_001_virus_incomplete"


def test_archive_slims_bulk_artifacts(tmp_path, monkeypatch):
    import genomic_uniquity_pipeline.pipeline as pipeline

    monkeypatch.setattr(pipeline, "_SLIM_RESULTS_MIN_BYTES", 0)
    output = tmp_path / "run"
    archive = tmp_path / "archive"
    for folder in ("in_silico_tests", "targets", "neighbors", "mappability_panel", "primer3"):
        (output / folder).mkdir(parents=True)
        (output / folder / "x.txt").write_text("data\n", encoding="utf-8")
    for name in ("upstream_checkpoint.json", "presence_matrix.tsv", "results.html",
                 "tool_output.log", "panel_fingerprint.json", "markers.json"):
        (output / name).write_text("{}\n", encoding="utf-8")
    (output / "results.json").write_text(
        json.dumps({"candidates": [{"candidate_id": "P1"}], "tests": [{"hit": 1}] * 50}),
        encoding="utf-8",
    )
    os.utime(output / "results.json", (1_000_000, 1_000_000))
    write_run_status(output, "complete")

    dest = archive_existing_output(output, archive, "virus")
    kept = {path.name for path in dest.iterdir()}
    assert kept == {"primer3", "results.html", "tool_output.log", "panel_fingerprint.json",
                    "markers.json", "results.json", "run_status.json"}
    payload = json.loads((dest / "results.json").read_text(encoding="utf-8"))
    assert payload == {"candidates": [{"candidate_id": "P1"}]}
    assert (dest / "results.json").stat().st_mtime == 1_000_000


def test_archive_keeps_everything_when_not_slimmed(tmp_path):
    output = tmp_path / "run"
    output.mkdir()
    (output / "presence_matrix.tsv").write_text("x\n", encoding="utf-8")
    dest = archive_existing_output(output, tmp_path / "archive", "virus", slim=False)
    assert (dest / "presence_matrix.tsv").exists()


def test_archive_skips_empty_or_ds_store_only(tmp_path):
    output = tmp_path / "run"
    archive = tmp_path / "archive"
    output.mkdir()
    (output / ".DS_Store").write_bytes(b"x")
    assert archive_existing_output(output, archive, "virus") is None
    assert output.exists()
