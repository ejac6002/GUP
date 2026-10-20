# test_testdata_archive.py - datetime TestDataArchive consolidation
from datetime import datetime

from genomic_uniquity_pipeline.testdata_archive import (
    plan_backfill_genmap,
    plan_consolidation,
    run_archive,
    slug_from_archive_name,
    stamp_from_path,
    unique_datetime_dest,
)


def test_slug_from_archive_name():
    assert slug_from_archive_name("run_001_cmichiganensis", "x") == "cmichiganensis"
    assert slug_from_archive_name("20260921_163512_cmichiganensis", "x") == "cmichiganensis"


def test_unique_datetime_dest_avoids_collisions(tmp_path):
    when = datetime(2026, 9, 21, 16, 35, 12)
    first = unique_datetime_dest(tmp_path, when, "cmichiganensis")
    first.mkdir()
    second = unique_datetime_dest(tmp_path, when, "cmichiganensis")
    assert second.name == "20260921_163512_cmichiganensis_2"


def test_plan_archives_current_and_migrates(tmp_path):
    output = tmp_path / "cmichiganensis_casj009"
    archive = tmp_path / "archive"
    testdata = tmp_path / "TestDataArchive"
    genmap = tmp_path / "genmap_index_cmichiganensis"
    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (output / "results.json").write_text("{}", encoding="utf-8")
    archive.mkdir()
    old = archive / "run_001_cmichiganensis"
    old.mkdir()
    (old / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (old / "results.json").write_text("{}", encoding="utf-8")
    testdata.mkdir()
    legacy = testdata / "run_004_cmichiganensis"
    legacy.mkdir()
    (legacy / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (legacy / "results.json").write_text("{}", encoding="utf-8")
    genmap.mkdir()
    (genmap / "index.info").write_text("idx\n", encoding="utf-8")

    plan = plan_consolidation(
        output, archive, testdata, "cmichiganensis", genmap_index=genmap
    )
    actions = [move.action for move in plan]
    assert actions.count("archive_current") == 1
    assert actions.count("move") == 2  # current interim + existing archive
    assert actions.count("rename") == 1
    assert actions.count("copy_genmap") == 1
    genmap_move = next(move for move in plan if move.action == "copy_genmap")
    assert genmap_move.source == genmap
    assert genmap_move.destination.name == "genmap_index"
    assert all(
        move.destination.parent == testdata
        for move in plan
        if move.action in {"move", "rename"}
    )


def test_plan_marks_incomplete_current_run(tmp_path):
    output = tmp_path / "current"
    archive = tmp_path / "archive"
    testdata = tmp_path / "TestDataArchive"
    output.mkdir()
    (output / "markers.json").write_text("[]\n", encoding="utf-8")
    archive.mkdir()
    testdata.mkdir()

    plan = plan_consolidation(output, archive, testdata, "virus")
    archive_move = next(move for move in plan if move.action == "archive_current")
    assert archive_move.destination.name == "run_001_virus_incomplete"
    migrate = next(move for move in plan if move.action == "move")
    assert migrate.destination.name.endswith("_virus_incomplete")


def test_run_archive_copies_genmap_and_keeps_live_index(tmp_path):
    output = tmp_path / "current"
    archive = tmp_path / "archive"
    testdata = tmp_path / "TestDataArchive"
    genmap = tmp_path / "genmap_index_virus"
    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (output / "results.json").write_text('{"ok": true}', encoding="utf-8")
    archive.mkdir()
    prior = archive / "run_001_virus"
    prior.mkdir()
    (prior / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (prior / "results.json").write_text("{}", encoding="utf-8")
    genmap.mkdir()
    (genmap / "index.info").write_text("idx\n", encoding="utf-8")

    cfg = {
        "output_prefix": str(output),
        "archive_dir": str(archive),
        "test_data_archive": str(testdata),
        "archive_label": "virus",
        "mappability": {"k": 25, "e": 2, "index": str(genmap)},
    }
    completed = run_archive(cfg)
    assert not output.exists()
    assert genmap.is_dir()
    assert (genmap / "index.info").exists()
    assert any(move.action == "copy_genmap" for move in completed)
    current_dest = next(move.destination for move in completed if move.action == "copy_genmap")
    assert current_dest.is_dir()
    assert (current_dest / "index.info").read_text(encoding="utf-8") == "idx\n"
    assert (current_dest.parent / "genmap_index_provenance.txt").exists()


def test_backfill_genmap_into_newest_archive(tmp_path):
    testdata = tmp_path / "TestDataArchive"
    genmap = tmp_path / "genmap_index_virus"
    older = testdata / "20260920_120000_virus"
    newer = testdata / "20260921_150000_virus"
    older.mkdir(parents=True)
    newer.mkdir(parents=True)
    genmap.mkdir()
    (genmap / "index.info").write_text("idx\n", encoding="utf-8")

    plan = plan_backfill_genmap(testdata, "virus", genmap)
    assert len(plan) == 1
    assert plan[0].destination == newer / "genmap_index"

    cfg = {
        "output_prefix": str(tmp_path / "missing_current"),
        "archive_dir": str(tmp_path / "archive"),
        "test_data_archive": str(testdata),
        "archive_label": "virus",
        "mappability": {"k": 25, "e": 2, "index": str(genmap)},
    }
    completed = run_archive(cfg, archive_current=False, backfill_genmap=True)
    assert len(completed) == 1
    assert (newer / "genmap_index" / "index.info").exists()
    assert genmap.is_dir()


def test_run_archive_executes(tmp_path):
    output = tmp_path / "current"
    archive = tmp_path / "archive"
    testdata = tmp_path / "TestDataArchive"
    output.mkdir()
    (output / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (output / "results.json").write_text('{"ok": true}', encoding="utf-8")
    archive.mkdir()
    prior = archive / "run_001_virus"
    prior.mkdir()
    (prior / "results.html").write_text("<html></html>\n", encoding="utf-8")
    (prior / "results.json").write_text("{}", encoding="utf-8")

    cfg = {
        "output_prefix": str(output),
        "archive_dir": str(archive),
        "test_data_archive": str(testdata),
        "archive_label": "virus",
    }
    completed = run_archive(cfg)
    assert not output.exists()
    assert list(archive.iterdir()) == []
    names = sorted(path.name for path in testdata.iterdir() if path.is_dir())
    assert len(names) == 2
    assert all("_virus" in name or name.endswith("_virus") or "_virus_" in name for name in names)
    assert all(name[:8].isdigit() for name in names)


def test_stamp_prefers_results_json(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    results = run / "results.json"
    results.write_text("{}", encoding="utf-8")
    assert stamp_from_path(run) == datetime.fromtimestamp(results.stat().st_mtime)
