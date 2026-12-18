# test_disk_cache.py - hard-linked panels, free-space check, and Clear cache
from pathlib import Path

import pytest

from genomic_uniquity_pipeline.disk_cache import (
    MIN_FREE_BYTES,
    cache_inventory,
    clear_project_cache,
    copy_linked,
    ensure_free_space,
    format_bytes,
    link_or_copy,
    needed_run_bytes,
    remove_run_indexes,
)
from genomic_uniquity_pipeline.legacy_pipeline import PipelineError, stage_panel


def test_format_bytes_uses_the_next_unit():
    assert format_bytes(512) == "512 B"
    assert format_bytes(2048) == "2.0 KB"


def test_stage_panel_hard_links_when_the_disk_allows_it(tmp_path):
    source = tmp_path / "genome.fna"
    source.write_text(">g\nACGT\n", encoding="utf-8")
    dest = tmp_path / "staged"
    stage_panel([source], dest)
    staged = dest / "genome.fna"
    assert staged.read_text(encoding="utf-8") == ">g\nACGT\n"
    assert staged.stat().st_ino == source.stat().st_ino


def test_copy_linked_keeps_file_contents(tmp_path):
    source = tmp_path / "src"
    source.mkdir()
    (source / "a.txt").write_text("one\n", encoding="utf-8")
    dest = tmp_path / "dst"
    copy_linked(source, dest)
    assert (dest / "a.txt").read_text(encoding="utf-8") == "one\n"


def test_link_or_copy_falls_back_when_link_fails(tmp_path, monkeypatch):
    source = tmp_path / "genome.fna"
    source.write_text(">g\nACGT\n", encoding="utf-8")
    dest = tmp_path / "copy.fna"

    def boom(*_args, **_kwargs):
        raise OSError("no hard links")

    monkeypatch.setattr("genomic_uniquity_pipeline.disk_cache.os.link", boom)
    link_or_copy(source, dest)
    assert dest.read_text(encoding="utf-8") == ">g\nACGT\n"
    assert dest.stat().st_ino != source.stat().st_ino


def test_ensure_free_space_stops_when_the_disk_is_low(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "genomic_uniquity_pipeline.disk_cache.free_bytes",
        lambda _path: 10,
    )
    with pytest.raises(PipelineError, match="enough free disk space"):
        ensure_free_space(tmp_path, MIN_FREE_BYTES, what="start this run")


def test_needed_run_bytes_includes_a_floor_and_genmap():
    plain = needed_run_bytes(1000, genmap_on=False)
    mapped = needed_run_bytes(1000, genmap_on=True)
    assert plain >= MIN_FREE_BYTES
    assert mapped == plain + 1000


def _cache_config(root: Path) -> dict:
    panels = root / "test_data" / "ncbi" / "kept"
    (panels / "targets").mkdir(parents=True)
    (panels / "neighbors").mkdir()
    (panels / "targets" / "GCF_1.fna").write_text(">t\nACGT\n", encoding="utf-8")
    (panels / "ncbi_identity.json").write_text("{}\n", encoding="utf-8")
    (panels / "gene_annotations").mkdir()
    (panels / "gene_annotations" / "GCF_1.gff").write_text("##gff\n", encoding="utf-8")
    unused = root / "test_data" / "ncbi" / "old_run"
    unused.mkdir()
    (unused / "targets").mkdir()
    (unused / "targets" / "old.fna").write_text(">o\nTTTT\n", encoding="utf-8")
    index = root / "output" / "genmap_index_kept"
    index.mkdir(parents=True)
    (index / "index.bin").write_bytes(b"idx")
    leftover = root / "output" / "genmap_index_old"
    leftover.mkdir()
    (leftover / "index.bin").write_bytes(b"old")
    pool = root / "source" / "data" / "training_pool"
    pool.mkdir(parents=True)
    (pool / "training_data.tsv").write_text("run_id\n", encoding="utf-8")
    results = root / "output" / "kept"
    results.mkdir()
    (results / "results.html").write_text("<html></html>\n", encoding="utf-8")
    return {
        "targets": ["test_data/ncbi/kept/targets"],
        "neighbors": ["test_data/ncbi/kept/neighbors"],
        "output_prefix": "output/kept",
        "mappability": {"index": "output/genmap_index_kept"},
        "training_pool": {"cache_dir": "source/data/training_pool"},
    }


def test_clear_cache_keeps_results_and_panel_fastas(tmp_path):
    cfg = _cache_config(tmp_path)
    items = cache_inventory(cfg, tmp_path)
    assert any(item.label == "GenMap index" for item in items)
    message = clear_project_cache(cfg, tmp_path)
    assert "Cleared" in message
    kept = tmp_path / "test_data" / "ncbi" / "kept" / "targets" / "GCF_1.fna"
    assert kept.is_file()
    assert not (tmp_path / "test_data" / "ncbi" / "kept" / "ncbi_identity.json").exists()
    assert not (tmp_path / "test_data" / "ncbi" / "old_run").exists()
    assert not (tmp_path / "output" / "genmap_index_kept").exists()
    assert not (tmp_path / "output" / "genmap_index_old").exists()
    assert not (tmp_path / "source" / "data" / "training_pool").exists()
    assert (tmp_path / "output" / "kept" / "results.html").is_file()


def test_remove_run_indexes_deletes_the_configured_index(tmp_path):
    index = tmp_path / "output" / "genmap_index"
    target = tmp_path / "output" / "genmap_index_targets"
    index.mkdir(parents=True)
    target.mkdir()
    (index / "x").write_text("i\n", encoding="utf-8")
    (target / "x").write_text("t\n", encoding="utf-8")
    freed = remove_run_indexes({"mappability": {"index": "output/genmap_index"}}, tmp_path)
    assert freed > 0
    assert not index.exists()
    assert not target.exists()
