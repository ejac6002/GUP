# test_blast_panel_overlap.py - BLAST DB must not duplicate target/neighbor panels
from pathlib import Path

import pytest

from genomic_uniquity_pipeline.adapters import (
    assert_blast_dbs_exclude_panels,
    find_blast_panel_duplicates,
    index_panel_sequences,
    resolve_blast_sequence_sources,
)


def _write_fasta(path: Path, header: str, sequence: str) -> Path:
    path.write_text(f">{header}\n{sequence}\n", encoding="utf-8")
    return path


def test_resolve_prefers_combined_fasta(tmp_path):
    db_dir = tmp_path / "blast"
    db_dir.mkdir()
    combined = db_dir / "panel_combined.fasta"
    combined.write_text(">X\nACGT\n", encoding="utf-8")
    (db_dir / "0001_Y.fna").write_text(">Y\nTTTT\n", encoding="utf-8")
    sources = resolve_blast_sequence_sources(db_dir / "panel")
    assert sources == [combined]


def test_detects_accession_and_sequence_duplicates(tmp_path):
    target = _write_fasta(tmp_path / "target.fasta", ">T1 target", "ACGTACGT")
    neighbor = _write_fasta(tmp_path / "neighbor.fasta", ">N1 neigh", "GGGGCCCC")
    db_dir = tmp_path / "blast"
    db_dir.mkdir()
    _write_fasta(db_dir / "db_combined.fasta", ">T1 also in blast", "ACGTACGT")
    _write_fasta(tmp_path / "extra.fasta", ">Z1", "GGGGCCCC")  # unused

    by_id, by_hash = {}, {}
    for label, paths in (("target", [target]), ("neighbor", [neighbor])):
        ids, hashes = index_panel_sequences(paths, panel_label=label)
        by_id.update(ids)
        by_hash.update(hashes)

    overlaps = find_blast_panel_duplicates(db_dir / "db", by_id, by_hash)
    assert any("accession T1" in item for item in overlaps)


def test_assert_raises_on_overlap(tmp_path):
    target = _write_fasta(tmp_path / "target.fasta", ">SAME.1", "AAAAAAAA")
    neighbor = _write_fasta(tmp_path / "neighbor.fasta", ">OTHER.1", "CCCCCCCC")
    db_dir = tmp_path / "blast"
    db_dir.mkdir()
    _write_fasta(db_dir / "ncbi_combined.fasta", ">SAME.1 contaminant", "AAAAAAAA")

    with pytest.raises(RuntimeError, match="duplicate target/neighbor"):
        assert_blast_dbs_exclude_panels(
            [db_dir / "ncbi"],
            [target],
            [neighbor],
        )


def test_assert_passes_when_clean(tmp_path):
    target = _write_fasta(tmp_path / "target.fasta", ">T1", "ACGTACGT")
    neighbor = _write_fasta(tmp_path / "neighbor.fasta", ">N1", "TTTTTTTT")
    db_dir = tmp_path / "blast"
    db_dir.mkdir()
    _write_fasta(db_dir / "ncbi_combined.fasta", ">B1 unrelated", "GGGGGGGG")

    assert_blast_dbs_exclude_panels(
        [db_dir / "ncbi"],
        [target],
        [neighbor],
    )


def test_accession_dump_detects_overlap(tmp_path, monkeypatch):
    """Without FASTA sources, overlap check uses blastdbcmd %a — not full FASTA."""
    from genomic_uniquity_pipeline import adapters

    target = _write_fasta(tmp_path / "target.fasta", ">NC_999999.1", "ACGTACGT")
    neighbor = _write_fasta(tmp_path / "neighbor.fasta", ">N1", "TTTTTTTT")
    db_prefix = tmp_path / "blast" / "ncbi_seqs"
    db_prefix.parent.mkdir()
    dump_dir = tmp_path / "dump"

    def fake_dump(database, output):
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(
            "NC_999999.1\n"
            "NZ_OTHER.1\n",
            encoding="utf-8",
        )
        return output

    monkeypatch.setattr(adapters, "dump_blast_db_accessions", fake_dump)
    monkeypatch.setattr(adapters, "resolve_blast_sequence_sources", lambda _db: [])

    by_id, by_hash = index_panel_sequences([target], panel_label="target")
    n_ids, n_hashes = index_panel_sequences([neighbor], panel_label="neighbor")
    by_id.update(n_ids)
    by_hash.update(n_hashes)

    overlaps = find_blast_panel_duplicates(db_prefix, by_id, by_hash, dump_dir=dump_dir)
    assert any("NC_999999.1" in item for item in overlaps)
    assert (dump_dir / "ncbi_seqs_accessions.txt").is_file()
    # Must not create a full FASTA dump
    assert not (dump_dir / "ncbi_seqs_dump.fasta").exists()
