# test_genmap_neighbor_cap.py - per-species neighbor cap for the main GenMap index
import json
from pathlib import Path

import pytest

from genomic_uniquity_pipeline import pipeline
from genomic_uniquity_pipeline.identity_check import GenomeIdentity, PanelIdentity
from genomic_uniquity_pipeline.pipeline import (
    neighbor_species,
    pick_neighbor_genmap_panel,
    validate_config,
)


def _fasta(directory: Path, name: str, header: str, size: int) -> Path:
    path = directory / name
    path.write_text(f">{name} {header}\n{'A' * size}\n", encoding="utf-8")
    return path


def _identity(path: Path, species: str | None, local: str | None = None) -> GenomeIdentity:
    return GenomeIdentity(
        path=path, folder="neighbor", accession=None, status="OK", species=species,
        ani=99.0, scored_as="neighbor", reason="", local_species=local,
    )


def test_species_prefers_identity_then_header_and_keeps_unnamed_apart(tmp_path):
    ncbi = _fasta(tmp_path, "a.fna", "Wrong name", 10)
    local = _fasta(tmp_path, "b.fna", "Wrong name", 10)
    header = _fasta(tmp_path, "c.fna", "MAG: Clavibacter michiganensis strain X", 10)
    unnamed1 = _fasta(tmp_path, "d.fna", "Leifsonia sp. Leaf264", 10)
    unnamed2 = _fasta(tmp_path, "e.fna", "Leifsonia sp. Root60", 10)
    identity = PanelIdentity(
        (_identity(ncbi, "Curtobacterium pusillum"),
         _identity(local, "Curtobacterium pusillum", local="Curtobacterium citreum")),
        "Rathayibacter", 96.0,
    )

    species = neighbor_species([ncbi, local, header, unnamed1, unnamed2], identity)

    assert species[ncbi] == "Curtobacterium pusillum"
    assert species[local] == "Curtobacterium citreum"
    assert species[header] == "Clavibacter michiganensis"
    assert species[unnamed1] != species[unnamed2]


def test_cap_keeps_largest_per_species_in_input_order(tmp_path):
    sizes = {"a.fna": 10, "b.fna": 40, "c.fna": 30, "d.fna": 20, "e.fna": 5}
    paths = [_fasta(tmp_path, name, "x", size) for name, size in sizes.items()]
    species = {paths[0]: "S one", paths[1]: "S one", paths[2]: "S one",
               paths[3]: "S two", paths[4]: "unnamed:e.fna"}

    panel = pick_neighbor_genmap_panel(paths, species, 2)

    assert [path.name for path in panel] == ["b.fna", "c.fna", "d.fna", "e.fna"]


def _cfg():
    cfg = json.loads((Path(__file__).resolve().parents[2] / "config" / "config.json").read_text())
    cfg["targets"] = cfg.get("targets") or ["targets"]
    cfg["neighbors"] = cfg.get("neighbors") or ["neighbors"]
    return cfg


@pytest.mark.parametrize("bad", [-1, 2.5, True, "20"])
def test_validate_config_rejects_bad_cap(bad):
    cfg = _cfg()
    cfg["mappability"]["neighbor_index_genomes_per_species"] = bad
    with pytest.raises(ValueError, match="neighbor_index_genomes_per_species"):
        validate_config(cfg)


def test_cap_in_genmap_cache_key_only_when_set(tmp_path):
    fasta = tmp_path / "a.fna"
    fasta.write_text(">a\nACGT\n")
    cfg = _cfg()
    cfg["mappability"]["neighbor_index_genomes_per_species"] = 0
    validate_config(cfg)
    assert "neighbor_index_genomes_per_species" not in (
        pipeline.build_panel_reuse_key([fasta], [fasta], cfg)["genmap"]
    )
    cfg["mappability"]["neighbor_index_genomes_per_species"] = 20
    validate_config(cfg)
    key = pipeline.build_panel_reuse_key([fasta], [fasta], cfg)
    assert key["genmap"]["neighbor_index_genomes_per_species"] == 20
    assert key["design"]["neighbor_index_genomes_per_species"] == 20
