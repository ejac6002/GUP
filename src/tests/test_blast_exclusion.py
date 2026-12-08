"""Keep-list and stamp for excluding the current target from BLAST."""
import json

from genomic_uniquity_pipeline.blast_exclusion import (
    current_stamp,
    exclusion_pair,
    stamp_matches,
    write_keep_list,
    write_stamp,
)


def _titles(path):
    path.write_text(
        "NZ_CM000001.1\tClavibacter michiganensis strain A\n"
        "NZ_CM000002.1\tClavibacter sepedonicus strain B\n"
        "NZ_CP000003.1\tRathayibacter tritici strain C\n"
        "NZ_CP000004.1\tPseudomonas syringae strain D\n",
        encoding="utf-8",
    )


def _panel(folder, name, accession):
    folder.mkdir()
    (folder / name).write_text(f">{accession} example genome\nACGT\n", encoding="utf-8")


def test_keep_list_drops_panel_accessions_and_taxon_titles(tmp_path):
    titles = tmp_path / "titles.tsv"
    _titles(titles)
    targets = tmp_path / "targets"
    neighbors = tmp_path / "neighbors"
    _panel(targets, "target.fna", "NZ_CM000001.1")
    _panel(neighbors, "neighbor.fasta", "NZ_CP000003.1")

    write_keep_list(
        titles,
        tmp_path / "keep.txt",
        tmp_path / "exclude.txt",
        tmp_path / "taxon.tsv",
        [targets],
        [neighbors],
        "Clavibacter",
    )

    assert (tmp_path / "keep.txt").read_text(encoding="utf-8").strip() == "NZ_CP000004.1"
    excluded = (tmp_path / "exclude.txt").read_text(encoding="utf-8")
    assert "NZ_CM000001.1" in excluded
    assert "NZ_CP000003.1" in excluded
    taxon = (tmp_path / "taxon.tsv").read_text(encoding="utf-8")
    assert "NZ_CM000001.1" in taxon
    assert "NZ_CM000002.1" in taxon
    assert "Rathayibacter" not in taxon
    assert "Pseudomonas" not in taxon


def test_stamp_matches_until_the_target_changes(tmp_path):
    output = tmp_path / "plant_pathogen_excl_panel"
    source = tmp_path / "plant_pathogen_full"
    targets = tmp_path / "targets"
    _panel(targets, "one.fna", "GCF_000000001.1")
    stamp = current_stamp(source, output, "Clavibacter", [targets], [])
    assert stamp_matches(output, stamp) is False
    write_stamp(output, stamp)
    assert stamp_matches(output, stamp) is True
    changed = current_stamp(source, output, "Agromyces", [targets], [])
    assert stamp_matches(output, changed) is False
    saved = json.loads((tmp_path / "excl_panel" / "built_for.json").read_text(encoding="utf-8"))
    assert saved["accessions"] == ["GCF_000000001.1"]


def test_exclusion_pair_requires_the_alias_and_its_full_database(tmp_path):
    alias = tmp_path / "plant_pathogen_excl_panel"
    source = tmp_path / "plant_pathogen_full.nal"
    assert exclusion_pair(str(alias)) is None
    source.write_text("", encoding="utf-8")
    found_source, found_alias = exclusion_pair(str(alias))
    assert found_source == source.with_suffix("").resolve()
    assert found_alias == alias.resolve()
    other = tmp_path / "custom_db"
    (tmp_path / "custom_db.nal").write_text("", encoding="utf-8")
    assert exclusion_pair(str(other)) is None
