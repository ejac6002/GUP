# test_hit_species.py - species of SeqKit neighbor hits and BLAST hits
from types import SimpleNamespace

import pytest

import genomic_uniquity_pipeline.legacy_pipeline as legacy
from genomic_uniquity_pipeline.adapters import (
    BlastHit,
    blast_off_target_species,
    format_species_counts,
    parse_blast_tabular,
    species_from_title,
)
from genomic_uniquity_pipeline.pipeline import label_seqkit_hits, pair_blast_off_targets


@pytest.mark.parametrize("title, species", [
    ("NC_002488.3 Xylella fastidiosa 9a5c, complete sequence", "Xylella fastidiosa"),
    ("Xanthomonas vasicola pv. vasculorum NCPPB 895 scf_9771", "Xanthomonas vasicola"),
    ("NZ_UTYJ01000028.1 Pseudomonas viridiflava isolate p24.D7, wgs", "Pseudomonas viridiflava"),
    ("NZ_X01.1 Leifsonia sp. ABC12 contig_1", "Leifsonia sp."),
    ("NZ_X01.1 UNVERIFIED: Curtobacterium flaccumfaciens strain 1", "Curtobacterium flaccumfaciens"),
    ("CP0001.1 Candidatus Liberibacter asiaticus strain psy62", "Candidatus Liberibacter asiaticus"),
    ("NZ_X01.1 [Clavibacter] michiganensis strain 2", "Clavibacter michiganensis"),
    ("NZ_X01.1 Rathayibacter", "Rathayibacter sp."),
    ("NC_001886.1 Wheat streak mosaic virus, complete genome", "Wheat streak mosaic virus"),
    ("AB948222.1 Wheat yellow mosaic virus Nagano-B genomic RNA, segment: 1", "Wheat yellow mosaic virus"),
    ("AF035818.1 Ryegrass mosaic virus strain RGMV-AV, complete genome", "Ryegrass mosaic virus"),
    ("NZ_X01.1 16S ribosomal RNA", None),
    ("", None),
])
def test_species_from_title(title, species):
    assert species_from_title(title) == species


def test_format_species_counts_lists_top_three_then_remainder():
    counts = {"A b": 1, "C d": 5, "E f": 3, "G h": 3, "I j": 2}
    assert format_species_counts(counts) == "C d (5); E f (3); G h (3); +2 more species"
    assert format_species_counts({"A b": 2, "C d": 1}) == "A b (2); C d (1)"
    assert format_species_counts({}) == ""


def test_blast_species_come_from_qualifying_hit_titles(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text(
        "P1|left\ts1\t100.0\t20\t0\t0\t1\t20\t1\t20\t1e-5\t40\tNZ_A.1 Leifsonia aquatica strain \"x\" chr\n"
        "P1|left\ts2\t100.0\t20\t0\t0\t1\t20\t1\t20\t1e-5\t40\tNZ_B.1 Leifsonia aquatica plasmid\n"
        "P1|right\ts3\t100.0\t20\t0\t0\t1\t20\t1\t20\t1e-5\t40\tRalstonia solanacearum GMI1000\n"
        "P1|right\ts4\t60.0\t20\t0\t0\t1\t20\t1\t20\t1e-5\t40\tXylella fastidiosa 9a5c\n",
        encoding="utf-8",
    )
    hits = parse_blast_tabular(path, {"P1|left": 20, "P1|right": 20})

    assert hits[0].subject_title == 'NZ_A.1 Leifsonia aquatica strain "x" chr'
    assert blast_off_target_species(hits, 80, 0.7, 0.001) == {
        "P1|left": {"Leifsonia aquatica": 2},
        "P1|right": {"Ralstonia solanacearum": 1},
    }


def test_probe_hits_only_count_where_a_primer_of_the_pair_also_hits():
    def hit(query, subject, title):
        return BlastHit(query, subject, 100.0, 25, 1.0, 1e-5, f"NZ_X.1 {title}")

    counts, species, probe_only = pair_blast_off_targets([
        hit("P1|probe", "s1", "Agrococcus terreus chr"),
        hit("P1|probe", "s2", "Agrococcus terreus chr"),
        hit("P2|left", "s3", "Leifsonia aquatica chr"),
        hit("P2|probe", "s3", "Leifsonia aquatica chr"),
        hit("P2|probe", "s4", "Microbacterium sp. chr"),
        hit("P3|left", "s1", "Agrococcus terreus chr"),
    ])
    assert counts == {"P2": 2, "P3": 1}
    assert species == {"P2": {"Leifsonia aquatica": 2}, "P3": {"Agrococcus terreus": 1}}
    assert probe_only == {"P1": {"Agrococcus terreus": 2}, "P2": {"Microbacterium sp.": 1}}


def test_evaluate_lists_species_of_neighbor_hits(tmp_path):
    targets = [tmp_path / "t0.fna", tmp_path / "GCF_000000001.1_miss_genomic.fna"]
    neighbors = [tmp_path / f"n{i}.fna" for i in range(4)]
    for path in targets:
        path.write_text(">c1 Clavibacter michiganensis strain T\nACGT\n", encoding="utf-8")
    headers = [
        "NZ_A.1 Leifsonia aquatica strain 1",
        "NZ_B.1 Leifsonia aquatica strain 2",
        "NZ_C.1 Curtobacterium flaccumfaciens strain 3",
        "NZ_D.1 Rathayibacter tritici strain 4",
    ]
    for path, header in zip(neighbors, headers):
        path.write_text(f">{header}\nACGT\n", encoding="utf-8")
    primer = legacy.PrimerSet(
        candidate_id="P1", template_id="t", left="ACGTACGTACGTACGTAC", right="TGCATGCATGCATGCATG",
        internal=None, left_tm=60.0, right_tm=60.0, internal_tm=None, left_gc=50.0,
        right_gc=50.0, product_size=120, penalty=0.1, template_sequence="A" * 200,
    )
    hits = {"t0.fna", "n0.fna", "n1.fna", "n2.fna"}
    tests = [
        legacy.AmpliconResult("P1", panel, path.name, level, path.name in hits,
                              (120,) if path.name in hits else (), path.name in hits, "out.tsv")
        for panel, paths, levels in (("target", targets, (0, 3)), ("neighbor", neighbors, (0, 4)))
        for path in paths
        for level in levels
    ]
    args = SimpleNamespace(target_mismatches=3, neighbor_mismatches=4, min_target_sensitivity=1.0)

    [row] = legacy.evaluate([primer], tests, targets, neighbors, args)
    assert row["off_target_count"] == 3
    assert row["seqkit_hit_species"] == (
        "missing: GCF_000000001.1 | neighbors: Leifsonia aquatica (2); Curtobacterium flaccumfaciens (1)"
    )
    assert row["region_missing_targets"] == "GCF_000000001.1"

    [row] = legacy.evaluate(
        [primer], tests, targets, neighbors, args,
        species_by_assembly={"n0.fna": "Leifsonia xyli"},
    )
    assert row["seqkit_hit_species"] == (
        "missing: GCF_000000001.1 | neighbors: unknown species (2); Leifsonia xyli (1)"
    )


def test_only_passing_rows_list_their_misses():
    rows = [
        {"pass": True, "seqkit_hit_species": "missing: GCF_1.1", "region_missing_targets": "GCF_1.1"},
        {"pass": False, "seqkit_hit_species": "missing: GCF_1.1 | neighbors: Leifsonia aquatica (2)", "region_missing_targets": "GCF_1.1"},
        {"pass": False, "seqkit_hit_species": "neighbors: Leifsonia aquatica (1)", "region_missing_targets": ""},
    ]
    label_seqkit_hits(rows, {"GCF_1.1": "Clavibacter michiganensis strain C8"})
    assert [row["region_missing_targets"] for row in rows] == [
        "GCF_1.1 (Clavibacter michiganensis strain C8)",
        "GCF_1.1 (Clavibacter michiganensis strain C8)",
        "",
    ]
    assert [row["seqkit_hit_species"] for row in rows] == [
        "missing: GCF_1.1 (Clavibacter michiganensis strain C8)",
        "neighbors: Leifsonia aquatica (2)",
        "neighbors: Leifsonia aquatica (1)",
    ]


def test_distinguishing_name_keeps_the_isolate_or_strain_only():
    assert legacy.distinguishing_name(
        ">AF454454.1 Wheat streak mosaic virus isolate Czech, complete genome"
    ) == "Czech"
    assert legacy.distinguishing_name(
        ">AF285169.1 Wheat streak mosaic virus type strain, complete genome"
    ) == "type strain"
    assert legacy.distinguishing_name(
        ">NZ_X.1 Clavibacter michiganensis strain C8 1, whole genome shotgun sequence"
    ) == "C8"
    assert legacy.distinguishing_name(
        ">MW990173.1 Wheat streak mosaic virus isolate SH02_19, complete genome"
    ) == "SH02_19"
    assert legacy.distinguishing_name(
        ">LN624217.1 Wheat streak mosaic virus polyprotein gene for polyprotein, complete genome, isolate Austria"
    ) == "Austria"


def test_passing_misses_include_the_strain_name():
    assert legacy.organism_strain(
        ">NZ_X.1 Clavibacter michiganensis strain C8 1, whole genome shotgun sequence"
    ) == "Clavibacter michiganensis strain C8"
    assert legacy.organism_strain(
        ">NZ_CP139605.1 Clavibacter michiganensis subsp. michiganensis strain A4691 chromosome, complete genome"
    ) == "Clavibacter michiganensis subsp. michiganensis strain A4691"
    assert legacy.organism_strain(
        ">NZ_CEEDAR010000001.1 Clavibacter sp. AC415 contig_1, whole genome shotgun sequence"
    ) == "Clavibacter sp. AC415"
    text = "missing: GCF_059995195.1; GCF_000000009.1 | neighbors: Leifsonia aquatica (1)"
    assert legacy.with_missing_strains(text, {
        "GCF_059995195.1": "Clavibacter michiganensis strain C8",
    }) == (
        "missing: GCF_059995195.1 (Clavibacter michiganensis strain C8); "
        "GCF_000000009.1 | neighbors: Leifsonia aquatica (1)"
    )
    assert legacy.assembly_accession("GCF_059725325.1_ASM5972532v1_genomic.fna") == "GCF_059725325.1"
    assert legacy.assembly_accession("GCA_047226385.1_MD416_ONT_genomic.fna.gz") == "GCA_047226385.1"
    assert legacy.format_seqkit_hits(["GCF_1.1", "GCF_2.1"], {}) == "missing: GCF_1.1; GCF_2.1"
    assert legacy.format_seqkit_hits([], {"Leifsonia aquatica": 1}) == "neighbors: Leifsonia aquatica (1)"
