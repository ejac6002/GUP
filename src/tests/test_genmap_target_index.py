# test_genmap_target_index.py - second GenMap index over the largest targets
from pathlib import Path

from genomic_uniquity_pipeline.adapters import GenMapInterval, combine_genmap_min
from genomic_uniquity_pipeline.pipeline import pick_target_genmap_panel


def test_combine_takes_per_base_minimum_with_scaled_target_track():
    primary = [
        GenMapInterval("c1", 0, 10, 1.0),
        GenMapInterval("c1", 10, 20, 0.5),   # near-copy in a neighbor
    ]
    # 4-genome target index: single copy = 1/4, a repeat in some strains = 1/6.
    secondary = [
        GenMapInterval("c1", 0, 5, 0.25),
        GenMapInterval("c1", 5, 15, 1 / 6),
        GenMapInterval("c1", 15, 20, 0.25),
    ]

    combined = combine_genmap_min(primary, secondary, secondary_scale=4)

    assert [(iv.start, iv.end, round(iv.mappability, 4)) for iv in combined] == [
        (0, 5, 1.0),
        (5, 10, 0.6667),
        (10, 20, 0.5),
    ]


def test_combine_keeps_contigs_covered_by_one_track():
    primary = [GenMapInterval("c1", 0, 10, 1.0)]
    secondary = [GenMapInterval("c2", 0, 10, 0.1)]
    combined = combine_genmap_min(primary, secondary, secondary_scale=5)
    assert [(iv.contig, iv.mappability) for iv in combined] == [("c1", 1.0), ("c2", 0.5)]


def test_pick_target_panel_is_reference_plus_largest(tmp_path: Path):
    sizes = {"ref.fna": 10, "a.fna": 50, "b.fna": 40, "c.fna": 30, "d.fna": 5}
    paths = {}
    for name, size in sizes.items():
        paths[name] = tmp_path / name
        paths[name].write_text("A" * size, encoding="utf-8")

    panel = pick_target_genmap_panel(list(paths.values()), paths["ref.fna"], 3)

    assert [path.name for path in panel] == ["ref.fna", "a.fna", "b.fna"]
