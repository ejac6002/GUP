#!/usr/bin/env python3
"""Download genus-specific panels and write one Guppy training config per genus."""
from __future__ import annotations

import json
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "source" / "src"))

from genomic_uniquity_pipeline.ncbi import download_accessions  # noqa: E402

PANEL_ROOT = ROOT / "test_data" / "guppy_panels"
CONFIG_ROOT = ROOT / "source" / "config" / "runs"


def base_config() -> dict:
    return json.loads((ROOT / "source" / "config" / "default.json").read_text())


def fasta_gc(path: Path) -> float:
    gc = 0
    total = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            seq = line.strip().upper()
            gc += seq.count("G") + seq.count("C")
            total += seq.count("A") + seq.count("C") + seq.count("G") + seq.count("T")
    return 100.0 * gc / total if total else 0.0


def panel_files(folder: Path) -> list[Path]:
    return sorted(
        path for path in folder.iterdir()
        if path.suffix.lower() in {".fna", ".fasta", ".fa"}
    )


def download_panel(accessions: list[str], folder: Path, panel_name: str) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    download_accessions(accessions, folder, panel_name)
    fasta = panel_files(folder / panel_name)
    if len(fasta) < 2:
        raise RuntimeError(f"{folder / panel_name}: downloaded {len(fasta)} FASTA file(s)")


def median_gc(folder: Path) -> float:
    values = [fasta_gc(path) for path in panel_files(folder)]
    return round(statistics.median(values), 1)


def write_config(spec: dict, gc_ideal: float) -> Path:
    cfg = base_config()
    slug = spec["slug"]
    panel = f"test_data/guppy_panels/{slug}"
    virus = spec["kind"] == "virus"
    primers = spec["primers"]
    cfg["targets"] = [f"{panel}/targets"]
    cfg["neighbors"] = [f"{panel}/neighbors"]
    cfg["output_prefix"] = f"output/guppy_panels/{slug}"
    cfg["archive_label"] = slug
    cfg["marker_type"] = "genus_specific"
    cfg["assay"] = "qpcr"
    cfg["diversity"] = "virus" if virus else "conserved"
    cfg["mappability"]["enabled"] = not virus
    cfg["mappability"]["index"] = f"output/genmap_index_{slug}"
    cfg["filters"]["gc_range"] = spec["gc_range"]
    cfg["filters"]["min_length"] = 80 if virus else 100
    cfg["filters"]["min_target_sensitivity"] = 0.25
    cfg["filters"]["max_scored_target_contigs"] = 0
    cfg["filters"]["max_blast_hits"] = 0
    cfg["primer3"].update(primers)
    cfg["primer3"]["min_site_conservation"] = 0.25
    cfg["scoring"]["gc"] = {
        "min": spec["gc_range"][0],
        "ideal": gc_ideal,
        "max": spec["gc_range"][1],
    }
    cfg["scoring"]["length"]["min"] = cfg["filters"]["min_length"]
    cfg["uniqueness"].update({
        "min_target_fraction": 0.25,
        "min_region_length": 80 if virus else 100,
        "max_gap": spec["max_gap"],
    })
    cfg["blast"]["enabled"] = False
    cfg["resources"]["max_candidates"] = 1500
    cfg["resources"]["timeout_seconds"] = 1800
    cfg["identity_check"]["enabled"] = spec["identity"]
    cfg["identity_check"]["target_species"] = spec["genus"]
    cfg["training_log"] = {"enabled": True, "path": "source/data/training_data.tsv"}
    cfg["training_pool"] = {
        "enabled": False,
        "repo": "ejac6002/GUP-training",
        "branch": "main",
        "contribute": False,
    }
    cfg["guppy"]["enabled"] = True
    cfg["guppy"]["model"] = "source/src/models/guppy.joblib"
    cfg["open_results_in_browser"] = False
    path = CONFIG_ROOT / f"{slug}.json"
    path.write_text(json.dumps(cfg, indent=2) + "\n")
    return path


HIGH_GC = {
    "min_tm": 60, "opt_tm": 62, "max_tm": 65,
    "probe_min_tm": 62, "probe_opt_tm": 67, "probe_max_tm": 72,
    "product_range": [100, 200], "num_return": 4, "template_flank": 150,
    "min_site_conservation": 0.25,
    "min_size": 18, "opt_size": 20, "max_size": 27,
    "probe_min_size": 18, "probe_opt_size": 24, "probe_max_size": 32,
}
MID_GC = {
    "min_tm": 58, "opt_tm": 61, "max_tm": 65,
    "probe_min_tm": 60, "probe_opt_tm": 66, "probe_max_tm": 72,
    "product_range": [100, 200], "num_return": 4, "template_flank": 150,
    "min_site_conservation": 0.25,
    "min_size": 18, "opt_size": 20, "max_size": 28,
    "probe_min_size": 18, "probe_opt_size": 24, "probe_max_size": 35,
}
AT_RICH = {
    "min_tm": 50, "opt_tm": 56, "max_tm": 62,
    "probe_min_tm": 55, "probe_opt_tm": 62, "probe_max_tm": 68,
    "product_range": [100, 200], "num_return": 4, "template_flank": 150,
    "min_site_conservation": 0.25,
    "min_size": 18, "opt_size": 22, "max_size": 30,
    "probe_min_size": 18, "probe_opt_size": 24, "probe_max_size": 35,
}
VIRUS = {
    "min_tm": 50, "opt_tm": 60, "max_tm": 65,
    "probe_min_tm": 60, "probe_opt_tm": 68, "probe_max_tm": 75,
    "product_range": [60, 250], "num_return": 4, "template_flank": 50,
    "min_site_conservation": 0.25,
    "min_size": 18, "opt_size": 20, "max_size": 30,
    "probe_min_size": 18, "probe_opt_size": 24, "probe_max_size": 30,
}

RUNS = [
    {
        "slug": "genus_brucella",
        "kind": "bacterium",
        "genus": "Brucella",
        "identity": True,
        "gc_range": [45, 70],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 0,
        "primers": HIGH_GC,
        "why": "Low-diversity Brucella species with complete two-chromosome genomes.",
        "targets": [
            "GCF_000740135.1", "GCF_000740155.1",
            "GCF_001307475.2", "GCF_001431745.1",
            "GCF_000740235.1", "GCF_000740435.1",
            "GCF_000691585.1", "GCF_000016845.1",
        ],
        "neighbors": [
            "GCF_019930925.1", "GCF_000612765.1",
            "GCF_009936175.1", "GCF_900475345.1",
            "GCF_013318015.2", "GCF_000192635.1",
        ],
        "species": ["Brucella abortus", "Brucella melitensis", "Brucella suis", "Brucella canis", "Brucella ovis"],
        "neighbor_taxa": ["Bartonella henselae", "Bartonella quintana", "Agrobacterium tumefaciens"],
    },
    {
        "slug": "genus_borreliella",
        "kind": "bacterium",
        "genus": "Borreliella",
        "identity": True,
        "gc_range": [20, 40],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 1,
        "primers": AT_RICH,
        "why": "Lyme Borreliella species with small AT-rich genomes and matching NCBI genus names.",
        "targets": [
            "GCF_002151505.1", "GCF_002151485.1",
            "GCF_040790685.1", "GCF_000962775.1",
            "GCF_014525805.2", "GCF_018831585.1",
            "GCF_001922545.1", "GCF_003814405.1",
        ],
        "neighbors": [
            "GCF_020422925.2", "GCF_000956315.1",
            "GCF_019668505.1", "GCF_000807295.1",
        ],
        "species": ["Borreliella burgdorferi", "Borreliella afzelii", "Borreliella bavariensis", "Borreliella garinii"],
        "neighbor_taxa": ["Borrelia hermsii", "Borrelia miyamotoi"],
    },
    {
        "slug": "genus_chlamydia",
        "kind": "bacterium",
        "genus": "Chlamydia",
        "identity": True,
        "gc_range": [30, 55],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 1,
        "primers": MID_GC,
        "why": "Several complete Chlamydia species; neighbors are other Chlamydiales genera.",
        "targets": [
            "GCF_000590575.1", "GCF_000590615.1",
            "GCF_001007025.1", "GCF_001007045.1",
            "GCF_000952935.1", "GCF_040235295.1",
            "GCF_000767405.1", "GCF_900149385.2",
        ],
        "neighbors": [
            "GCF_000237205.1", "GCF_000092785.1",
            "GCF_000253035.1", "GCF_000011565.2",
        ],
        "species": ["Chlamydia trachomatis", "Chlamydia pneumoniae", "Chlamydia abortus", "Chlamydia muridarum", "Chlamydia suis"],
        "neighbor_taxa": ["Simkania negevensis", "Waddlia chondrophila", "Parachlamydia acanthamoebae", "Protochlamydia amoebophila"],
    },
    {
        "slug": "genus_saccharomyces",
        "kind": "fungus",
        "genus": "Saccharomyces",
        "identity": True,
        "gc_range": [30, 50],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 1,
        "primers": MID_GC,
        "why": "Budding-yeast Saccharomyces species with chromosome-level assemblies.",
        "targets": [
            "GCF_000146045.2", "GCA_001051215.1",
            "GCF_002079055.1", "GCA_002079085.1",
            "GCA_003327605.1", "GCA_015353015.1",
            "GCF_947241705.1", "GCA_029884725.1",
        ],
        "neighbors": [
            "GCF_000002515.2", "GCF_001417885.1",
            "GCF_000002545.3", "GCF_010111755.1",
        ],
        "species": ["Saccharomyces cerevisiae", "Saccharomyces paradoxus", "Saccharomyces eubayanus", "Saccharomyces mikatae"],
        "neighbor_taxa": ["Kluyveromyces lactis", "Kluyveromyces marxianus", "Nakaseomyces glabratus"],
    },
    {
        "slug": "genus_kluyveromyces",
        "kind": "fungus",
        "genus": "Kluyveromyces",
        "identity": True,
        "gc_range": [30, 50],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 1,
        "primers": MID_GC,
        "why": "Kluyveromyces lactis, marxianus, and dobzhanskii, compared with other Saccharomycetes.",
        "targets": [
            "GCF_000002515.2", "GCA_002151565.1",
            "GCF_001417885.1", "GCA_001854445.2",
            "GCA_003705805.3", "GCA_000820885.1",
        ],
        "neighbors": [
            "GCF_000146045.2", "GCF_002079055.1",
            "GCF_000002545.3", "GCF_000027005.1",
        ],
        "species": ["Kluyveromyces lactis", "Kluyveromyces marxianus", "Kluyveromyces dobzhanskii"],
        "neighbor_taxa": ["Saccharomyces cerevisiae", "Saccharomyces paradoxus", "Nakaseomyces glabratus", "Komagataella phaffii"],
    },
    {
        "slug": "genus_komagataella",
        "kind": "fungus",
        "genus": "Komagataella",
        "identity": True,
        "gc_range": [30, 55],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 1,
        "primers": MID_GC,
        "why": "Komagataella phaffii, pastoris, and kurtzmanii, excluding assemblies NCBI previously rejected.",
        "targets": [
            "GCF_000027005.1", "GCA_000223565.1",
            "GCA_001708105.1", "GCA_040938455.1",
            "GCA_051623135.1", "GCA_051623085.1",
        ],
        "neighbors": [
            "GCF_000146045.2", "GCF_002079055.1",
            "GCF_000002515.2", "GCF_000002545.3",
        ],
        "species": ["Komagataella phaffii", "Komagataella pastoris", "Komagataella kurtzmanii"],
        "neighbor_taxa": ["Saccharomyces cerevisiae", "Saccharomyces paradoxus", "Kluyveromyces lactis", "Nakaseomyces glabratus"],
    },
    {
        "slug": "genus_tobamovirus",
        "kind": "virus",
        "genus": "Tobamovirus",
        "identity": False,
        "gc_range": [30, 55],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 5,
        "primers": VIRUS,
        "why": "Tobamovirus species with complete ~6.4 kb genomes; neighbors are Potexvirus genomes.",
        "targets": [
            "NC_001367.1", "HE818416.1",
            "NC_002692.1", "KX711903.1",
            "OQ198394.1", "LC848650.1",
            "NC_003630.1", "AB716963.1",
        ],
        "neighbors": [
            "NC_011620.1", "NC_001812.1",
            "NC_001483.1", "NC_001441.1",
        ],
        "species": ["Tobacco mosaic virus", "Tomato mosaic virus", "Cucumber green mottle mosaic virus", "Pepper mild mottle virus"],
        "neighbor_taxa": ["Potato virus X", "Cymbidium mosaic virus", "Foxtail mosaic virus", "Narcissus mosaic virus"],
    },
    {
        "slug": "genus_potexvirus",
        "kind": "virus",
        "genus": "Potexvirus",
        "identity": False,
        "gc_range": [35, 60],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 5,
        "primers": VIRUS,
        "why": "Potexvirus species with complete monopartite genomes; neighbors are Tobamovirus genomes.",
        "targets": [
            "NC_011620.1", "MW582803.1",
            "NC_001812.1", "AB197937.1",
            "NC_001483.1", "AY121833.1",
            "NC_001748.1", "NC_001441.1",
        ],
        "neighbors": [
            "NC_001367.1", "NC_002692.1",
            "OQ198394.1", "NC_003630.1",
        ],
        "species": ["Potato virus X", "Cymbidium mosaic virus", "Foxtail mosaic virus", "Papaya mosaic virus", "Narcissus mosaic virus"],
        "neighbor_taxa": ["Tobacco mosaic virus", "Tomato mosaic virus", "Cucumber green mottle mosaic virus", "Pepper mild mottle virus"],
    },
    {
        "slug": "genus_tombusvirus",
        "kind": "virus",
        "genus": "Tombusvirus",
        "identity": False,
        "gc_range": [35, 60],
        "min_target_sensitivity": 0.25,
        "min_target_fraction": 0.25,
        "max_gap": 5,
        "primers": VIRUS,
        "why": "Tombusvirus species with complete genomes near 4.8 kb; neighbors are other plant viruses.",
        "targets": [
            "NC_001554.1", "AJ249740.1",
            "KP888563.1", "LC564977.1",
            "NC_020073.2", "MG250195.1",
            "NC_030452.1", "OR082760.1",
        ],
        "neighbors": [
            "NC_004060.2", "NC_002618.2",
            "MK787304.1", "NC_002598.1",
        ],
        "species": ["Tomato bushy stunt virus", "Carnation Italian ringspot virus", "Moroccan pepper virus", "Pelargonium leaf curl virus"],
        "neighbor_taxa": ["Southern bean mosaic virus", "Cocksfoot mottle virus", "Maize chlorotic mottle virus", "Panicum mosaic virus"],
    },
]


def main() -> None:
    PANEL_ROOT.mkdir(parents=True, exist_ok=True)
    CONFIG_ROOT.mkdir(parents=True, exist_ok=True)
    prepared = []
    for spec in RUNS:
        folder = PANEL_ROOT / spec["slug"]
        print(f"{spec['slug']}: {len(spec['targets'])} targets, {len(spec['neighbors'])} neighbors", flush=True)
        download_panel(spec["targets"], folder, "targets")
        download_panel(spec["neighbors"], folder, "neighbors")
        gc_ideal = median_gc(folder / "targets")
        config = write_config(spec, gc_ideal)
        prepared.append({
            "slug": spec["slug"],
            "kind": spec["kind"],
            "genus": spec["genus"],
            "marker_type": "genus_specific",
            "gc_ideal": gc_ideal,
            "species": spec["species"],
            "neighbor_taxa": spec["neighbor_taxa"],
            "why": spec["why"],
            "target_accessions": spec["targets"],
            "neighbor_accessions": spec["neighbors"],
            "config": str(config.relative_to(ROOT)),
        })
        print(f"  GC median {gc_ideal}", flush=True)
    manifest = {
        "training_log": "source/data/training_data.tsv",
        "runs": prepared,
    }
    (CONFIG_ROOT / "genus_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {len(prepared)} genus configs under {CONFIG_ROOT}", flush=True)


if __name__ == "__main__":
    main()
