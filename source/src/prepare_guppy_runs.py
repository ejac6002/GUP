#!/usr/bin/env python3
"""Download small conserved panels and write one Guppy training config per organism."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "source" / "src"))

from genomic_uniquity_pipeline.ncbi import download_accessions  # noqa: E402

PANEL_ROOT = ROOT / "test_data" / "guppy_panels"
CONFIG_ROOT = ROOT / "source" / "config" / "runs"
TARGET_COUNT = 8
NEIGHBOR_COUNT = 8


def _datasets_env() -> dict[str, str]:
    env = os.environ.copy()
    prefix = Path(env.get("MAMBA_ROOT_PREFIX") or (Path.home() / "micromamba"))
    env["PATH"] = f"{prefix / 'envs' / 'genomic-uniquity-tools' / 'bin'}:{env.get('PATH', '')}"
    return env


def assembly_rows(taxon: str, extra: list[str], limit: int = 30) -> list[dict]:
    cmd = [
        "datasets", "summary", "genome", "taxon", taxon,
        "--limit", str(limit), "--as-json-lines", *extra,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=_datasets_env(), timeout=120)
    rows = []
    for line in proc.stdout.splitlines():
        if line.strip().startswith("{"):
            rows.append(json.loads(line))
    if proc.returncode and not rows:
        raise RuntimeError(f"NCBI datasets failed for {taxon}: {proc.stderr[-400:] or proc.stdout[-400:]}")
    return rows


def pick_assemblies(taxon: str, extra: list[str], count: int, max_contigs: int) -> tuple[str, list[str]]:
    chosen: list[str] = []
    seen: set[str] = set()
    organism = taxon
    for rec in assembly_rows(taxon, extra):
        acc = str(rec.get("accession") or "")
        key = acc.split("_", 1)[-1]
        stats = rec.get("assembly_stats") or {}
        contigs = int(stats.get("number_of_contigs") or 0)
        if not acc or key in seen or contigs <= 0 or contigs > max_contigs:
            continue
        # Prefer the RefSeq copy when both GCF and GCA are listed.
        if acc.startswith("GCA_") and any(item.endswith(key) and item.startswith("GCF_") for item in chosen):
            continue
        seen.add(key)
        organism = ((rec.get("organism") or {}).get("organism_name") or organism)
        chosen.append(acc)
        if len(chosen) >= count:
            break
    if len(chosen) < 2:
        raise RuntimeError(f"{taxon}: only {len(chosen)} usable assembly(s)")
    return organism, chosen


def _ncbi_json(url: str) -> dict:
    delay = 1.0
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=60) as handle:
                return json.load(handle)
        except urllib.error.HTTPError as exc:
            if exc.code != 429 or attempt == 5:
                raise
            time.sleep(delay)
            delay *= 2
    raise RuntimeError(f"NCBI request failed: {url}")


def pick_virus_genomes(organism: str, count: int) -> list[str]:
    term = f'"{organism}"[Organism] AND complete genome[Title]'
    query = urllib.parse.urlencode({"db": "nuccore", "retmode": "json", "retmax": 40, "term": term})
    ids = _ncbi_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + query)["esearchresult"]["idlist"]
    time.sleep(0.8)
    if not ids:
        return []
    query = urllib.parse.urlencode({"db": "nuccore", "retmode": "json", "id": ",".join(ids)})
    summary = _ncbi_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + query)["result"]
    rows = []
    for uid in ids:
        rec = summary[uid]
        title = str(rec.get("title") or "")
        acc = str(rec.get("accessionversion") or "")
        length = int(rec.get("slen") or 0)
        upper = title.upper()
        if not acc or length < 3000:
            continue
        if any(flag in upper for flag in ("MAG:", "UNVERIFIED", "PARTIAL", "SEGMENT")):
            continue
        rows.append((acc, length, title))
    if not rows:
        return []
    lengths = sorted(length for _, length, _ in rows)
    median = lengths[len(lengths) // 2]
    rows = [row for row in rows if abs(row[1] - median) <= 0.08 * median]
    rows.sort(key=lambda row: (0 if row[0].startswith("NC_") else 1, row[0]))
    chosen = []
    for acc, _length, _title in rows:
        if acc not in chosen:
            chosen.append(acc)
        if len(chosen) >= count:
            break
    return chosen


def download_panel(accessions: list[str], folder: Path, panel_name: str) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    download_accessions(accessions, folder, panel_name)
    fasta = list((folder / panel_name).glob("*.fna")) + list((folder / panel_name).glob("*.fasta")) + list((folder / panel_name).glob("*.fa"))
    if len(fasta) < 2:
        raise RuntimeError(f"{folder / panel_name}: downloaded {len(fasta)} FASTA file(s)")


def base_config() -> dict:
    return json.loads((ROOT / "source" / "config" / "default.json").read_text())


def species_label(ncbi_name: str, fallback: str) -> str:
    """Keep the genus and species. NCBI assembly names sometimes add a strain."""
    parts = ncbi_name.replace("str.", " ").split()
    if len(parts) >= 2:
        return f"{parts[0]} {parts[1]}"
    return fallback


def write_config(spec: dict, organism: str) -> Path:
    cfg = base_config()
    slug = spec["slug"]
    panel = f"test_data/guppy_panels/{slug}"
    virus = spec["kind"] == "virus"
    yeast = spec["kind"] == "fungus" and spec.get("identity", False)
    cfg["targets"] = [f"{panel}/targets"]
    cfg["neighbors"] = [f"{panel}/neighbors"]
    cfg["output_prefix"] = f"output/guppy_panels/{slug}"
    cfg["archive_label"] = slug
    cfg["diversity"] = "virus" if virus else "conserved"
    cfg["mappability"]["enabled"] = not virus
    cfg["mappability"]["index"] = f"output/genmap_index_{slug}"
    cfg["filters"]["gc_range"] = spec["gc_range"]
    cfg["filters"]["min_length"] = 80 if virus else 100
    cfg["filters"]["min_target_sensitivity"] = 0.8 if virus else 1.0
    cfg["filters"]["max_scored_target_contigs"] = 0
    cfg["scoring"]["gc"] = {
        "min": spec["gc_range"][0],
        "ideal": sum(spec["gc_range"]) / 2,
        "max": spec["gc_range"][1],
    }
    cfg["scoring"]["length"]["min"] = cfg["filters"]["min_length"]
    if virus:
        cfg["primer3"].update({
            "min_tm": 50, "opt_tm": 60, "max_tm": 65,
            "min_size": 18, "opt_size": 20, "max_size": 30,
            "probe_min_tm": 60, "probe_opt_tm": 68, "probe_max_tm": 75,
            "product_range": [60, 250],
            "min_site_conservation": 0.5,
            "template_flank": 50,
        })
        cfg["uniqueness"].update({"min_target_fraction": 0.5, "min_region_length": 80, "max_gap": 5})
    else:
        cfg["uniqueness"].update({"min_target_fraction": 0.75, "min_region_length": 100, "max_gap": 0})
        cfg["primer3"]["min_site_conservation"] = 0.85
    cfg["blast"]["enabled"] = False
    cfg["resources"]["max_candidates"] = 40
    cfg["identity_check"]["enabled"] = spec["kind"] == "bacterium" or yeast
    cfg["identity_check"]["target_species"] = (
        species_label(organism, spec["organism"]) if cfg["identity_check"]["enabled"] else spec["organism"]
    )
    cfg["training_log"] = {"enabled": True, "path": "source/data/training_data.tsv"}
    cfg["guppy"]["enabled"] = True
    cfg["guppy"]["model"] = "source/src/models/guppy.joblib"
    path = CONFIG_ROOT / f"{slug}.json"
    path.write_text(json.dumps(cfg, indent=2) + "\n")
    return path


BACTERIA = [
    {
        "slug": "chlamydia_trachomatis", "kind": "bacterium", "organism": "Chlamydia trachomatis",
        "gc_range": [30, 55], "max_contigs": 4,
        "neighbors": ["Chlamydia muridarum", "Chlamydia suis"],
        "why": "Small complete genomes, about 1.0 Mb, with modest strain differences.",
    },
    {
        "slug": "mycoplasmoides_pneumoniae", "kind": "bacterium", "organism": "Mycoplasma pneumoniae",
        "gc_range": [30, 50], "max_contigs": 4,
        "neighbors": ["Mycoplasma genitalium", "Mycoplasma gallisepticum"],
        "why": "Very small genome, about 0.8 Mb, and conserved clinical isolates.",
    },
    {
        "slug": "mycobacterium_leprae", "kind": "bacterium", "organism": "Mycobacterium leprae",
        "gc_range": [45, 70], "max_contigs": 4,
        "neighbors": ["Mycobacterium lepromatosis", "Mycobacterium haemophilum"],
        "why": "Clonal pathogen with a reduced genome and few complete assemblies.",
    },
    {
        "slug": "coxiella_burnetii", "kind": "bacterium", "organism": "Coxiella burnetii",
        "gc_range": [35, 55], "max_contigs": 4,
        "neighbors": ["Coxiella-like endosymbiont", "Legionella pneumophila"],
        "why": "Compact genome, about 2 Mb, and limited genomic diversity.",
    },
    {
        "slug": "rickettsia_prowazekii", "kind": "bacterium", "organism": "Rickettsia prowazekii",
        "gc_range": [20, 40], "max_contigs": 4,
        "neighbors": ["Rickettsia typhi", "Rickettsia rickettsii"],
        "why": "Small obligate genome, about 1.1 Mb, and highly conserved isolates.",
    },
]

FUNGI = [
    {
        "slug": "candidozyma_auris", "kind": "fungus", "organism": "Candida auris", "identity": True,
        "gc_range": [35, 55], "max_contigs": 16,
        "neighbors": ["Candida haemulonii", "Candida duobushaemulonii"],
        "why": "Haploid yeast with compact chromosomes and limited within-clade diversity.",
    },
    {
        "slug": "komagataella_phaffii", "kind": "fungus", "organism": "Komagataella phaffii", "identity": True,
        "gc_range": [30, 55], "max_contigs": 20,
        "neighbors": ["Komagataella pastoris"],
        "why": "Industrial yeast, about 9 Mb, with closely matching laboratory assemblies.",
    },
    {
        "slug": "kluyveromyces_marxianus", "kind": "fungus", "organism": "Kluyveromyces marxianus", "identity": True,
        "gc_range": [30, 50], "max_contigs": 16,
        "neighbors": ["Kluyveromyces lactis"],
        "why": "Small yeast genome, about 11 Mb, with several complete assemblies.",
    },
    {
        "slug": "debaryomyces_hansenii", "kind": "fungus", "organism": "Debaryomyces hansenii", "identity": True,
        "gc_range": [25, 50], "max_contigs": 16,
        "neighbors": ["Debaryomyces fabryi"],
        "why": "Compact yeast genome and several complete assemblies.",
    },
    {
        "slug": "nakaseomyces_glabratus", "kind": "fungus", "organism": "Candida glabrata", "identity": True,
        "gc_range": [30, 50], "max_contigs": 20,
        "neighbors": ["Candida bracarensis", "Candida nivariensis"],
        "why": "Haploid yeast with a conserved genome and several complete assemblies.",
    },
]

VIRUSES = [
    {
        "slug": "tobacco_mosaic_virus", "kind": "virus", "organism": "Tobacco mosaic virus",
        "gc_range": [30, 55],
        "neighbors": ["Tomato mosaic virus", "Pepper mild mottle virus", "Odontoglossum ringspot virus"],
        "why": "Single ~6.4 kb RNA genome with many complete isolates of similar length.",
    },
    {
        "slug": "tomato_mosaic_virus", "kind": "virus", "organism": "Tomato mosaic virus",
        "gc_range": [30, 55],
        "neighbors": ["Tobacco mosaic virus", "Pepper mild mottle virus", "Odontoglossum ringspot virus"],
        "why": "Single ~6.4 kb RNA genome and a large set of complete isolates.",
    },
    {
        "slug": "cucumber_green_mottle_mosaic_virus", "kind": "virus",
        "organism": "Cucumber green mottle mosaic virus",
        "gc_range": [30, 55],
        "neighbors": ["Tobacco mosaic virus", "Tomato mosaic virus", "Pepper mild mottle virus"],
        "why": "Single ~6.4 kb RNA genome with abundant complete isolates.",
    },
    {
        "slug": "maize_chlorotic_mottle_virus", "kind": "virus", "organism": "Maize chlorotic mottle virus",
        "gc_range": [40, 65],
        "neighbors": ["Panicum mosaic virus", "Cocksfoot mild mosaic virus"],
        "why": "Single ~4.4 kb RNA genome and many complete isolates of similar length.",
    },
    {
        "slug": "cymbidium_mosaic_virus", "kind": "virus", "organism": "Cymbidium mosaic virus",
        "gc_range": [35, 60],
        "neighbors": ["Potato virus X", "Narcissus mosaic virus", "Foxtail mosaic virus"],
        "why": "Single ~6.2 kb RNA genome with complete isolates of similar length.",
    },
]


def prepare_cellular(spec: dict) -> dict:
    extra = ["--assembly-level", "complete,chromosome"]
    if spec["kind"] == "bacterium":
        extra = ["--assembly-source", "RefSeq", "--assembly-level", "complete"]
    organism, targets = pick_assemblies(spec["organism"], extra, TARGET_COUNT, spec["max_contigs"])
    neighbor_acc: list[str] = []
    neighbor_names = []
    per = max(2, NEIGHBOR_COUNT // max(1, len(spec["neighbors"])))
    for taxon in spec["neighbors"]:
        name, accs = pick_assemblies(taxon, ["--assembly-level", "complete,chromosome,scaffold,contig"], per, 800)
        neighbor_names.append(name)
        neighbor_acc.extend(accs)
    neighbor_acc = neighbor_acc[:NEIGHBOR_COUNT]
    folder = PANEL_ROOT / spec["slug"]
    print(f"{spec['slug']}: {len(targets)} targets, {len(neighbor_acc)} neighbors", flush=True)
    download_panel(targets, folder, "targets")
    download_panel(neighbor_acc, folder, "neighbors")
    config = write_config(spec, organism)
    return {
        **spec, "ncbi_name": organism, "neighbor_names": neighbor_names,
        "target_accessions": targets, "neighbor_accessions": neighbor_acc,
        "config": str(config.relative_to(ROOT)),
    }


def prepare_virus(spec: dict) -> dict:
    targets = pick_virus_genomes(spec["organism"], TARGET_COUNT)
    if len(targets) < 4:
        raise RuntimeError(f"{spec['organism']}: only {len(targets)} complete genome(s)")
    neighbors: list[str] = []
    per = max(2, NEIGHBOR_COUNT // max(1, len(spec["neighbors"])))
    for taxon in spec["neighbors"]:
        neighbors.extend(pick_virus_genomes(taxon, per))
        time.sleep(0.8)
    neighbors = neighbors[:NEIGHBOR_COUNT]
    if len(neighbors) < 2:
        raise RuntimeError(f"{spec['slug']}: only {len(neighbors)} neighbor genome(s)")
    folder = PANEL_ROOT / spec["slug"]
    print(f"{spec['slug']}: {len(targets)} targets, {len(neighbors)} neighbors", flush=True)
    download_panel(targets, folder, "targets")
    download_panel(neighbors, folder, "neighbors")
    config = write_config(spec, spec["organism"])
    return {
        **spec, "ncbi_name": spec["organism"],
        "target_accessions": targets, "neighbor_accessions": neighbors,
        "config": str(config.relative_to(ROOT)),
    }


def main() -> None:
    PANEL_ROOT.mkdir(parents=True, exist_ok=True)
    CONFIG_ROOT.mkdir(parents=True, exist_ok=True)
    prepared = []
    for spec in [*BACTERIA, *FUNGI, *VIRUSES]:
        print(f"preparing {spec['slug']}", flush=True)
        prepared.append(prepare_virus(spec) if spec["kind"] == "virus" else prepare_cellular(spec))
    manifest = {
        "training_log": "source/data/training_data.tsv",
        "runs": prepared,
    }
    (CONFIG_ROOT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {len(prepared)} configs under {CONFIG_ROOT}", flush=True)


if __name__ == "__main__":
    main()
