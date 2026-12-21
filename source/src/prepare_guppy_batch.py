#!/usr/bin/env python3
"""Download panels and write one Guppy training config per organism for a larger batch.

Picks the first N candidates per kind that have enough NCBI assemblies, then
writes source/config/runs/<slug>.json and source/config/runs/batch_manifest.json.
Each finished run appends tested primer pairs to source/data/training_data.tsv.

Usage:
    .venv/bin/python source/src/prepare_guppy_batch.py [--bacteria 50] [--fungi 50] [--workers 4]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import statistics
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "source" / "src"))

from genomic_uniquity_pipeline.ncbi import download_accessions  # noqa: E402

PANEL_ROOT = ROOT / "test_data" / "guppy_panels"
CONFIG_ROOT = ROOT / "source" / "config" / "runs"
TARGET_COUNT = 8
NEIGHBOR_COUNT = 8
MIN_TARGETS = 5
MIN_NEIGHBORS = 3
MAX_FUNGAL_BASES = 80_000_000
MAX_BACTERIAL_BASES = 12_000_000

# (target taxon, [neighbor taxa], is budding yeast)
BACTERIA: list[tuple[str, list[str]]] = [
    ("Helicobacter pylori", ["Helicobacter cinaedi", "Helicobacter acinonychis", "Campylobacter jejuni"]),
    ("Campylobacter jejuni", ["Campylobacter coli", "Campylobacter fetus", "Campylobacter lari"]),
    ("Neisseria gonorrhoeae", ["Neisseria meningitidis", "Neisseria lactamica"]),
    ("Bordetella pertussis", ["Bordetella parapertussis", "Bordetella bronchiseptica"]),
    ("Francisella tularensis", ["Francisella philomiragia", "Francisella noatunensis"]),
    ("Yersinia pestis", ["Yersinia enterocolitica", "Yersinia ruckeri"]),
    ("Listeria monocytogenes", ["Listeria innocua", "Listeria ivanovii", "Listeria seeligeri"]),
    ("Staphylococcus aureus", ["Staphylococcus epidermidis", "Staphylococcus haemolyticus"]),
    ("Streptococcus pyogenes", ["Streptococcus dysgalactiae", "Streptococcus agalactiae"]),
    ("Streptococcus pneumoniae", ["Streptococcus oralis", "Streptococcus suis"]),
    ("Enterococcus faecalis", ["Enterococcus faecium", "Enterococcus hirae"]),
    ("Clostridioides difficile", ["Clostridium perfringens", "Clostridium botulinum"]),
    ("Bacillus anthracis", ["Bacillus subtilis", "Bacillus megaterium"]),
    ("Vibrio cholerae", ["Vibrio parahaemolyticus", "Vibrio vulnificus"]),
    ("Pseudomonas aeruginosa", ["Pseudomonas putida", "Pseudomonas fluorescens"]),
    ("Acinetobacter baumannii", ["Acinetobacter baylyi", "Acinetobacter pittii"]),
    ("Klebsiella pneumoniae", ["Klebsiella oxytoca", "Enterobacter cloacae"]),
    ("Salmonella enterica", ["Salmonella bongori", "Citrobacter freundii"]),
    ("Escherichia coli", ["Escherichia fergusonii", "Escherichia albertii"]),
    ("Legionella pneumophila", ["Legionella longbeachae", "Legionella micdadei"]),
    ("Haemophilus influenzae", ["Haemophilus parainfluenzae", "Haemophilus ducreyi"]),
    ("Treponema pallidum", ["Treponema denticola", "Treponema succinifaciens"]),
    ("Mycobacterium tuberculosis", ["Mycobacterium avium", "Mycobacterium abscessus"]),
    ("Corynebacterium diphtheriae", ["Corynebacterium ulcerans", "Corynebacterium glutamicum"]),
    ("Bartonella henselae", ["Bartonella quintana", "Bartonella bacilliformis"]),
    ("Anaplasma phagocytophilum", ["Anaplasma marginale", "Ehrlichia chaffeensis"]),
    ("Chlamydia pneumoniae", ["Chlamydia psittaci", "Chlamydia abortus"]),
    ("Leptospira interrogans", ["Leptospira borgpetersenii", "Leptospira biflexa"]),
    ("Lactiplantibacillus plantarum", ["Lacticaseibacillus casei", "Limosilactobacillus reuteri"]),
    ("Bifidobacterium longum", ["Bifidobacterium breve", "Bifidobacterium adolescentis"]),
    ("Xanthomonas oryzae", ["Xanthomonas campestris", "Xanthomonas citri"]),
    ("Xylella fastidiosa", ["Xylella taiwanensis", "Xanthomonas campestris"]),
    ("Pseudomonas syringae", ["Pseudomonas putida", "Pseudomonas fluorescens"]),
    ("Ralstonia solanacearum", ["Ralstonia pickettii", "Cupriavidus necator"]),
    ("Erwinia amylovora", ["Erwinia pyrifoliae", "Pantoea agglomerans"]),
    ("Pectobacterium carotovorum", ["Pectobacterium atrosepticum", "Dickeya dadantii"]),
    ("Dickeya solani", ["Dickeya dadantii", "Dickeya zeae"]),
    ("Pantoea ananatis", ["Pantoea agglomerans", "Pantoea stewartii"]),
    ("Streptomyces venezuelae", ["Streptomyces coelicolor", "Streptomyces griseus"]),
    ("Serratia marcescens", ["Serratia liquefaciens", "Serratia fonticola"]),
    ("Proteus mirabilis", ["Proteus vulgaris", "Morganella morganii"]),
    ("Burkholderia pseudomallei", ["Burkholderia mallei", "Burkholderia cenocepacia"]),
    ("Stenotrophomonas maltophilia", ["Stenotrophomonas rhizophila", "Xanthomonas campestris"]),
    ("Aeromonas hydrophila", ["Aeromonas salmonicida", "Aeromonas veronii"]),
    ("Moraxella catarrhalis", ["Moraxella bovis", "Moraxella osloensis"]),
    ("Bacteroides fragilis", ["Bacteroides thetaiotaomicron", "Bacteroides ovatus"]),
    ("Porphyromonas gingivalis", ["Porphyromonas asaccharolytica", "Prevotella intermedia"]),
    ("Fusobacterium nucleatum", ["Fusobacterium necrophorum", "Fusobacterium periodonticum"]),
    ("Cutibacterium acnes", ["Cutibacterium granulosum", "Corynebacterium striatum"]),
    # Reserves, used only when an earlier candidate has too few assemblies.
    ("Lactococcus lactis", ["Streptococcus thermophilus", "Lactococcus cremoris"]),
    ("Streptococcus mutans", ["Streptococcus sobrinus", "Streptococcus gordonii"]),
    ("Zymomonas mobilis", ["Sphingomonas paucimobilis", "Novosphingobium aromaticivorans"]),
    ("Akkermansia muciniphila", ["Akkermansia glycaniphila", "Verrucomicrobium spinosum"]),
    ("Mycoplasma hominis", ["Ureaplasma urealyticum", "Mycoplasmoides genitalium"]),
    ("Agrobacterium tumefaciens", ["Agrobacterium rhizogenes", "Sinorhizobium meliloti"]),
    ("Vibrio vulnificus", ["Vibrio cholerae", "Vibrio parahaemolyticus"]),
    ("Shewanella oneidensis", ["Shewanella baltica", "Shewanella putrefaciens"]),
    ("Brucella abortus", ["Ochrobactrum anthropi", "Bartonella henselae"]),
    ("Wolbachia pipientis", ["Anaplasma phagocytophilum", "Rickettsia felis"]),
]

FUNGI: list[tuple[str, list[str], bool]] = [
    ("Saccharomyces cerevisiae", ["Saccharomyces paradoxus", "Saccharomyces uvarum", "Saccharomyces eubayanus"], True),
    ("Candida albicans", ["Candida dubliniensis", "Candida tropicalis"], True),
    ("Candida parapsilosis", ["Candida orthopsilosis", "Candida metapsilosis"], True),
    ("Candida tropicalis", ["Candida albicans", "Candida dubliniensis"], True),
    ("Pichia kudriavzevii", ["Pichia membranifaciens", "Pichia kluyveri"], True),
    ("Ogataea polymorpha", ["Ogataea parapolymorpha", "Ogataea methanolica"], True),
    ("Lachancea thermotolerans", ["Lachancea kluyveri", "Lachancea waltii"], True),
    ("Kluyveromyces lactis", ["Kluyveromyces marxianus", "Kluyveromyces dobzhanskii"], True),
    ("Eremothecium gossypii", ["Eremothecium cymbalariae", "Eremothecium sinecaudum"], True),
    ("Schizosaccharomyces pombe", ["Schizosaccharomyces japonicus", "Schizosaccharomyces octosporus"], False),
    ("Zygosaccharomyces rouxii", ["Zygosaccharomyces bailii", "Zygosaccharomyces parabailii"], True),
    ("Torulaspora delbrueckii", ["Torulaspora globosa", "Zygotorulaspora mrakii"], True),
    ("Naumovozyma castellii", ["Naumovozyma dairenensis", "Kazachstania naganishii"], True),
    ("Hanseniaspora uvarum", ["Hanseniaspora opuntiae", "Hanseniaspora vineae"], True),
    ("Brettanomyces bruxellensis", ["Brettanomyces anomalus", "Brettanomyces custersianus"], True),
    ("Yarrowia lipolytica", ["Yarrowia divulgata", "Yarrowia hollandica"], True),
    ("Cryptococcus neoformans", ["Cryptococcus gattii", "Cryptococcus deneoformans"], False),
    ("Aspergillus fumigatus", ["Aspergillus nidulans", "Aspergillus niger"], False),
    ("Aspergillus flavus", ["Aspergillus parasiticus", "Aspergillus nomius"], False),
    ("Aspergillus niger", ["Aspergillus tubingensis", "Aspergillus luchuensis"], False),
    ("Aspergillus terreus", ["Aspergillus clavatus", "Aspergillus fumigatus"], False),
    ("Penicillium chrysogenum", ["Penicillium expansum", "Penicillium digitatum"], False),
    ("Penicillium digitatum", ["Penicillium expansum", "Penicillium italicum"], False),
    ("Fusarium graminearum", ["Fusarium verticillioides", "Fusarium culmorum"], False),
    ("Fusarium oxysporum", ["Fusarium fujikuroi", "Fusarium solani"], False),
    ("Fusarium verticillioides", ["Fusarium fujikuroi", "Fusarium proliferatum"], False),
    ("Pyricularia oryzae", ["Pyricularia grisea", "Magnaporthiopsis poae"], False),
    ("Botrytis cinerea", ["Sclerotinia sclerotiorum", "Botrytis fabae"], False),
    ("Sclerotinia sclerotiorum", ["Botrytis cinerea", "Sclerotinia borealis"], False),
    ("Ustilago maydis", ["Ustilago hordei", "Sporisorium reilianum"], False),
    ("Parastagonospora nodorum", ["Pyrenophora tritici-repentis", "Pyrenophora teres"], False),
    ("Pyrenophora teres", ["Pyrenophora tritici-repentis", "Parastagonospora nodorum"], False),
    ("Verticillium dahliae", ["Verticillium alfalfae", "Verticillium nonalfalfae"], False),
    ("Colletotrichum graminicola", ["Colletotrichum higginsianum", "Colletotrichum orbiculare"], False),
    ("Neurospora crassa", ["Neurospora tetrasperma", "Neurospora discreta"], False),
    ("Trichoderma reesei", ["Trichoderma atroviride", "Trichoderma virens"], False),
    ("Podospora anserina", ["Neurospora crassa", "Podospora comata"], False),
    ("Rhizopus delemar", ["Rhizopus microsporus", "Mucor circinelloides"], False),
    ("Mucor circinelloides", ["Rhizopus delemar", "Mucor lusitanicus"], False),
    ("Batrachochytrium dendrobatidis", ["Batrachochytrium salamandrivorans", "Spizellomyces punctatus"], False),
    ("Histoplasma capsulatum", ["Blastomyces dermatitidis", "Coccidioides immitis"], False),
    ("Coccidioides immitis", ["Coccidioides posadasii", "Histoplasma capsulatum"], False),
    ("Talaromyces marneffei", ["Talaromyces stipitatus", "Talaromyces islandicus"], False),
    ("Trichophyton rubrum", ["Trichophyton interdigitale", "Microsporum canis"], False),
    ("Malassezia globosa", ["Malassezia restricta", "Malassezia sympodialis"], False),
    ("Metarhizium anisopliae", ["Metarhizium robertsii", "Metarhizium acridum"], False),
    ("Beauveria bassiana", ["Cordyceps militaris", "Beauveria brongniartii"], False),
    ("Alternaria alternata", ["Alternaria brassicicola", "Alternaria arborescens"], False),
    ("Meyerozyma guilliermondii", ["Meyerozyma caribbica", "Scheffersomyces stipitis"], True),
    ("Rhodotorula toruloides", ["Rhodotorula graminis", "Rhodotorula mucilaginosa"], False),
    ("Agaricus bisporus", ["Agaricus subrufescens", "Coprinopsis cinerea"], False),
    ("Schizophyllum commune", ["Pleurotus ostreatus", "Coprinopsis cinerea"], False),
    # Reserves, used only when an earlier candidate has too few assemblies.
    ("Puccinia graminis", ["Puccinia striiformis", "Puccinia triticina"], False),
    ("Thermothelomyces thermophilus", ["Chaetomium globosum", "Thermothelomyces heterothallicus"], False),
    ("Aspergillus nidulans", ["Aspergillus fumigatus", "Aspergillus niger"], False),
    ("Aspergillus oryzae", ["Aspergillus flavus", "Aspergillus sojae"], False),
    ("Fusarium fujikuroi", ["Fusarium verticillioides", "Fusarium proliferatum"], False),
    ("Zymoseptoria brevis", ["Zymoseptoria passerinii", "Parastagonospora nodorum"], False),
    ("Nakaseomyces glabratus", ["Nakaseomyces bracarensis", "Nakaseomyces nivariensis"], True),
    ("Pneumocystis jirovecii", ["Pneumocystis murina", "Pneumocystis carinii"], False),
    ("Wickerhamomyces anomalus", ["Wickerhamomyces ciferrii", "Cyberlindnera jadinii"], True),
    ("Cordyceps militaris", ["Beauveria bassiana", "Metarhizium robertsii"], False),
    ("Laccaria bicolor", ["Laccaria amethystina", "Hebeloma cylindrosporum"], False),
    ("Debaryomyces fabryi", ["Debaryomyces hansenii", "Debaryomyces nepalensis"], True),
    ("Zymoseptoria tritici", ["Zymoseptoria ardabiliae", "Zymoseptoria pseudotritici"], False),
    ("Blumeria graminis", ["Blumeria hordei", "Erysiphe necator"], False),
    ("Puccinia triticina", ["Puccinia striiformis", "Puccinia graminis"], False),
    ("Coprinopsis cinerea", ["Coprinellus micaceus", "Agaricus bisporus"], False),
    ("Pleurotus ostreatus", ["Pleurotus eryngii", "Pleurotus pulmonarius"], False),
    ("Phanerochaete chrysosporium", ["Phanerochaete carnosa", "Gelatoporia subvermispora"], False),
    ("Ustilago hordei", ["Ustilago maydis", "Sporisorium reilianum"], False),
    ("Wallemia mellicola", ["Wallemia ichthyophaga", "Wallemia sebi"], False),
    ("Taphrina deformans", ["Taphrina wiesneri", "Protomyces lactucae-debilis"], False),
    ("Phycomyces blakesleeanus", ["Phycomyces nitens", "Blakeslea trispora"], False),
    ("Lichtheimia corymbifera", ["Lichtheimia ramosa", "Rhizopus microsporus"], False),
    ("Mortierella elongata", ["Mortierella alpina", "Linnemannia elongata"], False),
    ("Rhizophagus irregularis", ["Rhizophagus clarus", "Rhizophagus cerebriforme"], False),
    ("Kluyveromyces marxianus", ["Kluyveromyces lactis", "Kluyveromyces dobzhanskii"], True),
    ("Komagataella phaffii", ["Komagataella pastoris", "Komagataella kurtzmanii"], True),
    ("Debaryomyces hansenii", ["Debaryomyces fabryi", "Debaryomyces nepalensis"], True),
    ("Candida auris", ["Candida haemuli", "Candida duobushaemulonii"], True),
    ("Millerozyma farinosa", ["Debaryomyces hansenii", "Meyerozyma guilliermondii"], True),
    ("Scheffersomyces stipitis", ["Spathaspora passalidarum", "Meyerozyma guilliermondii"], True),
    ("Cyberlindnera jadinii", ["Cyberlindnera fabianii", "Wickerhamomyces anomalus"], True),
    ("Sugiyamaella lignohabitans", ["Sugiyamaella americana", "Candida tropicalis"], True),
    ("Clavispora lusitaniae", ["Candida auris", "Candida haemuli"], True),
    ("Lodderomyces elongisporus", ["Candida parapsilosis", "Candida orthopsilosis"], True),
    ("Hyphopichia burtonii", ["Wickerhamomyces anomalus", "Cyberlindnera jadinii"], True),
    ("Priceomyces haplophilus", ["Priceomyces carsonii", "Candida albicans"], True),
    ("Spathaspora passalidarum", ["Scheffersomyces stipitis", "Candida tropicalis"], True),
    ("Aspergillus clavatus", ["Aspergillus fumigatus", "Aspergillus fischeri"], False),
    ("Penicillium expansum", ["Penicillium digitatum", "Penicillium italicum"], False),
    ("Colletotrichum higginsianum", ["Colletotrichum graminicola", "Colletotrichum orbiculare"], False),
    ("Magnaporthe oryzae", ["Pyricularia grisea", "Magnaporthiopsis poae"], False),
    ("Fusarium solani", ["Fusarium oxysporum", "Fusarium vanettenii"], False),
    ("Trichoderma atroviride", ["Trichoderma reesei", "Trichoderma virens"], False),
    ("Neurospora tetrasperma", ["Neurospora crassa", "Neurospora discreta"], False),
    ("Rhizopus microsporus", ["Rhizopus delemar", "Mucor circinelloides"], False),
    ("Mucor lusitanicus", ["Mucor circinelloides", "Rhizopus microsporus"], False),
    ("Cryptococcus gattii", ["Cryptococcus neoformans", "Cryptococcus deneoformans"], False),
    ("Malassezia restricta", ["Malassezia globosa", "Malassezia sympodialis"], False),
    ("Trichophyton interdigitale", ["Trichophyton rubrum", "Trichophyton mentagrophytes"], False),
]

_lock = threading.Lock()
_download_lock = threading.Lock()


def download_panel(accessions: list[str], folder: Path, panel_name: str) -> None:
    """Download one panel. Serialized, with retries, because NCBI rate-limits parallel requests."""
    last: Exception | None = None
    for attempt in range(4):
        with _download_lock:
            try:
                download_accessions(accessions, folder, panel_name)
                time.sleep(1.0)
                return
            except Exception as exc:  # noqa: BLE001
                last = exc
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(str(last))


def _env() -> dict[str, str]:
    env = os.environ.copy()
    prefix = Path(env.get("MAMBA_ROOT_PREFIX") or (Path.home() / "micromamba"))
    env["PATH"] = f"{prefix / 'envs' / 'genomic-uniquity-tools' / 'bin'}:{env.get('PATH', '')}"
    return env


def assembly_rows(taxon: str, extra: list[str], limit: int = 80) -> list[dict]:
    cmd = [
        "datasets", "summary", "genome", "taxon", taxon,
        "--limit", str(limit), "--as-json-lines", *extra,
    ]
    for attempt in range(4):
        proc = subprocess.run(cmd, capture_output=True, text=True, env=_env(), timeout=180)
        rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip().startswith("{")]
        if rows:
            return rows
        time.sleep(2 * (attempt + 1))
    return []


def pick(taxon: str, extra: list[str], count: int, max_contigs: int, max_bases: int) -> list[dict]:
    """Return up to `count` distinct assemblies, preferring RefSeq over GenBank copies."""
    chosen: list[dict] = []
    seen: set[str] = set()
    for rec in assembly_rows(taxon, extra):
        acc = str(rec.get("accession") or "")
        key = acc.split("_", 1)[-1]
        stats = rec.get("assembly_stats") or {}
        contigs = int(stats.get("number_of_contigs") or 0)
        bases = int(stats.get("total_sequence_length") or 0)
        if not acc or key in seen or contigs <= 0 or contigs > max_contigs or bases <= 0 or bases > max_bases:
            continue
        if acc.startswith("GCA_") and any(
            item["accession"].endswith(key) and item["accession"].startswith("GCF_") for item in chosen
        ):
            continue
        seen.add(key)
        chosen.append({
            "accession": acc,
            "organism": (rec.get("organism") or {}).get("organism_name") or taxon,
            "gc": float(stats.get("gc_percent") or 0.0),
            "bases": bases,
            "contigs": contigs,
        })
        if len(chosen) >= count:
            break
    return chosen


def slugify(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")


def species_label(ncbi_name: str, fallback: str) -> str:
    parts = ncbi_name.replace("str.", " ").split()
    # Names like "Francisella cf. novicida" or "Genus sp." are not species labels.
    if len(parts) >= 2 and parts[1].rstrip(".").lower() not in {"cf", "sp", "aff", "subsp"}:
        return f"{parts[0]} {parts[1]}"
    return fallback


def write_config(spec: dict, targets: list[dict]) -> Path:
    cfg = json.loads((ROOT / "source" / "config" / "default.json").read_text())
    slug = spec["slug"]
    panel = f"test_data/guppy_panels/{slug}"
    identity = spec["kind"] == "bacterium" or spec["yeast"]
    gc = statistics.median(t["gc"] for t in targets) if targets else 45.0
    gc_range = [max(15, int(round(gc - 13))), min(85, int(round(gc + 13)))]
    spec["gc_range"] = gc_range
    cfg["targets"] = [f"{panel}/targets"]
    cfg["neighbors"] = [f"{panel}/neighbors"]
    cfg["output_prefix"] = f"output/guppy_panels/{slug}"
    # archive_slug() keeps only the first underscore-separated token, so collapse
    # the slug to keep species-specific training labels (helicobacterpylori).
    cfg["archive_label"] = slug.replace("_", "")[:24]
    cfg["diversity"] = "conserved"
    cfg["mappability"]["enabled"] = True
    cfg["mappability"]["index"] = f"output/genmap_index_{slug}"
    # One reference is enough for mappability; a second multi-genome index
    # roughly doubles GenMap time on large fungal panels.
    cfg["mappability"]["target_index_genomes"] = 1
    cfg["filters"]["gc_range"] = gc_range
    cfg["filters"]["min_length"] = 100
    cfg["filters"]["min_target_sensitivity"] = 1.0
    cfg["filters"]["max_scored_target_contigs"] = 0
    cfg["scoring"]["gc"] = {"min": gc_range[0], "ideal": sum(gc_range) / 2, "max": gc_range[1]}
    cfg["scoring"]["length"]["min"] = 100
    cfg["uniqueness"].update({"min_target_fraction": 0.75, "min_region_length": 100, "max_gap": 0})
    cfg["primer3"]["min_site_conservation"] = 0.85
    # AT-rich genomes cannot meet the default melting temperatures, so Primer3 designs nothing.
    # Lower the primer and probe Tm windows by up to 10 C as genome GC falls under 50%.
    shift = -min(10.0, max(0.0, (50.0 - gc) * 0.5))
    if shift:
        for key in ("min_tm", "opt_tm", "max_tm", "probe_min_tm", "probe_opt_tm", "probe_max_tm"):
            cfg["primer3"][key] = round(cfg["primer3"][key] + shift, 1)
    cfg["blast"]["enabled"] = False
    cfg["resources"]["max_candidates"] = 24
    cfg["identity_check"]["enabled"] = identity
    cfg["identity_check"]["target_species"] = species_label(targets[0]["organism"], spec["organism"]) if identity else spec["organism"]
    cfg["training_log"] = {"enabled": True, "path": "source/data/training_data.tsv"}
    # Keep batch runs local: nothing is uploaded to the shared pool.
    cfg["training_pool"] = {**cfg.get("training_pool", {}), "enabled": False, "contribute": False}
    cfg["guppy"]["enabled"] = True
    cfg["guppy"]["model"] = "source/src/models/guppy.joblib"
    path = CONFIG_ROOT / f"{slug}.json"
    path.write_text(json.dumps(cfg, indent=2) + "\n")
    return path


def panel_fastas(folder: Path, panel_name: str) -> list[Path]:
    panel = folder / panel_name
    if not panel.is_dir():
        return []
    return sorted(
        path for path in panel.iterdir()
        if path.suffix.lower() in {".fa", ".fna", ".fasta"} and path.is_file()
    )


def existing_panel(kind: str, organism: str, neighbor_taxa: list[str], yeast: bool) -> dict | None:
    """Reuse a finished download so a restarted prep can rebuild the manifest."""
    slug = slugify(organism)
    folder = PANEL_ROOT / slug
    config = CONFIG_ROOT / f"{slug}.json"
    targets = panel_fastas(folder, "targets")
    neighbors = panel_fastas(folder, "neighbors")
    if not config.exists() or len(targets) < MIN_TARGETS or len(neighbors) < MIN_NEIGHBORS:
        return None
    cfg = json.loads(config.read_text())
    wanted = slug.replace("_", "")[:24]
    if cfg.get("archive_label") != wanted:
        cfg["archive_label"] = wanted
        config.write_text(json.dumps(cfg, indent=2) + "\n")
    print(f"reuse {slug}: {len(targets)} targets, {len(neighbors)} neighbors", flush=True)
    return {
        "slug": slug,
        "kind": kind,
        "organism": organism,
        "yeast": yeast,
        "neighbors": neighbor_taxa,
        "ncbi_name": organism,
        "target_accessions": [path.name.split("_genomic")[0] for path in targets],
        "neighbor_accessions": [path.name.split("_genomic")[0] for path in neighbors],
        "neighbor_names": neighbor_taxa,
        "config": str(config.relative_to(ROOT)),
    }


def prepare(kind: str, organism: str, neighbor_taxa: list[str], yeast: bool) -> dict | None:
    slug = slugify(organism)
    if kind == "bacterium":
        t_extra = ["--assembly-source", "RefSeq", "--assembly-level", "complete", "--exclude-atypical"]
        n_extra = ["--assembly-source", "RefSeq", "--assembly-level", "complete,chromosome,scaffold,contig", "--exclude-atypical"]
        t_contigs, n_contigs, max_bases = 4, 300, MAX_BACTERIAL_BASES
    else:
        t_extra = ["--assembly-source", "RefSeq", "--assembly-level", "complete,chromosome,scaffold", "--exclude-atypical"]
        n_extra = ["--assembly-level", "complete,chromosome,scaffold,contig", "--exclude-atypical"]
        t_contigs, n_contigs, max_bases = (80 if yeast else 250), 800, MAX_FUNGAL_BASES

    targets = pick(organism, t_extra, TARGET_COUNT, t_contigs, max_bases)
    if kind == "fungus" and len(targets) < MIN_TARGETS:
        targets = pick(
            organism,
            ["--assembly-level", "complete,chromosome,scaffold,contig", "--exclude-atypical"],
            TARGET_COUNT, t_contigs, max_bases,
        )
    if len(targets) < MIN_TARGETS:
        print(f"skip {organism}: {len(targets)} target assemblies", flush=True)
        return None
    taken = {t["accession"].split("_", 1)[-1] for t in targets}
    per = max(2, -(-NEIGHBOR_COUNT // len(neighbor_taxa)))
    neighbors: list[dict] = []
    for taxon in neighbor_taxa:
        for rec in pick(taxon, n_extra, per + 2, n_contigs, max_bases):
            key = rec["accession"].split("_", 1)[-1]
            if key not in taken and sum(1 for n in neighbors if n["organism"] == rec["organism"]) < per:
                taken.add(key)
                neighbors.append(rec)
    neighbors = neighbors[:NEIGHBOR_COUNT]
    if len(neighbors) < MIN_NEIGHBORS:
        print(f"skip {organism}: {len(neighbors)} neighbor assemblies", flush=True)
        return None

    spec = {"slug": slug, "kind": kind, "organism": organism, "yeast": yeast, "neighbors": neighbor_taxa}
    folder = PANEL_ROOT / slug
    folder.mkdir(parents=True, exist_ok=True)
    try:
        download_panel([t["accession"] for t in targets], folder, "targets")
        download_panel([n["accession"] for n in neighbors], folder, "neighbors")
    except Exception as exc:  # noqa: BLE001 - report and move to the next organism
        print(f"skip {organism}: download failed ({exc})", flush=True)
        return None
    config = write_config(spec, targets)
    print(f"prepared {slug}: {len(targets)} targets, {len(neighbors)} neighbors", flush=True)
    return {
        **spec,
        "ncbi_name": targets[0]["organism"],
        "target_accessions": [t["accession"] for t in targets],
        "neighbor_accessions": [n["accession"] for n in neighbors],
        "neighbor_names": sorted({n["organism"] for n in neighbors}),
        "config": str(config.relative_to(ROOT)),
    }


def collect(kind: str, candidates: list[tuple], need: int, workers: int) -> list[dict]:
    done: list[tuple[int, dict]] = []
    started = 0

    def work(item: tuple[int, tuple]) -> None:
        nonlocal started
        index, cand = item
        with _lock:
            if len(done) >= need:
                return
            started += 1
        organism, neighbor_taxa, *rest = cand
        yeast = bool(rest[0]) if rest else False
        result = existing_panel(kind, organism, neighbor_taxa, yeast)
        if result is None:
            result = prepare(kind, organism, neighbor_taxa, yeast)
        if result:
            with _lock:
                done.append((index, result))

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(work, list(enumerate(candidates))))
    done.sort(key=lambda pair: pair[0])
    return [result for _, result in done[:need]]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bacteria", type=int, default=50)
    parser.add_argument("--fungi", type=int, default=50)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    PANEL_ROOT.mkdir(parents=True, exist_ok=True)
    CONFIG_ROOT.mkdir(parents=True, exist_ok=True)
    bacteria = collect("bacterium", BACTERIA, args.bacteria, args.workers)
    fungi = collect("fungus", FUNGI, args.fungi, args.workers)
    manifest = {"training_log": "source/data/training_data.tsv", "runs": [*bacteria, *fungi]}
    out = CONFIG_ROOT / "batch_manifest.json"
    out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"bacteria: {len(bacteria)}/{args.bacteria}, fungi: {len(fungi)}/{args.fungi}; wrote {out}", flush=True)


if __name__ == "__main__":
    main()
