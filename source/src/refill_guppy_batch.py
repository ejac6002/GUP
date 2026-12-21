#!/usr/bin/env python3
"""Replace slow or loosely related panels in batch_manifest.json with small, tight ones.

A panel is kept only when
  - the whole panel (targets + neighbors) is at most MAX_PANEL_MB,
  - the target genomes are close to each other (median skani ANI >= MIN_MEDIAN_ANI and
    median aligned fraction >= MIN_MEDIAN_AF).
Panels that have already completed are never touched. Rejected panels that have not run yet
are deleted and replaced from the candidate lists below until each kind is back to 50.

Usage:
    .venv/bin/python source/src/refill_guppy_batch.py [--workers 3] [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_guppy_batch as prep  # noqa: E402

ROOT = prep.ROOT
MANIFEST = prep.CONFIG_ROOT / "batch_manifest.json"
MAX_PANEL_MB = 150
MAX_FUNGAL_GENOME_MB = 25
MIN_MEDIAN_ANI = 97.0
MIN_MEDIAN_AF = 80.0
WANT = 50

# (target taxon, [neighbor taxa])
BACTERIA = [
    ("Neisseria meningitidis", ["Neisseria gonorrhoeae", "Neisseria lactamica"]),
    ("Streptococcus agalactiae", ["Streptococcus pyogenes", "Streptococcus dysgalactiae"]),
    ("Staphylococcus epidermidis", ["Staphylococcus aureus", "Staphylococcus haemolyticus"]),
    ("Pasteurella multocida", ["Mannheimia haemolytica", "Actinobacillus pleuropneumoniae"]),
    ("Borreliella burgdorferi", ["Borrelia hermsii", "Borrelia miyamotoi"]),
    ("Mycoplasmoides gallisepticum", ["Mycoplasmoides pneumoniae", "Mycoplasmoides genitalium"]),
    ("Brucella melitensis", ["Ochrobactrum anthropi", "Bartonella henselae"]),
    ("Campylobacter coli", ["Campylobacter jejuni", "Campylobacter lari"]),
    ("Enterococcus faecium", ["Enterococcus faecalis", "Enterococcus hirae"]),
    ("Streptococcus suis", ["Streptococcus agalactiae", "Streptococcus mutans"]),
    ("Streptococcus thermophilus", ["Streptococcus salivarius", "Lactococcus lactis"]),
    ("Chlamydia psittaci", ["Chlamydia abortus", "Chlamydia felis"]),
    ("Mycoplasma hyopneumoniae", ["Mycoplasma flocculare", "Mycoplasma hyorhinis"]),
    ("Lactobacillus delbrueckii", ["Lactobacillus helveticus", "Lactobacillus acidophilus"]),
    ("Bordetella bronchiseptica", ["Bordetella pertussis", "Bordetella avium"]),
    ("Mycobacterium bovis", ["Mycobacterium avium", "Mycobacterium abscessus"]),
    ("Ehrlichia chaffeensis", ["Ehrlichia canis", "Anaplasma marginale"]),
    ("Rickettsia rickettsii", ["Rickettsia typhi", "Rickettsia prowazekii"]),
    ("Streptococcus mutans", ["Streptococcus sobrinus", "Streptococcus gordonii"]),
    ("Vibrio vulnificus", ["Vibrio cholerae", "Vibrio parahaemolyticus"]),
    ("Shewanella oneidensis", ["Shewanella baltica", "Shewanella putrefaciens"]),
    ("Corynebacterium pseudotuberculosis", ["Corynebacterium ulcerans", "Corynebacterium glutamicum"]),
]

# (target taxon, [neighbor taxa], budding yeast?)
FUNGI = [
    ("Saccharomyces paradoxus", ["Saccharomyces cerevisiae", "Saccharomyces uvarum"], True),
    ("Saccharomyces uvarum", ["Saccharomyces eubayanus", "Saccharomyces cerevisiae"], True),
    ("Saccharomyces kudriavzevii", ["Saccharomyces cerevisiae", "Saccharomyces paradoxus"], True),
    ("Candida dubliniensis", ["Candida albicans", "Candida tropicalis"], True),
    ("Candida orthopsilosis", ["Candida parapsilosis", "Candida metapsilosis"], True),
    ("Lachancea thermotolerans", ["Lachancea kluyveri", "Lachancea waltii"], True),
    ("Lachancea waltii", ["Lachancea thermotolerans", "Lachancea kluyveri"], True),
    ("Eremothecium gossypii", ["Eremothecium cymbalariae", "Eremothecium sinecaudum"], True),
    ("Kazachstania africana", ["Kazachstania naganishii", "Naumovozyma castellii"], True),
    ("Kazachstania naganishii", ["Kazachstania africana", "Naumovozyma dairenensis"], True),
    ("Naumovozyma dairenensis", ["Naumovozyma castellii", "Kazachstania africana"], True),
    ("Vanderwaltozyma polyspora", ["Tetrapisispora phaffii", "Naumovozyma castellii"], True),
    ("Tetrapisispora phaffii", ["Vanderwaltozyma polyspora", "Naumovozyma castellii"], True),
    ("Zygotorulaspora mrakii", ["Torulaspora delbrueckii", "Torulaspora globosa"], True),
    ("Clavispora lusitaniae", ["Candida auris", "Candida haemulonii"], True),
    ("Lodderomyces elongisporus", ["Candida parapsilosis", "Candida orthopsilosis"], True),
    ("Scheffersomyces stipitis", ["Spathaspora passalidarum", "Debaryomyces hansenii"], True),
    ("Spathaspora passalidarum", ["Scheffersomyces stipitis", "Debaryomyces hansenii"], True),
    ("Cyberlindnera jadinii", ["Wickerhamomyces anomalus", "Wickerhamomyces ciferrii"], True),
    ("Starmerella bombicola", ["Candida apicola", "Metschnikowia bicuspidata"], True),
    ("Millerozyma farinosa", ["Meyerozyma guilliermondii", "Debaryomyces hansenii"], True),
    ("Brettanomyces anomalus", ["Brettanomyces bruxellensis", "Brettanomyces custersianus"], True),
    ("Hanseniaspora vineae", ["Hanseniaspora uvarum", "Hanseniaspora opuntiae"], True),
    ("Hanseniaspora osmophila", ["Hanseniaspora uvarum", "Hanseniaspora vineae"], True),
    ("Hanseniaspora opuntiae", ["Hanseniaspora uvarum", "Hanseniaspora vineae"], True),
    ("Nakaseomyces bracarensis", ["Nakaseomyces glabratus", "Nakaseomyces nivariensis"], True),
    ("Nakaseomyces nivariensis", ["Nakaseomyces glabratus", "Nakaseomyces bracarensis"], True),
    ("Kluyveromyces marxianus", ["Kluyveromyces lactis", "Kluyveromyces dobzhanskii"], True),
    ("Kluyveromyces dobzhanskii", ["Kluyveromyces lactis", "Kluyveromyces marxianus"], True),
    ("Komagataella pastoris", ["Komagataella phaffii", "Komagataella pseudopastoris"], True),
    ("Ogataea parapolymorpha", ["Ogataea polymorpha", "Ogataea methanolica"], True),
    ("Ogataea methanolica", ["Ogataea polymorpha", "Ogataea parapolymorpha"], True),
    ("Pichia membranifaciens", ["Pichia kudriavzevii", "Pichia kluyveri"], True),
    ("Pichia kluyveri", ["Pichia membranifaciens", "Pichia kudriavzevii"], True),
    ("Zygosaccharomyces bailii", ["Zygosaccharomyces rouxii", "Zygosaccharomyces parabailii"], True),
    ("Debaryomyces hansenii", ["Debaryomyces fabryi", "Debaryomyces nepalensis"], True),
    ("Candidozyma auris", ["Candidozyma haemuli", "Candidozyma duobushaemuli"], True),
    ("Yarrowia divulgata", ["Yarrowia lipolytica", "Yarrowia hollandica"], True),
    ("Metschnikowia bicuspidata", ["Candida apicola", "Starmerella bombicola"], True),
    ("Torulaspora globosa", ["Torulaspora delbrueckii", "Zygotorulaspora mrakii"], True),
    ("Saccharomyces eubayanus", ["Saccharomyces uvarum", "Saccharomyces cerevisiae"], True),
    ("Schizosaccharomyces japonicus", ["Schizosaccharomyces pombe", "Schizosaccharomyces octosporus"], False),
    ("Schizosaccharomyces octosporus", ["Schizosaccharomyces pombe", "Schizosaccharomyces japonicus"], False),
    ("Encephalitozoon cuniculi", ["Encephalitozoon hellem", "Encephalitozoon intestinalis"], False),
    ("Encephalitozoon hellem", ["Encephalitozoon cuniculi", "Encephalitozoon intestinalis"], False),
    ("Encephalitozoon intestinalis", ["Encephalitozoon cuniculi", "Encephalitozoon hellem"], False),
    ("Nosema ceranae", ["Nosema bombycis", "Vairimorpha apis"], False),
    ("Pneumocystis jirovecii", ["Pneumocystis murina", "Pneumocystis carinii"], False),
    ("Malassezia restricta", ["Malassezia globosa", "Malassezia sympodialis"], False),
    ("Malassezia sympodialis", ["Malassezia globosa", "Malassezia restricta"], False),
    ("Wallemia ichthyophaga", ["Wallemia mellicola", "Wallemia sebi"], False),
    ("Cryptococcus gattii", ["Cryptococcus neoformans", "Cryptococcus deneoformans"], False),
    ("Cryptococcus deneoformans", ["Cryptococcus neoformans", "Cryptococcus gattii"], False),
]

# Last-resort fungi: smaller filamentous genomes with tight assemblies. Used with --tier2, which
# trims each panel to 3 targets + 3 neighbors and allows a larger panel size.
FUNGI_TIER2 = [
    ("Yarrowia lipolytica", ["Yarrowia divulgata", "Yarrowia hollandica"], True),
    ("Ustilago maydis", ["Ustilago hordei", "Sporisorium reilianum"], False),
    ("Trichophyton rubrum", ["Trichophyton interdigitale", "Microsporum canis"], False),
    ("Cryptococcus deneoformans", ["Cryptococcus neoformans", "Cryptococcus gattii"], False),
    ("Batrachochytrium dendrobatidis", ["Batrachochytrium salamandrivorans", "Spizellomyces punctatus"], False),
    ("Ustilago hordei", ["Ustilago maydis", "Sporisorium reilianum"], False),
    ("Aspergillus fumigatus", ["Aspergillus nidulans", "Aspergillus niger"], False),
    ("Aspergillus nidulans", ["Aspergillus fumigatus", "Aspergillus niger"], False),
    ("Penicillium chrysogenum", ["Penicillium expansum", "Penicillium digitatum"], False),
    ("Agaricus bisporus", ["Agaricus subrufescens", "Coprinopsis cinerea"], False),
    ("Trichoderma reesei", ["Trichoderma atroviride", "Trichoderma virens"], False),
    ("Alternaria alternata", ["Alternaria brassicicola", "Alternaria arborescens"], False),
    ("Verticillium dahliae", ["Verticillium alfalfae", "Verticillium nonalfalfae"], False),
    ("Aspergillus oryzae", ["Aspergillus flavus", "Aspergillus sojae"], False),
    ("Saccharomyces pastorianus", ["Saccharomyces eubayanus", "Saccharomyces cerevisiae"], True),
    ("Malassezia pachydermatis", ["Malassezia globosa", "Malassezia restricta"], False),
    ("Microsporum canis", ["Trichophyton rubrum", "Trichophyton interdigitale"], False),
    ("Candida metapsilosis", ["Candida parapsilosis", "Candida orthopsilosis"], True),
    ("Pichia kudriavzevii", ["Pichia membranifaciens", "Pichia kluyveri"], True),
]


def _env() -> dict[str, str]:
    env = os.environ.copy()
    prefix = Path(env.get("MAMBA_ROOT_PREFIX") or (Path.home() / "micromamba"))
    env["PATH"] = f"{prefix / 'envs' / 'genomic-uniquity-tools' / 'bin'}:{env.get('PATH', '')}"
    return env


def panel_stats(slug: str) -> dict:
    base = prep.PANEL_ROOT / slug

    def fastas(name: str) -> list[Path]:
        folder = base / name
        return sorted(p for p in folder.glob("*") if p.suffix.lower() in {".fna", ".fa", ".fasta"})

    targets, neighbors = fastas("targets"), fastas("neighbors")
    t_mb = sum(p.stat().st_size for p in targets) / 1e6
    n_mb = sum(p.stat().st_size for p in neighbors) / 1e6
    anis: list[float] = []
    afs: list[float] = []
    if len(targets) >= 2:
        proc = subprocess.run(
            ["skani", "triangle", "-t", "4", "--sparse", "-s", "50", "-m", "200", *map(str, targets)],
            capture_output=True, text=True, env=_env(),
        )
        for line in proc.stdout.splitlines():
            parts = line.split("\t")
            try:
                anis.append(float(parts[2]))
                afs.append(min(float(parts[3]), float(parts[4])))
            except (IndexError, ValueError):
                continue
    return {
        "panel_mb": round(t_mb + n_mb, 1),
        "target_mb": round(t_mb / len(targets), 1) if targets else 0.0,
        "median_ani": statistics.median(anis) if anis else None,
        "median_af": statistics.median(afs) if afs else None,
    }


def acceptable(kind: str, stats: dict) -> tuple[bool, str]:
    if stats["median_ani"] is None or stats["median_af"] is None:
        return False, "no target-to-target ANI"
    if stats["panel_mb"] > MAX_PANEL_MB:
        return False, f"panel {stats['panel_mb']} MB"
    if kind == "fungus" and stats["target_mb"] > MAX_FUNGAL_GENOME_MB:
        return False, f"genome {stats['target_mb']} MB"
    if stats["median_ani"] < MIN_MEDIAN_ANI:
        return False, f"median ANI {stats['median_ani']:.1f}"
    if stats["median_af"] < MIN_MEDIAN_AF:
        return False, f"median AF {stats['median_af']:.0f}"
    return True, "ok"


def trim_panel(slug: str, keep: int = 4) -> None:
    """Keep the first `keep` genomes per panel; park the rest in <panel>_full (not read by the pipeline)."""
    for name in ("targets", "neighbors"):
        folder = prep.PANEL_ROOT / slug / name
        files = sorted(p for p in folder.glob("*") if p.suffix.lower() in {".fna", ".fa", ".fasta"})
        if len(files) <= keep:
            continue
        spare = prep.PANEL_ROOT / slug / f"{name}_full"
        spare.mkdir(exist_ok=True)
        for path in files[keep:]:
            shutil.move(str(path), spare / path.name)


def is_complete(slug: str) -> bool:
    status = ROOT / "output" / "guppy_panels" / slug / "run_status.json"
    return status.exists() and '"complete"' in status.read_text()


def remove_panel(slug: str) -> None:
    shutil.rmtree(prep.PANEL_ROOT / slug, ignore_errors=True)
    shutil.rmtree(ROOT / "output" / "guppy_panels" / slug, ignore_errors=True)
    (prep.CONFIG_ROOT / f"{slug}.json").unlink(missing_ok=True)


def fill_tier2(workers: int) -> None:
    global MAX_PANEL_MB, MAX_FUNGAL_GENOME_MB
    MAX_PANEL_MB, MAX_FUNGAL_GENOME_MB = 220, 36
    prep.MIN_TARGETS = 4
    keep = json.loads(MANIFEST.read_text())["runs"]
    taken = {run["slug"] for run in keep}
    need = WANT - sum(1 for run in keep if run["kind"] == "fungus")
    added: list[tuple[int, dict]] = []
    print(f"tier2: need {need} more fungi", flush=True)

    def work(item: tuple[int, tuple]) -> None:
        index, (organism, neighbor_taxa, yeast) = item
        slug = prep.slugify(organism)
        with prep._lock:
            if len(added) >= need or slug in taken:
                return
        result = prep.prepare("fungus", organism, neighbor_taxa, yeast)
        if not result:
            remove_panel(slug)
            return
        trim_panel(slug, keep=3)
        stats = panel_stats(slug)
        ok, why = acceptable("fungus", stats)
        if not ok:
            print(f"reject {slug}: {why}", flush=True)
            remove_panel(slug)
            return
        result["panel_stats"] = stats
        with prep._lock:
            if len(added) >= need:
                remove_panel(slug)
                return
            added.append((index, result))
            taken.add(slug)
        print(f"accept {slug}: {stats}", flush=True)

    with ThreadPoolExecutor(max_workers=workers) as executor:
        list(executor.map(work, list(enumerate(FUNGI_TIER2))))
    added.sort(key=lambda pair: pair[0])
    keep.extend(result for _, result in added)
    MANIFEST.write_text(json.dumps({"training_log": "source/data/training_data.tsv", "runs": keep}, indent=2) + "\n")
    print(f"wrote {MANIFEST} with {len(keep)} runs ({len(added)} tier2 fungi)", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--tier2", action="store_true", help="fill remaining fungi from FUNGI_TIER2 (3+3 panels)")
    args = parser.parse_args()
    if args.tier2:
        fill_tier2(args.workers)
        return

    runs = json.loads(MANIFEST.read_text())["runs"]
    keep: list[dict] = []
    dropped: list[tuple[str, str]] = []
    for run in runs:
        slug = run["slug"]
        stats = panel_stats(slug)
        ok, why = acceptable(run["kind"], stats)
        run["panel_stats"] = stats
        if ok or is_complete(slug):
            keep.append(run)
        else:
            dropped.append((slug, why))
    print(f"keeping {len(keep)}; dropping {len(dropped)}:", flush=True)
    for slug, why in dropped:
        print(f"  drop {slug}: {why}", flush=True)
    if args.dry_run:
        return
    for slug, _ in dropped:
        remove_panel(slug)

    taken = {run["slug"] for run in keep}
    prep.MIN_TARGETS = 4  # many small yeasts have only a handful of public assemblies
    MANIFEST.write_text(json.dumps({"training_log": "source/data/training_data.tsv", "runs": keep}, indent=2) + "\n")
    for kind, candidates in (("bacterium", BACTERIA), ("fungus", FUNGI)):
        have = sum(1 for run in keep if run["kind"] == kind)
        need = WANT - have
        added: list[tuple[int, dict]] = []
        lock = prep._lock

        def work(item: tuple[int, tuple]) -> None:
            index, cand = item
            organism, neighbor_taxa, *rest = cand
            slug = prep.slugify(organism)
            with lock:
                if len(added) >= need or slug in taken:
                    return
            result = prep.prepare(kind, organism, neighbor_taxa, bool(rest[0]) if rest else False)
            if not result:
                remove_panel(slug)
                return
            if kind == "fungus":
                trim_panel(slug)
            stats = panel_stats(slug)
            ok, why = acceptable(kind, stats)
            if not ok:
                print(f"reject {slug}: {why}", flush=True)
                remove_panel(slug)
                return
            result["panel_stats"] = stats
            with lock:
                if len(added) >= need:
                    remove_panel(slug)
                    return
                added.append((index, result))
                taken.add(slug)
            print(f"accept {slug}: {stats}", flush=True)

        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            list(executor.map(work, list(enumerate(candidates))))
        added.sort(key=lambda pair: pair[0])
        keep.extend(result for _, result in added)
        MANIFEST.write_text(json.dumps({"training_log": "source/data/training_data.tsv", "runs": keep}, indent=2) + "\n")
        print(f"{kind}: {have} kept + {len(added)} new (wanted {WANT})", flush=True)

    MANIFEST.write_text(json.dumps({"training_log": "source/data/training_data.tsv", "runs": keep}, indent=2) + "\n")
    print(f"wrote {MANIFEST} with {len(keep)} runs", flush=True)


if __name__ == "__main__":
    main()
