"""Move every panel genome of the given genera out of target_genome/ and
neighbor_genomes/ into a new BLAST volume added to plant_pathogen_full.

Writes <volume>_accessions.txt and <volume>_manifest.tsv next to this script,
logs each moved file in panel_records/moved_to_blast.tsv, parks the FASTAs in
output/ncbi_cache/<volume>_fasta/ (so they can be put back), and rewrites the
panel manifests. Rebuild the exclusion alias afterwards:

    .venv/bin/python test_data/blast_database/build_records/move_panel_genera_to_blast.py Agromyces Frigoribacterium --dry-run
    .venv/bin/python test_data/blast_database/build_records/move_panel_genera_to_blast.py Agromyces Frigoribacterium
    DEPENDENCIES/rebuild_blast_excl_panel.sh
"""
import argparse
import csv
import datetime
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).parent
BLAST = HERE.parent
DATA = BLAST.parent
ROOT = DATA.parent
RECORDS = DATA / "panel_records"
sys.path.insert(0, str(RECORDS))
import make_manifests  # noqa: E402
import swap_target_genus  # noqa: E402

FULL_DB = "plant_pathogen_full"
MOVE_LOG = RECORDS / "moved_to_blast.tsv"
MOVE_FIELDS = ["moved_at", "file", "accession", "genus", "from", "volume"]


def active_runs() -> list[Path]:
    running = []
    for status in (ROOT / "output").glob("*/run_status.json"):
        try:
            if json.loads(status.read_text()).get("status") == "running":
                running.append(status.parent)
        except (OSError, ValueError):
            pass
    return running


def manifest_rows() -> dict[str, dict]:
    rows = {}
    for folder in (swap_target_genus.TARGET, swap_target_genus.NEIGHBOR):
        manifest = folder / "_manifest.tsv"
        if manifest.is_file():
            rows.update({row["file"]: row for row in csv.DictReader(open(manifest), delimiter="\t")})
    return rows


def current_volumes() -> list[str]:
    text = (BLAST / f"{FULL_DB}.nal").read_text()
    line = next(l for l in text.splitlines() if l.startswith("DBLIST"))
    return [quoted or bare for quoted, bare in re.findall(r'"([^"]+)"|(\S+)', line[len("DBLIST"):])]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("genera", nargs="+")
    parser.add_argument("--volume", help="volume name (default ncbi_seqs_<genera>)")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    wanted = {g.lower() for g in args.genera}
    volume = args.volume or "ncbi_seqs_" + "_".join(g.lower() for g in args.genera)

    if not args.dry_run and (running := active_runs()):
        sys.exit(f"pipeline run in progress ({', '.join(p.name for p in running)}); nothing moved")
    if (BLAST / "volumes" / f"{volume}.nsq").exists() or (BLAST / "volumes" / f"{volume}.njs").exists():
        sys.exit(f"volumes/{volume} already exists; pick another --volume")

    genera = swap_target_genus.manifest_genera()
    rows = manifest_rows()
    picked = []
    for folder in (swap_target_genus.TARGET, swap_target_genus.NEIGHBOR):
        for path in sorted(folder.iterdir()):
            if path.suffix.lower() not in swap_target_genus.FASTA_SUFFIXES:
                continue
            genus = genera.get(path.name) or swap_target_genus.header_genus(path)
            if genus.lower() in wanted:
                picked.append((path, genus))
    if not picked:
        sys.exit("no matching genomes in either panel; nothing moved")
    for g in args.genera:
        counts = [(p.parent.name) for p, genus in picked if genus.lower() == g.lower()]
        print(f"{g}: {len(counts)} genomes ({counts.count('target_genome')} target, "
              f"{counts.count('neighbor_genomes')} neighbor)")
    print(f"volume: volumes/{volume}")
    if args.dry_run:
        print("dry run: nothing moved")
        return

    with tempfile.NamedTemporaryFile("w", suffix=".fna", delete=False) as combined:
        headers = 0
        for path, _ in picked:
            with open(path) as handle:
                for line in handle:
                    headers += line.startswith(">")
                    combined.write(line if line.endswith("\n") else line + "\n")
    try:
        subprocess.run(["makeblastdb", "-in", combined.name, "-dbtype", "nucl", "-parse_seqids",
                        "-title", f"bacterial_{'_'.join(g.lower() for g in args.genera)}_background",
                        "-out", str(BLAST / "volumes" / volume)], check=True)
    finally:
        Path(combined.name).unlink(missing_ok=True)
    info = json.loads((BLAST / "volumes" / f"{volume}.njs").read_text())
    if info["number-of-sequences"] != headers:
        sys.exit(f"volume has {info['number-of-sequences']} sequences but FASTAs had {headers}; "
                 "panels untouched, plant_pathogen_full not updated")

    volumes = current_volumes() + [f"volumes/{volume}"]
    subprocess.run(["blastdb_aliastool", "-dblist", " ".join(volumes), "-dbtype", "nucl",
                    "-out", FULL_DB, "-title", "bacterial_plant_pathogen_full"], cwd=BLAST, check=True)

    (HERE / f"{volume}_accessions.txt").write_text(
        "".join(make_manifests.accession_of(p.name) + "\n" for p, _ in picked))
    with open(HERE / f"{volume}_manifest.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["accession", "organism", "genome_size", "assembly_level"])
        for path, genus in picked:
            row = rows.get(path.name, {})
            writer.writerow([make_manifests.accession_of(path.name),
                             row.get("best_ani_species") or row.get("submitted_organism") or genus,
                             row.get("length_bp", ""), row.get("assembly_level", "")])

    parked = ROOT / "output" / "ncbi_cache" / f"{volume}_fasta"
    parked.mkdir(parents=True, exist_ok=True)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    new_log = not MOVE_LOG.is_file()
    with open(MOVE_LOG, "a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if new_log:
            writer.writerow(MOVE_FIELDS)
        for path, genus in picked:
            shutil.move(str(path), parked / path.name)
            writer.writerow([stamp, path.name, make_manifests.accession_of(path.name), genus,
                             path.parent.name, volume])
    print(f"moved {len(picked)} genome(s) into volumes/{volume} ({headers} sequences); "
          f"FASTAs parked in {parked.relative_to(ROOT)}")
    make_manifests.main()


if __name__ == "__main__":
    main()
