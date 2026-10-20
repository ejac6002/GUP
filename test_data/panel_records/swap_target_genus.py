"""Make one genus the target panel: every genome of that genus moves into
target_genome/, every other genome moves into neighbor_genomes/.

Genus comes from the folder manifests (NCBI best ANI match, else the submitted
organism), falling back to the FASTA header for files missing from them. Each
move is appended to panel_swaps.tsv and the manifests are rewritten afterwards.

Run from the repo root:

    .venv/bin/python test_data/panel_records/swap_target_genus.py Rathayibacter --dry-run
    .venv/bin/python test_data/panel_records/swap_target_genus.py Rathayibacter
    .venv/bin/python test_data/panel_records/swap_target_genus.py Clavibacter
"""
import argparse
import collections
import csv
import datetime
import gzip
import sys
from pathlib import Path

import make_manifests

HERE = Path(__file__).parent
DATA = HERE.parent
TARGET = DATA / "target_genome"
NEIGHBOR = DATA / "neighbor_genomes"
SWAP_LOG = HERE / "panel_swaps.tsv"
SWAP_FIELDS = ["swapped_at", "target_genus", "file", "genus", "from", "to"]
FASTA_SUFFIXES = {".fna", ".fa", ".fasta", ".gz"}


def genus_of(organism: str) -> str:
    words = [w for w in organism.split() if not w.endswith(":")]
    return words[0].strip("[]") if words else ""


def manifest_genera() -> dict[str, str]:
    genera = {}
    for folder in (TARGET, NEIGHBOR):
        manifest = folder / "_manifest.tsv"
        if manifest.is_file():
            for row in csv.DictReader(open(manifest), delimiter="\t"):
                genera[row["file"]] = genus_of(row["best_ani_species"] or row["submitted_organism"])
    return genera


def header_genus(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        header = handle.readline().lstrip(">").split(None, 1)
    return genus_of(header[1]) if len(header) > 1 else ""


def plan_moves(target_genus: str) -> tuple[list[tuple[Path, Path, str]], collections.Counter]:
    genera = manifest_genera()
    moves, panels = [], collections.Counter()
    for folder in (TARGET, NEIGHBOR):
        for path in sorted(folder.iterdir()):
            if path.suffix.lower() not in FASTA_SUFFIXES:
                continue
            genus = genera.get(path.name) or header_genus(path)
            destination = TARGET if genus.lower() == target_genus.lower() else NEIGHBOR
            panels[(destination.name, genus)] += 1
            if destination != folder:
                moves.append((path, destination / path.name, genus))
    return moves, panels


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("genus", help="genus to make the target panel, e.g. Rathayibacter")
    parser.add_argument("--dry-run", action="store_true", help="show the moves without making them")
    args = parser.parse_args()

    moves, panels = plan_moves(args.genus)
    if not any(folder == TARGET.name for folder, _ in panels):
        sys.exit(f"no {args.genus} genomes found in either panel; nothing moved")
    for (folder, genus), count in sorted(panels.items()):
        print(f"{folder}: {count} {genus or '(unknown genus)'}")
    moved = collections.Counter((src.parent.name, dst.parent.name, genus) for src, dst, genus in moves)
    for (src, dst, genus), count in sorted(moved.items()):
        print(f"move {count} {genus} {src} -> {dst}")
    if not moves:
        print(f"{args.genus} is already the target panel")
        return
    if args.dry_run:
        print("dry run: nothing moved")
        return

    clashes = [dst for _, dst, _ in moves if dst.exists()]
    if clashes:
        sys.exit(f"{len(clashes)} destination file(s) already exist, e.g. {clashes[0]}; nothing moved")
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    new_log = not SWAP_LOG.is_file()
    with open(SWAP_LOG, "a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if new_log:
            writer.writerow(SWAP_FIELDS)
        for src, dst, genus in moves:
            src.rename(dst)
            writer.writerow([stamp, args.genus, src.name, genus, src.parent.name, dst.parent.name])
    print(f"moved {len(moves)} genome(s); logged in {SWAP_LOG.name}")
    make_manifests.main()


if __name__ == "__main__":
    main()
