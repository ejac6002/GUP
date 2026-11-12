"""Keep only the assemblies in an NCBI genome table as the target panel.

Every other genome in target_genome/ or neighbor_genomes/ becomes a neighbor
candidate. Neighbor candidates are then capped at --per-species (default 25).
Extra genomes move to panel_records/parked/neighbor_over_cap/ and are left out
of both panels.

Assemblies are matched by accession number, so the GCA file already on disk
satisfies a GCF row of the same assembly. A listed assembly that is not on
disk is restored from an archived FASTA of the same name, or downloaded with
NCBI datasets.

Neighbor slots go to the best assemblies first: complete genome, then higher
contig N50, then fewer contigs, then RefSeq. A second genome of a strain
already kept is used only after every other strain of that species has a slot.

    .venv/bin/python test_data/panel_records/restrict_cmm_targets.py \\
        "Clavibacter michiganensis.tsv" --dry-run
    .venv/bin/python test_data/panel_records/restrict_cmm_targets.py \\
        "Clavibacter michiganensis.tsv"
"""
import argparse
import collections
import csv
import datetime
import re
import shutil
import subprocess
import zipfile
from pathlib import Path

import make_manifests

HERE = Path(__file__).parent
DATA = HERE.parent
ROOT = DATA.parent
TARGET = DATA / "target_genome"
NEIGHBOR = DATA / "neighbor_genomes"
PARKED = HERE / "parked" / "neighbor_over_cap"
CAP_LOG = HERE / "parked" / "neighbor_cap.tsv"
MOVE_LOG = HERE / "cmm_keep_moves.tsv"
KEEP_SNAPSHOT = HERE / "targets" / "_cmm_keep.tsv"
ADDED = HERE / "targets" / "_added_clavibacter.tsv"
DATASETS = Path.home() / "micromamba/envs/genomic-uniquity-tools/bin/datasets"
FASTA_SUFFIXES = {".fna", ".fa", ".fasta"}
LEVEL = {"Complete Genome": 3, "Chromosome": 2, "Scaffold": 1, "Contig": 0}
CAP_FIELDS = ["capped_at", "species", "quality_rank", "action", "file", "accession",
              "strain", "assembly_level", "contig_n50", "contigs", "length_bp",
              "folder_before", "folder_after"]
MOVE_FIELDS = ["moved_at", "file", "accession", "species", "from", "to", "reason"]


def number(accession: str) -> str:
    return accession.split("_")[1].split(".")[0]


def species_of(organism: str) -> str:
    words = [word.strip("[]") for word in organism.replace(":", " ").split() if word.strip("[]")]
    if len(words) >= 2 and words[1].lower() not in {"sp.", "sp"}:
        return f"{words[0]} {words[1]}"
    return f"{words[0]} sp." if words else "unknown"


def strain_key(species: str, strain: str, accession: str) -> tuple[str, str]:
    normalized = re.sub(r"[^a-z0-9]", "", (strain or "").lower())
    return (species, normalized or accession)


def fasta_bases(path: Path) -> int:
    total = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def read_keep(path: Path) -> dict[str, dict]:
    """One record per assembly, preferring the RefSeq (GCF) row."""
    grouped = collections.defaultdict(list)
    for row in csv.DictReader(path.open(newline=""), delimiter="\t"):
        grouped[row["Assembly Name"]].append(row)
    keep = {}
    for name, rows in grouped.items():
        chosen = next((row for row in rows if row["Assembly Accession"].startswith("GCF")), rows[0])
        keep[number(chosen["Assembly Accession"])] = chosen
    return keep


def panel_files() -> dict[str, list[Path]]:
    found = collections.defaultdict(list)
    for folder in (TARGET, NEIGHBOR):
        if not folder.is_dir():
            continue
        for path in folder.iterdir():
            if path.suffix.lower() in FASTA_SUFFIXES:
                found[number(path.name)].append(path)
    return found


def manifest_rows() -> dict[str, dict]:
    rows = {}
    for folder in (TARGET, NEIGHBOR):
        manifest = folder / "_manifest.tsv"
        if manifest.is_file():
            for row in csv.DictReader(manifest.open(newline=""), delimiter="\t"):
                rows[row["file"]] = row
    return rows


def quality(row: dict) -> tuple:
    return (
        LEVEL.get(row.get("assembly_level", ""), 0),
        int(row.get("contig_n50") or 0),
        -int(row.get("contigs") or 10**9),
        int(str(row.get("accession", "")).startswith("GCF")),
        int(row.get("length_bp") or 0),
        row.get("accession", ""),
    )


def choose_neighbors(candidates: list[dict], per_species: int) -> set[str]:
    """Return filenames that stay in neighbor_genomes."""
    by_species = collections.defaultdict(list)
    for item in candidates:
        by_species[item["species"]].append(item)
    kept = set()
    for group in by_species.values():
        ranked = sorted(group, key=quality, reverse=True)
        for rank, item in enumerate(ranked, 1):
            item["quality_rank"] = rank
        picked, deferred, seen = [], [], set()
        for item in ranked:
            key = strain_key(item["species"], item["strain"], item["accession"])
            if key in seen:
                deferred.append(item)
                continue
            seen.add(key)
            picked.append(item)
            if len(picked) == per_species:
                break
        if len(picked) < per_species:
            picked.extend(deferred[: per_species - len(picked)])
        kept.update(item["file"] for item in picked)
    return kept


def archived_copy(filename: str) -> Path | None:
    archive = ROOT / "output" / "archive"
    if not archive.is_dir():
        return None
    matches = sorted(archive.glob(f"run_*/fur.db/t/{filename}"))
    matches += sorted(archive.glob(f"run_*/fur_targets/{filename}"))
    return matches[-1] if matches else None


def download_assembly(accession: str, dest: Path) -> None:
    if not DATASETS.is_file():
        raise SystemExit(f"missing {accession} and {DATASETS} is not installed")
    work = PARKED.parent / "_download"
    work.mkdir(parents=True, exist_ok=True)
    archive = work / f"{accession}.zip"
    subprocess.run(
        [str(DATASETS), "download", "genome", "accession", accession,
         "--include", "genome", "--filename", str(archive)],
        check=True,
    )
    with zipfile.ZipFile(archive) as bundle:
        members = [name for name in bundle.namelist() if name.endswith(dest.name)]
        if len(members) != 1:
            raise SystemExit(f"{accession} download did not contain {dest.name}")
        dest.write_bytes(bundle.read(members[0]))
    archive.unlink()


def restore_missing(keep: dict[str, dict], on_disk: dict[str, list[Path]]) -> list[Path]:
    restored = []
    for num, row in sorted(keep.items()):
        if on_disk.get(num):
            continue
        accession = row["Assembly Accession"]
        filename = f"{accession}_{row['Assembly Name']}_genomic.fna"
        dest = TARGET / filename
        expected = int(row["Assembly Stats Total Sequence Length"])
        source = archived_copy(filename)
        if source is not None and fasta_bases(source) == expected:
            shutil.copy2(source, dest)
        else:
            download_assembly(accession, dest)
            if fasta_bases(dest) != expected:
                dest.unlink(missing_ok=True)
                raise SystemExit(f"{filename} length is not {expected} bp")
        restored.append(dest)
        note = (f"listed in Clavibacter michiganensis.tsv; restored "
                f"({accession}, {expected} bp)")
        already = ADDED.read_text() if ADDED.is_file() else ""
        if filename not in already:
            with ADDED.open("a", newline="") as handle:
                if not already:
                    handle.write("file\tsource\n")
                csv.writer(handle, delimiter="\t").writerow([filename, note])
    return restored


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("table", type=Path, help="NCBI genome table to keep as the target panel")
    parser.add_argument("--per-species", type=int, default=25)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.per_species < 1:
        raise SystemExit("--per-species must be at least 1")

    keep = read_keep(args.table)
    on_disk = panel_files()
    info = manifest_rows()
    missing = sorted(num for num in keep if not on_disk.get(num))

    target_files = []
    target_moves = []
    neighbor_candidates = []
    for num, paths in on_disk.items():
        if num in keep:
            chosen = next((path for path in paths if path.name.startswith("GCF")), paths[0])
            target_files.append(chosen)
            if chosen.parent != TARGET:
                target_moves.append((chosen, TARGET / chosen.name))
            extras = [path for path in paths if path != chosen]
        else:
            extras = list(paths)
        for path in extras:
            row = info.get(path.name, {})
            organism = row.get("best_ani_species") or row.get("submitted_organism") or ""
            neighbor_candidates.append({
                "file": path.name,
                "path": path,
                "accession": row.get("accession") or path.name.split("_genomic")[0],
                "species": species_of(organism),
                "strain": row.get("strain", ""),
                "assembly_level": row.get("assembly_level", ""),
                "contig_n50": row.get("contig_n50", ""),
                "contigs": row.get("contigs", ""),
                "length_bp": row.get("length_bp", ""),
            })

    kept_names = choose_neighbors(neighbor_candidates, args.per_species)
    moves = []
    for item in neighbor_candidates:
        destination = NEIGHBOR if item["file"] in kept_names else PARKED
        item["action"] = "kept" if destination == NEIGHBOR else "parked"
        item["folder_after"] = destination.name if destination == NEIGHBOR else "parked/neighbor_over_cap"
        if item["path"].parent != destination:
            moves.append((item, destination / item["file"]))

    species_before = collections.Counter(item["species"] for item in neighbor_candidates)
    species_after = collections.Counter(
        item["species"] for item in neighbor_candidates if item["file"] in kept_names)
    print(f"keep list: {len(keep)} assemblies ({len(keep) - len(missing)} on disk, {len(missing)} to restore)")
    for num in missing:
        row = keep[num]
        filename = f"{row['Assembly Accession']}_{row['Assembly Name']}_genomic.fna"
        source = archived_copy(filename)
        where = f"local copy {source.parent.parent.name}" if source else "NCBI datasets download"
        print(f"  restore {row['Assembly Accession']} {row['Assembly Name']} from {where}")
    print(f"move into target from neighbor: {len(target_moves)}")
    print(f"target panel: {len(target_files) + len(missing)} genomes")
    print(f"neighbor candidates: {len(neighbor_candidates)}")
    for species, count in species_before.most_common():
        if count > args.per_species:
            print(f"  {species}: {count} -> {species_after[species]}")
    print(f"neighbor panel: {len(kept_names)} genomes, {len(species_after)} species")
    print(f"park: {len(neighbor_candidates) - len(kept_names)} genomes")
    print(f"folder moves: {len(target_moves) + len(moves)}")
    if args.dry_run:
        print("dry run: nothing moved")
        return

    clashes = [dst for _, dst in [*target_moves, *moves] if dst.exists()]
    if clashes:
        raise SystemExit(f"{len(clashes)} destination file(s) already exist, e.g. {clashes[0]}")
    PARKED.mkdir(parents=True, exist_ok=True)
    restored = restore_missing(keep, on_disk)
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    new_log = not MOVE_LOG.is_file()
    with MOVE_LOG.open("a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if new_log:
            writer.writerow(MOVE_FIELDS)
        for path in restored:
            row = keep[number(path.name)]
            writer.writerow([stamp, path.name, row["Assembly Accession"],
                             species_of(row["Organism Name"]), "", "target_genome",
                             "listed target; restored"])
        for src, dest in target_moves:
            src.rename(dest)
            writer.writerow([stamp, src.name, src.name.split("_genomic")[0],
                             species_of(keep[number(src.name)]["Organism Name"]),
                             src.parent.name, "target_genome", "listed target"])
        for item, dest in moves:
            reason = ("kept within the 25-per-species neighbor cap"
                      if item["action"] == "kept"
                      else "over the 25-per-species neighbor cap")
            item["path"].rename(dest)
            writer.writerow([stamp, item["file"], item["accession"], item["species"],
                             item["path"].parent.name, item["folder_after"], reason])

    with CAP_LOG.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, CAP_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for item in sorted(neighbor_candidates, key=lambda row: (row["species"], row["quality_rank"])):
            writer.writerow({
                "capped_at": stamp,
                "folder_before": item["path"].parent.name,
                **item,
            })

    with KEEP_SNAPSHOT.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["assembly_name", "accession", "paired_accession", "organism", "strain", "length_bp"])
        for row in sorted(keep.values(), key=lambda row: row["Assembly Accession"]):
            writer.writerow([
                row["Assembly Name"], row["Assembly Accession"],
                row["Assembly Paired Assembly Accession"], row["Organism Name"],
                row["Organism Infraspecific Names Strain"],
                row["Assembly Stats Total Sequence Length"],
            ])
    print(f"restored {len(restored)}, moved {len(moves)}; logged in {MOVE_LOG.name} and {CAP_LOG.name}")
    make_manifests.main()


if __name__ == "__main__":
    main()
