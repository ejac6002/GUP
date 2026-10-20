"""Write _manifest.tsv in target_genome/ and neighbor_genomes/ from the NCBI
reports and selection records kept in this folder.

Run from the repo root after adding or removing panel FASTAs (swap_target_genus.py
runs it automatically after moving genomes between panels):

    .venv/bin/python test_data/panel_records/make_manifests.py
"""
import collections
import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE.parent
IDENTITY_CACHE = DATA.parent / "output" / "ncbi_cache" / "ncbi_identity.json"
REPORTS = (
    HERE / "targets" / "clavibacter_reports.jsonl",
    HERE / "neighbors" / "reports.jsonl",
    *sorted((HERE / "neighbors").glob("*/reports.jsonl")),
)
COLUMNS = ["file", "accession", "submitted_organism", "best_ani_species", "strain",
           "assembly_level", "contigs", "contig_n50", "length_bp", "source"]


def accession_of(name: str) -> str:
    return re.match(r"(GC[AF]_\d+\.\d+)", name).group(1)


def number(accession: str) -> str:
    return accession.split("_")[1].split(".")[0]


def target_sources() -> dict[str, str]:
    folder = HERE / "targets"
    sources = {number(a): "original C. michiganensis panel"
               for a in (folder / "_accessions.txt").read_text().split()}
    for name in (folder / "_moved_from_neighbor_genomes.txt").read_text().split():
        sources[number(accession_of(name))] = "moved from neighbor panel (genus target)"
    for name in (folder / "_added_non_cmm.txt").read_text().split():
        sources[number(accession_of(name))] = "added from NCBI (non-C. michiganensis Clavibacter)"
    for row in csv.DictReader(open(folder / "_added_clavibacter.tsv"), delimiter="\t"):
        sources[number(accession_of(row["file"]))] = row["source"]
    return sources


def neighbor_sources() -> dict[str, str]:
    folder = HERE / "neighbors"
    sources = {}
    genus_selections = [(f"{path.parent.name.capitalize()} selection", path)
                        for path in sorted(folder.glob("*/selected.json"))]
    for label, path in (("neighbor selection round 1", folder / "selected_round1.json"),
                        ("neighbor selection round 2", folder / "selected_round2.json"),
                        *genus_selections):
        if path.is_file():
            for item in json.load(open(path)):
                sources[number(item["accession"])] = label
    return sources


def main() -> None:
    reports: dict[str, dict] = {}
    for path in REPORTS:
        if path.is_file():
            for line in open(path):
                report = json.loads(line)
                reports[report["accession"]] = report
    by_number = collections.defaultdict(list)
    for accession, report in reports.items():
        by_number[number(accession)].append(report)
    identity = json.loads(IDENTITY_CACHE.read_text()) if IDENTITY_CACHE.is_file() else {}
    # Genomes move between panels when the target genus changes (swap_target_genus.py),
    # so a source record applies whichever folder the genome is in now.
    sources = {**neighbor_sources(), **target_sources()}

    for folder in ("target_genome", "neighbor_genomes"):
        directory = DATA / folder
        files = sorted(p.name for p in directory.iterdir()
                       if p.suffix.lower() in {".fna", ".fa", ".fasta"})
        unknown = 0
        with open(directory / "_manifest.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(COLUMNS)
            for name in files:
                accession = accession_of(name)
                report = reports.get(accession) or (by_number.get(number(accession)) or [{}])[0]
                info = report.get("assembly_info") or {}
                stats = report.get("assembly_stats") or {}
                organism = report.get("organism") or {}
                ani = report.get("average_nucleotide_identity") or {}
                best = (identity.get(accession, {}).get("best_match_species")
                        or (ani.get("best_ani_match") or {}).get("organism_name", ""))
                strain = ((organism.get("infraspecific_names") or {}).get("strain")
                          or (info.get("biosample") or {}).get("strain", ""))
                source = sources.get(number(accession), "unknown")
                unknown += source == "unknown"
                writer.writerow([name, accession, organism.get("organism_name", ""), best, strain,
                                 info.get("assembly_level", ""), stats.get("number_of_contigs", ""),
                                 stats.get("contig_n50", ""), stats.get("total_sequence_length", ""),
                                 source])
        print(f"{folder}: {len(files)} genomes, {unknown} without a source record")


if __name__ == "__main__":
    main()
