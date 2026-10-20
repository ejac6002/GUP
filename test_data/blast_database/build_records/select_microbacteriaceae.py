"""Pick Microbacteriaceae genomes to add to the BLAST database as off-target background.

Reads the NCBI reports in test_data/panel_records/neighbors/candidates/ and writes
<name>_accessions.txt + <name>_manifest.tsv next to this script.

Filters: isolates only (no MAGs, nothing NCBI flags atypical, current assemblies),
one record per GCA/GCF pair (RefSeq preferred), NCBI ANI must not place the genome in
another genus, CheckM within 5% completeness / 4% contamination of the genus's complete
genomes, contig N50 >= 10 kb, and not already in any plant_pathogen_full volume.

    .venv/bin/python test_data/blast_database/build_records/select_microbacteriaceae.py
    .venv/bin/python test_data/blast_database/build_records/select_microbacteriaceae.py \
        --name microbacteriaceae_extra --genera Agreia Subtercola Leucobacter
"""
import argparse
import collections
import csv
import json
import statistics
from pathlib import Path

GENERA = ("Plantibacter", "Microcella", "Herbiconiux", "Cryobacterium", "Microbacterium")
LEVEL = {"Complete Genome": 3, "Chromosome": 2, "Scaffold": 1, "Contig": 0}
HERE = Path(__file__).parent
REPORTS = HERE.parents[1] / "panel_records" / "neighbors" / "candidates" / "microbacteriaceae_reports.jsonl"


def genus_of(name: str) -> str:
    return name.split()[0].strip("[]") if name else ""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--genera", nargs="+", default=list(GENERA))
    parser.add_argument("--name", default="microbacteriaceae", help="output file prefix")
    parser.add_argument("--foreign-ani-min", type=float, default=0.0,
                        help="only drop a genome whose best ANI match is in another genus when that "
                             "ANI is at least this (0 = always drop)")
    args = parser.parse_args()
    genera = set(args.genera)
    existing = {line.split(".")[0].split("_")[1]
                for path in HERE.glob("*_accessions.txt") if path.name != f"{args.name}_accessions.txt"
                for line in open(path) if line.strip()}
    by_pair: dict[str, dict] = {}
    for line in open(REPORTS):
        r = json.loads(line)
        key = r["accession"].split("_")[1]
        if key not in by_pair or r["accession"].startswith("GCF"):
            by_pair[key] = r

    reasons = collections.Counter()
    per_genus = collections.defaultdict(list)
    for key, r in by_pair.items():
        genus = genus_of(r["organism"]["organism_name"])
        if genus not in genera:
            continue
        ai = r["assembly_info"]
        best_match = (r.get("average_nucleotide_identity") or {}).get("best_ani_match") or {}
        best = best_match.get("organism_name", "")
        if key.split(".")[0] in existing:
            reasons["already in a plant_pathogen_full volume"] += 1
        elif ((ai.get("biosample") or {}).get("package") or "").startswith("MIMAG"):
            reasons["metagenome-assembled"] += 1
        elif (ai.get("atypical") or {}).get("is_atypical"):
            reasons["NCBI atypical"] += 1
        elif ai.get("assembly_status") != "current":
            reasons["not current"] += 1
        elif best and genus_of(best) != genus and float(best_match.get("ani") or 100) >= args.foreign_ani_min:
            reasons["NCBI ANI places it in another genus"] += 1
        elif int((r.get("assembly_stats") or {}).get("contig_n50") or 0) < 10_000:
            reasons["contig N50 < 10 kb"] += 1
        else:
            per_genus[genus].append(r)

    selected = []
    for genus, reports in per_genus.items():
        done = [r["checkm_info"] for r in reports
                if r["assembly_info"].get("assembly_level") == "Complete Genome"
                and (r.get("checkm_info") or {}).get("completeness") is not None]
        min_comp = statistics.median(c["completeness"] for c in done) - 5 if done else 90.0
        max_cont = statistics.median(c.get("contamination") or 0 for c in done) + 4 if done else 5.0
        for r in reports:
            ck = r.get("checkm_info") or {}
            completeness, contamination = ck.get("completeness"), ck.get("contamination") or 0
            if completeness is None and LEVEL.get(r["assembly_info"].get("assembly_level"), 0) < 2:
                reasons["no CheckM and draft"] += 1
            elif completeness is not None and (completeness < min_comp or contamination > max_cont):
                reasons["CheckM below genus complete genomes"] += 1
            else:
                selected.append(r)

    selected.sort(key=lambda r: (genus_of(r["organism"]["organism_name"]), r["accession"]))
    (HERE / f"{args.name}_accessions.txt").write_text("".join(r["accession"] + "\n" for r in selected))
    with open(HERE / f"{args.name}_manifest.tsv", "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["accession", "organism", "genome_size", "assembly_level"])
        for r in selected:
            writer.writerow([r["accession"], r["organism"]["organism_name"],
                             r["assembly_stats"].get("total_sequence_length", ""),
                             r["assembly_info"].get("assembly_level", "")])
    print("filtered out:", dict(reasons))
    print("selected:", dict(collections.Counter(genus_of(r["organism"]["organism_name"]) for r in selected)),
          "total", len(selected))


if __name__ == "__main__":
    main()
