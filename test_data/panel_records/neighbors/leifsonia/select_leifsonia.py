"""Leifsonia neighbors (BLAST hit P00037/P00017 probes), same filters as round 2.

Tier 1 = round-1 filters; tier 2 relaxes CheckM (genus complete-genome median
-10 completeness / +6 contamination) and accepts an Inconclusive/Failed NCBI
taxonomy check when the best ANI match is still Leifsonia. Species are picked
round-robin so the panel spans the genus rather than its best-sequenced species.
"""
import collections
import json
import math
import re
import statistics
from pathlib import Path

GENUS = "Leifsonia"
TOTAL = 100
# Assemblies the probe BLAST hits came from: kept even if CheckM/taxonomy filters drop them.
FORCE = ("GCF_039548895.1", "GCF_001427485.1", "GCF_001425325.1",
         "GCF_058244615.1", "GCF_001422325.1")
LEVEL = {"Complete Genome": 3, "Chromosome": 2, "Scaffold": 1, "Contig": 0}
HERE = Path(__file__).parent
DATA = HERE.parents[2]

panel_keys = {
    p.name.split("_")[1].split(".")[0]
    for folder in ("target_genome", "neighbor_genomes")
    for p in (DATA / folder).glob("GC*_*")
}

reports = [json.loads(line) for line in open(HERE / "reports.jsonl")]
by_pair: dict[str, dict] = {}
for r in reports:
    key = r["accession"].split("_")[1]
    if key not in by_pair or r["accession"].startswith("GCF"):
        by_pair[key] = r

done = [(r.get("checkm_info") or {}) for r in by_pair.values()
        if r["organism"]["organism_name"].startswith(GENUS)
        and r["assembly_info"].get("assembly_level") == "Complete Genome"
        and (r.get("checkm_info") or {}).get("completeness") is not None]
med_comp = statistics.median(c["completeness"] for c in done)
med_cont = statistics.median(c.get("contamination") or 0 for c in done)
print(f"CheckM medians of {len(done)} complete genomes: {med_comp:.2f}% / {med_cont:.2f}%")


def species_of(r):
    ani = r.get("average_nucleotide_identity") or {}
    status = str(ani.get("match_status") or "")
    best = (ani.get("best_ani_match") or {}).get("organism_name") or ""
    if status in {"species_match", "subspecies_match", "derived_species_match"} and best:
        return " ".join(best.split()[:2])
    submitted = ani.get("submitted_species") or r["organism"]["organism_name"]
    words = submitted.split()
    return " ".join(words[:2]) if len(words) > 1 and words[1] != "sp." else f"{words[0]} sp."


reasons = collections.Counter()
candidates = []
for key, r in by_pair.items():
    ai = r["assembly_info"]
    ani = r.get("average_nucleotide_identity") or {}
    ck = r.get("checkm_info") or {}
    st = r.get("assembly_stats") or {}
    genus = r["organism"]["organism_name"].split()[0]
    package = (ai.get("biosample") or {}).get("package") or ""
    if key.split(".")[0] in panel_keys:
        reasons["already in a panel"] += 1; continue
    if genus != GENUS:
        reasons["not a named-genus isolate (uncultured)"] += 1; continue
    if package.startswith("MIMAG"):
        reasons["metagenome-assembled"] += 1; continue
    if (ai.get("atypical") or {}).get("is_atypical"):
        reasons["NCBI atypical"] += 1; continue
    if ai.get("assembly_status") != "current":
        reasons["not current"] += 1; continue
    tier = 1
    best_genus = ((ani.get("best_ani_match") or {}).get("organism_name") or "").split()[:1]
    if ani.get("taxonomy_check_status") != "OK":
        if best_genus != [genus]:
            reasons["taxonomy check not OK and best ANI match in another genus"] += 1; continue
        tier = 2
    species = species_of(r)
    if species.split()[0] != genus:
        reasons["ANI places it in another genus"] += 1; continue
    level = LEVEL.get(ai.get("assembly_level"), 0)
    completeness, contamination = ck.get("completeness"), ck.get("contamination")
    if completeness is None:
        if level < 2:
            reasons["no CheckM and draft"] += 1; continue
        completeness, contamination = 100.0, 0.0
    contamination = contamination or 0.0
    if completeness < med_comp - 10 or contamination > med_cont + 6:
        reasons["CheckM well below genus complete genomes"] += 1; continue
    if completeness < med_comp - 3 or contamination > med_cont + 3:
        tier = 2
    n50 = int(st.get("contig_n50") or 0)
    if n50 < 10_000:
        reasons["contig N50 < 10 kb"] += 1; continue
    candidates.append({
        "accession": r["accession"], "genus": genus, "species": species,
        "organism": r["organism"]["organism_name"],
        "strain": (r["organism"].get("infraspecific_names") or {}).get("strain")
        or (ai.get("biosample") or {}).get("strain") or "",
        "biosample": (ai.get("biosample") or {}).get("accession"),
        "level": ai.get("assembly_level"), "level_rank": level, "tier": tier,
        "completeness": completeness, "contamination": contamination,
        "n50": n50, "contigs": int(st.get("number_of_contigs") or 0),
        "length": int(st.get("total_sequence_length") or 0),
        "assembly_name": ai.get("assembly_name"),
        "refseq": r["accession"].startswith("GCF"),
    })

species_len = collections.defaultdict(list)
for c in candidates:
    species_len[c["species"]].append(c["length"])
genus_len = [c["length"] for c in candidates]
kept = []
for c in candidates:
    use_species = not c["species"].endswith(" sp.") and len(species_len[c["species"]]) >= 3
    pool = species_len[c["species"]] if use_species else genus_len
    median = statistics.median(pool)
    if abs(c["length"] - median) > (0.20 if use_species else 0.30) * median:
        reasons["genome length outlier"] += 1; continue
    kept.append(c)


def score(c):
    return (-c["tier"], c["level_rank"], round(c["completeness"] - 5 * c["contamination"], 1),
            c["refseq"], math.log10(max(c["n50"], 1)), -c["contigs"])


kept.sort(key=score, reverse=True)
taken_bs, taken_strain, unique = set(), set(), []
for c in kept:
    strain_key = (c["species"], re.sub(r"[^a-z0-9]", "", c["strain"].lower()))
    if c["biosample"] in taken_bs or (strain_key[1] and strain_key in taken_strain):
        reasons["duplicate BioSample/strain"] += 1; continue
    taken_bs.add(c["biosample"]); taken_strain.add(strain_key); unique.append(c)

buckets = collections.OrderedDict()
for c in unique:
    buckets.setdefault(c["species"], []).append(c)
selected = []
while len(selected) < TOTAL and any(buckets.values()):
    for species in list(buckets):
        if buckets[species] and len(selected) < TOTAL:
            selected.append(buckets[species].pop(0))

picked = {c["accession"] for c in selected}
by_accession = {r["accession"]: r for r in reports}
for accession in FORCE:
    if accession in picked:
        continue
    r = by_accession[accession]
    selected.append({
        "accession": accession, "genus": GENUS, "species": species_of(r),
        "organism": r["organism"]["organism_name"],
        "strain": (r["organism"].get("infraspecific_names") or {}).get("strain") or "",
        "level": r["assembly_info"].get("assembly_level"), "tier": "forced (BLAST hit)",
    })

print("filtered out:", dict(reasons))
print(f"eligible {len(unique)}, selected {len(selected)}")
print("tiers", dict(collections.Counter(c["tier"] for c in selected)),
      "levels", dict(collections.Counter(c["level"] for c in selected)))
print(collections.Counter(c["species"] for c in selected).most_common())
json.dump(selected, open(HERE / "selected.json", "w"), indent=1)
(HERE / "accessions.txt").write_text("".join(c["accession"] + "\n" for c in selected))
