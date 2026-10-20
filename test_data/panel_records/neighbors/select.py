import collections
import json
import math
import re
import statistics
from pathlib import Path

GENERA = ("Rathayibacter", "Curtobacterium")
TOTAL = 250
LEVEL = {"Complete Genome": 3, "Chromosome": 2, "Scaffold": 1, "Contig": 0}
HERE = Path(__file__).parent

reports = [json.loads(line) for line in open(HERE / "reports.jsonl")]
by_pair: dict[str, dict] = {}
for r in reports:
    key = r["accession"].split("_")[1]
    if key not in by_pair or r["accession"].startswith("GCF"):
        by_pair[key] = r

reasons = collections.Counter()

# CheckM marker sets are calibrated differently per genus (Curtobacterium complete
# genomes score ~92% / ~7%), so thresholds are relative to each genus's complete genomes.
checkm_bounds = {}
for g in GENERA:
    done = [(r.get("checkm_info") or {}) for r in by_pair.values()
            if r["organism"]["organism_name"].startswith(g)
            and r["assembly_info"].get("assembly_level") == "Complete Genome"
            and (r.get("checkm_info") or {}).get("completeness") is not None]
    comp = statistics.median(c["completeness"] for c in done)
    cont = statistics.median(c.get("contamination") or 0 for c in done)
    checkm_bounds[g] = (comp - 3, cont + 3)
print("CheckM bounds (min completeness, max contamination):", checkm_bounds)


def species_of(r):
    ani = r.get("average_nucleotide_identity") or {}
    status = str(ani.get("match_status") or "")
    best = (ani.get("best_ani_match") or {}).get("organism_name") or ""
    if status in {"species_match", "subspecies_match", "derived_species_match"} and best:
        return " ".join(best.split()[:2])
    submitted = ani.get("submitted_species") or r["organism"]["organism_name"]
    words = submitted.split()
    return " ".join(words[:2]) if len(words) > 1 and words[1] != "sp." else f"{words[0]} sp."


candidates = []
for r in by_pair.values():
    ai = r["assembly_info"]
    ani = r.get("average_nucleotide_identity") or {}
    ck = r.get("checkm_info") or {}
    st = r.get("assembly_stats") or {}
    genus = r["organism"]["organism_name"].split()[0]
    package = (ai.get("biosample") or {}).get("package") or ""
    if genus not in GENERA:
        reasons["not a named-genus isolate (uncultured)"] += 1; continue
    if package.startswith("MIMAG"):
        reasons["metagenome-assembled"] += 1; continue
    if (ai.get("atypical") or {}).get("is_atypical"):
        reasons["NCBI atypical"] += 1; continue
    if ai.get("assembly_status") != "current":
        reasons["not current"] += 1; continue
    if ani.get("taxonomy_check_status") != "OK":
        reasons[f"ANI {ani.get('taxonomy_check_status')}"] += 1; continue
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
    min_comp, max_cont = checkm_bounds[genus]
    if completeness < min_comp or contamination > max_cont:
        reasons["CheckM worse than genus complete genomes"] += 1; continue
    n50 = int(st.get("contig_n50") or 0)
    if n50 < 10_000:
        reasons["contig N50 < 10 kb"] += 1; continue
    candidates.append({
        "accession": r["accession"], "genus": genus, "species": species,
        "organism": r["organism"]["organism_name"],
        "strain": (r["organism"].get("infraspecific_names") or {}).get("strain")
        or (ai.get("biosample") or {}).get("strain") or "",
        "biosample": (ai.get("biosample") or {}).get("accession"),
        "level": ai.get("assembly_level"), "level_rank": level,
        "completeness": completeness, "contamination": contamination,
        "n50": n50, "contigs": int(st.get("number_of_contigs") or 0),
        "length": int(st.get("total_sequence_length") or 0),
        "assembly_name": ai.get("assembly_name"),
        "refseq": r["accession"].startswith("GCF"),
    })

medians = collections.defaultdict(list)
for c in candidates:
    medians[c["species"]].append(c["length"])
genus_medians = collections.defaultdict(list)
for c in candidates:
    genus_medians[c["genus"]].append(c["length"])
kept = []
for c in candidates:
    pool = medians[c["species"]] if not c["species"].endswith(" sp.") and len(medians[c["species"]]) >= 3 \
        else genus_medians[c["genus"]]
    tolerance = 0.20 if pool is medians[c["species"]] else 0.30
    median = statistics.median(pool)
    if abs(c["length"] - median) > tolerance * median:
        reasons["genome length outlier"] += 1; continue
    kept.append(c)


def score(c):
    return (c["level_rank"], round(c["completeness"] - 5 * c["contamination"], 1),
            c["refseq"], math.log10(max(c["n50"], 1)), -c["contigs"])


kept.sort(key=score, reverse=True)
seen_bs, seen_strain, unique = set(), set(), []
for c in kept:
    strain_key = (c["species"], re.sub(r"[^a-z0-9]", "", c["strain"].lower()))
    if c["biosample"] in seen_bs or (strain_key[1] and strain_key in seen_strain):
        reasons["duplicate BioSample/strain"] += 1; continue
    seen_bs.add(c["biosample"]); seen_strain.add(strain_key); unique.append(c)


def round_robin(pool, n):
    buckets = collections.OrderedDict()
    for c in pool:
        buckets.setdefault(c["species"], []).append(c)
    picked = []
    while len(picked) < n and any(buckets.values()):
        for species in list(buckets):
            if buckets[species] and len(picked) < n:
                picked.append(buckets[species].pop(0))
    return picked


eligible = {g: [c for c in unique if c["genus"] == g] for g in GENERA}
quota = {g: min(len(eligible[g]), TOTAL // len(GENERA)) for g in GENERA}
spare = TOTAL - sum(quota.values())
for g in GENERA:
    extra = min(spare, len(eligible[g]) - quota[g]); quota[g] += extra; spare -= extra
selected = [c for g in GENERA for c in round_robin(eligible[g], quota[g])]

print("filtered out:", dict(reasons))
for g in GENERA:
    print(g, "eligible", len(eligible[g]), "selected", quota[g])
    print("  ", collections.Counter(c["species"] for c in selected if c["genus"] == g).most_common())
    print("  levels", collections.Counter(c["level"] for c in selected if c["genus"] == g))
json.dump(selected, open(HERE / "selected.json", "w"), indent=1)
