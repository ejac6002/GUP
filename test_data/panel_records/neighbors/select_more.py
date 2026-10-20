"""Round 2: up to 250 more Rathayibacter/Curtobacterium neighbors not picked in round 1.

Tier 1 = round-1 filters; tier 2 relaxes CheckM (genus complete-genome median
-10 completeness / +6 contamination) and accepts an Inconclusive/Failed NCBI
taxonomy check when the best ANI match is still the same genus.
"""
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

round1 = json.load(open(HERE / "selected_round1.json"))
round1_keys = {c["accession"].split("_")[1] for c in round1}
taken_bs = {c["biosample"] for c in round1}
taken_strain = {(c["species"], re.sub(r"[^a-z0-9]", "", c["strain"].lower())) for c in round1}

reasons = collections.Counter()
medians = {}
for g in GENERA:
    done = [(r.get("checkm_info") or {}) for r in by_pair.values()
            if r["organism"]["organism_name"].startswith(g)
            and r["assembly_info"].get("assembly_level") == "Complete Genome"
            and (r.get("checkm_info") or {}).get("completeness") is not None]
    medians[g] = (statistics.median(c["completeness"] for c in done),
                  statistics.median(c.get("contamination") or 0 for c in done))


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
for key, r in by_pair.items():
    if key in round1_keys:
        continue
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
    med_comp, med_cont = medians[genus]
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
genus_len = collections.defaultdict(list)
for c in [*candidates, *round1]:
    species_len[c["species"]].append(c["length"])
    genus_len[c["genus"]].append(c["length"])
kept = []
for c in candidates:
    use_species = not c["species"].endswith(" sp.") and len(species_len[c["species"]]) >= 3
    pool = species_len[c["species"]] if use_species else genus_len[c["genus"]]
    median = statistics.median(pool)
    if abs(c["length"] - median) > (0.20 if use_species else 0.30) * median:
        reasons["genome length outlier"] += 1; continue
    kept.append(c)


def score(c):
    return (-c["tier"], c["level_rank"], round(c["completeness"] - 5 * c["contamination"], 1),
            c["refseq"], math.log10(max(c["n50"], 1)), -c["contigs"])


kept.sort(key=score, reverse=True)
unique = []
for c in kept:
    strain_key = (c["species"], re.sub(r"[^a-z0-9]", "", c["strain"].lower()))
    if c["biosample"] in taken_bs or (strain_key[1] and strain_key in taken_strain):
        reasons["duplicate BioSample/strain (incl. round 1)"] += 1; continue
    taken_bs.add(c["biosample"]); taken_strain.add(strain_key); unique.append(c)

selected = unique[:TOTAL]
print("filtered out:", dict(reasons))
print(f"eligible {len(unique)}, selected {len(selected)}")
for g in GENERA:
    sel = [c for c in selected if c["genus"] == g]
    print(g, len(sel), "tiers", dict(collections.Counter(c["tier"] for c in sel)),
          "levels", dict(collections.Counter(c["level"] for c in sel)))
    print("  ", collections.Counter(c["species"] for c in sel).most_common())
json.dump(selected, open(HERE / "selected_round2.json", "w"), indent=1)
(HERE / "accessions_round2.txt").write_text("".join(c["accession"] + "\n" for c in selected))
