#!/usr/bin/env bash
# Rebuild plant_pathogen_excl_panel: BLAST alias of plant_pathogen_full with
# every target/neighbor-panel accession removed, plus every sequence whose
# title names the target taxon (config identity_check.target_species, e.g.
# "Clavibacter"), so target-taxon genomes outside the panel are not counted
# as off-target BLAST hits.
#
# Does not rewrite the underlying volume binaries — creates a seqidlist alias
# so blastn searches the full plant-pathogen set minus the current panels.
#
# Usage (from repo root or anywhere):
#   DEPENDENCIES/rebuild_blast_excl_panel.sh
#   EXCLUDE_TAXON="" DEPENDENCIES/rebuild_blast_excl_panel.sh   # panel accessions only
#
# Then set config blast.broader_db to:
#   test_data/blast_database/plant_pathogen_excl_panel
set -euo pipefail

export PATH="${HOME}/micromamba/envs/genomic-uniquity-tools/bin:${PATH}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BLAST="$ROOT/test_data/blast_database"
SRC_DB="$BLAST/plant_pathogen_full"
OUT_DB="$BLAST/plant_pathogen_excl_panel"
TARGET="$ROOT/test_data/target_genome"
NEIGH="$ROOT/test_data/neighbor_genomes"
WORK="$BLAST/excl_panel"
KEEP="$WORK/keep_accessions.txt"
KEEP_BSL="$WORK/keep_accessions.bsl"
EXCLUDE="$WORK/panel_exclude_accessions.txt"
TAXON_EXCLUDE="$WORK/taxon_exclude_accessions.tsv"
LOG="$WORK/rebuild.log"
mkdir -p "$WORK"
RAW_TITLES="$(mktemp -t blast_titles)"
trap 'rm -f "$RAW_TITLES"' EXIT
if [[ -z "${EXCLUDE_TAXON+set}" ]]; then
  EXCLUDE_TAXON="$("$ROOT/.venv/bin/python" -c '
import json, sys
cfg = json.load(open(sys.argv[1]))
print(((cfg.get("identity_check") or {}).get("target_species") or "").strip())
' "$ROOT/config/config.json")"
fi

need() { command -v "$1" >/dev/null || { echo "ERROR: missing $1" >&2; exit 1; }; }
need blastdbcmd
need blastdb_aliastool

if [[ ! -f "${SRC_DB}.nal" && ! -f "${SRC_DB}.nin" && ! -f "${SRC_DB}.00.nin" ]]; then
  echo "ERROR: source DB not found at $SRC_DB" >&2
  exit 1
fi

exec > >(tee "$LOG") 2>&1
echo "=== rebuild plant_pathogen_excl_panel $(date) ==="

echo "Dumping accessions and titles from $SRC_DB ..."
blastdbcmd -db "$SRC_DB" -entry all -outfmt $'%a\t%t' -out "$RAW_TITLES"
echo "raw accessions: $(wc -l < "$RAW_TITLES" | tr -d ' ')"

echo "Building keep list (exclude target + neighbor panel accessions; taxon: ${EXCLUDE_TAXON:-none})..."
"$ROOT/.venv/bin/python" - <<'PY' "$ROOT" "$RAW_TITLES" "$KEEP" "$EXCLUDE" "$TARGET" "$NEIGH" "$TAXON_EXCLUDE" "$EXCLUDE_TAXON"
from pathlib import Path
import re
import sys

root, titles_path, keep_path, excl_path, target_dir, neigh_dir, taxon_path = map(Path, sys.argv[1:8])
taxon = sys.argv[8].strip()
ACC = re.compile(r"([A-Z]{1,2}_[A-Z0-9]+\.\d+)")


def panel_accessions(folder: Path) -> set[str]:
    ids: set[str] = set()
    if not folder.is_dir():
        return ids
    for path in folder.iterdir():
        if path.suffix.lower() not in {".fa", ".fna", ".fasta"}:
            continue
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.startswith(">"):
                    continue
                m = ACC.search(line)
                if m:
                    ids.add(m.group(1))
                else:
                    tok = line[1:].split()[0].split("|")[0]
                    if tok:
                        ids.add(tok)
    return ids


panel = panel_accessions(target_dir) | panel_accessions(neigh_dir)
taxon_re = re.compile(rf"\b{re.escape(taxon)}\b", re.IGNORECASE) if taxon else None
db_accs: list[str] = []
taxon_hits: dict[str, str] = {}
with titles_path.open(encoding="utf-8", errors="replace") as fh:
    for line in fh:
        acc, _, title = line.rstrip("\n").partition("\t")
        if not acc:
            continue
        db_accs.append(acc)
        if taxon_re is not None and taxon_re.search(title):
            taxon_hits[acc] = title
overlap = sorted(set(db_accs) & panel)
drop = panel | set(taxon_hits)
keep = [a for a in db_accs if a not in drop]
excl_path.write_text("\n".join(overlap) + ("\n" if overlap else ""), encoding="utf-8")
taxon_path.write_text(
    "accession\ttitle\n" + "".join(f"{a}\t{t}\n" for a, t in sorted(taxon_hits.items())),
    encoding="utf-8",
)
keep_path.write_text("\n".join(keep) + "\n", encoding="utf-8")
print(
    f"panel={len(panel)} db={len(db_accs)} panel_overlap={len(overlap)} "
    f"taxon_matches={len(taxon_hits)} taxon_not_in_panel={len(set(taxon_hits) - panel)} "
    f"keep={len(keep)}"
)
PY

echo "Creating alias $OUT_DB ..."
rm -f "${OUT_DB}.nal" "${OUT_DB}.nin" "${OUT_DB}.nhr" "${OUT_DB}.nsq" "$KEEP_BSL" 2>/dev/null || true

blastdb_aliastool \
  -seqid_file_in "$KEEP" \
  -seqid_db "$SRC_DB" \
  -seqid_dbtype nucl \
  -seqid_file_out "$KEEP_BSL" \
  -seqid_title "plant_pathogen_excl_panel" || true

blastdb_aliastool \
  -db "$SRC_DB" \
  -dbtype nucl \
  -title "bacterial_plant_pathogen_excl_target_neighbor_panel" \
  -seqidlist "$KEEP" \
  -out "$OUT_DB"

echo "blastdbcmd -info:"
blastdbcmd -db "$OUT_DB" -info

# Spot-check: first excluded accession (if any) must be missing
if [[ -s "$EXCLUDE" ]]; then
  sample="$(head -1 "$EXCLUDE")"
  echo "Spot-check excluded accession $sample (expect Entry not found):"
  if blastdbcmd -db "$OUT_DB" -entry "$sample" -outfmt %a 2>/dev/null; then
    echo "ERROR: excluded accession still present in alias" >&2
    exit 1
  else
    echo "OK — excluded"
  fi
fi
if [[ -n "$EXCLUDE_TAXON" ]]; then
  remaining="$(blastdbcmd -db "$OUT_DB" -entry all -outfmt %t | grep -ic -w -- "$EXCLUDE_TAXON" || true)"
  echo "Sequences titled '$EXCLUDE_TAXON' left in alias: $remaining (expect 0)"
  if [[ "$remaining" != "0" ]]; then
    echo "ERROR: $EXCLUDE_TAXON sequences still present in alias" >&2
    exit 1
  fi
fi

cat > "$BLAST/README.md" <<'EOF'
# Bacterial plant-pathogen BLAST database

| Path | What it is |
|---|---|
| `plant_pathogen_excl_panel.nal` | **Used by config** (`blast.broader_db`). Alias of `plant_pathogen_full` minus every target/neighbor panel accession and every sequence titled with the target taxon. |
| `plant_pathogen_full.nal` | Alias over all seven volume sets (~12k RefSeq plant-pathogen genomes, 365 pathogens filed under renamed genera, plus 1,861 Microbacteriaceae background genomes). Contains the target taxon; don't BLAST against it directly. |
| `volumes/ncbi_seqs_fixed.*` | Original 5k-genome set, rebuilt with `-parse_seqids`. |
| `volumes/ncbi_seqs_remaining.*` | The remaining ~11,900 genomes. |
| `volumes/ncbi_seqs_microbacteriaceae.*` | Plantibacter, Microcella, Herbiconiux, Cryobacterium and Microbacterium isolates (see `build_records/select_microbacteriaceae.py`). |
| `volumes/ncbi_seqs_agromyces_frigoribacterium.*` | The 100 Agromyces and 59 Frigoribacterium genomes moved out of the panels after their target runs (see `build_records/move_panel_genera_to_blast.py`). |
| `volumes/ncbi_seqs_microbacteriaceae_extra.*` | 214 isolates from Agreia, Subtercola, Frondihabitans, Leucobacter and 18 small genera close to Clavibacter (`select_microbacteriaceae.py --name microbacteriaceae_extra`). |
| `volumes/ncbi_seqs_microbacteriaceae_soil.*` | 74 soil/plant isolates from Agrococcus, Mycetocola and Okibacterium (`select_microbacteriaceae.py --name microbacteriaceae_soil --foreign-ani-min 90`). |
| `volumes/ncbi_seqs_pathogen_renamed_taxa.*` | 365 RefSeq pathogens missed by the original build because NCBI files them under new names: Rhodococcoides (incl. R. fascians), Paracidovorax (A. citrulli/avenae), Martinezella rhizogenes, the Pseudomonas corrugata group, extra phytoplasmas, Robbsia, Herbaspirillum rubrisubalbicans, Xylophilus ampelinus (added 2026-11-05). |
| `excl_panel/` | Keep/exclude lists and log written by the rebuild script (`taxon_exclude_accessions.tsv` lists the taxon-titled sequences removed). |
| `build_records/` | Accession lists and manifests from the original database build. |

Rebuild the exclusion alias after adding or removing target/neighbor FASTAs:

    DEPENDENCIES/rebuild_blast_excl_panel.sh
EOF

echo "=== done $(date) ==="
echo "Set blast.broader_db -> $OUT_DB"
