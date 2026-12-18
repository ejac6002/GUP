#!/usr/bin/env bash
# Run the pipeline for several target genera back to back. For each genus:
# swap it into target_genome/, rebuild the panel-excluded BLAST alias, then run
# with source/config/<genus>.json. A failed run is logged and the queue moves on.
#
# This calls test_data/panel_records/swap_target_genus.py and source/config/<genus>.json.
# Neither is in this repository, so the queue cannot run from a fresh checkout.
#
# Usage (from anywhere):
#   source/src/queue_genus_runs.sh Agromyces Frigoribacterium
#   nohup source/src/queue_genus_runs.sh Agromyces Frigoribacterium >/dev/null 2>&1 &
set -uo pipefail

SOURCE="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"
LOG="$ROOT/output/queued_runs.log"
mkdir -p "$ROOT/output"
log() { echo "[$(date)] $*" | tee -a "$LOG"; }

for genus in "$@"; do
  config="$SOURCE/config/$(echo "$genus" | tr '[:upper:]' '[:lower:]').json"
  if [[ ! -f "$config" ]]; then
    log "$genus: missing $config, skipped"
    continue
  fi
  log "$genus: swapping target panel"
  if ! "$ROOT/.venv/bin/python" "$ROOT/test_data/panel_records/swap_target_genus.py" "$genus" >>"$LOG" 2>&1; then
    log "$genus: panel swap failed, skipped"
    continue
  fi
  log "$genus: rebuilding BLAST exclusion alias"
  if ! EXCLUDE_TAXON="$genus" "$ROOT/DEPENDENCIES/rebuild_blast_excl_panel.sh" >>"$LOG" 2>&1; then
    log "$genus: BLAST rebuild failed, skipped"
    continue
  fi
  log "$genus: running pipeline with $config"
  "$SOURCE/run_pipeline.sh" "$config" --no-open-results </dev/null >>"$LOG" 2>&1
  status=$?
  run_status="$ROOT/output/$(basename "$config" .json)/run_status.json"
  log "$genus: pipeline exited $status ($(tr -d '\n ' <"$run_status" 2>/dev/null || echo 'no run_status.json'))"
done
log "queue finished"
