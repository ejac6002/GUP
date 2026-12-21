#!/usr/bin/env bash
# Run every panel in source/config/runs/batch_manifest.json one after another.
# Reloads the manifest so panels prepared after the queue starts are still run.
# Each finished run appends tested primer pairs to source/data/training_data.tsv
# (kept local: configs have the shared pool off). Runs already marked complete are skipped,
# so the queue can be restarted.
#
# Usage:
#   source/src/queue_guppy_batch.sh
set -uo pipefail

SOURCE="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"
MANIFEST="$SOURCE/config/runs/batch_manifest.json"
PREP_LOG="$ROOT/output/prepare_batch.log"
LOG="$ROOT/output/guppy_batch_runs.log"
mkdir -p "$ROOT/output"
cd "$ROOT"
log() { echo "[$(date)] $*" | tee -a "$LOG"; }

attempted=""
already() {
  case " $attempted " in
    *" $1 "*) return 0 ;;
    *) return 1 ;;
  esac
}

prep_running() {
  pgrep -f "prepare_guppy_batch.py" >/dev/null 2>&1
}

prep_finished() {
  if prep_running; then
    return 1
  fi
  [[ -f "$MANIFEST" ]] && return 0
  grep -q '^bacteria:' "$PREP_LOG" 2>/dev/null
}

log "queue started"
while true; do
  if [[ -f "$MANIFEST" ]]; then
    configs=()
    while IFS= read -r config; do configs+=("$config"); done < <("$ROOT/.venv/bin/python" - <<'PY'
import json
from pathlib import Path
manifest = Path("source/config/runs/batch_manifest.json")
if manifest.exists():
    for run in json.loads(manifest.read_text())["runs"]:
        print(run["config"])
PY
)
    for config in "${configs[@]}"; do
      slug="$(basename "$config" .json)"
      status_file="$ROOT/output/guppy_panels/$slug/run_status.json"
      if grep -q '"complete"' "$status_file" 2>/dev/null; then
        if ! already "$slug"; then
          log "$slug: already complete, skipped"
          attempted="$attempted $slug"
        fi
        continue
      fi
      if already "$slug"; then
        continue
      fi
      log "$slug: running"
      "$SOURCE/run_pipeline.sh" "$ROOT/$config" --no-open-results --no-append-pool >"$ROOT/output/guppy_panels_$slug.log" 2>&1
      code=$?
      reason="$(tr -d '\n ' <"$status_file" 2>/dev/null || echo 'no run_status.json')"
      log "$slug: exit $code ($reason)"
      attempted="$attempted $slug"
      rm -rf "$ROOT/output/genmap_index_$slug"
    done
  fi
  if prep_finished && ! prep_running; then
    pending=0
    if [[ -f "$MANIFEST" ]]; then
      while IFS= read -r config; do
        slug="$(basename "$config" .json)"
        status_file="$ROOT/output/guppy_panels/$slug/run_status.json"
        if ! grep -q '"complete"' "$status_file" 2>/dev/null && ! already "$slug"; then
          pending=1
        fi
      done < <("$ROOT/.venv/bin/python" - <<'PY'
import json
from pathlib import Path
for run in json.loads(Path("source/config/runs/batch_manifest.json").read_text())["runs"]:
    print(run["config"])
PY
)
    fi
    if [[ "$pending" -eq 0 ]]; then
      break
    fi
  fi
  sleep 20
done
log "queue finished"
