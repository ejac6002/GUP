#!/usr/bin/env bash
# Run the prepared fungus, bacterium, and virus panels one after another.
# Each finished run appends tested primer pairs to source/data/training_data.tsv
# so the next run can refresh the boosted Guppy model.
#
# Usage:
#   source/src/queue_guppy_runs.sh
#   nohup source/src/queue_guppy_runs.sh >/dev/null 2>&1 &
set -uo pipefail

SOURCE="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"
MANIFEST="$SOURCE/config/runs/manifest.json"
LOG="$ROOT/output/guppy_panel_runs.log"
mkdir -p "$ROOT/output"
cd "$ROOT"
log() { echo "[$(date)] $*" | tee -a "$LOG"; }

if [[ ! -f "$MANIFEST" ]]; then
  echo "missing $MANIFEST; run source/src/prepare_guppy_runs.py first" >&2
  exit 1
fi

configs=()
while IFS= read -r config; do
  configs+=("$config")
done < <("$ROOT/.venv/bin/python" - <<'PY'
import json
from pathlib import Path
manifest = json.loads(Path("source/config/runs/manifest.json").read_text())
for run in manifest["runs"]:
    print(run["config"])
PY
)

for config in "${configs[@]}"; do
  path="$ROOT/$config"
  slug="$(basename "$config" .json)"
  if [[ ! -f "$path" ]]; then
    log "$slug: missing $path, skipped"
    continue
  fi
  log "$slug: running $config"
  if "$SOURCE/run_pipeline.sh" "$path" --no-open-results >>"$LOG" 2>&1; then
    status=0
  else
    status=$?
  fi
  run_status="$ROOT/output/guppy_panels/$slug/run_status.json"
  log "$slug: pipeline exited $status ($(tr -d '\n ' <"$run_status" 2>/dev/null || echo 'no run_status.json'))"
done
log "queue finished"
