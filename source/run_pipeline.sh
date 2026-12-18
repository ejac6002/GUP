#!/usr/bin/env bash
# --- BEGIN AGENT-ADDED CODE ---
# macOS launcher: micromamba tools on PATH, then run the pipeline.
#
# Examples:
#   ./source/run_pipeline.sh
#   ./source/run_pipeline.sh --open-results
#   ./source/run_pipeline.sh --show-tool-output
#   ./source/run_pipeline.sh --fresh              # rerun every stage, no panel-cache reuse
#   ./source/run_pipeline.sh --clear-cache        # delete downloads and indexes a later run can rebuild
#   ./source/run_pipeline.sh --clear-cache --dry-run
#   ./source/run_pipeline.sh --no-append-pool     # keep this run's training rows local
#   ./source/run_pipeline.sh --append-pool        # upload this run's training rows without asking
#   ./source/run_pipeline.sh path/to/config.json --open-results --show-tool-output
set -euo pipefail

SOURCE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"
CONFIG="$SOURCE/config/config.json"
EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --open-results|--no-open-results|--dry-run|--show-tool-output|--no-show-tool-output|--no-blast|--blast|--fresh|--append-pool|--no-append-pool|--clear-cache)
      EXTRA+=("$1")
      shift
      ;;
    --config)
      CONFIG="$2"
      shift 2
      ;;
    *.json)
      CONFIG="$1"
      shift
      ;;
    *)
      EXTRA+=("$1")
      shift
      ;;
  esac
done

CLEAR_CACHE=0
for arg in ${EXTRA[@]+"${EXTRA[@]}"}; do
  if [[ "$arg" == --clear-cache ]]; then
    CLEAR_CACHE=1
  fi
done

export MAMBA_ROOT_PREFIX="${HOME}/micromamba"
PREFIX="${MAMBA_ROOT_PREFIX}/envs/genomic-uniquity-tools"

export PATH="${PREFIX}/bin:${HOME}/.local/bin:${PATH}"
export DYLD_LIBRARY_PATH="${PREFIX}/lib:${DYLD_LIBRARY_PATH:-}"

if [[ "$CLEAR_CACHE" -eq 0 && ! -d "$PREFIX" ]]; then
  echo "micromamba env missing: $PREFIX" >&2
  echo "Create it with: micromamba create -y -n genomic-uniquity-tools -f DEPENDENCIES/01_environment.yml" >&2
  exit 1
fi

need() {
  if ! command -v "$1" >/dev/null 2>&1; then
    echo "ERROR: missing required tool '$1' on PATH" >&2
    echo "Install via: micromamba create -y -n genomic-uniquity-tools -f DEPENDENCIES/01_environment.yml" >&2
    exit 1
  fi
}
if [[ "$CLEAR_CACHE" -eq 0 ]]; then
  need genmap
  need primer3_core
  need seqkit
  need blastn
fi

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  PY=python3
fi

cd "$ROOT"
export PYTHONPATH="$SOURCE/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PY" -m genomic_uniquity_pipeline.pipeline --config "$CONFIG" ${EXTRA[@]+"${EXTRA[@]}"}
# --- END AGENT-ADDED CODE ---
