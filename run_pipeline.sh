#!/usr/bin/env bash
# --- BEGIN AGENT-ADDED CODE ---
# macOS launcher: micromamba tools on PATH, then run the pipeline under a
# duty-cycle CPU cap (see genomic_uniquity_pipeline.cpu_limit).
#
# Examples:
#   ./run_pipeline.sh
#   ./run_pipeline.sh --open-results
#   ./run_pipeline.sh --show-tool-output
#   ./run_pipeline.sh --fresh              # rerun every stage, no panel-cache reuse
#   ./run_pipeline.sh path/to/config.json --open-results --show-tool-output
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
CONFIG="$ROOT/config/config.json"
EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --open-results|--no-open-results|--dry-run|--show-tool-output|--no-show-tool-output|--no-blast|--blast|--fresh)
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

export MAMBA_ROOT_PREFIX="${HOME}/micromamba"
PREFIX="${MAMBA_ROOT_PREFIX}/envs/genomic-uniquity-tools"

# Hard-ish CPU duty-cycle cap (percent of one core). Override with CPU_LIMIT_PERCENT.
CPU_LIMIT_PERCENT="${CPU_LIMIT_PERCENT:-95}"

export PATH="${PREFIX}/bin:${HOME}/.local/bin:${PATH}"
export DYLD_LIBRARY_PATH="${PREFIX}/lib:${DYLD_LIBRARY_PATH:-}"

if [[ ! -d "$PREFIX" ]]; then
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
need genmap
need primer3_core
need seqkit
need blastn

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  PY=python3
fi

cd "$ROOT"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PY" -m genomic_uniquity_pipeline.cpu_limit --limit "$CPU_LIMIT_PERCENT" -- \
  "$PY" -m genomic_uniquity_pipeline.pipeline --config "$CONFIG" ${EXTRA[@]+"${EXTRA[@]}"}
# --- END AGENT-ADDED CODE ---
