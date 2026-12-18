#!/usr/bin/env bash
# macOS launcher for the desktop window. Puts the micromamba tools on PATH,
# then opens the app. The pipeline child, not this window, is CPU-capped.
#
#   ./source/run_app.sh
set -euo pipefail

SOURCE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"
export MAMBA_ROOT_PREFIX="${HOME}/micromamba"
PREFIX="${MAMBA_ROOT_PREFIX}/envs/genomic-uniquity-tools"

export PATH="${PREFIX}/bin:${HOME}/.local/bin:${PATH}"
export DYLD_LIBRARY_PATH="${PREFIX}/lib:${DYLD_LIBRARY_PATH:-}"

if [[ ! -d "$PREFIX" ]]; then
  echo "micromamba env missing: $PREFIX" >&2
  echo "The window will still open. GenMap, Primer3, SeqKit, and BLAST will not be on PATH." >&2
  echo "Create it with: micromamba create -y -n genomic-uniquity-tools -f DEPENDENCIES/01_environment.yml" >&2
fi

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  PY=python3
fi

cd "$ROOT"
export PYTHONPATH="$SOURCE/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PY" -m genomic_uniquity_pipeline.app
