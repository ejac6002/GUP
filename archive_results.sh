#!/usr/bin/env bash
# Archive current pipeline results, then consolidate into TestDataArchive
# with YYYYMMDD_HHMMSS_<slug> folder names.
#
# Examples:
#   ./archive_results.sh
#   ./archive_results.sh --dry-run
#   ./archive_results.sh --config config/config.json --skip-current
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  PY=python3
fi

cd "$ROOT"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PY" -m genomic_uniquity_pipeline.testdata_archive "$@"
