#!/usr/bin/env bash
# Archive current pipeline results, then consolidate into TestDataArchive
# with YYYYMMDD_HHMMSS_<slug> folder names.
#
# Examples:
#   ./source/archive_results.sh
#   ./source/archive_results.sh --dry-run
#   ./source/archive_results.sh --config source/config/config.json --skip-current
set -euo pipefail

SOURCE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SOURCE/.." && pwd)"

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  PY=python3
fi

cd "$ROOT"
export PYTHONPATH="$SOURCE/src${PYTHONPATH:+:$PYTHONPATH}"
exec "$PY" -m genomic_uniquity_pipeline.testdata_archive "$@"
