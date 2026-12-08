#!/usr/bin/env bash
# Pack the program for someone else. Leaves out genomes, BLAST volumes, old
# runs, and this machine's panel paths. Writes dist/Genomic Uniquity Pipeline.zip.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
NAME="Genomic Uniquity Pipeline"
DEST="$(mktemp -d)"
STAGE="$DEST/$NAME"
mkdir -p "$STAGE" "$ROOT/dist"

rsync -a \
  --exclude '.git' \
  --exclude '.venv' \
  --exclude '.vscode' \
  --exclude '*.code-workspace' \
  --exclude 'output' \
  --exclude 'dist' \
  --exclude '__pycache__' \
  --exclude '.pytest_cache' \
  --exclude '.DS_Store' \
  --exclude '*.pyc' \
  --exclude '*.fna' \
  --exclude '*.fa' \
  --exclude '*.fasta' \
  --exclude '*.fna.gz' \
  --exclude '*.fa.gz' \
  --exclude '*.fasta.gz' \
  --exclude 'test_data/blast_database' \
  --exclude 'test_data/panel_records' \
  --exclude 'test_data/bydv' \
  --exclude 'test_data/wsmv' \
  --exclude 'test_data/zymoseptoria' \
  --exclude 'test_data/tmv' \
  --exclude '_download' \
  --exclude 'BYDV_PAV_individual_FASTA 2' \
  "$ROOT/" "$STAGE/"

PY="$ROOT/.venv/bin/python"
if [[ ! -x "$PY" ]]; then
  PY="$(command -v python3)"
fi
PYTHONDONTWRITEBYTECODE=1 "$PY" - "$STAGE" <<'PY'
import sys
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[1]) / "src"))
from genomic_uniquity_pipeline.app.config_form import default_config, save_config

save_config(Path(sys.argv[1]) / "config" / "config.json", default_config())
PY
find "$STAGE" -type d -name '__pycache__' -prune -exec rm -rf {} +

rm -f "$ROOT/dist/$NAME.zip"
(
  cd "$DEST"
  zip -q -r -X "$ROOT/dist/$NAME.zip" "$NAME" -x '*.DS_Store'
)
rm -rf "$DEST"
echo "Wrote $ROOT/dist/$NAME.zip"
du -sh "$ROOT/dist/$NAME.zip"
