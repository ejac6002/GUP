#!/usr/bin/env bash
# Pack the program for someone else. Leaves out genomes, BLAST volumes, old
# runs, and this machine's panel paths. Writes two release files:
#   dist/GUP-macOS.zip    Mac Install and the Mac app
#   dist/GUP-Windows.zip  Windows Install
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

# Drop the single combined archive from older runs of this script.
rm -f "$ROOT/dist/$NAME.zip"

write_zip() {
  local asset="$1"
  shift
  local packed="$DEST/packed"
  rm -rf "$packed"
  mkdir -p "$packed"
  rsync -a "$@" "$STAGE/" "$packed/$NAME/"
  rm -f "$ROOT/dist/$asset"
  (
    cd "$packed"
    zip -q -r -X "$ROOT/dist/$asset" "$NAME" -x '*.DS_Store'
  )
  echo "Wrote $ROOT/dist/$asset"
  du -sh "$ROOT/dist/$asset"
}

write_zip "GUP-macOS.zip" \
  --exclude 'Windows Install.bat' \
  --exclude 'packaging/windows/'

write_zip "GUP-Windows.zip" \
  --exclude 'Mac Install.app/' \
  --exclude 'Genomic Uniquity Pipeline.app/' \
  --exclude 'Install Genomic Uniquity Pipeline.app/' \
  --exclude 'packaging/mac/' \
  --exclude 'packaging/install_applet.applescript' \
  --exclude 'packaging/mac_launcher.c' \
  --exclude 'packaging/mac_launcher.applescript'

rm -rf "$DEST"
