#!/usr/bin/env bash
# Pack the program for someone else. Leaves out test_data/ (genomes, the NCBI
# cache, accession lists, and BLAST volumes), old runs, and editor files.
# Writes two release files:
#   dist/GUP-macOS.zip    Mac Install and the Mac app
#   dist/GUP-Windows.zip  Windows Install
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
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
  --exclude 'test_data/' \
  "$ROOT/" "$STAGE/"

PY="$ROOT/.venv/bin/python"
if [[ ! -x "$PY" ]]; then
  PY="$(command -v python3)"
fi
PYTHONDONTWRITEBYTECODE=1 "$PY" - "$STAGE" <<'PY'
import sys
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[1]) / "source" / "src"))
from genomic_uniquity_pipeline.app.config_form import default_config, save_config

save_config(Path(sys.argv[1]) / "source" / "config" / "config.json", default_config())
root = Path(sys.argv[1])
for folder in (
    "test_data/TESTDATA/targets",
    "test_data/TESTDATA/neighbors",
    "output/TESTDATA",
    "output/archive",
    "output/genmap_index",
):
    (root / folder).mkdir(parents=True, exist_ok=True)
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
  --exclude 'source/packaging/windows/'

write_zip "GUP-Windows.zip" \
  --exclude 'Mac Install.app/' \
  --exclude 'Genomic Uniquity Pipeline.app/' \
  --exclude 'Install Genomic Uniquity Pipeline.app/' \
  --exclude 'source/packaging/mac/' \
  --exclude 'source/packaging/install_applet.applescript' \
  --exclude 'source/packaging/mac_launcher.c' \
  --exclude 'source/packaging/mac_launcher.applescript'

mac_list="$(unzip -l "$ROOT/dist/GUP-macOS.zip")"
case "$mac_list" in
  *"Windows Install"*)
    echo "GUP-macOS.zip contains the Windows installer." >&2
    exit 1
    ;;
esac
case "$mac_list" in
  *"Mac Install.app/"*) ;;
  *)
    echo "GUP-macOS.zip is missing Mac Install." >&2
    exit 1
    ;;
esac
case "$mac_list" in
  *"test_data/TESTDATA/targets/"*|*"test_data/TESTDATA/targets"*) ;;
  *)
    echo "GUP-macOS.zip is missing test_data/TESTDATA." >&2
    exit 1
    ;;
esac
case "$mac_list" in
  *"output/TESTDATA/"*|*"output/TESTDATA"*) ;;
  *)
    echo "GUP-macOS.zip is missing output/TESTDATA." >&2
    exit 1
    ;;
esac
case "$mac_list" in
  *"test_data/clavibacter"*|*"output/clavibacter"*)
    echo "GUP-macOS.zip still names a folder clavibacter." >&2
    exit 1
    ;;
esac

rm -rf "$DEST"
