#!/usr/bin/env bash
# Install Genomic Uniquity Pipeline on a Mac: Python, GenMap, Primer3, SeqKit,
# and BLAST. Genomes, BLAST volumes, and old runs are not downloaded.
#
#   Mac Install
#   Mac Install --desktop --open
#   Mac Install --gui
#
# A double-click of the Install app runs this script with --gui. REPO_URL is
# used only when this file is run by itself, outside a project folder.
set -euo pipefail

REPO_URL="https://github.com/ejac6002/GUP.git"

GUI=0
DESKTOP=""
OPEN_APP=""
ARGS=("$@")

fail() {
  printf '%s\n' "$1" >&2
  exit 1
}

usage() {
  cat <<'EOF'
Usage: Mac Install [--gui] [--desktop | --no-desktop] [--open | --no-open]

  --gui          Ask with windows instead of the terminal.
  --desktop      Put a shortcut on the Desktop.
  --no-desktop   Do not put a shortcut on the Desktop.
  --open         Open Genomic Uniquity Pipeline when the install finishes.
  --no-open      Do not open the app.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --gui) GUI=1 ;;
    --desktop) DESKTOP=yes ;;
    --no-desktop) DESKTOP=no ;;
    --open) OPEN_APP=yes ;;
    --no-open) OPEN_APP=no ;;
    -h|--help) usage; exit 0 ;;
    *) fail "Unknown option: $1

How to fix it: Double-click Mac Install again." ;;
  esac
  shift
done

if [[ "$(uname -s)" != "Darwin" ]]; then
  fail "This installer is for a Mac.

How to fix it: Run it on macOS. The window and the tool setup are built for a Mac."
fi

clone_and_reexec() {
  if [[ -z "$REPO_URL" ]]; then
    fail "This installer does not know where to download the program.

How to fix it: Open a copy of the project and double-click Mac Install."
  fi
  local dest="${HOME}/GenomicUniquityPipeline"
  if [[ -d "$dest/.git" ]]; then
    git -C "$dest" pull --ff-only
  else
    git clone "$REPO_URL" "$dest"
  fi
  exec /bin/bash "$dest/source/packaging/mac/install.sh" "${ARGS[@]}"
}

SOURCE="${BASH_SOURCE[0]:-}"
if [[ -z "$SOURCE" || "$SOURCE" == "bash" || "$SOURCE" == "-" ]]; then
  clone_and_reexec
fi
ROOT="$(cd "$(dirname "$SOURCE")" && pwd)"
while [[ ! -f "$ROOT/README.md" || ! -d "$ROOT/source/config" ]]; do
  parent="$(cd "$ROOT/.." && pwd)"
  if [[ "$parent" == "$ROOT" ]]; then
    clone_and_reexec
  fi
  ROOT="$parent"
done

cd "$ROOT"
export PYTHONPATH="$ROOT/source/src${PYTHONPATH:+:$PYTHONPATH}"

gui_yes() {
  local answer
  answer="$(osascript - "$1" <<'APPLESCRIPT'
on run argv
	try
		display dialog (item 1 of argv) buttons {"No", "Yes"} default button "Yes" with title "Genomic Uniquity Pipeline"
		return button returned of result
	on error
		return "No"
	end try
end run
APPLESCRIPT
)"
  [[ "$answer" == "Yes" ]]
}

tty_yes() {
  local answer
  if [[ ! -r /dev/tty ]]; then
    return 1
  fi
  read -r -p "$1 [y/N] " answer </dev/tty || true
  [[ "$answer" == [Yy] || "$answer" == [Yy][Ee][Ss] ]]
}

want() {
  local choice="$1"
  local prompt="$2"
  case "$choice" in
    yes) return 0 ;;
    no) return 1 ;;
  esac
  if [[ "$GUI" == 1 ]]; then
    gui_yes "$prompt"
    return
  fi
  if [[ -r /dev/tty ]]; then
    tty_yes "$prompt"
    return
  fi
  printf '%s\n' "Skipped. $prompt" "double-click Mac Install again if you want a Desktop shortcut or the app opened to do that step."
  return 1
}

echo "Installing Python libraries..."
if ! python3 -m venv "$ROOT/.venv"; then
  fail "Python could not create the program's library folder.

How to fix it: Install Python 3 from python.org, then run this installer again."
fi
if ! "$ROOT/.venv/bin/pip" install -r "$ROOT/source/requirements.txt"; then
  fail "The Python libraries did not install.

How to fix it: Check the network connection, then double-click Mac Install again."
fi
SITE="$("$ROOT/.venv/bin/python" -c 'import site; print(site.getsitepackages()[0])')"
printf '%s\n' "$ROOT/source/src" > "$SITE/gup_src.pth"

export MAMBA_ROOT_PREFIX="${HOME}/micromamba"
export PATH="${HOME}/.local/bin:${PATH}"
mkdir -p "${HOME}/.local/bin" "$MAMBA_ROOT_PREFIX"

if ! command -v micromamba >/dev/null 2>&1; then
  echo "Installing micromamba..."
  arch_name="$(uname -m)"
  case "$arch_name" in
    arm64) mamba_arch="osx-arm64" ;;
    x86_64) mamba_arch="osx-64" ;;
    *) fail "This Mac processor (${arch_name}) is not one the tool installer supports.

How to fix it: Use an Apple silicon or Intel Mac, then run this installer again." ;;
  esac
  tmp="$(mktemp -d)"
  if ! curl -fsSL "https://micro.mamba.pm/api/micromamba/${mamba_arch}/latest" | tar -xj -C "$tmp" bin/micromamba; then
    rm -rf "$tmp"
    fail "micromamba did not download.

How to fix it: Check the network connection, then double-click Mac Install again."
  fi
  mv "$tmp/bin/micromamba" "${HOME}/.local/bin/micromamba"
  chmod +x "${HOME}/.local/bin/micromamba"
  rm -rf "$tmp"
fi

TOOLS="${MAMBA_ROOT_PREFIX}/envs/genomic-uniquity-tools"
if [[ ! -d "$TOOLS" ]]; then
  echo "Installing GenMap, Primer3, SeqKit, and BLAST..."
  if ! micromamba create -y -n genomic-uniquity-tools -f "$ROOT/DEPENDENCIES/01_environment.yml"; then
    fail "The bioinformatics tools did not install.

How to fix it: Check the network connection, then double-click Mac Install again. The tool list is DEPENDENCIES/01_environment.yml."
  fi
fi

export PATH="${TOOLS}/bin:${HOME}/.local/bin:${PATH}"

show_tool() {
  local name="$1"
  shift
  if ! command -v "$name" >/dev/null 2>&1; then
    fail "The ${name} program is not available.

How to fix it: Double-click Mac Install again so the tools environment can be created. If it is still missing, install it from DEPENDENCIES/01_environment.yml."
  fi
  local line row
  line="$("$name" "$@" 2>&1 || true)"
  row=""
  while IFS= read -r row; do
    if [[ -n "${row//[[:space:]]/}" ]]; then
      break
    fi
    row=""
  done <<< "$line"
  printf '%s: %s\n' "$name" "$row"
}

show_tool genmap --help
show_tool primer3_core -h
show_tool seqkit version
show_tool blastn -version
show_tool datasets --version

"$ROOT/.venv/bin/python" - <<'PY'
from pathlib import Path

from genomic_uniquity_pipeline.app.config_form import default_config, load_config, save_config

path = Path("source/config/config.json")

def panel_ready(value) -> bool:
    if isinstance(value, dict) and value.get("accessions"):
        return True
    items = value if isinstance(value, list) else [value]
    for item in items:
        text = str(item or "").strip()
        if text and Path(text).expanduser().exists():
            return True
    return False

if path.is_file():
    current = load_config(path)
    if panel_ready(current.get("targets")) or panel_ready(current.get("neighbors")):
        raise SystemExit(0)
path.parent.mkdir(parents=True, exist_ok=True)
save_config(path, default_config())
print("Wrote a starter config with empty target and neighbor panels.")
PY

add_desktop_alias() {
  local app="$ROOT/Genomic Uniquity Pipeline.app"
  if [[ ! -d "$app" ]]; then
    fail "The app was not found in the project folder.

How to fix it: Keep Genomic Uniquity Pipeline.app in the project folder, then double-click Mac Install again."
  fi
  osascript - "$app" <<'APPLESCRIPT'
on run argv
	set appPath to item 1 of argv
	tell application "Finder"
		set desktopFolder to path to desktop folder
		set linkName to "Genomic Uniquity Pipeline"
		try
			delete (item linkName of desktopFolder)
		end try
		set targetFile to POSIX file appPath as alias
		make new alias file at desktopFolder to targetFile with properties {name:linkName}
	end tell
end run
APPLESCRIPT
  echo "Desktop shortcut: Genomic Uniquity Pipeline"
}

open_pipeline() {
  if pgrep -f "genomic_uniquity_pipeline.app" >/dev/null 2>&1; then
    echo "Genomic Uniquity Pipeline is already open."
    if [[ "$GUI" == 1 ]]; then
      osascript -e 'display dialog "Genomic Uniquity Pipeline is already open." buttons {"OK"} default button "OK" with title "Genomic Uniquity Pipeline"' >/dev/null || true
    fi
    return
  fi
  open "$ROOT/Genomic Uniquity Pipeline.app"
}

if want "$DESKTOP" "Add a shortcut to the Desktop?"; then
  add_desktop_alias
fi
if want "$OPEN_APP" "Open Genomic Uniquity Pipeline now?"; then
  open_pipeline
fi

echo "Install finished. Start the app with ./source/run_app.sh"
