# Attribution and originality notes

This note covers code introduced or substantially rewritten during Cursor agent
sessions (Composer / Auto), separate from Evan Jacob's original pipeline prototype.

## Originality

Agent-authored Python/shell in this repo is **not copied from a proprietary
codebase**. It uses ordinary patterns (subprocess adapters, JSON config,
terminal ANSI progress).

## Credits / third-party

CLI tools (GenMap, Primer3, SeqKit, BLAST+) are installed via micromamba/bioconda
and remain third-party packages. Unique-region discovery (M.U.P.) is in-repo Python.

### Terminal progress bar (`loading_bar.py`)

- `StickyLoadingBar` (bottom-pinned bar, scroll region, runtime/CPU/mem) was
  written in-session. DEC scroll-region / cursor positioning are standard
  VT100/xterm terminal controls, not attributed to a single author.

## How agent code is marked in source

Look for:

```text
# --- BEGIN AGENT-ADDED CODE ---
# --- END AGENT-ADDED CODE ---
```

(or `# --- BEGIN AGENT-MODIFIED ...` where an existing file was extended).

Typo/bugfix inside your original lines are generally **not** wrapped; only
new or rewritten blocks are marked.
