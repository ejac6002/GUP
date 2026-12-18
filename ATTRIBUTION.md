# Attribution

Genomic Uniquity Pipeline (G.U.P.) is Evan Jacob's project
([evan.jacob@okstate.edu](mailto:evan.jacob@okstate.edu)). This note records
what was written for the project, which source blocks came from Cursor agent
sessions, and which outside programs the pipeline calls.

## Project code

The pipeline, desktop window, installers, configs, and tests were written for
this repository. Agent-written Python uses ordinary patterns: a stage runner,
subprocess wrappers, a JSON config, and terminal progress.

## Cursor agent sessions

Blocks written or rewritten in Cursor (Composer / Auto) are wrapped like this:

```text
# --- BEGIN AGENT-ADDED CODE ---
# --- END AGENT-ADDED CODE ---
```

An extended existing file uses `# --- BEGIN AGENT-MODIFIED` the same way.
A one-line typo or bugfix inside original code is left unmarked. Only a new
or rewritten block is wrapped.

Marked files:

| File | What the marked code does |
| --- | --- |
| `source/src/genomic_uniquity_pipeline/loading_bar.py` | Terminal progress bar. The bar style started from a snippet supplied in chat. `StickyLoadingBar`, the scroll region, and the runtime / CPU / memory readout were written for this project. Cursor positioning uses ordinary VT100/xterm controls. |
| `source/src/genomic_uniquity_pipeline/tool_output.py` | Live log of external-tool stdout and stderr (`tool_output.log`). |
| `source/src/genomic_uniquity_pipeline/pipeline.py` | Imports and stage logging that connect the progress bar to a run. |

`loading_bar.py` points back at this file.

## Programs installed separately

These stay third-party packages with their own licenses. G.U.P. shells out to
them; their source is not in this repo. Pinned versions for the Mac micromamba
env are in `DEPENDENCIES/01_environment.yml`. **Windows Install** downloads
Windows builds of Primer3, SeqKit, BLAST+, and NCBI Datasets into `tools/win64`.
GenMap has no Windows build, and that installer does not include skani.

| Program | What G.U.P. uses it for |
| --- | --- |
| BLAST+ | `blastn` off-target checks. `blastdbcmd` and `blastdb_aliastool` rebuild the panel-excluded alias. |
| Primer3 | `primer3_core` designs primer pairs. |
| SeqKit | Locates primers and scores amplicons. |
| GenMap | Mappability scores. Mac only. |
| NCBI Datasets | Panel downloads and the ANI identity check. |
| skani | Optional local ANI recheck (`identity_check.local_check`). Mac only. |

Python packages for the pipeline and the window are listed in `source/requirements.txt`
and install into `.venv`: matplotlib, scikit-learn, pytest, and PySide6.

## Left on the machine that built the panels

Genomes, panel lists, and the local BLAST database are gitignored. A GitHub
copy is the program, the starter config, and these notes. See `.gitignore`
and the README section **Data Layout**.
