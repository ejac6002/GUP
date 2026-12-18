# External Tools #

The pipeline uses command-line bioinformatics tools. Unique-region discovery
(**M.U.P.**) is pure Python.

## This machine (macOS Apple Silicon)

The tools are installed with **micromamba** in:

- micromamba binary: `~/.local/bin/micromamba`
- environment: `~/micromamba/envs/genomic-uniquity-tools`

### Installed via micromamba

- BLAST+ 2.17.0: `blastn`, `blastdbcmd`, `blastdb_aliastool`
- GenMap 1.3.0: `genmap`
- Primer3 2.6.1: `primer3_core`
- SeqKit 2.13.0: `seqkit`
- NCBI Datasets CLI: `datasets` (panel downloads and identity checks)
- Git: pull and contribute the Guppy training pool

### Recreate / update the micromamba environment

```bash
export PATH="$HOME/.local/bin:$PATH"
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
micromamba create -y -n genomic-uniquity-tools -f DEPENDENCIES/01_environment.yml
```

### Verify tools

```bash
export PATH="$HOME/micromamba/envs/genomic-uniquity-tools/bin:$HOME/.local/bin:$PATH"
blastn -version
genmap --help | head
primer3_core -h | head
seqkit version
```

### Run the pipeline

```bash
./source/run_pipeline.sh source/config/config.json
```

Or:

```bash
export PATH="$HOME/micromamba/envs/genomic-uniquity-tools/bin:$PATH"
PYTHONPATH=source/src .venv/bin/python -m genomic_uniquity_pipeline.pipeline --config source/config/config.json
```

Results: open `output/.../results.html` in a browser.

## Windows

Double-click `Windows Install.bat` in the project folder. It downloads Windows builds into `tools/win64`:

- Primer3 2.6.1 (`primer3_core`, `oligotm`, `ntthal`)
- SeqKit 2.13.0
- BLAST+ 2.17.0
- NCBI Datasets

GenMap does not work on Windows: there is no Windows build, so this installer does not download it and a Windows run skips mappability even if the config asks for it. skani is not in this install either. Open **Genomic Uniquity Pipeline** from the Start menu. That starts the window and puts `tools/win64` on `PATH`. The README install steps say the same thing.

## BLAST database

`DEPENDENCIES/rebuild_blast_excl_panel.sh` rebuilds the panel-exclusion alias
the pipeline BLASTs against. It expects the database at
`test_data/blast_database/`. That database is not in this checkout. When the
script runs, it writes `test_data/blast_database/README.md`. The desktop app
passes the panel folders and database path from the form. With no paths set,
the script still looks for `test_data/target_genome` and
`test_data/neighbor_genomes`.
