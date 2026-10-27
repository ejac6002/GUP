**G.U.P.**
**Genomic Uniquity Pipeline**

Panel-agnostic in-silico pipeline for discovering, scoring, and evaluating genome-specific marker regions and diagnostic primer candidates. Current test configs use bacterial panels (e.g. *Clavibacter*); the same workflow applies to viral or other nucleotide panels.

The main runnable path (`./run_pipeline.sh` → `pipeline.py`) coordinates **M.U.P.** (Marker Uniquity Probability), **GenMap**, **Primer3**, **SeqKit**, and **blastn** off-target checks.

Config and panels under this repo are for development/testing unless you deliberately point them at study data. Wet-lab validation is still required for any assay claims.

Evan Jacob  9186887819
[evan.jacob@okstate.edu](mailto:evan.jacob@okstate.edu)

## -- Architecture --

Core package: `genomic_uniquity_pipeline/`

1. `pipeline.py` — config-driven main workflow (M.U.P. → GenMap → filters/ranking → Primer3 → SeqKit panel tests → blastn-short on primers vs DB → reports).
2. `legacy_pipeline.py` — shared Primer3 / SeqKit / evaluation / report helpers used by `pipeline.py` (no standalone CLI).
3. `kmer_uniqueness.py` — **M.U.P.** (Marker Uniquity Probability): canonical k-mers present in ≥`min_target_fraction` of targets and absent from neighbors.
4. `adapters.py` — wrappers for GenMap, blastn, and the GenMap interval index used for fast mappability lookups.
5. `models.py` — stable data contracts (markers, hits, etc.).
6. `scoring.py` — weighted, auditable marker ranking.
7. `ncbi.py` — downloads nucleotide FASTAs by NCBI accession for target/neighbor panels (Datasets for assemblies; Entrez efetch fallback for NC_* IDs) and caches them locally. It is not a BLAST database and does not run BLAST.
8. `loading_bar.py` / `cpu_limit.py` — sticky dual progress UI (step % + pipeline n/N, QUIT-on-Enter), duty-cycle cap used by `run_pipeline.sh`, and shared SeqKit/BLAST adaptive workers: a priority pair (`blast_priority_workers`, default 2) submits under `blast_priority_cpu_pause_percent` (95); extra workers only join when CPU is already below `blast_cpu_pause_percent` (85). If load stays high for `cpu_queue_after_seconds` (default 20), pools switch to queue mode (cap concurrency, hold jobs) instead of pause/resume-waiting; clear after `cpu_queue_recover_seconds` (default 3). SeqKit uses `workers`; BLAST uses `blast_workers`.
9. `testdata_archive.py` — consolidates runs into `TestDataArchive` with datetime folder names (see Quick Start).

Configuration: `config/config.json` (panels, filters, scoring, BLAST DBs, resources).

**Archiving (two mechanisms):**

- **Automatic (on a new pipeline run):** a non-empty prior `output_prefix` directory is moved to `archive_dir` as `run_NNN_(target name)/` (e.g. `run_001_cmichiganensis`). Optional `archive_label` sets the slug.
- **Manual study archive:** `./archive_results.sh` moves current + staged archives into `TestDataArchive/` as `YYYYMMDD_HHMMSS_(target name)/`, and copies the configured GenMap index into that run as `genmap_index/` (live index is left in place).

**Typical per-run outputs** under `output_prefix`: `results.html` (how-it-works flowchart, target/neighbor panel lists, results table + column index + color-coded annotated target map; click a `candidate_id` to jump to its marker), `results.json`, `results.tsv` (includes `mup_conservation_pct` and `mup_region_conservation_pct`, plus `seqkit_hit_species` / `blast_hit_species`: the top 3 species behind SeqKit neighbor hits and BLAST hits), `markers.json`, `presence_matrix.tsv`, `annotated_<target>.txt` (plain-text companion map), plus intermediate M.U.P./GenMap/Primer3/BLAST/SeqKit artifacts.

**Primer pass (green)** requires:
1. full target coverage at the configured tolerant SeqKit mismatch level,
2. zero SeqKit neighbor hits at the neighbor mismatch level,
3. no SeqKit test errors,
4. then `blastn-short` oligo hits against the configured BLAST DB(s) ≤ `filters.max_blast_hits` (pairs that fail the SeqKit panel gate skip BLAST). Set `"blast": {"enabled": false}` or pass `--no-blast` to skip DB BLAST entirely (SeqKit panel gate still applies; `blast_off_target_hits` is left null).

SeqKit samples a sparse mismatch ladder (`0`, midpoint, and max) per assembly rather than every integer in `0..max`, which keeps the pass gate intact while cutting amplicon jobs roughly in half for the default 3/4 mismatch settings.

Rows that only fail from SeqKit/test errors are yellow; sensitivity/specificity/BLAST fails are red (details are in the HTML index). `off_target_count` is SeqKit-vs-neighbors; `blast_off_target_hits` is broad-DB oligo BLAST.

Identical target/neighbor FASTA content can reuse M.U.P. + GenMap + Primer3 + SeqKit from the previous run and resume at BLAST (`reuse_unchanged_panels`, default true). Changing primer3/filter/scoring settings still reuses M.U.P./GenMap but re-runs design and SeqKit.

**M.U.P. (Marker Uniquity Probability):** unique-region discovery (`"uniqueness": {"k": 31, "min_target_fraction": 0.95}`). Regions are stretches of canonical k-mers present in ≥95% of targets and absent from all neighbors, walked on `coordinate_reference`. SeqKit pass requires the full target panel.

## -- Dependencies --

- Python 3.12+ (`matplotlib`, `pytest`) — see `requirements.txt`
- Command-line tools (this Mac setup uses **micromamba** env `genomic-uniquity-tools`; see `DEPENDENCIES/DEPENDENCIES.md`):
  - GenMap: `genmap`
  - Primer3: `primer3_core`
  - BLAST+: `blastn` (off-target checks); `blastdbcmd` / `blastdb_aliastool` to rebuild the panel-excluded alias
  - SeqKit: `seqkit`
  - NCBI Datasets: `datasets` (panel downloads)

## -- Data Layout --

```
test_data/
  target_genome/      target FASTAs + _manifest.tsv
  neighbor_genomes/   neighbor FASTAs + _manifest.tsv
  blast_database/     broad off-target DB (see its README.md)
    plant_pathogen_full.nal         alias over volumes/
    plant_pathogen_excl_panel.nal   full DB minus panel/Clavibacter accessions (used by config)
    volumes/                        BLAST volume files
    excl_panel/                     keep list (.txt/.bsl), exclude lists, rebuild.log
    build_records/                  manifests + accession lists from the original DB builds
  panel_records/                  how the panels were selected, swapped, and trimmed
    targets/  neighbors/  parked/   NCBI reports, selection scripts, removal records
    make_manifests.py               regenerates both _manifest.tsv files
```

The pipeline only reads `.fa` / `.fna` / `.fasta` files directly inside each panel folder, so `_manifest.tsv` and other metadata never affect runs or the panel cache fingerprint.

After changing either panel, regenerate the manifests and the panel-excluded BLAST alias:

```bash
.venv/bin/python test_data/panel_records/make_manifests.py
DEPENDENCIES/rebuild_blast_excl_panel.sh
```



## -- Quick Start --

From the repo root:

```bash
./run_pipeline.sh
./run_pipeline.sh --open-results
./run_pipeline.sh --show-tool-output
./run_pipeline.sh --no-blast
```

Uses `config/config.json` by default. Override with `./run_pipeline.sh path/to/config.json`.  
`--open-results` opens `results.html` in your default browser when the run finishes (or set `"open_results_in_browser": true` in config). The run also prints a `file://…` link many terminals can Cmd/Ctrl-click.  
`--show-tool-output` opens a second Terminal.app window that live-tails `tool_output.log` (M.U.P. / GenMap / Primer3 / BLAST / SeqKit stdout+stderr) while the progress bar stays in the main window (or set `"show_tool_output": true` in config).
`--no-blast` skips neighbor/broader DB oligo BLAST (same as `"blast.enabled": false`); `--blast` forces it on.
Open `results.html` under the configured `output_prefix` in a browser.

Archive current results into `TestDataArchive` as `YYYYMMDD_HHMMSS_<slug>/` (includes a **copy** of the configured GenMap index under `genmap_index/`):

```bash
./archive_results.sh --dry-run
./archive_results.sh
```

If a run was archived before GenMap copies were added:

```bash
./archive_results.sh --backfill-genmap
```



