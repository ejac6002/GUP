**G.U.P.**
**Genomic Uniquity Pipeline**

Panel-agnostic in-silico pipeline for discovering, scoring, and evaluating genome-specific marker regions and diagnostic primer candidates. Current test configs use bacterial panels (e.g. *Clavibacter*); the same workflow applies to viral or other nucleotide panels.

The main runnable path (`./run_pipeline.sh` → `pipeline.py`) coordinates **M.U.P.** (Marker Uniquity Probability), **GenMap**, **Primer3**, **SeqKit**, and **blastn** off-target checks.

Config and panels under this repo are for development/testing unless you deliberately point them at study data. Wet-lab validation is still required for any assay claims.

Evan Jacob  
[evan.jacob@okstate.edu](mailto:evan.jacob@okstate.edu)

## -- Architecture --

Core package: `genomic_uniquity_pipeline/`

1. `pipeline.py` — config-driven main workflow (M.U.P. → GenMap → filters → optional Guppy region pick → Primer3 → optional identity check → SeqKit panel tests → blastn-short on primers vs DB → gene labels → reports).
2. `legacy_pipeline.py` — shared Primer3 / SeqKit / evaluation / report helpers used by `pipeline.py` (no standalone CLI).
3. `kmer_uniqueness.py` — **M.U.P.** (Marker Uniquity Probability): canonical k-mers present in ≥`min_target_fraction` of targets and absent from neighbors.
4. `adapters.py` — wrappers for GenMap, blastn, and the GenMap interval index used for fast mappability lookups.
5. `models.py` — stable data contracts (markers, hits, etc.).
6. `scoring.py` — weighted, auditable marker ranking.
7. `ncbi.py` — downloads nucleotide FASTAs by NCBI accession for target/neighbor panels (Datasets for assemblies; Entrez efetch fallback for NC_* IDs) and caches them locally. It is not a BLAST database and does not run BLAST.
8. `identity_check.py` / `local_identity.py` — optional NCBI ANI taxonomy check before SeqKit scoring, plus a local skani recheck for genomes NCBI could not place. M.U.P. still walks the panel folders as given.
9. `gene_locus.py` — for passing amplicons, labels the product genic, intergenic, or mixed from the coordinate reference's NCBI GFF, and records how much of the amplicon sits inside a gene (`genomity`).
10. `guppy.py` / `training_log.py` — optional model that ranks unique regions by predicted pass chance before SeqKit. Training rows come from finished runs.
11. `app/` — PySide6 desktop window (`./run_app.sh`) over the same config and pipeline.
12. `loading_bar.py` / `cpu_limit.py` — sticky dual progress UI (step % + pipeline n/N, QUIT-on-Enter), duty-cycle cap used by `run_pipeline.sh`, and shared SeqKit/BLAST adaptive workers: a priority pair (`blast_priority_workers`, default 2) submits under `blast_priority_cpu_pause_percent` (95); extra workers only join when CPU is already below `blast_cpu_pause_percent` (85). If load stays high for `cpu_queue_after_seconds` (default 20), pools switch to queue mode (cap concurrency, hold jobs) instead of pause/resume-waiting; clear after `cpu_queue_recover_seconds` (default 3). SeqKit uses `workers`; BLAST uses `blast_workers`.
13. `testdata_archive.py` — consolidates runs into `TestDataArchive` with datetime folder names (see Quick Start).

Configuration: `config/config.json`. See **Configuration** below.

**Archiving (two mechanisms):**

- **Automatic (on a new pipeline run):** a non-empty prior `output_prefix` directory is moved to `archive_dir` as `run_NNN_(target name)/` (e.g. `run_001_cmichiganensis`). Optional `archive_label` sets the slug.
- **Manual study archive:** `./archive_results.sh` moves current + staged archives into `TestDataArchive/` as `YYYYMMDD_HHMMSS_(target name)/`, and copies the configured GenMap index into that run as `genmap_index/` (live index is left in place).

**Typical per-run outputs** under `output_prefix`: `results.html` (how-it-works flowchart, target/neighbor panel lists, results table + column index + color-coded annotated target map; click a `candidate_id` to jump to its marker), `results.json`, `results.tsv` (includes `mup_conservation_pct` and `mup_region_conservation_pct`, plus `seqkit_hit_species` / `blast_hit_species`: the top 3 species behind SeqKit neighbor hits and BLAST hits; passing rows also get `locus` and `genomity` when a GFF is available), `markers.json`, `presence_matrix.tsv`, `annotated_<target>.txt` (plain-text companion map), `region_selection.tsv` (how each tested region was chosen: Guppy, Primer3 penalty, novel, or random explore), plus intermediate M.U.P./GenMap/Primer3/BLAST/SeqKit artifacts.

**Primer pass (green)** requires:

1. `strict_sensitivity` at or above `filters.min_target_sensitivity` (exact primer match, 0 mismatches; 1.0 in the checked-in config),
2. zero SeqKit neighbor hits at the neighbor mismatch level,
3. no SeqKit test errors,
4. then `blastn-short` oligo hits against the configured BLAST DB(s) ≤ `filters.max_blast_hits` (pairs that fail the SeqKit panel gate skip BLAST). Set `"blast": {"enabled": false}` or pass `--no-blast` to skip DB BLAST entirely (SeqKit panel gate still applies; `blast_off_target_hits` is left null).

SeqKit samples a sparse mismatch ladder (`0`, midpoint, and max) per assembly rather than every integer in `0..max`, which keeps the pass gate intact while cutting amplicon jobs roughly in half for the default 3/4 mismatch settings.

Rows that only fail from SeqKit/test errors are yellow; sensitivity/specificity/BLAST fails are red (details are in the HTML index). `off_target_count` is SeqKit-vs-neighbors; `blast_off_target_hits` is broad-DB oligo BLAST.

Identical target/neighbor FASTA content can reuse M.U.P. + GenMap + Primer3 + SeqKit from the previous run and resume at BLAST (`reuse_unchanged_panels`, default true). Changing primer3/filter/scoring settings still reuses M.U.P./GenMap but re-runs design and SeqKit.

**M.U.P. (Marker Uniquity Probability):** unique-region discovery. Regions are stretches of canonical k-mers present in at least `uniqueness.min_target_fraction` of targets (code default 0.95; the checked-in config uses 0.75) and absent from all neighbors, walked on `coordinate_reference`. The SeqKit inclusivity gate is exact-match coverage against `filters.min_target_sensitivity`.

## -- Dependencies --

- Python 3.12+. Packages are listed in `requirements.txt`: `matplotlib`, `pytest`, `scikit-learn` (Guppy), and `PySide6` (desktop app). `numpy`, `scipy`, and `joblib` come in with scikit-learn.
- Command-line tools (this Mac setup uses **micromamba** env `genomic-uniquity-tools`; see `DEPENDENCIES/DEPENDENCIES.md`):
  - GenMap: `genmap`
  - Primer3: `primer3_core`
  - BLAST+: `blastn` (off-target checks); `blastdbcmd` / `blastdb_aliastool` to rebuild the panel-excluded alias
  - SeqKit: `seqkit`
  - NCBI Datasets: `datasets` (panel downloads and the ANI identity check)
  - skani: `skani` (optional local identity recheck; `identity_check.local_check`)

## -- Setup --

From the repo root, on this Mac:

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
export PATH="$HOME/.local/bin:$PATH"
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
micromamba create -y -n genomic-uniquity-tools -f DEPENDENCIES/01_environment.yml
```

`./run_pipeline.sh` and `./run_app.sh` put that micromamba env on `PATH` and use `.venv/bin/python` when it exists. The pipeline launcher also wraps the run in a CPU duty-cycle cap (`CPU_LIMIT_PERCENT`, default 95). Tool versions and the recreate command are in `DEPENDENCIES/DEPENDENCIES.md`.

On a Mac, `./install.sh` does that setup. It creates `.venv`, installs the tools into the `genomic-uniquity-tools` micromamba environment, and leaves `config/config.json` alone when its target or neighbor path already exists. Otherwise it writes a starter config with empty panels. `--desktop` adds a Desktop shortcut to `Genomic Uniquity Pipeline.app` (the app itself stays in the project folder). `--open` opens the app when the install finishes. `--no-desktop` and `--no-open` skip those questions.

To send the program to someone else without the genomes, BLAST volumes, or old runs:

```bash
packaging/make_install_zip.sh
```

That writes `dist/Genomic Uniquity Pipeline.zip`. They unzip it and double-click `Install Genomic Uniquity Pipeline`. The first time macOS opens a downloaded app it can say the developer is unidentified: right-click the installer, choose Open, and confirm. The installer asks before it adds a Desktop shortcut or opens the app.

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
./run_pipeline.sh --fresh
./run_pipeline.sh --dry-run
```

Uses `config/config.json` by default. Override with `./run_pipeline.sh path/to/config.json` or `./run_pipeline.sh --config path/to/config.json`.

- `--open-results` opens `results.html` in your default browser when the run finishes (or set `"open_results_in_browser": true` in config). `--no-open-results` keeps it closed. The run also prints a `file://…` link many terminals can Cmd/Ctrl-click.
- `--show-tool-output` opens a second Terminal.app window that live-tails `tool_output.log` (M.U.P. / GenMap / Primer3 / BLAST / SeqKit stdout+stderr) while the progress bar stays in the main window (or set `"show_tool_output": true` in config). `--no-show-tool-output` skips that window.
- `--no-blast` skips neighbor/broader DB oligo BLAST (same as `"blast.enabled": false`); `--blast` forces it on.
- `--fresh` reruns M.U.P., GenMap, Primer3, and SeqKit even when the panel FASTAs are unchanged (`reuse_unchanged_panels` is forced off).
- `--dry-run` checks the config and prints the stage plan, then stops before any stage runs.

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

## -- Desktop app --

```bash
./run_app.sh
```

This opens the PySide6 window (`python -m genomic_uniquity_pipeline.app`). It loads and saves the same JSON config the CLI uses. The form sets panels, assay and target name, M.U.P. and filter limits, Primer3 temperatures and product size, BLAST, the identity check, Guppy, and the CLI flags above.

**Start** runs the pipeline under the same CPU cap as `./run_pipeline.sh`. **Stop** ends that run. **Open results** opens `results.html` from the output folder. **Train Guppy** fits a model from the training TSV using this form's minimum sensitivity and maximum BLAST hits, and writes the model file. Stop the pipeline before training.

Hover any field for the same limits the window enforces. The checked-in config leaves BLAST, the identity check, and Guppy off; turn those on in the form or in `config/config.json` when you want them.

## -- Identity check and gene context --

The identity check is off in the checked-in config. M.U.P. still discovers regions from the FASTA folders as they stand. The check only changes which genomes count as targets, neighbors, or neither when SeqKit scores hits. Gene labels are written for every run whose coordinate reference file name contains an NCBI assembly accession.

`identity_check.enabled` asks NCBI Datasets for each assembly's ANI taxonomy check. NCBI fills that in for bacteria and archaea, and for budding yeasts (Saccharomycotina). Set `identity_check.target_species` to a genus (`Clavibacter`) or a binomial (`Clavibacter michiganensis`). A one-word genus matches every species in it, and `min_ani` is not applied to a genus target.

- A taxonomy check that is not OK is left out of scoring for a species target. A genus target still scores that genome by genus when the best match and the submitted species agree on genus.
- An OK genome whose best match is the target species, and whose ANI is at least `min_ani` (default 96) when the target is a species, is scored as a target. A lower ANI is left out.
- An OK genome whose best match is a different species is scored as a neighbor.
- An OK genome under NCBI's species ANI threshold is scored as its submitted species. NCBI accepts that name; the best match is only the nearest other species.
- A file with no accession in the name, or no NCBI report, keeps the folder it was placed in.

`identity_check.local_check.enabled` runs skani on genomes NCBI excluded or could not check, against NCBI-confirmed genomes already in the panel. A query is scored as that reference's species when ANI and aligned fraction clear `local_check.min_ani` and `local_check.min_align_fraction`. A species target also still has to clear `identity_check.min_ani` to count as a target. If skani is missing, the local check is skipped and the NCBI outcome stands.

The desktop app's identity checkbox reads that same report. NCBI chooses which assemblies to check: bacteria and archaea, plus budding yeasts at a 95% species cutoff. Other fungi, including Zymoseptoria, and viruses are not checked. Leave the checkbox off for those panels so every genome is scored in the folder you put it in. Virus panels here are nucleotide records, which this check does not look up.

Passing amplicons are also labeled from the coordinate reference. `gene_locus.py` downloads that assembly's NCBI GFF (cached) and sets `locus` to `genic`, `intergenic`, or `mixed`, with gene names when NCBI has them. `genomity` is the fraction of the amplicon that overlaps a gene. Rows that did not pass stay blank. The reference is `coordinate_reference` when set, otherwise the longest target. The accession is read from the FASTA file name (`GCF_` / `GCA_`).

## -- Guppy --

Guppy ranks unique regions by how likely a primer pair from that region is to pass, so SeqKit spends its time on the better candidates. With `guppy.enabled` false, regions are chosen by Primer3 penalty only. If the model file is missing or will not load, the run says so and falls back to that penalty order.

`resources.max_candidates` is how many regions are tested. With a model loaded:

- `guppy.penalty_slots` of those slots stay with Primer3's penalty ranking.
- The rest of the slots go to Guppy's highest predicted pass chance.
- `guppy.novel_slots` extra regions are added when their features sit outside the range the model was trained on.
- `guppy.explore_regions` extra regions are added at random. Set `guppy.explore_seed` to repeat the same draw; leave it null for a new draw each run.

The choice for each region is written to `region_selection.tsv` (`guppy`, `penalty`, `novel`, or `explore`).

`training_log.enabled` appends each tested pair to `training_log.path` after the run. Train from that TSV in the desktop app, or from the command line:

```bash
.venv/bin/python -m genomic_uniquity_pipeline.guppy groups path/to/training.tsv
.venv/bin/python -m genomic_uniquity_pipeline.guppy train path/to/training.tsv \
  --out path/to/guppy.joblib \
  --config config/config.json
```

`groups` lists design fingerprints already in the log. `train` cross-validates, compares the model with the Primer3-penalty baseline, and saves a `.joblib` bundle. `--config` relabels rows against that file's `min_target_sensitivity` and `max_blast_hits`. `--model` is `logistic` (default), `boosted`, or `two_head`. Point `guppy.model` at the saved file and set `guppy.enabled` to true.

To log runs that finished before the training log was on:

```bash
.venv/bin/python -m genomic_uniquity_pipeline.training_log backfill output/some_run \
  --out path/to/training.tsv
```

Already-logged runs are skipped.

## -- Configuration --

`config/config.json` is the checked-in example. The desktop app reads and writes the same keys. Empty `targets` and `neighbors` must be filled with panel folders (or `{"accessions": ["GCF_…"]}` objects, which `ncbi.py` downloads into the local cache) before a real run.

| Key | What it controls |
| --- | --- |
| `targets`, `neighbors` | Panel folders, FASTA paths, or accession downloads |
| `output_prefix`, `archive_dir`, `archive_label` | Run folder, where the previous run is moved, and the archive slug |
| `coordinate_reference` | Target FASTA used for marker coordinates, the annotated map, and gene names. Blank uses the longest target |
| `marker_type`, `assay` | Recorded on the report (`species_specific` or `genus_specific`; `qpcr` asks Primer3 for a probe) |
| `mappability` | GenMap k, errors, index folder, and how many target genomes are indexed (`target_index_genomes`) |
| `uniqueness` | M.U.P. k, `min_target_fraction`, `min_region_length` |
| `filters` | Marker length and GC, mappability floor, `max_blast_hits`, `min_target_sensitivity`, `max_scored_target_contigs` (0 scores every target) |
| `primer3` | Primer Tm, probe Tm, product size, pairs per region, flank around the unique region, `min_site_conservation` |
| `blast` | `enabled`, database paths, and `blastn-short` cutoffs. `exclude_target` is stored here and acted on by the desktop app |
| `scoring` | Weights for the auditable marker score |
| `resources` | Threads, SeqKit/BLAST workers, CPU pause thresholds, mismatch allowances, `max_candidates` |
| `identity_check` | NCBI ANI scoring and the optional skani recheck. Off in the checked-in config |
| `training_log` | Append this run to a TSV. Off until `enabled` is true and `path` is set |
| `guppy` | Model path and how many slots stay with penalty, novelty, or random exploration. Off until `enabled` is true and `model` is a file |
| `reuse_unchanged_panels` | Reuse M.U.P., GenMap, Primer3, and SeqKit when the panel FASTAs are unchanged |
| `open_results_in_browser`, `show_tool_output` | Same as the matching CLI flags |

Checking **Exclude this target from the database** in the desktop app rebuilds `plant_pathogen_excl_panel` from `plant_pathogen_full` before the run, dropping the panel FASTAs and sequences whose titles name `identity_check.target_species`. The database field has to be that excluded alias, with the full database beside it. A command-line run does not rebuild the alias; use `DEPENDENCIES/rebuild_blast_excl_panel.sh` after a panel change.

## -- Tests --

```bash
.venv/bin/python -m pytest
```

`pytest.ini` collects `tests/`. The suites mock the external tools. The live skani check in `tests/test_local_identity.py` runs only when `skani` and the panel FASTAs it names are on this machine. The window tests import PySide6 and skip when it is not installed.


