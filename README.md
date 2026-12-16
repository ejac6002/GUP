**G.U.P.**
**Genomic Uniquity Pipeline**

## -- Install --

Download the zip for your computer from the [latest release](https://github.com/ejac6002/GUP/releases/latest). Unzip it, then run the installer in that folder.

**Mac**

1. Download [GUP-macOS.zip](https://github.com/ejac6002/GUP/releases/latest/download/GUP-macOS.zip).
2. Unzip it.
3. Right-click **Mac Install**, choose **Open**, and confirm. The first time, macOS may say the developer is unidentified.
4. When the install finishes, open **Genomic Uniquity Pipeline**.

**Windows**

1. Download [GUP-Windows.zip](https://github.com/ejac6002/GUP/releases/latest/download/GUP-Windows.zip).
2. Unzip it.
3. Double-click **Windows Install**.
4. When the install finishes, open **Genomic Uniquity Pipeline** from the Start menu.

GenMap does not work on Windows. There is no Windows build of it, so that installer does not include it, and a Windows run will not score mappability. Primer design still runs. M.U.P. still removes sequence that occurs in a neighbor.

In-silico pipeline that finds sequence present in a target panel and absent from a neighbor panel, then designs and tests diagnostic primers on that sequence. The same stages run for bacteria, fungi, and viruses. `./run_pipeline.sh` and the desktop app (`./run_app.sh`) both run this sequence from `config/config.json`.

Config and panels under this repo are for development/testing unless you deliberately point them at study data. Wet-lab validation is still required for any assay claims.

Evan Jacob  
[evan.jacob@okstate.edu](mailto:evan.jacob@okstate.edu)

## -- The process --

A run reads the config, resolves the target and neighbor FASTAs, and then walks the stages below. Only `.fa`, `.fna`, and `.fasta` files directly inside each panel folder are read. `coordinate_reference` must be the file name of one genome in the target folder; a blank value uses the longest target. Coordinates, the annotated map, and gene names all come from that genome.

**Before the stages.** If `identity_check.enabled` is on, NCBI's assembly ANI report can move a genome from the target folder to the neighbor scoring set, or the other way, or leave it out of scoring. M.U.P. still scans the folders as you placed them. The identity check applies to bacterial, archaeal, and budding-yeast assemblies whose file names contain `GCA_` or `GCF_`. Virus nucleotide records are left in the folder you put them in. A target with more contigs than `filters.max_scored_target_contigs` is still used by M.U.P. and is left out of the SeqKit hit counts. `0` scores every target. A previous non-empty output folder is moved to `archive_dir` as `run_NNN_<archive_label>/` before the new run writes anything.

1. **Stage the panels.** Each panel FASTA is copied into `output_prefix/targets` and `output_prefix/neighbors`. Headers must be unique across both panels. When BLAST is on, the run stops if a configured BLAST database already contains a sequence from either panel.

2. **M.U.P. (Marker Uniquity Probability).** Walks the coordinate reference one k-mer at a time (`uniqueness.k`). A k-mer is accepted when its canonical form (the forward word and its reverse complement collapse to one key) is present in at least `uniqueness.min_target_fraction` of the targets and in none of the neighbors. Accepted k-mers that sit next to each other become one region. `uniqueness.max_gap` is how many rejected k-mer starts may fall between two accepted starts and still stay in the same region. A rejected start that occurs in a neighbor ends the region, so neighbor sequence is not pulled into the marker. A region shorter than `uniqueness.min_region_length` is dropped. One accepted k-mer is exactly `k` bases long, so a region cannot be shorter than `k`. This stage writes `unique_regions.fasta`.

3. **Recover coordinates.** Reads those regions back onto the coordinate reference and records the contig, start, and end of each one.

4. **Record conservation.** For each base, stores the share of targets that carry the best k-mer covering that base, and which bases are covered by a k-mer that also occurs in a neighbor. Primer3 uses both of those records in step 8.

5. **GenMap.** Skipped when `mappability.enabled` is false. M.U.P. has already removed neighbor sequence; this stage only scores how cleanly each region maps. GenMap indexes the coordinate reference plus the neighbors. `mappability.neighbor_index_genomes_per_species` can keep only a few neighbors per species in that index. It then maps the reference and writes a mean mappability score on each region (`mappability.k`, `mappability.e`). When `mappability.target_index_genomes` is greater than 1, a second index of the largest target genomes lowers that score where the region is repeated inside the species. The region keeps the lower of the two scores. Windows always skips this stage: there is no Windows build of GenMap, so the Windows installer does not include it and a Windows run cannot turn it on.

6. **k-mer evidence.** Also skipped when GenMap is off. Splits each region into the GenMap k-mers and records each one's mappability. That table is the evidence behind the region score.

7. **Filter and rank.** Keeps a region whose length is between `filters.min_length` and `filters.max_length` and whose GC is inside `filters.gc_range`. When GenMap ran, the mean mappability must also be at least `filters.mappability_threshold`. The keepers are ranked with the weights in `scoring`. `markers.json` lists every region M.U.P. found, including the ones this step dropped. If every region is dropped, the run stops and names the filters that emptied the list.

8. **Primer3.** Builds one template per remaining region. For a `qpcr` assay the template is the unique region plus `primer3.template_flank` bases on each side, and the probe has to sit inside the unique region. The primers may sit in the flanks. No oligo may cover a base that is in fewer than `primer3.min_site_conservation` of the targets, or a base whose covering k-mer occurs in a neighbor. The product size is the amplicon from the start of the forward primer through the end of the reverse primer (`primer3.product_range`). Primer3 returns up to `primer3.num_return` pairs per region. The templates are split across one `primer3_core` process per worker, up to `resources.workers`, and the pairs are merged back in the original template order. Up to `resources.max_candidates` regions go forward. With Guppy off, those slots are the regions with the lowest Primer3 penalty. With Guppy on, the slot split is described under **Guppy** below. A second set of pairs is built on words the length of the shortest primer that are in every target and in no neighbor. The sequence between those two words may differ. Those pairs are added even when their penalty is worse than the regions already chosen. This stage writes `filtered_regions.fasta` and `region_selection.tsv`.

9. **SeqKit.** Locates each chosen pair in every scored target and every neighbor. A target counts when both primers match exactly and form a product. The sequence around the primers can differ, and the product does not have to match the designed length. `strict_sensitivity` is that count divided by every scored target. A target that does not contain both primers did not amplify and counts as a miss. `tolerant_sensitivity` allows `resources.target_mismatches` and is reported only; it does not decide a pass. A pair clears this stage when `strict_sensitivity` is at least `filters.min_target_sensitivity`, no neighbor produces an amplicon at `resources.neighbor_mismatches`, and no test reported an error. SeqKit samples a mismatch ladder of `0`, the midpoint, and the maximum, rather than every integer in between. The results table keeps the best pair for each region. This stage writes `presence_matrix.tsv`. `off_target_count` is the neighbor amplicon count from this stage. `seqkit_hit_species` names the species behind those neighbor hits.

10. **BLAST.** Runs only for pairs that cleared SeqKit. `blastn-short` searches the primers (and the probe, when `blast.include_probe` is true) against `blast.neighbor_db` and `blast.broader_db`. A pair fails when the hit count is above `filters.max_blast_hits`. When `blast.enabled` is false, this stage is skipped and `blast_off_target_hits` is left empty. `blast_hit_species` names the species behind the hits that were counted.

11. **Reports.** For each pair that passed, looks up the coordinate reference's NCBI GFF when the file name contains `GCF_` or `GCA_`, and sets `locus` to genic, intergenic, or mixed. `genomity` is the fraction of the amplicon that overlaps a gene. Pairs that did not pass leave both blank. Writes `results.html`, `results.json`, `results.tsv`, the annotated target map, and `stage_timings.json`. In the HTML table a green row cleared every gate that was turned on, a yellow row failed because a SeqKit test errored, and a red row missed the sensitivity, neighbor, or BLAST gate.

When `reuse_unchanged_panels` is true and the target and neighbor FASTA content is unchanged, a later run can skip M.U.P. through SeqKit and resume at BLAST. Changing primer, filter, or scoring settings still reuses M.U.P. and GenMap, then designs and tests again. `--fresh` turns that reuse off.

## -- Architecture --

Core package: `src/genomic_uniquity_pipeline/`

1. `pipeline.py` — runs the stages in **The process**, in that order.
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
12. `loading_bar.py` / `cpu_limit.py` — sticky dual progress UI (step % + pipeline n/N, QUIT-on-Enter) and the worker count. SeqKit and Primer3 use `workers`; BLAST uses `blast_workers`. When `workers`, `blast_workers`, or `threads` is left out, the run uses one per processor.
13. `testdata_archive.py` — consolidates runs into `TestDataArchive` with datetime folder names (see Quick Start).

Configuration: `config/config.json`. See **Configuration** below.

**Archiving (two mechanisms):**

- **Automatic (on a new pipeline run):** a non-empty prior `output_prefix` directory is moved to `archive_dir` as `run_NNN_(target name)/` (e.g. `run_001_cmichiganensis`). Optional `archive_label` sets the slug.
- **Manual study archive:** `./archive_results.sh` moves current + staged archives into `TestDataArchive/` as `YYYYMMDD_HHMMSS_(target name)/`, and copies the configured GenMap index into that run as `genmap_index/` (live index is left in place).

**Typical per-run outputs** under `output_prefix`: `results.html` (how-it-works flowchart, target/neighbor panel lists, results table + column index + color-coded annotated target map; click a `candidate_id` to jump to its marker), `results.json`, `results.tsv` (includes `mup_conservation_pct` and `mup_region_conservation_pct`; passing rows also get `locus` and `genomity` when a GFF is available), `markers.json`, `presence_matrix.tsv`, `annotated_<target>.txt` (plain-text companion map), `region_selection.tsv`, plus the intermediate files from each stage.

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

`./run_pipeline.sh` and `./run_app.sh` put that micromamba env on `PATH` and use `.venv/bin/python` when it exists. Tool versions and the recreate command are in `DEPENDENCIES/DEPENDENCIES.md`.

**Mac Install** creates `.venv`, installs the tools into the `genomic-uniquity-tools` micromamba environment, and leaves `config/config.json` alone when its target or neighbor path already exists. Otherwise it writes a starter config with empty panels. It asks before adding a Desktop shortcut or opening the app. The app itself stays in the project folder.

To send the program to someone else without the genomes, BLAST volumes, or old runs:

```bash
packaging/make_install_zip.sh
```

That writes two files in `dist/`:

- `GUP-macOS.zip`. They unzip it and double-click `Mac Install`. The first time macOS opens a downloaded app it can say the developer is unidentified: right-click the installer, choose Open, and confirm. The installer asks before it adds a Desktop shortcut or opens the app.
- `GUP-Windows.zip`. They unzip it and double-click `Windows Install`.

Attach both files to one GitHub release. Each file is its own download:

- https://github.com/ejac6002/GUP/releases/latest/download/GUP-macOS.zip
- https://github.com/ejac6002/GUP/releases/latest/download/GUP-Windows.zip

GitHub also lists a source snapshot on that release. That snapshot is the repository, not an installer.

On Windows, **Windows Install** installs Python if needed, then Primer3, SeqKit, BLAST, and NCBI Datasets, and adds a Start menu shortcut. It does not install GenMap. The Windows window has no **Run GenMap** checkbox and no GenMap index fields. A Windows run skips GenMap and the k-mer evidence stage even when `mappability.enabled` is true and even when the command line passes `--genmap`. Length and GC still filter regions. The mappability score stays blank, and that weight is left out of the rank. Primer3 does not read a GenMap score. On a Mac, the Mac installer installs GenMap and the window can turn it on.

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

This opens the PySide6 window (`python -m genomic_uniquity_pipeline.app`). It loads and saves the same JSON config the CLI uses. The form sets panels, assay and target name, M.U.P. and filter limits, Primer3 temperatures and product size, BLAST, and the CLI flags. Each section has an **Advanced** block, closed until you open it, for the identity check, GenMap index, max gap, oligo lengths, flank, site conservation, mismatch allowances, Guppy slots, and the BLAST cutoffs. The Windows window leaves out **Run GenMap** and the GenMap index fields, because GenMap cannot run there. Scoring weights, worker counts, and the archive folder stay in the JSON file. Leave a worker count out and the run uses one worker per processor.

**Start** runs the pipeline. **Stop** ends that run. **Open results** opens `results.html` from the output folder. **Train Guppy** fits a model from the training TSV using this form's minimum sensitivity and maximum BLAST hits, and writes the model file. Stop the pipeline before training.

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
PYTHONPATH=src .venv/bin/python -m genomic_uniquity_pipeline.guppy groups path/to/training.tsv
PYTHONPATH=src .venv/bin/python -m genomic_uniquity_pipeline.guppy train path/to/training.tsv \
  --out path/to/guppy.joblib \
  --config config/config.json
```

`groups` lists design fingerprints already in the log. `train` cross-validates, compares the model with the Primer3-penalty baseline, and saves a `.joblib` bundle. `--config` relabels rows against that file's `min_target_sensitivity` and `max_blast_hits`. `--model` is `logistic` (default), `boosted`, or `two_head`. Point `guppy.model` at the saved file and set `guppy.enabled` to true.

To log runs that finished before the training log was on:

```bash
PYTHONPATH=src .venv/bin/python -m genomic_uniquity_pipeline.training_log backfill output/some_run \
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
| `mappability` | GenMap k, errors, index folder, and how many target genomes are indexed (`target_index_genomes`). On Windows this is ignored and GenMap does not run |
| `uniqueness` | M.U.P. k, `min_target_fraction`, `min_region_length` |
| `filters` | Marker length and GC, mappability floor, `max_blast_hits`, `min_target_sensitivity`, `max_scored_target_contigs` (0 scores every target) |
| `primer3` | Primer Tm, probe Tm, product size, pairs per region, flank around the unique region, `min_site_conservation` |
| `blast` | `enabled`, database paths, and `blastn-short` cutoffs. `exclude_target` is stored here and acted on by the desktop app |
| `scoring` | Weights for the auditable marker score |
| `resources` | Primer3, SeqKit, and BLAST workers, plus GenMap and BLAST threads. A missing count uses the number of processors. Also mismatch allowances and `max_candidates` |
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

`pytest.ini` collects `src/tests/`. The suites mock the external tools. The live skani check in `src/tests/test_local_identity.py` runs only when `skani` and the panel FASTAs it names are on this machine. The window tests import PySide6 and skip when it is not installed.


