## -- PATCH NOTES --

These notes record what changed and what the runs showed. The package now lives in `src/genomic_uniquity_pipeline/`. Older entries use the paths from the day they were written.

This is developed on a Mac. The window and `Mac Install` are built for macOS. Windows uses `Windows Install.bat` in the project folder, which does not install GenMap.

## **GUP 0.0.01** — 10 Sept 2026

- `genomic_uniquity_pipeline/`
  - `__init__.py` built
  - `adapters.py` built
  - `excel_export.py` started, later removed. replaced export with results.html.
  - `legacy_pipeline.py` built
  - `models.py` built

+772 lines of code

## **GUP 0.0.02** — 14 Sept 2026

- `genomic_uniquity_pipeline/`
  - `ncbi.py` started
  - `scoring.py` built
- `tests/`
  - `test_adapters.py` built
  - `bioinformatics_parsers.py` built
  - `confidence.py` started

+182 lines of code

## **GUP 0.1.00** — 15 Sept 2026

- `genomic_uniquity_pipeline/`
  - `pipeline.py` built
  - `ncbi.py` finished
  - `excel_export.py` finished, then removed. It needed a template.
- `tests/`
  - `fur_parser.py` built, later removed with FUR
  - `confidence.py` finished
  - `test_ncbi.py` built
  - `pipeline_integration.py` built
  - `test_scoring.py` built
- `config/config.json`, `pytest.ini`, and `requirements.txt` built
- `run_pipeline.ps1` was the launcher then. The Mac launcher is now `run_pipeline.sh`.
- `DEPENDENCIES/DEPENDENCIES.md` built

+1,412 lines of code

## **GUP 0.1.01** — 17 Sept 2026

From here on, some of the code is written with Cursor.

- Tested *Clavibacter michiganensis* (CASJ009) against sibling subspecies with local FASTAs under `test_data/`. Results went to `output/cmichiganensis_casj009/`. BLAST was not configured for that run.
- `test_data/` held the local panels (`target_genome/`, `neighbor_genomes/`). Downloading accessions with `ncbi.py` is separate from building the BLAST database.
- Added `cpu_limit.py`. A run was sitting at 100% CPU and the laptop got hot. The cap is 95% so the machine stays usable. Some stages take a little longer.
- `ncbi.py` can pull NCBI genomes into `test_data/blast_database/` for BLAST.
- A full run took about 25 minutes. GenMap was most of that time.
- A new run writes `output/<name>/`. The next run moves that folder to `output/archive/`.
- Added `loading_bar.py`: progress for the current stage and for the whole run, plus a way to quit. Stopping a run from outside the program was difficult.

## **GUP 0.1.02** — 21 Sept 2026

More tomato-host data for *C. michiganensis*, and a faster GenMap lookup.

- Added `GenMapIntervalIndex` in `adapters.py`: lookups by contig, binary search when the tiles do not overlap, and a linear scan when they do. Runtime went from about 25 minutes to about 5. SeqKit became the longest stage. The scores still need to match the old lookup.
- `results.html` has an index that explains the columns.
- `./archive_results.sh` (`testdata_archive.py`) moves the current run and `output/archive/` into `TestDataArchive/` as `YYYYMMDD_HHMMSS_<name>/`.

## **GUP 0.1.03** — 22 Sept 2026

- `--open-results` opens `results.html` when the run finishes.
- `--show-tool-output` opens a separate Terminal window with the live tool log, so the progress bar stays readable.
- The run writes `annotated_<target>.txt`, with the marked regions and their `results.html` index.
- Before BLAST, the run checks that the target and neighbor sequences are not already in the configured BLAST database.
- Primer3 was returning the same pair more than once for one region. The table now keeps one pair per region.
- A FASTA record with a header and no sequence makes `read_fasta` reject the whole file. The error names that file and says to replace it or take it out of the folder.
- BLAST queries and other intermediate files go in their own folders under the output directory.
- The BLAST database I had built was viral, and *Clavibacter michiganensis* is a bacterium. Replaced it with plant-pathogen bacteria from NCBI. The first pull was 5,000 genomes. The full plant-pathogen set used for that test was 1,829,876 sequences, about 91.4 billion bases. That database was only for the *Clavibacter* test.
- SeqKit and BLAST ran with 5 workers.
- The order of the checks was backwards: markers were going to the BLAST database, and primers were only compared with neighbors. The order is unique region, then GenMap, then Primer3, then SeqKit on the panel, then `blastn-short` on the oligos. At this point the unique-region step was still FUR. M.U.P. replaced it in 0.1.04.

## **GUP 0.1.03 (cont.)** — 24 Sept 2026

- `results.html` includes the annotated genome. Click a marker in the table to jump to it.
- Workers went to 8. If CPU reaches 95%, a worker pauses. It can resume when CPU falls to 85%. Two workers stay preferred so each BLAST stage still moves.
- If CPU stays high, the pool switches to a queue instead of pause/resume. It leaves queue mode after CPU has been under the line for 3 seconds.

## **GUP 0.1.04** — 24 Sept 2026

- The result that was presented was one strain. The panel needs every *C. michiganensis* strain the program is meant to cover. FUR and SeqKit both get heavier as targets are added. SeqKit looked like about 2 hours at that count.
- Fail-fast SeqKit: once a pair has missed enough targets that it cannot pass, the rest of that pair's jobs are skipped.
- FUR only handled about 5 targets at a time. A temporary wrapper ran it in groups of 5. That was not going to scale, so FUR was replaced by M.U.P. (Marker Uniquity Probability), a k-mer screen.
- Removed the Excel export.

## **GUP 0.1.04 (cont.)** — 28 Sept 2026

- The panel-presence step used `ThreadPoolExecutor`. Python's GIL runs one thread of Python bytecode at a time, so the extra workers were not actually parallel. Switched that step, and the M.U.P. k-mer counts, to `ProcessPoolExecutor`. Presence dropped to about 2 minutes.
- The full panel came back with no passes. Some targets were not *C. michiganensis*, and some neighbors were duplicates. Those were fixed before calling the screen too strict.

## **GUP 0.1.04 (cont.)** — 29 Sept 2026

- Workers went from 8 back to 4. Eight made the machine hard to use while a run was going.
- Added an NCBI metadata check before SeqKit scoring, so a genome is not dropped, or kept, only because the lookup failed.
- `--fresh` reruns M.U.P., GenMap, Primer3, and SeqKit even when the panel files have not changed. The flag is `--fresh`, not `--fresh-run`.
- GenMap uses two indexes. The first is the coordinate reference plus the neighbors. The second, used when `mappability.target_index_genomes` is greater than 1, is the largest target genomes, and it lowers the score where a region is repeated inside the species. The region keeps the lower score. Neighbors stay in the first index. An earlier note said GenMap ran only on the reference and the 19 largest targets. That described the second index, not the whole stage.
- Tried discovering regions on three coordinate references. That did not stay. M.U.P. walks one genome: `coordinate_reference`, or the longest target when that name is blank.
- Dropped the minimum marker length from 100 bp to 51 bp and split the table into 51–99 and 100+. That split was removed the next day. These numbers are marker lengths, not the oligo. Primer oligos stay near 18–30 bp.
- From here, some of the day-to-day record also went into the lab notebook.

## **GUP 0.1.05** — 30 Sept 2026

- Put the minimum marker length back to 70 bp. Shorter markers were not worth the runtime.
- Started a *Clavibacter* panel, not only *C. michiganensis*. Neighbors were 250 NCBI assemblies of *Curtobacterium* and *Rathayibacter*.
- Workers back to 8 for that larger panel.
- SeqKit was still testing a pair after it had already failed. `per_pair` still stops a pair once it can no longer pass. Those stopped counts are bounds, not exact totals. `per_assembly` does not stop early. See 1 Oct.

## **GUP 0.1.05 (cont.)** — 1 Oct 2026

- Duplicate primers were showing up in the table again. One pair per region.
- Minimum marker length back to 100 bp.
- Added 5 *Clavibacter* targets and 250 more *Rathayibacter* and *Curtobacterium* neighbors, then *Leifsonia* neighbors.
- Removed old FUR-era archives, about 75 GB, along with code that nothing called anymore.
- SeqKit was one `seqkit locate` per pair per genome (43,410 calls on that panel). `per_assembly` locates every distinct primer once per genome (1,061 calls on that panel) and pairs the sites in Python. That cut the stage from about 41 minutes to about 5, and the off-target counts are exact, so the early stop is not used in that mode. The current config uses `per_assembly`.
- `seqkit amplicon` keeps only the longest product, so a weak distant site can hide the real amplicon. The panel test uses `seqkit locate` and pairs the binding sites here.
- Primer3 templates include 150 bp of flank on each side of the marker. Primers may sit in the flank. The probe stays in the unique region, which is what the qPCR signal comes from. The table lists `mup_length` and the amplicon length separately. The amplicon can be shorter or longer than the marker.
- When SeqKit or BLAST hits, the table names the species. An unrecognized title is "unknown species."

## **GUP 0.2.01**

- Started Guppy, a model that ranks markers. `training_log.py` appends tested pairs so it can be trained. The model rank is written into the results.
- Lowered `uniqueness.min_target_fraction` so Guppy had more markers to train on. That value is the share of targets a k-mer must be in. It is not a Primer3 penalty.
- If an NCBI lookup fails, the genome can be checked again instead of being dropped as the wrong organism.
- Neighbor runs for training data, at a 0.7 target fraction instead of 0.9: 1 of 6 regions for *Curtobacterium*, 1 of 3 for *Rathayibacter*, none for *Leifsonia*. *Agromyces* and *Frigoribacterium* also found none at 0.7, so those genomes went into the BLAST database. The neighbor panel took the rest of the unused *Curtobacterium* and *Rathayibacter* instead. Six new *Curtobacterium* genomes and 10 new *Rathayibacter* genomes passed the filters.
- More relatives and other plant-associated bacteria were added to the BLAST database: *Microbacterium*, *Cryobacterium*, *Plantibacter*, *Herbiconiux*, *Microcella*, *Agreia*, *Subtercola*, *Frondihabitans*, *Leucobacter*, *Amnibacterium*, *Gryllotalpicola*, *Humibacter*, *Labedella*, *Naasia*, *Marisediminicola*, *Conyzicola*, *Ruicaihuangia*, *Schumannella*, *Cnuibacter*, *Microterricola*, *Parafrigoribacterium*, *Protaetiibacter*, *Galbitalea*, *Lacisediminihabitans*, *Planctomonas*, *Homoserinibacter*, *Pseudolysinimonas*, *Agrococcus*, *Mycetocola*, and *Okibacterium*.
- A *Clavibacter* run at a 0.45 target fraction produced 9,554 markers, mostly failures, so Guppy had negative examples.

## **GUP 0.2.02**

- Added 3 *C. michiganensis* assemblies that met the quality bar (CA00002, C38, C20). The target count was 500.
- Pairs with a poor exact match were passing because the gate used tolerant sensitivity. A pass now requires `strict_sensitivity`: both primers exact, zero mismatches, and a product within the size tolerance. `tolerant_sensitivity` allows `resources.target_mismatches` and is only reported.
- The table lists the targets that missed that exact amplicon, so a genome that keeps failing is visible. That column is `region_missing_targets`. It is the SeqKit list, not the M.U.P. k-mer list. Each entry is the accession and, in parentheses, the organism and strain from the FASTA header. Blank means every tested target amplified.
- More training runs. A 40% M.U.P. fraction produced 2 passing markers. An 80% fraction with the minimum marker length at 80 bp instead of 100 produced 9 passing primers, one of them at 1.0 strict sensitivity.
- Added an index column so passing and total markers are easy to count.

## **GUP 0.2.03**

- M.U.P.'s old fraction was a poor estimate of whether a primer would pass. Replaced it with per-base k-mer conservation. Primer3 will not place an oligo on a base shared by fewer than `primer3.min_site_conservation` of the targets, or on a base whose k-mer also occurs in a neighbor. That floor was 99% in this round. It was too high for the later virus panels and is a config value now.
- With the run a bit faster, used a high candidate cap (5,000) to collect training rows.
- Pairs at 1.0 strict sensitivity sort to the top.
- Added another *C. michiganensis* strain, and more plant-pathogen sequences to the BLAST database.
- Archives were about 490 GB because they kept every intermediate file. An archived run now keeps the report and the files needed to read it.

## **GUP 0.2.04**

- Back to *C. michiganensis* only, to check the report before changing organisms.
- A passing pair gets a `locus` of genic, intergenic, or mixed, from the coordinate reference's NCBI GFF when the file name contains `GCF_` or `GCA_`. `genomity` is the fraction of the amplicon that overlaps a gene. The gene names come from that GFF. Examples:
  - one gene, 100% genomity: genic
  - one gene, partial overlap: mixed
  - two genes, 100% genomity: mixed
  - no gene overlap: intergenic
- Added the PySide6 desktop app. It takes a target folder, a neighbor folder, and an output prefix, plus the constraint fields. It is not a single output file.
- **Exclude this target from the database** rebuilds the panel-excluded BLAST alias without the sequences in the target folder and without titles that name the target species. A command-line run does not rebuild that alias. Use `DEPENDENCIES/rebuild_blast_excl_panel.sh`.
- The app has a Fresh run checkbox. It passes `--fresh`.
- Tested *Zymoseptoria tritici*, 19 assemblies. Neighbors were *Z. pseudotritici*, *Z. ardabiliae*, *Z. passerinii*, *Parastagonospora*, *Bipolaris*, *Pyrenophora*, *Cercospora*, *Sphaerulina*, *Septoria*, *Pseudocercospora*, and *Ramularia*.
- Tested wheat streak mosaic virus (*Tritimovirus tritici*), 94 assemblies. Neighbors were other tritimoviruses (wheat Eqlid mosaic virus, *triseti*, *bromi*, *avenae*, *arrhenatheri*) plus *Poacevirus*, *Rymovirus*, *Bymovirus*, and *Potyvirus*.
- The elapsed time and the CPU and memory counters were only updating when a stage reported, so they froze. They now refresh every second.
- `region_missing_targets` is on the table. A pair that is in no neighbor but misses some targets is Exclusive, not a pass. Row colors: green Pass, yellow Exclusive, amber Error (SeqKit failed or timed out while the biology looked fine), red Fail (neighbor or BLAST hit).
- Retrained Guppy on runs from more than one genus so it is not fit only to *Clavibacter*.
- When a run stops on a data problem, the message says what failed and how to fix it.

## **GUP 0.3.00** — 8 Dec 2026

Installer, the desktop window, and the virus panels. This is the work that was not written up above.

- Moved the package, the tests, and these notes under `src/`. `run_pipeline.sh`, `run_app.sh`, `archive_results.sh`, and `install.sh` put `src` on `PYTHONPATH`. The installer also writes that path into the virtualenv. The Dock app was rebuilt from `packaging/mac_launcher.c` so it does the same.
- `./install.sh` and **Install Genomic Uniquity Pipeline** install Python, micromamba, GenMap, Primer3, SeqKit, BLAST, and NCBI Datasets. They do not download genomes, BLAST volumes, or old runs. Run by itself, outside a project folder, the script clones `https://github.com/ejac6002/GUP.git`.
- `packaging/make_install_zip.sh` writes `dist/Genomic Uniquity Pipeline.zip` with a starter config and empty panels. The zip leaves out genomes and local runs.
- Removed the implementation roadmap. These notes are the progress log.
- The form shows the fields that change often: panels, assay, M.U.P. k, minimum target fraction, minimum region length, length and GC filters, primer and probe melting temperatures, product size, BLAST, and Run GenMap. Advanced, closed until opened, holds the identity check, the GenMap index, max gap, oligo lengths, flank, site conservation, mismatch allowances, and Guppy. Scoring weights, worker counts, and the archive folder stay in `config.json`. Start writes the form back over that file. If the file was edited while the window was open, reopen the app before Start.
- The window has Time, Left, CPU, and Memory. Left starts from the panel size and the planned stage times, then follows a stage's own pace once that stage is moving.
- Run GenMap can be turned off. Primer3 does not read the GenMap score. With GenMap off, length and GC are the only filters before Primer3, and the mappability weight is left out of the rank.
- A gap that contains a neighbor k-mer ends the M.U.P. region even when the skip is inside `max_gap`. `max_gap` is how many rejected k-mer starts may sit between two accepted starts. One accepted k-mer is exactly k bases, so a region cannot be shorter than k. Lowering the minimum region length only drops short stretches. It does not cut one region into several.
- A neighbor k-mer paints the bases it covers. A base that is also covered by a k-mer present in every target, and in no neighbor, stays available for an oligo. Without that, an overlapping neighbor word was erasing primer sites that are in the whole target panel.
- If two of those fully shared stretches can hold a pair inside the product range, Primer3 gets an extra template that forces the primers onto those windows and puts the probe in the gap between them. The gap is not masked. Masking it left no legal probe. SeqKit still rejects the pair if either primer occurs in a neighbor. The template is kept even when its penalty is worse than the regions already selected.
- The identity check does not reclassify virus nucleotide records, and NCBI does not check *Zymoseptoria*. Leave it off for those panels so every genome stays in the folder it was placed in.
- First runs of wheat streak mosaic virus, tobacco mosaic virus, and barley yellow dwarf virus PAV returned no passes. Two program errors were part of that. The neighbor mask was covering bases that belong to a word present in every target, and a short flank could not put two shared oligos on one template. The conservation rule and the forced templates above are the fix. GenMap was also on, and it is not an input to Primer3, so those virus runs do not need it.
- On a 20-genome BYDV-PAV panel, 8 pairs passed. Adding genomes that do not carry those primers removed every pass. Each of the 8 is still an exact amplicon on all 20 of the earlier genomes and misses only genomes from the ones that were added. All 8 miss isolate 0109 (`EF521828.1`). The best exclusive pair on the 30-genome panel was exact in 28 of 30 and in no neighbor. The pass line is 0.99, and 28 of 30 is 0.93, so it does not pass. The looser Primer3 window was in effect for that run and changed which oligos were designed. It is not what removed the passes.
- The genomes that miss those primers were taken out of the panel, including six metagenome-assembled genomes that miss them. The run kept on disk is `output/bydv23`, 23 targets: 8 passing pairs out of 43.
- That looser window is primers 50–65°C and 18–30 bp, products 60–250 bp, and probes up to 75°C. The preferred pair is still a 60°C primer and a 68°C probe. Primer3 tries the whole window on one core, which is why the stage went from about 4 minutes on the tighter settings to around 20 minutes.
- A pass requires both primers to amplify in every scored target and in no neighbor. A genome that lacks either primer did not amplify and counts against `strict_sensitivity`. The sequence around the primers, and the product length, do not have to match the reference. `filters.min_target_sensitivity` is that fraction of all targets. On this BYDV config it is 1.

## **Install downloads** — 16 Dec 2026

- `packaging/make_install_zip.sh` writes `dist/GUP-macOS.zip` and `dist/GUP-Windows.zip`. The Mac zip keeps `Mac Install` and `Genomic Uniquity Pipeline.app` and leaves out `Windows Install`. The Windows zip keeps `Windows Install` and leaves out the Mac apps. Both use a starter config with empty panels and leave out genomes and local runs.
- Both files are on the GitHub release [GUP 0.3.00](https://github.com/ejac6002/GUP/releases/tag/v0.3.00). Each file is its own download. The release is the code on `main` at that tag. Later edits that are still only in this working copy are not in those zips.
- The README opens with the install steps. On a Mac: download `GUP-macOS.zip`, unzip it, right-click **Mac Install**, choose Open, and confirm, then open **Genomic Uniquity Pipeline**. On Windows: download `GUP-Windows.zip`, unzip it, double-click **Windows Install**, then open **Genomic Uniquity Pipeline** from the Start menu.
- The About line on [the repository page](https://github.com/ejac6002/GUP) says the same thing, above the file list.
