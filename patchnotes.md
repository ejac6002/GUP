## --PATCH NOTES--

these are to not only show changes, but also document my progress and productivity.

This program is developed on a Macbook, so I apologize if there are any problems if it is ever used on other software (e.g. Windows).

## **GUP 0.0.01** - 10 SEPT 2026

- `/genomic_uniquity_pipeline/`
  - `__init__.py` :::::::::::::::: BUILT 
  - `adapters.py` :::::::::::::::: BUILT 
  - `excel_export.py` :::::::::::::::: STARTED                   (REMOVED)
  - `legacy_pipeline.py` :::::::::::::::: BUILT 
  - `models.py` :::::::::::::::: BUILT

+772 lines of code

## **GUP 0.0.02** - 14 SEPT 2026.

- `/genomic_uniquity_pipeline/`
  - `ncbi.py` :::::::::::::::: STARTED   
  - `scoring.py` :::::::::::::::: BUILT
- `/tests/`
  - `test_adapters.py` :::::::::::::::: BUILT      
  - `bioinformatics_parsers.py` ::::::::::::::::: BUILT
  - `confidence.py` :::::::::::::::: STARTED

+182 lines of code

## **GUP 0.1.00** - 15 SEPT 2026.

- `/genomic_uniquity_pipeline/`
  - `pipeline.py` :::::::::::::::: BUILT    
  - `ncbi.py` :::::::::::::::: FINISHED     
  - `excel_export.py` :::::::::::::::: FINISHED         requires template (REMOVED)
- `/tests/`
  - `fur_parser.py` :::::::::::::::: BUILT     
  - `confidence.py` :::::::::::::::: FINISHED    
  - `test_ncbi.py` :::::::::::::::: BUILT     
  - `pipeline_integration.py` :::::::::::::::: BUILT    
  - `test_scoring.py` :::::::::::::::: BUILT
- `main`
  - `config/config.json` :::::::::::::::: BUILT              
  - `pytest.ini` :::::::::::::::: BUILT      
  - `requirements.txt` :::::::::::::::: BUILT      
  - `run_pipeline.ps1` :::::::::::::::: BUILT
- `/DEPENDENCIES/`
  - `DEPENDENCIES.md` :::::::::::::::: BUILT

+1,412 lines of code

## **GUP 0.1.01** - 17 SEPT 2026.

Be aware from now on that this program now contains AI Agent Augmented/Generated Code using Cursor. 

- Testing *Clavibacter michiganensis* (CASJ009) vs sibling subsp. using local FASTAs under `/test_data/` (genomes originally from NCBI accessions). Results in `/output/cmichiganensis_casj009/`. BLAST was not configured for that run.
- `/test_data/` holds local panel FASTAs (`/target_genome/`, `/neighbor_genomes/`). Optional accession downloads via `ncbi.py` are separate from BLAST DB setup.
- `config.json` `cpu_limit.py` added a CPU limiter. During testing, found that there was 100% cpu usage and the laptop heated up to a concerning level. Limit is now set to 95% to preserve the computer's battery and internals. This may slow some parts of the program, but I would rather it take a couple more minutes than for it to cause overheating issues.
- `ncbi.py` changed to include easier accession of ncbi genomes to BLAST against in `/test_data/blast_database/`
- A lot of time today was spent waiting on the program to run. 
  - In total, the program takes ~25 minutes to run.
  - Genmap k-mer testing takes up most of that time.
- Upon running, the results will be added to `/output/filename/`. when the program runs again, these results will be moved to `/output/archive/`.
- built a progress bar `loading_bar.py` to indicate status (since it takes quite a while) that is updated in real time. There are two bars, one for the current step (nn.nn%) out of the configured pipeline stages, and one for the total progress (n/N). There is also an option to QUIT on the progress bar through user input, as it was pretty difficult to exterminate the process while it was running.

## **GUP 0.1.02** - 21 SEPT 2026.

Continuing testing, adding more data to test with (this time specifically tomato-host test data, since thats what clav. michiganensis is). I am going to try to see if I can make the process run faster than the current 25+ minutes:

- Added `GenMapIntervalIndex` in `adapters.py`: contig-keyed lookups, binary search for non-overlapping genmap tiles, linear first-match fallback if intervals overlap.
  - This results in MUCH faster runtime. From ~25m to ~5m. SeqKit is now the longest stage.
  - I am going to validate that this doesn't compromise the validity of the tests and yields the same results.
- Added Index section to `write_reports` so that the subsequent `results.html` is easier to make sense of for someone who doesn't know what they're looking at.
- Added an " `./archive_results.sh` " command (via `testdata_archive.py` ) to clear output folder by moving current and archived test results to `TestDataArchive` with new indexing.

## **GUP 0.1.03** - 22 SEPT 2026.

Now that the program runs much faster (spoiler: doesn't last long), I am going to keep testing to ensure the results are readable while also working on friendlier UI. I will also work on making sure the results are valid and actually worth something.

- Added an "`--open-results`" flag to make the program automatically open `results.html` when the run is finished.
- Added a "`--show-tool-output`" flag that opens a seperate macOS terminal window to show a live shared log of external tool stdout/stderr without cluttering the progress bar. You can use this either to check for where errors occur(ed) and/or view the internals of the process.
- The pipeline now produces an `annotated_(target name).txt` file that highlights marked regions and references their results.html index
- When the pipeline runs, it now scans the BLAST database to ensure that the Target and Neighbors do not appear inside to prevent test errors or redundancies.
- Previous test results yielded duplicate fur primers due to Primer3 pairing the same region more than once. Fixing this to prevent misleading results.
- Some test errors also occured due to SeqKit sometimes creating a second fasta header with no sequence which results in `read_fasta` rejecting the whole file whether or not it is a mismatch.
- Added more folders to output to hopefully declutter it from all the Blast Queries and results and other files that should be kept but aren't necessarily important for checking results.
- Basically just need to validate that the data is accurate/worth anything. I am having the agent manually check the results against the database as an extra measure.
  - It is while I was doing this that I realized: My database is purely viral. ClaviBACTER michiganensis is a bacteria. I'll need to redo the database. Big facepalm on my part.
    - I have downloaded new neighbor files as well as 5,000 plant-pathogen bacteria from NCBI. This will serve as a temporary database for testing.
      - I later downloaded the rest of the plant-pathogens found in the NCBI database. Still just temporary for Clavibacter Michiganensis. Database now totals 1,829,876 sequences (~91.4 billion bases!)
  - changed SeqKit and Blast to work with 5 workers (5 processes at once, divide and conquer)
- Realized the Program was checking Markers against the database, then primers against neighbors. It should be doing the exact opposite. I wish I caught that sooner, though I personally blame the agent. No wonder the data was so unbelievably positive.
  - It is now correctly `FUR` -> `GenMap` -> `Primer3` -> `SeqKit` -> `blastn-short` 
  - This should be stricter than the reference DiPPER2 program.

## **GUP 0.1.03 (cont.) -**  24 SEPT 2026.

- Easier access to results, specifically having the full annotated genome within `results.html` with the ability to click on a marker in the table and jump to that point.
- Added a system that updates workers to 8. Monitors CPU usage, when CPU hits limit (95%), one worker will pause. When it dips down to 85%, worker may resume. This works since there are 8 blast stages, dividing and conquoring. This will allow partial completion for each stage while two workers get priority. 
  - Added an automated sustained-CPU-throttling-detector that changes workers to a queue system instead of the pause-resume system which may cause throttling. Leaves queue mode if cpu stays under threshold for 3s.A

## **GUP 0.1.04 -**  24 SEPT 2026.

- Upon presenting it seems like it is what was intended. just one caviat: 
  - Current results are only for 1 strain. I am expanding to ALL strains of clavibacter michiganensis, since that is what the program is needed for. 
    - The program is already capable of checking multiple targets, FUR and SeqKit will now be much heavier, since it has to check every target for a pass.
    - SeqKit is projected as taking 2 hours with the new target count. I am trying to see if I can add more workers to SeqKit like what I detailed above (which only applied to blast) and whatever else I can do to make it faster
      - Fail-Fast SeqKit implemented: now when a target misses, it skips the rest of that primer's jobs since there is no reason to keep testing them. This should reduce SeqKit's workload drastically.
- Repeatedly running into errors with new high-count target and neighbor runs. Many of these errors stem from how Fur works. Trying to troubleshoot and fix things while maintaining test data worth.
  - FUR can only handle 5 targets at a time. Implementing a temporary multi-fur system that runs it in groups of 5 until all targets are covered, but will probably need to build a new K-Mer system for large datasets.
    - Having the Agent draft and execute a plan for a system that can replace FUR. Saved duplicate of current (broken?) project to downloads.
    - K-mer system named M.U.P. (Marker Uniquity Probability) replaces FUR.
      - Implementing more logging/UI changes to facilitate switch
- removed excel export function for the time being.

## **GUP 0.1.04 (cont.) -** SEPT 28 2026

- changing ThreadPoolExecutor to ProcessPoolExecutor for the Panel-Presence step - This should allow for the multi-thread worker system to actually work, as threadpoolexecutor has limits on thread usage set by Python 3.14's GIL. 
  - GIL (global interpreter lock) only allows one python code to be executed at a time.
  - This change results in the Presence step only taking 2 minutes.
  - Also implemented this to MUP and its K-mers.
- Results are coming back with a 0% pass rate. Now I need to investigate if there is something preventing a full-scale test or if something is being too strict on the markers.
  - There were some-non michiganensis targets and duplicates in the neighbors so I am fixing that.
  - Otherwise continuing to test until reasonable results. Should continue tomorrow.

## **GUP 0.1.04 (cont. cont.)** - SEPT 29 2026.

- Changed # of workers from 8 to 4, since the program was using too much computer resources which was making multitasking slow and difficult.
- Adding an NCBI metadata check before SeqKit scoring to prevent arbitrary false negatives and false positives.
- Added a `--fresh` pipeline flag to have stages run from scratch (MUP and Genmap index) instead of re-using results.
- Reducing GenMap to only run on the reference + 19 largest target files, as theres no reason to compute mappability on every single target. GenMap now uses 2 indexes.
  - GenMap score is the lowest of the two (target mappablity, mappability of 19 others)
- From now on, much of the documentation will now be done in lab notebook.
- Reduced required primer size from 100 to 51, with seperated result tables for 51-99 and 100+. Should hopefully yield more results, though they may not be as significant. (I remove this the next day)

## **GUP 0.1.05** - SEPT 30 2026.

- Reverting back to only primers over 70bp in length since I don't think shorter primers are significant enough to test, especially given how long the program already takes to run
- I am going to try seeing if I can now shift to testing for primers in all of Clavibacter, not just michiganensis.
  - For neighbors, I am using 250 NCBI accessions of Curtobacterium and Rathayibacter.
- Back to 8 workers for speed with the larger dataset. 
- Also, SeqKit was wasting time by continuing to test a primer after it had already failed. Made it to where it doesn't do this, which should allow the program to run a lot faster now.
- Increasing the amount of target representatives that MUP tests from 1 to 3, testing to see if it yields any regions that may be in 99% of the targets but just not in that specific representative.

## **GUP 0.1.05 (cont.) -** OCT 1 2026.

- Duplicate primers in results, fixing that now.
- going back to primers 100bp and above, since I have changed my mind about the significance of 70bp-100bp.
- Added more test data, 5 new clavibacter targets and 250 more Rathayibacter and Curtobacterium neighbors.
- doing a cleanup of files that aren't needed anymore, redundant code, and overall organization.
  - Deleting a lot of old fur-era archived data (roughly 75GB).
- also adding Leifsonia neighbors for more screening.
- Changing SeqKit process:
  - Currently it runs a `seqkit locate` call per primer pair, per genome. (43,410 calls)
  - I am changing it to run ALL distinct primers once per genome (1,061 calls)
  - this should cut SeqKit process time from 41 min to around 5 min.
  - As for testing, off-target counts will be exact, and the early stop per faliure is no longer needed. Basically more accurate specificity scoring from SeqKit.
- Widened primer range to include 150bp of flanking regions on primers. That way, more regions get primer pairs and penalty scores improve. The probe is what produces the qPCR signal, so detection still comes from the unique region.
  - `results.html` now displays lengths seperately, as `marker_length` and `product_size`.
- When a primer gets a hit during SeqKit/BLAST, `results.html` now has a column indicating which species it was found in. If the organism is not recognisable, it says "unknown species"

## **GUP 0.2.01**

- Starting to implement machine learning. I named it "guppy"
  - Created `training_log.py` for training the model based on data.
    - This will allow the model to rank markers in `results.html`
  - Decreasing MUP penalty in order for guppy to have more markers to test/train with.
  - Also testing a system to attempt re-validation for NCBI data that is excluded due to errors instead of biological invalidation, to try to maintain maximum testing data.
- Continuing to create training data for guppy. 
  - Going to try testing against neighbors (Rathayibacter, Curtobacterium, Liefsona) in order to feed guppy more data.
    - Lowering constraints, both runs failed to complete due to the current constraints.
      - With lower constraints (MUP at 0.7 instead of 0.9) found 1/6 regions for Curtobacterium, 1/3 for Rathayibacter, and none for Liefsona.
    - I am now adding more neighbor data, as well as testing against those genuses. (Agromyces and Frigoribacterium)
      - With same 0.7 MUP constraints, no regions were found. 
      - I am going to move Argromyces and Frigoribacterium to the blast database, and instead extend neighbor data with the rest of the Curtobacterium and Rathayibacter I haven't used yet.
        - 6 new Curtobacterium and 10 new Rathayibacter genomes passed filters
    - I am also adding more clavibacter relatives and other relevant bacteria to the blast database that weren't in there already. 
      - Relatives: Microbacterium, Cryobacterium, Plantibacter, Herbiconiux, Microcella)
      - Others: Agreia, Subtercola, Frondihabitans, Leucobacter, Amnibacterium, Gryllotalpicola, Humibacter, Labedella, Naasia, Marisediminicola, Conyzicola, Ruicaihuangia, Schumannella, Cnuibacter, Microterricola, Parafrigoribacterium, Protaetiibacter, Galbitalea, Lacisediminihabitans, Planctomonas, Homoserinibacter, Pseudolysinimonas, Agrococcus, Mycetocola, and Okibacterium
  - Guppy training data is weighted - Doing a clavibacter test with 0.45 target presence to get more markers in a test, so guppy has more fail data to ensure not to prioritize data that is likely to fail.
    - Resulted in 9,554 markers tested.

## **GUP 0.2.02**

- Added 3 new NCBI Clavibacter targets meeting the quality threshold. (CA00002, C38, C20) Total is now 500 targets.
- Trying to see if there's anything else to implement that could potentially speed up the program.
- While creating more training data, I realized that low-match primers were passing because it was using tolerant sensitivity instead of strict, which doesn't make scientific sense.
  - I am now redoing lower MUP runs while allowing more markers. Hoping to end up with ~1000 rows of training data in `training_data.tsv`.
- Made the `results.html` table also include genomes where `tolerant_sensitivity` has faliure points, so the viewer could potentially find patterns where some genomes consistently miss markers found in all the other targets.
- Continuing to test with different constraints to review results and give guppy more data.
  - This included a 40% mup run which oddly yielded 2 passing markers,
  - and now an 80% mup run with minimum primer length set to 80 instead of 100, yielding 9 passing primers with one 1.0 sensitivity region.
  - analysing guppy's performance
- Added an index column to make it easier to count passing/total markers.

## **GUP 0.2.03**

- Working on implementing a fix for MUP to prevent low estimates for primers that actually end up passing
  - Replacing estimate with k-mer conservation. 
  - Steering Primer3 onto conserved spots, mark positions that fewer than 99% of targets share as off-limits.
  - Now that the program runs (slightly) faster, testing with lower constraints, 5000 max candidates to get as much training data/primers as possible.
  - Editing the format of the result table to have 1.0 strict sensitivity passing pairs always be at the top.
  - Added new c. michiganensis strain from ncbi to targets.
    - Also adding more new plant pathogen data to the BLAST database.
  - changing archiving to only include basic data, because currently the archive folder is 490gb.

## **GUP 0.2.04**

- Going back to michiganesnsis only. This is just for validation before moving forward with the project.
- Adding a column to `results.html` that shows whether a passing primer is genic, intergenic, or mixed.
  - Also checks if the NCBI accession has a name for the genes. 
    - NCBI accession comes from the NCBI Datasets API 
    - `https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/GCF_059725325.1/download?include_annotation_type=GENOME_GFF&filename=ncbi_dataset.zip`
    - `datasets download genome accession GCF_059725325.1 --include gff3 --filename ncbi_dataset.zip`
    - Lists the name(s) of genes that primers amplify in. Also shows the % genomity (the portion of the primer that amplifies in a gene)
      - 1 gene, 100% genomity  + Genomic: -[xx-]-[-]-
      - 1 gene, 66% genomity + mixed: -[-xx]x-[--]- or -[-x]x[x-]-
      - 2 genes, 100% genomity + mixed: -[-xx][x-]-
      - 0% genomity + intergenic: -[-]-xxx-[-]-
- Added GUI application via PySide6. This was done by the AI agent since python GUI is beyond my knowledge.
- Application allows you to set a target file, and neighbor file, as well as an output file. 
- it also has fields for all the constraint values.
- Added a "Exclude Target From Database" button. When a new target species or genus is added, it rebuilds (if needed) the database without the files in the target folder.
- Added another parameter for the --fresh-run flag
- trying to make sure that the app will work when panels are changed
- Now going to test fungus Zymoseptoria Tritici. Found 19 assemblies.
  - Neighbors consist of 
    - *Z. pseudotritici*, *Z. ardabiliae*, *Z. passerinii*, 
    - Parastagonospora, Bipolaris, Pyrenophora, Cetcospora, Sphaerulina, Septoria, Pseudocercospora, and Ramularia
- Also testing virus Wheat Streak Mosaic Virus (Tritimovirus tritici). 94 assemblies.
  - Neighbors consist of:
    - other Tritimovirus (eqlidense, triseti, bromi, avenae, arrhenatheri)
    - Poacevirus, Rymovirus, Bymovirus, Potyvirus
- Fixed an issue where the timer and cpu/memory counters were only updating when the program sent reports, which could stall causing the counters to freeze. Now the timer works in real time and the counters refresh each second.
- Added a `region_missing_targets` column to `results.html` to show which targets a marker did not amplify in.
  - Now, if a region is not in any neighbors but is missing in some targets, then it will be yellow instead of green (still not passing though)
- Retraining guppy on more general data (from other runs of other species, genuses) in order to make it more viable in general instead of specialized for clavibacter.
- Made sure error messages are clear and include information on how to fix them

