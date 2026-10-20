# Implementation Roadmap

## Implemented foundations

<!-- The completed foundations are listed before future phases. -->

- M.U.P. k-mer uniqueness (`kmer_uniqueness.py`), GenMap mappability, Primer3 design, SeqKit in-silico PCR, and blastn-short oligo checks wired through `pipeline.py`.
- Micromamba environment definition for the external tools in `DEPENDENCIES/`.
- Optional NCBI Datasets genome FASTA download by assembly accession (`ncbi.py`), with local panel cache and SHA-256 manifests. This supplies target/neighbor FASTAs; it is not a BLAST database.
- Stable Marker and Primer data models.
- Auditable weighted scoring function.
- Typed JSON configuration example.
- Safe subprocess adapter pattern without `shell=True`.
- CLI dry-run configuration validation.

## Phase 1: make the deterministic core production-ready

<!-- Phase one hardens the numbered deterministic modules. -->

The configuration-driven `pipeline.py` is the only entry point; `legacy_pipeline.py` holds its shared Primer3 / SeqKit / report helpers. The configured workflow is covered by a mocked end-to-end integration test; live database validation remains required before operational use.

1. Pin tool/container versions and capture `--version` output.
2. Create 3 tiny fixture panels with known expected M.U.P. regions.
3. Implemented coordinate-bearing unique-region header parsing for `contig:start-end` and keyed `contig=... start=... end=...` headers.
4. Implemented 1-based inclusive coordinate recovery by unique exact forward-strand matching against a selected target reference. Alignment fallback remains pending for unmatched regions.
5. Confirmed GenMap 1.3.0 invocation and implemented a bedGraph parser with interval fixtures. Full marker-stage wiring remains pending.
6. Defined mappability semantics for the parser:
   - mean score across marker
   - minimum score
   - fraction of positions above threshold
   - target-only versus entire validation panel
7. Normalize Primer3 output to one row per primer pair.
8. Implemented BLAST tabular parsing and hit rules based on query coverage, identity, and e-value. Configured database execution remains pending.
9. Add expanded validation panels and per-genome presence/absence matrices.
10. Added a mocked configured-workflow integration test. Live golden-result tests remain pending.

## Phase 2: ranking model

<!-- Phase two covers validation of the numbered ranking module. -->

Start with the included transparent weighted score. Before supervised learning:

- Define labels such as wet-lab pass/fail, efficiency, LOD, inclusivity, exclusivity, and reproducibility.
- Prevent genomic leakage by splitting validation by lineage, outbreak, geography, or collection period rather than random marker rows.
- Compare logistic regression and gradient boosting against the hand-crafted baseline.
- Calibrate probabilities and report confidence intervals.
- Preserve a holdout panel that was never used during feature engineering.

## Phase 3: bacterial validation

<!-- Phase three requires human-reviewed biological validation data. -->

- Select a fixed, versioned target set and neighbor set.
- Record accession, collection date, lineage, host, geography, assembly level, contig count, ambiguous-base fraction, and database release (see `test_data/*/_manifest.tsv`).
- Test whether known diagnostic regions are rediscovered.
- Examine candidates not overlapping known regions.
- Challenge candidates against broader bacterial, host plant, microbiome, and reagent-contaminant databases as relevant to the intended specimen.
- Perform wet-lab validation before any operational use.

## Phase 4: scaling and LIMS

<!-- Phase four describes operational scaling after validation. -->

- Cache M.U.P. and GenMap results by SHA-256 of panel FASTA contents (+ M.U.P./GenMap params); implemented as `reuse_unchanged_panels` / `panel_fingerprint.json`.
- Profile peak memory, runtime, and disk use per stage.
- Use a job scheduler for panel-parallel work.
- Add multi-clade output with `Target_Clade` and `Marker_Type` fields.
- Export versioned JSON events to LIMS rather than writing directly to production tables.

## Important scoring warnings

<!-- These warnings prevent overinterpretation of computational scores. -->

- High mappability can mean different things depending on the reference/index. Name each score explicitly.
- BLAST off-target hit count alone is insufficient. Retain identity, query coverage, alignment length, mismatches, and taxon.
- M.U.P. uniqueness is conditional on the supplied neighbors.
- Primer specificity must be evaluated at the primer-pair/amplicon level, not only marker level.
