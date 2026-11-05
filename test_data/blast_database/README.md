# Bacterial plant-pathogen BLAST database

| Path | What it is |
|---|---|
| `plant_pathogen_excl_panel.nal` | **Used by config** (`blast.broader_db`). Alias of `plant_pathogen_full` minus every target/neighbor panel accession and every sequence titled with the target taxon. |
| `plant_pathogen_full.nal` | Alias over all seven volume sets (~12k RefSeq plant-pathogen genomes, 365 pathogens filed under renamed genera, plus 1,861 Microbacteriaceae background genomes). Contains the target taxon; don't BLAST against it directly. |
| `volumes/ncbi_seqs_fixed.*` | Original 5k-genome set, rebuilt with `-parse_seqids`. |
| `volumes/ncbi_seqs_remaining.*` | The remaining ~11,900 genomes. |
| `volumes/ncbi_seqs_microbacteriaceae.*` | Plantibacter, Microcella, Herbiconiux, Cryobacterium and Microbacterium isolates (see `build_records/select_microbacteriaceae.py`). |
| `volumes/ncbi_seqs_agromyces_frigoribacterium.*` | The 100 Agromyces and 59 Frigoribacterium genomes moved out of the panels after their target runs (see `build_records/move_panel_genera_to_blast.py`). |
| `volumes/ncbi_seqs_microbacteriaceae_extra.*` | 214 isolates from Agreia, Subtercola, Frondihabitans, Leucobacter and 18 small genera close to Clavibacter (`select_microbacteriaceae.py --name microbacteriaceae_extra`). |
| `volumes/ncbi_seqs_microbacteriaceae_soil.*` | 74 soil/plant isolates from Agrococcus, Mycetocola and Okibacterium (`select_microbacteriaceae.py --name microbacteriaceae_soil --foreign-ani-min 90`). |
| `volumes/ncbi_seqs_pathogen_renamed_taxa.*` | 365 RefSeq pathogens missed by the original build because NCBI files them under new names: Rhodococcoides (incl. R. fascians), Paracidovorax (A. citrulli/avenae), Martinezella rhizogenes, the Pseudomonas corrugata group, extra phytoplasmas, Robbsia, Herbaspirillum rubrisubalbicans, Xylophilus ampelinus (added 2026-11-05). |
| `excl_panel/` | Keep/exclude lists and log written by the rebuild script (`taxon_exclude_accessions.tsv` lists the taxon-titled sequences removed). |
| `build_records/` | Accession lists and manifests from the original database build. |

Rebuild the exclusion alias after adding or removing target/neighbor FASTAs:

    DEPENDENCIES/rebuild_blast_excl_panel.sh
