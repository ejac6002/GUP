"""Native window: edit a run, start it, watch progress, open results.html."""
from __future__ import annotations

import html
import os
import shutil
import sys
import time
from pathlib import Path

from PySide6.QtCore import QProcess, QProcessEnvironment, Qt, QTimer, QUrl
from PySide6.QtGui import QDesktopServices, QFont, QPalette
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomic_uniquity_pipeline.cpu_limit import stop_process_tree
from genomic_uniquity_pipeline.ncbi import run_download_name
from genomic_uniquity_pipeline.app.config_form import (
    REQUIRED_TOOLS,
    RunForm,
    apply_run_form,
    blast_db_prefix,
    default_config_path,
    ensure_default_config,
    ensure_starter_config,
    first_folder,
    load_config,
    panel_summary,
    preflight_message,
    project_path,
    repo_root,
    run_flag_args,
    save_config,
)
from genomic_uniquity_pipeline.app.progress import (
    failure_dialog_text, format_duration, parse_progress_line, run_stats,
)
from genomic_uniquity_pipeline.blast_exclusion import (
    current_stamp,
    exclusion_pair,
    stamp_matches,
)
from genomic_uniquity_pipeline.pipeline import note_stopped, validate_config

_MISSING_TOOLS = REQUIRED_TOOLS
_TIP_MS = 30_000
# GenMap is not part of the Windows install. These fields stay off that window.
_WINDOWS_WITHOUT_GENMAP = {
    "genmap_enabled",
    "genmap_index",
    "genmap_k",
    "genmap_e",
    "neighbor_index_cap",
    "target_index_cap",
    "mappability",
}

# Hover text for each form field. Plain sentences; the window turns them into a tooltip.
FIELD_HELP = {
    "targets": (
        "Folder of target genome assemblies, one FASTA per file. "
        "The assay should detect these genomes.\n\n"
        "Files must sit directly in the folder and end in .fa, .fasta, or .fna. "
        "Subfolders and other files, including .gz and _manifest.tsv, are ignored. "
        "A file may hold several contigs. The first title line should name the organism.\n\n"
        "Or choose NCBI accessions and put one accession on each line, such as "
        "GCF_000219625.1 or NC_001886.1. Those genomes download when the run starts.\n\n"
        "Gene names in the report come from one of these assemblies: the coordinate "
        "reference when it is set, otherwise the longest assembly."
    ),
    "neighbors": (
        "Folder of off-target genome assemblies, one FASTA per file. "
        "Markers and primers must be absent from these genomes.\n\n"
        "Same file rules as Targets: .fa, .fasta, or .fna directly in the folder. "
        "Subfolders, .gz, and _manifest.tsv are ignored.\n\n"
        "Or choose NCBI accessions and put one accession on each line. "
        "Those genomes download when the run starts."
    ),
    "output": (
        "Folder for this run. The report is results.html, with results.tsv and "
        "the intermediate files beside it.\n\n"
        "If the folder already holds a previous run, that run is moved into the "
        "archive before the new one starts."
    ),
    "archive_label": (
        "Short name used in the archive folder, such as cmichiganensis. "
        "Leave blank to use the output folder's name."
    ),
    "marker_type": (
        "What this run is looking for. species_specific means a marker shared by "
        "the target species and absent from the neighbor panel. genus_specific "
        "means a marker shared across the genus.\n\n"
        "The genomes in the two folders are what actually get compared. "
        "This choice is recorded on the report."
    ),
    "diversity": (
        "Which Primer3 search to use.\n\n"
        "Conserved is the setting for bacteria and fungi, such as Clavibacter "
        "or Zymoseptoria. Primer3 uses the shared sites already on the "
        "conservation track.\n\n"
        "Virus turns on the newer Primer3 search. Isolates of a virus often "
        "differ inside the species, so a primer word only has to be in the "
        "minimum target fraction of the targets. Choosing it also sets that "
        "fraction to 0.5, site conservation to 0.5, and sensitivity to 0.8, "
        "allows a gap of 5, and turns GenMap and the identity check off. "
        "You can edit those fields after."
    ),
    "assay": (
        "qpcr asks Primer3 for a primer pair and a probe. The probe stays inside "
        "the unique region; primers may sit in the flanking sequence.\n\n"
        "Any other assay name designs primers only."
    ),
    "target_species": (
        "Genus or species this run is for, such as Fusarium oxysporum or "
        "Tomato brown rugose fruit virus.\n\n"
        "While the NCBI identity check is on, a genome that does not match this "
        "name can be reclassified or left out of scoring. Exclude-target also "
        "drops database sequences whose titles contain this name.\n\n"
        "Required while the identity check is enabled."
    ),
    "identity_enabled": (
        "Ask NCBI whether each genome is the target species. NCBI runs this "
        "ANI taxonomy check on bacterial and archaeal assemblies, and on budding "
        "yeasts (Saccharomycotina). It does not run the check on other fungi or "
        "on viruses, and the request has no kingdom option.\n\n"
        "A genome it does classify is kept only when it matches the target species. "
        "Leave this off for a fungus outside that yeast group, and for a virus.\n\n"
        "Unchecked, every genome is scored in the folder you put it in."
    ),
    "local_identity": (
        "Run a second ANI check, with skani, on genomes NCBI could not place. "
        "It only has references when NCBI already confirmed some of the panel. "
        "Uncheck it when the NCBI check is off."
    ),
    "min_ani": (
        "Lowest average nucleotide identity, in percent, that still counts as "
        "the target species. 96 is the usual bacterial boundary. NCBI's yeast "
        "check uses 95. Used only while the NCBI check is on."
    ),
    "coordinate_reference": (
        "File name of one assembly in the target folder. Marker coordinates, "
        "the annotated map, and gene names come from this genome.\n\n"
        "Leave blank to use the longest target. A name left over from another "
        "organism, if that file is not in the target folder, stops the run."
    ),
    "genmap_enabled": (
        "Build a GenMap index and score how uniquely each region maps. "
        "Uncheck to skip GenMap. Regions are then kept on length and GC alone, "
        "and the mappability cutoff is not applied. M.U.P. still removes "
        "sequence that appears in a neighbor."
    ),
    "genmap_index": (
        "Folder where GenMap writes the index for this panel. Use a new folder "
        "for a new organism. Building the index deletes whatever is already there."
    ),
    "neighbor_index_cap": (
        "How many neighbor genomes of each species go into the GenMap index. "
        "0 indexes every neighbor. Indexing every neighbor is what makes GenMap large and slow."
    ),
    "target_index_cap": (
        "How many target genomes go into the extra GenMap index used to score targets. "
        "The coordinate reference is always included."
    ),
    "genmap_k": (
        "Word length GenMap uses when it scores how uniquely a region maps. "
        "This is separate from the M.U.P. k."
    ),
    "genmap_e": (
        "Mismatches GenMap allows while mapping. A higher number treats more "
        "similar places as the same site."
    ),
    "max_scored_contigs": (
        "Most contigs a target assembly may have and still be included in the "
        "pass/fail test. Draft genomes with more contigs are skipped, because a "
        "contig break can split a primer.\n\n"
        "0 scores every target. If every target is over this limit, the run stops."
    ),
    "min_length": (
        "Shortest unique region to keep, in base pairs. This is the marker "
        "length, not the PCR product."
    ),
    "max_length": (
        "Longest unique region to keep, in base pairs. Longer regions are "
        "dropped before Primer3. Must be at least the minimum length."
    ),
    "gc_min": (
        "Lowest GC percent allowed in a unique region. Lower regions are dropped. "
        "35 keeps fungi, viruses, and ordinary bacteria. Raise it for a high-GC "
        "bacterium when those lower-GC regions are not useful."
    ),
    "gc_max": "Highest GC percent allowed in a unique region.",
    "mappability": (
        "Minimum GenMap mappability, from 0 to 1. A unique region is kept only "
        "when its score is at least this high. 1 means the sequence maps to one place. "
        "Ignored while GenMap is off."
    ),
    "max_blast_hits": (
        "Most blastn-short hits a pair may have in the broader database and still "
        "pass. 0 allows no off-target hit. Pairs that fail the SeqKit panel test "
        "are not sent to BLAST."
    ),
    "min_target_sensitivity": (
        "Fraction of all target genomes that must produce an amplicon from both "
        "primers, from 0 to 1. 1 requires every target. A genome that lacks either "
        "primer did not amplify. The sequence around the primers does not have to match."
    ),
    "min_tm": "Lowest primer melting temperature Primer3 may use, in °C.",
    "opt_tm": "Preferred primer melting temperature, in °C.",
    "max_tm": "Highest primer melting temperature Primer3 may use, in °C.",
    "probe_min_tm": (
        "Lowest probe melting temperature Primer3 may use, in °C. "
        "The probe should melt hotter than the primers so it binds first."
    ),
    "probe_opt_tm": "Preferred probe melting temperature, in °C.",
    "probe_max_tm": "Highest probe melting temperature Primer3 may use, in °C.",
    "product_min": (
        "Shortest PCR product Primer3 may design, in base pairs. This is the "
        "amplicon, from the forward primer through the reverse primer, not the marker."
    ),
    "product_max": (
        "Longest PCR product Primer3 may design, in base pairs. The amplicon "
        "runs from the forward primer through the reverse primer."
    ),
    "num_return": (
        "How many primer pairs Primer3 may return for each unique region. "
        "Number of results still caps how many of those regions are tested."
    ),
    "max_candidates": (
        "How many unique regions are designed, tested, and written to the report. "
        "Each region can still have several primer pairs.\n\n"
        "A larger number tests more regions and takes longer. Guppy's novel slots "
        "and explore regions are added on top of this number."
    ),
    "blast_enabled": (
        "Search each SeqKit-passing pair against the BLAST database with "
        "blastn-short. Uncheck to skip that screen. The neighbor panel test still runs."
    ),
    "exclude_target": (
        "Before the run, rebuild the BLAST database so it leaves out the target "
        "and neighbor files, and every sequence whose title names the target species. "
        "A genus name drops the whole genus. The database field has to be "
        "plant_pathogen_excl_panel, with plant_pathogen_full beside it.\n\n"
        "A target that is already excluded is left as it is. Uncheck to search "
        "the database unchanged."
    ),
    "broader_db": (
        "BLAST nucleotide database for the broader off-target screen. Choose the "
        "database prefix, or any of its files (.nal, .nin, .nsq); the suffix is removed.\n\n"
        "This is not the neighbor FASTA folder."
    ),
    "evalue": (
        "Highest BLAST expect value that still counts as a hit. "
        "A larger value counts weaker matches."
    ),
    "min_identity": "Minimum percent identity for a BLAST alignment to count as an off-target hit.",
    "min_query_coverage": (
        "Fraction of the primer or probe, from 0 to 1, that a BLAST alignment "
        "must cover before the hit counts. 0.7 means 70% of the oligo."
    ),
    "fresh": (
        "Pass --fresh. Rerun M.U.P., GenMap, Primer3, and SeqKit from scratch "
        "instead of reusing results from an unchanged target and neighbor panel."
    ),
    "dry_run": (
        "Pass --dry-run. Check the config and print the stage plan, then stop "
        "before any stage runs."
    ),
    "open_results": (
        "Pass --open-results. Open results.html in the browser when the run "
        "finishes. Unchecked passes --no-open-results."
    ),
    "show_tool_output": (
        "Pass --show-tool-output. Open a Terminal window that follows the live "
        "log from M.U.P., GenMap, Primer3, BLAST, and SeqKit. Unchecked passes "
        "--no-show-tool-output."
    ),
    "k": (
        "k-mer length M.U.P. uses. A k-mer can seed a marker only when it is "
        "present in enough targets and absent from every neighbor."
    ),
    "min_target_fraction": (
        "Fraction of target genomes that must contain a k-mer, from 0 to 1. "
        "0.75 means the k-mer has to occur in at least 75% of targets."
    ),
    "min_region_length": (
        "Shortest run of unique k-mers M.U.P. will report, in base pairs. "
        "The marker length filters are applied after this. A region cannot be shorter than k."
    ),
    "max_gap": (
        "How many rejected k-mer starts may sit between two accepted starts and "
        "still stay in one region. 0 keeps only consecutive k-mers. A rejected "
        "start that occurs in a neighbor always splits the region."
    ),
    "template_flank": (
        "Bases added on each side of the unique region before Primer3 designs primers. "
        "The probe stays inside the unique region. Primers may sit in this flank. "
        "0 designs on the unique region alone."
    ),
    "min_site_conservation": (
        "Lowest share of targets a base may have and still be used in a primer or "
        "probe, from 0 to 1. A base below this, or covered by a k-mer that occurs "
        "in a neighbor, is kept free of oligos."
    ),
    "primer_min_size": "Shortest primer Primer3 may design, in bases.",
    "primer_opt_size": "Preferred primer length, in bases.",
    "primer_max_size": "Longest primer Primer3 may design, in bases.",
    "probe_min_size": "Shortest probe Primer3 may design, in bases.",
    "probe_opt_size": "Preferred probe length, in bases.",
    "probe_max_size": "Longest probe Primer3 may design, in bases.",
    "target_mismatches": (
        "Mismatches allowed when SeqKit reports tolerant sensitivity. "
        "This number is reported and does not decide a pass. A pass still requires an exact amplicon."
    ),
    "neighbor_mismatches": (
        "Mismatches allowed when SeqKit looks for the amplicon in a neighbor. "
        "A hit at this level fails the pair."
    ),
    "include_probe": (
        "Search the probe in the BLAST database along with the two primers. "
        "A hit to the probe alone, with neither primer matching that sequence, "
        "is recorded and does not fail the pair."
    ),
    "explore_regions": (
        "Extra regions picked at random and tested even when Guppy ranks them low. "
        "These are added on top of Number of results, so the model can be checked "
        "against regions it did not choose."
    ),
    "penalty_slots": (
        "How many of the Number of results slots are reserved for Primer3's own "
        "penalty ranking instead of Guppy. Those regions are still tested when "
        "Guppy would have left them out."
    ),
    "novel_slots": (
        "Extra regions whose features sit outside the range Guppy was trained on. "
        "These are added on top of Number of results."
    ),
    "explore_seed": (
        "Whole number that picks the same random explore regions every run. "
        "Leave blank to pick a new set each run."
    ),
    "pool_enabled": (
        "Pull the shared Guppy training log from GitHub before ranking. "
        "The default repository is the public pool, ejac6002/GUP-training, "
        "and a public pull does not need a token.\n\n"
        "Point Pool repository at a private repository to keep a lab-only log. "
        "Leave this off to train only from the local training file."
    ),
    "pool_repo": (
        "GitHub repository that holds the shared training log, as owner/name. "
        "The default is the public pool ejac6002/GUP-training.\n\n"
        "A private repository keeps the log visible only to its collaborators. "
        "A public repository shows the log to anyone."
    ),
    "pool_contribute": (
        "After a finished run, upload that run's training rows to the pool "
        "so other Guppy installs can use them. This is on by default.\n\n"
        "A public pool publishes those rows to anyone on GitHub. "
        "Uncheck this for any data you do not want public. "
        "The GitHub token needs write access to contribute."
    ),
    "pool_token": (
        "GitHub personal access token. Needed to read a private pool, and to "
        "contribute to either a public or a private pool. A public pull does "
        "not need a token.\n\n"
        "The token is saved in source/config/training_pool.token, which git ignores. "
        "Leave the field blank to keep a token that is already saved. "
        "The token is not written into config.json."
    ),
}


def _hover(text: str) -> str:
    return "<qt>" + html.escape(text).replace("\n", "<br>") + "</qt>"


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("Genomic Uniquity Pipeline")
        self.resize(1180, 780)
        self._raw: dict | None = None
        self._config_path = ensure_default_config()
        ensure_starter_config()
        self._stdout_buf = ""
        self._stderr_buf = ""
        self._pending_log: list[str] = []
        self._log_scheduled = False
        self._elapsed_base = 0.0
        self._elapsed_at: float | None = None
        self._remaining_base: float | None = None
        self._remaining_at: float | None = None
        self._phase = "idle"
        self._stop_requested = False
        self._skip_pool_contribute = False

        self._proc = QProcess(self)
        self._proc.setProcessChannelMode(QProcess.ProcessChannelMode.SeparateChannels)
        self._proc.setWorkingDirectory(str(repo_root()))
        self._proc.readyReadStandardOutput.connect(self._read_stdout)
        self._proc.readyReadStandardError.connect(self._read_stderr)
        self._proc.finished.connect(self._on_finished)
        self._proc.errorOccurred.connect(self._on_error)
        self._clock = QTimer(self)
        self._clock.setInterval(500)
        self._clock.timeout.connect(self._tick_clock)
        self._clock.start()

        self._build()
        self._load_path(self._config_path, quiet=True)
        self._note_missing_tools()
        self._set_running(False)

    def _build(self) -> None:
        self.setStyleSheet(
            "QProgressBar { border: 1px solid #b5b5b5; border-radius: 3px;"
            " text-align: center; min-height: 18px; }"
            "QProgressBar::chunk { background-color: #2f6f4e; }"
            "QToolTip { background-color: #fffdf6; color: #1c1c1c;"
            " border: 1px solid #8d8d6a; padding: 8px; }"
        )
        splitter = QSplitter()
        splitter.addWidget(self._build_form())
        splitter.addWidget(self._build_run())
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)
        splitter.setSizes([680, 480])
        self.setCentralWidget(splitter)

    def _build_form(self) -> QWidget:
        host = QWidget()
        self._form_host = host
        layout = QVBoxLayout(host)
        layout.setContentsMargins(12, 12, 8, 12)

        panels = QFormLayout()
        self.targets = QLineEdit()
        self.neighbors = QLineEdit()
        self.targets_kind = self._fixed_choice("Folder", "NCBI accessions")
        self.neighbors_kind = self._fixed_choice("Folder", "NCBI accessions")
        self.targets_accessions = self._accession_box()
        self.neighbors_accessions = self._accession_box()
        self.targets_note = QLabel()
        self.neighbors_note = QLabel()
        self.output_prefix = QLineEdit()
        self.archive_label = QLineEdit()
        self.coordinate_reference = QLineEdit()
        self.coordinate_reference.setPlaceholderText("blank uses the longest target")
        self.genmap_enabled = QCheckBox("Run GenMap")
        self.genmap_index = QLineEdit()
        self.neighbor_per_species = self._int_box(0, 100_000)
        self.target_index_genomes = self._int_box(0, 100_000)
        self._add_field(
            panels, "Targets (Inclusive)",
            self._panel_block(
                self.targets_kind, self.targets, self.targets_accessions, self.targets_note, "targets",
            ),
            "targets",
        )
        self._add_field(
            panels, "Neighbors (Exclusive)",
            self._panel_block(
                self.neighbors_kind, self.neighbors, self.neighbors_accessions, self.neighbors_note,
                "neighbors",
            ),
            "neighbors",
        )
        self._add_field(
            panels, "Coordinate reference", self._file_row(self.coordinate_reference, self._browse_reference),
            "coordinate_reference",
        )
        self._add_field(panels, "Output", self._folder_row(self.output_prefix), "output")
        self._add_field(panels, "Run name", self.archive_label, "archive_label")
        self._add_field(panels, "", self.genmap_enabled, "genmap_enabled")
        panels_advanced = QFormLayout()
        self.genmap_k = self._int_box(1, 128)
        self.genmap_e = self._int_box(0, 10)
        self._add_field(panels_advanced, "GenMap index", self._folder_row(self.genmap_index), "genmap_index")
        self._add_field(panels_advanced, "GenMap k", self.genmap_k, "genmap_k")
        self._add_field(panels_advanced, "GenMap errors", self.genmap_e, "genmap_e")
        self._add_field(
            panels_advanced, "Neighbor genomes per species", self.neighbor_per_species, "neighbor_index_cap",
        )
        self._add_field(
            panels_advanced, "Target genomes in the index", self.target_index_genomes, "target_index_cap",
        )
        if panels_advanced.rowCount():
            panels.addRow(self._collapse("Advanced", panels_advanced))
        layout.addWidget(self._group("Panels", panels))

        assay = QFormLayout()
        self.marker_type = self._choice("species_specific", "genus_specific")
        self.diversity = self._fixed_choice("Conserved", "Virus")
        self.assay = self._choice("qpcr")
        self.target_species = QLineEdit()
        self.identity_enabled = QCheckBox("Check genomes with NCBI ANI")
        self.local_identity = QCheckBox("Recheck uncertain genomes locally")
        self.min_ani = self._float_box(0.1, 100, 0.5, 1)
        self._add_field(assay, "Marker type", self.marker_type, "marker_type")
        self._add_field(assay, "Within species", self.diversity, "diversity")
        self._add_field(assay, "Assay", self.assay, "assay")
        self._add_field(assay, "Target species", self.target_species, "target_species")
        assay_advanced = QFormLayout()
        self._add_field(assay_advanced, "", self.identity_enabled, "identity_enabled")
        self._add_field(assay_advanced, "", self.local_identity, "local_identity")
        self._add_field(assay_advanced, "Min ANI", self.min_ani, "min_ani")
        assay.addRow(self._collapse("Advanced", assay_advanced))
        layout.addWidget(self._group("Assay", assay))

        uniqueness = QFormLayout()
        self.k = self._int_box(1, 128)
        self.min_target_fraction = self._float_box(0, 1, 0.05, 2)
        self.min_region_length = self._int_box(1, 100_000)
        self._add_field(uniqueness, "k", self.k, "k")
        self._add_field(uniqueness, "Min target fraction", self.min_target_fraction, "min_target_fraction")
        self._add_field(uniqueness, "Min region length", self.min_region_length, "min_region_length")
        mup_advanced = QFormLayout()
        self.max_gap = self._int_box(0, 100_000)
        self._add_field(mup_advanced, "Max gap", self.max_gap, "max_gap")
        uniqueness.addRow(self._collapse("Advanced", mup_advanced))
        layout.addWidget(self._group("M.U.P.", uniqueness))

        filters = QFormLayout()
        self.min_length = self._int_box(1, 100_000)
        self.max_length = self._int_box(1, 100_000)
        self.gc_min = self._float_box(0, 100, 1, 1)
        self.gc_max = self._float_box(0, 100, 1, 1)
        self.mappability_threshold = self._float_box(0, 1, 0.05, 2)
        self.max_blast_hits = self._int_box(0, 100_000)
        self.min_target_sensitivity = self._float_box(0, 1, 0.01, 2)
        self._add_field(filters, "Min length", self.min_length, "min_length")
        self._add_field(filters, "Max length", self.max_length, "max_length")
        self._add_field(filters, "GC min", self.gc_min, "gc_min")
        self._add_field(filters, "GC max", self.gc_max, "gc_max")
        self._add_field(filters, "Min sensitivity", self.min_target_sensitivity, "min_target_sensitivity")
        self.max_candidates = self._int_box(1, 100_000)
        self._add_field(filters, "Number of results", self.max_candidates, "max_candidates")
        filters_advanced = QFormLayout()
        self._add_field(filters_advanced, "Mappability", self.mappability_threshold, "mappability")
        self._add_field(filters_advanced, "Max BLAST hits", self.max_blast_hits, "max_blast_hits")
        self.max_scored_contigs = self._int_box(0, 1_000_000)
        self._add_field(filters_advanced, "Max target contigs", self.max_scored_contigs, "max_scored_contigs")
        self.target_mismatches = self._int_box(0, 20)
        self.neighbor_mismatches = self._int_box(0, 20)
        self._add_field(filters_advanced, "Target mismatches", self.target_mismatches, "target_mismatches")
        self._add_field(filters_advanced, "Neighbor mismatches", self.neighbor_mismatches, "neighbor_mismatches")
        filters.addRow(self._collapse("Advanced", filters_advanced))
        layout.addWidget(self._group("Filters", filters))

        guppy = QFormLayout()
        self.guppy_note = QLabel(
            "Guppy ranks regions automatically and retrains when needed. "
            "With too little training data, it ranks by Primer3 penalty. "
            "The public pool is pulled and appended by default."
        )
        self.guppy_note.setWordWrap(True)
        guppy.addRow(self.guppy_note)
        self.pool_disclaimer = QLabel(
            "Disclaimer: the default pool is public on GitHub. Anyone can read "
            "the training rows. A contributed run publishes the target label, "
            "contig accessions, marker coordinates, and pass/fail results. "
            "Do not contribute any data you do not want public. Uncheck Contribute, "
            "keep the run local, or point Pool repository at a private repository."
        )
        self.pool_disclaimer.setWordWrap(True)
        guppy.addRow(self.pool_disclaimer)
        self.explore_regions = self._int_box(0, 100_000)
        self.penalty_slots = self._int_box(0, 100_000)
        self.novel_slots = self._int_box(0, 100_000)
        self.explore_seed = QLineEdit()
        self.explore_seed.setPlaceholderText("blank")
        self.pool_enabled = QCheckBox("Use the shared training pool")
        self.pool_repo = QLineEdit()
        self.pool_repo.setPlaceholderText("ejac6002/GUP-training")
        self.pool_contribute = QCheckBox("Contribute finished runs to the pool")
        self.pool_token = QLineEdit()
        self.pool_token.setEchoMode(QLineEdit.EchoMode.Password)
        self.pool_token.setPlaceholderText("Needed for a private pool or to contribute")
        self.pool_status = QLabel("")
        self.pool_status.setWordWrap(True)
        pool_buttons = QWidget()
        pool_row = QHBoxLayout(pool_buttons)
        pool_row.setContentsMargins(0, 0, 0, 0)
        self.pool_pull = QPushButton("Pull pool")
        self.pool_push = QPushButton("Contribute local runs")
        self.pool_pull.clicked.connect(self._pull_training_pool)
        self.pool_push.clicked.connect(self._contribute_training_pool)
        pool_row.addWidget(self.pool_pull)
        pool_row.addWidget(self.pool_push)
        pool_row.addStretch(1)
        guppy_advanced = QFormLayout()
        self._add_field(guppy_advanced, "Explore regions", self.explore_regions, "explore_regions")
        self._add_field(guppy_advanced, "Penalty slots", self.penalty_slots, "penalty_slots")
        self._add_field(guppy_advanced, "Novel slots", self.novel_slots, "novel_slots")
        self._add_field(guppy_advanced, "Explore seed", self.explore_seed, "explore_seed")
        self._add_field(guppy, "", self.pool_enabled, "pool_enabled")
        self._add_field(guppy, "Pool repository", self.pool_repo, "pool_repo")
        self._add_field(guppy, "", self.pool_contribute, "pool_contribute")
        self._add_field(guppy, "GitHub token", self.pool_token, "pool_token")
        guppy.addRow(pool_buttons)
        guppy.addRow(self.pool_status)
        guppy.addRow(self._collapse("Advanced", guppy_advanced))
        layout.addWidget(self._group("Guppy", guppy))

        primer3 = QFormLayout()
        self.min_tm = self._float_box(0, 100, 0.5, 1)
        self.opt_tm = self._float_box(0, 100, 0.5, 1)
        self.max_tm = self._float_box(0, 100, 0.5, 1)
        self.probe_min_tm = self._float_box(0, 100, 0.5, 1)
        self.probe_opt_tm = self._float_box(0, 100, 0.5, 1)
        self.probe_max_tm = self._float_box(0, 100, 0.5, 1)
        self.product_min = self._int_box(1, 10_000)
        self.product_max = self._int_box(1, 10_000)
        self.num_return = self._int_box(1, 100)
        self._add_field(primer3, "Min Tm", self.min_tm, "min_tm")
        self._add_field(primer3, "Opt Tm", self.opt_tm, "opt_tm")
        self._add_field(primer3, "Max Tm", self.max_tm, "max_tm")
        self._add_field(primer3, "Probe min Tm", self.probe_min_tm, "probe_min_tm")
        self._add_field(primer3, "Probe opt Tm", self.probe_opt_tm, "probe_opt_tm")
        self._add_field(primer3, "Probe max Tm", self.probe_max_tm, "probe_max_tm")
        self._add_field(primer3, "Product min", self.product_min, "product_min")
        self._add_field(primer3, "Product max", self.product_max, "product_max")
        primer_advanced = QFormLayout()
        self._add_field(primer_advanced, "Pairs per region", self.num_return, "num_return")
        self.template_flank = self._int_box(0, 10_000)
        self.min_site_conservation = self._float_box(0, 1, 0.05, 2)
        self.primer_min_size = self._int_box(1, 100)
        self.primer_opt_size = self._int_box(1, 100)
        self.primer_max_size = self._int_box(1, 100)
        self.probe_min_size = self._int_box(1, 100)
        self.probe_opt_size = self._int_box(1, 100)
        self.probe_max_size = self._int_box(1, 100)
        self._add_field(primer_advanced, "Flank", self.template_flank, "template_flank")
        self._add_field(primer_advanced, "Min site conservation", self.min_site_conservation, "min_site_conservation")
        self._add_field(primer_advanced, "Primer min", self.primer_min_size, "primer_min_size")
        self._add_field(primer_advanced, "Primer opt", self.primer_opt_size, "primer_opt_size")
        self._add_field(primer_advanced, "Primer max", self.primer_max_size, "primer_max_size")
        self._add_field(primer_advanced, "Probe min", self.probe_min_size, "probe_min_size")
        self._add_field(primer_advanced, "Probe opt", self.probe_opt_size, "probe_opt_size")
        self._add_field(primer_advanced, "Probe max", self.probe_max_size, "probe_max_size")
        primer3.addRow(self._collapse("Advanced", primer_advanced))
        layout.addWidget(self._group("Primer3", primer3))

        blast = QFormLayout()
        self.blast_enabled = QCheckBox("Screen primers against the BLAST database")
        self.exclude_target = QCheckBox("Exclude this target from the database")
        self.broader_db = QLineEdit()
        self.evalue = QLineEdit()
        self.min_identity = self._float_box(0, 100, 1, 1)
        self.min_query_coverage = self._float_box(0, 1, 0.05, 2)
        self._add_field(blast, "", self.blast_enabled, "blast_enabled")
        self._add_field(blast, "Database", self._blast_row(), "broader_db")
        self._add_field(blast, "", self.exclude_target, "exclude_target")
        blast_advanced = QFormLayout()
        self.include_probe = QCheckBox("Include the probe in the BLAST search")
        self._add_field(blast_advanced, "", self.include_probe, "include_probe")
        self._add_field(blast_advanced, "E-value", self.evalue, "evalue")
        self._add_field(blast_advanced, "Min identity", self.min_identity, "min_identity")
        self._add_field(blast_advanced, "Min coverage", self.min_query_coverage, "min_query_coverage")
        blast.addRow(self._collapse("Advanced", blast_advanced))
        layout.addWidget(self._group("BLAST", blast))

        flags = QFormLayout()
        self.fresh_run = QCheckBox("Fresh run (--fresh)")
        self.dry_run = QCheckBox("Dry run (--dry-run)")
        self.open_results = QCheckBox("Open results (--open-results)")
        self.show_tool_output = QCheckBox("Show tool output (--show-tool-output)")
        self._add_field(flags, "", self.fresh_run, "fresh")
        self._add_field(flags, "", self.open_results, "open_results")
        flags_advanced = QFormLayout()
        self._add_field(flags_advanced, "", self.dry_run, "dry_run")
        self._add_field(flags_advanced, "", self.show_tool_output, "show_tool_output")
        flags.addRow(self._collapse("Advanced", flags_advanced))
        layout.addWidget(self._group("Flags", flags))
        layout.addStretch(1)
        self.diversity.currentTextChanged.connect(self._apply_diversity_choice)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(host)
        scroll.setMinimumWidth(460)
        return scroll

    def _build_run(self) -> QWidget:
        host = QWidget()
        layout = QVBoxLayout(host)
        layout.setContentsMargins(8, 12, 12, 12)

        self._load = QPushButton("Load")
        self._save = QPushButton("Save")
        self._save_as = QPushButton("Save as")
        self._reset = QPushButton("Reset to default")
        reset_tip = _hover(
            "Replace the settings in this window with source/config/default.json. "
            "That file is written once from the starter settings and is not changed by this button. "
            "The open config file is overwritten. Target and neighbor panels go back to empty."
        )
        self._reset.setToolTip(reset_tip)
        self._reset.setToolTipDuration(_TIP_MS)
        self._start = QPushButton("Start")
        self._stop = QPushButton("Stop")
        self._open = QPushButton("Open results")
        self._clear_cache = QPushButton("Clear cache")
        cache_tip = _hover(
            "Delete NCBI downloads, identity reports, gene annotations, GenMap indexes, "
            "the training-pool checkout, and leftover temp files. A later run downloads "
            "or rebuilds those. Results, archives, the training log, and genome folders "
            "this config still uses are kept."
        )
        self._clear_cache.setToolTip(cache_tip)
        self._clear_cache.setToolTipDuration(_TIP_MS)
        self._start.setDefault(True)
        files = QHBoxLayout()
        actions = QHBoxLayout()
        for button, slot, row in (
            (self._load, self._choose_config, files),
            (self._save, self._save_current, files),
            (self._save_as, self._save_as_config, files),
            (self._reset, self._reset_to_default, files),
            (self._start, self._start_run, actions),
            (self._stop, self._stop_run, actions),
            (self._open, self._open_results, actions),
            (self._clear_cache, self._clear_cache_clicked, actions),
        ):
            button.clicked.connect(slot)
            row.addWidget(button)
        layout.addLayout(files)
        layout.addLayout(actions)

        self._path_label = QLabel()
        self._path_label.setWordWrap(True)
        self._path_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self._path_label)

        self._stage = QLabel("Idle")
        layout.addWidget(self._stage)
        stats = QHBoxLayout()
        stats.setSpacing(12)
        self._time_box, self._time = self._stat_readout(
            "Time", "How long this run has been going.", "000:00:00",
        )
        self._left_box, self._left = self._stat_readout(
            "Left",
            "Rough time left. It starts from the size of the target and neighbor files, "
            "follows M.U.P. as genomes finish, then sets Primer3 and SeqKit from the "
            "region count. GenMap follows the sequence it indexes. Once a stage is "
            "actually moving, this follows that stage's own pace.",
            "000:00:00",
        )
        self._cpu_box, self._cpu = self._stat_readout(
            "CPU", "Share of this computer the pipeline is using.", "100%",
        )
        self._memory_box, self._memory = self._stat_readout(
            "Memory", "Memory the pipeline is using.", "000,000 MB",
        )
        for box in (self._time_box, self._left_box, self._cpu_box, self._memory_box):
            stats.addWidget(box, 1)
        layout.addLayout(stats)
        self._step = QProgressBar()
        self._step.setRange(0, 1000)
        self._step.setFormat("%p%")
        self._step.setTextVisible(True)
        layout.addWidget(QLabel("Current step"))
        layout.addWidget(self._step)
        self._pipeline = QProgressBar()
        self._pipeline.setRange(0, 1)
        self._pipeline.setFormat("0/0")
        self._pipeline.setTextVisible(True)
        layout.addWidget(QLabel("Pipeline"))
        layout.addWidget(self._pipeline)

        self._log = QPlainTextEdit()
        self._log.setReadOnly(True)
        self._log.setMaximumBlockCount(2000)
        self._log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        font = QFont("Menlo")
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setPointSize(12)
        self._log.setFont(font)
        layout.addWidget(self._log, 1)
        return host

    def _stat_readout(self, title: str, tip: str, widest: str) -> tuple[QWidget, QLabel]:
        box = QWidget()
        box.setObjectName("stat-box")
        fill = self.palette().color(QPalette.ColorRole.Window).lighter(106).name()
        box.setStyleSheet(
            f"QWidget#stat-box {{ background: {fill}; border: none; border-radius: 6px; }}"
            "QWidget#stat-box QLabel { background: transparent; }"
        )
        box.setToolTip(tip)
        column = QVBoxLayout(box)
        column.setContentsMargins(14, 8, 14, 10)
        column.setSpacing(2)
        caption = QLabel(title)
        caption.setStyleSheet("color: #5c5c5c; font-size: 12px; background: transparent;")
        value = QLabel("—")
        value.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        font = QFont()
        font.setPointSize(16)
        font.setBold(True)
        value.setFont(font)
        value.setMinimumWidth(value.fontMetrics().horizontalAdvance(widest) + 8)
        column.addWidget(caption)
        column.addWidget(value)
        return box, value

    def _show_stats(self, clock: str, cpu: str, memory: str, left: str = "—") -> None:
        self._time.setText(clock)
        self._left.setText(left)
        self._cpu.setText(cpu)
        self._memory.setText(memory)

    def _tick_clock(self) -> None:
        """Keep the time and time-left readouts moving between progress lines."""
        if self._elapsed_at is None or not self._python_running():
            return
        now = time.monotonic()
        elapsed = self._elapsed_base + (now - self._elapsed_at)
        text = format_duration(elapsed)
        if self._time.text() != text:
            self._time.setText(text)
        if self._remaining_base is None or self._remaining_at is None:
            return
        left = self._remaining_base - (now - self._remaining_at)
        left_text = format_duration(left)
        if self._left.text() != left_text:
            self._left.setText(left_text)

    def _clear_log(self) -> None:
        self._pending_log.clear()
        self._log.clear()

    def _queue_log(self, lines: list[str]) -> None:
        self._pending_log.extend(lines)
        if self._pending_log and not self._log_scheduled:
            self._log_scheduled = True
            QTimer.singleShot(0, self._drain_log)

    def _drain_log(self) -> None:
        batch = self._pending_log[:50]
        del self._pending_log[:50]
        for line in batch:
            self._log.appendPlainText(line)
        if self._pending_log:
            QTimer.singleShot(0, self._drain_log)
        else:
            self._log_scheduled = False

    def _add_field(self, form: QFormLayout, title: str, widget: QWidget, key: str) -> None:
        tip = _hover(FIELD_HELP[key])
        self._apply_tip(widget, tip)
        if sys.platform == "win32" and key in _WINDOWS_WITHOUT_GENMAP:
            # Keep the control alive. Dropping it here deletes the Qt object, and
            # the window then crashes while filling GenMap values that stay in the config.
            widget.setParent(self)
            widget.hide()
            return
        form.addRow(self._field_label(title, tip), widget)

    def _apply_tip(self, widget: QWidget, tip: str) -> None:
        fields = [widget, *widget.findChildren(QWidget)]
        for item in fields:
            if isinstance(item, (QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox, QPlainTextEdit)):
                item.setToolTip(tip)
                item.setToolTipDuration(_TIP_MS)

    def _field_label(self, title: str, tip: str) -> QWidget:
        host = QWidget()
        row = QHBoxLayout(host)
        row.setContentsMargins(0, 0, 6, 0)
        row.setSpacing(4)
        if title:
            name = QLabel(title)
            name.setToolTip(tip)
            name.setToolTipDuration(_TIP_MS)
            row.addWidget(name)
        mark = QLabel("i")
        mark.setObjectName("field-info")
        mark.setToolTip(tip)
        mark.setToolTipDuration(_TIP_MS)
        mark.setCursor(Qt.CursorShape.WhatsThisCursor)
        mark.setFixedSize(16, 16)
        mark.setAlignment(Qt.AlignmentFlag.AlignCenter)
        mark.setStyleSheet(
            "QLabel#field-info { color: #245743; background: #e7f2ec;"
            " border: 1px solid #245743; border-radius: 8px;"
            " font-size: 10px; font-weight: 700; }"
        )
        row.addWidget(mark)
        row.addStretch(1)
        return host

    def _group(self, title: str, form: QFormLayout) -> QGroupBox:
        box = QGroupBox(title)
        box.setLayout(form)
        return box

    def _collapse(self, title: str, form: QFormLayout) -> QWidget:
        """A section that starts closed. Opening it shows the fields in ``form``."""
        host = QWidget()
        column = QVBoxLayout(host)
        column.setContentsMargins(0, 8, 0, 0)
        column.setSpacing(4)
        toggle = QToolButton()
        toggle.setObjectName("advanced-toggle")
        toggle.setText(title)
        toggle.setCheckable(True)
        toggle.setChecked(False)
        toggle.setArrowType(Qt.ArrowType.RightArrow)
        toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        toggle.setStyleSheet("QToolButton { border: none; font-weight: 600; padding: 2px 0; }")
        toggle.setToolTip("More settings for this section. Closed until you open it.")
        toggle.setToolTipDuration(_TIP_MS)
        body = QWidget()
        body.setLayout(form)
        body.setVisible(False)

        def show_body(opened: bool) -> None:
            toggle.setArrowType(Qt.ArrowType.DownArrow if opened else Qt.ArrowType.RightArrow)
            body.setVisible(opened)

        toggle.toggled.connect(show_body)
        column.addWidget(toggle)
        column.addWidget(body)
        return host

    def _folder_row(self, edit: QLineEdit) -> QWidget:
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        browse = QPushButton("Browse")
        browse.clicked.connect(lambda _checked=False, field=edit: self._browse_dir(field))
        layout.addWidget(edit, 1)
        layout.addWidget(browse)
        return row

    def _file_row(self, edit: QLineEdit, browse) -> QWidget:
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        button = QPushButton("Browse")
        button.clicked.connect(browse)
        layout.addWidget(edit, 1)
        layout.addWidget(button)
        return row

    def _browse_reference(self) -> None:
        start = self.targets.text().strip()
        folder = project_path(start) if start else repo_root()
        directory = str(folder if folder.is_dir() else repo_root())
        chosen, _selected = QFileDialog.getOpenFileName(
            self,
            "Coordinate reference",
            directory,
            "FASTA (*.fa *.fasta *.fna);;All files (*)",
        )
        if chosen:
            self.coordinate_reference.setText(Path(chosen).name)

    def _blast_row(self) -> QWidget:
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        browse = QPushButton("Browse")
        browse.clicked.connect(self._browse_blast)
        layout.addWidget(self.broader_db, 1)
        layout.addWidget(browse)
        return row

    def _choice(self, *options: str) -> QComboBox:
        box = QComboBox()
        box.setEditable(True)
        box.addItems(options)
        return box

    def _fixed_choice(self, *options: str) -> QComboBox:
        box = QComboBox()
        box.addItems(options)
        return box

    def _accession_box(self) -> QPlainTextEdit:
        box = QPlainTextEdit()
        box.setPlaceholderText("GCF_000219625.1")
        box.setFixedHeight(72)
        box.setTabChangesFocus(True)
        return box

    def _panel_block(
        self,
        kind: QComboBox,
        folder: QLineEdit,
        accessions: QPlainTextEdit,
        note: QLabel,
        panel_name: str,
    ) -> QWidget:
        host = QWidget()
        layout = QVBoxLayout(host)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        folder_row = self._folder_row(folder)
        note.setWordWrap(True)
        note.setStyleSheet("color: #5c5c5c;")
        layout.addWidget(kind)
        layout.addWidget(folder_row)
        layout.addWidget(accessions)
        layout.addWidget(note)

        def sync() -> None:
            use_accessions = kind.currentText() == "NCBI accessions"
            folder_row.setVisible(not use_accessions)
            accessions.setVisible(use_accessions)
            self._refresh_panel_note(kind, folder, accessions, note, panel_name)

        kind.currentTextChanged.connect(lambda _text: sync())
        folder.textChanged.connect(lambda _text: sync())
        accessions.textChanged.connect(sync)
        self.archive_label.textChanged.connect(lambda _text: sync())
        self.output_prefix.textChanged.connect(lambda _text: sync())
        sync()
        return host

    def _refresh_panel_note(
        self,
        kind: QComboBox,
        folder: QLineEdit,
        accessions: QPlainTextEdit,
        note: QLabel,
        panel_name: str,
    ) -> None:
        source = "accessions" if kind.currentText() == "NCBI accessions" else "folder"
        name = run_download_name(self.archive_label.text(), self.output_prefix.text())
        download = f"test_data/ncbi/{name}/{panel_name}"
        note.setText(panel_summary(source, folder.text(), accessions.toPlainText(), download))

    def _int_box(self, low: int, high: int) -> QSpinBox:
        box = QSpinBox()
        box.setRange(low, high)
        return box

    def _float_box(self, low: float, high: float, step: float, decimals: int) -> QDoubleSpinBox:
        box = QDoubleSpinBox()
        box.setRange(low, high)
        box.setSingleStep(step)
        box.setDecimals(decimals)
        return box

    def _browse_dir(self, edit: QLineEdit) -> None:
        start = edit.text().strip()
        folder = project_path(start) if start else repo_root()
        if not folder.exists():
            folder = repo_root()
        chosen = QFileDialog.getExistingDirectory(self, "Choose folder", str(folder))
        if chosen:
            edit.setText(chosen)

    def _browse_blast(self) -> None:
        start = self.broader_db.text().strip()
        directory = str(project_path(start).parent) if start else str(repo_root())
        chosen, _selected = QFileDialog.getOpenFileName(
            self,
            "BLAST database",
            directory,
            "BLAST database (*.nal *.nin *.nsq);;All files (*)",
        )
        if chosen:
            self.broader_db.setText(blast_db_prefix(chosen))

    def _choose_config(self) -> None:
        start = str(self._config_path.parent if self._config_path else repo_root())
        chosen, _selected = QFileDialog.getOpenFileName(
            self, "Load config", start, "JSON (*.json)"
        )
        if chosen:
            self._load_path(Path(chosen))

    def _load_path(self, path: Path, *, quiet: bool = False) -> None:
        try:
            cfg = load_config(path)
            form = RunForm.from_config(cfg)
        except (OSError, ValueError, UnicodeError) as exc:
            if not quiet:
                QMessageBox.warning(self, "Could not load config", str(exc))
            else:
                self._log.appendPlainText(f"could not load {path}: {exc}")
            return
        self._raw = cfg
        self._config_path = path
        self._fill(form)
        self._path_label.setText(str(path))
        self._log.appendPlainText(f"loaded {path}")
        self._note_panels(cfg)

    def _fill(self, form: RunForm) -> None:
        self._set_panel_kind(self.targets_kind, form.targets_kind)
        self.targets.setText(form.targets)
        self.targets_accessions.setPlainText(form.targets_accessions)
        self._set_panel_kind(self.neighbors_kind, form.neighbors_kind)
        self.neighbors.setText(form.neighbors)
        self.neighbors_accessions.setPlainText(form.neighbors_accessions)
        self.output_prefix.setText(form.output_prefix)
        self.archive_label.setText(form.archive_label)
        self._set_choice(self.marker_type, form.marker_type)
        self.diversity.blockSignals(True)
        self._set_choice(self.diversity, "Virus" if form.diversity == "virus" else "Conserved")
        self.diversity.blockSignals(False)
        self._set_choice(self.assay, form.assay)
        self.target_species.setText(form.target_species)
        self.identity_enabled.setChecked(form.identity_enabled)
        self.local_identity.setChecked(form.local_identity)
        self.min_ani.setValue(form.min_ani)
        self.coordinate_reference.setText(form.coordinate_reference)
        self.genmap_enabled.setChecked(form.genmap_enabled)
        self.genmap_index.setText(form.genmap_index)
        self.genmap_k.setValue(form.genmap_k)
        self.genmap_e.setValue(form.genmap_e)
        self.neighbor_per_species.setValue(form.neighbor_per_species)
        self.target_index_genomes.setValue(form.target_index_genomes)
        self.min_length.setValue(form.min_length)
        self.max_length.setValue(form.max_length)
        self.gc_min.setValue(form.gc_min)
        self.gc_max.setValue(form.gc_max)
        self.mappability_threshold.setValue(form.mappability_threshold)
        self.max_blast_hits.setValue(form.max_blast_hits)
        self.min_target_sensitivity.setValue(form.min_target_sensitivity)
        self.max_scored_contigs.setValue(form.max_scored_contigs)
        self.min_tm.setValue(form.min_tm)
        self.opt_tm.setValue(form.opt_tm)
        self.max_tm.setValue(form.max_tm)
        self.product_min.setValue(form.product_min)
        self.product_max.setValue(form.product_max)
        self.num_return.setValue(form.num_return)
        self.template_flank.setValue(form.template_flank)
        self.min_site_conservation.setValue(form.min_site_conservation)
        self.primer_min_size.setValue(form.primer_min_size)
        self.primer_opt_size.setValue(form.primer_opt_size)
        self.primer_max_size.setValue(form.primer_max_size)
        self.probe_min_size.setValue(form.probe_min_size)
        self.probe_opt_size.setValue(form.probe_opt_size)
        self.probe_max_size.setValue(form.probe_max_size)
        self.probe_min_tm.setValue(form.probe_min_tm)
        self.probe_opt_tm.setValue(form.probe_opt_tm)
        self.probe_max_tm.setValue(form.probe_max_tm)
        self._guppy_model = form.guppy_model
        self._training_path = form.training_path
        self.blast_enabled.setChecked(form.blast_enabled)
        self.exclude_target.setChecked(form.exclude_target)
        self.broader_db.setText(form.broader_db)
        self.evalue.setText(f"{form.evalue:.6g}")
        self.min_identity.setValue(form.min_identity)
        self.min_query_coverage.setValue(form.min_query_coverage)
        self.include_probe.setChecked(form.include_probe)
        self.k.setValue(form.k)
        self.min_target_fraction.setValue(form.min_target_fraction)
        self.min_region_length.setValue(form.min_region_length)
        self.max_gap.setValue(form.max_gap)
        self.max_candidates.setValue(form.max_candidates)
        self.target_mismatches.setValue(form.target_mismatches)
        self.neighbor_mismatches.setValue(form.neighbor_mismatches)
        self.explore_regions.setValue(form.explore_regions)
        self.penalty_slots.setValue(form.penalty_slots)
        self.novel_slots.setValue(form.novel_slots)
        self.explore_seed.setText(form.explore_seed)
        self.pool_enabled.setChecked(form.pool_enabled)
        self.pool_repo.setText(form.pool_repo)
        self.pool_contribute.setChecked(form.pool_contribute)
        self.pool_token.clear()
        self._refresh_pool_status()
        self.fresh_run.setChecked(form.fresh)
        self.dry_run.setChecked(form.dry_run)
        self.open_results.setChecked(form.open_results)
        self.show_tool_output.setChecked(form.show_tool_output)

    def _panel_kind(self, box: QComboBox) -> str:
        return "accessions" if box.currentText() == "NCBI accessions" else "folder"

    def _set_panel_kind(self, box: QComboBox, kind: str) -> None:
        self._set_choice(box, "NCBI accessions" if kind == "accessions" else "Folder")

    def _apply_diversity_choice(self, text: str) -> None:
        """Fill the within-species fields when the user picks Conserved or Virus."""
        if text == "Virus":
            self.min_target_fraction.setValue(0.5)
            self.min_site_conservation.setValue(0.5)
            self.min_target_sensitivity.setValue(0.8)
            self.max_gap.setValue(5)
            self.genmap_enabled.setChecked(False)
            self.identity_enabled.setChecked(False)
            self.local_identity.setChecked(False)
            return
        self.min_target_fraction.setValue(0.75)
        self.min_site_conservation.setValue(0.85)
        self.min_target_sensitivity.setValue(1.0)
        self.max_gap.setValue(0)
        if sys.platform != "win32":
            self.genmap_enabled.setChecked(True)

    def _set_choice(self, box: QComboBox, value: str) -> None:
        index = box.findText(value)
        if index < 0:
            box.addItem(value)
            index = box.findText(value)
        box.setCurrentIndex(index)

    def _read_form(self) -> RunForm:
        try:
            evalue = float(self.evalue.text().strip())
        except ValueError as exc:
            raise ValueError("BLAST e-value must be a number") from exc
        seed = self.explore_seed.text().strip()
        if seed:
            try:
                int(seed)
            except ValueError as exc:
                raise ValueError("Explore seed must be a whole number, or blank") from exc
        return RunForm(
            targets=self.targets.text(),
            targets_kind=self._panel_kind(self.targets_kind),
            targets_accessions=self.targets_accessions.toPlainText(),
            neighbors=self.neighbors.text(),
            neighbors_kind=self._panel_kind(self.neighbors_kind),
            neighbors_accessions=self.neighbors_accessions.toPlainText(),
            output_prefix=self.output_prefix.text(),
            archive_label=self.archive_label.text(),
            marker_type=self.marker_type.currentText().strip(),
            diversity="virus" if self.diversity.currentText() == "Virus" else "conserved",
            assay=self.assay.currentText().strip(),
            target_species=self.target_species.text(),
            identity_enabled=self.identity_enabled.isChecked(),
            local_identity=self.local_identity.isChecked(),
            min_ani=self.min_ani.value(),
            coordinate_reference=self.coordinate_reference.text(),
            genmap_enabled=False if sys.platform == "win32" else self.genmap_enabled.isChecked(),
            genmap_index=self.genmap_index.text(),
            neighbor_per_species=self.neighbor_per_species.value(),
            target_index_genomes=self.target_index_genomes.value(),
            genmap_k=self.genmap_k.value(),
            genmap_e=self.genmap_e.value(),
            min_length=self.min_length.value(),
            max_length=self.max_length.value(),
            gc_min=self.gc_min.value(),
            gc_max=self.gc_max.value(),
            mappability_threshold=self.mappability_threshold.value(),
            max_blast_hits=self.max_blast_hits.value(),
            min_target_sensitivity=self.min_target_sensitivity.value(),
            max_scored_contigs=self.max_scored_contigs.value(),
            min_tm=self.min_tm.value(),
            opt_tm=self.opt_tm.value(),
            max_tm=self.max_tm.value(),
            product_min=self.product_min.value(),
            product_max=self.product_max.value(),
            num_return=self.num_return.value(),
            template_flank=self.template_flank.value(),
            min_site_conservation=self.min_site_conservation.value(),
            primer_min_size=self.primer_min_size.value(),
            primer_opt_size=self.primer_opt_size.value(),
            primer_max_size=self.primer_max_size.value(),
            probe_min_size=self.probe_min_size.value(),
            probe_opt_size=self.probe_opt_size.value(),
            probe_max_size=self.probe_max_size.value(),
            probe_min_tm=self.probe_min_tm.value(),
            probe_opt_tm=self.probe_opt_tm.value(),
            probe_max_tm=self.probe_max_tm.value(),
            blast_enabled=self.blast_enabled.isChecked(),
            exclude_target=self.exclude_target.isChecked(),
            broader_db=self.broader_db.text(),
            evalue=evalue,
            min_identity=self.min_identity.value(),
            min_query_coverage=self.min_query_coverage.value(),
            include_probe=self.include_probe.isChecked(),
            k=self.k.value(),
            min_target_fraction=self.min_target_fraction.value(),
            min_region_length=self.min_region_length.value(),
            max_gap=self.max_gap.value(),
            max_candidates=self.max_candidates.value(),
            target_mismatches=self.target_mismatches.value(),
            neighbor_mismatches=self.neighbor_mismatches.value(),
            guppy_enabled=True,
            guppy_model=getattr(self, "_guppy_model", "source/src/models/guppy.joblib"),
            explore_regions=self.explore_regions.value(),
            penalty_slots=self.penalty_slots.value(),
            novel_slots=self.novel_slots.value(),
            explore_seed=seed,
            training_enabled=True,
            training_path=getattr(self, "_training_path", "source/data/training_data.tsv"),
            pool_enabled=self.pool_enabled.isChecked(),
            pool_repo=self.pool_repo.text(),
            pool_contribute=self.pool_contribute.isChecked(),
            fresh=self.fresh_run.isChecked(),
            dry_run=self.dry_run.isChecked(),
            open_results=self.open_results.isChecked(),
            show_tool_output=self.show_tool_output.isChecked(),
        )

    def _current_config(self) -> dict:
        if self._raw is None:
            raise ValueError("Load a config first")
        cfg = apply_run_form(self._raw, self._read_form())
        validate_config(cfg)
        return cfg

    def _save_to(self, path: Path) -> bool:
        try:
            cfg = self._current_config()
            save_config(path, cfg)
            self._save_pool_token()
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Could not save config", str(exc))
            return False
        self._raw = cfg
        self._config_path = path
        self._path_label.setText(str(path))
        self._log.appendPlainText(f"saved {path}")
        return True

    def _save_pool_token(self) -> None:
        token = self.pool_token.text().strip()
        if not token:
            return
        from genomic_uniquity_pipeline.training_pool import save_token
        save_token(token)
        self.pool_token.clear()
        self._refresh_pool_status()

    def _refresh_pool_status(self) -> None:
        from genomic_uniquity_pipeline.training_pool import token_saved
        if token_saved():
            self.pool_status.setText("A GitHub token is saved on this computer.")
            self.pool_token.setPlaceholderText("saved; paste a new token to replace it")
        else:
            self.pool_status.setText("No GitHub token is saved yet. A public pull does not need one.")
            self.pool_token.setPlaceholderText("Needed for a private pool or to contribute")

    def _pool_config_from_form(self) -> dict:
        if self._raw is None:
            raise ValueError("Load a config first")
        self._save_pool_token()
        return apply_run_form(self._raw, self._read_form())

    def _pull_training_pool(self) -> None:
        try:
            cfg = self._pool_config_from_form()
            cfg.setdefault("training_pool", {})["enabled"] = True
            from genomic_uniquity_pipeline.training_pool import pull_training_pool
            message = pull_training_pool(cfg) or "training pool is off"
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Could not pull the training pool", str(exc))
            return
        self.pool_status.setText(message)
        self._log.appendPlainText(message)
        if "How to fix it:" in message:
            QMessageBox.warning(self, "Could not pull the training pool", message)

    def _contribute_training_pool(self) -> None:
        from genomic_uniquity_pipeline.training_pool import PUBLIC_POOL_DISCLAIMER
        answer = QMessageBox.question(
            self,
            "Contribute to the training pool",
            PUBLIC_POOL_DISCLAIMER + "\n\nUpload the local runs that the pool does not have yet?",
            QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
            QMessageBox.StandardButton.Yes,
        )
        if answer != QMessageBox.StandardButton.Yes:
            return
        try:
            cfg = self._pool_config_from_form()
            cfg.setdefault("training_pool", {})["enabled"] = True
            cfg["training_pool"]["contribute"] = True
            from genomic_uniquity_pipeline.training_pool import contribute_training_pool
            message = contribute_training_pool(cfg) or "training pool contribute is off"
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Could not contribute to the training pool", str(exc))
            return
        self.pool_status.setText(message)
        self._log.appendPlainText(message)
        if "How to fix it:" in message:
            QMessageBox.warning(self, "Could not contribute to the training pool", message)

    def _save_current(self) -> None:
        if self._config_path is None:
            self._save_as_config()
            return
        self._save_to(self._config_path)

    def _save_as_config(self) -> None:
        start = str(self._config_path or default_config_path())
        chosen, _selected = QFileDialog.getSaveFileName(
            self, "Save config", start, "JSON (*.json)"
        )
        if not chosen:
            return
        path = Path(chosen)
        if path.suffix.lower() != ".json":
            path = path.with_suffix(".json")
        self._save_to(path)

    def _reset_to_default(self) -> None:
        answer = QMessageBox.question(
            self,
            "Reset to default",
            "Replace the settings in this window with the starter config?\n\n"
            "Target and neighbor panels go back to empty, and the other fields "
            "return to the values in source/config/default.json. The open config file is overwritten.",
            QMessageBox.StandardButton.Cancel | QMessageBox.StandardButton.Yes,
            QMessageBox.StandardButton.Cancel,
        )
        if answer != QMessageBox.StandardButton.Yes:
            return
        self._apply_starter()

    def _apply_starter(self) -> None:
        path = ensure_starter_config()
        try:
            cfg = load_config(path)
            form = RunForm.from_config(cfg)
        except (OSError, ValueError, UnicodeError) as exc:
            QMessageBox.warning(self, "Could not reset", str(exc))
            return
        self._raw = cfg
        self._fill(form)
        if self._config_path is not None and self._config_path.resolve() != path.resolve():
            try:
                save_config(self._config_path, cfg)
            except OSError as exc:
                QMessageBox.warning(self, "Could not reset", str(exc))
                return
            self._log.appendPlainText(f"reset {self._config_path} from {path}")
        else:
            self._config_path = path
            self._path_label.setText(str(path))
            self._log.appendPlainText(f"loaded starter {path}")
        self._note_panels(cfg)

    def _panel_dirs(self, key: str) -> list[Path]:
        value = (self._raw or {}).get(key)
        if not isinstance(value, list):
            return []
        return [Path(str(item)).expanduser() for item in value if str(item).strip()]

    def _start_run(self) -> None:
        if self._proc.state() != QProcess.ProcessState.NotRunning:
            return
        try:
            if self._raw is None:
                raise ValueError(
                    "No config is loaded.\n\n"
                    "How to fix it: Use Load to open a config file, then start the run."
                )
            cfg = apply_run_form(self._raw, self._read_form())
        except ValueError as exc:
            QMessageBox.warning(self, "Cannot start", str(exc))
            return
        message = preflight_message(cfg)
        if message:
            QMessageBox.warning(self, "Cannot start", message)
            return
        if not self._save_to(self._config_path):
            return
        if not self._confirm_pool_contribute(cfg):
            return
        self._stop_requested = False
        self._elapsed_at = None
        self._remaining_base = None
        self._remaining_at = None
        self._clear_log()
        self._step.setValue(0)
        self._pipeline.setValue(0)
        self._show_stats("—", "—", "—")
        if self._should_exclude_target():
            return
        self._start_pipeline()

    def _should_exclude_target(self) -> bool:
        """Start a BLAST rebuild when the checkbox asks for one. True means the pipeline waits."""
        if not self.blast_enabled.isChecked() or not self.exclude_target.isChecked():
            return False
        pair = exclusion_pair(self.broader_db.text().strip())
        if pair is None:
            QMessageBox.warning(
                self,
                "Cannot exclude this target",
                "The database has to be plant_pathogen_excl_panel, with "
                "plant_pathogen_full beside it. Uncheck "
                "“Exclude this target from the database” to search it unchanged.",
            )
            return True
        source, alias = pair
        taxon = self.target_species.text().strip()
        stamp = current_stamp(source, alias, taxon, self._panel_dirs("targets"), self._panel_dirs("neighbors"))
        if stamp_matches(alias, stamp):
            self._log.appendPlainText("BLAST database already excludes this target")
            return False
        self._set_running(True)
        self._stage.setText("Excluding target from BLAST")
        self._log.appendPlainText(
            f"rebuilding the BLAST database to exclude {taxon or 'the selected panels'}"
        )
        env = QProcessEnvironment.systemEnvironment()
        env.insert("SRC_DB", str(source))
        env.insert("OUT_DB", str(alias))
        env.insert("TARGET_DIRS", "\n".join(str(path) for path in stamp["targets"]))
        env.insert("NEIGHBOR_DIRS", "\n".join(str(path) for path in stamp["neighbors"]))
        env.insert("EXCLUDE_TAXON", taxon)
        env.insert("WRITE_README", "0")
        self._proc.setProcessEnvironment(env)
        self._stdout_buf = ""
        self._stderr_buf = ""
        self._phase = "rebuild"
        script = repo_root() / "DEPENDENCIES" / "rebuild_blast_excl_panel.sh"
        self._proc.start("/bin/bash", [str(script)])
        return True

    def _confirm_pool_contribute(self, cfg: dict) -> bool:
        """Ask before a run uploads rows. False means do not start."""
        pool = cfg.get("training_pool") if isinstance(cfg.get("training_pool"), dict) else {}
        self._skip_pool_contribute = False
        if not pool.get("enabled", True) or not pool.get("contribute", True):
            return True
        from genomic_uniquity_pipeline.training_pool import PUBLIC_POOL_DISCLAIMER
        repo = str(pool.get("repo") or "ejac6002/GUP-training")
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Question)
        box.setWindowTitle("Public training pool")
        box.setText(
            f"This run will append its training rows to {repo} unless you keep it local.\n\n"
            f"{PUBLIC_POOL_DISCLAIMER}"
        )
        upload = box.addButton("Upload after the run", QMessageBox.ButtonRole.AcceptRole)
        keep_local = box.addButton("Keep this run local", QMessageBox.ButtonRole.ActionRole)
        cancel = box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(upload)
        box.setEscapeButton(cancel)
        box.exec()
        clicked = box.clickedButton()
        if clicked is cancel or clicked is None:
            return False
        self._skip_pool_contribute = clicked is keep_local
        return True

    def _start_pipeline(self) -> None:
        env = QProcessEnvironment.systemEnvironment()
        env.insert("GUP_UI_EVENTS", "1")
        if getattr(self, "_skip_pool_contribute", False):
            env.insert("GUP_SKIP_POOL_CONTRIBUTE", "1")
        self._proc.setProcessEnvironment(env)
        self._stdout_buf = ""
        self._stderr_buf = ""
        self._stage.setText("Starting")
        self._set_running(True)
        self._phase = "pipeline"
        self._log.appendPlainText(f"starting {self._config_path}")
        self._proc.start(
            self._python(),
            [
                "-m",
                "genomic_uniquity_pipeline.pipeline",
                "--config",
                str(self._config_path),
                *run_flag_args(self._read_form()),
            ],
        )

    def _python(self) -> str:
        # Same interpreter that opened the window, so the run sees this repo and its packages.
        return os.environ.get("GUP_PYTHON") or sys.executable

    def _stop_run(self) -> None:
        if self._proc.state() == QProcess.ProcessState.NotRunning:
            return
        self._stop_requested = True
        self._stage.setText("Stopping")
        if self._phase == "rebuild":
            message = "stopping the BLAST rebuild"
        else:
            message = "stopping the pipeline"
        self._log.appendPlainText(message)
        if self._phase == "pipeline":
            output = self.output_prefix.text().strip()
            if output:
                try:
                    note_stopped(project_path(output))
                except OSError:
                    pass
        pid = int(self._proc.processId())
        if pid > 0:
            stop_process_tree(pid)
        else:
            self._proc.terminate()

    def _clear_cache_clicked(self) -> None:
        if self._python_running():
            return
        cfg = self._raw
        if cfg is None:
            try:
                cfg = load_config(self._config_path or default_config_path())
            except (OSError, ValueError, UnicodeError) as exc:
                QMessageBox.warning(self, "Could not clear the cache", str(exc))
                return
        from genomic_uniquity_pipeline.disk_cache import clear_project_cache, describe_cache

        summary = describe_cache(cfg, dry_run=True)
        if summary.startswith("The cache is empty"):
            QMessageBox.information(self, "Cache is empty", summary)
            return
        if not self._confirm_clear_cache(summary):
            return
        try:
            message = clear_project_cache(cfg)
        except OSError as exc:
            QMessageBox.warning(self, "Could not clear the cache", str(exc))
            return
        self._log.appendPlainText(message)
        self._show_scroll_text("Cache cleared", message)

    def _confirm_clear_cache(self, summary: str) -> bool:
        """Show the files Clear cache would remove. False means leave them."""
        return self._show_scroll_text(
            "Clear cache",
            summary,
            prompt="Clear these files?",
            confirm=True,
        )

    def _show_scroll_text(
        self,
        title: str,
        text: str,
        *,
        prompt: str = "",
        confirm: bool = False,
    ) -> bool:
        """Show a long report in a fixed-size dialog. The list scrolls."""
        dialog = QDialog(self)
        dialog.setWindowTitle(title)
        dialog.resize(560, 360)
        dialog.setMinimumSize(420, 260)
        dialog.setMaximumSize(640, 420)
        layout = QVBoxLayout(dialog)
        if prompt:
            label = QLabel(prompt)
            label.setWordWrap(True)
            layout.addWidget(label)
        listing = QPlainTextEdit()
        listing.setObjectName("cache-listing")
        listing.setReadOnly(True)
        listing.setPlainText(text)
        listing.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        layout.addWidget(listing, 1)
        if confirm:
            buttons = QDialogButtonBox(
                QDialogButtonBox.StandardButton.Cancel | QDialogButtonBox.StandardButton.Yes
            )
            yes = buttons.button(QDialogButtonBox.StandardButton.Yes)
            yes.setText("Clear")
            cancel = buttons.button(QDialogButtonBox.StandardButton.Cancel)
            cancel.setDefault(True)
            cancel.setAutoDefault(True)
            yes.setAutoDefault(False)
            buttons.accepted.connect(dialog.accept)
            buttons.rejected.connect(dialog.reject)
        else:
            buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
            buttons.accepted.connect(dialog.accept)
        layout.addWidget(buttons)
        return dialog.exec() == QDialog.DialogCode.Accepted

    def _open_results(self) -> None:
        output = self.output_prefix.text().strip()
        html = project_path(output) / "results.html" if output else None
        if html is None or not html.is_file():
            QMessageBox.information(
                self,
                "No results yet",
                "This output folder does not have a results.html yet.",
            )
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(html.resolve())))

    def _read_stdout(self) -> None:
        chunk = bytes(self._proc.readAllStandardOutput()).decode("utf-8", "replace")
        self._stdout_buf += chunk
        lines = self._stdout_buf.split("\n")
        self._stdout_buf = lines.pop()
        self._queue_log([line for line in lines if line.strip()])

    def _read_stderr(self) -> None:
        chunk = bytes(self._proc.readAllStandardError()).decode("utf-8", "replace")
        self._stderr_buf += chunk
        lines = self._stderr_buf.split("\n")
        self._stderr_buf = lines.pop()
        notes: list[str] = []
        for line in lines:
            event = parse_progress_line(line)
            if event is None:
                if line.strip():
                    notes.append(line)
            else:
                self._take_progress_event(event)
        self._queue_log(notes)

    def _take_stderr_line(self, line: str) -> None:
        event = parse_progress_line(line)
        if event is None:
            if line.strip():
                self._queue_log([line])
            return
        self._take_progress_event(event)

    def _take_progress_event(self, event: dict) -> None:
        folders = event.get("panel_folders")
        if isinstance(folders, dict):
            self._adopt_downloaded_panels(folders)
        if "step_frac" in event:
            self._apply_event(event)

    def _adopt_downloaded_panels(self, folders: dict) -> None:
        """Switch an accession panel to the folder its genomes were saved in."""
        if self._raw is None:
            self._raw = {}
        fields = (
            ("targets", self.targets_kind, self.targets),
            ("neighbors", self.neighbors_kind, self.neighbors),
        )
        for key, kind, path_box in fields:
            shown = folders.get(key)
            if not isinstance(shown, str) or not shown.strip():
                continue
            self._raw[key] = [shown]
            self._set_panel_kind(kind, "folder")
            path_box.setText(shown)
            self._log.appendPlainText(f"{key} are now the FASTA files in {shown}")
        self._note_panels(self._raw)

    def _apply_event(self, event: dict) -> None:
        try:
            frac = max(0.0, min(1.0, float(event.get("step_frac", 0))))
            index = int(event.get("stage_index", 0))
            total = max(1, int(event.get("stage_total", 1)))
        except (TypeError, ValueError):
            return
        index = min(index, total)
        stage = str(event.get("stage") or "working")
        self._step.setValue(int(round(frac * 1000)))
        self._step.setFormat(f"{int(round(frac * 100))}%")
        self._pipeline.setMaximum(total)
        self._pipeline.setValue(index)
        self._pipeline.setFormat(f"{index}/{total}")
        label = stage
        item_total = event.get("item_total")
        if isinstance(item_total, int) and item_total > 0:
            done = event.get("item_done", 0)
            item_label = str(event.get("item_label") or "").strip()
            prefix = f"{item_label} " if item_label else ""
            label = f"{stage}  {prefix}{done}/{item_total}"
        self._stage.setText(label)
        clock, cpu, memory = run_stats(event)
        if isinstance(event.get("elapsed"), (int, float)):
            self._elapsed_base = max(0.0, float(event["elapsed"]))
            self._elapsed_at = time.monotonic()
        remaining = event.get("remaining")
        if isinstance(remaining, (int, float)):
            self._remaining_base = max(0.0, float(remaining))
            self._remaining_at = time.monotonic()
            left = format_duration(self._remaining_base)
        else:
            self._remaining_base = None
            self._remaining_at = None
            left = "—"
        self._show_stats(clock, cpu, memory, left)

    def _on_finished(self, code: int, _status) -> None:
        self._flush_buffers()
        if self._phase == "rebuild":
            self._phase = "idle"
            if code == 0 and not self._stop_requested:
                self._log.appendPlainText("BLAST database now excludes this target")
                self._start_pipeline()
                return
            self._set_running(False)
            if self._stop_requested or code in (15, 130, 143):
                self._stage.setText("Stopped")
                self._log.appendPlainText("BLAST exclusion stopped")
            else:
                self._stage.setText("BLAST exclusion failed")
                self._log.appendPlainText(f"BLAST exclusion exited with code {code}")
            return
        self._phase = "idle"
        self._set_running(False)
        # Qt reports a SIGTERM as exit code 15. That is a Stop click, or the
        # same signal from outside. It is not a bad genome file.
        if self._stop_requested or code in (15, 130, 143):
            self._stage.setText("Stopped")
            self._log.appendPlainText("run stopped")
        elif code == 0:
            self._stage.setText("Finished")
            self._step.setValue(1000)
            self._step.setFormat("100%")
            total = self._pipeline.maximum()
            self._pipeline.setValue(total)
            self._pipeline.setFormat(f"{total}/{total}")
            self._log.appendPlainText("run finished")
        else:
            self._show_failure(code)

    def _show_failure(self, code: int) -> None:
        """Show the plain stop message. The log already has the same text."""
        message = failure_dialog_text(self._log.toPlainText())
        self._stage.setText("The run stopped")
        if not message:
            self._stage.setText(f"Exited ({code})")
            self._log.appendPlainText(f"pipeline exited with code {code}")
            message = (
                "The run stopped, and it did not say why.\n\n"
                "How to fix it: Look at the log for the last lines, "
                "and check that the target and neighbor folders contain FASTA files."
            )
        QMessageBox.warning(self, "The run stopped", message)

    def _on_error(self, error) -> None:
        if error == QProcess.ProcessError.FailedToStart:
            if self._phase == "rebuild":
                detail = "could not start the BLAST exclusion"
            else:
                detail = "could not start the pipeline"
            self._phase = "idle"
            self._set_running(False)
            self._stage.setText("Could not start")
            self._log.appendPlainText(self._proc.errorString() or detail)

    def _flush_buffers(self) -> None:
        if self._stdout_buf.strip():
            self._queue_log([self._stdout_buf])
        self._stdout_buf = ""
        if self._stderr_buf.strip():
            self._take_stderr_line(self._stderr_buf)
        self._stderr_buf = ""
        pending = self._pending_log
        self._pending_log = []
        self._log_scheduled = False
        for line in pending:
            self._log.appendPlainText(line)

    def _set_running(self, running: bool) -> None:
        self._form_host.setEnabled(not running)
        self._load.setEnabled(not running)
        self._save.setEnabled(not running)
        self._save_as.setEnabled(not running)
        self._start.setEnabled(not running)
        self._reset.setEnabled(not running)
        self._clear_cache.setEnabled(not running)
        self._stop.setEnabled(running)

    def _note_missing_tools(self) -> None:
        required = _MISSING_TOOLS
        if sys.platform == "win32" or not self.genmap_enabled.isChecked():
            required = tuple(name for name in required if name != "genmap")
        missing = [name for name in required if shutil.which(name) is None]
        if missing:
            if sys.platform == "win32":
                hint = (
                    "Open Genomic Uniquity Pipeline from the Start menu so the Windows tools are available."
                )
            else:
                hint = "Start the app with ./source/run_app.sh so the micromamba env is visible."
            self._log.appendPlainText(
                "missing tools on PATH: " + ", ".join(missing) + ". " + hint
            )

    def _note_panels(self, cfg: dict) -> None:
        for key in ("targets", "neighbors"):
            value = cfg.get(key)
            if isinstance(value, list) and len(value) > 1 and first_folder(value):
                self._log.appendPlainText(
                    f"{key} has {len(value)} folders. The form edits the first. "
                    "Leave it unchanged to keep the rest."
                )

    def _python_running(self) -> bool:
        return self._proc.state() != QProcess.ProcessState.NotRunning

    def closeEvent(self, event) -> None:
        if self._python_running():
            self._proc.terminate()
            if not self._proc.waitForFinished(3000):
                self._proc.kill()
                self._proc.waitForFinished(1000)
        event.accept()
