"""Native window: edit a run, start it, watch progress, open results.html."""
from __future__ import annotations

import html
import os
import shutil
import sys
from pathlib import Path

from PySide6.QtCore import QProcess, QProcessEnvironment, Qt, QUrl
from PySide6.QtGui import QDesktopServices, QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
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
    QVBoxLayout,
    QWidget,
)

from genomic_uniquity_pipeline.app.config_form import (
    RunForm,
    apply_run_form,
    blast_db_prefix,
    default_config_path,
    first_folder,
    load_config,
    repo_root,
    save_config,
)
from genomic_uniquity_pipeline.app.progress import parse_progress_line
from genomic_uniquity_pipeline.pipeline import validate_config

_MISSING_TOOLS = ("genmap", "primer3_core", "seqkit", "blastn")
_TIP_MS = 30_000

# Hover text for each form field. Plain sentences; the window turns them into a tooltip.
FIELD_HELP = {
    "targets": (
        "Folder of target genome assemblies, one FASTA per file. "
        "The assay should detect these genomes.\n\n"
        "Files must sit directly in the folder and end in .fa, .fasta, or .fna. "
        "Subfolders and other files, including .gz and _manifest.tsv, are ignored. "
        "A file may hold several contigs. The first title line should name the organism.\n\n"
        "Gene names in the report come from one of these assemblies: the coordinate "
        "reference when it is set, otherwise the longest assembly."
    ),
    "neighbors": (
        "Folder of off-target genome assemblies, one FASTA per file. "
        "Markers and primers must be absent from these genomes.\n\n"
        "Same file rules as Targets: .fa, .fasta, or .fna directly in the folder. "
        "Subfolders, .gz, and _manifest.tsv are ignored."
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
    "assay": (
        "qpcr asks Primer3 for a primer pair and a probe. The probe stays inside "
        "the unique region; primers may sit in the flanking sequence.\n\n"
        "Any other assay name designs primers only."
    ),
    "target_species": (
        "Genus or species the identity check treats as the target, such as "
        "Clavibacter michiganensis. A genome whose match falls below the ANI "
        "cutoff can be reclassified or excluded.\n\n"
        "Required while the identity check is enabled."
    ),
    "min_length": (
        "Shortest unique region to keep, in base pairs. This is the marker "
        "length, not the PCR product."
    ),
    "max_length": (
        "Longest unique region to keep, in base pairs. Longer regions are "
        "dropped before Primer3. Must be at least the minimum length."
    ),
    "gc_min": "Lowest GC percent allowed in a unique region. Lower regions are dropped.",
    "gc_max": "Highest GC percent allowed in a unique region.",
    "mappability": (
        "Minimum GenMap mappability, from 0 to 1. A unique region is kept only "
        "when its score is at least this high. 1 means the sequence maps to one place."
    ),
    "max_blast_hits": (
        "Most blastn-short hits a pair may have in the broader database and still "
        "pass. 0 allows no off-target hit. Pairs that fail the SeqKit panel test "
        "are not sent to BLAST."
    ),
    "min_target_sensitivity": (
        "Fraction of scored target assemblies that must give the right-size "
        "amplicon, from 0 to 1. 1 requires every scored target."
    ),
    "min_tm": (
        "Lowest primer melting temperature Primer3 may use, in °C. "
        "The probe uses a higher range that stays in the config file."
    ),
    "opt_tm": "Preferred primer melting temperature, in °C.",
    "max_tm": "Highest primer melting temperature Primer3 may use, in °C.",
    "product_min": (
        "Shortest PCR product Primer3 may design, in base pairs. This is the "
        "amplicon, from the forward primer through the reverse primer, not the marker."
    ),
    "product_max": (
        "Longest PCR product Primer3 may design, in base pairs. For qPCR, "
        "100–200 is the usual window; longer products amplify less reliably."
    ),
    "num_return": (
        "How many primer pairs Primer3 may return for each unique region. "
        "The run still stops at the candidate limit in the config."
    ),
    "blast_enabled": (
        "Search each SeqKit-passing pair against the BLAST database with "
        "blastn-short. Uncheck to skip that screen. The neighbor panel test still runs."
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
        "The marker length filters are applied after this."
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
        self._config_path = default_config_path()
        self._stdout_buf = ""
        self._stderr_buf = ""

        self._proc = QProcess(self)
        self._proc.setProcessChannelMode(QProcess.ProcessChannelMode.SeparateChannels)
        self._proc.setWorkingDirectory(str(repo_root()))
        self._proc.readyReadStandardOutput.connect(self._read_stdout)
        self._proc.readyReadStandardError.connect(self._read_stderr)
        self._proc.finished.connect(self._on_finished)
        self._proc.errorOccurred.connect(self._on_error)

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
        self.output_prefix = QLineEdit()
        self.archive_label = QLineEdit()
        self._add_field(panels, "Targets (Inclusive)", self._folder_row(self.targets), "targets")
        self._add_field(panels, "Neighbors (Exclusive)", self._folder_row(self.neighbors), "neighbors")
        self._add_field(panels, "Output", self._folder_row(self.output_prefix), "output")
        self._add_field(panels, "Run name", self.archive_label, "archive_label")
        layout.addWidget(self._group("Panels", panels))

        assay = QFormLayout()
        self.marker_type = self._choice("species_specific", "genus_specific")
        self.assay = self._choice("qpcr")
        self.target_species = QLineEdit()
        self._add_field(assay, "Marker type", self.marker_type, "marker_type")
        self._add_field(assay, "Assay", self.assay, "assay")
        self._add_field(assay, "Target species", self.target_species, "target_species")
        layout.addWidget(self._group("Assay", assay))

        uniqueness = QFormLayout()
        self.k = self._int_box(1, 128)
        self.min_target_fraction = self._float_box(0, 1, 0.05, 2)
        self.min_region_length = self._int_box(1, 100_000)
        self._add_field(uniqueness, "k", self.k, "k")
        self._add_field(uniqueness, "Min target fraction", self.min_target_fraction, "min_target_fraction")
        self._add_field(uniqueness, "Min region length", self.min_region_length, "min_region_length")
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
        self._add_field(filters, "Mappability", self.mappability_threshold, "mappability")
        self._add_field(filters, "Max BLAST hits", self.max_blast_hits, "max_blast_hits")
        self._add_field(filters, "Min sensitivity", self.min_target_sensitivity, "min_target_sensitivity")
        layout.addWidget(self._group("Filters", filters))

        primer3 = QFormLayout()
        self.min_tm = self._float_box(0, 100, 0.5, 1)
        self.opt_tm = self._float_box(0, 100, 0.5, 1)
        self.max_tm = self._float_box(0, 100, 0.5, 1)
        self.product_min = self._int_box(1, 10_000)
        self.product_max = self._int_box(1, 10_000)
        self.num_return = self._int_box(1, 100)
        self._add_field(primer3, "Min Tm", self.min_tm, "min_tm")
        self._add_field(primer3, "Opt Tm", self.opt_tm, "opt_tm")
        self._add_field(primer3, "Max Tm", self.max_tm, "max_tm")
        self._add_field(primer3, "Product min", self.product_min, "product_min")
        self._add_field(primer3, "Product max", self.product_max, "product_max")
        self._add_field(primer3, "Pairs per region", self.num_return, "num_return")
        layout.addWidget(self._group("Primer3", primer3))

        blast = QFormLayout()
        self.blast_enabled = QCheckBox("Screen primers against the BLAST database")
        self.broader_db = QLineEdit()
        self.evalue = QLineEdit()
        self.min_identity = self._float_box(0, 100, 1, 1)
        self.min_query_coverage = self._float_box(0, 1, 0.05, 2)
        self._add_field(blast, "", self.blast_enabled, "blast_enabled")
        self._add_field(blast, "Database", self._blast_row(), "broader_db")
        self._add_field(blast, "E-value", self.evalue, "evalue")
        self._add_field(blast, "Min identity", self.min_identity, "min_identity")
        self._add_field(blast, "Min coverage", self.min_query_coverage, "min_query_coverage")
        layout.addWidget(self._group("BLAST", blast))
        layout.addStretch(1)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(host)
        scroll.setMinimumWidth(460)
        return scroll

    def _build_run(self) -> QWidget:
        host = QWidget()
        layout = QVBoxLayout(host)
        layout.setContentsMargins(8, 12, 12, 12)

        buttons = QHBoxLayout()
        self._load = QPushButton("Load")
        self._save = QPushButton("Save")
        self._save_as = QPushButton("Save as")
        self._start = QPushButton("Start")
        self._stop = QPushButton("Stop")
        self._open = QPushButton("Open results")
        self._start.setDefault(True)
        for button, slot in (
            (self._load, self._choose_config),
            (self._save, self._save_current),
            (self._save_as, self._save_as_config),
            (self._start, self._start_run),
            (self._stop, self._stop_run),
            (self._open, self._open_results),
        ):
            button.clicked.connect(slot)
            buttons.addWidget(button)
        layout.addLayout(buttons)

        self._path_label = QLabel()
        self._path_label.setWordWrap(True)
        self._path_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self._path_label)

        self._stage = QLabel("Idle")
        layout.addWidget(self._stage)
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
        self._log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        font = QFont("Menlo")
        font.setStyleHint(QFont.StyleHint.Monospace)
        font.setPointSize(12)
        self._log.setFont(font)
        layout.addWidget(self._log, 1)
        return host

    def _add_field(self, form: QFormLayout, title: str, widget: QWidget, key: str) -> None:
        tip = _hover(FIELD_HELP[key])
        self._apply_tip(widget, tip)
        form.addRow(self._field_label(title, tip), widget)

    def _apply_tip(self, widget: QWidget, tip: str) -> None:
        fields = [widget, *widget.findChildren(QWidget)]
        for item in fields:
            if isinstance(item, (QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox)):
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

    def _folder_row(self, edit: QLineEdit) -> QWidget:
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        browse = QPushButton("Browse")
        browse.clicked.connect(lambda _checked=False, field=edit: self._browse_dir(field))
        layout.addWidget(edit, 1)
        layout.addWidget(browse)
        return row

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
        if not start or not Path(start).exists():
            start = str(repo_root())
        chosen = QFileDialog.getExistingDirectory(self, "Choose folder", start)
        if chosen:
            edit.setText(chosen)

    def _browse_blast(self) -> None:
        start = self.broader_db.text().strip()
        directory = str(Path(start).parent) if start else str(repo_root())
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
        self.targets.setText(form.targets)
        self.neighbors.setText(form.neighbors)
        self.output_prefix.setText(form.output_prefix)
        self.archive_label.setText(form.archive_label)
        self._set_choice(self.marker_type, form.marker_type)
        self._set_choice(self.assay, form.assay)
        self.target_species.setText(form.target_species)
        self.min_length.setValue(form.min_length)
        self.max_length.setValue(form.max_length)
        self.gc_min.setValue(form.gc_min)
        self.gc_max.setValue(form.gc_max)
        self.mappability_threshold.setValue(form.mappability_threshold)
        self.max_blast_hits.setValue(form.max_blast_hits)
        self.min_target_sensitivity.setValue(form.min_target_sensitivity)
        self.min_tm.setValue(form.min_tm)
        self.opt_tm.setValue(form.opt_tm)
        self.max_tm.setValue(form.max_tm)
        self.product_min.setValue(form.product_min)
        self.product_max.setValue(form.product_max)
        self.num_return.setValue(form.num_return)
        self.blast_enabled.setChecked(form.blast_enabled)
        self.broader_db.setText(form.broader_db)
        self.evalue.setText(f"{form.evalue:.6g}")
        self.min_identity.setValue(form.min_identity)
        self.min_query_coverage.setValue(form.min_query_coverage)
        self.k.setValue(form.k)
        self.min_target_fraction.setValue(form.min_target_fraction)
        self.min_region_length.setValue(form.min_region_length)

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
        return RunForm(
            targets=self.targets.text(),
            neighbors=self.neighbors.text(),
            output_prefix=self.output_prefix.text(),
            archive_label=self.archive_label.text(),
            marker_type=self.marker_type.currentText().strip(),
            assay=self.assay.currentText().strip(),
            target_species=self.target_species.text(),
            min_length=self.min_length.value(),
            max_length=self.max_length.value(),
            gc_min=self.gc_min.value(),
            gc_max=self.gc_max.value(),
            mappability_threshold=self.mappability_threshold.value(),
            max_blast_hits=self.max_blast_hits.value(),
            min_target_sensitivity=self.min_target_sensitivity.value(),
            min_tm=self.min_tm.value(),
            opt_tm=self.opt_tm.value(),
            max_tm=self.max_tm.value(),
            product_min=self.product_min.value(),
            product_max=self.product_max.value(),
            num_return=self.num_return.value(),
            blast_enabled=self.blast_enabled.isChecked(),
            broader_db=self.broader_db.text(),
            evalue=evalue,
            min_identity=self.min_identity.value(),
            min_query_coverage=self.min_query_coverage.value(),
            k=self.k.value(),
            min_target_fraction=self.min_target_fraction.value(),
            min_region_length=self.min_region_length.value(),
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
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Could not save config", str(exc))
            return False
        self._raw = cfg
        self._config_path = path
        self._path_label.setText(str(path))
        self._log.appendPlainText(f"saved {path}")
        return True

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

    def _start_run(self) -> None:
        if self._proc.state() != QProcess.ProcessState.NotRunning:
            return
        if not self._save_to(self._config_path):
            return
        env = QProcessEnvironment.systemEnvironment()
        env.insert("GUP_UI_EVENTS", "1")
        limit = os.environ.get("CPU_LIMIT_PERCENT", "95")
        self._proc.setProcessEnvironment(env)
        self._stdout_buf = ""
        self._stderr_buf = ""
        self._step.setValue(0)
        self._pipeline.setValue(0)
        self._stage.setText("Starting")
        self._set_running(True)
        self._log.appendPlainText(f"starting {self._config_path}")
        self._proc.start(
            self._python(),
            [
                "-m",
                "genomic_uniquity_pipeline.cpu_limit",
                "--limit",
                limit,
                "--",
                self._python(),
                "-m",
                "genomic_uniquity_pipeline.pipeline",
                "--config",
                str(self._config_path),
                "--no-open-results",
                "--no-show-tool-output",
            ],
        )

    def _python(self) -> str:
        # Same interpreter that opened the window, so the run sees this repo and its packages.
        return os.environ.get("GUP_PYTHON") or sys.executable

    def _stop_run(self) -> None:
        if self._proc.state() == QProcess.ProcessState.NotRunning:
            return
        self._stage.setText("Stopping")
        self._log.appendPlainText("stopping the pipeline")
        self._proc.terminate()

    def _open_results(self) -> None:
        output = self.output_prefix.text().strip()
        html = Path(output).expanduser() / "results.html" if output else None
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
        for line in lines:
            if line.strip():
                self._log.appendPlainText(line)

    def _read_stderr(self) -> None:
        chunk = bytes(self._proc.readAllStandardError()).decode("utf-8", "replace")
        self._stderr_buf += chunk
        lines = self._stderr_buf.split("\n")
        self._stderr_buf = lines.pop()
        for line in lines:
            self._take_stderr_line(line)

    def _take_stderr_line(self, line: str) -> None:
        event = parse_progress_line(line)
        if event is None:
            if line.strip():
                self._log.appendPlainText(line)
            return
        self._apply_event(event)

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
        elapsed = event.get("elapsed")
        if isinstance(elapsed, (int, float)):
            label = f"{label}  {elapsed:g}s"
        self._stage.setText(label)

    def _on_finished(self, code: int, _status) -> None:
        self._flush_buffers()
        self._set_running(False)
        if code == 0:
            self._stage.setText("Finished")
            self._step.setValue(1000)
            self._step.setFormat("100%")
            total = self._pipeline.maximum()
            self._pipeline.setValue(total)
            self._pipeline.setFormat(f"{total}/{total}")
            self._log.appendPlainText("run finished")
        elif code in (130, 143):
            self._stage.setText("Stopped")
            self._log.appendPlainText("run stopped")
        else:
            self._stage.setText(f"Exited ({code})")
            self._log.appendPlainText(f"pipeline exited with code {code}")

    def _on_error(self, error) -> None:
        if error == QProcess.ProcessError.FailedToStart:
            self._set_running(False)
            self._stage.setText("Could not start")
            self._log.appendPlainText(self._proc.errorString() or "could not start the pipeline")

    def _flush_buffers(self) -> None:
        if self._stdout_buf.strip():
            self._log.appendPlainText(self._stdout_buf)
        self._stdout_buf = ""
        if self._stderr_buf.strip():
            self._take_stderr_line(self._stderr_buf)
        self._stderr_buf = ""

    def _set_running(self, running: bool) -> None:
        self._form_host.setEnabled(not running)
        self._load.setEnabled(not running)
        self._save.setEnabled(not running)
        self._save_as.setEnabled(not running)
        self._start.setEnabled(not running)
        self._stop.setEnabled(running)

    def _note_missing_tools(self) -> None:
        missing = [name for name in _MISSING_TOOLS if shutil.which(name) is None]
        if missing:
            self._log.appendPlainText(
                "missing tools on PATH: " + ", ".join(missing)
                + ". Start the app with ./run_app.sh so the micromamba env is visible."
            )

    def _note_panels(self, cfg: dict) -> None:
        for key in ("targets", "neighbors"):
            value = cfg.get(key)
            if isinstance(value, dict) and value.get("accessions"):
                self._log.appendPlainText(
                    f"{key} is an NCBI accession list ({len(value['accessions'])}). "
                    "Pick a folder to use FASTA files instead."
                )
            elif isinstance(value, list) and len(value) > 1 and first_folder(value):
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
