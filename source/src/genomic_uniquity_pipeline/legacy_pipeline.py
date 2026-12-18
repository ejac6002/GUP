#legacy_pipeline.py- Independent diagnostic-primer discovery and evaluation pipeline
"""

Unique-region discovery is internal: M.U.P. (Marker Uniquity Probability) in
kmer_uniqueness.py finds regions shared by targets and absent from neighbors.

External scientific engines remain dependencies:
- primer3_core:     design conventional PCR or qPCR primer sets
- seqkit locate:    in-silico PCR (all primer sites, paired into products) for
                    sensitivity and specificity tests

This is an early prototype. In-silico results may vary in accuracy.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import datetime as dt
import html
import json
import logging
import math
import random
import re
import shlex
import shutil
import subprocess
import threading
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Iterable, Sequence

from .cpu_limit import processor_count, run_adaptive_pool

from .adapters import UNKNOWN_SPECIES, execute, format_species_counts, species_from_title
from .tool_output import append_tool_output, tool_output_enabled

#DNA letters accepted in fasta files, including "IUPAC ambiguity letters"
DNA = re.compile(r"^[ACGTRYSWKMBDHVN.-]+$", re.I)

#Errors specific to this pipeline. ``fix`` is the plain-language next step.
class PipelineError(RuntimeError):
    def __init__(self, problem: str, fix: str | None = None):
        self.problem = problem
        self.fix = fix
        text = problem.rstrip()
        if fix:
            text = f"{text}\n\nHow to fix it: {fix.strip()}"
        super().__init__(text)


def format_run_failure(exc: BaseException) -> str:
    """Plain description of a failed run, for the log and the app dialog."""
    if isinstance(exc, PipelineError):
        body = str(exc).strip()
        if "How to fix it:" not in body:
            body += (
                "\n\nHow to fix it: Check the genome files and the settings named in the message, "
                "then start the run again."
            )
    elif isinstance(exc, json.JSONDecodeError):
        body = (
            f"The config file is not valid JSON (line {exc.lineno}, column {exc.colno}).\n\n"
            "How to fix it: Open the config and fix the punctuation near that line. "
            "A missing comma or an extra comma is the usual cause."
        )
    elif isinstance(exc, FileNotFoundError):
        missing = exc.filename or str(exc)
        body = (
            f"A required file or program was not found: {missing}\n\n"
            "How to fix it: If this is a genome file, point Targets and Neighbors at folders "
            "of FASTA files that exist. If this is a program name, start the app with "
            "./source/run_app.sh so the tools are on the PATH."
        )
    elif isinstance(exc, ValueError):
        text = str(exc).strip()
        body = text if "How to fix it:" in text else (
            f"{text}\n\nHow to fix it: Change the setting named in the message, "
            "save the config, and start the run again."
        )
    elif isinstance(exc, OSError):
        import errno

        if getattr(exc, "errno", None) == errno.ENOSPC:
            body = (
                "The run stopped because the disk is full.\n\n"
                "How to fix it: Free space on that disk, or use Clear cache to remove "
                "downloads, GenMap indexes, and other files a later run can rebuild. "
                "Then start the run again."
            )
        else:
            body = (
                f"The run could not read or write a file: {exc}\n\n"
                "How to fix it: Check that the output folder is writable and that the "
                "genome files are not open in another program."
            )
    else:
        body = (
            "Something unexpected went wrong.\n\n"
            "How to fix it: Send the technical detail below to the person who set up the program.\n\n"
            f"Technical detail: {type(exc).__name__}: {exc}"
        )
    if body.startswith("The run stopped."):
        return body
    return "The run stopped.\n\n" + body


_TOOL_STEPS = {
    "primer3_core": ("Primer3", "designing primers"),
    "genmap": ("GenMap", "scoring mappability"),
    "seqkit": ("SeqKit", "testing primers against the panel"),
    "blastn": ("BLAST", "searching the database"),
    "makeblastdb": ("BLAST", "building the database"),
    "datasets": ("NCBI Datasets", "downloading genomes"),
}


def explain_tool_failure(cmd: Sequence[str], exc: BaseException) -> PipelineError:
    """Turn a raw tool failure into a message that says which step broke."""
    tool = Path(str(cmd[0])).name if cmd else "program"
    tool_key = tool[:-4] if tool.lower().endswith(".exe") else tool
    title, step = _TOOL_STEPS.get(tool_key, (tool, "this step"))
    detail = str(exc).strip()
    if len(detail) > 600:
        detail = detail[:600].rstrip() + "…"
    return PipelineError(
        f"{title} failed while {step}.\n\n{detail}",
        "Check that the tool is installed and that the app was started from its launcher "
        "(./source/run_app.sh on a Mac, the Start menu shortcut on Windows). "
        "If the detail mentions a missing file, an empty sequence, or a character that is not DNA, "
        "replace that genome file and start the run again.",
    )

#a FASTA record used while reading and checking sequences
@dataclass(frozen=True)
class FastaRecord:
    id: str
    description: str
    sequence: str

#One primer pair returned by Primer3
@dataclass(frozen=True)
class PrimerSet:
    candidate_id: str
    template_id: str
    left: str
    right: str
    internal: str | None
    left_tm: float
    right_tm: float
    internal_tm: float | None
    left_gc: float
    right_gc: float
    product_size: int
    penalty: float
    template_sequence: str
    mup_conservation_pct: float | None = None #lower bound on targets carrying all oligos, from M.U.P. k-mers
    left_start: int | None = None #0-based start of the forward primer on the template
    right_start: int | None = None #0-based position of the reverse primer's 5' base on the template

#The result of testing one primer against one assembly
@dataclass(frozen=True)
class AmpliconResult:
    candidate_id: str
    panel: str
    assembly: str
    mismatches: int
    hit: bool
    lengths: tuple[int, ...]
    correct_size_hit: bool
    output_file: str
    error: str | None = None
    # False only when this assembly was searched and at least one primer was absent.
    # The default keeps older results, where a miss means the primers did not amplify.
    primers_found: bool = True

#Use same time standard each run record
def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat()

#Read FASTA records and check that their DNA letters are valid
def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name = description = None
    chunks: list[str] = []
    with path.open(encoding="utf-8") as fh:
        for number, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                #FASTA headers start records.
                if name is not None:
                    records.append(FastaRecord(name, description or name, "".join(chunks).upper()))
                description = line[1:].strip()
                if not description:
                    raise PipelineError(
                        f"The genome file {path.name} has an empty name on line {number}.",
                        "Each sequence must start with a header line that begins with > and includes a name.",
                    )
                name = description.split()[0]
                chunks = []
            else:
                if name is None:
                    raise PipelineError(
                        f"The genome file {path.name} has sequence before its first header, on line {number}.",
                        "Put a header line beginning with > before the sequence, then start the run again.",
                    )
                if not DNA.fullmatch(line):
                    bad = next((ch for ch in line if not DNA.fullmatch(ch)), "?")
                    raise PipelineError(
                        f"The genome file {path.name} has a character that is not DNA ({bad!r}) on line {number}.",
                        "Remove protein sequence, numbers, or other letters. "
                        "Genome files should contain A, C, G, T, and the usual ambiguity letters only.",
                    )
                chunks.append(line.replace("-", "").replace(".",""))
    if name is not None:
        records.append(FastaRecord(name, description or name, "".join(chunks).upper()))
    if not records or any(not r.sequence for r in records):
        raise PipelineError(
            f"The genome file {path.name} has no usable DNA sequence.",
            "Replace it with a FASTA file that has a header and a sequence, or remove it from the folder.",
        )
    return records

#write FASTA in a consistent format for the outside tools.
def write_fasta(records: Iterable[FastaRecord], path: Path, width: int = 80) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for rec in records:
            fh.write(f">{rec.description}\n")
            for i in range(0, len(rec.sequence), width):
                fh.write(rec.sequence[i:i + width] + "\n")


def _fasta_header_summary(path: Path) -> tuple[str, int]:
    """Return (first header description, sequence count) without loading sequences."""
    first = ""
    count = 0
    with path.open(encoding="utf-8") as fh:
        for raw in fh:
            if not raw.startswith(">"):
                continue
            count += 1
            if not first:
                first = raw[1:].strip()
    return first, count


def assembly_accession(name: str) -> str:
    """Genome id from an assembly file name: ``GCF_059725325.1_ASM....fna`` -> ``GCF_059725325.1``."""
    stem = Path(name).name
    for suffix in (".fna.gz", ".fasta.gz", ".fa.gz", ".fna", ".fasta", ".fa"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    prefix, _, rest = stem.partition("_")
    accession, sep, _ = rest.partition("_")
    if prefix in {"GCF", "GCA"} and sep and accession[:1].isdigit():
        return f"{prefix}_{accession}"
    return stem


def organism_strain(header: str) -> str:
    """Organism and strain from a FASTA title, dropping contig and sequence-type words.

    ``NZ_X.1 Clavibacter michiganensis strain C8 1, whole genome`` becomes
    ``Clavibacter michiganensis strain C8``.
    """
    stop = {
        "whole", "genome", "shotgun", "sequence", "chromosome", "complete",
        "plasmid", "contig", "scaffold", "dna", "circular",
    }
    words = [word.strip(",;[]") for word in header.lstrip(">").split()]
    words = [word for word in words if word]
    if words and any(char.isdigit() for char in words[0]):
        words = words[1:]
    while words and words[0].rstrip(":") in {"UNVERIFIED", "MAG", "TPA", "TPA_asm", "TPA_inf", "TPA_exp"}:
        words = words[1:]
    kept: list[str] = []
    for word in words:
        low = word.lower()
        if low in stop or low.startswith("contig") or low.startswith("scaffold"):
            break
        if "_" in word and any(char.isdigit() for char in word):
            break
        kept.append(word)
    if "strain" in kept:
        index = kept.index("strain")
        strain: list[str] = []
        for token in kept[index + 1:]:
            if strain and token.isdigit() and any(char.isdigit() for char in strain[-1]):
                break
            if len(token) > 12:
                break
            strain.append(token)
        kept = kept[: index + 1] + strain
    return " ".join(kept)


def distinguishing_name(header: str) -> str:
    """Isolate or strain only, so a repeated species name is not stored on every genome.

    ``Wheat streak mosaic virus isolate Czech`` becomes ``Czech``.
    ``Wheat streak mosaic virus isolate SH02_19`` becomes ``SH02_19``.
    ``Clavibacter michiganensis strain C8`` becomes ``C8``.
    A title with neither word keeps the organism text from ``organism_strain``.
    """
    stop = {
        "whole", "genome", "shotgun", "sequence", "chromosome", "complete",
        "plasmid", "contig", "scaffold", "dna", "circular",
    }
    words = [word.strip(",;[]") for word in header.lstrip(">").split()]
    words = [word for word in words if word]
    if words and any(char.isdigit() for char in words[0]):
        words = words[1:]
    for key in ("isolate", "strain"):
        if key not in words:
            continue
        tail: list[str] = []
        for token in words[words.index(key) + 1:]:
            low = token.lower()
            if low in stop or low.startswith("contig") or low.startswith("scaffold"):
                break
            if tail and token.isdigit() and any(char.isdigit() for char in tail[-1]):
                break
            tail.append(token)
        if tail:
            return " ".join(tail)
        if key == "strain" and words[: words.index(key)][-1:] == ["type"]:
            return "type strain"
    return organism_strain(header)


def strain_by_accession(paths: Sequence[Path]) -> dict[str, str]:
    """Assembly accession -> organism and strain from the first FASTA header."""
    labels: dict[str, str] = {}
    for path in paths:
        try:
            with Path(path).open(encoding="utf-8", errors="replace") as fh:
                header = fh.readline()
        except OSError:
            continue
        label = organism_strain(header) if header.startswith(">") else ""
        if label:
            labels[assembly_accession(Path(path).name)] = label
    return labels


def with_missing_strains(text: str, strains: dict[str, str]) -> str:
    """Append each missing genome's strain. Accessions with no strain stay bare."""
    if not text.startswith("missing:"):
        return text
    head, sep, tail = text.partition(" | ")
    labeled: list[str] = []
    for accession in head[len("missing:"):].strip().split("; "):
        if not accession:
            continue
        strain = strains.get(accession)
        labeled.append(f"{accession} ({strain})" if strain else accession)
    missing = "missing: " + "; ".join(labeled)
    return missing + (sep + tail if sep else "")


def format_seqkit_hits(missing_genomes: Sequence[str], neighbor_species: dict[str, int]) -> str:
    """Target genomes that missed a strict hit, then neighbor species in off_target_count."""
    parts: list[str] = []
    if missing_genomes:
        parts.append("missing: " + "; ".join(missing_genomes))
    neighbors = format_species_counts(neighbor_species)
    if neighbors:
        parts.append("neighbors: " + neighbors)
    return " | ".join(parts)


def assembly_species(paths: Sequence[Path]) -> dict[str, str]:
    """Assembly file name -> species named in its first FASTA header."""
    species: dict[str, str] = {}
    for path in paths:
        try:
            with Path(path).open(encoding="utf-8", errors="replace") as fh:
                header = fh.readline()
        except OSError:
            continue
        name = species_from_title(header.lstrip(">")) if header.startswith(">") else None
        if name:
            species[Path(path).name] = name
    return species


_PANEL_TSV_FIELDS = [
    "role", "file", "accession", "organism", "isolate", "host", "location",
    "contigs", "length_bp", "gc_percent",
]


def _inventory_panel_tsv(paths: Sequence[Path]) -> Path | None:
    """A hand-written panel.tsv sitting beside the targets and neighbors folders."""
    seen: set[Path] = set()
    for path in paths:
        folder = Path(path).parent
        if folder in seen:
            continue
        seen.add(folder)
        if folder.name not in {"targets", "neighbors"}:
            continue
        candidate = folder.parent / "panel.tsv"
        if candidate.is_file():
            return candidate
    return None


def _panel_tsv_row(path: Path, role: str) -> dict[str, object]:
    header = ""
    contigs = 0
    length = 0
    gc_bases = 0
    counted = 0
    try:
        with Path(path).open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    contigs += 1
                    if not header:
                        header = line[1:].strip()
                    continue
                sequence = "".join(line.split()).upper()
                length += len(sequence)
                counted += sum(sequence.count(base) for base in "ACGT")
                gc_bases += sequence.count("G") + sequence.count("C")
    except OSError:
        header, contigs, length, counted, gc_bases = "", 0, 0, 0, 0
    words = header.split()
    isolate = distinguishing_name(header) if "isolate" in words or "strain" in words else ""
    organism = species_from_title(header) or ""
    if isolate == organism:
        isolate = ""
    gc_percent = f"{(100.0 * gc_bases / counted):.2f}" if counted else ""
    return {
        "role": role,
        "file": Path(path).name,
        "accession": assembly_accession(Path(path).name),
        "organism": organism,
        "isolate": isolate,
        "host": "",
        "location": "",
        "contigs": contigs,
        "length_bp": length,
        "gc_percent": gc_percent,
    }


def write_panel_tsv(
    target_paths: Sequence[Path],
    neighbor_paths: Sequence[Path],
    work: Path,
) -> Path | None:
    """Write panel.tsv next to the report.

    A panel.tsv already beside the source folders is copied, so host and location
    stay as recorded. Otherwise the file is built from the FASTAs in this run.
    """
    paths = [Path(path) for path in [*target_paths, *neighbor_paths]]
    if not paths:
        return None
    destination = Path(work) / "panel.tsv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    source = _inventory_panel_tsv(paths)
    if source is not None and source.resolve() != destination.resolve():
        shutil.copyfile(source, destination)
        return destination
    if source is not None:
        return destination
    rows = [_panel_tsv_row(path, "target") for path in target_paths]
    rows.extend(_panel_tsv_row(path, "neighbor") for path in neighbor_paths)
    rows.sort(key=lambda row: (0 if row["role"] == "target" else 1, str(row["file"]).lower()))
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=_PANEL_TSV_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return destination


def summarize_panel_assemblies(paths: Sequence[Path]) -> list[dict[str, object]]:
    """Build a compact listing of panel FASTAs for results.html / results.json."""
    summaries: list[dict[str, object]] = []
    for path in sorted(paths, key=lambda p: p.name.lower()):
        resolved = path.resolve()
        try:
            header, nseq = _fasta_header_summary(resolved)
        except OSError:
            header, nseq = "", 0
        # Prefer organism/strain text after the accession token.
        label = header
        if header:
            parts = header.split(None, 1)
            label = parts[1] if len(parts) > 1 else parts[0]
        summaries.append({
            "file": path.name,
            "path": str(resolved),
            "description": label,
            "header": header,
            "sequences": nseq,
        })
    return summaries


def _assembly_length_and_contigs(path: Path) -> tuple[int, set[str]]:
    """Return (size proxy, contig ids) without loading full sequences.

    Byte size stands in for genome length when choosing the longest-target
    reference; contig IDs come from FASTA headers only.
    """
    try:
        size = int(path.stat().st_size)
    except OSError:
        size = 0
    ids: set[str] = set()
    try:
        with path.open(encoding="utf-8") as handle:
            for raw in handle:
                if raw.startswith(">"):
                    token = raw[1:].strip().split()[0] if raw[1:].strip() else ""
                    if token:
                        ids.add(token)
    except OSError:
        pass
    return size, ids


def pick_annotation_reference(
    target_paths: Sequence[Path],
    *,
    preferred_contigs: set[str] | None = None,
) -> Path:
    """Choose one target genome for annotated-map / coordinate recovery.

    Unique regions carry coordinates on a single reference (typically the
    longest target). Mapping all targets into the side-annotated text/HTML would
    collide contig IDs and balloon the report, so multi-target runs pin the map
    to one assembly: prefer a genome that owns marker contig IDs when known,
    otherwise the longest assembly, breaking ties by file name.
    """
    paths = [Path(path) for path in target_paths]
    if not paths:
        raise PipelineError(
            "No target genomes are available to place the markers on.",
            "Add at least one FASTA file to the target folder.",
        )
    if len(paths) == 1:
        return paths[0]

    preferred = {contig for contig in (preferred_contigs or set()) if contig}
    if preferred:
        stats = {path: _assembly_length_and_contigs(path) for path in paths}
        ranked = sorted(
            paths,
            key=lambda path: (
                -len(preferred & stats[path][1]),
                -stats[path][0],
                path.name.lower(),
            ),
        )
        if preferred & stats[ranked[0]][1]:
            return ranked[0]
        return max(paths, key=lambda path: (stats[path][0], path.name.lower()))

    # Header-free path: file size ≈ assembly length for the longest-target pick.
    return max(paths, key=lambda path: (path.stat().st_size, path.name.lower()))


def _panel_list_html(
    title: str,
    section_id: str,
    summaries: Sequence[dict[str, object]],
    intro: str,
    *,
    highlight_files: set[str] | None = None,
    highlight_note: str = "annotated-map reference",
    collapse_above: int = 24,
) -> str:
    if not summaries:
        return ""
    highlights = {name for name in (highlight_files or set()) if name}
    items: list[str] = []
    for entry in summaries:
        file_name = str(entry.get("file") or "")
        file_html = html.escape(file_name)
        description = html.escape(str(entry.get("description") or entry.get("header") or ""))
        nseq = int(entry.get("sequences") or 0)
        extra = ""
        if nseq > 1:
            extra = f" <span class='map-meta'>({nseq} sequences)</span>"
        elif nseq == 1:
            extra = " <span class='map-meta'>(1 sequence)</span>"
        badge = ""
        if file_name in highlights:
            badge = (
                f" <span class='map-ref-badge'>{html.escape(highlight_note)}</span>"
            )
        items.append(
            f"<li><code>{file_html}</code>"
            + (f" — {description}" if description else "")
            + f"{extra}{badge}</li>"
        )
    list_html = f"<ol>{''.join(items)}</ol>"
    if len(summaries) > collapse_above:
        list_html = (
            f"<details class='panel-fold'><summary>Show all {len(summaries)} "
            f"assemblies</summary>{list_html}</details>"
        )
    return f"""
<section class="panel-list" id="{html.escape(section_id, quote=True)}">
  <h2>{html.escape(title)}</h2>
  <p>{intro} <b>{len(summaries)}</b> assembl{"y" if len(summaries) == 1 else "ies"}:</p>
  {list_html}
</section>
"""

#run outside program, keep its output and error message
def run_command(cmd: Sequence[str], *, stdout: Path | None = None,
                stderr: Path | None = None, timeout: int | None = None,
                cwd: Path | None = None,
                mirror_stdout: bool = True) -> subprocess.CompletedProcess[str]:
    #run program, convert failures to pipeline errors
    logging.info("RUN %s", shlex.join(map(str, cmd)))
    try:
        return execute(list(map(str, cmd)), stdout=stdout,
                       stderr=stderr, timeout=timeout, cwd=cwd,
                       mirror_stdout=mirror_stdout)
    except FileNotFoundError as exc:
        tool = Path(str(cmd[0])).name if cmd else "program"
        raise PipelineError(
            f"The program {tool} is not installed or not on the PATH.",
            "Start the app with ./source/run_app.sh so the tools are available. "
            f"From a terminal, install {tool} and try again.",
        ) from exc
    except RuntimeError as exc:
        raise explain_tool_failure(cmd, exc) from exc

#Make sure each contig name is unique
def validate_unique_headers(assemblies: Sequence[Path]) -> None:
    owner: dict[str, Path] = {}
    duplicates = []
    for path in assemblies:
        local = set()
        for record in read_fasta(path):
            if record.id in local or (record.id in owner and owner[record.id] != path):
                duplicates.append(record.id)
            local.add(record.id)
            owner.setdefault(record.id, path)
    if duplicates:
        names = ", ".join(sorted(set(duplicates))[:20])
        raise PipelineError(
            f"Two genome files use the same contig name ({names}).",
            "Rename one of those contigs in its FASTA header so every name is unique "
            "across the target and neighbor folders, then start the run again.",
        )

#Copy the panel files into the working folder.
def stage_panel(paths: Sequence[Path], destination: Path) -> None:
    from .disk_cache import link_or_copy

    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True, exist_ok=True)
    for path in paths:
        link_or_copy(path, destination / path.name)

def _count_fasta_headers(path: Path) -> int:
    count = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def _assembly_quality_key(path: Path) -> tuple:
    """Lower is better for representative pick."""
    contigs = _count_fasta_headers(path)
    try:
        header = path.open(encoding="utf-8", errors="replace").readline().lower()
    except OSError:
        header = ""
    # True finished chromosomes first; WGS "1 contig" drafts often destroy intersection.
    wgs = "whole genome shotgun" in header
    finished = (not wgs) and ("complete genome" in header or "chromosome" in header)
    refseq = path.name.startswith("GCF_")
    return (
        0 if finished else 1,
        1 if wgs else 0,
        contigs,
        0 if refseq else 1,
        -path.stat().st_size,
    )


def rank_targets_for_representative(paths: Sequence[Path]) -> list[Path]:
    """Order targets: finished chromosomes, few contigs, prefer RefSeq, largest."""
    return sorted(paths, key=_assembly_quality_key)


_CORE = re.compile(r"\bcore=(\d+),(\d+)\b")
_LOWCONS = re.compile(r"\blowcons=([\d:,]+)")
_FORCE = re.compile(r"\bforce=(\d+),(\d+),(\d+),(\d+)\b")


def internal_excluded_regions(core_start: int, core_length: int, template_length: int) -> str:
    """Primer3 ``start,length`` spans (0-based) outside the core, where the probe may not sit."""
    spans = []
    if core_start > 0:
        spans.append(f"0,{core_start}")
    core_end = core_start + core_length
    if core_end < template_length:
        spans.append(f"{core_end},{template_length - core_end}")
    return " ".join(spans)


def low_conservation_regions(description: str) -> str:
    """Primer3 ``start,length`` spans from a template's ``lowcons=`` header field."""
    found = _LOWCONS.search(description)
    if not found:
        return ""
    return " ".join(span.replace(":", ",") for span in found[1].split(",") if span)


# The fully shared viral ends are 10 bp. Primer3's thermodynamic alignment
# rejects every probe in a short core and then tests every primer pair anyway.
SHARED_PRIMER_MIN_SIZE = 10
SHARED_PRIMER_MIN_TM = 34.0


#Convert unique regions into the Primer3 input format
def primer3_input(unique_fasta: Path, output: Path, args: argparse.Namespace) -> None:
    #create Primer3 record for each unique region
    with output.open("w", encoding="utf-8") as fh:
        for n, rec in enumerate(read_fasta(unique_fasta), 1):
            sequence = re.sub(r"[^ACGTRYSWKMBDHVN]", "N", rec.sequence.upper())
            if len(sequence) < args.product_min:
                continue
            fh.write(f"SEQUENCE_ID=region_{n}|{rec.id}\n")
            fh.write(f"SEQUENCE_TEMPLATE={sequence}\n")
            forced = _FORCE.search(rec.description)
            if forced:
                # Left/right starts are the 5' bases. For the right primer that is
                # the rightmost base of its binding site on this template.
                fh.write(f"SEQUENCE_FORCE_LEFT_START={forced[1]}\n")
                fh.write(f"SEQUENCE_FORCE_LEFT_END={forced[2]}\n")
                fh.write(f"SEQUENCE_FORCE_RIGHT_START={forced[3]}\n")
                fh.write(f"SEQUENCE_FORCE_RIGHT_END={forced[4]}\n")
            low = low_conservation_regions(rec.description)
            if low:
                fh.write(f"SEQUENCE_EXCLUDED_REGION={low}\n")
            core = _CORE.search(rec.description)
            internal = []
            if core and args.assay == "qpcr":
                # Flanked template: primers may use the flanks, the probe must sit in the unique core.
                internal.append(internal_excluded_regions(int(core[1]), int(core[2]), len(sequence)))
            if args.assay == "qpcr":
                internal.append(low)
            excluded = " ".join(span for span in internal if span)
            if excluded:
                fh.write(f"SEQUENCE_INTERNAL_EXCLUDED_REGION={excluded}\n")
            # A forced shared pair is one oligo per side, so a short cold primer is one
            # comparison. The same limits on an open flank make Primer3 thermodynamic-check
            # thousands of primers against a probe that almost never fits.
            shared = "shared|" in rec.id
            min_tm = SHARED_PRIMER_MIN_TM if shared else max(float(args.primer_min_tm), 50.0)
            min_size = SHARED_PRIMER_MIN_SIZE if shared else max(int(args.primer_min_size), 18)
            product_max = int(args.product_max)
            fh.write("PRIMER_TASK=generic\nPRIMER_PICK_LEFT_PRIMER=1\nPRIMER_PICK_RIGHT_PRIMER=1\n")
            fh.write(f"PRIMER_PICK_INTERNAL_OLIGO={1 if args.assay == 'qpcr' else 0}\n")
            fh.write(f"PRIMER_NUM_RETURN={args.primers_per_region}\n")
            fh.write(f"PRIMER_MIN_TM={min_tm}\nPRIMER_OPT_TM={args.primer_opt_tm}\nPRIMER_MAX_TM={args.primer_max_tm}\n")
            fh.write(f"PRIMER_MIN_GC={args.primer_min_gc}\nPRIMER_MAX_GC={args.primer_max_gc}\n")
            fh.write(f"PRIMER_MIN_SIZE={min_size}\nPRIMER_OPT_SIZE={args.primer_opt_size}\nPRIMER_MAX_SIZE={args.primer_max_size}\n")
            if shared:
                # The shared forward primer is a run of C. Primer3's default poly-X
                # limit is 5, which rejects it. Ordinary regions keep that default.
                fh.write("PRIMER_MAX_POLY_X=8\n")
                # Primer3's default 3' limit is 3. The published PAV forward primer
                # scores 4 and is rejected before a probe is considered.
                fh.write("PRIMER_MAX_SELF_END=4\nPRIMER_PAIR_MAX_COMPL_END=4\n")
            fh.write(f"PRIMER_PRODUCT_SIZE_RANGE={args.product_min}-{product_max}\n")
            # The thermodynamic model rejects every probe in a 30 bp core, then
            # scores every primer pair before returning nothing. The alignment
            # score finishes that same region immediately.
            fh.write("PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=0\n")
            if args.assay == "qpcr":
                fh.write(f"PRIMER_INTERNAL_MIN_TM={args.probe_min_tm}\nPRIMER_INTERNAL_OPT_TM={args.probe_opt_tm}\nPRIMER_INTERNAL_MAX_TM={args.probe_max_tm}\n")
                probe_min_size = getattr(args, "probe_min_size", None)
                probe_opt_size = getattr(args, "probe_opt_size", None)
                probe_max_size = getattr(args, "probe_max_size", None)
                if probe_min_size and probe_opt_size and probe_max_size:
                    fh.write(
                        f"PRIMER_INTERNAL_MIN_SIZE={int(probe_min_size)}\n"
                        f"PRIMER_INTERNAL_OPT_SIZE={int(probe_opt_size)}\n"
                        f"PRIMER_INTERNAL_MAX_SIZE={int(probe_max_size)}\n"
                    )
            fh.write("PRIMER_EXPLAIN_FLAG=1\n=\n")

#read primer3's values
def parse_boulder(path: Path) -> list[dict[str, str]]:
    records, current = [], {}
    for data in path.read_text().splitlines():
        if data == "=":
            records.append(current); current = {}
        elif "=" in data:
            key, value = data.split("=", 1); current[key] = value
    if current:
        records.append(current)
    return records

def _primer_start(value: str | None) -> int | None:
    """Primer3 position field ``start,length`` → 0-based start on the template."""
    if not value or "," not in value:
        return None
    try:
        return int(value.split(",", 1)[0])
    except ValueError:
        return None


#Turn primer3 output into primer pairs, sorting best to worst
def build_primer_sets(primer3_output: Path) -> list[PrimerSet]:
    result: list[PrimerSet] = []
    serial = 0
    for record in parse_boulder(primer3_output):
        count = int(record.get("PRIMER_PAIR_NUM_RETURNED", "0"))
        for i in range(count):
            prefix = f"PRIMER_PAIR_{i}"
            left, right = record.get(f"PRIMER_LEFT_{i}_SEQUENCE"), record.get(f"PRIMER_RIGHT_{i}_SEQUENCE")
            if not left or not right:
                continue
            serial += 1
            internal = record.get(f"PRIMER_INTERNAL_{i}_SEQUENCE")
            result.append(PrimerSet(
                candidate_id=f"P{serial:05d}",
                template_id=record.get("SEQUENCE_ID", "unknown"),
                left=left, right=right, internal=internal,
                left_tm=float(record[f"PRIMER_LEFT_{i}_TM"]),
                right_tm=float(record[f"PRIMER_RIGHT_{i}_TM"]),
                internal_tm=float(record[f"PRIMER_INTERNAL_{i}_TM"]) if internal else None,
                left_gc=float(record[f"PRIMER_LEFT_{i}_GC_PERCENT"]),
                right_gc=float(record[f"PRIMER_RIGHT_{i}_GC_PERCENT"]),
                product_size=int(record[f"{prefix}_PRODUCT_SIZE"]),
                penalty=float(record.get(f"{prefix}_PENALTY", "inf")),
                template_sequence=record["SEQUENCE_TEMPLATE"],
                left_start=_primer_start(record.get(f"PRIMER_LEFT_{i}")),
                right_start=_primer_start(record.get(f"PRIMER_RIGHT_{i}")),
                ))
    if not result:
        raise PipelineError(
            "Primer3 finished but did not design any primer pairs.",
            "Widen the primer melting-temperature range or the product size range. "
            "For qPCR, the probe has its own higher range. If every probe was rejected "
            "for a low melting temperature, lower that range, or allow a longer probe. "
            "The details are in primer3/primer3.output in the output folder.",
        )
    return sorted(result, key = lambda p: (p.penalty, p.candidate_id))


def count_primer3_tasks(path: Path) -> int:
    """How many boulder records Primer3 was asked to design."""
    if not path.is_file():
        return 0
    count = 0
    with path.open("rb") as handle:
        for line in handle:
            if line.startswith(b"SEQUENCE_ID="):
                count += 1
    return count


def count_primer3_records(path: Path) -> int:
    """How many boulder records Primer3 has finished. Each ends with a lone '='."""
    if not path.is_file():
        return 0
    count = 0
    with path.open("rb") as handle:
        for line in handle:
            if line in (b"=\n", b"=\r\n"):
                count += 1
    return count


def boulder_records(text: str) -> list[str]:
    """Boulder IO records, each kept with its closing ``=`` line."""
    records: list[str] = []
    current: list[str] = []
    for line in text.splitlines(keepends=True):
        if not line.endswith("\n"):
            line += "\n"
        current.append(line)
        if line.strip() == "=":
            records.append("".join(current))
            current = []
    if any(part.strip() for part in current):
        records.append("".join(current))
    return records


def primer3_shards(records: Sequence[str], workers: int) -> list[list[tuple[int, str]]]:
    """Round-robin split so long templates are not all handed to one core.

    Each item is ``(original index, record)``. Merging by that index puts
    Primer3's pairs back in input order, which is what candidate IDs follow.
    """
    count = max(1, min(int(workers), len(records)))
    shards: list[list[tuple[int, str]]] = [[] for _ in range(count)]
    for index, record in enumerate(records):
        shards[index % count].append((index, record))
    return shards


def _watch_primer3(
    output_paths: Sequence[Path],
    total: int,
    on_progress: Callable[[int, int], None],
    stop: threading.Event,
) -> None:
    while not stop.wait(1.0):
        done = sum(count_primer3_records(path) for path in output_paths)
        on_progress(min(total, done), total)


def _run_primer3_shard(
    slot: int,
    records: Sequence[tuple[int, str]],
    folder: Path,
) -> tuple[int, list[tuple[int, str]], Path, Path]:
    folder.mkdir(parents=True, exist_ok=True)
    in_path = folder / f"shard_{slot}.input"
    out_path = folder / f"shard_{slot}.output"
    err_path = folder / f"shard_{slot}.log"
    in_path.write_text("".join(record for _, record in records), encoding="utf-8")
    run_command(
        ["primer3_core", str(in_path)],
        stdout=out_path, stderr=err_path, mirror_stdout=False,
    )
    return slot, list(records), out_path, err_path


def _merge_primer3_shards(
    finished: Sequence[tuple[int, list[tuple[int, str]], Path, Path]],
    output_path: Path,
    log_path: Path,
    total: int,
) -> None:
    pieces = [""] * total
    logs: list[str] = []
    for _slot, records, out_path, err_path in finished:
        produced = boulder_records(out_path.read_text(encoding="utf-8", errors="replace"))
        if len(produced) != len(records):
            raise PipelineError(
                "Primer3 finished a batch with a different number of templates than it was given.",
                f"Expected {len(records)} record(s) in {out_path.name} and found {len(produced)}. "
                "The batch files are in the primer3/shards folder.",
            )
        for (index, _), text in zip(records, produced):
            pieces[index] = text
        if err_path.is_file():
            text = err_path.read_text(encoding="utf-8", errors="replace").strip()
            if text:
                logs.append(text)
    output_path.write_text("".join(pieces), encoding="utf-8")
    log_path.write_text("\n".join(logs) + ("\n" if logs else ""), encoding="utf-8")


#Run primer3 and keep the requested amount of best candidates
def run_primer3(
    unique_fasta: Path,
    work: Path,
    args: argparse.Namespace,
    select: Callable[[list[PrimerSet]], list[PrimerSet]] | None = None,
    on_progress: Callable[[int, int], None] | None = None,
) -> list[PrimerSet]:
    primer_dir = work / "primer3"
    primer_dir.mkdir(parents=True, exist_ok=True)
    input_path, output_path = primer_dir / "primer3.input", primer_dir / "primer3.output"
    primer3_input(unique_fasta, input_path, args)
    if input_path.stat().st_size == 0:
        raise PipelineError(
            "No unique region was long enough for the requested PCR product.",
            "Lower the minimum product size, or lower the minimum region length so longer stretches are kept.",
        )
    records = boulder_records(input_path.read_text(encoding="utf-8"))
    total = len(records)
    requested = int(getattr(args, "workers", 0) or 0)
    jobs = max(1, min(requested if requested > 0 else processor_count(), total or 1))
    shards = primer3_shards(records, jobs) if jobs > 1 else []
    watched = [output_path] if not shards else [
        primer_dir / "shards" / f"shard_{slot}.output" for slot in range(len(shards))
    ]
    if jobs > 1:
        print(f"Primer3: {total} template(s) on {jobs} cores", flush=True)
    stop = threading.Event()
    watcher = None
    if on_progress is not None and total:
        on_progress(0, total)
        watcher = threading.Thread(
            target=_watch_primer3, name="primer3-progress", daemon=True,
            args=(watched, total, on_progress, stop),
        )
        watcher.start()
    try:
        if not shards:
            run_command(
                ["primer3_core", str(input_path)],
                stdout=output_path, stderr=primer_dir / "primer3.log",
            )
        else:
            errors: list[BaseException] = []
            finished: list[tuple[int, list[tuple[int, str]], Path, Path]] = []
            with ThreadPoolExecutor(max_workers=len(shards)) as pool:
                futures = [
                    pool.submit(_run_primer3_shard, slot, shard, primer_dir / "shards")
                    for slot, shard in enumerate(shards)
                ]
                for future in as_completed(futures):
                    try:
                        finished.append(future.result())
                    except BaseException as exc:
                        errors.append(exc)
            if errors:
                raise errors[0]
            _merge_primer3_shards(finished, output_path, primer_dir / "primer3.log", total)
    finally:
        stop.set()
        if watcher is not None:
            watcher.join(timeout=2)
    if on_progress is not None and total:
        on_progress(min(total, count_primer3_records(output_path)), total)
    primers = build_primer_sets(output_path)
    #limit later testing to the best regions to save time and memory
    if select is not None:
        return select(primers)
    return limit_to_regions(primers, args.max_candidates)


def group_by_region(primers: Sequence[PrimerSet]) -> dict[str, list[PrimerSet]]:
    """Primer3 pairs per template region, best penalty first; regions ordered by their best pair."""
    groups: dict[str, list[PrimerSet]] = {}
    for primer in sorted(primers, key=lambda p: (p.penalty, p.candidate_id)):
        groups.setdefault(primer.template_id, []).append(primer)
    return groups


def limit_to_regions(primers: Sequence[PrimerSet], max_regions: int) -> list[PrimerSet]:
    """Keep every pair of the ``max_regions`` best regions (siblings are SeqKit fallbacks)."""
    groups = list(group_by_region(primers).values())[: max(0, int(max_regions))]
    return [primer for group in groups for primer in group]


def select_regions(
    primers: Sequence[PrimerSet],
    max_regions: int,
    *,
    pair_score: Callable[[PrimerSet], float] | None = None,
    penalty_slots: int = 0,
    is_novel: Callable[[PrimerSet], bool] | None = None,
    novel_slots: int = 0,
    explore: int = 0,
    rng: random.Random | None = None,
) -> tuple[list[PrimerSet], dict[str, str]]:
    """Every pair of the chosen regions, plus ``template_id -> how it was chosen``.

    Without ``pair_score`` the ``max_regions`` best-penalty regions are kept. With it, the top
    ``max_regions - penalty_slots`` by best pair score are kept and the reserved slots go to the
    best-penalty regions not already chosen, so a region is only left out when both rankings
    place it low. Up to ``novel_slots`` regions the scorer has no experience with (``is_novel``)
    and ``explore`` random regions are then added on top.
    """
    groups = group_by_region(primers)
    penalty_order = list(groups)
    cut = max(0, int(max_regions))
    selected_by: dict[str, str] = {}
    if pair_score is None:
        selected_by.update({template: "penalty" for template in penalty_order[:cut]})
    else:
        best = {t: max(pair_score(p) for p in group) for t, group in groups.items()}
        score_order = sorted(penalty_order, key=lambda t: -best[t])
        reserved = min(max(0, int(penalty_slots)), cut)
        selected_by.update({t: "guppy" for t in score_order[: cut - reserved]})
        by_penalty = [t for t in penalty_order if t not in selected_by][:reserved]
        selected_by.update({t: "penalty" for t in by_penalty})
        if is_novel is not None and novel_slots > 0:
            novel = [
                t for t in score_order
                if t not in selected_by and any(is_novel(p) for p in groups[t])
            ]
            selected_by.update({t: "novel" for t in novel[: int(novel_slots)]})
    rest = [t for t in penalty_order if t not in selected_by]
    explored = (rng or random.Random()).sample(rest, min(max(0, int(explore)), len(rest)))
    selected_by.update({template: "explore" for template in explored})
    picked = [primer for template in selected_by for primer in groups[template]]
    return picked, selected_by

# Primer-site pairs spanning more than this are not realistic PCR products.
MAX_PCR_PRODUCT_BP = 3000


@dataclass(frozen=True)
class PrimerSite:
    contig: str
    primer: str  # "F" or "R"
    strand: str  # "+" or "-"
    start: int   # 1-based inclusive, forward-strand coordinates
    end: int
    mismatches: int


LocatedSite = tuple[str, str, int, int, int]  # contig, strand, start, end, mismatches


#read every primer binding site reported by `seqkit locate`
def parse_located_sites(path: Path) -> dict[str, list[LocatedSite]]:
    """Parse ``seqkit locate`` TSV into ``primer sequence -> sites``.

    SeqKit reports the matched sequence in the primer's own orientation, so the
    mismatch count is the Hamming distance to the primer.
    """
    located: dict[str, list[LocatedSite]] = {}
    if not path.exists() or path.stat().st_size == 0:
        return located
    with path.open(encoding="utf-8") as fh:
        for number, raw in enumerate(fh, 1):
            fields = raw.rstrip("\n").split("\t")
            if number == 1 and fields[0] == "seqID":
                continue
            if len(fields) < 7:
                raise PipelineError(
                    f"SeqKit wrote a result this program could not read ({path.name}, line {number}).",
                    "Start the run again. If it happens twice, the installed SeqKit may not be the version this program expects.",
                )
            contig, _, pattern, strand, start, end, matched = fields[:7]
            pattern = pattern.upper()
            matched = matched.upper()
            if len(matched) != len(pattern):
                raise PipelineError(
                    f"SeqKit reported a match whose length is not the primer ({path.name}, line {number}).",
                    "Start the run again. If it happens twice, reinstall SeqKit from the project environment.",
                )
            mismatches = sum(a != b for a, b in zip(pattern, matched))
            located.setdefault(pattern, []).append(
                (contig, strand, int(start), int(end), mismatches)
            )
    return located


def primer_sites(located: dict[str, list[LocatedSite]], primer: PrimerSet) -> list[PrimerSite]:
    """Sites of one pair's oligos; a primer used as both forward and reverse gets both roles."""
    return [
        PrimerSite(contig, role, strand, start, end, mismatches)
        for role, sequence in (("F", primer.left.upper()), ("R", primer.right.upper()))
        for contig, strand, start, end, mismatches in located.get(sequence, ())
    ]


def parse_primer_sites(path: Path, primer: PrimerSet) -> list[PrimerSite]:
    return primer_sites(parse_located_sites(path), primer)


def pcr_products(
    sites: Sequence[PrimerSite],
    max_length: int = MAX_PCR_PRODUCT_BP,
) -> list[tuple[int, int]]:
    """Pair converging F/R sites into ``(length, worst_primer_mismatches)`` products.

    A product needs one primer on the + strand and the other on the − strand
    downstream of it on the same contig (F+/R− or R+/F−), within ``max_length``.
    Every pair is kept, so a distant weak site never hides the real product.
    """
    by_contig: dict[str, list[PrimerSite]] = {}
    for site in sites:
        by_contig.setdefault(site.contig, []).append(site)
    products: list[tuple[int, int]] = []
    for contig_sites in by_contig.values():
        plus = [site for site in contig_sites if site.strand == "+"]
        minus = sorted(
            (site for site in contig_sites if site.strand == "-"),
            key=lambda site: site.start,
        )
        minus_starts = [site.start for site in minus]
        for left in plus:
            first = bisect.bisect_left(minus_starts, left.start)
            last = bisect.bisect_right(minus_starts, left.start + max_length - 1)
            for right in minus[first:last]:
                if left.primer == right.primer or right.end < left.end:
                    continue
                length = right.end - left.start + 1
                if length <= max_length:
                    products.append((length, max(left.mismatches, right.mismatches)))
    return products


def ladder_results(
    primer: PrimerSet,
    panel: str,
    assembly: str,
    levels: Sequence[int],
    products: Sequence[tuple[int, int]],
    output_file: str,
    sites: Sequence[PrimerSite] = (),
) -> list[AmpliconResult]:
    """One result per mismatch level: a product counts when its worse site has ≤ that many.

    ``primers_found`` is whether both oligos were located at that mismatch level,
    even when they do not form a product. A different product length still counts
    as a hit. ``correct_size_hit`` is the designed length, and it does not decide a pass.
    """
    tolerance = max(5, round(primer.product_size * 0.05))
    results = []
    for level in levels:
        lengths = tuple(sorted(length for length, worst in products if worst <= level))
        correct = any(abs(length - primer.product_size) <= tolerance for length in lengths)
        found = {site.primer for site in sites if site.mismatches <= level}
        results.append(AmpliconResult(
            primer.candidate_id, panel, assembly, level,
            bool(lengths), lengths, correct, output_file,
            primers_found="F" in found and "R" in found,
        ))
    return results


def write_primer_patterns(primers: Sequence[PrimerSet], path: Path) -> Path:
    """FASTA of every distinct primer, each named by its own sequence."""
    sequences = sorted({oligo.upper() for primer in primers for oligo in (primer.left, primer.right)})
    path.write_text("".join(f">{sequence}\n{sequence}\n" for sequence in sequences), encoding="utf-8")
    return path


#Test one primer pair on one assembly across the whole mismatch ladder
def test_one(task: tuple[PrimerSet, str, Path, Sequence[int], Path, int]) -> list[AmpliconResult]:
    """Locate one pair's primer sites once at the widest level and pair them per level.

    ``seqkit amplicon`` reports only the longest product per primer pair, so a
    weak distant site can mask the real amplicon. Every F/R site is located
    with ``seqkit locate`` and paired here. A product counts at level L when
    its worse primer site has at most L mismatches.
    """
    primer, panel, assembly, levels, out_dir, timeout = task
    levels = sorted({int(level) for level in levels})
    top = levels[-1]
    out = out_dir / f"{primer.candidate_id}.{panel}.{assembly.stem}.m{top}.tsv"
    cmd = ["seqkit", "locate", "-j", "1", "-m", str(top),
           "-p", primer.left, "-p", primer.right, str(assembly)]
    try:
        run_command(cmd, stdout=out, stderr=out.with_suffix(".log"), timeout=timeout,
                    mirror_stdout=False)
        sites = parse_primer_sites(out, primer)
        products = pcr_products(sites)
    except (PipelineError, subprocess.TimeoutExpired) as exc:
        return [
            AmpliconResult(primer.candidate_id, panel, assembly.name, level,
                           False, (), False, str(out), str(exc))
            for level in levels
        ]
    results = ladder_results(primer, panel, assembly.name, levels, products, str(out), sites)
    if tool_output_enabled():
        at_levels = ", ".join(
            f"m{result.mismatches}:{'yes' if result.correct_size_hit else 'no'}"
            for result in results
        )
        append_tool_output(
            f"{primer.candidate_id} {panel} {assembly.name}: "
            f"{len(products)} product(s) ≤{MAX_PCR_PRODUCT_BP} bp; correct size {at_levels}"
        )
    return results


#Test every primer pair on one assembly across the whole mismatch ladder
def test_assembly(
    task: tuple[Sequence[PrimerSet], str, Path, Sequence[int], Path, Path, int],
) -> list[AmpliconResult]:
    """Locate all primers in one ``seqkit locate`` run, then pair sites per primer pair.

    A run's cost is reading the assembly, not the number of primers, so every
    distinct primer (the ``patterns`` FASTA) is located at the widest level at
    once, and every F/R site is paired here.
    """
    primers, panel, assembly, levels, patterns, out_dir, timeout = task
    levels = sorted({int(level) for level in levels})
    top = levels[-1]
    out = out_dir / f"{panel}.{assembly.stem}.m{top}.tsv"
    cmd = ["seqkit", "locate", "-j", "1", "-m", str(top), "-f", str(patterns), str(assembly)]
    try:
        run_command(cmd, stdout=out, stderr=out.with_suffix(".log"), timeout=timeout,
                    mirror_stdout=False)
        located = parse_located_sites(out)
    except (PipelineError, subprocess.TimeoutExpired) as exc:
        return [
            AmpliconResult(primer.candidate_id, panel, assembly.name, level,
                           False, (), False, str(out), str(exc))
            for primer in primers
            for level in levels
        ]
    results: list[AmpliconResult] = []
    for primer in primers:
        sites = primer_sites(located, primer)
        products = pcr_products(sites)
        results.extend(ladder_results(
            primer, panel, assembly.name, levels, products, str(out), sites,
        ))
    if tool_output_enabled():
        correct = sum(
            result.correct_size_hit for result in results if result.mismatches == top
        )
        append_tool_output(
            f"{panel} {assembly.name}: {sum(map(len, located.values()))} primer site(s) "
            f"≤{top} mismatches; correct-size product for {correct}/{len(primers)} pair(s)"
        )
    return results


def amplicon_mismatch_levels(max_mismatches: int) -> list[int]:
    """Middle-ground SeqKit ladder: strict (0), midpoint, and gate max.

    Pass/fail only needs 0 and max; sampling the midpoint keeps a coarse
    sensitivity curve without running every integer in 0..max.
    """
    max_mm = max(0, int(max_mismatches))
    if max_mm == 0:
        return [0]
    mid = max_mm // 2
    return sorted({0, mid, max_mm})


SEQKIT_MODES = ("per_pair", "per_assembly")


def _seqkit_pool_options(args: argparse.Namespace) -> dict:
    """``run_adaptive_pool`` settings shared by both SeqKit modes."""
    return {
        "max_workers": max(1, int(getattr(args, "workers", 1) or 1)),
    }


#Test primers against targets and neighbors at allowed mismatch levels
def test_primers(primers: Sequence[PrimerSet], targets: Sequence[Path],
                 neighbors: Sequence[Path], work: Path, args: argparse.Namespace,
                 on_progress=None,
                 ) -> list[AmpliconResult]:
    """SeqKit panel tests; ``args.seqkit_mode`` picks the strategy.

    ``per_pair`` (default): one run per pair per assembly, with sibling
    fallbacks and early stops. ``per_assembly``: one run per assembly with all
    primers, so every pair gets exact counts on every target and neighbor.
    """
    mode = getattr(args, "seqkit_mode", "per_pair")
    if mode == "per_assembly":
        return test_primers_per_assembly(primers, targets, neighbors, work, args, on_progress)
    if mode != "per_pair":
        raise PipelineError(
            f"Unknown seqkit_mode {mode!r}; expected one of {', '.join(SEQKIT_MODES)}.",
            "Set resources.seqkit_mode to per_pair or per_assembly.",
        )
    return test_primers_per_pair(primers, targets, neighbors, work, args, on_progress)


def test_primers_per_pair(primers: Sequence[PrimerSet], targets: Sequence[Path],
                          neighbors: Sequence[Path], work: Path, args: argparse.Namespace,
                          on_progress=None,
                          ) -> list[AmpliconResult]:
    """SeqKit panel tests with exact target sensitivity.

    1) every primer on every target: one SeqKit run per assembly at the widest
       target mismatch, with the lower ladder levels derived from per-hit
       mismatch counts. The inclusivity gate is the exact-match (0-mismatch)
       amplification rate across every target. A target that lacks either
       primer did not amplify and is a miss.
    2) primers whose amplification rate meets ``min_target_sensitivity`` without
       test errors are run the same way on every neighbor; the rest skip
       neighbors (not tested)

    With ``stop_failed_pairs`` (default on), a pair's remaining assemblies are
    skipped once it can no longer pass: more targets that do not amplify than
    ``min_target_sensitivity`` allows, or its first neighbor amplicon at the
    neighbor mismatch allowance. Its sensitivity and off-target count are then
    bounds, not exact values.

    Pairs are tested in rounds, one per template region: round 1 runs each
    region's best-penalty pair, and a region's next Primer3 sibling is only
    tested if every earlier pair for it failed (target gate, neighbor hit,
    or test error). Untested siblings get no SeqKit results.

    Progress uses the full primers × (targets + neighbors) budget as the
    denominator so the bar never jumps backward when neighbors are skipped.
    """
    out_dir = work / "in_silico_tests"
    out_dir.mkdir(parents=True, exist_ok=True)
    target_levels = amplicon_mismatch_levels(args.target_mismatches)
    neighbor_levels = amplicon_mismatch_levels(args.neighbor_mismatches)
    # Inclusivity is an exact primer match. The wider target ladder is only
    # reported as tolerant_sensitivity.
    gate_t = 0
    timeout = int(args.amplicon_timeout)
    min_sensitivity = float(getattr(args, "min_target_sensitivity", 1.0))
    target_list = list(targets)
    neighbor_list = list(neighbors)
    primer_list = list(primers)
    pool_options = _seqkit_pool_options(args)

    budget = max(1, len(primer_list) * (len(target_list) + len(neighbor_list)))
    completed = 0
    if on_progress is not None:
        on_progress(0, budget)

    stop_failed = bool(getattr(args, "stop_failed_pairs", True))
    gate_n = int(args.neighbor_mismatches)
    allowed_misses = len(target_list) - math.ceil(min_sensitivity * len(target_list) - 1e-9)
    target_misses: dict[str, int] = {primer.candidate_id: 0 for primer in primer_list}
    failed: set[str] = set()

    def track_target(batch: list[AmpliconResult]) -> None:
        for result in batch:
            # No product means the pair did not amplify, including a missing primer.
            if result.mismatches == gate_t and not result.error and not result.hit:
                target_misses[result.candidate_id] += 1
                if target_misses[result.candidate_id] > allowed_misses:
                    failed.add(result.candidate_id)

    def track_neighbor(batch: list[AmpliconResult]) -> None:
        for result in batch:
            if result.mismatches == gate_n and result.hit:
                failed.add(result.candidate_id)

    def run_stage(tasks: list, track) -> list[AmpliconResult]:
        nonlocal completed
        base = completed

        def stage_progress(done: int, _total: int) -> None:
            if on_progress is not None:
                on_progress(min(base + done, budget), budget)

        per_assembly = run_adaptive_pool(
            tasks,
            test_one,
            on_progress=stage_progress,
            progress_total=len(tasks),
            skip=(lambda task: task[0].candidate_id in failed) if stop_failed else None,
            on_result=track,
            **pool_options,
        )
        completed = base + len(tasks)
        return [result for batch in per_assembly for result in batch]

    def run_round(round_primers: list[PrimerSet]) -> tuple[list[AmpliconResult], set[str]]:
        round_results = run_stage([
            (primer, "target", assembly, target_levels, out_dir, timeout)
            for primer in round_primers
            for assembly in target_list
        ], track_target)

        gate_results: dict[str, list[AmpliconResult]] = {
            primer.candidate_id: [] for primer in round_primers
        }
        for result in round_results:
            if result.mismatches == gate_t and result.panel == "target":
                gate_results[result.candidate_id].append(result)
        survivors = [
            primer for primer in round_primers
            if target_list
            and covered_amplification(
                gate_results[primer.candidate_id], len(target_list),
            ) >= min_sensitivity - 1e-12
        ]

        round_results.extend(run_stage([
            (primer, "neighbor", assembly, neighbor_levels, out_dir, timeout)
            for primer in survivors
            for assembly in neighbor_list
        ], track_neighbor))

        failing = {result.candidate_id for result in round_results if result.error}
        failing.update(
            result.candidate_id for result in round_results
            if result.panel == "neighbor" and result.mismatches == gate_n
            and result.hit
        )
        passed = {primer.candidate_id for primer in survivors} - failing
        return round_results, passed

    # One pair per region at a time: a sibling is tested only after the
    # region's earlier pairs all failed.
    queues = [list(group) for group in group_by_region(primer_list).values()]
    results: list[AmpliconResult] = []
    while queues:
        round_primers = [queue.pop(0) for queue in queues]
        round_results, passed = run_round(round_primers)
        results.extend(round_results)
        queues = [
            queue for primer, queue in zip(round_primers, queues)
            if queue and primer.candidate_id not in passed
        ]

    if on_progress is not None:
        on_progress(budget, budget)
    return results


def test_primers_per_assembly(primers: Sequence[PrimerSet], targets: Sequence[Path],
                              neighbors: Sequence[Path], work: Path, args: argparse.Namespace,
                              on_progress=None,
                              ) -> list[AmpliconResult]:
    """SeqKit panel tests: every primer pair on every target and neighbor.

    Each assembly gets one ``seqkit locate`` run with all distinct primers
    (targets at the target gate mismatch, neighbors at the neighbor gate), so
    sensitivity and off-target counts are exact for every pair. Lower ladder
    levels come from per-site mismatch counts. Progress counts assemblies.
    """
    out_dir = work / "in_silico_tests"
    out_dir.mkdir(parents=True, exist_ok=True)
    primer_list = list(primers)
    if not primer_list:
        return []
    patterns = write_primer_patterns(primer_list, out_dir / "primers.fa")
    target_levels = amplicon_mismatch_levels(args.target_mismatches)
    neighbor_levels = amplicon_mismatch_levels(args.neighbor_mismatches)
    timeout = int(args.amplicon_timeout)
    pairs = tuple(primer_list)
    tasks = [
        (pairs, "target", assembly, target_levels, patterns, out_dir, timeout)
        for assembly in targets
    ] + [
        (pairs, "neighbor", assembly, neighbor_levels, patterns, out_dir, timeout)
        for assembly in neighbors
    ]
    per_assembly = run_adaptive_pool(
        tasks,
        test_assembly,
        on_progress=on_progress,
        progress_total=len(tasks),
        **_seqkit_pool_options(args),
    )
    return [result for batch in per_assembly for result in batch]

#   Confidence rating is a basic computational heuristic for run cleanliness
#   (sensitivity/specificity signals, BLAST gate, and test errors), not wet-lab accuracy.
def confidence_rating(strict_sensitivity: float, tolerant_sensitivity: float,
               specificity: float, test_errors: int, test_count: int,
               blast_off_target_hits: int | None = None,
               max_blast_hits: int | None = None) -> float:
    #Test errors during SeqKit checks lower this computational confidence score.
    #Data mismatches or failed tests therefore reduce the reported rating.
    error_free = 1.0 - min(1.0, test_errors / max(1, test_count))
    if blast_off_target_hits is None:
        blast_ok = 1.0
    elif max_blast_hits is not None:
        blast_ok = 1.0 if blast_off_target_hits <= max_blast_hits else 0.0
    else:
        blast_ok = 1.0 / (1.0 + max(0, blast_off_target_hits))
    score = ((0.20 * strict_sensitivity) + (0.30 * tolerant_sensitivity)
              + (0.20 * specificity) + (0.20 * blast_ok) + (0.10 * error_free))
    return round(max(0.0, min(1.0, score)), 4)

def covered_amplification(results: Sequence[AmpliconResult], n_assemblies: int) -> float:
    """Share of assemblies that produce an amplicon from both primers.

    The product does not have to match the designed length. An assembly that
    was searched and lacks either primer did not amplify, so it counts as a
    miss. An assembly with no result stays in the denominator, so an early
    stop still lowers the rate.
    """
    if n_assemblies <= 0:
        return 0.0
    amplified = sum(1 for result in results if result.hit and not result.error)
    return amplified / n_assemblies


#summarize tests as sensitivity, specificity, and pass/fail results
def evaluate(
              primers: Sequence[PrimerSet],
             tests: Sequence[AmpliconResult],
            targets: Sequence[Path],
           neighbors: Sequence[Path],
          args: argparse.Namespace,
          species_by_assembly: dict[str, str] | None = None,
            ) -> list[dict]:
    min_sensitivity = float(getattr(args, "min_target_sensitivity", 1.0))
    if species_by_assembly is None:
        species_by_assembly = assembly_species(neighbors)
    tested_ids = {x.candidate_id for x in tests}
    tested_regions = {p.template_id for p in primers if p.candidate_id in tested_ids}
    rows = []
    for p in primers:
        if p.candidate_id not in tested_ids and p.template_id in tested_regions:
            continue
        result = [x for x in tests if x.candidate_id == p.candidate_id]
        strict_target = [x for x in result if x.panel == "target" and x.mismatches == 0]
        tolerant_target = [x for x in result if x.panel == "target" and x.mismatches == args.target_mismatches]
        tolerant_off = [x for x in result if x.panel == "neighbor" and x.mismatches == args.neighbor_mismatches]
        strict_sensitivity = covered_amplification(strict_target, len(targets))
        tolerant_sensitivity = covered_amplification(tolerant_target, len(targets))
        errored = sum(bool(x.error) for x in result)
        error_details = [_format_test_error_note(x) for x in result if x.error]
        notes = list(error_details)
        if neighbors and not tolerant_off:
            # Below the exact-match gate, so neighbors were never run.
            off_target_count = None
            specificity = None
            notes.append(
                f"neighbors not tested (strict_sensitivity below {min_sensitivity:g})"
            )
        else:
            off_target_count = sum(x.hit for x in tolerant_off)
            specificity = 1 - off_target_count / len(neighbors) if neighbors else 1.0
        if len(strict_target) < len(targets):
            notes.append(
                f"target testing stopped early: failed after {len(strict_target)}/{len(targets)} "
                "target(s); untested targets count as misses, so sensitivity is a lower bound"
            )
        if neighbors and tolerant_off and len(tolerant_off) < len(neighbors):
            notes.append(
                f"neighbor testing stopped at first hit after {len(tolerant_off)}/{len(neighbors)} "
                "neighbor(s), so off_target_count is a lower bound"
            )
        hit_species: dict[str, int] = {}
        for x in tolerant_off:
            if x.hit:
                name = species_by_assembly.get(x.assembly, UNKNOWN_SPECIES)
                hit_species[name] = hit_species.get(name, 0) + 1
        absent = [
            x for x in strict_target
            if not x.error and not x.primers_found and not x.hit
        ]
        if absent:
            names = ", ".join(sorted({assembly_accession(x.assembly) for x in absent}))
            notes.append(
                f"primers absent in {len(absent)} target(s); those genomes did not amplify: {names}"
            )
        strict_missing = sorted({
            assembly_accession(x.assembly)
            for x in strict_target
            if not x.hit and not x.error
        })
        passed = (
            strict_sensitivity >= min_sensitivity - 1e-12
            and off_target_count == 0
            and errored == 0
        )
        rows.append({
            **{("amplicon_length" if k == "product_size" else k): v for k, v in asdict(p).items()},
            "template_gc_content": (p.template_sequence.count("G") + p.template_sequence.count("C")) / len(p.template_sequence),
            "strict_sensitivity": strict_sensitivity,
            "tolerant_sensitivity": tolerant_sensitivity,
            "min_target_sensitivity": min_sensitivity,
            "off_target_count": off_target_count,
            "seqkit_hit_species": format_seqkit_hits(strict_missing, hit_species),
            "region_missing_targets": "; ".join(strict_missing),
            "specificity": specificity,
            "test_errors": errored,
            "pass": passed,
            "notes": "; ".join(notes),
            "error_details": error_details,
            "confidence_rating": confidence_rating(
                strict_sensitivity, tolerant_sensitivity, specificity or 0.0, errored, len(result)
            ),
        })
    rows.sort(
        key=lambda r: (
            _result_row_sort_key(r),
            -r["strict_sensitivity"],
            -r["tolerant_sensitivity"],
            r["off_target_count"] if r["off_target_count"] is not None else math.inf,
            r["penalty"],
        ),
    )
    return best_row_per_region(rows)


def best_row_per_region(rows: Sequence[dict]) -> list[dict]:
    """Keep the first (best-sorted) row per template region; note how many pairs were tried."""
    tried: dict[str, int] = {}
    for row in rows:
        tried[row["template_id"]] = tried.get(row["template_id"], 0) + 1
    kept: list[dict] = []
    seen: set[str] = set()
    for row in rows:
        template = row["template_id"]
        if template in seen:
            continue
        seen.add(template)
        if tried[template] > 1:
            note = f"best of {tried[template]} Primer3 pairs tested for this region"
            row["notes"] = f"{row['notes']}; {note}" if row["notes"] else note
        kept.append(row)
    return kept


def _format_test_error_note(test: AmpliconResult) -> str:
    """Human-readable one-line note for a single failed SeqKit/amplicon test."""
    message = (test.error or "").strip()
    # Prefer short paths in the report (basename of any absolute path tokens).
    message = re.sub(
        r"(/[^\s:]+\.(?:fasta|fna|fa|log|tsv|out))",
        lambda match: Path(match.group(1)).name,
        message,
    )
    return (
        f"{test.panel} assembly={test.assembly} mismatches={test.mismatches}: {message}"
    )


def _recorded_blast_hits(row: dict) -> int:
    """BLAST hit count, or 0 when BLAST did not run."""
    blast_hits = row.get("blast_off_target_hits")
    if blast_hits in (None, ""):
        return 0
    return int(blast_hits)


def result_row_class(row: dict) -> str:
    """CSS class for a results.html row.

    pass, error (compute-only), exclusive (misses targets, no neighbor or BLAST
    hits), or fail.
    """
    if row.get("pass"):
        return "pass"
    blast_hits = row.get("blast_off_target_hits")
    max_blast = row.get("max_blast_hits")
    blast_ok = True
    if blast_hits not in (None, "") and max_blast is not None:
        blast_ok = int(blast_hits) <= int(max_blast)
    min_sensitivity = float(row.get("min_target_sensitivity") or 1.0)
    off_target = row.get("off_target_count")
    neighbors_clear = off_target not in (None, "") and int(off_target) == 0
    bio_ok = (
        float(row.get("strict_sensitivity") or 0) >= min_sensitivity - 1e-12
        and neighbors_clear
        and blast_ok
    )
    if bio_ok and int(row.get("test_errors") or 0) > 0:
        return "error"
    if neighbors_clear and _recorded_blast_hits(row) == 0 and int(row.get("test_errors") or 0) == 0:
        return "exclusive"
    return "fail"


def _result_row_sort_key(row: dict) -> int:
    """Pass, then no-neighbor misses, compute errors, then neighbor hits."""
    kind = result_row_class(row)
    return {"pass": 0, "exclusive": 1, "error": 2, "fail": 3}[kind]


def _annotation_status(row: dict) -> str:
    return {"pass": "PASS", "error": "ERROR", "exclusive": "EXCLUSIVE", "fail": "FAIL"}[result_row_class(row)]


_STATUS_RANK = {"PASS": 1, "ERROR": 2, "EXCLUSIVE": 3, "FAIL": 4}
_STATUS_CSS = {
    "PASS": "map-pass",
    "ERROR": "map-error",
    "EXCLUSIVE": "map-exclusive",
    "FAIL": "map-fail",
}


def annotated_map_name(target_label: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(target_label)).strip("._-") or "target"
    return f"annotated_{cleaned}.txt"


def marker_anchor_id(candidate_id: str) -> str:
    """Stable HTML id for jumping from the results table to a map marker."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "-", str(candidate_id)).strip("-") or "marker"
    return f"marker-{cleaned}"


@dataclass(frozen=True)
class _MarkerCitation:
    candidate_id: str
    status: str
    contig: str
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive

    @property
    def cite(self) -> str:
        return f"{self.candidate_id}[{self.status}]@{self.start}-{self.end}"


def _load_target_contigs(
    target_paths: Sequence[Path],
) -> tuple[dict[str, str], dict[str, str]]:
    contig_seq: dict[str, str] = {}
    contig_desc: dict[str, str] = {}
    for path in target_paths:
        for record in read_fasta(path):
            contig_seq[record.id] = record.sequence.upper()
            contig_desc[record.id] = record.description
    return contig_seq, contig_desc


def _collect_marker_citations(
    rows: Sequence[dict],
    contig_seq: dict[str, str],
) -> list[_MarkerCitation]:
    citations: list[_MarkerCitation] = []
    for row in rows:
        candidate = str(row.get("candidate_id") or "").strip()
        contig = str(row.get("contig") or "").strip()
        start = row.get("start_pos")
        end = row.get("end_pos")
        if not candidate or contig not in contig_seq:
            continue
        if not isinstance(start, int) or not isinstance(end, int):
            continue
        if end < start:
            start, end = end, start
        start = max(1, start)
        end = min(len(contig_seq[contig]), end)
        if end < start:
            continue
        citations.append(
            _MarkerCitation(
                candidate_id=candidate,
                status=_annotation_status(row),
                contig=contig,
                start=start,
                end=end,
            )
        )
    return citations


def _status_mask(
    sequence_len: int,
    citations: Sequence[_MarkerCitation],
) -> list[str | None]:
    """Per-base status (1-based index); overlaps keep the worse outcome."""
    mask: list[str | None] = [None] * (sequence_len + 1)
    for cite in citations:
        for pos in range(cite.start, cite.end + 1):
            current = mask[pos]
            if current is None or _STATUS_RANK[cite.status] > _STATUS_RANK[current]:
                mask[pos] = cite.status
    return mask


def write_annotated_target_fasta(
    rows: Sequence[dict],
    target_paths: Sequence[Path],
    work: Path,
    target_label: str,
    *,
    line_width: int = 60,
    reference_name: str | None = None,
    panel_size: int | None = None,
) -> Path | None:
    """Write annotated_<target>.txt as a continuous sequence with side citations.

    Format (readable map, not for BLAST/SeqKit input — intentionally .txt so
    editors/tools do not treat it as FASTA):
    - Full target contig sequence, left-aligned in fixed-width lines.
    - Bases inside a results.html marker are lowercase.
    - Right-hand notes mark >>> START / <<< END of each marker and cite
      candidate_id[STATUS]@start-end (same IDs as results.html).

    ``target_paths`` should be the single annotation-reference assembly (or a
    one-element list). Multi-target panels must pick one genome first.

    Returns the written path, or None when there are no target sequences.
    """
    if not target_paths:
        return None

    contig_seq, contig_desc = _load_target_contigs(target_paths)
    if not contig_seq:
        return None

    citations = _collect_marker_citations(rows, contig_seq)
    out_path = work / annotated_map_name(target_label)
    width = max(10, int(line_width))
    pos_width = max(8, len(str(max((len(seq) for seq in contig_seq.values()), default=1))))
    ref_label = reference_name or Path(target_paths[0]).name
    n_panel = panel_size if panel_size is not None else len(target_paths)

    with out_path.open("w", encoding="utf-8") as fh:
        fh.write(f"# Side-annotated target map for {target_label}\n")
        fh.write(f"# Annotation reference assembly: {ref_label}\n")
        if n_panel > 1:
            fh.write(
                f"# Map uses 1 of {n_panel} target assemblies "
                "(marker coordinates are relative to this reference).\n"
            )
        fh.write("# Not a tool-ready FASTA — open in a text editor beside results.html.\n")
        fh.write("# Left: 1-based start position + sequence (lowercase = inside a marker).\n")
        fh.write("# Right: in-text citations  >>> START id[STATUS]@start-end\n")
        fh.write("#                          <<< END   id[STATUS]@start-end\n")
        fh.write("# candidate_id matches the results.html table.\n")
        fh.write("#\n")
        fh.write("# Citation index:\n")
        if citations:
            for cite in citations:
                fh.write(
                    f"#   {cite.candidate_id}\t{cite.status}\t"
                    f"{cite.contig}:{cite.start}-{cite.end}\n"
                )
        else:
            fh.write("#   (no marker citations)\n")
        fh.write("\n")

        by_contig: dict[str, list[_MarkerCitation]] = {}
        for cite in citations:
            by_contig.setdefault(cite.contig, []).append(cite)

        for contig, sequence in contig_seq.items():
            fh.write(f"## Contig {contig}  length={len(sequence)}\n")
            fh.write(f"# source: {contig_desc.get(contig, contig)}\n")
            contig_cites = by_contig.get(contig, [])
            starts_at: dict[int, list[_MarkerCitation]] = {}
            ends_at: dict[int, list[_MarkerCitation]] = {}
            for cite in contig_cites:
                starts_at.setdefault(cite.start, []).append(cite)
                ends_at.setdefault(cite.end, []).append(cite)

            covered = [False] * (len(sequence) + 1)
            for cite in contig_cites:
                for pos in range(cite.start, cite.end + 1):
                    covered[pos] = True

            for line_start in range(1, len(sequence) + 1, width):
                line_end = min(len(sequence), line_start + width - 1)
                chunk_chars: list[str] = []
                for pos in range(line_start, line_end + 1):
                    base = sequence[pos - 1]
                    chunk_chars.append(base.lower() if covered[pos] else base)
                chunk = "".join(chunk_chars)

                notes: list[str] = []
                for pos in range(line_start, line_end + 1):
                    for cite in starts_at.get(pos, []):
                        notes.append(f">>> START {cite.cite}")
                    for cite in ends_at.get(pos, []):
                        notes.append(f"<<< END {cite.cite}")
                note = "  ;  ".join(notes)
                fh.write(f"{line_start:>{pos_width}} {chunk:<{width}}  | {note}\n")
            fh.write("\n")

    return out_path


def _render_map_line_html(
    sequence: str,
    line_start: int,
    line_end: int,
    status_at: Sequence[str | None],
    starts_at: dict[int, list[_MarkerCitation]],
    pos_width: int,
    seq_width: int,
) -> str:
    """One fixed-width map line: colored uppercase sequence, labels on the right."""
    parts: list[str] = [f"<span class='map-pos'>{line_start:>{pos_width}}</span> "]
    run_status: str | None = None
    run_chars: list[str] = []
    # Invisible anchors at marker starts so table jumps still land on this line.
    for pos in range(line_start, line_end + 1):
        for cite in starts_at.get(pos, []):
            anchor = html.escape(marker_anchor_id(cite.candidate_id), quote=True)
            parts.append(f"<a class='map-anchor-target' id='{anchor}'></a>")

    def flush_run() -> None:
        nonlocal run_status, run_chars
        if not run_chars:
            return
        text = html.escape("".join(run_chars))
        if run_status is None:
            parts.append(text)
        else:
            css = _STATUS_CSS[run_status]
            parts.append(f"<span class='{css}'>{text}</span>")
        run_chars = []

    for pos in range(line_start, line_end + 1):
        status = status_at[pos]
        base = sequence[pos - 1]  # keep uppercase; color already marks the region
        if status != run_status:
            flush_run()
            run_status = status
        run_chars.append(base)
    flush_run()

    # Pad the visible sequence column so right-hand labels line up.
    visible_len = line_end - line_start + 1
    pad = max(0, seq_width - visible_len)
    if pad:
        parts.append(" " * pad)

    note_bits: list[str] = []
    for pos in range(line_start, line_end + 1):
        for cite in starts_at.get(pos, []):
            anchor = html.escape(marker_anchor_id(cite.candidate_id), quote=True)
            label = html.escape(cite.candidate_id)
            title = html.escape(cite.cite)
            css = _STATUS_CSS[cite.status]
            note_bits.append(
                f"<a class='map-label {css}' href='#{anchor}' title='{title}'>"
                f"{label}[{html.escape(cite.status)}]@{cite.start}-{cite.end}</a>"
            )
    note_html = ""
    if note_bits:
        note_html = (
            " <span class='map-note'>| "
            + "  ;  ".join(note_bits)
            + " <a class='to-top' href='#top' title='Back to top of page'>↑ top</a>"
            + "</span>"
        )
    return "<div class='map-line'>" + "".join(parts) + note_html + "</div>\n"


def build_annotated_map_html(
    rows: Sequence[dict],
    target_paths: Sequence[Path],
    target_label: str,
    *,
    line_width: int = 60,
    txt_name: str | None = None,
    reference_name: str | None = None,
    panel_size: int | None = None,
) -> tuple[str, set[str]]:
    """Return (HTML section, set of candidate_ids that have map anchors)."""
    if not target_paths:
        return "", set()
    contig_seq, contig_desc = _load_target_contigs(target_paths)
    if not contig_seq:
        return "", set()

    citations = _collect_marker_citations(rows, contig_seq)
    linked_ids = {cite.candidate_id for cite in citations}
    width = max(10, int(line_width))
    pos_width = max(8, len(str(max((len(seq) for seq in contig_seq.values()), default=1))))

    by_contig: dict[str, list[_MarkerCitation]] = {}
    for cite in citations:
        by_contig.setdefault(cite.contig, []).append(cite)

    body_parts: list[str] = []
    for contig, sequence in contig_seq.items():
        contig_cites = by_contig.get(contig, [])
        starts_at: dict[int, list[_MarkerCitation]] = {}
        for cite in contig_cites:
            starts_at.setdefault(cite.start, []).append(cite)
        status_at = _status_mask(len(sequence), contig_cites)
        body_parts.append(
            "<div class='map-contig'>"
            f"<h3>Contig <code>{html.escape(contig)}</code> "
            f"<span class='map-meta'>length={len(sequence):,}</span></h3>"
            f"<p class='map-meta'>source: {html.escape(contig_desc.get(contig, contig))}</p>"
            "<div class='map-seq'>"
        )
        for line_start in range(1, len(sequence) + 1, width):
            line_end = min(len(sequence), line_start + width - 1)
            body_parts.append(
                _render_map_line_html(
                    sequence, line_start, line_end, status_at, starts_at, pos_width, width,
                )
            )
        body_parts.append("</div></div>")

    legend = (
        "<p class='map-legend'>"
        "<span class='swatch map-pass'>PASS</span> "
        "<span class='swatch map-exclusive'>EXCLUSIVE</span> "
        "<span class='swatch map-error'>ERROR</span> "
        "<span class='swatch map-fail'>FAIL</span> "
        "— click a <code>candidate_id</code> in the table to jump here. "
        "Overlapping markers keep the worse status."
        "</p>"
    )
    ref_label = reference_name or Path(target_paths[0]).name
    n_panel = panel_size if panel_size is not None else len(target_paths)
    ref_note = (
        f"<p><b>Annotation reference:</b> <code>{html.escape(ref_label)}</code>"
    )
    if n_panel > 1:
        ref_note += (
            f" — map drawn on <b>1</b> of <b>{n_panel}</b> target assemblies "
            "(M.U.P. / marker coordinates are relative to this genome)."
        )
    ref_note += "</p>"
    txt_note = ""
    if txt_name:
        txt_note = (
            f"<p>Plain-text companion: <code>{html.escape(txt_name)}</code> "
            "(same coordinates; for editors that prefer .txt).</p>"
        )
    index_items = []
    for cite in citations:
        anchor = html.escape(marker_anchor_id(cite.candidate_id), quote=True)
        css = _STATUS_CSS[cite.status]
        index_items.append(
            f"<li><a class='{css}' href='#{anchor}'>"
            f"{html.escape(cite.candidate_id)}</a> "
            f"<span class='map-meta'>{html.escape(cite.status)} "
            f"{html.escape(cite.contig)}:{cite.start}-{cite.end}</span></li>"
        )
    index_html = (
        "<details open><summary>Marker jump list</summary>"
        f"<ul class='map-index'>{''.join(index_items)}</ul></details>"
        if index_items else "<p class='map-meta'>(no marker citations)</p>"
    )

    section = f"""
<section class="annotated-map" id="annotated-map">
  <h2>Annotated target map — {html.escape(target_label)}</h2>
  {ref_note}
  {legend}
  {txt_note}
  {index_html}
  {''.join(body_parts)}
</section>
"""
    return section, linked_ids

def _max_mismatch_for_panel(tests: Sequence[AmpliconResult], panel: str) -> int | None:
    values = [test.mismatches for test in tests if test.panel == panel]
    return max(values) if values else None


def _target_coverage_phrase(min_sensitivity: float) -> str:
    if min_sensitivity >= 1.0:
        return "All targets"
    return f"At least {100 * min_sensitivity:g}% of targets"


def _report_min_sensitivity(rows: Sequence[dict]) -> float:
    for row in rows:
        if row.get("min_target_sensitivity") is not None:
            return float(row["min_target_sensitivity"])
    return 1.0


def _results_html_index(
    target_mismatches: int | None,
    neighbor_mismatches: int | None,
    annotated_fasta: str | None = None,
    min_sensitivity: float = 1.0,
) -> str:
    """Column and value legend appended below the results table."""
    target_mm = html.escape(
        str(target_mismatches)
        if target_mismatches is not None
        else "the configured target mismatch allowance"
    )
    neighbor_mm = html.escape(
        str(neighbor_mismatches)
        if neighbor_mismatches is not None
        else "the configured neighbor mismatch allowance"
    )
    size_rule = (
        "both primers match exactly and form a product; the sequence around the "
        "primers does not have to match, and a target that lacks either primer is a miss"
    )
    # Plain-text entries are escaped; entries that embed <code> tokens are built safely.
    column_rows: list[tuple[str, str]] = [
        ("candidate_id", html.escape(
            "Stable primer-pair ID assigned after Primer3 (e.g. P00001). "
            "Click the ID in the table to jump to that marker in the annotated "
            "target map below (green, yellow, amber, and red). Also cited in annotated_<target>.txt."
        )),
        ("template_id", html.escape(
            "Primer3 sequence ID for the filtered unique-region marker template "
            "(region_n|marker_id)."
        )),
        ("locus", (
            "Where the amplicon sits on the annotation reference, from that genome's "
            "NCBI gene annotation. Blank when no annotation was found or the amplicon "
            "could not be placed. "
            "<b>genic</b> — the whole amplicon is inside one gene. "
            "<b>intergenic</b> — it overlaps no gene. "
            "<b>mixed</b> — it crosses a gene boundary or overlaps more than one gene. "
            "name, product, synonym, and locus_tag each appear on their own line, and only "
            "when NCBI has that value. A gene with no symbol still shows the product from "
            "its CDS or RNA. A blank line separates genes in a mixed amplicon. "
            "Passing pairs are listed with the highest genomity first."
        )),
        ("genomity", html.escape(
            "Fraction of the amplicon, from 0 to 1, that lies inside a gene on the "
            "annotation reference. 1 is fully genic, 0 is intergenic, and a mixed "
            "amplicon falls between them. Blank when no annotation was found or the "
            "amplicon could not be placed. Passing pairs are ordered by this score, "
            "highest first."
        )),
        ("left", html.escape("Forward primer sequence (5′→3′).")),
        ("right", html.escape("Reverse primer sequence (5′→3′).")),
        ("internal", html.escape(
            "Internal oligo / probe sequence when assay is qPCR; empty for conventional PCR."
        )),
        ("left_tm", html.escape(
            "Primer3-predicted melting temperature (°C) of the left primer."
        )),
        ("right_tm", html.escape(
            "Primer3-predicted melting temperature (°C) of the right primer."
        )),
        ("mup_length", html.escape(
            "Length in base pairs of the unique marker region found by M.U.P. "
            "(start_pos to end_pos), before the Primer3 template flanks are added."
        )),
        ("region_missing_targets", html.escape(
            "Target genomes that did not produce an amplicon. "
            "Each entry is the accession and, in parentheses, the organism and strain from "
            "that genome's FASTA header. A genome that lacks either primer is listed. "
            "Blank means every tested target amplified."
        )),
        ("amplicon_length", html.escape(
            "Primer3-designed amplicon length in base pairs: forward primer start to reverse "
            "primer end (Primer3's PRODUCT_SIZE). The amplicon can cover only part of the "
            "marker or extend into the flanks, so it can be shorter or longer than mup_length."
        )),
        ("penalty", html.escape(
            "Primer3 pair penalty (lower is better). Reflects deviation from ideal Tm, size, "
            "GC, and related design constraints—not SeqKit sensitivity."
        )),
        ("strict_sensitivity", html.escape(
            "Fraction of all target assemblies that yield an amplicon "
            f"when both primers match exactly (SeqKit). Range 0.0–1.0. A hit means {size_rule}. "
            f"Must be ≥ {min_sensitivity:g} for a computational Pass. A genome whose primers match "
            "only after substitutions is not counted as detected."
        )),
        (
            "tolerant_sensitivity",
            "Fraction of all target assemblies that yield an amplicon when up to "
            f"<code>{target_mm}</code> primer mismatch(es) are allowed. "
            "The product length can differ from the design. "
            "Range 0.0–1.0, measured on every target. Reported for comparison; "
            "it does not decide Pass.",
        ),
        (
            "off_target_count",
            "SeqKit panel exclusivity: number of <em>neighbor</em> assemblies that yield an "
            "amplicon when up to "
            f"<code>{neighbor_mm}</code> primer mismatch(es) are allowed. Must equal 0 for Pass. "
            "<em>not tested</em> means the pair missed the target sensitivity gate, so "
            "neighbors were skipped. "
            "This is <strong>not</strong> the broad BLAST database hit count "
            "(see <code>blast_off_target_hits</code>).",
        ),
        ("seqkit_hit_species", html.escape(
            "Neighbor species that yielded an amplicon in the SeqKit panel "
            "test, with how many neighbor genomes of that species hit (top 3). "
            "A passing pair lists the target genomes that did not amplify instead, "
            "by accession with the organism and strain from that genome's FASTA header. "
            "A pair with no neighbor hit and no listed miss is blank. "
            "Untested targets, from an early stop, are not listed; they still lower "
            "strict_sensitivity."
        )),
        ("blast_off_target_hits", html.escape(
            "Broad-database uniqueness: summed blastn-short off-target hits for the primer "
            "oligos (forward + reverse, and probe when include_probe is true) against the "
            "configured BLAST DB(s). Distinct from SeqKit off_target_count."
        )),
        ("blast_hit_species", html.escape(
            "Species of the BLAST hits counted in blast_off_target_hits, read from each "
            "database sequence title, with the number of hits per species (top 3, then "
            "'+N more species'). BLAST keeps at most "
            "max_target_seqs subjects per oligo, so rare species beyond that are not listed."
        )),
        ("specificity", html.escape(
            "1 − (off_target_count / number of neighbor assemblies). Range 0.0–1.0; "
            "1.0 means no neighbor produced an amplicon at the neighbor mismatch level."
        )),
        ("test_errors", html.escape(
            "Count of SeqKit in-silico PCR tests for this candidate that failed or timed out. "
            "Must equal 0 for Pass. When biology looks fine (target sensitivity gate met, zero "
            "neighbor hits, BLAST within max_blast_hits) but this count is > 0, the row is "
            "shaded amber (Error)."
        )),
        ("pass", html.escape(
            f"True only when strict_sensitivity ≥ {min_sensitivity:g} "
            "(both primers amplify in that share of every target; the sequence around "
            "the primers does not have to match), "
            "SeqKit off_target_count == 0, "
            "test_errors == 0, and (after SeqKit) blast_off_target_hits <= max_blast_hits "
            "when a BLAST DB is configured. Pairs that fail the SeqKit panel gate skip "
            "BLAST. The row color key above the table names Pass, Exclusive, Error, "
            "and Fail. This is an in-silico gate, not wet-lab validation."
        )),
        ("notes", html.escape(
            "SeqKit/test computational error detail and/or BLAST-gate notes for this candidate. "
            "Empty when there are no notes."
        )),
    ]
    definition_rows = "".join(
        f"<tr><th scope='row'><code>{html.escape(name)}</code></th><td>{description}</td></tr>"
        for name, description in column_rows
    )
    if annotated_fasta:
        fasta_note = (
            f"<h3>Annotated target map</h3>"
            f"<p>The interactive map is embedded below the results table. "
            f"Plain-text companion <code>{html.escape(annotated_fasta)}</code> "
            "keeps the same coordinates for text editors:</p>"
            "<ul>"
            "<li>Map colors match the row key: Pass, Exclusive, Error, and Fail.</li>"
            "<li>Click a <code>candidate_id</code> in the table to jump to "
            "<code>#marker-…</code> on the map.</li>"
            "<li>In the .txt file: lowercase bases + "
            "<code>&gt;&gt;&gt; START id[STATUS]@start-end</code> side notes.</li>"
            "</ul>"
        )
    else:
        fasta_note = ""
    return f"""
<section class="index" id="column-index">
  <h2>Index: column meanings</h2>
  <p>Each row in the table above is one Primer3 primer pair. Pairs are first tested with
  SeqKit <code>locate</code> (every primer binding site, paired into products of at most
  {MAX_PCR_PRODUCT_BP} bp) against every configured target and neighbor assembly.
  Pairs that pass that panel gate are then screened with <code>blastn-short</code> against
  the configured BLAST database(s). Values are computational screening metrics only.</p>
  <table class="index-table">
    <thead><tr><th>Column</th><th>Meaning</th></tr></thead>
    <tbody>{definition_rows}</tbody>
  </table>
  <h3>Row colors</h3>
  <ul>
    <li><span class="swatch pass">Pass</span> — meets the pass rule above.</li>
    <li><span class="swatch exclusive">Exclusive</span> — not passing, and in no neighbor.
        Sensitivity is below the gate, <code>off_target_count</code> is 0, and BLAST found
        nothing.</li>
    <li><span class="swatch error">Error</span> — targets and neighbors look correct, but one or
        more SeqKit tests errored or timed out (<code>test_errors</code> &gt; 0).</li>
    <li><span class="swatch fail">Fail</span> — hits a neighbor or a BLAST subject, or the
        neighbor screen did not finish (may also have test errors).</li>
  </ul>
  {fasta_note}
  <h3>Value conventions</h3>
  <ul>
    <li>Sensitivities and specificity are fractions from 0.0 to 1.0 (1.0 = 100% of the panel).</li>
    <li>Mismatch levels used for this report: targets up to <code>{target_mm}</code>;
        neighbors up to <code>{neighbor_mm}</code>.</li>
    <li>Empty <code>internal</code> means no probe was designed (non-qPCR assay or Primer3 returned none).</li>
  </ul>
</section>
"""


def _pipeline_process_html(
    *,
    n_targets: int,
    n_neighbors: int,
    target_mm: int | None,
    neighbor_mm: int | None,
    min_sensitivity: float = 1.0,
) -> str:
    """Compact how-it-works blurb + simple stage flowchart for results.html."""
    t_label = f"{n_targets} target" + ("" if n_targets == 1 else "s") if n_targets else "targets"
    n_label = (
        f"{n_neighbors} neighbor" + ("" if n_neighbors == 1 else "s")
        if n_neighbors else "neighbors"
    )
    t_mm = str(target_mm) if target_mm is not None else "N"
    n_mm = str(neighbor_mm) if neighbor_mm is not None else "N"
    stages = [
        ("1", "Inputs", f"{html.escape(t_label)} + {html.escape(n_label)}", "in"),
        ("2", "M.U.P.", "Marker Uniquity Probability — regions common in targets, absent in neighbors", "find"),
        ("3", "GenMap", "Score how cleanly each region maps", "filter"),
        ("4", "Primer3", "Design primer / probe pairs on filtered markers", "design"),
        ("5", "SeqKit", f"Amplicon tests on panels (≤{html.escape(t_mm)} / ≤{html.escape(n_mm)} mm)", "test"),
        ("6", "BLAST", "blastn-short oligos vs broader DB (passers only)", "screen"),
        ("7", "Report", "Rank, color Pass / Exclusive / Error / Fail, annotate map", "out"),
    ]
    boxes: list[str] = []
    for index, (num, title, detail, kind) in enumerate(stages):
        boxes.append(
            f"<div class='flow-step flow-{html.escape(kind)}'>"
            f"<div class='flow-num'>{html.escape(num)}</div>"
            f"<div class='flow-title'>{html.escape(title)}</div>"
            f"<div class='flow-detail'>{detail}</div>"
            f"</div>"
        )
        if index < len(stages) - 1:
            boxes.append("<div class='flow-arrow' aria-hidden='true'>→</div>")
    return f"""
<section class="process" id="how-it-works">
  <h2>How this report was produced</h2>
  <p>The pipeline searches for diagnostic primer pairs that amplify in the configured
  share of every scored target genome, and in none of the configured
  <strong>neighbor</strong> genomes. A genome that lacks either primer did not amplify
  and counts as a miss. The sequence between the primers does not have to be the
  same in every genome. Surviving oligos are then screened against a broader
  BLAST database.</p>
  <div class="flow" role="list">
    {''.join(boxes)}
  </div>
  <ol class="process-notes">
    <li><b>M.U.P.</b> (Marker Uniquity Probability) builds a presence/absence contrast
    (shared by most/all targets, missing in neighbors) via canonical k-mers.</li>
    <li><b>GenMap</b> scores how cleanly each region maps. When it runs, a region below the mappability floor is dropped. Primer3 does not read that score. Windows skips this stage.</li>
    <li><b>Primer3</b> designs candidate pairs (and a probe for qPCR assays).</li>
    <li><b>SeqKit</b> is the panel gate: {html.escape(_target_coverage_phrase(min_sensitivity))} must amplify with both primers matching exactly. A genome that lacks either primer is a miss. Zero neighbor hits.</li>
    <li><b>BLAST</b> only runs on SeqKit-passing pairs; hits feed <code>blast_off_target_hits</code>.</li>
    <li>Green, yellow, amber, and red rows are Pass, Exclusive, Error, and Fail. That is an in-silico gate, not wet-lab validation.</li>
  </ol>
</section>
"""


_IDENTITY_TSV_FIELDS = ["file", "accession", "folder", "scored_as", "status",
                        "species", "ani", "checked_locally", "local_species", "local_ani",
                        "local_af", "local_reference", "reason"]


def write_identity_tsv(identity_check: dict, work: Path) -> Path:
    """Write excluded, reclassified and locally resolved panel genomes to excluded_panel.tsv."""
    path = work / "excluded_panel.tsv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=_IDENTITY_TSV_FIELDS, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        seen: set[str] = set()
        for genome in [*identity_check.get("excluded", []),
                       *identity_check.get("reclassified", []),
                       *identity_check.get("locally_resolved", [])]:
            if genome.get("file") in seen:
                continue
            seen.add(genome.get("file"))
            writer.writerow({**genome, "scored_as": genome.get("scored_as") or "excluded"})
    return path


def _identity_check_html(identity_check: dict | None) -> str:
    if not identity_check:
        return ""
    species = html.escape(str(identity_check.get("target_species") or ""))
    min_ani = float(identity_check.get("min_ani") or 0)

    def ani_text(value) -> str:
        return "—" if value is None else f"{float(value):g}%"

    def table(genomes: Sequence[dict], empty: str) -> str:
        if not genomes:
            return f"<p class='map-meta'>{html.escape(empty)}</p>"
        body = "".join(
            "<tr>"
            f"<td><code>{html.escape(str(g.get('accession') or g.get('file') or ''))}</code></td>"
            f"<td>{html.escape(str(g.get('folder') or ''))}</td>"
            f"<td>{html.escape(str(g.get('scored_as') or 'excluded'))}</td>"
            f"<td><i>{html.escape(str(g.get('species') or '—'))}</i></td>"
            f"<td>{html.escape(ani_text(g.get('ani')))}</td>"
            f"<td>{html.escape(str(g.get('status') or 'not checked'))}</td>"
            f"<td>{html.escape(str(g.get('reason') or ''))}</td>"
            "</tr>"
            for g in genomes
        )
        return (
            "<table><thead><tr><th>Accession</th><th>Folder</th><th>Scored as</th>"
            "<th>NCBI ANI species</th><th>ANI</th><th>Check status</th><th>Reason</th>"
            f"</tr></thead><tbody>{body}</tbody></table>"
        )

    reclassified = identity_check.get("reclassified") or []
    excluded = identity_check.get("excluded") or []
    unchecked = identity_check.get("unchecked") or []
    local_resolved = identity_check.get("locally_resolved") or []
    notes = "".join(
        f"<p class='map-meta'>{html.escape(str(note))}</p>"
        for note in identity_check.get("notes") or []
    )
    local_section = ""
    if local_resolved:
        local_rows = "".join(
            "<tr>"
            f"<td><code>{html.escape(str(g.get('accession') or g.get('file') or ''))}</code></td>"
            f"<td>{html.escape(str(g.get('folder') or ''))}</td>"
            f"<td>{html.escape(str(g.get('scored_as') or ''))}</td>"
            f"<td><i>{html.escape(str(g.get('local_species') or '—'))}</i></td>"
            f"<td>{html.escape(ani_text(g.get('local_ani')))}</td>"
            f"<td>{html.escape(ani_text(g.get('local_af')))}</td>"
            f"<td><code>{html.escape(str(g.get('local_reference') or ''))}</code></td>"
            f"<td>{html.escape(str(g.get('status') or 'not checked'))}</td>"
            "</tr>"
            for g in local_resolved
        )
        local_section = (
            f"<h3>Resolved by local ANI check ({len(local_resolved)})</h3>"
            "<p>NCBI could not place these genomes, so skani compared each against panel "
            "genomes NCBI had confirmed; the best reference's species decided how it is scored.</p>"
            "<table><thead><tr><th>Accession</th><th>Folder</th><th>Scored as</th>"
            "<th>Local ANI species</th><th>ANI</th><th>Aligned</th><th>Reference</th>"
            f"<th>NCBI status</th></tr></thead><tbody>{local_rows}</tbody></table>"
        )
    unchecked_note = ""
    if unchecked:
        unchecked_note = (
            f"<p><b>{len(unchecked)}</b> genome(s) had no NCBI taxonomy check and keep "
            "their folder label (see <code>identity_check.unchecked</code> in results.json).</p>"
        )
    if len(species.split()) >= 2:
        rules = (
            f"Status OK: scored as a target when the best match is <i>{species}</i> at "
            f"ANI ≥ {min_ani:g}%, and as a neighbor when the best match is another species. "
            f"Failed or Inconclusive status, or a best match to <i>{species}</i> below "
            f"{min_ani:g}% (borderline): excluded from sensitivity and specificity."
        )
    else:
        rules = (
            f"Status OK: scored as a target when the best match is any <i>{species}</i> "
            "species, and as a neighbor when it is outside the genus. Failed or Inconclusive "
            "status: excluded from sensitivity and specificity."
        )
    return f"""
<section class="panel-list" id="identity-check">
  <h2>Panel identity check (NCBI ANI)</h2>
  <p>Before SeqKit scoring, each genome's NCBI Datasets ANI taxonomy check decided how its
  hit/miss counts. {rules} M.U.P. discovery
  still used the panel folders as configured. Scored:
  <b>{int(identity_check.get("n_scored_targets") or 0)}</b> target(s),
  <b>{int(identity_check.get("n_scored_neighbors") or 0)}</b> neighbor(s).
  Full list: <code>excluded_panel.tsv</code>.</p>
  <h3>Reclassified ({len(reclassified)})</h3>
  {table(reclassified, "No genome was scored on the other side from its folder.")}
  <h3>Excluded ({len(excluded)})</h3>
  {table(excluded, "No genome was excluded.")}
  {local_section}
  {unchecked_note}
  {notes}
</section>
"""


def write_fragmented_tsv(fragmented: Sequence[dict], work: Path) -> Path:
    path = work / "fragmented_targets.tsv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["file", "contigs"], delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(fragmented, key=lambda g: (-int(g["contigs"]), g["file"])))
    return path


def _fragmented_targets_html(fragmented: Sequence[dict] | None, max_contigs: int | None) -> str:
    if not fragmented:
        return ""
    body = "".join(
        f"<tr><td><code>{html.escape(str(g['file']))}</code></td><td>{int(g['contigs'])}</td></tr>"
        for g in sorted(fragmented, key=lambda g: (-int(g["contigs"]), g["file"]))
    )
    limit = f" more than {int(max_contigs)} contigs" if max_contigs else " too many contigs"
    return f"""
<section class="panel-list" id="fragmented-targets">
  <h2>Fragmented targets not scored by SeqKit ({len(fragmented)})</h2>
  <p>These draft assemblies are in{html.escape(limit)}. A contig break can split a primer
  site or amplicon, so their hits/misses are left out of sensitivity. M.U.P. still counted
  them when estimating region presence. List: <code>fragmented_targets.tsv</code>.</p>
  <table><thead><tr><th>File</th><th>Contigs</th></tr></thead><tbody>{body}</tbody></table>
</section>
"""


_SELECTION_LABELS = {
    "guppy": "Guppy's top picks",
    "penalty": "Primer3 penalty",
    "novel": "Unfamiliar to Guppy (guaranteed slot)",
    "explore": "Random exploration",
}


def _region_selection_html(report: dict | None) -> str:
    if not report:
        return ""

    def table(counts: dict) -> str:
        body = "".join(
            f"<tr><td>{html.escape(_SELECTION_LABELS.get(method, method))}</td>"
            f"<td>{c['regions']}</td><td>{c['passing']}</td>"
            f"<td>{(c['passing'] / c['regions']):.0%}</td></tr>"
            for method in ("guppy", "penalty", "novel", "explore")
            if (c := counts.get(method)) and c["regions"]
        )
        return ("<table><thead><tr><th>How the region was chosen</th><th>Regions tested</th>"
                f"<th>Passing</th><th>Pass rate</th></tr></thead><tbody>{body}</tbody></table>")

    warning = report.get("warning")
    verdict = (
        f"<p style='background:#fff1f0;border:1px solid #e57373;padding:.5rem'><b>Warning:</b> "
        f"{html.escape(warning)}</p>" if warning
        else f"<p>{html.escape(report.get('verdict') or '')}</p>"
    )
    explored = report.get("explored_this_run") or 0
    explored_note = (
        f"<p>This run: {report.get('explored_passing_this_run', 0)} of {explored} randomly "
        "explored region(s) passed. The ranking alone would not have tested them.</p>"
        if explored else ""
    )
    return f"""
<section class="panel-list" id="region-selection">
  <h2>Region selection check</h2>
  <p>Shows whether the ranking that decides which regions reach SeqKit is leaving passing regions
  untested. Randomly explored regions are the yardstick: if they pass as often as the ranked
  picks, the ranking is missing good regions. Per-region detail: <code>region_selection.tsv</code>.</p>
  {verdict}
  {explored_note}
  <h3>This run</h3>
  {table(report.get("this_run") or {})}
  <h3>All logged runs with the same ranking</h3>
  {table(report.get("all_runs") or {})}
</section>
"""


def write_reports(
    rows: Sequence[dict],
    tests: Sequence[AmpliconResult],
    work: Path,
    *,
    target_paths: Sequence[Path] | None = None,
    neighbor_paths: Sequence[Path] | None = None,
    target_label: str | None = None,
    annotation_reference: Path | None = None,
    identity_check: dict | None = None,
    fragmented_targets: Sequence[dict] | None = None,
    max_scored_target_contigs: int | None = None,
    region_selection: dict | None = None,
) -> None:
    neighbor_summaries = summarize_panel_assemblies(neighbor_paths or ())
    target_summaries = summarize_panel_assemblies(target_paths or ())
    panel_tsv = write_panel_tsv(target_paths or (), neighbor_paths or (), work)
    map_reference: Path | None = None
    map_reference_name: str | None = None
    if target_paths:
        if annotation_reference is not None:
            map_reference = Path(annotation_reference)
        else:
            preferred_contigs = {
                str(row.get("contig") or "").strip()
                for row in rows
                if str(row.get("contig") or "").strip()
            }
            map_reference = pick_annotation_reference(
                target_paths, preferred_contigs=preferred_contigs,
            )
        map_reference_name = map_reference.name
    json_path = work / "results.json"
    json_path.write_text(json.dumps({
                                     "candidates": rows,
                                     "target_panel": target_summaries,
                                     "neighbor_panel": neighbor_summaries,
                                     "annotation_reference": map_reference_name,
                                     "identity_check": identity_check,
                                     "unscored_fragmented_targets": list(fragmented_targets or []),
                                     "region_selection": region_selection,
                                    }, indent=2))
    if identity_check is not None:
        write_identity_tsv(identity_check, work)
    if fragmented_targets:
        write_fragmented_tsv(fragmented_targets, work)
    fields = ["candidate_id", "template_id", "locus", "genomity", "left", "right", "internal", "left_tm",
              "right_tm", "mup_length", "region_missing_targets", "amplicon_length", "penalty",
              "strict_sensitivity", "tolerant_sensitivity",
              "off_target_count", "seqkit_hit_species",
              "blast_off_target_hits", "blast_hit_species", "specificity", "test_errors",
              "pass", "notes"]
    # Backfill notes from test objects when regenerating older results.json payloads.
    errors_by_id: dict[str, list[str]] = {}
    for test in tests:
        if getattr(test, "error", None):
            errors_by_id.setdefault(test.candidate_id, []).append(_format_test_error_note(test))
    for row in rows:
        if not row.get("error_details") and row.get("candidate_id") in errors_by_id:
            row["error_details"] = list(errors_by_id[row["candidate_id"]])
            row["notes"] = "; ".join(row["error_details"])
        elif "notes" not in row:
            row["notes"] = "; ".join(row.get("error_details") or [])
        if "amplicon_length" not in row and "product_size" in row:
            row["amplicon_length"] = row.pop("product_size")
        if row.get("mup_length") in (None, ""):
            start, end = row.get("start_pos"), row.get("end_pos")
            if row.get("marker_length") not in (None, ""):
                row["mup_length"] = row.pop("marker_length")
            elif start not in (None, "") and end not in (None, ""):
                row["mup_length"] = int(end) - int(start) + 1
            elif row.get("sequence"):
                row["mup_length"] = len(row["sequence"])

    with (work / "results.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction = "ignore")
        writer.writeheader(); writer.writerows(rows)

    annotated_name: str | None = None
    map_html = ""
    linked_ids: set[str] = set()
    label = target_label or work.name
    n_targets = len(target_paths or ())
    if map_reference is not None:
        annotated_path = write_annotated_target_fasta(
            rows, [map_reference], work, label,
            reference_name=map_reference_name,
            panel_size=n_targets,
        )
        if annotated_path is not None:
            annotated_name = annotated_path.name
        map_html, linked_ids = build_annotated_map_html(
            rows, [map_reference], label, txt_name=annotated_name,
            reference_name=map_reference_name,
            panel_size=n_targets,
        )

    table_rows = []
    for index, r in enumerate(rows, 1):
        cells: list[str] = [f"<td class='row-index'>{index}</td>"]
        for key in fields:
            value = r.get(key, "")
            if value is None and key in {"off_target_count", "specificity"}:
                value = "not tested"
            text = html.escape(str(value))
            if key == "locus" and text:
                lines = text.split("\n")
                if lines[0] in {"genic", "mixed", "intergenic"}:
                    lines[0] = f"<b>{lines[0]}</b>"
                text = "<br>".join(lines)
            if key == "candidate_id":
                candidate = str(value or "").strip()
                if candidate in linked_ids:
                    anchor = html.escape(marker_anchor_id(candidate), quote=True)
                    text = (
                        f"<a class='jump-link' href='#{anchor}' "
                        f"title='Jump to marker on annotated map'>{text}</a>"
                    )
            cells.append(f"<td>{text}</td>")
        table_rows.append(f"<tr class='{result_row_class(r)}'>{''.join(cells)}</tr>")
    target_mismatches = _max_mismatch_for_panel(tests, "target")
    neighbor_mismatches = _max_mismatch_for_panel(tests, "neighbor")
    min_sensitivity = _report_min_sensitivity(rows)
    index_section = _results_html_index(
        target_mismatches, neighbor_mismatches, annotated_fasta=annotated_name,
        min_sensitivity=min_sensitivity,
    )
    process_section = _pipeline_process_html(
        n_targets=len(target_summaries),
        n_neighbors=len(neighbor_summaries),
        target_mm=target_mismatches,
        neighbor_mm=neighbor_mismatches,
        min_sensitivity=min_sensitivity,
    )
    neighbor_section = _panel_list_html(
        "Neighbor genomes tested",
        "neighbor-panel",
        neighbor_summaries,
        "SeqKit specificity screened primers against this neighbor panel"
        + (" (after the NCBI identity check)" if identity_check is not None else "")
        + " —",
    )
    panel_note = " Both panels are listed in <code>panel.tsv</code>." if panel_tsv else ""
    target_intro = (
        "SeqKit sensitivity screened primers against this target panel —"
        + panel_note
    )
    if map_reference_name and n_targets > 1:
        target_intro = (
            "SeqKit sensitivity screened primers against this target panel. "
            f"The annotated map / plain-text companion uses "
            f"<code>{html.escape(map_reference_name)}</code> as the coordinate "
            "reference (1 of the targets below) —"
            + panel_note
        )
    target_section = _panel_list_html(
        "Target genomes tested",
        "target-panel",
        target_summaries,
        target_intro,
        highlight_files={map_reference_name} if map_reference_name else None,
    )
    fasta_blurb = ""
    if map_html or annotated_name:
        parts = [
            "<p><b>Annotated target map:</b> color-coded sequence is embedded "
            "<a href='#annotated-map'>below</a>. "
            "Click a <code>candidate_id</code> to jump to that marker "
            "(green = Pass, yellow = Exclusive, amber = Error, red = Fail)."
        ]
        if map_reference_name and n_targets > 1:
            parts.append(
                f" Drawn on reference <code>{html.escape(map_reference_name)}</code>"
                f" (1 of {n_targets} targets)."
            )
        if annotated_name:
            parts.append(
                f" Plain-text copy: <code>{html.escape(annotated_name)}</code>."
            )
        parts.append("</p>")
        fasta_blurb = "".join(parts)
    panel_nav = ""
    if neighbor_summaries or target_summaries:
        links = []
        if target_summaries:
            links.append(
                f"<a href='#target-panel'>{len(target_summaries)} target"
                f"{'' if len(target_summaries) == 1 else 's'}</a>"
            )
        if neighbor_summaries:
            links.append(
                f"<a href='#neighbor-panel'>{len(neighbor_summaries)} neighbor"
                f"{'' if len(neighbor_summaries) == 1 else 's'}</a>"
            )
        if fragmented_targets:
            links.append(
                f"<a href='#fragmented-targets'>{len(fragmented_targets)} fragmented target"
                f"{'' if len(fragmented_targets) == 1 else 's'} not scored</a>"
            )
        if identity_check is not None:
            links.append("<a href='#identity-check'>NCBI identity check</a>")
        if region_selection:
            label = "region selection check"
            if region_selection.get("warning"):
                label += " ⚠"
            links.append(f"<a href='#region-selection'>{label}</a>")
        panel_nav = (
            "<p><b>Test panels:</b> "
            + " · ".join(links)
            + " · <a href='#how-it-works'>how it works</a>"
            + " (panels + process notes follow the table index).</p>"
        )
    document = f"""<!doctype html><html><head><meta charset='utf-8'>
                <meta http-equiv='Cache-Control' content='no-cache, no-store, must-revalidate'>
                <meta http-equiv='Pragma' content='no-cache'>
                <meta http-equiv='Expires' content='0'>
                <title>Genomic Uniquity Pipeline Diagnostic Primer Report</title>
                <style>
                body{{font-family:system-ui;margin:2rem;line-height:1.45;max-width:100%}}
                table{{border-collapse:collapse;width:100%}}
                th,td{{border:1px solid #bbb;padding:.4rem;vertical-align:top}}
                th{{background:#eee}}
                .row-index{{text-align:right;color:#555;white-space:nowrap}}
                .pass{{background:#c8e6c9}}
                .exclusive{{background:#e4d59a}}
                .error{{background:#ffe082}}
                .fail{{background:#ffcdd2}}
                .row-legend{{margin:.2rem 0 1rem}}
                .row-legend .swatch{{margin:.1rem .45rem .1rem 0}}
                code{{background:#eee;padding:.1rem .25rem}}
                .index{{margin-top:2.5rem;padding-top:1rem;border-top:2px solid #888}}
                .panel-list{{margin-top:2.5rem;padding-top:1rem;border-top:2px solid #888}}
                .panel-list ol{{padding-left:1.25rem}}
                .panel-fold{{margin:.5rem 0}}
                .panel-fold summary{{cursor:pointer;font-weight:600}}
                .map-ref-badge{{display:inline-block;margin-left:.35rem;padding:.05rem .4rem;
                  font-size:.8rem;font-weight:600;background:#e8f0fe;border:1px solid #9bb7f0;
                  border-radius:4px}}
                .panel-list li{{margin:.35rem 0}}
                .process{{margin:1.5rem 0 2rem;padding:1rem 1.1rem 1.1rem;
                  border:1px solid #c5d0dc;border-radius:8px;background:#f7fafc}}
                .process h2{{margin-top:0}}
                .flow{{display:flex;flex-wrap:wrap;align-items:stretch;gap:.35rem .2rem;
                  margin:1rem 0 .75rem}}
                .flow-step{{flex:1 1 7.5rem;min-width:7rem;max-width:11rem;
                  border:1px solid #9aa8b8;border-radius:8px;padding:.55rem .6rem;
                  background:#fff;box-shadow:0 1px 0 rgba(0,0,0,.04)}}
                .flow-num{{display:inline-block;width:1.35rem;height:1.35rem;line-height:1.35rem;
                  text-align:center;border-radius:50%;background:#1565c0;color:#fff;
                  font-size:.8rem;font-weight:700;margin-bottom:.25rem}}
                .flow-title{{font-weight:700;font-size:.95rem}}
                .flow-detail{{font-size:.82rem;color:#445;margin-top:.2rem;line-height:1.35}}
                .flow-arrow{{display:flex;align-items:center;color:#1565c0;font-size:1.25rem;
                  font-weight:700;padding:0 .1rem;user-select:none}}
                .flow-in{{border-color:#6a9bd1}}
                .flow-find{{border-color:#5b8f6a}}
                .flow-filter{{border-color:#7a8f5b}}
                .flow-design{{border-color:#8f7a5b}}
                .flow-test{{border-color:#8f5b7a}}
                .flow-screen{{border-color:#5b6a8f}}
                .flow-out{{border-color:#5b8f8f}}
                .process-notes{{margin:.4rem 0 0;padding-left:1.2rem;font-size:.92rem}}
                .process-notes li{{margin:.25rem 0}}
                .index-table th[scope=row]{{width:12rem;white-space:nowrap;background:#f7f7f7;text-align:left}}
                .swatch{{display:inline-block;padding:.15rem .5rem;border:1px solid #bbb;margin-right:.35rem}}
                .swatch.pass,.swatch.map-pass{{background:#c8e6c9}}
                .swatch.exclusive,.swatch.map-exclusive{{background:#e4d59a}}
                .swatch.error,.swatch.map-error{{background:#ffe082}}
                .swatch.fail,.swatch.map-fail{{background:#ffcdd2}}
                a.jump-link{{color:inherit;font-weight:600;text-decoration:underline}}
                a.jump-link:hover{{background:#fff3}}
                .annotated-map{{margin-top:2.5rem;padding-top:1rem;border-top:2px solid #888}}
                .map-legend{{margin:.5rem 0 1rem}}
                .map-meta{{color:#555;font-size:.92rem}}
                .map-index{{columns:2;gap:1.5rem}}
                .map-index a{{font-weight:600;text-decoration:none}}
                .map-index a.map-pass{{color:#1b5e20}}
                .map-index a.map-exclusive{{color:#7d6840}}
                .map-index a.map-error{{color:#e65100}}
                .map-index a.map-fail{{color:#b71c1c}}
                .map-contig{{margin:1.25rem 0 2rem}}
                .map-seq{{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
                  font-size:12px;line-height:1.55;overflow-x:auto;background:#fafafa;
                  border:1px solid #ddd;padding:.75rem;border-radius:4px}}
                .map-line{{white-space:pre}}
                .map-pos{{color:#888;user-select:none}}
                .map-pass{{background:#c8e6c9}}
                .map-exclusive{{background:#e4d59a}}
                .map-error{{background:#ffe082}}
                .map-fail{{background:#ffcdd2}}
                a.map-anchor-target{{scroll-margin-top:4rem;position:relative}}
                a.map-label{{display:inline-block;margin:0 .15rem;padding:0 .3rem;
                  border-radius:3px;font-weight:700;text-decoration:none}}
                a.map-label:target,a.map-anchor-target:target + span,
                .map-line:has(a.map-anchor-target:target){{outline:none}}
                .map-line:has(a.map-anchor-target:target){{background:#e3f2fd}}
                .map-note{{color:#666}}
                a.to-top{{margin-left:.45rem;padding:.05rem .35rem;border:1px solid #bbb;
                  border-radius:3px;background:#f5f5f5;color:#444;font-size:.85em;
                  font-weight:600;text-decoration:none;white-space:nowrap}}
                a.to-top:hover{{background:#e8e8e8;color:#111}}
                #scroll-progress{{position:fixed;top:0;right:0;width:3px;height:100vh;
                  background:rgba(0,0,0,.06);z-index:1000;pointer-events:none}}
                #scroll-progress > span{{display:block;width:100%;height:0%;
                  background:rgba(21,101,192,.45);transition:height 40ms linear}}
                @media (max-width:820px){{
                  .flow-arrow{{display:none}}
                  .flow-step{{max-width:none}}
                }}
                </style>
                <script>
                // If the browser restores this tab from bfcache, force a reload so a
                // newer results.html on disk is shown after the next pipeline run.
                window.addEventListener('pageshow', function (event) {{
                  if (event.persisted) {{ location.reload(); }}
                }});
                (function () {{
                  function updateScrollProgress() {{
                    var bar = document.getElementById('scroll-progress-bar');
                    if (!bar) return;
                    var doc = document.documentElement;
                    var max = doc.scrollHeight - doc.clientHeight;
                    var pct = max > 0 ? (doc.scrollTop / max) * 100 : 0;
                    bar.style.height = pct + '%';
                  }}
                  window.addEventListener('scroll', updateScrollProgress, {{passive: true}});
                  window.addEventListener('resize', updateScrollProgress);
                  document.addEventListener('DOMContentLoaded', updateScrollProgress);
                }})();
                </script>
                </head><body>
                <div id="scroll-progress" aria-hidden="true"><span id="scroll-progress-bar"></span></div>
                <h1 id="top">Genomic Uniquity Pipeline Diagnostic Primer Report</h1><p>Generated {html.escape(utc_now())}. Research-use-only in-silico screening. Wet-lab validation is required.</p>
                <p><b>Pass rule:</b> {html.escape(_target_coverage_phrase(min_sensitivity))} yield an amplicon from both primers matching exactly. The sequence around the primers does not have to match. No neighbor yields an amplicon, and no computational test errored.</p>
                <p class='row-legend'><b>Row colors:</b>
                <span class='swatch pass'>Pass</span> meets the pass rule.
                <span class='swatch exclusive'>Exclusive</span> sensitivity is below the gate, in no neighbor, and BLAST found nothing.
                <span class='swatch error'>Error</span> targets and neighbors look correct, but a SeqKit test errored or timed out.
                <span class='swatch fail'>Fail</span> hits a neighbor or a BLAST subject, or the neighbor screen did not finish.
                </p>
                {panel_nav}
                {fasta_blurb}
                <table><thead><tr><th class='row-index'>index</th>{''.join(f'<th>{html.escape(k)}</th>' for k in fields)}</tr></thead><tbody>{''.join(table_rows)}</tbody></table>
                {target_section}
                {_fragmented_targets_html(fragmented_targets, max_scored_target_contigs)}
                {neighbor_section}
                {_identity_check_html(identity_check)}
                {_region_selection_html(region_selection)}
                {index_section}
                {process_section}
                {map_html}
                </body></html>"""
    html_path = work / "results.html"
    html_path.write_text(document, encoding="utf-8")
    write_results_html_zip(html_path)


def write_results_html_zip(html_path: Path) -> Path:
    """Zip results.html beside itself, with the HTML as the only archive member."""
    zip_path = html_path.with_name(html_path.name + ".zip")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        archive.write(html_path, arcname=html_path.name)
    return zip_path