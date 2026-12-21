#configuration-driven deterministic workflow.
#this module stages configured panels, runs deterministic analysis,
#and writes machine-readable results and reports.

from __future__ import annotations
import argparse, csv, hashlib, json, logging, os, random, re, shutil, signal, subprocess, sys, tempfile, time, traceback, webbrowser
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from collections.abc import Callable, Iterable, Sequence
from types import SimpleNamespace
from .cpu_limit import processor_count, run_adaptive_pool, worker_count
from .adapters import (
    GenMapIntervalIndex,
    aggregate_genmap_scores, blastn_short, 
    assert_blast_dbs_exclude_panels,
    BlastHit,
    UNKNOWN_SPECIES,
    format_species_counts,
    build_genmap_interval_index,
    combine_genmap_min,
    genmap_index, 
    genmap_mappability, 
    load_genmap_bedgraphs,
    parse_blast_tabular,
    qualifying_blast_hits,
    species_from_title,
    select_genmap_bedgraphs_for_scoring,
    )
from .gene_locus import annotate_locus_column, cache_gff, load_gff, report_sort_key
from .identity_check import PanelIdentity, run_identity_check
from .kmer_uniqueness import (
    CONSERVATION_FILE, CONSERVATION_WINDOW_KMERS, ConservationTrack,
    build_shared_site_track, run_kmer_uniqueness,
)
from .legacy_pipeline import (
    AmpliconResult,
    FastaRecord, 
    PipelineError,
    format_run_failure, 
    PrimerSet,
    SEQKIT_MODES,
    assembly_species,
    confidence_rating,
    evaluate,
    strain_by_accession,
    with_missing_strains,
    pick_annotation_reference,
    group_by_region,
    read_fasta, 
    run_primer3, 
    SHARED_PRIMER_MIN_SIZE,
    SHARED_PRIMER_MIN_TM,
    select_regions,
    stage_panel,
    test_primers, 
    validate_unique_headers, 
    write_fasta,
    write_reports
    )
# --- BEGIN AGENT-ADDED CODE ---
from .app.progress import format_duration
from .loading_bar import StickyLoadingBar, ui_events_enabled, write_ui_event
# --- END AGENT-ADDED CODE ---

from .models import Marker, Primer
from .ncbi import download_accessions, run_download_name
from .scoring import rank_markers
from .training_log import (
    RUN_ID_FILE as TRAINING_RUN_ID_FILE,
    append_training_rows,
    design_fingerprint,
    fill_shared_marker_fields,
    new_run_id,
    read_rows as read_training_log,
)
from .tool_output import (
    disable_tool_output_log,
    enable_tool_output_log,
    open_tool_output_terminal,
    tool_output_log_name,
)
from .disk_cache import (
    cleanup_temp_dirs,
    copy_linked,
    ensure_run_disk_space,
    panel_bytes,
    remove_run_indexes,
    reuse_snapshot_bytes,
)


_COORDINATE_PATTERNS = (
    re.compile(r"(?P<contig>[^|\s:;,]+):(?P<start>\d+)(?:-|\.\.) (?P<end>\d+)", re.X),
    re.compile(r"(?P<contig>[^|\s(]+?)(?:_)?\((?P<start>\d+)\.\.(?P<end>\d+)\)"),
    re.compile(r"(?:contig|seq|sequence)=(?P<contig>[^|\s;,]+).*?start=(?P<start>\d+).*?end=(?P<end>\d+)", re.I)
)
_RUN_DIR_PATTERN = re.compile(r"^run_(\d+)_")
_IGNORE_OUTPUT_NAMES = {".DS_Store", ".gitkeep"}
_RUN_STATUS_NAME = "run_status.json"
_PANEL_FINGERPRINT_NAME = "panel_fingerprint.json"
_UPSTREAM_CHECKPOINT_NAME = "upstream_checkpoint.json"
_EXPLICIT_INCOMPLETE_STATUSES = frozenset({"incomplete", "aborted", "failed"})
_PANEL_CACHE_NAMES = (
    "unique_regions.fasta",
    "kmer_uniqueness_stats.json",
    CONSERVATION_FILE,
    "mappability",
    "mappability_panel",
    "mappability_targets",
)
_UPSTREAM_CACHE_NAMES = (
    _UPSTREAM_CHECKPOINT_NAME,
    "markers.json",
    "filtered_regions.fasta",
    "presence_matrix.tsv",
    "primer3",
)
_ARCHIVE_BULK_NAMES = (
    _UPSTREAM_CHECKPOINT_NAME,
    "presence_matrix.tsv",
    "in_silico_tests",
    "targets",
    "neighbors",
    "mappability",
    "mappability_panel",
    "mappability_targets",
    "blast_db_check",
)
_SLIM_RESULTS_MIN_BYTES = 50 * 1024 * 1024


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def panel_content_fingerprint(paths: Sequence[Path]) -> str:
    """Order-independent SHA-256 over the contents of every panel FASTA."""
    digests = sorted(_sha256_file(path) for path in paths)
    combined = hashlib.sha256()
    for item in digests:
        combined.update(item.encode("ascii"))
        combined.update(b"\n")
    return combined.hexdigest()


def panel_species(paths: Sequence[Path], identity: PanelIdentity | None) -> dict[str, str]:
    """Assembly file name -> species: NCBI's ANI match when its check is OK, else the FASTA header."""
    species = assembly_species(paths)
    if identity is not None:
        species.update({
            genome.path.name: genome.species
            for genome in identity.genomes
            if genome.status == "OK" and genome.species
        })
    return species


def seqkit_mode(resources: dict) -> str:
    """``per_pair`` (one run per pair per assembly) or ``per_assembly`` (one run per assembly)."""
    mode = str(resources.get("seqkit_mode", "per_pair"))
    if mode not in SEQKIT_MODES:
        raise PipelineError(
            f"resources.seqkit_mode must be one of {', '.join(SEQKIT_MODES)}, got {mode!r}.",
            "Set it to per_pair or per_assembly.",
        )
    return mode


def virus_panel(cfg: dict) -> bool:
    """True when isolates are expected to differ inside the species."""
    return str(cfg.get("diversity") or "conserved").strip().lower() == "virus"


def shared_word_floor(n_targets: int, fraction: float) -> int:
    """How many targets a virus primer word must occur in.

    Virus isolates often differ inside the species, so the word does not have
    to be in every target. ``fraction`` is ``uniqueness.min_target_fraction``.
    """
    count = max(0, int(n_targets))
    if count == 0:
        return 1
    share = min(1.0, max(0.0, float(fraction)))
    return max(1, min(count, int(count * share + 0.999999)))


def build_panel_reuse_key(
    targets: Sequence[Path],
    neighbors: Sequence[Path],
    cfg: dict,
    identity: PanelIdentity | None = None,
) -> dict:
    """Cache keys for upstream reuse when target/neighbor FASTAs are unchanged."""
    mappability = cfg.get("mappability", {})
    index_path = str(Path(mappability["index"]).expanduser().resolve()) if mappability.get("index") else ""
    resources = cfg.get("resources", {})
    uniqueness = cfg.get("uniqueness") or {}
    # GenMap must cover coordinate contigs (representative genome).
    coordinate_reference = str(cfg.get("coordinate_reference") or "")
    uniqueness_key = {
        "schema": 2,
        "version": 7,
        "targets_sha256": panel_content_fingerprint(targets),
        "neighbors_sha256": panel_content_fingerprint(neighbors),
        "coordinate_reference": coordinate_reference,
        "method": "mup",
        "k": uniqueness.get("k", 31),
        "min_target_fraction": uniqueness.get("min_target_fraction", 0.95),
        "min_region_length": uniqueness.get("min_region_length"),
        "max_gap": uniqueness.get("max_gap", 0),
    }
    genmap_key = {
        **uniqueness_key,
        "mappability_k": mappability.get("k"),
        "mappability_e": mappability.get("e"),
        "mappability_panel": mappability.get("panel") or [],
        "mappability_index": index_path,
    }
    target_index_genomes = int(mappability.get("target_index_genomes") or 0)
    if target_index_genomes > 1:
        genmap_key["target_index_genomes"] = target_index_genomes
    neighbor_cap = int(mappability.get("neighbor_index_genomes_per_species") or 0)
    if neighbor_cap > 0:
        genmap_key["neighbor_index_genomes_per_species"] = neighbor_cap
    # Omitted when GenMap runs, so a finished panel cache still matches.
    if not bool(mappability.get("enabled", True)):
        genmap_key["enabled"] = False
    # Primer3 + SeqKit (+ filter/rank that feeds them) also depend on these.
    design_key = {
        **genmap_key,
        "filters": cfg.get("filters") or {},
        "primer3": cfg.get("primer3") or {},
        "scoring": cfg.get("scoring") or {},
        "assay": cfg.get("assay", "qpcr"),
        "max_candidates": resources.get("max_candidates", 100),
        "target_mismatches": resources.get("target_mismatches", 3),
        "neighbor_mismatches": resources.get("neighbor_mismatches", 4),
        # Bacteria and fungi use the conservation track. A virus run uses the
        # newer primer-length scan, so the two must not reuse each other's primers.
        "shared_sites": "virus_primer_length" if virus_panel(cfg) else "conservation_track",
    }
    if seqkit_mode(resources) == "per_assembly":
        # Every pair on every target and neighbor, one locate run per assembly.
        design_key["seqkit_gate"] = "one_locate_per_assembly_all_pairs"
        design_key["pairs_per_region"] = "all_tested_one_reported"
    else:
        # SeqKit runs every target (exact sensitivity) with the ladder from -M.
        design_key["seqkit_gate"] = "all_targets_locate_pairs"
        design_key["pairs_per_region"] = "fallback_one_reported"
        design_key["stop_failed_pairs"] = bool(resources.get("stop_failed_pairs", True))
    if identity is not None:
        # Which genomes are scored as target/neighbor/excluded changes SeqKit results.
        design_key["identity_check"] = identity.cache_key()
    guppy_cfg = cfg.get("guppy") or {}
    explore = int(guppy_cfg.get("explore_regions") or 0)
    if guppy_cfg.get("enabled") or explore > 0:
        # Which regions reach SeqKit; omitted at defaults so existing caches stay valid.
        model = guppy_model_path(guppy_cfg)
        design_key["region_selection"] = {
            "guppy": bool(guppy_cfg.get("enabled")),
            "model_sha256": (
                _sha256_file(model) if guppy_cfg.get("enabled") and model.is_file() else ""
            ),
            "explore_regions": explore,
            "penalty_slots": int(guppy_cfg.get("penalty_slots") or 0),
            "novel_slots": int(guppy_cfg.get("novel_slots") or 0),
        }
    return {
        "uniqueness": uniqueness_key,
        "genmap": genmap_key,
        "design": design_key,
    }


def _canonical_json(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


@dataclass(frozen=True)
class PanelReusePlan:
    reuse_uniqueness: bool = False
    reuse_genmap: bool = False
    reuse_upstream: bool = False  # M.U.P.…SeqKit complete; resume at BLAST


def write_panel_fingerprint(
    output: Path,
    key: dict,
    *,
    reused_uniqueness: bool,
    reused_genmap: bool,
    reused_upstream: bool = False,
) -> None:
    payload = {
        "key": key,
        "reused_uniqueness": reused_uniqueness,
        "reused_genmap": reused_genmap,
        "reused_upstream": reused_upstream,
    }
    (output / _PANEL_FINGERPRINT_NAME).write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8",
    )


def load_panel_fingerprint(run_dir: Path) -> dict | None:
    path = run_dir / _PANEL_FINGERPRINT_NAME
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, TypeError, ValueError):
        return None
    return payload if isinstance(payload, dict) else None


def _count_genmap_bedgraphs(run_dir: Path) -> int:
    map_dir = run_dir / "mappability"
    if not map_dir.is_dir():
        return 0
    files = {
        path.resolve()
        for path in map_dir.rglob("*")
        if path.is_file() and path.suffix.lower() in {".bedgraph"}
    }
    return len(files)


def _expected_genmap_fasta_count(run_dir: Path) -> int | None:
    """Number of FASTAs staged for GenMap, or None if the panel is missing."""
    panel_dir = run_dir / "mappability_panel"
    if not panel_dir.is_dir():
        return None
    count = sum(
        1
        for path in panel_dir.iterdir()
        if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}
    )
    return count if count > 0 else None


def _genmap_cache_complete(run_dir: Path, *, expected: int | None = None) -> bool:
    """True only when bedGraph outputs cover what GenMap was asked to write.

    Refuses partial caches left by interrupted ``genmap map`` runs. With a
    reference-only selection, GenMap writes one bedGraph rather than one per
    staged FASTA; the completion marker records which count applies.
    """
    found = _count_genmap_bedgraphs(run_dir)
    if found == 0:
        return False
    need = expected
    if need is None:
        need = _read_genmap_complete_marker(run_dir).get("n_bedgraphs")
    if need is None:
        need = _expected_genmap_fasta_count(run_dir)
    if need is None:
        return False
    return found >= need


def _genmap_complete_marker(run_dir: Path) -> Path:
    return run_dir / "mappability" / ".genmap_complete"


def _read_genmap_complete_marker(run_dir: Path) -> dict:
    try:
        data = json.loads(_genmap_complete_marker(run_dir).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _mark_genmap_complete(
    run_dir: Path,
    *,
    n_bedgraphs: int,
    n_inputs: int,
    selection_reference: str | None = None,
) -> None:
    marker = _genmap_complete_marker(run_dir)
    marker.parent.mkdir(parents=True, exist_ok=True)
    marker.write_text(
        json.dumps({
            "n_bedgraphs": n_bedgraphs,
            "n_inputs": n_inputs,
            "selection_reference": selection_reference,
        }) + "\n",
        encoding="utf-8",
    )


def write_genmap_reference_selection(reference: Path, destination: Path) -> Path:
    """Write a BED covering every contig of ``reference`` for ``genmap map -S``."""
    with destination.open("w", encoding="utf-8") as handle:
        for record in read_fasta(reference):
            handle.write(f"{record.id}\t0\t{len(record.sequence)}\n")
    return destination


def _coalesce_spans(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or touching ``(offset, length)`` runs."""
    ordered = sorted((offset, length) for offset, length in spans if length > 0)
    if not ordered:
        return []
    merged: list[list[int]] = [[ordered[0][0], ordered[0][1]]]
    for offset, length in ordered[1:]:
        end = merged[-1][0] + merged[-1][1]
        if offset <= end:
            merged[-1][1] = max(end, offset + length) - merged[-1][0]
        else:
            merged.append([offset, length])
    return [(offset, length) for offset, length in merged]


def low_conservation_spans(
    track: ConservationTrack, contig: str, left: int, right: int, min_fraction: float,
) -> list[tuple[int, int]]:
    """``(offset, length)`` runs in 0-based ``[left, right)`` found in under ``min_fraction`` of targets."""
    fractions = track.base_fractions(contig, left, right)
    if fractions is None:
        return []
    spans: list[tuple[int, int]] = []
    run_start = None
    for offset, low in enumerate((fractions < min_fraction).tolist()):
        if low and run_start is None:
            run_start = offset
        elif not low and run_start is not None:
            spans.append((run_start, offset - run_start))
            run_start = None
    if run_start is not None:
        spans.append((run_start, len(fractions) - run_start))
    return spans


_COMPLEMENT = str.maketrans("ACGTRYKMBDHVN", "TGCAYRMKVHDBN")


def pair_conservation_pct(
    primer: PrimerSet, marker: Marker | None, track: ConservationTrack | None,
) -> float | None:
    """Lower bound (%) on targets carrying all of a pair's oligos exactly.

    Each oligo's share comes from its best covering k-mer; missing shares are
    summed, so the bound holds even if different targets lack different oligos.
    """
    if track is None or marker is None or marker.start_pos is None:
        return None
    template = primer.template_sequence.upper()
    offset = template.find(marker.sequence.upper())
    if offset < 0:
        return None
    template_left = int(marker.start_pos) - 1 - offset
    missing = 0.0
    for oligo in (primer.left, primer.right, primer.internal):
        if not oligo:
            continue
        oligo = oligo.upper()
        at = template.find(oligo)
        if at < 0:
            at = template.find(oligo.translate(_COMPLEMENT)[::-1])
        if at < 0:
            return None
        share = track.oligo_fraction(
            marker.contig, template_left + at, template_left + at + len(oligo),
        )
        if share is None:
            return None
        missing += 1.0 - share
    return round(100.0 * max(0.0, 1.0 - missing), 1)


def annotate_pair_conservation(
    primers: Sequence[PrimerSet], markers: Sequence[Marker], track: ConservationTrack | None,
) -> list[PrimerSet]:
    by_id = {marker.marker_id: marker for marker in markers}
    return [
        replace(primer, mup_conservation_pct=pair_conservation_pct(
            primer, by_id.get(primer.template_id.split("|", 1)[-1]), track,
        ))
        for primer in primers
    ]


def primer3_templates(
    markers,
    reference: Path,
    flank: int,
    *,
    conservation: ConservationTrack | None = None,
    min_conservation: float = 0.0,
) -> list[FastaRecord]:
    """Primer3 templates: each marker plus ``flank`` bp either side on ``reference``.

    The header carries ``core=<offset>,<length>`` (0-based) so Primer3 can keep the
    probe inside the unique region, and ``lowcons=<offset>:<length>,…`` for bases
    no oligo may cover: bases found in fewer than ``min_conservation`` of targets,
    and bases covered by a k-mer that occurs in a neighbor.
    A marker whose sequence is not found at its coordinates on the reference
    falls back to the bare region.
    """
    contigs = {record.id: record.sequence for record in read_fasta(reference)} if flank > 0 else {}
    records = []
    for marker in markers:
        start, end = int(marker.start_pos), int(marker.end_pos)
        contig = contigs.get(marker.contig, "")
        if not contig or contig[start - 1:end] != marker.sequence:
            left, right, header = start - 1, end, marker.marker_id
            sequence = marker.sequence
        else:
            left = max(0, start - 1 - flank)
            right = min(len(contig), end + flank)
            header = f"{marker.marker_id} core={start - 1 - left},{end - start + 1}"
            sequence = contig[left:right]
        if conservation is not None:
            spans: list[tuple[int, int]] = []
            if min_conservation > 0:
                spans.extend(low_conservation_spans(
                    conservation, marker.contig, left, right, min_conservation,
                ))
            spans.extend(conservation.neighbor_spans(marker.contig, left, right))
            spans = _coalesce_spans(spans)
            if spans:
                header += " lowcons=" + ",".join(f"{offset}:{length}" for offset, length in spans)
        records.append(FastaRecord(marker.marker_id, header, sequence))
    return records


# Primer3's own defaults. oligotm/ntthal must use these or a window Primer3
# would reject for hairpin looks acceptable, and the other way around.
_PRIMER3_SALT = ("-mv", "50", "-dv", "1.5", "-n", "0.6", "-d", "50")
_PRIMER3_MAX_HAIRPIN = 47.0


def _tool(name: str) -> str | None:
    found = shutil.which(name)
    if found:
        return found
    primer3 = shutil.which("primer3_core")
    if primer3:
        sibling = Path(primer3).with_name(name)
        if sibling.is_file():
            return str(sibling)
    return None


def _primer3_thermo(oligo: str) -> tuple[float, float] | None:
    """Melting temperature and hairpin temperature, on Primer3's salt."""
    oligotm, ntthal = _tool("oligotm"), _tool("ntthal")
    if not oligotm or not ntthal:
        return None
    melting = subprocess.check_output(
        [oligotm, "-tp", "1", "-sc", "1", *_PRIMER3_SALT, oligo], text=True,
    )
    hairpin = subprocess.check_output(
        [ntthal, "-a", "HAIRPIN", *_PRIMER3_SALT, "-r", "-s1", oligo], text=True,
    )
    return float(melting.strip()), float(hairpin.strip().splitlines()[-1])


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _gc_percent(sequence: str) -> float:
    if not sequence:
        return 0.0
    return 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)


def _primer_windows(
    sequence: str,
    start: int,
    end: int,
    *,
    side: str,
    min_size: int,
    max_size: int,
    opt_size: int,
    min_tm: float,
    opt_tm: float,
    max_tm: float,
    min_gc: float,
    max_gc: float,
    thermo: Callable[[str], tuple[float, float] | None],
) -> list[tuple[tuple[float, int, int], int, int]] | None:
    """Windows on ``[start, end)`` that Primer3 can use, best melting temperature first.

    ``None`` means the melting-temperature tools are not available.
    """
    windows: list[tuple[tuple[float, int, int], int, int]] = []
    longest = min(max_size, end - start)
    for length in range(min_size, longest + 1):
        for offset in range(start, end - length + 1):
            chunk = sequence[offset:offset + length]
            if any(base not in "ACGT" for base in chunk):
                continue
            if not min_gc <= _gc_percent(chunk) <= max_gc:
                continue
            oligo = chunk if side == "left" else _reverse_complement(chunk)
            scored = thermo(oligo)
            if scored is None:
                return None
            melting, hairpin = scored
            if melting < min_tm or melting > max_tm or hairpin > _PRIMER3_MAX_HAIRPIN:
                continue
            rank = (abs(melting - opt_tm), abs(length - opt_size), offset)
            windows.append((rank, offset, offset + length))
    windows.sort()
    return windows


def shared_primer_templates(
    conservation: ConservationTrack | None,
    reference: Path,
    *,
    product_min: int,
    product_max: int,
    primer_min_size: int,
    primer_opt_size: int,
    primer_max_size: int,
    primer_min_tm: float,
    primer_opt_tm: float,
    primer_max_tm: float,
    primer_min_gc: float,
    primer_max_gc: float,
    probe_min_size: int,
    thermo: Callable[[str], tuple[float, float] | None] | None = None,
    min_count: int | None = None,
    limit: int | None = None,
    cold_pairs: bool = False,
    on_progress: Callable[[int, int], None] | None = None,
) -> list[FastaRecord]:
    """One template per pair of oligos present in enough targets and in no neighbor.

    ``conservation`` is the primer-length track, so a site shorter than M.U.P.'s
    k-mer is still found. ``min_count`` defaults to every target. The sequence
    between the two sites may differ among targets. Primer3 is told to start on
    those oligos, and the probe is allowed only in the sequence between them.
    ``limit`` keeps the pairs whose weaker end is in the most targets, skipping
    a pair that overlaps one already kept.
    """
    if conservation is None or primer_min_size < 1 or probe_min_size < 1:
        return []
    score = thermo or _primer3_thermo
    contigs = {
        record.id.split()[0]: record.sequence.upper() for record in read_fasta(reference)
    }
    candidates: list[tuple[int, int, int, str, str, tuple[int, int, int], tuple[int, int, int]]] = []
    for contig, sequence in contigs.items():
        runs = conservation.scored_runs(contig, primer_min_size, min_count)
        for left_index, left_run in enumerate(runs):
            for right_run in runs[left_index + 1:]:
                if right_run[0] - left_run[1] < probe_min_size:
                    continue
                if right_run[1] - left_run[0] < product_min:
                    continue
                if right_run[0] + primer_min_size - (left_run[1] - primer_min_size) > product_max:
                    continue
                candidates.append((
                    min(left_run[2], right_run[2]), left_run[0], right_run[1],
                    contig, sequence, left_run, right_run,
                ))
    candidates.sort(key=lambda item: (-item[0], item[1]))
    selected: list[tuple[int, int, str, str, tuple[int, int, int], tuple[int, int, int]]] = []
    for support, start, end, contig, sequence, left_run, right_run in candidates:
        if limit is not None and any(
            not (end <= kept_start or start >= kept_end) for _support, kept_start, kept_end, *_rest in selected
        ):
            continue
        selected.append((support, start, end, contig, sequence, left_run, right_run))
        if limit is not None and len(selected) >= limit:
            break
    # The cold-pair walk melts every fully shared word, one oligo at a time.
    # Count those calls first so the progress fraction is the real remainder.
    planned = 0
    if on_progress is not None:
        if limit is not None:
            for _support, _start, _end, contig, sequence, left_run, right_run in selected:
                planned += _accepted_word_budget(
                    conservation, contig, sequence, left_run[0], left_run[1],
                    min_gc=primer_min_gc, max_gc=primer_max_gc,
                )
                planned += _accepted_word_budget(
                    conservation, contig, sequence, right_run[0], right_run[1],
                    min_gc=primer_min_gc, max_gc=primer_max_gc,
                )
        if cold_pairs:
            planned += _cold_oligo_count(
                conservation, contigs,
                min_gc=primer_min_gc, max_gc=primer_max_gc,
            )
        if planned:
            on_progress(0, planned)
    done = 0

    def ticking(oligo: str) -> tuple[float, float] | None:
        nonlocal done
        result = score(oligo)
        if planned:
            done += 1
            on_progress(min(done, planned), planned)
        return result

    melt = ticking if on_progress is not None and planned else score
    records: list[FastaRecord] = []
    for _support, _start, _end, contig, sequence, left_run, right_run in selected:
        if limit is not None:
            left_bounds = _accepted_word(
                conservation, contig, sequence, left_run[0], left_run[1], side="left",
                min_tm=primer_min_tm, max_tm=primer_max_tm,
                min_gc=primer_min_gc, max_gc=primer_max_gc, thermo=melt,
            )
            right_bounds = _accepted_word(
                conservation, contig, sequence, right_run[0], right_run[1], side="right",
                min_tm=primer_min_tm, max_tm=primer_max_tm,
                min_gc=primer_min_gc, max_gc=primer_max_gc, thermo=melt,
            )
            if left_bounds is None or right_bounds is None:
                if left_bounds is None and right_bounds is None and score("A" * conservation.k) is None:
                    return []
                continue
            if right_bounds[0] - left_bounds[1] < probe_min_size:
                continue
            product = right_bounds[1] - left_bounds[0]
            if product < product_min or product > product_max:
                continue
            record = _shared_template_record(
                contig, sequence, (left_bounds[0], left_bounds[1], right_bounds[0], right_bounds[1]),
            )
            if record is not None:
                records.append(record)
            continue
        left_windows = _primer_windows(
            sequence, left_run[0], left_run[1], side="left",
            min_size=primer_min_size, max_size=primer_max_size, opt_size=primer_opt_size,
            min_tm=primer_min_tm, opt_tm=primer_opt_tm, max_tm=primer_max_tm,
            min_gc=primer_min_gc, max_gc=primer_max_gc, thermo=melt,
        )
        if left_windows is None:
            return []
        right_windows = _primer_windows(
            sequence, right_run[0], right_run[1], side="right",
            min_size=primer_min_size, max_size=primer_max_size, opt_size=primer_opt_size,
            min_tm=primer_min_tm, opt_tm=primer_opt_tm, max_tm=primer_max_tm,
            min_gc=primer_min_gc, max_gc=primer_max_gc, thermo=melt,
        )
        if right_windows is None:
            return []
        chosen = _best_shared_pair(
            left_windows, right_windows, product_min, product_max, probe_min_size,
        )
        if chosen is None:
            continue
        record = _shared_template_record(contig, sequence, chosen)
        if record is not None:
            records.append(record)
    if cold_pairs:
        records.extend(_exact_cold_pairs(
            conservation, contigs, melt,
            product_min=product_min, product_max=product_max,
            primer_min_tm=primer_min_tm, primer_opt_tm=primer_opt_tm, primer_max_tm=primer_max_tm,
            primer_min_gc=primer_min_gc, primer_max_gc=primer_max_gc,
            probe_min_size=probe_min_size,
        ))
    if on_progress is not None and planned and done < planned:
        on_progress(planned, planned)
    return records


def _cold_oligo_count(
    conservation: ConservationTrack,
    contigs: dict[str, str],
    *,
    min_gc: float,
    max_gc: float,
) -> int:
    """How many oligotm calls the fully shared cold-pair walk will make.

    Each accepted word is melted as a forward oligo and as its reverse
    complement, so the count is two per k-mer.
    """
    need = int(conservation.n_targets)
    k = int(conservation.k)
    if need < 1 or k < 1:
        return 0
    count = 0
    for contig, sequence in contigs.items():
        hits = conservation.kmer_hits.get(contig)
        if hits is None:
            continue
        for start, end, support in conservation.scored_runs(contig, k, need):
            if support < need:
                continue
            last = min(end - k, len(hits) - k)
            for index in range(start, last + 1):
                if int(hits[index]) < need:
                    continue
                chunk = sequence[index:index + k]
                if len(chunk) < k or any(base not in "ACGT" for base in chunk):
                    continue
                if not min_gc <= _gc_percent(chunk) <= max_gc:
                    continue
                count += 2
    return count


def _exact_cold_pairs(
    conservation: ConservationTrack,
    contigs: dict[str, str],
    thermo: Callable[[str], tuple[float, float] | None],
    *,
    product_min: int,
    product_max: int,
    primer_min_tm: float,
    primer_opt_tm: float,
    primer_max_tm: float,
    primer_min_gc: float,
    primer_max_gc: float,
    probe_min_size: int,
) -> list[FastaRecord]:
    """Pairs whose reverse oligo is exact in every target and only just melts.

    The run picker keeps the first warm word in a conserved stretch, so a 47°C
    reverse primer downstream of a 60°C forward primer never becomes a template.
    Shared Primer3 records already allow 34°C. The floor here is 47°C, which is
    the published PAV reverse primer.
    """
    need = int(conservation.n_targets)
    k = int(conservation.k)
    if need < 1 or k < 1:
        return []
    floor = min(float(primer_min_tm), 47.0)
    found: list[FastaRecord] = []
    seen: set[tuple[str, int, int]] = set()
    for contig, sequence in contigs.items():
        hits = conservation.kmer_hits.get(contig)
        if hits is None:
            continue
        lefts: list[tuple[float, int]] = []
        colds: list[tuple[float, int]] = []
        for start, end, support in conservation.scored_runs(contig, k, need):
            if support < need:
                continue
            last = min(end - k, len(hits) - k)
            for index in range(start, last + 1):
                if int(hits[index]) < need:
                    continue
                chunk = sequence[index:index + k]
                if len(chunk) < k or any(base not in "ACGT" for base in chunk):
                    continue
                guanine = _gc_percent(chunk)
                if not primer_min_gc <= guanine <= primer_max_gc:
                    continue
                for side in ("left", "right"):
                    oligo = chunk if side == "left" else _reverse_complement(chunk)
                    scored = thermo(oligo)
                    if scored is None:
                        return found
                    melting, hairpin = scored
                    if melting < floor or melting > primer_max_tm or hairpin > _PRIMER3_MAX_HAIRPIN:
                        continue
                    if side == "left" and abs(melting - primer_opt_tm) <= 1.0:
                        lefts.append((abs(melting - primer_opt_tm), index))
                    elif side == "right" and melting <= floor + 3.0:
                        colds.append((melting, index))
        # Overlapping k-mers are the same primer shifted by a base. One oligo
        # per site: the forward closest to the optimum, the coldest reverse.
        left_sites = _one_oligo_per_site(lefts, k)
        right_sites = _one_oligo_per_site(colds, k)
        for _melting, right in right_sites:
            best: tuple[float, int] | None = None
            for distance, left in left_sites:
                if right - (left + k) < probe_min_size:
                    continue
                product = (right + k) - left
                if product < product_min or product > min(product_max, 400):
                    continue
                if best is None or distance < best[0]:
                    best = (distance, left)
            if best is None:
                continue
            left = best[1]
            key = (contig, left, right)
            if key in seen:
                continue
            seen.add(key)
            record = _shared_template_record(
                contig, sequence, (left, left + k, right, right + k),
            )
            if record is not None:
                found.append(record)
    return found


def _one_oligo_per_site(scored: list[tuple[float, int]], k: int) -> list[tuple[float, int]]:
    """The lowest-scoring oligo in each run of overlapping k-mers."""
    chosen: list[tuple[float, int]] = []
    current: tuple[float, int] | None = None
    end = -1
    for score, index in sorted(scored, key=lambda item: item[1]):
        if current is None or index >= end:
            if current is not None:
                chosen.append(current)
            current = (score, index)
            end = index + k
            continue
        if score < current[0]:
            current = (score, index)
    if current is not None:
        chosen.append(current)
    return chosen


def _accepted_word_budget(
    conservation: ConservationTrack,
    contig: str,
    sequence: str,
    start: int,
    end: int,
    *,
    min_gc: float,
    max_gc: float,
) -> int:
    """Upper bound on melting calls for one side of a limited shared pair."""
    hits = conservation.kmer_hits.get(contig)
    k = int(conservation.k)
    if hits is None or k < 1 or end - start < k:
        return 0
    last = min(end - k, len(hits) - k)
    order = sorted(range(start, last + 1), key=lambda index: -int(hits[index]))[:40]
    count = 0
    for index in order:
        chunk = sequence[index:index + k]
        if any(base not in "ACGT" for base in chunk):
            continue
        if not min_gc <= _gc_percent(chunk) <= max_gc:
            continue
        count += 1
    return count


def _accepted_word(
    conservation: ConservationTrack,
    contig: str,
    sequence: str,
    start: int,
    end: int,
    *,
    side: str,
    min_tm: float,
    max_tm: float,
    min_gc: float,
    max_gc: float,
    thermo: Callable[[str], tuple[float, float] | None],
) -> tuple[int, int] | None:
    """The k-mer in ``[start, end)`` present in the most targets that also melts in range.

    ``None`` means no such word. A thermo result of ``None`` means the tools are missing.
    """
    hits = conservation.kmer_hits.get(contig)
    k = int(conservation.k)
    if hits is None or k < 1 or end - start < k:
        return None
    last = min(end - k, len(hits) - k)
    order = sorted(range(start, last + 1), key=lambda index: -int(hits[index]))[:40]
    for index in order:
        chunk = sequence[index:index + k]
        if any(base not in "ACGT" for base in chunk):
            continue
        if not min_gc <= _gc_percent(chunk) <= max_gc:
            continue
        oligo = chunk if side == "left" else _reverse_complement(chunk)
        scored = thermo(oligo)
        if scored is None:
            return None
        melting, hairpin = scored
        if melting < min_tm or melting > max_tm or hairpin > _PRIMER3_MAX_HAIRPIN:
            continue
        return index, index + k
    return None


def _best_shared_pair(
    left_windows: list[tuple[tuple[float, int, int], int, int]],
    right_windows: list[tuple[tuple[float, int, int], int, int]],
    product_min: int,
    product_max: int,
    probe_min_size: int,
) -> tuple[int, int, int, int] | None:
    best: tuple[tuple[float, int, int], int, int, int, int] | None = None
    for left_rank, left_start, left_end in left_windows:
        for right_rank, right_start, right_end in right_windows:
            if right_start - left_end < probe_min_size:
                continue
            product = right_end - left_start
            if product < product_min or product > product_max:
                continue
            rank = (
                left_rank[0] + right_rank[0],
                left_rank[1] + right_rank[1],
                left_start,
            )
            if best is None or rank < best[0]:
                best = (rank, left_start, left_end, right_start, right_end)
    if best is None:
        return None
    return best[1], best[2], best[3], best[4]


def _shared_template_record(
    contig: str,
    sequence: str,
    bounds: tuple[int, int, int, int],
) -> FastaRecord | None:
    left_start, left_end, right_start, right_end = bounds
    template = sequence[left_start:right_end]
    left_len = left_end - left_start
    right_len = right_end - right_start
    gap = right_start - left_end
    # The probe has to sit in the gap, and that gap is not in every target.
    # Masking it for low conservation or for a neighbor word that only overlaps
    # it leaves Primer3 with no probe, so the pair is never designed. SeqKit still
    # rejects the pair if either primer occurs in a neighbor.
    name = f"shared|{contig}:{left_start + 1}..{right_end}"
    # RIGHT_START is the rightmost base; RIGHT_END is the leftmost base of that primer.
    force = f"0,{left_len - 1},{len(template) - 1},{len(template) - right_len}"
    header = f"{name} core={left_len},{gap} force={force}"
    return FastaRecord(name, header, template)


_TARGET_GENMAP_DIR = "mappability_targets"


def pick_target_genmap_panel(targets: Sequence[Path], reference: Path, n: int) -> list[Path]:
    """The annotation reference plus the ``n - 1`` largest other target FASTAs."""
    others = sorted(
        (path for path in targets if path.name != reference.name),
        key=lambda path: (-path.stat().st_size, path.name),
    )
    return [reference, *others[: max(0, n - 1)]]


def neighbor_species(neighbors: Sequence[Path], identity: PanelIdentity | None) -> dict[Path, str]:
    """Species per neighbor for the GenMap cap: NCBI/local ANI match, else the FASTA header.

    Unnamed ("Genus sp.") or unknown genomes get their own group so the cap never drops them.
    """
    known = {}
    if identity is not None:
        for genome in identity.genomes:
            known[genome.path.name] = genome.local_species or genome.species
    species = {}
    for path in neighbors:
        name = known.get(path.name)
        if not name:
            with open(path, encoding="utf-8", errors="replace") as handle:
                header = handle.readline().lstrip(">").split()[1:]
            name = " ".join([word for word in header if not word.endswith(":")][:2])
        words = (name or "").split()
        species[path] = (
            " ".join(words[:2]) if len(words) >= 2 and words[1] != "sp." else f"unnamed:{path.name}"
        )
    return species


def pick_neighbor_genmap_panel(
    neighbors: Sequence[Path], species: dict[Path, str], per_species: int,
) -> list[Path]:
    """The ``per_species`` largest neighbor FASTAs of each species, in input order."""
    groups: dict[str, list[Path]] = {}
    for path in neighbors:
        groups.setdefault(species[path], []).append(path)
    keep = {
        path
        for paths in groups.values()
        for path in sorted(paths, key=lambda p: (-p.stat().st_size, p.name))[:per_species]
    }
    return [path for path in neighbors if path in keep]


# Share of the GenMap stage per phase, from timed runs: building the main index
# takes 70-80% of the stage; the target-only index and map are small.
GENMAP_PHASE_WEIGHTS = {
    "stage": 0.03,
    "index": 0.72,
    "map": 0.14,
    "load": 0.01,
    "target_index": 0.04,
    "target_map": 0.05,
}
GENMAP_FORWARD_SHARE = 0.55  # forward pass share of an index build
GENMAP_INDEX_SECONDS_PER_GB = 390.0  # whole GenMap stage measured at ~480 s/GB indexed on 38 runs
GENMAP_LINEAR_INDEX_BYTES = 70e6  # indexed FASTA size up to which the per-GB rate above holds
GENMAP_INT32_BYTES = 2 * 1024 ** 3  # larger inputs switch GenMap to its slower 64-bit index
_GENMAP_PROGRESS = re.compile(r"Progress:\s*([\d.]+)\s*%")
_GENMAP_FILE = re.compile(r"File\s+(\d+)\s*/\s*(\d+)")


def genmap_index_seconds_for_size(size: int) -> float:
    """Typical ``genmap index`` wall time for this many FASTA bytes."""
    slowdown = 2.0 if size >= GENMAP_INT32_BYTES else 1.0
    return max(0.5, size / 1e9 * GENMAP_INDEX_SECONDS_PER_GB * slowdown)


def genmap_index_seconds(fastas: Iterable[Path]) -> float:
    """Typical ``genmap index`` wall time for these FASTAs on the machines measured so far."""
    return genmap_index_seconds_for_size(sum(path.stat().st_size for path in fastas))


def genmap_stage_seconds(index_bytes: int, *, target_index_bytes: int = 0) -> float:
    """Whole GenMap stage from the indexed FASTA bytes.

    The index build is most of the stage and prints nothing, so the map, the
    bedGraph load, and an optional target-only index are sized from the same
    seconds-per-byte measurement. Region count barely moves this: GenMap maps
    the reference genome, then scoring each region is a short pass at the end.
    """
    index_seconds = genmap_index_seconds_for_size(index_bytes)
    # Bacterial indexes up to ~70 MB followed the linear rate. Two ~190 MB fungal indexes ran
    # 2.4x and 3.0x over it, so past that size the cost per byte grows with the index.
    index_seconds *= max(1.0, index_bytes / GENMAP_LINEAR_INDEX_BYTES)
    main = ("stage", "index", "map", "load")
    main_share = sum(GENMAP_PHASE_WEIGHTS[name] for name in main)
    stage = index_seconds * main_share / GENMAP_PHASE_WEIGHTS["index"]
    if target_index_bytes > 0:
        target_seconds = genmap_index_seconds_for_size(target_index_bytes)
        target_share = GENMAP_PHASE_WEIGHTS["target_index"] + GENMAP_PHASE_WEIGHTS["target_map"]
        stage += target_seconds * target_share / GENMAP_PHASE_WEIGHTS["target_index"]
    return max(0.5, stage)


class GenMapProgress:
    """One forward-only step bar across GenMap's index builds, maps and bedGraph loading."""

    def __init__(self, bar, *, target_index: bool):
        phases = [name for name in GENMAP_PHASE_WEIGHTS
                  if target_index or not name.startswith("target_")]
        total = sum(GENMAP_PHASE_WEIGHTS[name] for name in phases)
        self.bar = bar
        self.frac = 0.0
        self.spans: dict[str, tuple[float, float]] = {}
        position = 0.0
        for name in phases:
            width = GENMAP_PHASE_WEIGHTS[name] / total
            self.spans[name] = (position, position + width)
            position += width

    def to(self, frac: float, status: str | None = None) -> None:
        frac = min(1.0, frac)
        if frac > self.frac:
            self.frac = frac
            self.bar.set_subprogress(int(frac * 10000), 10000, status=status)
        elif status is not None:
            self.bar.update(status=status)

    def within(self, phase: str, done: float, total: float = 1.0, status: str | None = None) -> None:
        start, end = self.spans[phase]
        self.to(start + (end - start) * max(0.0, min(1.0, done / max(total, 1e-9))), status)

    def finish(self, phase: str, status: str | None = None) -> None:
        self.to(self.spans[phase][1], status)

    def genmap_log(
        self, index_phase: str, map_phase: str, index_seconds: float, *, per_file: bool,
    ) -> Callable[[str], None]:
        """Log callback for one ``genmap index`` then ``genmap map`` run.

        The index prints no progress, so each pass runs as a timed span; the map's
        ``Progress:`` lines drive the bar directly. ``per_file`` is False when GenMap
        maps a single selected genome, whose "File i / n" is its panel position.
        """
        label = "GenMap target" if index_phase.startswith("target_") else "GenMap"
        start, end = self.spans[index_phase]
        forward_end = start + (end - start) * GENMAP_FORWARD_SHARE
        step = {"name": None}

        def log(line: str) -> None:
            progress = _GENMAP_PROGRESS.search(line)
            if progress:
                if step["name"] != "map":
                    step["name"] = "map"
                    self.finish(index_phase, status=f"{label} map")
                pct = float(progress.group(1)) / 100.0
                file_match = _GENMAP_FILE.search(line) if per_file else None
                if file_match:
                    file_n = max(1, int(file_match.group(2)))
                    pct = (int(file_match.group(1)) - 1 + pct) / file_n
                self.within(map_phase, pct)
                return
            if step["name"] is None:
                step["name"] = "forward"
                self.bar.begin_timed_span(
                    max(self.frac, start), forward_end, index_seconds * GENMAP_FORWARD_SHARE,
                    status=f"{label} index (forward)",
                )
            elif step["name"] == "forward" and "Create fwd Index" in line and "done" in line:
                step["name"] = "backward"
                self.to(forward_end)
                self.bar.begin_timed_span(
                    forward_end, end, index_seconds * (1 - GENMAP_FORWARD_SHARE),
                    status=f"{label} index (backward)",
                )
            self.bar.print(f"genmap: {line}")

        return log


def target_genmap_intervals(
    output: Path,
    panel: Sequence[Path],
    reference: Path,
    index: Path,
    *,
    k: int,
    e: int,
    threads: int,
    reuse: bool,
    log=None,
) -> tuple[list, bool]:
    """Within-species GenMap track: index ``panel`` (targets only), map the reference.

    Returns the reference's raw GenMap intervals (1/occurrences across the
    panel) and whether a cached run was reused.
    """
    root = output / _TARGET_GENMAP_DIR
    panel_dir, map_dir, marker = root / "panel", root / "map", root / ".genmap_complete"
    expected = {"genomes": [path.name for path in panel], "reference": reference.name,
                "k": k, "e": e}

    def bedgraphs() -> list[Path]:
        return sorted([*map_dir.rglob("*.bedgraph"), *map_dir.rglob("*.bedGraph")])

    reused = False
    if reuse and marker.is_file():
        try:
            reused = json.loads(marker.read_text(encoding="utf-8")) == expected
        except (OSError, ValueError):
            reused = False
        reused = reused and bool(bedgraphs())
    if not reused:
        if root.exists():
            shutil.rmtree(root)
        validate_unique_headers(list(panel))
        stage_panel(list(panel), panel_dir)
        if index.exists():
            if index.is_dir():
                shutil.rmtree(index)
            else:
                index.unlink()
        index.parent.mkdir(parents=True, exist_ok=True)
        genmap_index(panel_dir, index, log=log)
        map_dir.mkdir(parents=True, exist_ok=True)
        selection = write_genmap_reference_selection(
            panel_dir / reference.name, root / "genmap_selection.bed",
        )
        genmap_mappability(index, map_dir, k, e, threads, log=log, selection=selection)
        if not bedgraphs():
            raise PipelineError(
                "GenMap did not write a mappability file for the target panel.",
                "Check that genmap is installed and that the GenMap index folder is writable, then start the run again.",
            )
        marker.write_text(json.dumps(expected) + "\n", encoding="utf-8")
    scoring = select_genmap_bedgraphs_for_scoring(bedgraphs(), reference=reference)
    return load_genmap_bedgraphs(scoring), reused


def _unique_regions_usable(path: Path) -> bool:
    """True when unique_regions.fasta exists and contains at least one FASTA record.

    Empty files from failed discovery runs must not satisfy panel-cache reuse.
    """
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    return True
    except OSError:
        return False
    return False


def panel_cache_available(run_dir: Path, key: dict) -> PanelReusePlan:
    """Return which upstream stages can be reused when prior artifacts match ``key``."""
    uniqueness_key = key.get("uniqueness") if isinstance(key, dict) else None
    genmap_key = key.get("genmap") if isinstance(key, dict) else None
    design_key = key.get("design") if isinstance(key, dict) else None
    if not isinstance(uniqueness_key, dict) or not isinstance(genmap_key, dict):
        return PanelReusePlan()

    saved = load_panel_fingerprint(run_dir)
    saved_key = saved.get("key") if saved else None
    if not isinstance(saved_key, dict) or "uniqueness" not in saved_key:
        return PanelReusePlan()
    uniqueness_match = (
        _canonical_json(saved_key.get("uniqueness")) == _canonical_json(uniqueness_key)
    )
    genmap_match = _canonical_json(saved_key.get("genmap")) == _canonical_json(genmap_key)
    saved_design = saved_key.get("design")
    design_match = (
        isinstance(design_key, dict)
        and isinstance(saved_design, dict)
        and _canonical_json(saved_design) == _canonical_json(design_key)
    )

    reuse_uniqueness = (
        uniqueness_match
        and _unique_regions_usable(run_dir / "unique_regions.fasta")
        and (run_dir / CONSERVATION_FILE).is_file()
    )
    reuse_genmap = bool(
        genmap_match
        and reuse_uniqueness
        and _genmap_cache_complete(run_dir)
        and _genmap_complete_marker(run_dir).is_file()
    )
    reuse_upstream = bool(
        reuse_uniqueness
        and reuse_genmap
        and design_match
        and (run_dir / _UPSTREAM_CHECKPOINT_NAME).is_file()
    )
    return PanelReusePlan(
        reuse_uniqueness=reuse_uniqueness,
        reuse_genmap=reuse_genmap,
        reuse_upstream=reuse_upstream,
    )


def _copy_path(source: Path, destination: Path) -> None:
    copy_linked(source, destination)


def snapshot_panel_cache(run_dir: Path, key: dict) -> dict | None:
    """Copy reusable upstream artifacts from a prior run into a temp directory."""
    plan = panel_cache_available(run_dir, key)
    if not plan.reuse_uniqueness:
        return None
    temp_root = Path(tempfile.mkdtemp(prefix="gup_panel_cache_"))
    names = list(_PANEL_CACHE_NAMES)
    if plan.reuse_upstream:
        names.extend(_UPSTREAM_CACHE_NAMES)
    for name in names:
        source = run_dir / name
        if not source.exists():
            continue
        if name.startswith("mappability") and not plan.reuse_genmap:
            continue
        _copy_path(source, temp_root / name)
    return {
        "path": temp_root,
        "reuse_uniqueness": plan.reuse_uniqueness,
        "reuse_genmap": plan.reuse_genmap,
        "reuse_upstream": plan.reuse_upstream,
    }


def restore_panel_cache(snapshot: dict, output: Path) -> PanelReusePlan:
    """Restore a panel-cache snapshot into the new run directory."""
    source_root = Path(snapshot["path"])
    for child in source_root.iterdir():
        _copy_path(child, output / child.name)
    return PanelReusePlan(
        reuse_uniqueness=bool(snapshot.get("reuse_uniqueness")),
        reuse_genmap=bool(snapshot.get("reuse_genmap")),
        reuse_upstream=bool(snapshot.get("reuse_upstream")),
    )


def cleanup_panel_cache_snapshot(snapshot: dict | None) -> None:
    if not snapshot:
        return
    path = Path(snapshot["path"])
    if path.is_dir():
        shutil.rmtree(path, ignore_errors=True)


def _marker_from_dict(data: dict) -> Marker:
    payload = {field.name: data.get(field.name) for field in fields(Marker)}
    raw_primers = payload.get("primers") or []
    payload["primers"] = [
        Primer(**item) if isinstance(item, dict) else item for item in raw_primers
    ]
    payload["score_components"] = dict(payload.get("score_components") or {})
    payload["notes"] = list(payload.get("notes") or [])
    return Marker(**payload)


def _primer_from_dict(data: dict) -> PrimerSet:
    return PrimerSet(**{field.name: data[field.name] for field in fields(PrimerSet) if field.name in data})


def _test_from_dict(data: dict) -> AmpliconResult:
    lengths = data.get("lengths") or ()
    if isinstance(lengths, list):
        lengths = tuple(lengths)
    return AmpliconResult(
        candidate_id=data["candidate_id"],
        panel=data["panel"],
        assembly=data["assembly"],
        mismatches=int(data["mismatches"]),
        hit=bool(data["hit"]),
        lengths=tuple(int(value) for value in lengths),
        correct_size_hit=bool(data["correct_size_hit"]),
        output_file=str(data.get("output_file") or ""),
        error=data.get("error"),
        primers_found=bool(data["primers_found"]) if "primers_found" in data else True,
    )


def write_upstream_checkpoint(
    output: Path,
    *,
    markers: Sequence[Marker],
    filtered_markers: Sequence[Marker],
    primers: Sequence[PrimerSet],
    tests: Sequence[AmpliconResult],
    kmer_rows: Sequence[dict],
    selection: dict | None = None,
) -> None:
    """Persist post-SeqKit state so a later run can resume at BLAST."""
    payload = {
        "version": 1,
        "markers": [marker.to_dict() for marker in markers],
        "filtered_marker_ids": [marker.marker_id for marker in filtered_markers],
        "primers": [asdict(primer) for primer in primers],
        "tests": [asdict(test) for test in tests],
        "kmer_rows": list(kmer_rows),
        "selection": dict(selection or {}),
    }
    (output / _UPSTREAM_CHECKPOINT_NAME).write_text(
        json.dumps(payload) + "\n", encoding="utf-8",
    )


def load_upstream_checkpoint(run_dir: Path) -> dict | None:
    """Load markers/primers/tests for a BLAST-only resume, if available."""
    checkpoint_path = run_dir / _UPSTREAM_CHECKPOINT_NAME
    if not checkpoint_path.is_file():
        return None
    try:
        payload = json.loads(checkpoint_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, TypeError, ValueError):
        return None
    if not (isinstance(payload, dict) and payload.get("primers") and payload.get("tests")):
        return None
    markers = [_marker_from_dict(item) for item in payload.get("markers") or []]
    by_id = {marker.marker_id: marker for marker in markers}
    filtered_ids = payload.get("filtered_marker_ids") or []
    filtered_markers = [
        by_id[marker_id] for marker_id in filtered_ids if marker_id in by_id
    ]
    if not filtered_markers:
        filtered_markers = list(markers)
    return {
        "markers": markers,
        "filtered_markers": filtered_markers,
        "primers": [_primer_from_dict(item) for item in payload["primers"]],
        "tests": [_test_from_dict(item) for item in payload["tests"]],
        "kmer_rows": list(payload.get("kmer_rows") or []),
        "selection": dict(payload.get("selection") or {}),
    }


def open_results_in_browser(results_html: Path) -> bool:
    """Open results.html in the default browser. Returns True if a browser was invoked.

    Appends a cache-busting query string so reopen/reload does not show a stale
    cached copy of the same file:// path.
    """
    if not results_html.is_file():
        return False
    uri = f"{results_html.resolve().as_uri()}?t={time.time_ns()}"
    return bool(webbrowser.open(uri))


def results_html_uri(results_html: Path) -> str:
    """file:// URI with a unique query param to defeat browser cache."""
    return f"{results_html.resolve().as_uri()}?t={time.time_ns()}"


def archive_slug(cfg: dict, output: Path) -> str:
    """Short target/run label for archive folder names.

    Prefers config archive_label; otherwise the first token of the output
    directory name (e.g. cmichiganensis_casj009 -> cmichiganensis).
    """
    raw = cfg.get("archive_label") or output.name
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(raw)).strip("._-")
    if not cleaned:
        return "run"
    short = re.split(r"[_\-.]+", cleaned)[0] or cleaned
    return short[:24].lower()


def write_run_status(output: Path, status: str, **extra) -> None:
    """Persist a small status sidecar so early exits can be detected later."""
    output.mkdir(parents=True, exist_ok=True)
    payload = {"status": status, **extra}
    (output / _RUN_STATUS_NAME).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def note_stopped(output: Path) -> None:
    """Mark a run incomplete when the desktop app stops it.

    Terminal QUIT already writes incomplete before it signals the process.
    Leave that reason in place, and leave a finished run alone.
    """
    status_path = output / _RUN_STATUS_NAME
    if status_path.is_file():
        try:
            current = json.loads(status_path.read_text(encoding="utf-8")).get("status")
        except (OSError, json.JSONDecodeError, TypeError, ValueError):
            current = None
        if current in {"complete", "incomplete"}:
            return
    try:
        write_run_status(output, "incomplete", reason="stopped")
    except OSError:
        pass


def is_incomplete_run(output: Path) -> bool:
    """True when a run directory did not finish writing final reports.

    Prefers ``run_status.json`` when present; otherwise treats missing
    ``results.html`` as incomplete (completed runs always write that file).
    """
    if not output.is_dir():
        return False
    status_path = output / _RUN_STATUS_NAME
    if status_path.is_file():
        try:
            status = json.loads(status_path.read_text(encoding="utf-8")).get("status")
        except (OSError, json.JSONDecodeError, TypeError, ValueError):
            status = None
        if status in _EXPLICIT_INCOMPLETE_STATUSES:
            return True
        if status == "complete":
            return False
    return not (output / "results.html").is_file()


def archive_destination_name(run_number: int, slug: str, *, incomplete: bool) -> str:
    name = f"run_{run_number:03d}_{slug}"
    if incomplete and not name.endswith("_incomplete"):
        name = f"{name}_incomplete"
    return name


def next_archive_run_number(archive_dir: Path) -> int:
    highest = 0
    if archive_dir.is_dir():
        for path in archive_dir.iterdir():
            match = _RUN_DIR_PATTERN.match(path.name)
            if match:
                highest = max(highest, int(match.group(1)))
    return highest + 1


def archive_existing_output(
    output: Path, archive_dir: Path, slug: str, *, slim: bool = True,
) -> Path | None:
    """Move a non-empty prior run directory into archive/run_NNN_<slug>[_incomplete].

    Returns the archive destination, or None if there was nothing to move.
    Incomplete / early-stopped runs get an ``_incomplete`` suffix.
    """
    if not output.exists():
        return None
    meaningful = [path for path in output.iterdir() if path.name not in _IGNORE_OUTPUT_NAMES]
    if not meaningful:
        return None

    incomplete = is_incomplete_run(output)
    archive_dir.mkdir(parents=True, exist_ok=True)
    run_number = next_archive_run_number(archive_dir)
    dest = archive_dir / archive_destination_name(run_number, slug, incomplete=incomplete)
    if dest.exists():
        suffix = 2
        while True:
            candidate = archive_dir / f"{archive_destination_name(run_number, slug, incomplete=incomplete)}_{suffix}"
            if not candidate.exists():
                dest = candidate
                break
            suffix += 1

    # Prefer atomic rename when on the same filesystem; fall back to copy+remove.
    try:
        output.rename(dest)
    except OSError:
        shutil.copytree(output, dest)
        shutil.rmtree(output)
    if slim:
        slim_archived_run(dest)
    return dest


def slim_archived_run(run_dir: Path) -> int:
    """Delete bulk artifacts an archived run no longer needs; return bytes freed.

    Reuse only reads the live output folder, so archived runs keep just the reports,
    logs, fingerprint, markers and a ``results.json`` without its per-assembly tests.
    """
    freed = 0
    for name in _ARCHIVE_BULK_NAMES:
        path = run_dir / name
        if path.is_dir() and not path.is_symlink():
            freed += sum(f.stat().st_size for f in path.rglob("*") if f.is_file() and not f.is_symlink())
            shutil.rmtree(path)
        elif path.exists() or path.is_symlink():
            freed += path.lstat().st_size
            path.unlink()
    results = run_dir / "results.json"
    if results.is_file() and results.stat().st_size > _SLIM_RESULTS_MIN_BYTES:
        payload = json.loads(results.read_text(encoding="utf-8"))
        if isinstance(payload, dict) and "tests" in payload:
            before = results.stat().st_size
            mtime = results.stat().st_mtime
            payload.pop("tests")
            temp = results.with_suffix(".json.tmp")
            temp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
            os.utime(temp, (mtime, mtime))
            temp.replace(results)
            freed += before - results.stat().st_size
    return freed


def validate_config(cfg: dict) -> None:
    required = ["targets", "neighbors", "output_prefix", "mappability", "filters", "scoring"]
    missing = [name for name in required if name not in cfg]
    
    if missing:
        raise ValueError(
            "The config is missing: " + ", ".join(missing) + ".\n\n"
            "How to fix it: Open a complete config, or fill in those fields in the app and save."
        )
    
    for panel in ("targets", "neighbors"):
        value = cfg[panel]
        valid_accessions = isinstance(value, dict) and isinstance(value.get("accessions"), list)
        
        if not ((isinstance(value, list) and value) or (valid_accessions and value["accessions"])):
            raise ValueError(
                f"The {panel} panel is empty.\n\n"
                "How to fix it: Choose a folder of FASTA files (.fa, .fna, or .fasta), "
                "or provide a list of NCBI accessions."
            )
        
    mappability = cfg["mappability"]

    if not isinstance(mappability, dict):
        raise ValueError("mappability must be a config object (set enabled=false to skip GenMap)")
    if bool(mappability.get("enabled", True)) and not all(
        key in mappability for key in ("k", "e", "index")
    ):
        raise ValueError("mappability must contain k, e, and index")

    per_species = mappability.get("neighbor_index_genomes_per_species", 0)
    if per_species is not None and (
        isinstance(per_species, bool) or not isinstance(per_species, int) or per_species < 0
    ):
        raise ValueError(
            "mappability.neighbor_index_genomes_per_species must be an integer >= 0 (0 = all)"
        )
    
    filters = cfg["filters"]

    if not isinstance(filters, dict) or not all(key in filters for key in ("min_length", "max_length", "gc_range")):
        raise ValueError("filters must contain min_length, max_length, and gc_range")
    
    if filters["min_length"] > filters["max_length"]:
        raise ValueError(
            "The minimum marker length is higher than the maximum.\n\n"
            "How to fix it: Set filters.min_length to a number less than or equal to filters.max_length."
        )
    
    if (not isinstance(filters["gc_range"], list) or len(filters["gc_range"]) != 2
            or filters["gc_range"][0] > filters["gc_range"][1]):
        raise ValueError(
            "The GC range is not a minimum followed by a maximum.\n\n"
            "How to fix it: Set filters.gc_range to two numbers, lowest first, such as [40, 65]."
        )
    
    scoring = cfg["scoring"]

    if not isinstance(scoring, dict) or not all(key in scoring for key in ("length", "gc", "weights")):
        raise ValueError("scoring must contain length, gc, and weights")

    blast = cfg.get("blast")
    if not isinstance(blast, dict):
        raise ValueError("blast must be a config object (set enabled=false to skip DB BLAST)")
    blast_enabled = bool(blast.get("enabled", True))
    if blast_enabled:
        blast_databases = [
            value for value in (blast.get("neighbor_db"), blast.get("broader_db")) if value
        ]
        if not blast_databases:
            raise ValueError(
                "BLAST is turned on, but no database path is set.\n\n"
                "How to fix it: Set blast.neighbor_db or blast.broader_db to a BLAST database, "
                "or turn BLAST off."
            )

    diversity = str(cfg.get("diversity") or "conserved").strip().lower()
    if diversity not in ("conserved", "virus"):
        raise ValueError(
            f"diversity must be conserved or virus, got {diversity!r}.\n\n"
            "How to fix it: Set diversity to virus when isolates differ inside the species. "
            "Leave it as conserved for a bacterium or fungus whose isolates match closely."
        )

    identity = cfg.get("identity_check")
    if identity is not None:
        if not isinstance(identity, dict):
            raise ValueError("identity_check must be a config object")
        if identity.get("enabled", False):
            if not str(identity.get("target_species") or "").split():
                raise ValueError(
                    "identity_check.target_species must be a genus or species name, "
                    "e.g. 'Clavibacter' or 'Clavibacter michiganensis'"
                )
            min_ani = identity.get("min_ani", 96.0)
            if not isinstance(min_ani, (int, float)) or not 0 < min_ani <= 100:
                raise ValueError("identity_check.min_ani must be a percentage in (0, 100]")
        local = identity.get("local_check")
        if local is not None:
            if not isinstance(local, dict):
                raise ValueError("identity_check.local_check must be a config object")
            for key in ("min_ani", "min_align_fraction"):
                value = local.get(key, 50.0)
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value <= 100:
                    raise ValueError(f"identity_check.local_check.{key} must be a percentage in (0, 100]")
            per_species = local.get("refs_per_species", 10)
            if isinstance(per_species, bool) or not isinstance(per_species, int) or per_species < 1:
                raise ValueError("identity_check.local_check.refs_per_species must be a whole number ≥ 1")

    max_contigs = filters.get("max_scored_target_contigs")
    if max_contigs is not None and (
        isinstance(max_contigs, bool) or not isinstance(max_contigs, int) or max_contigs < 0
    ):
        raise ValueError("filters.max_scored_target_contigs must be a whole number ≥ 0 (0 = off)")

    training = cfg.get("training_log")
    if training is not None:
        if not isinstance(training, dict):
            raise ValueError("training_log must be a config object")
        if training.get("enabled", False) and not str(training.get("path") or "").strip():
            raise ValueError("training_log.path must be set when training_log.enabled is true")

    pool = cfg.get("training_pool")
    if pool is not None:
        if not isinstance(pool, dict):
            raise ValueError("training_pool must be a config object")
        if pool.get("enabled", False) and not str(pool.get("repo") or "").strip():
            raise ValueError("training_pool.repo must be set when training_pool.enabled is true")

    guppy = cfg.get("guppy")
    if guppy is not None:
        if not isinstance(guppy, dict):
            raise ValueError("guppy must be a config object")
        if guppy.get("enabled", False) and guppy.get("model") is not None and not str(guppy.get("model") or "").strip():
            raise ValueError("guppy.model must be set when guppy.enabled is true")
        for key in ("explore_regions", "penalty_slots", "novel_slots"):
            value = guppy.get(key, 0)
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError(f"guppy.{key} must be a whole number ≥ 0")
        seed = guppy.get("explore_seed")
        if seed is not None and (isinstance(seed, bool) or not isinstance(seed, int)):
            raise ValueError("guppy.explore_seed must be a whole number or null")


def fasta_record_count(path: Path) -> int:
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def split_fragmented_targets(
    targets: Sequence[Path], max_contigs: int | None,
) -> tuple[list[Path], list[dict]]:
    """Targets SeqKit scores, and the drafts in more than ``max_contigs`` pieces it skips.

    Contig breaks can split a primer site or amplicon, so a miss in a fragmented
    draft says little about the marker; ``max_contigs`` of 0 or None scores every target.
    """
    if not max_contigs:
        return list(targets), []
    scored, skipped = [], []
    for path in targets:
        contigs = fasta_record_count(path)
        if contigs > max_contigs:
            skipped.append({"file": Path(path).name, "path": str(path), "contigs": contigs})
        else:
            scored.append(path)
    return scored, skipped

def parse_unique_region_header(header: str) -> tuple[str | None, int | None, int | None]:

    for pattern in _COORDINATE_PATTERNS:
        match = pattern.search(header)

        if match:
            return match.group("contig"), int(match.group("start")), int(match.group("end"))

    return None, None, None


def recover_exact_coordinate(sequence: str, reference_records: Sequence[FastaRecord]) -> tuple[str, int, int]:
    #recover one unique forward-strand location using exact sequence matching
    matches: list[tuple[str, int,int]] = []
    query = sequence.upper()

    for record in reference_records:
        start = record.sequence.upper().find(query)
        while start >= 0:
            matches.append((record.id, start + 1, start + len(query)))
            start = record.sequence.upper().find(query, start + 1)

    if not matches:
        raise PipelineError(
            "A unique region does not exactly match the coordinate reference.",
            "Set Coordinate reference to the target file those regions were called on, "
            "or leave it blank to use the longest target.",
        )
    
    if len(matches) > 1:
        locations = ", ".join(f"{contig}:{start}-{end}" for contig, start, end in matches[:5])
        raise PipelineError(
            f"Unique region has ambiguous exact coordinates: {locations}.",
            "The same sequence occurs more than once. Set Coordinate reference to the genome those regions were called on.",
        )
    
    return matches[0]


def parse_unique_regions(output: Path, reference_records: Sequence[FastaRecord] | None = None,
        genome_name: str = "unknown") -> list[Marker]:
    markers: list[Marker] = []

    for record in read_fasta(output):
        contig, start, end = parse_unique_region_header(record.description)

        if contig is None and reference_records is not None:
            contig, start, end = recover_exact_coordinate(record.sequence, reference_records)

        if contig is None or start is None or end is None:
            raise PipelineError(
                f"A unique region has no coordinates and no reference genome was supplied: {record.description}",
                "Set Coordinate reference to one target genome so the region can be placed.",
            )
        
        if end < start or end - start + 1 != len(record.sequence):
            raise PipelineError(
                f"A unique region's coordinates do not match its sequence length: {record.description}",
                "This file was produced by an interrupted run. Start again so M.U.P. rewrites the regions.",
            )
        
        markers.append(Marker(
            marker_id = record.id,
            genome_name = genome_name,
            contig = contig,
            start_pos = start,
            end_pos = end,
            sequence = record.sequence,
            length_bp = len(record.sequence),
            gc_content = (record.sequence.count("G") + record.sequence.count("C")) / len(record.sequence)
        ))
    return markers


def fasta_inputs(values: list[str]) -> list[Path]:
    paths: list[Path] = []

    for value in values:
        path = Path(value).expanduser().resolve()

        if path.is_dir():
            paths.extend(sorted(item for item in path.iterdir() if item.is_file() and item.suffix.lower() in {".fa", ".fna", ".fasta"}))
        elif path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}:
            paths.append(path)
        else:
            raise PipelineError(
                f"This panel path is not a FASTA file or a folder of FASTA files: {path}",
                "Choose a folder whose genome files end in .fa, .fna, or .fasta. "
                "Files must sit directly in that folder. Compressed .gz files are not read.",
            )
        
    if not paths:
        raise PipelineError(
            "The panel folder has no FASTA files.",
            "Add genome files ending in .fa, .fna, or .fasta directly to the folder, then start the run again.",
        )
    return list(dict.fromkeys(paths))


def ncbi_download_dir(cfg: dict) -> Path:
    """Folder that holds genomes downloaded from an accession list.

    An explicit ``ncbi_cache`` path is the parent. Otherwise the files go in
    ``test_data/ncbi/<run name>`` under the current working directory, which
    the app sets to the project folder. Targets and neighbors are subfolders.
    """
    name = run_download_name(
        str(cfg.get("archive_label") or ""),
        str(cfg.get("output_prefix") or ""),
    )
    override = cfg.get("ncbi_cache")
    parent = Path(str(override)).expanduser() if override else Path.cwd() / "test_data" / "ncbi"
    return (parent / name).resolve()


def remember_downloaded_panels(cfg: dict, config_path: Path | None, cache_dir: Path) -> dict[str, str]:
    """Point accession panels at the folder the genomes were saved in.

    The open config file is updated the same way, so the next run reads that
    folder instead of downloading from the accession list again.
    """
    adopted: dict[str, str] = {}
    root = Path.cwd().resolve()
    for key in ("targets", "neighbors"):
        value = cfg.get(key)
        if not (isinstance(value, dict) and value.get("accessions")):
            continue
        folder = (cache_dir / key).resolve()
        if not folder.is_dir():
            continue
        try:
            shown = folder.relative_to(root).as_posix()
        except ValueError:
            shown = str(folder)
        cfg[key] = [shown]
        adopted[key] = shown
    if not adopted or config_path is None or not config_path.is_file():
        return adopted
    on_disk = json.loads(config_path.read_text(encoding="utf-8"))
    if isinstance(on_disk, dict):
        for key, shown in adopted.items():
            on_disk[key] = [shown]
        config_path.write_text(json.dumps(on_disk, indent=2) + "\n", encoding="utf-8")
    return adopted


def panel_inputs(value, cache_dir: Path, panel_name: str) -> list[Path]:
    """Resolve a target/neighbor panel to local FASTA paths.

    Accepts either local file/dir paths, or {"accessions": [...]} which uses
    ncbi.py to download assembly genome FASTAs into cache_dir/panel_name
    (not a BLAST database).
    """
    if isinstance(value, dict):
        paths = download_accessions(value["accessions"], cache_dir, panel_name)
        return fasta_inputs(paths)
    
    return fasta_inputs([value] if isinstance(value, str) else value)


def _project_file(value: str) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    from .app.config_form import repo_root
    return repo_root() / path


def guppy_model_path(guppy_cfg: dict) -> Path:
    from .guppy import DEFAULT_MODEL_PATH
    return _project_file(str(guppy_cfg.get("model") or DEFAULT_MODEL_PATH))


def guppy_training_path(cfg: dict) -> Path:
    from .guppy import DEFAULT_TRAINING_PATH
    training = cfg.get("training_log") or {}
    return _project_file(str(training.get("path") or DEFAULT_TRAINING_PATH))


def prepare_guppy(cfg: dict) -> tuple[dict | None, str]:
    """Train a boosted model from the log when needed, then load it for ranking."""
    guppy_cfg = cfg.get("guppy") or {}
    if not guppy_cfg.get("enabled"):
        return None, ""
    from .guppy import ensure_boosted_model, thresholds_from_config
    resources = cfg.get("resources") or {}
    max_candidates = int(resources.get("max_candidates") or 100)
    penalty_slots = int(guppy_cfg.get("penalty_slots") or 0)
    share = (penalty_slots / max_candidates) if max_candidates else 0.0
    training_text = str((cfg.get("training_log") or {}).get("path") or "").strip()
    train_msg = ""
    if training_text:
        train_msg = ensure_boosted_model(
            guppy_model_path(guppy_cfg),
            guppy_training_path(cfg),
            thresholds=thresholds_from_config(cfg),
            penalty_share=share,
        )
    bundle, load_msg = load_guppy(guppy_cfg)
    return bundle, " ".join(part for part in (train_msg, load_msg) if part)


def load_guppy(guppy_cfg: dict) -> tuple[dict | None, str]:
    """Guppy's model bundle when enabled and loadable, plus a console message."""
    if not guppy_cfg.get("enabled"):
        return None, ""
    path = guppy_model_path(guppy_cfg)
    if not path.is_file():
        return None, f"Guppy: model {path} not found; ranking regions by Primer3 penalty"
    try:
        from .guppy import load_model
        bundle = load_model(path)
    except Exception as exc:  # any load failure falls back to the penalty ordering
        return None, f"Guppy: could not load {path} ({exc}); ranking regions by Primer3 penalty"
    rows = (bundle.get("metrics") or {}).get("rows", "?")
    against = (
        ", measured from this run's GC, temperature, and length targets"
        if bundle.get("feature_space") == "relative" else ""
    )
    return bundle, (
        f"Guppy: ranking regions by predicted pass chance{against} "
        f"(model trained {bundle.get('trained_at', '?')} on {rows} row(s))"
    )


def _guppy_features(primers: Sequence[PrimerSet], markers: Sequence[Marker]) -> list[dict]:
    from .guppy import primer_feature_row
    by_id = {marker.marker_id: marker for marker in markers}
    return [
        primer_feature_row(primer, by_id.get(primer.template_id.split("|", 1)[-1]))
        for primer in primers
    ]


def guppy_pair_scores(
    primers: Sequence[PrimerSet], markers: Sequence[Marker], bundle: dict,
    ideals=None,
) -> dict[str, float]:
    """candidate_id -> Guppy's predicted chance that the pair passes."""
    from .guppy import pass_probability
    probabilities = pass_probability(bundle, _guppy_features(primers, markers), ideals)
    return {primer.candidate_id: p for primer, p in zip(primers, probabilities)}


def guppy_pair_novelty(
    primers: Sequence[PrimerSet], markers: Sequence[Marker], bundle: dict,
    ideals=None,
) -> dict[str, list[str]]:
    """candidate_id -> features outside Guppy's training range (only pairs with any)."""
    from .guppy import novel_features
    novelty = {
        primer.candidate_id: novel_features(bundle, features, ideals)
        for primer, features in zip(primers, _guppy_features(primers, markers))
    }
    return {cid: names for cid, names in novelty.items() if names}


def region_novelty(primers: Sequence[PrimerSet], pair_novelty: dict[str, list[str]]) -> dict[str, list[str]]:
    """template_id -> unfamiliar features across the region's pairs."""
    regions: dict[str, set[str]] = {}
    for primer in primers:
        if primer.candidate_id in pair_novelty:
            regions.setdefault(primer.template_id, set()).update(pair_novelty[primer.candidate_id])
    return {template: sorted(names) for template, names in regions.items()}


def write_region_selection(
    output: Path,
    primers: Sequence[PrimerSet],
    selected_by: dict[str, str],
    scores: dict[str, float],
    novelty: dict[str, list[str]] | None = None,
) -> Path:
    """One row per Primer3 region: how (or whether) it was chosen for SeqKit."""
    novelty = novelty or {}
    groups: dict[str, list[PrimerSet]] = {}
    for primer in primers:
        groups.setdefault(primer.template_id, []).append(primer)
    best_penalty = {t: min(p.penalty for p in g) for t, g in groups.items()}
    best_score = {t: max(scores[p.candidate_id] for p in g) for t, g in groups.items()} if scores else {}
    penalty_rank = {t: i for i, t in enumerate(sorted(groups, key=lambda t: best_penalty[t]), 1)}
    guppy_rank = (
        {t: i for i, t in enumerate(sorted(groups, key=lambda t: -best_score[t]), 1)}
        if scores else {}
    )
    path = output / "region_selection.tsv"
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["template_id", "selected_by", "penalty_rank", "guppy_rank",
                         "best_penalty", "guppy_score", "pairs", "unfamiliar_features"])
        for template in sorted(groups, key=lambda t: guppy_rank.get(t, penalty_rank[t])):
            writer.writerow([
                template, selected_by.get(template, "not tested"), penalty_rank[template],
                guppy_rank.get(template, ""), round(best_penalty[template], 4),
                round(best_score[template], 4) if template in best_score else "",
                len(groups[template]), ", ".join(novelty.get(template, [])),
            ])
    return path


def _append_note(row: dict, note: str) -> None:
    existing = (row.get("notes") or "").strip()
    if note not in existing:
        row["notes"] = f"{existing}; {note}" if existing else note


def apply_region_selection(rows: list[dict], selection: dict, max_regions: int) -> None:
    """Copy how each reported row's region was chosen, and Guppy's score, onto the row."""
    selected_by = selection.get("selected_by") or {}
    scores = selection.get("guppy_scores") or {}
    novelty = selection.get("novel_features") or {}
    for row in rows:
        method = selected_by.get(row.get("template_id"), "penalty")
        row["selected_by"] = method
        score = scores.get(row.get("candidate_id"))
        row["guppy_score"] = "" if score is None else round(float(score), 3)
        if method == "explore":
            _append_note(row, f"explored region: random pick outside the top {max_regions} "
                              "(Guppy training data)")
        elif method == "novel":
            unusual = ", ".join(novelty.get(row.get("template_id"), [])) or "features"
            _append_note(row, f"unfamiliar to Guppy ({unusual} outside its training range); "
                              "tested regardless of score")


SELECTION_LABELS = {
    "guppy": "Guppy's top picks",
    "penalty": "Primer3 penalty",
    "novel": "unfamiliar to Guppy",
    "explore": "random exploration",
}
# Explored regions needed across logged runs before comparing pass rates.
MIN_EXPLORED_FOR_CHECK = 8


def _tally(pairs: Iterable[tuple[str, bool]]) -> dict[str, dict[str, int]]:
    counts: dict[str, dict[str, int]] = {}
    for method, passed in pairs:
        entry = counts.setdefault(method, {"regions": 0, "passing": 0})
        entry["regions"] += 1
        entry["passing"] += int(passed)
    return counts


def selection_report(
    rows: Sequence[dict], log_rows: Sequence[dict], *, guppy_enabled: bool, target_label: str,
    thresholds: tuple[float, float | None] | None = None,
) -> dict:
    """Pass rate by how regions were chosen, this run and across logged runs, with a warning
    when randomly explored regions pass as often as the ranked picks.

    Only logged runs that explored are compared, since pass rates differ far more between runs
    than between selection methods. With ``thresholds`` (min_target_sensitivity, max_blast_hits)
    logged rows are relabelled under the current pass rule rather than the one they ran under.
    """
    ranked = "guppy" if guppy_enabled else "penalty"
    this_run = _tally((r.get("selected_by") or "penalty", bool(r.get("pass"))) for r in rows)
    if thresholds is not None:
        from .guppy import relabel

        def logged_pass(row: dict) -> int | None:
            return relabel(row, *thresholds)
    else:
        def logged_pass(row: dict) -> int | None:
            return int(row["pass"]) if row.get("pass") in ("0", "1") else None

    labelled = [
        (r, passed) for r in log_rows
        if r.get("target_label") == target_label and (passed := logged_pass(r)) is not None
    ]
    runs_with_guppy = {r.get("run_id") for r, _ in labelled if r.get("selected_by") == "guppy"}
    runs_explored = {r.get("run_id") for r, _ in labelled if r.get("selected_by") == "explore"}
    comparable = [
        (r, passed) for r, passed in labelled
        if r.get("run_id") in runs_explored
        and (r.get("run_id") in runs_with_guppy) == guppy_enabled
    ]
    all_runs = _tally((r.get("selected_by") or "penalty", bool(passed)) for r, passed in comparable)

    def rate(counts: dict, method: str) -> float | None:
        entry = counts.get(method)
        return entry["passing"] / entry["regions"] if entry and entry["regions"] else None

    explored = (all_runs.get("explore") or {}).get("regions", 0)
    explore_rate, ranked_rate = rate(all_runs, "explore"), rate(all_runs, ranked)
    label = SELECTION_LABELS[ranked]
    warning = None
    if explored < MIN_EXPLORED_FOR_CHECK:
        verdict = (f"{explored} explored region(s) logged so far; {MIN_EXPLORED_FOR_CHECK} are "
                   "needed before judging whether the ranking leaves passing regions untested.")
    elif ranked_rate is None or explore_rate is None:
        verdict = "not enough comparable runs to judge the ranking yet."
    elif explore_rate >= ranked_rate:
        warning = (f"Randomly explored regions pass as often as {label} "
                   f"({explore_rate:.0%} vs {ranked_rate:.0%} across logged runs), so the ranking "
                   "is leaving passing regions untested. Retrain Guppy, add penalty slots, or "
                   "raise max_candidates.")
        verdict = warning
    else:
        verdict = (f"Randomly explored regions pass less often than {label} "
                   f"({explore_rate:.0%} vs {ranked_rate:.0%} across logged runs), so the "
                   "ranking is putting the better regions first.")
    explored_now = this_run.get("explore") or {}
    return {
        "ranked_by": ranked,
        "this_run": this_run,
        "all_runs": all_runs,
        "explored_passing_this_run": explored_now.get("passing", 0),
        "explored_this_run": explored_now.get("regions", 0),
        "verdict": verdict,
        "warning": warning,
    }


def primer_args(cfg: dict) -> SimpleNamespace:
    primer = cfg.get("primer3", {})
    resources = cfg.get("resources", {})
    product_min, product_max = primer.get("product_range", [100, 200])

    return SimpleNamespace(
        assay=cfg.get("assay", "qpcr"), 
        product_min=product_min,
        product_max=product_max,
        primers_per_region=primer.get("num_return", 4), 
        template_flank=int(primer.get("template_flank", 0)),
        primer_min_tm=primer.get("min_tm", 58),
        primer_opt_tm=primer.get("opt_tm", 60), 
        primer_max_tm=primer.get("max_tm", 62),
        primer_min_gc=primer.get("min_gc", 20), 
        primer_max_gc=primer.get("max_gc", 80),
        primer_min_size=primer.get("min_size", 18), 
        primer_opt_size=primer.get("opt_size", 20),
        primer_max_size=primer.get("max_size", 25),
        primer_max_poly_x=primer.get("max_poly_x"), 
        probe_min_tm=primer.get("probe_min_tm", 63),
        probe_opt_tm=primer.get("probe_opt_tm", 65), 
        probe_max_tm=primer.get("probe_max_tm", 67),
        probe_min_size=primer.get("probe_min_size"),
        probe_opt_size=primer.get("probe_opt_size"),
        probe_max_size=primer.get("probe_max_size"),
        max_candidates=resources.get("max_candidates", 100),
        target_mismatches=resources.get("target_mismatches", 3),
        neighbor_mismatches=resources.get("neighbor_mismatches", 4),
        min_target_sensitivity=float(
            (cfg.get("filters") or {}).get("min_target_sensitivity", 1.0)
        ),
        # k-mer counts understate oligo conservation; 0.99 would mask most sites that pass.
        min_site_conservation=float(primer.get("min_site_conservation", 0.85) or 0.0),
        amplicon_timeout=resources.get("timeout_seconds", 360),
        seqkit_mode=seqkit_mode(resources),
        stop_failed_pairs=bool(resources.get("stop_failed_pairs", True)),
        workers=worker_count(resources, "workers", "blast_workers"),
        )


def write_presence_matrix(tests, output: Path) -> None:
    """Save one presence/absence row for every primer-panel test."""

    with (output / "presence_matrix.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Candidate_ID", "Panel", "Assembly", "Mismatches",
                         "Present", "Correct_Size", "Amplicon_Lengths", "Error"])
        
        for result in tests:
            writer.writerow([result.candidate_id, result.panel, result.assembly,
                             result.mismatches, result.hit, result.correct_size_hit,
                             ",".join(map(str, result.lengths)), result.error or ""])



def kmer_evidence(
    markers: Sequence[Marker],
    intervals,
    k: int,
    error_allowance: int,
    threshold: float,
    on_progress=None,
) -> list[dict]:
    """Return every marker k-mer with its GenMap interval score.

    ``intervals`` may be a list of GenMapInterval or a GenMapIntervalIndex.
    Lookup semantics match the historical linear first-match scan.
    """
    index = (
        intervals
        if isinstance(intervals, GenMapIntervalIndex)
        else build_genmap_interval_index(intervals)
    )
    evidence = []
    total_kmers = sum(max(0, len(marker.sequence) - k + 1) for marker in markers)
    done_kmers = 0
    last_report = -1

    def report() -> None:
        nonlocal last_report
        if on_progress is None or total_kmers <= 0:
            return
        # Refresh at least every 0.5% of k-mers (and always at start/end).
        step = max(1, total_kmers // 200)
        if done_kmers == 0 or done_kmers == total_kmers or done_kmers - last_report >= step:
            on_progress(done_kmers, total_kmers)
            last_report = done_kmers

    if on_progress is not None:
        on_progress(0, max(1, total_kmers))

    for marker in markers:
        if len(marker.sequence) < k:
            continue

        for offset in range(len(marker.sequence) - k + 1):
            zero_based_position = (marker.start_pos or 1) - 1 + offset
            score = index.mappability_at(marker.contig, zero_based_position)
            sequence = marker.sequence[offset:offset + k]

            evidence.append({
                "marker_id": marker.marker_id, "contig": marker.contig,
                "start_pos": marker.start_pos, "kmer_start": offset + 1,
                "kmer_sequence": sequence, "k": k, "e": error_allowance, "mappability": score,
                "below_threshold": score is not None and score < threshold,
                "ambiguous_base": any(base not in "ACGT" for base in sequence.upper()),
            })
            done_kmers += 1
            report()

    if on_progress is not None and total_kmers > 0 and last_report != total_kmers:
        on_progress(total_kmers, total_kmers)

    return evidence


def annotate_marker_conservation(
    markers: Sequence[Marker],
    track: ConservationTrack | None,
    *,
    on_status=None,
) -> None:
    """Fill presence_* fields from M.U.P.'s per-base target conservation.

    ``presence_fraction_targets`` is the region's best ~50 bp of conserved k-mers,
    which tracks SeqKit sensitivity better than exact whole-region presence.
    Regions hold only neighbor-free k-mers, so no neighbor carries one whole.
    """
    marker_list = list(markers)
    for marker in marker_list:
        fraction = (
            track.region_fraction(marker.contig, int(marker.start_pos), int(marker.end_pos))
            if track is not None and marker.start_pos is not None and marker.end_pos is not None
            else None
        )
        marker.presence_fraction_targets = fraction
        marker.presence_in_all_targets = None if fraction is None else fraction >= 1.0
        marker.presence_neighbor_count = 0
        marker.presence_in_neighbors = False
    scored = [m.presence_fraction_targets for m in marker_list if m.presence_fraction_targets is not None]
    message = (
        f"MUP conservation: {len(scored)}/{len(marker_list)} marker(s) scored; "
        f"{sum(1 for value in scored if value >= 0.99)} with ≥99% of targets over their best "
        f"{CONSERVATION_WINDOW_KMERS} k-mers"
    )
    logging.info("%s", message)
    if on_status is not None:
        on_status(message)


def estimate_seqkit_jobs(
    n_targets: int, n_neighbors: int, *, n_primers: int, mode: str = "per_pair",
) -> int:
    """SeqKit jobs if every pair reaches the neighbor stage."""
    if mode == "per_assembly":
        return int(n_targets) + int(n_neighbors)
    return int(n_primers) * (int(n_targets) + int(n_neighbors))


def estimate_seqkit_jobs_expected(
    n_targets: int,
    n_neighbors: int,
    *,
    n_primers: int,
    neighbor_fraction: float = 0.5,
    mode: str = "per_pair",
) -> int:
    """Expected SeqKit jobs: per_pair runs every target and a share of neighbors per pair."""
    if mode == "per_assembly":
        return int(n_targets) + int(n_neighbors)
    return int(int(n_primers) * (int(n_targets) + neighbor_fraction * int(n_neighbors)))


# Worker-seconds per SeqKit locate job on a ~3.4 Mb assembly: ~0.8 s for one pair (per_pair);
# per_assembly costs ~1 s plus ~8 ms per pair (3,599 pairs on 1,014 assemblies took 62 min at workers=8).
_REFERENCE_ASSEMBLY_BYTES = 3.4e6
_SEQKIT_SECONDS_PER_JOB = {"per_pair": 0.8}
# Recalibrated on 38 finished 8-target + 8-neighbor bacterial runs (workers=10, max_candidates 24-40):
# a 3.4 Mb-equivalent assembly cost about 2.6 worker-seconds, of which ~0.6 s is the per-pair part.
_SEQKIT_ASSEMBLY_SECONDS = (2.0, 0.008)
# Primer3 designs one boulder record per kept region, so records are capped at max_candidates
# (not the M.U.P. region count). 0.6 s is one record on one core; the run starts one primer3_core
# per worker, so that part divides by the worker count. The shared-word ("cold pair") walk is
# a separate cost that follows the reference genome size, not the record count: about 6 s per Mb,
# plus a fixed ~12 s on a bacterial-size genome (r = 0.62 against genome size, -0.1 against
# records). The countdown switches to Primer3's own pace once a few records have finished.
_PRIMER3_SECONDS_PER_REGION = 0.6
_PRIMER3_WORD_WALK_SECONDS_PER_MB = 6.0
_PRIMER3_WORD_WALK_FIXED_SECONDS = 12.0
# One worker, one reference-sized (3.4 Mb) assembly. Measured at 0.37 s per Mb of panel at
# workers=10 on the same 38 runs (about 5x the earlier 2.5 s guess).
_MUP_SECONDS_PER_REFERENCE = 12.5
_MUP_LINEAR_GENOME_MB = 15.0
# Primer3 pairs reaching SeqKit per region kept (3,599 pairs from max_candidates=1,500).
_PAIRS_PER_REGION = 2.4


def estimate_stage_seconds(
    *,
    n_targets: int,
    n_neighbors: int,
    max_candidates: int,
    workers: int,
    seqkit_mode: str = "per_pair",
    target_bytes: int = 0,
    neighbor_bytes: int = 0,
    genmap_bytes: int = 0,
    target_index_bytes: int = 0,
    seqkit_targets: int | None = None,
    seqkit_neighbors: int | None = None,
    region_count: int | None = None,
    blast: bool = True,
    genmap: bool = True,
) -> dict[str, float]:
    """Wall-time guesses per stage, used to size the bar when no earlier run was timed.

    Constants were refit on 38 finished 8-target + 8-neighbor bacterial runs
    (workers=10, max_candidates 24-40, genomes of 1-8 Mb), after earlier fits to
    clavibacter runs (508 targets + 590 neighbors, workers=8, max_candidates=1,500).
    Passing FASTA byte counts scales M.U.P., GenMap, and SeqKit off that size, so a
    few hundred kilobytes of virus genome is not given a bacterial minimum.
    ``region_count`` is how many regions M.U.P. found. Primer3, SeqKit, BLAST,
    and the report only handle up to ``max_candidates`` of them; Primer3 also
    pays a shared-word walk that follows genome size. ``blast`` false and
    ``genmap`` false are skipped stages. Earlier runs' measured times replace
    these when available.
    """
    n_targets = max(1, int(n_targets))
    n_neighbors = max(1, int(n_neighbors))
    workers = max(1, int(workers))
    max_candidates = max(1, int(max_candidates))
    assemblies = n_targets + n_neighbors
    kept = max_candidates if region_count is None else min(max_candidates, max(1, int(region_count)))
    # Primer3 only sees the regions that go forward, never every M.U.P. region.
    designed = kept
    pairs = _PAIRS_PER_REGION * kept
    panel_bytes = max(0, int(target_bytes)) + max(0, int(neighbor_bytes))
    # Average target genome size stands in for the coordinate reference (the largest target).
    reference_mb = (
        max(0, int(target_bytes)) / n_targets / 1e6 if target_bytes > 0 else _REFERENCE_ASSEMBLY_BYTES / 1e6
    )
    word_walk_seconds = (
        _PRIMER3_WORD_WALK_FIXED_SECONDS * min(1.0, reference_mb / 3.0)
        + _PRIMER3_WORD_WALK_SECONDS_PER_MB * reference_mb
    )
    if panel_bytes > 0:
        scale = max(0.25, (panel_bytes / assemblies) / _REFERENCE_ASSEMBLY_BYTES)
        mup_seconds = _MUP_SECONDS_PER_REFERENCE * (panel_bytes / _REFERENCE_ASSEMBLY_BYTES) / workers
        # The rate above held up to ~8 Mb genomes. Two 31-35 Mb fungi ran 1.9x and 2.5x over it
        # (k-mer tables stop fitting in cache), so larger genomes pay in proportion to their size.
        mup_seconds *= max(1.0, (panel_bytes / assemblies / 1e6) / _MUP_LINEAR_GENOME_MB)
    else:
        scale = 1.0
        mup_seconds = _MUP_SECONDS_PER_REFERENCE * assemblies / workers
    score_targets = n_targets if seqkit_targets is None else max(0, int(seqkit_targets))
    score_neighbors = n_neighbors if seqkit_neighbors is None else max(0, int(seqkit_neighbors))
    score_assemblies = max(1, score_targets + score_neighbors)
    if seqkit_mode == "per_assembly":
        base, per_pair = _SEQKIT_ASSEMBLY_SECONDS
        seqkit_seconds = score_assemblies * (base + per_pair * pairs) * scale / workers
    else:
        jobs = estimate_seqkit_jobs_expected(
            score_targets, score_neighbors, n_primers=kept, mode=seqkit_mode,
        )
        seqkit_seconds = jobs * _SEQKIT_SECONDS_PER_JOB[seqkit_mode] * scale / workers
    if not genmap:
        genmap_seconds = 0.5
        evidence_seconds = 0.5
    elif genmap_bytes > 0:
        genmap_seconds = genmap_stage_seconds(
            int(genmap_bytes), target_index_bytes=max(0, int(target_index_bytes)),
        )
        evidence_seconds = 1.4
    else:
        genmap_seconds = max(20.0, 1.0 * (1 + n_neighbors))
        evidence_seconds = 1.4
    blast_seconds = max(0.5, 0.05 * pairs) if blast else 0.5
    return {
        "stage panels": max(0.5, 0.02 * assemblies * scale),
        "MUP": max(0.5, mup_seconds),
        "coordinate recovery": 1.0,
        "MUP conservation": 1.0,
        "GenMap": genmap_seconds,
        "k-mer evidence": evidence_seconds,
        "filter and rank": 0.5,
        "Primer3": max(0.5, _PRIMER3_SECONDS_PER_REGION * designed / workers + word_walk_seconds),
        "SeqKit": max(0.5, seqkit_seconds),
        "BLAST": blast_seconds,
        "reports": max(0.5, 0.08 * kept),
    }


def apply_region_count(
    planned: dict[str, float],
    history: dict[str, float],
    revised: dict[str, float],
    *,
    region_count: int,
    max_candidates: int,
) -> dict[str, float]:
    """Stage times to swap in once M.U.P.'s region count is known.

    Primer3 follows that count. SeqKit, BLAST, and the report follow it only up
    to the pair cap, because they never handle more regions than
    ``max_candidates``. A finished run on these same panels keeps its measured
    Primer3 time; the others shrink when this run has fewer regions than the
    cap they were timed at.
    """
    del planned
    cap = max(1, int(max_candidates))
    shrink = min(1.0, max(1, int(region_count)) / cap)
    updates: dict[str, float] = {}
    if "Primer3" not in history:
        updates["Primer3"] = revised["Primer3"]
    if "reports" not in history:
        updates["reports"] = revised["reports"]
    elif shrink < 1.0:
        updates["reports"] = max(0.5, float(history["reports"]) * shrink)
    for name in ("SeqKit", "BLAST"):
        if name not in history:
            updates[name] = revised[name]
        elif shrink < 1.0:
            updates[name] = max(0.5, float(history[name]) * shrink)
    return updates


def _forecast_reference(cfg: dict, targets: Sequence[Path]) -> Path:
    """The genome GenMap will index before marker coordinates exist."""
    name = Path(str(cfg.get("coordinate_reference") or "")).name
    if name:
        match = next((path for path in targets if path.name == name), None)
        if match is not None:
            return match
    return max(targets, key=lambda path: (path.stat().st_size, path.name.lower()))


def forecast_genmap_bytes(
    cfg: dict,
    targets: Sequence[Path],
    neighbors: Sequence[Path],
    identity: PanelIdentity | None,
) -> tuple[int, int]:
    """``(main index bytes, target-index bytes)`` for the GenMap time guess.

    A custom mappability panel is not known yet, so both numbers stay 0 and the
    caller keeps the genome-count guess. The neighbor cap matches the run:
    SeqKit still sees every neighbor, and only the index is smaller.
    """
    mappability = cfg.get("mappability") or {}
    if mappability.get("panel") or not targets:
        return 0, 0
    per_species = int(mappability.get("neighbor_index_genomes_per_species") or 0)
    if per_species > 0 and neighbors:
        species = neighbor_species(neighbors, identity)
        indexed_neighbors = pick_neighbor_genmap_panel(neighbors, species, per_species)
    else:
        indexed_neighbors = list(neighbors)
    reference = _forecast_reference(cfg, targets)
    if len(targets) > 1:
        indexed = [reference, *indexed_neighbors]
    else:
        indexed = [*targets, *indexed_neighbors]
    index_bytes = sum(path.stat().st_size for path in indexed)
    target_n = int(mappability.get("target_index_genomes") or 0)
    target_bytes = 0
    if target_n > 1 and len(targets) > 1:
        panel = pick_target_genmap_panel(targets, reference, target_n)
        target_bytes = sum(path.stat().st_size for path in panel)
    return index_bytes, target_bytes


_STAGE_TIMINGS_NAME = "stage_timings.json"
_COMPLETED_STAGE = re.compile(r"\] completed (.+?) \(took (\d+(?::\d+)+);")
# Stages a reused panel cache skips, by how much of the cache is reused.
_REUSED_STAGES = {
    "upstream": ("MUP", "coordinate recovery", "MUP conservation", "GenMap",
                 "k-mer evidence", "filter and rank", "Primer3", "SeqKit"),
    "genmap": ("MUP", "GenMap"),
    "uniqueness": ("MUP",),
}


def _clock_seconds(text: str) -> float:
    seconds = 0
    for part in text.split(":"):
        seconds = seconds * 60 + int(part)
    return float(seconds)


def read_stage_timings(run_dir: Path) -> dict[str, float]:
    """Measured seconds per stage for one finished run (``stage_timings.json`` or its log)."""
    path = run_dir / _STAGE_TIMINGS_NAME
    if path.is_file():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            return {str(k): float(v) for k, v in data.items()}
        except (OSError, ValueError, TypeError, AttributeError):
            return {}
    log = run_dir / "tool_output.log"
    if not log.is_file():
        return {}
    timings: dict[str, float] = {}
    with log.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if "] completed " in line and (found := _COMPLETED_STAGE.search(line)):
                timings[found[1]] = _clock_seconds(found[2])
    return timings if "reports" in timings else {}


def historical_stage_seconds(
    archive_dir: Path,
    slug: str,
    panel_key: dict,
    estimate: Callable[[int], dict[str, float]],
    *,
    runs: int = 3,
) -> dict[str, float]:
    """Median measured seconds per stage over the last ``runs`` finished runs on the same panels.

    Each run's times are rescaled by ``estimate(max_candidates)`` now versus then, so a
    changed ``max_candidates`` still sizes the bar. The median keeps a run that reused
    (skipped) a stage from shrinking that stage.
    """
    uniqueness = panel_key.get("uniqueness") or {}
    panels = (uniqueness.get("targets_sha256"), uniqueness.get("neighbors_sha256"))
    now = estimate(int((panel_key.get("design") or {}).get("max_candidates") or 100))
    pattern = re.compile(rf"^run_(\d+)_{re.escape(slug)}(_\d+)?$")
    candidates = sorted(
        (int(found[1]), path) for path in (archive_dir.iterdir() if archive_dir.is_dir() else [])
        if path.is_dir() and (found := pattern.match(path.name))
    )
    samples: dict[str, list[float]] = {}
    used = 0
    for _, path in reversed(candidates):
        key = (load_panel_fingerprint(path) or {}).get("key") or {}
        then_uniqueness = key.get("uniqueness") or {}
        if (then_uniqueness.get("targets_sha256"), then_uniqueness.get("neighbors_sha256")) != panels:
            continue
        timings = read_stage_timings(path)
        if not timings:
            continue
        then = estimate(int((key.get("design") or {}).get("max_candidates") or 100))
        for stage, seconds in timings.items():
            scale = now[stage] / then[stage] if stage in now and then.get(stage) else 1.0
            samples.setdefault(stage, []).append(seconds * scale)
        used += 1
        if used >= runs:
            break
    return {stage: float(sorted(values)[len(values) // 2]) for stage, values in samples.items()}


def planned_stage_seconds(
    estimate: dict[str, float],
    history: dict[str, float],
    *,
    reuse: str | None = None,
) -> dict[str, float]:
    """Seconds per stage for sizing the bar: measured history first, estimates otherwise."""
    planned = {stage: max(0.5, history.get(stage, seconds)) for stage, seconds in estimate.items()}
    for stage in _REUSED_STAGES.get(reuse or "", ()):
        planned[stage] = 1.0
    return planned


def primer_oligo_records(
    primers: Sequence[PrimerSet],
    *,
    include_probe: bool = True,
) -> list[FastaRecord]:
    """One FASTA record per forward/reverse/(optional probe) oligo."""
    records: list[FastaRecord] = []
    for primer in primers:
        records.append(FastaRecord(
            f"{primer.candidate_id}|left",
            f"{primer.candidate_id}|left",
            primer.left,
        ))
        records.append(FastaRecord(
            f"{primer.candidate_id}|right",
            f"{primer.candidate_id}|right",
            primer.right,
        ))
        if include_probe and primer.internal:
            records.append(FastaRecord(
                f"{primer.candidate_id}|probe",
                f"{primer.candidate_id}|probe",
                primer.internal,
            ))
    return records


def label_seqkit_hits(rows: Sequence[dict], strains: dict[str, str]) -> None:
    """Name missed target strains on passing rows. Failing rows keep neighbor species."""
    for row in rows:
        missing = [
            accession.strip()
            for accession in str(row.get("region_missing_targets") or "").split(";")
            if accession.strip()
        ]
        labeled: list[str] = []
        for accession in missing:
            bare = accession.split(" (", 1)[0]
            strain = strains.get(bare)
            labeled.append(f"{bare} ({strain})" if strain else bare)
        row["region_missing_targets"] = "; ".join(labeled)
        text = str(row.get("seqkit_hit_species") or "")
        if row.get("pass"):
            row["seqkit_hit_species"] = with_missing_strains(text, strains) if text else ""
            continue
        marker = "neighbors:"
        index = text.find(marker)
        row["seqkit_hit_species"] = text[index:].strip() if index >= 0 else ""


def pair_blast_off_targets(
    hits: Iterable[BlastHit],
) -> tuple[dict[str, int], dict[str, dict[str, int]], dict[str, dict[str, int]]]:
    """Qualifying oligo hits summed per primer pair: ``(counts, species, probe_only_species)``.

    A probe gives no signal without an amplicon, so a probe hit only counts on a subject
    sequence that one of the same pair's primers also hits; the rest are returned apart.
    """
    hits = list(hits)
    primer_subjects: dict[str, set[str]] = {}
    for hit in hits:
        candidate_id, _, oligo = hit.query_id.partition("|")
        if oligo != "probe":
            primer_subjects.setdefault(candidate_id, set()).add(hit.subject_id)
    counts: dict[str, int] = {}
    species: dict[str, dict[str, int]] = {}
    probe_only: dict[str, dict[str, int]] = {}
    for hit in hits:
        candidate_id, _, oligo = hit.query_id.partition("|")
        name = species_from_title(hit.subject_title) or UNKNOWN_SPECIES
        if oligo == "probe" and hit.subject_id not in primer_subjects.get(candidate_id, ()):
            per_pair = probe_only.setdefault(candidate_id, {})
        else:
            counts[candidate_id] = counts.get(candidate_id, 0) + 1
            per_pair = species.setdefault(candidate_id, {})
        per_pair[name] = per_pair.get(name, 0) + 1
    return counts, species, probe_only


def blast_primer_oligos(
    primers: Sequence[PrimerSet],
    databases: Sequence[str],
    output: Path,
    cfg: dict,
    *,
    on_progress=None,
    on_status=None,
    label: str = "db",
    task: str | None = None,
    evalue: float | None = None,
    min_identity: float | None = None,
    min_query_coverage: float | None = None,
    max_target_seqs: int | None = None,
    species_out: dict[str, dict[str, int]] | None = None,
    probe_only_out: dict[str, dict[str, int]] | None = None,
) -> dict[str, int]:
    """blastn-short each primer oligo against configured DBs; sum hits per pair.

    ``species_out``, when given, is filled with ``candidate_id -> {species: hits}``, and
    ``probe_only_out`` with the probe hits left uncounted (see ``pair_blast_off_targets``).
    """
    if not primers:
        return {}
    blast_cfg = cfg.get("blast", {})
    resources = cfg.get("resources", {})
    include_probe = bool(blast_cfg.get("include_probe", True))
    query_records = primer_oligo_records(primers, include_probe=include_probe)
    query_lengths = {record.id: len(record.sequence) for record in query_records}
    oligo_total = len(query_records)
    blast_unit_total = max(1, oligo_total * len(databases))

    # One BLAST job per worker. A missing worker count uses one job per processor.
    configured_blast_workers = worker_count(resources, "blast_workers", "workers")
    parallel_jobs = max(1, min(configured_blast_workers, blast_unit_total))
    threads_total = worker_count(resources, "threads")
    threads_per_job = max(1, threads_total // parallel_jobs)
    if parallel_jobs <= 1:
        chunk_count = 1
    else:
        chunk_count = max(parallel_jobs, min(parallel_jobs * 4, oligo_total, 16))
    chunk_size = max(1, (oligo_total + chunk_count - 1) // chunk_count)
    chunks = [
        query_records[index:index + chunk_size]
        for index in range(0, oligo_total, chunk_size)
    ]

    blast_task = task or blast_cfg.get("task", "blastn-short")
    max_target_seqs = int(
        max_target_seqs if max_target_seqs is not None
        else blast_cfg.get("max_target_seqs", 10)
    )
    evalue = float(evalue if evalue is not None else blast_cfg.get("evalue", 0.001))
    min_identity = float(
        min_identity if min_identity is not None else blast_cfg.get("min_identity", 80)
    )
    min_query_coverage = float(
        min_query_coverage if min_query_coverage is not None
        else blast_cfg.get("min_query_coverage", 0.7)
    )
    safe_label = re.sub(r"[^A-Za-z0-9._-]+", "_", label).strip("._-") or "db"

    blast_query_dir = output / "blast_queries"
    blast_query_dir.mkdir(parents=True, exist_ok=True)
    blast_result_dir = output / "blast_results"
    blast_result_dir.mkdir(parents=True, exist_ok=True)

    def _blast_one_chunk(
        database_number: int,
        database: str,
        chunk_number: int,
        chunk: list[FastaRecord],
    ) -> tuple[int, list[BlastHit]]:
        chunk_query = (
            blast_query_dir
            / f"blast_query_{safe_label}_db{database_number}_chunk{chunk_number}.fasta"
        )
        blast_output = (
            blast_result_dir
            / f"blast_{safe_label}_db{database_number}_chunk{chunk_number}.tsv"
        )
        write_fasta(chunk, chunk_query)
        blastn_short(
            chunk_query,
            database,
            blast_output,
            threads_per_job,
            evalue,
            min_identity,
            task=blast_task,
            max_target_seqs=max_target_seqs,
        )
        hits = parse_blast_tabular(blast_output, query_lengths)
        return len(chunk), qualifying_blast_hits(hits, min_identity, min_query_coverage, evalue)

    jobs: list[tuple[int, str, int, list[FastaRecord]]] = [
        (database_number, database, chunk_number, chunk)
        for database_number, database in enumerate(databases, 1)
        for chunk_number, chunk in enumerate(chunks, 1)
    ]

    blast_results = run_adaptive_pool(
        jobs,
        lambda job: _blast_one_chunk(*job),
        max_workers=parallel_jobs,
        on_progress=on_progress,
        progress_total=blast_unit_total,
        progress_units=lambda result: result[0],
    )

    pair_counts, pair_species, probe_only = pair_blast_off_targets(
        hit for _units_done, chunk_hits in blast_results for hit in chunk_hits
    )
    if species_out is not None:
        species_out.update(pair_species)
    if probe_only_out is not None:
        probe_only_out.update(probe_only)
    for primer in primers:
        pair_counts.setdefault(primer.candidate_id, 0)
    return pair_counts


def run_configured(cfg: dict, config_path: Path | None = None) -> dict:
    output = Path(cfg["output_prefix"]).expanduser().resolve()

    def _on_term(signum, frame):
        del signum, frame
        note_stopped(output)
        signal.signal(signal.SIGTERM, signal.SIG_DFL)
        os.kill(os.getpid(), signal.SIGTERM)

    previous = signal.signal(signal.SIGTERM, _on_term)
    try:
        return _run_configured_impl(cfg, config_path)
    finally:
        signal.signal(signal.SIGTERM, previous)
        disable_tool_output_log()
        try:
            remove_run_indexes(cfg)
        except OSError:
            pass


def _run_configured_impl(cfg: dict, config_path: Path | None = None) -> dict:
    output = Path(cfg["output_prefix"]).expanduser().resolve()
    archive_dir = Path(
        cfg.get("archive_dir") or (output.parent / "archive")
    ).expanduser().resolve()
    slug = archive_slug(cfg, output)

    # Resolve panels before archiving so identical FASTA content can reuse
    # M.U.P. → GenMap → Primer3 → SeqKit and resume at BLAST.
    cleanup_temp_dirs()
    cache_dir = ncbi_download_dir(cfg)
    cache_dir.mkdir(parents=True, exist_ok=True)
    targets = panel_inputs(cfg["targets"], cache_dir, "targets")
    neighbors = panel_inputs(cfg["neighbors"], cache_dir, "neighbors")
    adopted = remember_downloaded_panels(cfg, config_path, cache_dir)
    if adopted and ui_events_enabled():
        write_ui_event({
            "panel_folders": adopted,
            "step_frac": 0,
            "stage_index": 0,
            "stage_total": 1,
            "stage": "Download",
        })
    for key, shown in adopted.items():
        logging.info("NCBI %s genomes are in %s. That folder is now the panel.", key, shown)
    identity = run_identity_check(targets, neighbors, cfg, cache_dir)
    # SeqKit scoring panels: NCBI ANI species when the identity check is on.
    score_targets = identity.targets if identity is not None else list(targets)
    score_neighbors = identity.neighbors if identity is not None else list(neighbors)
    if not score_targets:
        raise PipelineError(
            "The identity check removed every target genome.",
            "Check the species name and the minimum ANI, or turn the identity check off if these files are already the right species.",
        )
    max_scored_contigs = cfg["filters"].get("max_scored_target_contigs")
    score_targets, fragmented_targets = split_fragmented_targets(score_targets, max_scored_contigs)
    if not score_targets:
        raise PipelineError(
            f"Every target genome has more than {max_scored_contigs} contigs, so none can be scored.",
            "Raise filters.max_scored_target_contigs, or replace the draft assemblies with genomes in fewer pieces.",
        )
    from .training_pool import pull_training_pool
    pool_message = pull_training_pool(cfg)
    if pool_message:
        print(pool_message, flush=True)
    guppy_bundle, guppy_ready_message = prepare_guppy(cfg)
    if guppy_ready_message:
        print(guppy_ready_message, flush=True)
    panel_key = build_panel_reuse_key(targets, neighbors, cfg, identity)

    reuse_enabled = bool(cfg.get("reuse_unchanged_panels", True))
    reuse_bytes = 0
    if reuse_enabled and output.exists():
        reuse_bytes = reuse_snapshot_bytes(
            output, (*_PANEL_CACHE_NAMES, *_UPSTREAM_CACHE_NAMES),
        )
    ensure_run_disk_space(
        cfg,
        output=output,
        panel_size=panel_bytes([*targets, *neighbors]),
        reuse_bytes=reuse_bytes,
    )
    panel_snapshot = None
    if reuse_enabled and output.exists():
        panel_snapshot = snapshot_panel_cache(output, panel_key)

    try:
        archived = archive_existing_output(output, archive_dir, slug)
    except Exception:
        cleanup_panel_cache_snapshot(panel_snapshot)
        raise

    # --- BEGIN AGENT-ADDED CODE (progress bar + stage logging wrapper) ---
    stages = [
        "stage panels",
        "MUP",
        "coordinate recovery",
        "MUP conservation",
        "GenMap",
        "k-mer evidence",
        "filter and rank",
        "Primer3",
        "SeqKit",
        "BLAST",
        "reports",
    ]
    resources = cfg.get("resources", {})
    max_candidates = int(resources.get("max_candidates", 100))
    workers = worker_count(resources, "workers", "blast_workers")
    cores = processor_count()
    # Share of the machine the plan assumes is busy. A live sample stretches
    # the countdown when the run is getting less CPU than that.
    expected_cpu = 100.0 * workers / max(1, cores)
    mode = seqkit_mode(resources)
    planned_reuse = None
    if panel_snapshot is not None:
        planned_reuse = next(
            (kind for kind in ("upstream", "genmap", "uniqueness") if panel_snapshot.get(f"reuse_{kind}")),
            None,
        )
    target_bytes = sum(path.stat().st_size for path in targets)
    neighbor_bytes = sum(path.stat().st_size for path in neighbors)
    genmap_bytes, target_index_bytes = forecast_genmap_bytes(cfg, targets, neighbors, identity)

    blast_on = bool((cfg.get("blast") or {}).get("enabled", True))
    genmap_on = bool((cfg.get("mappability") or {}).get("enabled", True))

    def estimate_for(candidates: int) -> dict[str, float]:
        return estimate_stage_seconds(
            n_targets=len(targets),
            n_neighbors=len(neighbors),
            max_candidates=candidates,
            workers=workers,
            seqkit_mode=mode,
            target_bytes=target_bytes,
            neighbor_bytes=neighbor_bytes,
            genmap_bytes=genmap_bytes,
            target_index_bytes=target_index_bytes,
            seqkit_targets=len(score_targets),
            seqkit_neighbors=len(score_neighbors),
            blast=blast_on,
            genmap=genmap_on,
        )

    stage_history = historical_stage_seconds(archive_dir, slug, panel_key, estimate_for)
    stage_seconds = planned_stage_seconds(
        estimate_for(max_candidates), stage_history, reuse=planned_reuse,
    )
    seqkit_jobs_full = estimate_seqkit_jobs(
        len(score_targets), len(score_neighbors), n_primers=max_candidates, mode=mode,
    )
    seqkit_jobs_mid = estimate_seqkit_jobs_expected(
        len(score_targets), len(score_neighbors), n_primers=max_candidates, mode=mode,
    )
    # StickyLoadingBar renormalizes weights to sum=1.
    stage_weights = [stage_seconds[name] for name in stages]
    eta_minutes = sum(stage_seconds.values()) / 60.0

    def mark_quit_incomplete() -> None:
        write_run_status(output, "incomplete", reason="quit")

    with StickyLoadingBar(
        len(stages),
        prefix="Pipeline:",
        suffix="Complete",
        stage_weights=stage_weights,
        stage_names=stages,
        expected_cpu=expected_cpu,
        on_quit=mark_quit_incomplete,
        on_event=write_ui_event if ui_events_enabled() else None,
    ) as bar:
    # --- END AGENT-ADDED CODE ---
        def note_regions(count: int, source: str) -> None:
            """Point Primer3, SeqKit, and BLAST at the region count M.U.P. just reported."""
            revised = estimate_stage_seconds(
                n_targets=len(targets),
                n_neighbors=len(neighbors),
                max_candidates=max_candidates,
                workers=workers,
                seqkit_mode=mode,
                target_bytes=target_bytes,
                neighbor_bytes=neighbor_bytes,
                genmap_bytes=genmap_bytes,
                target_index_bytes=target_index_bytes,
                seqkit_targets=len(score_targets),
                seqkit_neighbors=len(score_neighbors),
                region_count=count,
                blast=blast_on,
                genmap=genmap_on,
            )
            updates = {
                name: seconds
                for name, seconds in apply_region_count(
                    stage_seconds, stage_history, revised,
                    region_count=count, max_candidates=max_candidates,
                ).items()
                if abs(float(seconds) - float(stage_seconds.get(name, 0.0))) > 1.0
            }
            if not updates:
                return
            stage_seconds.update(updates)
            bar.revise_stage_seconds(updates)
            genmap_note = (
                "GenMap is off"
                if not genmap_on
                else (
                    f"GenMap stays ~{format_duration(stage_seconds['GenMap'])} "
                    "from the indexed sequence"
                )
            )
            bar.print(
                f"time left uses {count} {source}: "
                f"Primer3 ~{format_duration(stage_seconds['Primer3'])}, "
                f"SeqKit ~{format_duration(stage_seconds['SeqKit'])}. "
                f"{genmap_note}"
            )

        bar.print(
            f"panel size: {len(targets)} target"
            f"{'' if len(targets) == 1 else 's'} + {len(neighbors)} neighbor"
            f"{'' if len(neighbors) == 1 else 's'}"
        )
        if identity is not None:
            bar.print(identity.summary())
            for note in identity.notes:
                bar.print(f"  {note}")
            for genome in identity.locally_resolved:
                bar.print(
                    f"  local ANI: {genome.path.name} ({genome.folder}) scored as "
                    f"{genome.scored_as}: {genome.local_species} at {genome.local_ani:g}%"
                )
            for genome in identity.reclassified:
                bar.print(
                    f"  reclassified {genome.path.name}: {genome.folder} -> "
                    f"{genome.scored_as} ({genome.reason}"
                    + (f", {genome.ani:g}%)" if genome.ani is not None else ")")
                )
            for genome in identity.excluded:
                bar.print(f"  excluded {genome.path.name} ({genome.folder}): {genome.reason}")
        if fragmented_targets:
            bar.print(
                f"SeqKit scores {len(score_targets)} target(s); {len(fragmented_targets)} draft(s) "
                f"in more than {max_scored_contigs} contigs are not scored for hits/misses "
                "(M.U.P. presence still uses them)"
            )
        if mode == "per_assembly":
            bar.print(
                f"SeqKit budget (every pair of up to {max_candidates} regions on every assembly): "
                f"{seqkit_jobs_full:,} locate runs, one per assembly @ workers={workers}"
            )
        else:
            bar.print(
                f"SeqKit budget (up to {max_candidates} regions, one pair each unless it fails; every target): "
                f"~{seqkit_jobs_mid:,} expected jobs "
                f"(≤{seqkit_jobs_full:,} if every pair reaches neighbors) @ workers={workers}"
            )
        if genmap_on:
            bar.print(
                f"weighted runtime hint: ~{eta_minutes:.0f} min "
                + (
                    f"(stage times from the last finished {slug} runs) "
                    if stage_history else "(estimated; no finished run to time from yet) "
                )
                + f"({(target_bytes + neighbor_bytes) / 1e6:.0f} MB, "
                + f"{len(targets) + len(neighbors)} genomes, {workers} workers; "
                + "GenMap uses 1 reference target + neighbors"
                + (
                    f" (up to {int(cfg['mappability'].get('neighbor_index_genomes_per_species') or 0)}"
                    " per species)"
                    if int(cfg["mappability"].get("neighbor_index_genomes_per_species") or 0) > 0 else ""
                )
                + (
                    f", plus a {int(cfg['mappability'].get('target_index_genomes') or 0)}-target index"
                    if int(cfg["mappability"].get("target_index_genomes") or 0) > 1 else ""
                )
                + ")"
            )
        else:
            panel_mb = (target_bytes + neighbor_bytes) / 1e6
            bar.print(
                f"weighted runtime hint: ~{eta_minutes:.0f} min "
                + (
                    f"(stage times from the last finished {slug} runs) "
                    if stage_history else "(estimated; no finished run to time from yet) "
                )
                + f"({panel_mb:.0f} MB, {len(targets) + len(neighbors)} genomes, "
                + f"{workers} workers, GenMap off)"
            )
        if archived is not None:
            # --- BEGIN AGENT-ADDED CODE ---
            bar.print(f"archived previous run -> {archived}")
            # --- END AGENT-ADDED CODE ---
        output.mkdir(parents=True, exist_ok=True)
        write_run_status(output, "running")

        reused_uniqueness = False
        reused_genmap = False
        reused_upstream = False
        if panel_snapshot is not None:
            try:
                plan = restore_panel_cache(panel_snapshot, output)
                reused_uniqueness = plan.reuse_uniqueness
                reused_genmap = plan.reuse_genmap
                reused_upstream = plan.reuse_upstream
            finally:
                cleanup_panel_cache_snapshot(panel_snapshot)
                panel_snapshot = None
            if reused_uniqueness or reused_genmap or reused_upstream:
                parts = []
                if reused_upstream:
                    parts.append("M.U.P.→SeqKit (resume at BLAST)")
                else:
                    if reused_uniqueness:
                        parts.append("M.U.P.")
                    if reused_genmap:
                        parts.append("GenMap")
                bar.print(
                    "reusing unchanged target/neighbor panels for "
                    + " + ".join(parts)
                )

        if cfg.get("show_tool_output"):
            tool_log = enable_tool_output_log(output / tool_output_log_name())
            terminal_status = open_tool_output_terminal(tool_log)
            if terminal_status == "opened":
                bar.print(f"opened live tool-output window for {tool_log}")
            else:
                bar.print(f"could not open Terminal.app window; live-tail manually:")
                bar.print(f"  tail -n +1 -F {tool_log}")

        # --- BEGIN AGENT-ADDED CODE ---
        bar.print("staging target and neighbor panels")
        bar.update(status="stage panels")
        bar.enable_soft_creep()
        # --- END AGENT-ADDED CODE ---
        try:
            validate_unique_headers([*targets, *neighbors])
            target_dir, neighbor_dir = output / "targets", output / "neighbors"
            stage_panel(targets, target_dir)
            stage_panel(neighbors, neighbor_dir)

            blast_cfg = cfg.get("blast", {})
            blast_enabled = bool(blast_cfg.get("enabled", True))
            blast_databases = [
                value for value in (blast_cfg.get("neighbor_db"), blast_cfg.get("broader_db")) if value
            ]
            if blast_enabled and blast_databases:
                bar.print("checking BLAST DBs for target/neighbor duplicates")
                try:
                    assert_blast_dbs_exclude_panels(
                        blast_databases,
                        targets,
                        neighbors,
                        dump_dir=output / "blast_db_check",
                    )
                except RuntimeError as exc:
                    raise PipelineError(
                        str(exc).strip(),
                        "The BLAST database contains sequences that are also in this panel. "
                        "Rebuild the database without those genomes, or turn BLAST off.",
                    ) from exc
            elif not blast_enabled:
                bar.print("BLAST disabled (blast.enabled=false); skipping DB overlap check")
        finally:
            bar.disable_soft_creep()

        # --- BEGIN AGENT-ADDED CODE ---
        bar.advance(status="stage panels")
        # --- END AGENT-ADDED CODE ---

        filters = cfg["filters"]
        primer_config = primer_args(cfg)
        uniqueness_cfg = cfg.get("uniqueness") or {}
        uniqueness_method = str(uniqueness_cfg.get("method") or "kmer").strip().lower()
        if uniqueness_method not in {"kmer", "mup"}:
            raise PipelineError(
                f"The uniqueness method is {uniqueness_method!r}, which this program does not run.",
                "Set uniqueness.method to kmer.",
            )
        # Full target panel; coordinates walked on coordinate_reference.
        mup_target_paths = list(targets)
        configured_rep = cfg.get("coordinate_reference") or None
        if configured_rep:
            rep_name = Path(configured_rep).name
            map_reference = next(
                (path for path in mup_target_paths if path.name == rep_name),
                None,
            )
            if map_reference is None:
                map_reference = next(
                    (path for path in targets if path.name == rep_name),
                    None,
                )
            if map_reference is None:
                raise PipelineError(
                    f"The coordinate reference {rep_name} is not in the target folder.",
                    "Set Coordinate reference to the file name of one genome in the target folder, "
                    "or leave it blank to use the longest target.",
                )
        else:
            map_reference = pick_annotation_reference(mup_target_paths)
        upstream = None
        if reused_upstream:
            upstream = load_upstream_checkpoint(output)
            if upstream is None:
                bar.print("upstream checkpoint missing/unreadable; rerunning M.U.P.→SeqKit")
                reused_upstream = False

        selection: dict = {}
        if reused_upstream and upstream is not None:
            markers = upstream["markers"]
            filtered_markers = upstream["filtered_markers"]
            primers = upstream["primers"]
            tests = upstream["tests"]
            kmer_rows = upstream["kmer_rows"]
            selection = upstream["selection"]
            rows = evaluate(
                primers, tests, score_targets, score_neighbors, primer_config,
                species_by_assembly=panel_species(score_neighbors, identity),
            )
            write_panel_fingerprint(
                output,
                panel_key,
                reused_uniqueness=True,
                reused_genmap=True,
                reused_upstream=True,
            )
            for stage_name in (
                "MUP",
                "coordinate recovery",
                "MUP conservation",
                "GenMap",
                "k-mer evidence",
                "filter and rank",
                "Primer3",
                "SeqKit",
            ):
                bar.print(f"skipped {stage_name} (unchanged panels; resuming at BLAST)")
                bar.advance(status=stage_name)
            bar.print(
                f"restored {len(primers)} primer pair(s) and {len(tests)} SeqKit test(s) "
                "from prior run"
            )
            write_upstream_checkpoint(
                output,
                markers=markers,
                filtered_markers=filtered_markers,
                primers=primers,
                tests=tests,
                kmer_rows=kmer_rows,
                selection=selection,
            )
            if not (output / "presence_matrix.tsv").is_file():
                write_presence_matrix(tests, output)
        else:
            bar.print(
                "running M.U.P. (Marker Uniquity Probability) "
                f"(k={int(uniqueness_cfg.get('k', 31))}, "
                f"min_target_fraction={float(uniqueness_cfg.get('min_target_fraction', 0.95))})"
            )
            bar.update(status="MUP")
            if (
                reused_uniqueness
                and _unique_regions_usable(output / "unique_regions.fasta")
                and (output / CONSERVATION_FILE).is_file()
            ):
                bar.print(
                    "skipped M.U.P. (identical target/neighbor FASTA content)"
                )
                unique = output / "unique_regions.fasta"
            else:
                reused_uniqueness = False

                def kmer_progress(done: int, total: int) -> None:
                    bar.set_subprogress(done, max(1, total))
                    bar.set_item_progress(done, total, label="MUP")

                bar.begin_subprogress(status="MUP")
                resources = cfg.get("resources", {})
                min_region_length = int(
                    uniqueness_cfg.get("min_region_length")
                    or filters.get("min_length")
                    or 100
                )
                neighbor_fastas = [
                    path for path in sorted(neighbor_dir.iterdir())
                    if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}
                ]
                unique = run_kmer_uniqueness(
                    mup_target_paths,
                    neighbor_fastas or neighbors,
                    output,
                    k=int(uniqueness_cfg.get("k", 31)),
                    min_target_fraction=float(
                        uniqueness_cfg.get("min_target_fraction", 0.95)
                    ),
                    min_region_length=min_region_length,
                    max_gap=int(uniqueness_cfg.get("max_gap", 0)),
                    representative=map_reference.name,
                    workers=worker_count(resources, "workers", "blast_workers"),
                    on_status=bar.print,
                    on_progress=kmer_progress,
                )
                bar.clear_item_progress()
                bar.end_subprogress(status="MUP")
            # Fingerprint as soon as MUP artifacts are valid so a later crash
            # (GenMap / SeqKit / …) still allows uniqueness reuse next run.
            write_panel_fingerprint(
                output,
                panel_key,
                reused_uniqueness=reused_uniqueness,
                reused_genmap=False,
                reused_upstream=False,
            )
            bar.advance(status="MUP")

            bar.print("recovering marker coordinates")
            bar.update(status="coordinate recovery")
            bar.enable_soft_creep()
            try:
                preferred_contigs: set[str] = set()
                if _unique_regions_usable(unique):
                    for record in read_fasta(unique):
                        contig, _, _ = parse_unique_region_header(record.description)
                        if contig:
                            preferred_contigs.add(contig)
                if preferred_contigs:
                    map_reference = pick_annotation_reference(
                        mup_target_paths,
                        preferred_contigs=preferred_contigs,
                    )
                bar.print(
                    f"annotation / coordinate reference: {map_reference.name} "
                    f"(1 of {len(targets)} target"
                    f"{'' if len(targets) == 1 else 's'})"
                )
                target_records = list(read_fasta(map_reference))
                markers = parse_unique_regions(
                    unique, target_records,
                    genome_name=cfg.get("marker_type", "unknown"),
                )
            finally:
                bar.disable_soft_creep()
            bar.advance(status="coordinate recovery")
            bar.print(f"recovered {len(markers)} M.U.P. marker(s)")
            note_regions(len(markers), "M.U.P. region(s)")

            bar.update(status="MUP conservation")
            conservation = ConservationTrack.load(output / CONSERVATION_FILE)
            annotate_marker_conservation(markers, conservation, on_status=bar.print)
            bar.advance(status="MUP conservation")

            if not genmap_on:
                bar.print(
                    "GenMap disabled (mappability.enabled=false); "
                    "mappability is not scored and does not filter regions"
                )
                for marker in markers:
                    marker.kmer_mappability_score = None
                    if "genmap_disabled" not in marker.notes:
                        marker.notes.append("genmap_disabled")
                kmer_rows = []
                bar.advance(status="GenMap")
                bar.advance(status="k-mer evidence")
            else:
                bar.print("computing GenMap mappability")
                bar.begin_subprogress(status="GenMap")
                mappability_cfg = cfg["mappability"]
                index = Path(mappability_cfg["index"]).expanduser()
                map_input_dir = output / "mappability_panel"
                map_sources = mappability_cfg.get("panel", [])

                if map_sources:
                    map_paths = []
                    for number, source in enumerate(map_sources, 1):
                        map_paths.extend(panel_inputs(source, cache_dir, f"mappability_{number}"))
                else:
                    map_neighbors = list(neighbors)
                    per_species = int(mappability_cfg.get("neighbor_index_genomes_per_species") or 0)
                    if per_species > 0:
                        # Same-species strains share near-matches, so a few per species keep the
                        # index under GenMap's 2 GB fast mode; SeqKit still checks every neighbor.
                        species = neighbor_species(neighbors, identity)
                        map_neighbors = pick_neighbor_genmap_panel(neighbors, species, per_species)
                        bar.print(
                            f"GenMap neighbor cap: {len(map_neighbors)} of {len(neighbors)} neighbor(s) "
                            f"(up to {per_species} per species across "
                            f"{len(set(species.values()))} species group(s))"
                        )
                    if len(targets) > 1:
                        # Multi-target: index the annotation reference + neighbors only.
                        map_paths = [map_reference, *map_neighbors]
                        bar.print(
                            f"GenMap panel: annotation reference + {len(map_neighbors)} neighbor(s) "
                            f"(skipped {len(targets) - 1} additional target assembly(ies))"
                        )
                    else:
                        map_paths = [*targets, *map_neighbors]

                validate_unique_headers(map_paths)
                if not (reused_genmap and map_input_dir.is_dir()):
                    if map_input_dir.exists():
                        shutil.rmtree(map_input_dir)
                    stage_panel(map_paths, map_input_dir)

                # Markers are scored only on the annotation reference, so ask GenMap
                # for that genome's track alone (neighbors stay in the index and still
                # count toward mappability). Custom panels without the reference keep
                # the full per-genome output.
                selection_reference = (
                    map_reference.name
                    if map_reference is not None
                    and any(path.name == map_reference.name for path in map_paths)
                    else None
                )
                expected_bedgraphs = 1 if selection_reference else len(map_paths)

                target_index_genomes = int(mappability_cfg.get("target_index_genomes") or 0)
                use_target_index = bool(
                    target_index_genomes > 1
                    and not map_sources
                    and len(targets) > 1
                    and map_reference is not None
                    and selection_reference
                )
                genmap_progress = GenMapProgress(bar, target_index=use_target_index)
                genmap_progress.finish("stage")

                map_dir = output / "mappability"
                if reused_genmap:
                    map_files = list(map_dir.rglob("*.bedgraph")) + list(map_dir.rglob("*.bedGraph"))
                    complete = (
                        _genmap_cache_complete(output, expected=expected_bedgraphs)
                        and _genmap_complete_marker(output).is_file()
                    )
                    cached_selection = _read_genmap_complete_marker(output).get("selection_reference")
                    if cached_selection and cached_selection != selection_reference:
                        complete = False
                    if not map_files or not complete:
                        reused_genmap = False
                        bar.print(
                            f"incomplete GenMap cache "
                            f"({len(map_files)} bedGraph(s) for {expected_bedgraphs} expected); "
                            "rebuilding"
                        )
                    else:
                        bar.print("skipped GenMap map (identical target/neighbor FASTA content)")
                        genmap_progress.finish("map", status="GenMap (cached)")

                if not reused_genmap:
                    # Index is panel-specific; rebuild whenever GenMap is not reused so a
                    # multi-target reference panel never inherits a stale single-target index.
                    if index.exists():
                        if index.is_dir():
                            shutil.rmtree(index)
                        else:
                            index.unlink()
                    index.parent.mkdir(parents=True, exist_ok=True)
                    index_seconds = genmap_index_seconds(map_paths)
                    bar.print(
                        f"building GenMap index (verbose; typically ~{index_seconds / 60:.0f} min "
                        "for this panel size, with no progress output of its own)"
                    )
                    genmap_log = genmap_progress.genmap_log(
                        "index", "map", index_seconds, per_file=not selection_reference,
                    )
                    genmap_index(map_input_dir, index, log=genmap_log)

                    if map_dir.exists():
                        shutil.rmtree(map_dir)
                    map_dir.mkdir(parents=True, exist_ok=True)
                    selection_bed = None
                    if selection_reference:
                        selection_bed = write_genmap_reference_selection(
                            map_input_dir / selection_reference,
                            output / "genmap_selection.bed",
                        )
                        bar.print(
                            f"running GenMap map on {selection_reference} only "
                            f"(index includes all {len(map_paths)} panel genome(s))"
                        )
                    else:
                        bar.print("running GenMap map (verbose)")
                    genmap_mappability(
                        index, map_dir,
                        mappability_cfg["k"],
                        mappability_cfg["e"],
                        worker_count(cfg.get("resources"), "threads"),
                        log=genmap_log,
                        selection=selection_bed,
                    )
                    map_files = list(map_dir.rglob("*.bedgraph")) + list(map_dir.rglob("*.bedGraph"))
                    if len(map_files) < expected_bedgraphs:
                        raise PipelineError(
                            f"GenMap wrote {len(map_files)} mappability file(s); {expected_bedgraphs} were expected.",
                            "The index is incomplete. Start the run again so GenMap rebuilds it. "
                            "If it fails again, check that genmap is installed and the index folder is writable.",
                        )
                    _mark_genmap_complete(
                        output,
                        n_bedgraphs=expected_bedgraphs,
                        n_inputs=len(map_paths),
                        selection_reference=selection_reference,
                    )

                write_panel_fingerprint(
                    output,
                    panel_key,
                    reused_uniqueness=reused_uniqueness,
                    reused_genmap=True,
                    reused_upstream=False,
                )

                scoring_files = select_genmap_bedgraphs_for_scoring(
                    map_files,
                    reference=map_reference,
                    marker_contigs=[
                        marker.contig for marker in markers if marker.contig
                    ],
                )
                if len(scoring_files) < len(map_files):
                    bar.print(
                        f"scoring bedGraphs: {len(scoring_files)} of {len(map_files)} "
                        f"(annotation reference / marker contigs; skipped "
                        f"{len(map_files) - len(scoring_files)} neighbor output(s))"
                    )
                bar.print(
                    f"loading GenMap bedGraph ({len(scoring_files)} file(s), "
                    f"workers={workers})"
                )

                def bedgraph_progress(done: int, total: int, path: Path) -> None:
                    genmap_progress.within("load", done, total, status="GenMap bedGraph")
                    if done == 1 or done == total or done % 10 == 0:
                        bar.print(f"bedGraph {done}/{total}: {path.name}")

                intervals = load_genmap_bedgraphs(
                    scoring_files,
                    workers=workers,
                    on_progress=bedgraph_progress,
                )
                bar.print(f"loaded {len(intervals)} GenMap interval(s)")

                if use_target_index:
                    # Second index of targets only: catches markers repeated within the
                    # species. A single-copy marker occurs once per indexed genome, so
                    # scale by the panel size; the marker keeps the lower of both scores.
                    target_panel = pick_target_genmap_panel(
                        targets, map_reference, target_index_genomes,
                    )
                    target_index = index.with_name(index.name + "_targets")
                    bar.print(
                        f"GenMap target index: {len(target_panel)} target(s) "
                        f"(reference + {len(target_panel) - 1} largest); "
                        f"score = {len(target_panel)} / occurrences, capped at 1"
                    )
                    target_intervals, reused_target_genmap = target_genmap_intervals(
                        output, target_panel, map_reference, target_index,
                        k=mappability_cfg["k"],
                        e=mappability_cfg["e"],
                        threads=worker_count(cfg.get("resources"), "threads"),
                        reuse=reused_genmap,
                        log=genmap_progress.genmap_log(
                            "target_index", "target_map", genmap_index_seconds(target_panel),
                            per_file=False,
                        ),
                    )
                    genmap_progress.finish("target_map")
                    if reused_target_genmap:
                        bar.print("skipped GenMap target-index map (identical target panel)")
                    intervals = combine_genmap_min(
                        intervals, target_intervals, secondary_scale=len(target_panel),
                    )
                    bar.print(
                        f"combined GenMap tracks: {len(intervals)} interval(s) "
                        "(per-base minimum of neighbor and target-panel scores)"
                    )
                # Build once for marker scoring + k-mer evidence (same answers, much faster).
                genmap_index_data = build_genmap_interval_index(intervals)

                threshold = cfg["filters"].get("mappability_threshold", 0.0)
                total_markers = max(1, len(markers))
                bar.print(f"scoring mappability for {len(markers)} marker(s)")
                for marker_number, marker in enumerate(markers, 1):
                    if marker_number == 1 or marker_number == len(markers) or marker_number % 25 == 0:
                        bar.set_subprogress(
                            marker_number,
                            total_markers,
                            span_start=0.90,
                            span_end=1.0,
                        )
                    off_primary = any(
                        "coords_on_core_representative" in note for note in marker.notes
                    )
                    if off_primary:
                        # GenMap index is primary-only; leave score unset so the filter
                        # does not invent a perfect mappability pass.
                        marker.kmer_mappability_score = None
                        marker.notes.append("mappability_unavailable_off_primary")
                    else:
                        scores = aggregate_genmap_scores(
                            genmap_index_data, marker.contig,
                            marker.start_pos or 1,
                            marker.end_pos or marker.length_bp,
                            threshold,
                        )
                        marker.kmer_mappability_score = scores["mean"]
                    marker.k, marker.e = mappability_cfg["k"], mappability_cfg["e"]

                bar.end_subprogress(status="GenMap")
                bar.advance(status="GenMap")
                k = mappability_cfg["k"]
                total_kmers = sum(max(0, len(marker.sequence) - k + 1) for marker in markers)
                bar.print(
                    f"building k-mer mappability evidence for {total_kmers:,} k-mers"
                )
                bar.begin_subprogress(status="k-mer evidence")

                def kmer_progress(done: int, total: int) -> None:
                    bar.set_subprogress(done, max(1, total))

                kmer_rows = kmer_evidence(
                    markers, genmap_index_data, k, mappability_cfg["e"], threshold,
                    on_progress=kmer_progress,
                )
                bar.end_subprogress(status="k-mer evidence")
                bar.advance(status="k-mer evidence")
            # --- BEGIN AGENT-ADDED CODE (progress updates; continues through return) ---
            bar.print("filtering and ranking markers")
            bar.begin_subprogress(status="filter and rank")
            # --- END AGENT-ADDED CODE ---
            # Neighbor uniqueness comes from M.U.P.; broad-DB uniqueness is checked later
            # on designed primers (blastn-short), not on marker sequences.
            gc_min, gc_max = filters["gc_range"]
            filtered_markers = []
            for marker in markers:
                gc_value = marker.gc_content * 100 if gc_max > 1 else marker.gc_content
                accepted = (
                    filters["min_length"] <= marker.length_bp <= filters["max_length"]
                    and gc_min <= gc_value <= gc_max
                )
                if genmap_on and "mappability_threshold" in filters:
                    score = marker.kmer_mappability_score
                    if score is None:
                        # Keep marker only when GenMap score is intentionally unavailable.
                        accepted = accepted and any(
                            "mappability_unavailable_off_primary" in note
                            for note in marker.notes
                        )
                    else:
                        accepted = accepted and score >= filters["mappability_threshold"]
                if accepted:
                    filtered_markers.append(marker)
                else:
                    marker.notes.append("Excluded by configured marker filters")

            if not filtered_markers:
                if genmap_on:
                    raise PipelineError(
                        f"None of the {len(markers)} unique regions passed the length, GC, and mappability filters.",
                        "Widen the minimum and maximum length, widen the GC range, or lower the mappability threshold, "
                        "then start the run again.",
                    )
                raise PipelineError(
                    f"None of the {len(markers)} unique regions passed the length and GC filters.",
                    "Widen the minimum and maximum length or the GC range, then start the run again.",
                )

            ranked_markers = rank_markers(filtered_markers, cfg["scoring"])
            (output / "markers.json").write_text(
                json.dumps([marker.to_dict() for marker in markers], indent=2)
            )
            # --- BEGIN AGENT-ADDED CODE ---
            bar.end_subprogress(status="filter and rank")
            bar.advance(status="filter and rank")
            bar.print(f"{len(ranked_markers)}/{len(markers)} marker(s) passed filters")
            note_regions(len(ranked_markers), "region(s) passing filters")

            # Primer3 used to design every region and only then keep this many.
            # On a fungal genome that was about ten thousand regions and most of
            # a two-day run. Design the highest-scoring ones; the report cap is
            # the same number.
            design_markers = ranked_markers
            design_cap = max(1, int(primer_config.max_candidates))
            if len(ranked_markers) > design_cap:
                design_markers = ranked_markers[:design_cap]
                bar.print(
                    f"keeping the {design_cap} highest-scoring region(s) "
                    f"of {len(ranked_markers)} for Primer3"
                )

            # --- END AGENT-ADDED CODE ---
            filtered_fasta = output / "filtered_regions.fasta"
            # Without a probe the primers alone give specificity, so they stay in the region.
            flank = primer_config.template_flank if primer_config.assay == "qpcr" else 0
            templates = primer3_templates(
                design_markers, map_reference, flank,
                conservation=conservation,
                min_conservation=primer_config.min_site_conservation,
            )
            if virus_panel(cfg):
                # Virus isolates differ inside the species. This is the newer
                # Primer3 search: primer-length words that are in part of the
                # panel, plus a melt of words shared by every target. Large
                # bacterial and fungal genomes make that melt very long, so
                # those runs keep the older path.
                bar.print("finding shared primer sites")
                bar.begin_subprogress(status="shared sites")

                def site_progress(done: int, total: int) -> None:
                    bar.set_item_progress(done, total, label="genomes")
                    bar.set_subprogress(done, max(1, total), status="shared sites")

                def melt_progress(done: int, total: int) -> None:
                    bar.set_item_progress(done, total, label="oligos")
                    bar.set_subprogress(done, max(1, total), status="melting temperatures")

                site_track = build_shared_site_track(
                    map_reference, score_targets, score_neighbors,
                    site_length=SHARED_PRIMER_MIN_SIZE,
                    workers=workers,
                    on_status=bar.print,
                    on_progress=site_progress,
                )
                shared = shared_primer_templates(
                    site_track, map_reference,
                    product_min=int(primer_config.product_min),
                    product_max=int(primer_config.product_max),
                    primer_min_size=SHARED_PRIMER_MIN_SIZE,
                    primer_opt_size=int(primer_config.primer_opt_size),
                    primer_max_size=int(primer_config.primer_max_size),
                    primer_min_tm=SHARED_PRIMER_MIN_TM,
                    primer_opt_tm=float(primer_config.primer_opt_tm),
                    primer_max_tm=float(primer_config.primer_max_tm),
                    primer_min_gc=float(primer_config.primer_min_gc),
                    primer_max_gc=float(primer_config.primer_max_gc),
                    probe_min_size=int(primer_config.probe_min_size or 18),
                    limit=12,
                    on_progress=melt_progress,
                )
                if shared:
                    templates.extend(shared)
                    word = site_track.k if site_track is not None else int(primer_config.primer_min_size or 18)
                    bar.print(
                        f"Primer3 templates: {len(shared)} pair(s) on {word}-base words "
                        "present in every target"
                    )
                # A 30-base word can miss a real primer: the published wheat streak
                # mosaic virus pair is 20 bases, absent from every neighbor, and exact
                # in only part of the panel.
                primer_word = max(5, min(31, int(primer_config.primer_opt_size or 20)))
                panel_track = build_shared_site_track(
                    map_reference, score_targets, score_neighbors,
                    site_length=primer_word,
                    workers=workers,
                    on_status=bar.print,
                    on_progress=site_progress,
                )
                if panel_track is not None and panel_track.n_targets:
                    fraction = float((cfg.get("uniqueness") or {}).get("min_target_fraction", 0.5) or 0)
                    floor = shared_word_floor(panel_track.n_targets, fraction)
                    partial = shared_primer_templates(
                        panel_track, map_reference,
                        product_min=int(primer_config.product_min),
                        product_max=int(primer_config.product_max),
                        primer_min_size=primer_word,
                        primer_opt_size=int(primer_config.primer_opt_size),
                        primer_max_size=int(primer_config.primer_max_size),
                        primer_min_tm=float(primer_config.primer_min_tm),
                        primer_opt_tm=float(primer_config.primer_opt_tm),
                        primer_max_tm=float(primer_config.primer_max_tm),
                        primer_min_gc=float(primer_config.primer_min_gc),
                        primer_max_gc=float(primer_config.primer_max_gc),
                        probe_min_size=int(primer_config.probe_min_size or 18),
                        min_count=floor,
                        limit=12,
                        cold_pairs=True,
                        on_progress=melt_progress,
                    )
                    if partial:
                        templates.extend(partial)
                        bar.print(
                            f"Primer3 templates: {len(partial)} pair(s) on {primer_word}-base words "
                            f"in at least {floor} of {panel_track.n_targets} targets and in no neighbor"
                        )
                bar.clear_item_progress()
                bar.end_subprogress(status="shared sites")
            else:
                # Bacteria and fungi keep the conservation-track search. Without
                # a cap it melts every window of every conserved run, one oligotm
                # call at a time, and the bar stays at 0% until that finishes.
                bar.print("finding shared primer sites")
                bar.begin_subprogress(status="shared sites")

                def melt_progress(done: int, total: int) -> None:
                    bar.set_item_progress(done, total, label="oligos")
                    bar.set_subprogress(done, max(1, total), status="shared sites")

                shared = shared_primer_templates(
                    conservation, map_reference,
                    product_min=int(primer_config.product_min),
                    product_max=int(primer_config.product_max),
                    primer_min_size=int(primer_config.primer_min_size),
                    primer_opt_size=int(primer_config.primer_opt_size),
                    primer_max_size=int(primer_config.primer_max_size),
                    primer_min_tm=float(primer_config.primer_min_tm),
                    primer_opt_tm=float(primer_config.primer_opt_tm),
                    primer_max_tm=float(primer_config.primer_max_tm),
                    primer_min_gc=float(primer_config.primer_min_gc),
                    primer_max_gc=float(primer_config.primer_max_gc),
                    probe_min_size=int(primer_config.probe_min_size or 18),
                    limit=12,
                    on_progress=melt_progress,
                )
                bar.clear_item_progress()
                bar.end_subprogress(status="shared sites")
                if shared:
                    templates.extend(shared)
                    bar.print(
                        f"Primer3 templates: {len(shared)} pair(s) on words present in every target"
                    )
            write_fasta(templates, filtered_fasta)
            if flank > 0:
                flanked = sum("core=" in record.description for record in templates)
                bar.print(
                    f"Primer3 templates: {flanked}/{len(templates)} region(s) widened by "
                    f"{flank} bp per side; probe kept inside the unique region"
                )
            masked = sum("lowcons=" in record.description for record in templates)
            if masked:
                bar.print(
                    f"Primer3 templates: {masked}/{len(templates)} with bases kept free of oligos "
                    f"(in under {primer_config.min_site_conservation:.0%} of targets, "
                    "or covered by a word that occurs in a neighbor)"
                )
            guppy_cfg = cfg.get("guppy") or {}
            explore_regions = int(guppy_cfg.get("explore_regions") or 0)
            seed_value = guppy_cfg.get("explore_seed")
            explore_seed = (
                int(seed_value) if seed_value is not None
                else random.SystemRandom().randrange(2 ** 32)
            )

            penalty_slots = int(guppy_cfg.get("penalty_slots") or 0)
            novel_slots = int(guppy_cfg.get("novel_slots") or 0)

            def choose_regions(all_primers: list[PrimerSet]) -> list[PrimerSet]:
                all_primers = annotate_pair_conservation(all_primers, filtered_markers, conservation)
                scores: dict[str, float] = {}
                pair_novelty: dict[str, list[str]] = {}
                if guppy_bundle is not None:
                    from .guppy import ideals_from_config
                    ideals = ideals_from_config(cfg)
                    scores = guppy_pair_scores(all_primers, filtered_markers, guppy_bundle, ideals)
                    pair_novelty = guppy_pair_novelty(all_primers, filtered_markers, guppy_bundle, ideals)
                picked, selected_by = select_regions(
                    all_primers, primer_config.max_candidates,
                    pair_score=(lambda p: scores[p.candidate_id]) if scores else None,
                    penalty_slots=penalty_slots,
                    is_novel=lambda p: p.candidate_id in pair_novelty,
                    novel_slots=novel_slots,
                    explore=explore_regions, rng=random.Random(explore_seed),
                )
                # A word present in every target can have a worse Primer3 penalty
                # than a shorter, less shared oligo. Keep it so SeqKit still tests it.
                for template, group in group_by_region(all_primers).items():
                    if "|shared|" in template and template not in selected_by:
                        selected_by[template] = "penalty"
                        picked.extend(group)
                novelty = region_novelty(all_primers, pair_novelty)
                selection.update({
                    "selected_by": selected_by,
                    "guppy_scores": {
                        p.candidate_id: round(scores[p.candidate_id], 4) for p in picked
                    } if scores else {},
                    "novel_features": {t: novelty[t] for t in selected_by if t in novelty},
                    "explore_seed": explore_seed if explore_regions else None,
                })
                write_region_selection(output, all_primers, selected_by, scores, novelty)
                return picked

            def primer_progress(done: int, total: int) -> None:
                bar.set_item_progress(done, total, label="regions")
                bar.set_subprogress(done, max(1, total), status="Primer3")

            bar.clear_item_progress()
            bar.print("designing primers with Primer3")
            bar.begin_subprogress(status="Primer3")
            primers = run_primer3(
                filtered_fasta, output, primer_config,
                select=choose_regions, on_progress=primer_progress,
            )
            bar.clear_item_progress()
            methods = list((selection.get("selected_by") or {}).values())
            if guppy_bundle is not None or explore_regions:
                parts = [
                    f"{methods.count(method)} {SELECTION_LABELS[method]}"
                    for method in ("guppy", "penalty", "novel", "explore")
                    if methods.count(method)
                ]
                seed_note = f" (exploration seed {explore_seed})" if explore_regions else ""
                bar.print(
                    f"region selection: {', '.join(parts)}{seed_note}; see region_selection.tsv"
                )
            bar.set_subprogress(100, 100)
            # --- BEGIN AGENT-ADDED CODE ---
            bar.end_subprogress(status="Primer3")
            bar.advance(status="Primer3")
            bar.print(
                f"designed {len(primers)} primer pair(s) across "
                f"{len({primer.template_id for primer in primers})} region(s)"
            )
            # --- END AGENT-ADDED CODE ---

            bar.print(
                "testing primers with SeqKit "
                f"(panel: {len(score_targets)} target(s) + {len(score_neighbors)} neighbor(s)"
                f"{' after NCBI identity check' if identity is not None else ''}; "
                + (
                    f"all {len(primers)} pair(s) in one locate run per assembly)"
                    if primer_config.seqkit_mode == "per_assembly"
                    else "neighbors only for pairs with exact-match sensitivity ≥ "
                    f"{primer_config.min_target_sensitivity:g})"
                )
            )
            bar.begin_subprogress(status="SeqKit")
            progress_label = (
                "assemblies" if primer_config.seqkit_mode == "per_assembly" else "amplicons"
            )

            # Share of the SeqKit stage spent locating; the rest is writing its results
            # (measured: 46 of 62 min locating, 2 min presence matrix, 14 min checkpoint).
            locate_share, matrix_share = 0.75, 0.04
            seqkit_planned = stage_seconds["SeqKit"]

            def primer_test_progress(done: int, total: int) -> None:
                bar.set_subprogress(done, max(1, total), span_end=locate_share)
                bar.set_item_progress(done, max(1, total), label=progress_label)

            tests = test_primers(
                primers, score_targets, score_neighbors, output, primer_config,
                on_progress=primer_test_progress,
            )
            bar.clear_item_progress()
            bar.print(f"SeqKit done; writing presence_matrix.tsv ({len(tests):,} test(s))")
            bar.begin_timed_span(
                locate_share, locate_share + matrix_share, matrix_share * seqkit_planned,
                status="SeqKit: writing presence matrix",
            )
            write_presence_matrix(tests, output)
            rows = evaluate(
                primers, tests, score_targets, score_neighbors, primer_config,
                species_by_assembly=panel_species(score_neighbors, identity),
            )
            bar.print("saving upstream_checkpoint.json (lets a rerun resume at BLAST; large panels take minutes)")
            bar.begin_timed_span(
                locate_share + matrix_share, 1.0,
                (1.0 - locate_share - matrix_share) * seqkit_planned,
                status="SeqKit: saving checkpoint",
            )
            write_upstream_checkpoint(
                output,
                markers=markers,
                filtered_markers=filtered_markers,
                primers=primers,
                tests=tests,
                kmer_rows=kmer_rows,
                selection=selection,
            )
            bar.end_subprogress(status="SeqKit")
            bar.advance(status="SeqKit")
        apply_region_selection(rows, selection, primer_config.max_candidates)

        # Panel gate first: only primers that work on targets and miss neighbors
        # are worth blasting against the broad database.
        panel_passing = [row for row in rows if row.get("pass")]
        panel_failing = [row for row in rows if not row.get("pass")]
        primers_by_id = {primer.candidate_id: primer for primer in primers}
        primers_for_blast = [
            primers_by_id[row["candidate_id"]]
            for row in panel_passing
            if row["candidate_id"] in primers_by_id
        ]
        if panel_failing:
            bar.print(
                f"SeqKit gate: skipping BLAST for {len(panel_failing)}/{len(rows)} "
                "region(s) whose tested pair(s) all failed target/neighbor panel tests"
            )

        blast_cfg = cfg.get("blast", {})
        blast_enabled = bool(blast_cfg.get("enabled", True))
        max_blast_hits = filters.get("max_blast_hits")
        primer_blast_hits: dict[str, int] = {}
        primer_blast_species: dict[str, dict[str, int]] = {}
        probe_only_species: dict[str, dict[str, int]] = {}

        bar.begin_subprogress(status="BLAST")
        if not blast_enabled:
            bar.print("BLAST disabled (blast.enabled=false); skipping database oligo screen")
            bar.set_subprogress(100, 100)
        else:
            blast_databases = [
                value
                for value in (blast_cfg.get("neighbor_db"), blast_cfg.get("broader_db"))
                if value
            ]
            if not blast_databases:
                raise PipelineError(
                    "BLAST is turned on, but no database path is set.",
                    "Set blast.neighbor_db or blast.broader_db to a BLAST database, or turn BLAST off.",
                )

            def primer_blast_progress(done: int, total: int) -> None:
                bar.set_subprogress(done, max(1, total))

            blast_task = blast_cfg.get("task", "blastn-short")
            bar.print(
                f"BLAST: {len(primers_for_blast)}/{len(rows)} panel-passing pair(s), "
                f"task={blast_task}, db count={len(blast_databases)}"
            )
            primer_blast_hits = blast_primer_oligos(
                primers_for_blast, blast_databases, output, cfg,
                on_progress=primer_blast_progress,
                on_status=bar.print,
                species_out=primer_blast_species,
                probe_only_out=probe_only_species,
            )
        bar.end_subprogress(status="BLAST")
        bar.advance(status="BLAST")

        marker_by_id = {marker.marker_id: marker for marker in filtered_markers}

        for row in rows:
            candidate_id = row["candidate_id"]
            if not blast_enabled:
                blast_hits: int | None = None
                note = "BLAST disabled"
                existing = (row.get("notes") or "").strip()
                if note not in existing:
                    row["notes"] = f"{existing}; {note}".strip("; ") if existing else note
            elif candidate_id in primer_blast_hits:
                blast_hits = int(primer_blast_hits[candidate_id])
            elif row.get("pass"):
                blast_hits = 0
            else:
                # Failed SeqKit panel tests: not blasted.
                blast_hits = None
                note = "Skipped BLAST; failed SeqKit target/neighbor panel tests"
                existing = (row.get("notes") or "").strip()
                if note not in existing:
                    row["notes"] = f"{existing}; {note}".strip("; ") if existing else note
            row["blast_off_target_hits"] = blast_hits
            row["blast_hit_species"] = format_species_counts(
                primer_blast_species.get(candidate_id, {})
            )
            row["max_blast_hits"] = max_blast_hits if blast_enabled else None
            if candidate_id in probe_only_species:
                _append_note(
                    row,
                    "probe-only BLAST matches not counted (neither primer hits those sequences): "
                    + format_species_counts(probe_only_species[candidate_id]),
                )
            if (
                blast_enabled
                and blast_hits is not None
                and max_blast_hits is not None
                and blast_hits > max_blast_hits
            ):
                row["pass"] = False
                note = (
                    f"BLAST off-target hits {blast_hits} exceed "
                    f"max_blast_hits={max_blast_hits}"
                )
                existing = (row.get("notes") or "").strip()
                if note not in existing:
                    row["notes"] = f"{existing}; {note}".strip("; ") if existing else note
            tested = sum(1 for test in tests if test.candidate_id == candidate_id)
            row["confidence_rating"] = confidence_rating(
                float(row.get("strict_sensitivity") or 0.0),
                float(row.get("tolerant_sensitivity") or 0.0),
                float(row.get("specificity") or 0.0),
                int(row.get("test_errors") or 0),
                max(1, tested),
                blast_off_target_hits=blast_hits,
                max_blast_hits=max_blast_hits if blast_enabled else None,
            )
            marker_id = row["template_id"].split("|", 1)[-1]
            marker = marker_by_id.get(marker_id)
            if marker is None or blast_hits is None:
                continue
            prior = marker.blast_off_target_hits
            marker.blast_off_target_hits = (
                blast_hits if prior is None else max(prior, blast_hits)
            )

        label_seqkit_hits(rows, strain_by_accession(score_targets))

        rank_markers(filtered_markers, cfg["scoring"])
        ranked_ids = {
            marker.marker_id: rank
            for rank, marker in enumerate(
                sorted(filtered_markers, key=lambda item: (-(item.score or 0), item.marker_id)), 1
            )
        }
        for row in rows:
            marker_id = row["template_id"].split("|", 1)[-1]
            marker = marker_by_id.get(marker_id)
            if marker is None:
                row.update(fill_shared_marker_fields(row))
                continue
            row.update({
                "target_clade": cfg.get("marker_type"), "marker_type": cfg.get("marker_type"),
                "diversity": "virus" if virus_panel(cfg) else "conserved",
                "genome_name": marker.genome_name, "contig": marker.contig,
                "start_pos": marker.start_pos, "end_pos": marker.end_pos,
                "mup_length": marker.length_bp,
                "sequence": marker.sequence, "mappability_mean": marker.kmer_mappability_score,
                "k": marker.k, "e": marker.e, "composite_score": marker.score,
                "rank": ranked_ids.get(marker.marker_id), "source_run_id": output.name,
                "mup_region_conservation_pct": (
                    round(100.0 * float(marker.presence_fraction_targets), 1)
                    if marker.presence_fraction_targets is not None
                    else ""
                ),
            })

        (output / "markers.json").write_text(
            json.dumps([marker.to_dict() for marker in markers], indent=2)
        )
        rows.sort(key=report_sort_key)
        training_cfg = cfg.get("training_log") or {}
        if training_cfg.get("enabled"):
            run_id = new_run_id(slug)
            training_path = guppy_training_path(cfg)
            try:
                logged = append_training_rows(
                    training_path, rows, run_id=run_id,
                    fingerprint=design_fingerprint(panel_key["design"]), target_label=slug,
                )
                (output / TRAINING_RUN_ID_FILE).write_text(run_id + "\n")
                bar.print(f"training log: {logged} row(s) appended to {training_path}")
                if logged:
                    from .training_pool import PUBLIC_POOL_DISCLAIMER, contribute_training_pool
                    if (cfg.get("training_pool") or {}).get("contribute", True):
                        bar.print(f"training pool: {PUBLIC_POOL_DISCLAIMER}")
                    pool_note = contribute_training_pool(cfg, run_id=run_id)
                    if pool_note:
                        bar.print(pool_note)
            except OSError as exc:
                bar.print(f"training log: could not write {training_path}: {exc}")
        guppy_cfg = cfg.get("guppy") or {}
        region_report = None
        if guppy_cfg.get("enabled") or int(guppy_cfg.get("explore_regions") or 0) > 0:
            log_rows: list[dict] = []
            if training_cfg.get("enabled"):
                try:
                    log_rows = read_training_log(guppy_training_path(cfg))
                except OSError:
                    log_rows = []
            region_report = selection_report(
                rows, log_rows,
                guppy_enabled=any(r.get("selected_by") == "guppy" for r in rows),
                target_label=slug,
                thresholds=(
                    float(filters.get("min_target_sensitivity", 1.0)),
                    float(max_blast_hits) if blast_enabled and max_blast_hits is not None else None,
                ),
            )
            if region_report["explored_this_run"]:
                bar.print(
                    f"exploration: {region_report['explored_passing_this_run']} of "
                    f"{region_report['explored_this_run']} randomly explored region(s) passed"
                )
            bar.print(f"region selection check: {region_report['verdict']}")
        bar.print("writing reports")
        bar.update(status="reports")
        gff_path = cache_gff(map_reference, cache_dir) if map_reference is not None else None
        genes = load_gff(gff_path) if gff_path is not None else None
        labeled = annotate_locus_column(rows, genes)
        rows.sort(key=report_sort_key)
        if genes is None:
            bar.print("locus: gene annotation unavailable; locus and genomity left blank")
        else:
            bar.print(
                f"locus: {labeled} pair(s) labeled from {len(genes)} gene(s)"
            )
        bar.enable_soft_creep()
        try:
            write_reports(
                rows, tests, output,
                target_paths=score_targets,
                neighbor_paths=score_neighbors,
                target_label=slug,
                annotation_reference=map_reference,
                identity_check=identity.to_dict() if identity is not None else None,
                fragmented_targets=fragmented_targets,
                max_scored_target_contigs=max_scored_contigs,
                region_selection=region_report,
            )
        finally:
            bar.disable_soft_creep()
        bar.advance(status="reports")

        result = {
            "output": str(output),
            "markers": len(markers),
            "primers": len(primers),
            "passing_primers": sum(row["pass"] for row in rows),
        }
        results_html = (output / "results.html").resolve()
        results_zip = results_html.with_name(results_html.name + ".zip")
        result["results_html"] = str(results_html)
        result["results_html_zip"] = str(results_zip)
        write_run_status(output, "complete")
        (output / _STAGE_TIMINGS_NAME).write_text(
            json.dumps(bar.stage_seconds, indent=2) + "\n", encoding="utf-8",
        )
        bar.print(f"results ready under {output}")
        bar.print(f"open results.html in a browser: {results_html}")
        bar.print(f"zipped results.html: {results_zip}")
        bar.print(f"  {results_html_uri(results_html)}")
        if cfg.get("open_results_in_browser"):
            if open_results_in_browser(results_html):
                bar.print("opened results.html in your default browser")
            else:
                bar.print("could not open the browser automatically; use the path/link above")
        return result


def main():
    #dry run is for validation, normal run executes configured workflow
    p = argparse.ArgumentParser(description="Config-driven genomic marker discovery pipeline")
    p.add_argument("--config", type = Path, required = True)
    p.add_argument("--dry-run", action = "store_true")
    p.add_argument(
        "--clear-cache",
        action="store_true",
        help="Delete NCBI downloads, GenMap indexes, the training-pool checkout, "
             "and leftover temp files a later run can rebuild. Results and genome "
             "folders this config uses are kept.",
    )
    p.add_argument(
        "--append-pool",
        action="store_true",
        help="Upload this run's training rows to the shared pool without asking",
    )
    p.add_argument(
        "--no-append-pool",
        action="store_true",
        help="Keep this run's training rows local and do not upload them",
    )
    p.add_argument(
        "--open-results",
        action="store_true",
        help="Open results.html in the default browser when the run finishes",
    )
    p.add_argument(
        "--no-open-results",
        action="store_true",
        help="Do not open results.html even if config open_results_in_browser is true",
    )
    p.add_argument(
        "--show-tool-output",
        action="store_true",
        help="Open a separate Terminal window and live-tail all external tool output",
    )
    p.add_argument(
        "--no-show-tool-output",
        action="store_true",
        help="Do not open the tool-output window even if config show_tool_output is true",
    )
    p.add_argument(
        "--no-blast",
        action="store_true",
        help="Skip broader/neighbor BLAST DB oligo screening (overrides config blast.enabled)",
    )
    p.add_argument(
        "--blast",
        action="store_true",
        help="Force BLAST DB oligo screening on even if config blast.enabled is false",
    )
    p.add_argument(
        "--no-genmap",
        action="store_true",
        help="Skip GenMap mappability (overrides config mappability.enabled)",
    )
    p.add_argument(
        "--genmap",
        action="store_true",
        help="Force GenMap on even if config mappability.enabled is false",
    )
    p.add_argument(
        "--fresh",
        action="store_true",
        help="Rerun every stage (M.U.P., GenMap, Primer3, SeqKit) instead of reusing "
             "results for unchanged panels (overrides config reuse_unchanged_panels)",
    )
    a = p.parse_args()
    config_path = a.config.expanduser()
    if not config_path.is_absolute():
        config_path = Path.cwd() / config_path
    from .app.config_form import repo_root
    os.chdir(repo_root())
    a.config = config_path
    try:
        cfg = json.loads(a.config.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        print(format_run_failure(exc), file=sys.stderr, flush=True)
        sys.exit(1)
    if a.clear_cache:
        from .disk_cache import clear_project_cache, describe_cache
        if a.dry_run:
            print(describe_cache(cfg, dry_run=True), flush=True)
        else:
            print(clear_project_cache(cfg), flush=True)
        return
    if a.fresh:
        cfg["reuse_unchanged_panels"] = False

    if a.append_pool and a.no_append_pool:
        p.error("use only one of --append-pool or --no-append-pool")

    if a.open_results and a.no_open_results:
        p.error("use only one of --open-results or --no-open-results")
    if a.open_results:
        cfg["open_results_in_browser"] = True
    elif a.no_open_results:
        cfg["open_results_in_browser"] = False

    if a.show_tool_output and a.no_show_tool_output:
        p.error("use only one of --show-tool-output or --no-show-tool-output")
    if a.show_tool_output:
        cfg["show_tool_output"] = True
    elif a.no_show_tool_output:
        cfg["show_tool_output"] = False

    if a.blast and a.no_blast:
        p.error("use only one of --blast or --no-blast")
    cfg.setdefault("blast", {})
    if not isinstance(cfg["blast"], dict):
        p.error("config blast must be an object")
    if a.no_blast:
        cfg["blast"]["enabled"] = False
    elif a.blast:
        cfg["blast"]["enabled"] = True

    if a.genmap and a.no_genmap:
        p.error("use only one of --genmap or --no-genmap")
    cfg.setdefault("mappability", {})
    if not isinstance(cfg["mappability"], dict):
        p.error("config mappability must be an object")
    if a.no_genmap:
        cfg["mappability"]["enabled"] = False
    elif a.genmap:
        cfg["mappability"]["enabled"] = True
    if sys.platform == "win32":
        cfg["mappability"]["enabled"] = False

    try:
        validate_config(cfg)
    except ValueError as exc:
        print(format_run_failure(exc), file=sys.stderr, flush=True)
        sys.exit(1)

    plan = {
        "validated": True,
        "dry_run": a.dry_run,
        # --- BEGIN AGENT-ADDED CODE ---
        "open_results_in_browser": bool(cfg.get("open_results_in_browser")),
        "show_tool_output": bool(cfg.get("show_tool_output")),
        "blast_enabled": bool(cfg.get("blast", {}).get("enabled", True)),
        "genmap_enabled": bool(cfg.get("mappability", {}).get("enabled", True)),
        # --- END AGENT-ADDED CODE ---
        "stages": [
            "stage_panels",
            "MUP",
            "coordinate_recovery",
            "MUP_conservation",
            "GenMap" if bool(cfg.get("mappability", {}).get("enabled", True)) else "GenMap_skipped",
            "kmer_evidence" if bool(cfg.get("mappability", {}).get("enabled", True)) else "kmer_evidence_skipped",
            "filter_and_rank",
            "Primer3",
            "SeqKit",
            "BLAST_primers" if bool(cfg.get("blast", {}).get("enabled", True)) else "BLAST_primers_skipped",
            "reports",
        ],
        "reuse_unchanged_panels": bool(cfg.get("reuse_unchanged_panels", True)),
        # Seconds for a nominal 8-target + 8-neighbor panel of 3.4 Mb genomes, from the same model
        # the loading bar uses. The real bar sizes itself from your panels and earlier runs.
        "stage_seconds_hint": {
            key.replace(" ", "_").replace("-", ""): round(seconds, 1)
            for key, seconds in estimate_stage_seconds(
                n_targets=8,
                n_neighbors=8,
                max_candidates=int((cfg.get("resources") or {}).get("max_candidates", 100)),
                workers=worker_count(cfg.get("resources") or {}, "workers", "blast_workers"),
                seqkit_mode=seqkit_mode(cfg.get("resources") or {}),
                target_bytes=int(8 * _REFERENCE_ASSEMBLY_BYTES),
                neighbor_bytes=int(8 * _REFERENCE_ASSEMBLY_BYTES),
                genmap_bytes=int(9 * _REFERENCE_ASSEMBLY_BYTES),
                blast=bool(cfg.get("blast", {}).get("enabled", True)),
                genmap=bool(cfg.get("mappability", {}).get("enabled", True)),
            ).items()
        },
        }
    
    print(json.dumps(plan, indent = 2))

    if not a.dry_run:
        from .training_pool import apply_cli_contribute_choice, cli_contribute_choice
        append = True if a.append_pool else False if a.no_append_pool else None
        contribute_note = apply_cli_contribute_choice(cli_contribute_choice(cfg, append=append))
        if contribute_note:
            print(contribute_note, flush=True)
        try:
            print(json.dumps(run_configured(cfg, a.config), indent = 2))
        except BaseException as exc:
            output = Path(cfg["output_prefix"]).expanduser().resolve()
            if output.is_dir() and not isinstance(exc, SystemExit):
                try:
                    write_run_status(
                        output,
                        "incomplete",
                        reason=type(exc).__name__,
                    )
                except OSError:
                    pass
            if isinstance(exc, (SystemExit, KeyboardInterrupt)):
                raise
            if not isinstance(exc, (PipelineError, ValueError, OSError)):
                traceback.print_exc()
            print(format_run_failure(exc), file=sys.stderr, flush=True)
            sys.exit(1)


if __name__ == "__main__": main()