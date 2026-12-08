#adapters.py- External tool adapters using argument arrays
import bisect
import codecs
import hashlib
import os
import re
import select
import signal
import subprocess, shlex
import csv
import threading
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

from .tool_output import (
    append_tool_output,
    log_command_banner,
    mirror_file_to_tool_output,
    tool_output_enabled,
)


def _append_raw(text: str) -> None:
    """Append without forcing an extra newline (chunk-safe)."""
    if not text or not tool_output_enabled():
        return
    from . import tool_output as tool_output_mod
    with tool_output_mod._LOCK:
        path = tool_output_mod._LOG_PATH
        if path is None:
            return
        with path.open("a", encoding="utf-8", errors="replace") as fh:
            fh.write(text)
            fh.flush()


#Run outside program, keep any error message.
def execute(argv: list[str], stdout: Path | None = None, stderr: Path | None = None, timeout: int | None = None, cwd: Path | None = None, mirror_stdout: bool = True):
    """Run ``argv``; ``mirror_stdout=False`` keeps bulky stdout out of tool_output.log."""
    log_command_banner(argv)
    mirror = tool_output_enabled()

    if not mirror:
        stdout_handle = stdout.open("w", encoding="utf-8") if stdout else subprocess.PIPE
        stderr_handle = stderr.open("w", encoding="utf-8") if stderr else subprocess.PIPE
        try:
            result = subprocess.run(
                argv, text=True, stdout=stdout_handle, stderr=stderr_handle,
                timeout=timeout, cwd=str(cwd) if cwd else None,
            )
        finally:
            if stdout:
                stdout_handle.close()
            if stderr:
                stderr_handle.close()
        if result.returncode:
            message = result.stderr if isinstance(result.stderr, str) else ""
            if not message and stderr is not None and stderr.is_file():
                message = stderr.read_text(encoding="utf-8", errors="replace")
            if not message and stderr is not None:
                message = f"see {stderr}"
            if not message:
                message = f"exit status {result.returncode}"
            raise RuntimeError(f"Failed: {shlex.join(argv)}\n{message.strip()}")
        return result

    # Live-mirror path: stream stdout/stderr to files and tool_output.log.
    process = subprocess.Popen(
        argv,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        cwd=str(cwd) if cwd else None,
        bufsize=0,
    )
    assert process.stdout is not None and process.stderr is not None
    out_chunks: list[str] = []
    err_chunks: list[str] = []

    def read_stdout() -> None:
        handle = stdout.open("w", encoding="utf-8") if stdout is not None else None
        try:
            while True:
                data = process.stdout.read(4096)
                if not data:
                    break
                out_chunks.append(data)
                if handle is not None:
                    handle.write(data)
                    handle.flush()
                if mirror_stdout:
                    _append_raw(data)
        finally:
            if handle is not None:
                handle.close()

    def read_stderr() -> None:
        handle = stderr.open("w", encoding="utf-8") if stderr is not None else None
        try:
            while True:
                data = process.stderr.read(4096)
                if not data:
                    break
                err_chunks.append(data)
                if handle is not None:
                    handle.write(data)
                    handle.flush()
                _append_raw(data)
        finally:
            if handle is not None:
                handle.close()

    threads = [
        threading.Thread(target=read_stdout, name="tool-out", daemon=True),
        threading.Thread(target=read_stderr, name="tool-err", daemon=True),
    ]
    for thread in threads:
        thread.start()
    try:
        code = process.wait(timeout=timeout)
    except Exception:
        process.kill()
        process.wait(timeout=5)
        raise
    finally:
        for thread in threads:
            thread.join(timeout=5)

    stdout_text = "".join(out_chunks)
    stderr_text = "".join(err_chunks)
    result = subprocess.CompletedProcess(argv, code, stdout_text, stderr_text)
    if result.returncode:
        message = (stderr_text or stdout_text or "").strip()
        if not message and stderr:
            message = f"see {stderr}"
        if not message:
            message = f"exit status {result.returncode}"
        raise RuntimeError(f"Failed: {shlex.join(argv)}\n{message}")
    return result


def _release_tool_children(process: subprocess.Popen) -> None:
    """Stop helpers the tool forked that still hold its output pipe.

    GenMap checks for a new version by forking ``wget`` to
    seqan-update.informatik.uni-tuebingen.de. That shell inherits the pipe and
    can sit there for many minutes after ``genmap`` itself has exited, which
    makes a read-until-EOF wait look like GenMap is still running.
    """
    if process.pid is None:
        return
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except (ProcessLookupError, PermissionError, OSError):
        return


def execute_streaming(
    argv: list[str],
    log: Callable[[str], None] | None = None,
    timeout: int | None = None,
    cwd: Path | None = None,
) -> None:
    """Run a command and stream merged stdout/stderr lines to log (or print).

    Handles GenMap-style carriage-return progress updates (\\r) as separate lines.
    Returns when the command exits. A grandchild that inherited the pipe does
    not keep the run waiting.
    """
    log_command_banner(argv)
    primary = log if log is not None else (lambda line: print(line, flush=True))

    def sink(line: str) -> None:
        primary(line)
        append_tool_output(line)

    process = subprocess.Popen(
        argv,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        cwd=str(cwd) if cwd else None,
        bufsize=0,
        start_new_session=True,
    )
    assert process.stdout is not None
    buffer = ""
    # Read the pipe ourselves. select() on a text stream can miss bytes that
    # are already sitting in the pipe, which drops GenMap's progress lines.
    pipe = process.stdout.fileno()
    os.set_blocking(pipe, False)
    decoder = codecs.getincrementaldecoder("utf-8")(errors="replace")

    def take(chunk: str) -> None:
        nonlocal buffer
        if chunk == "\r":
            cleaned = buffer.replace("\x1b[K", "").strip("\n").strip()
            if cleaned:
                sink(cleaned)
            buffer = ""
        elif chunk == "\n":
            cleaned = buffer.replace("\x1b[K", "").strip()
            if cleaned:
                sink(cleaned)
            buffer = ""
        else:
            buffer += chunk

    def pull() -> bool:
        """Read whatever is already buffered. False means the pipe reached EOF."""
        while True:
            try:
                data = os.read(pipe, 65536)
            except BlockingIOError:
                return True
            if data == b"":
                return False
            for chunk in decoder.decode(data):
                take(chunk)

    try:
        while True:
            ready, _, _ = select.select([pipe], [], [], 0.2)
            if ready and not pull():
                break
            if process.poll() is not None:
                pull()
                break
        for chunk in decoder.decode(b"", final=True):
            take(chunk)
        leftover = buffer.replace("\x1b[K", "").strip()
        if leftover:
            sink(leftover)
        code = process.wait(timeout=timeout)
    except Exception:
        process.kill()
        process.wait(timeout=5)
        raise
    finally:
        _release_tool_children(process)
        process.stdout.close()
    if code:
        raise RuntimeError(f"Failed: {shlex.join(argv)}")

#Build Genmap index from FASTA directory
def genmap_index(
    fasta_dir: Path,
    index_path: Path,
    log: Callable[[str], None] | None = None,
):
    execute_streaming(
        ["genmap", "index", "-FD", str(fasta_dir), "-I", str(index_path), "-v"],
        log=log,
    )

#Run genmap, a later step will read and summarize results
def genmap_mappability(
    index_path: Path,
    output_dir: Path,
    k: int,
    e: int,
    threads: int,
    log: Callable[[str], None] | None = None,
    selection: Path | None = None,
):
    # ``selection`` is a 3-column BED; GenMap then only computes (and writes
    # bedGraphs for) those coordinates, while still counting k-mer hits
    # against every indexed genome.
    argv = [
        "genmap", "map",
        "-I", str(index_path),
        "-O", str(output_dir),
        "-K", str(k),
        "-E", str(e),
        "-T", str(threads),
        "-bg",
        "-v",
    ]
    if selection is not None:
        argv.extend(["-S", str(selection)])
    # Always verbose so Progress / timing lines stream while mapping.
    execute_streaming(argv, log=log)
# Marker-length or primer-length BLAST. Default task is blastn-short (primer oligos).
def blastn_short(
    query: Path,
    database: str,
    output: Path,
    threads: int,
    evalue: float,
    identity: float,
    task: str = "blastn-short",
    max_target_seqs: int = 10,
):
    execute([
        "blastn",
        "-task", task,
        "-query", str(query),
        "-db", database,
        "-out", str(output),
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle",
        "-evalue", str(evalue),
        "-perc_identity", str(identity),
        "-max_target_seqs", str(max_target_seqs),
        "-num_threads", str(threads),
    ])
    # blastn writes via -out, so mirror the finished TSV into the live log.
    mirror_file_to_tool_output(output, label="blastn")


@dataclass(frozen=True)
class GenMapInterval:
    #Mappability for a zero-based, half-open genomic interval
    contig: str
    start: int
    end: int
    mappability: float
    #Related marker-level fields live on Marker in models.py


def parse_genmap_bedgraph(path: Path) -> list[GenMapInterval]:
    #reads genmap bedGraph output and validates internal coordinates
    intervals: list[GenMapInterval] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            if len(fields) < 4:
                raise ValueError(f"Invalid GenMap bedGraph row at {path}:{line_number}")
            contig, start_text, end_text, score_text = fields[:4]
            start, end, score = int(start_text), int(end_text), float(score_text)
            if start < 0 or end <= start or score < 0:
                raise ValueError(f"Invalid Genmap interval at {path}:{line_number}")
            intervals.append(GenMapInterval(contig, start, end, score))
    return intervals


def _assembly_stem(path: Path) -> str:
    """Basename without compression / FASTA / GenMap bedGraph suffixes."""
    name = path.name
    lowered = name.lower()
    for suffix in (
        ".genmap.bedgraph",
        ".genmap.bedGraph",
        ".bedgraph",
        ".bedGraph",
        ".fasta.gz",
        ".fna.gz",
        ".fa.gz",
        ".fasta",
        ".fna",
        ".fa",
    ):
        if lowered.endswith(suffix.lower()):
            return name[: len(name) - len(suffix)]
    return path.stem


def peek_bedgraph_contigs(path: Path, *, max_lines: int = 5000) -> set[str]:
    """Collect contig IDs from the start of a bedGraph (cheap relevance probe)."""
    contigs: set[str] = set()
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for index, raw in enumerate(handle):
            if index >= max_lines:
                break
            line = raw.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            if fields:
                contigs.add(fields[0])
    return contigs


def select_genmap_bedgraphs_for_scoring(
    map_files: Sequence[Path],
    *,
    reference: Path | None = None,
    marker_contigs: Sequence[str] | None = None,
) -> list[Path]:
    """Keep only bedGraphs needed to score markers on the annotation reference.

    Neighbor assemblies stay in the GenMap *index* (so reference scores reflect
    them), but their output bedGraphs are unused for marker / k-mer scoring.
    Preference order:
    1. Filename match to ``reference`` stem (typical GenMap naming)
    2. Files whose sampled contigs intersect ``marker_contigs``
    3. Fall back to all files if neither filter matches (safe for odd layouts)
    """
    files = [Path(path) for path in map_files]
    if not files:
        return []

    selected: list[Path] = []
    if reference is not None:
        ref_stem = _assembly_stem(Path(reference))
        if ref_stem:
            selected = [path for path in files if _assembly_stem(path) == ref_stem]
            if not selected:
                # Soft match: GenMap sometimes inserts ".genmap" mid-name.
                selected = [path for path in files if ref_stem in path.name]

    needed = {contig for contig in (marker_contigs or ()) if contig}
    if not selected and needed:
        for path in files:
            if peek_bedgraph_contigs(path) & needed:
                selected.append(path)

    if not selected:
        return files

    # Preserve original GenMap output order.
    chosen = set(selected)
    return [path for path in files if path in chosen]


def load_genmap_bedgraphs(
    paths: Sequence[Path],
    *,
    workers: int = 1,
    on_progress: Callable[[int, int, Path], None] | None = None,
) -> list[GenMapInterval]:
    """Parse many GenMap bedGraph files; preserve ``paths`` order when merging.

    Peak RAM scales with ``workers`` (one file's intervals buffered per worker
    until all finish, then concatenated in input order).
    """
    from concurrent.futures import ThreadPoolExecutor, as_completed

    files = [Path(path) for path in paths]
    if not files:
        return []
    parallel = max(1, min(int(workers), len(files)))
    if parallel == 1:
        intervals: list[GenMapInterval] = []
        for index, path in enumerate(files, 1):
            intervals.extend(parse_genmap_bedgraph(path))
            if on_progress is not None:
                on_progress(index, len(files), path)
        return intervals

    chunks: list[list[GenMapInterval] | None] = [None] * len(files)
    done = 0
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        futures = {
            pool.submit(parse_genmap_bedgraph, path): index
            for index, path in enumerate(files)
        }
        for future in as_completed(futures):
            index = futures[future]
            chunks[index] = future.result()
            done += 1
            if on_progress is not None:
                on_progress(done, len(files), files[index])

    merged: list[GenMapInterval] = []
    for chunk in chunks:
        if chunk:
            merged.extend(chunk)
    return merged


class GenMapIntervalIndex:
    """Contig-keyed GenMap intervals with fast point/range queries.

    Semantics are locked to the historical linear scans used by this project:

    - ``mappability_at``: first interval in **original input order** that contains
      the zero-based position (same as the old nested loop + ``break``).
    - ``aggregate``: every overlapping base from every overlapping interval is
      counted (including double-counting if intervals overlap — same as before).

    GenMap bedGraph tiles are typically non-overlapping; those contigs use
    binary search. Contigs with overlaps fall back to linear original-order
    scans so scientific results cannot diverge.
    """

    def __init__(self, intervals: Sequence[GenMapInterval]) -> None:
        # Preserve first-seen order per contig (matches prior full-list scan order
        # among intervals of that contig, which is what mattered in practice).
        by_contig: dict[str, list[GenMapInterval]] = {}
        for interval in intervals:
            by_contig.setdefault(interval.contig, []).append(interval)

        self._by_contig = by_contig
        self._sorted: dict[str, list[GenMapInterval]] = {}
        self._starts: dict[str, list[int]] = {}
        self._nonoverlapping: dict[str, bool] = {}

        for contig, contig_intervals in by_contig.items():
            # Stable sort by start; ties keep original relative order.
            ordered = sorted(
                enumerate(contig_intervals),
                key=lambda item: (item[1].start, item[0]),
            )
            sorted_intervals = [interval for _, interval in ordered]
            self._sorted[contig] = sorted_intervals
            self._starts[contig] = [interval.start for interval in sorted_intervals]
            self._nonoverlapping[contig] = all(
                sorted_intervals[index].end <= sorted_intervals[index + 1].start
                for index in range(len(sorted_intervals) - 1)
            )

    def is_nonoverlapping(self, contig: str) -> bool:
        return self._nonoverlapping.get(contig, True)

    def mappability_at(self, contig: str, position: int) -> float | None:
        """Return mappability at a zero-based half-open coordinate, or None."""
        contig_intervals = self._by_contig.get(contig)
        if not contig_intervals:
            return None

        if self._nonoverlapping[contig]:
            return self._mappability_at_nonoverlapping(contig, position)

        # Overlapping / unsorted tiles: identical to the old first-match scan.
        for interval in contig_intervals:
            if interval.start <= position < interval.end:
                return interval.mappability
        return None

    def _mappability_at_nonoverlapping(self, contig: str, position: int) -> float | None:
        starts = self._starts[contig]
        sorted_intervals = self._sorted[contig]
        index = bisect.bisect_right(starts, position) - 1
        if index < 0:
            return None
        interval = sorted_intervals[index]
        if interval.start <= position < interval.end:
            return interval.mappability
        return None

    def aggregate(
        self,
        contig: str,
        start_pos: int,
        end_pos: int,
        threshold: float = 0.0,
    ) -> dict[str, float]:
        """Summarize scores over a 1-based inclusive marker interval."""
        marker_start, marker_end = start_pos - 1, end_pos
        values = self._overlap_values(contig, marker_start, marker_end)
        if not values:
            raise ValueError(f"No GenMap scores cover {contig}:{start_pos}-{end_pos}")
        return {
            "mean": sum(values) / len(values),
            "minimum": min(values),
            "pass_fraction": sum(value >= threshold for value in values) / len(values),
        }

    def _overlap_values(self, contig: str, marker_start: int, marker_end: int) -> list[float]:
        contig_intervals = self._by_contig.get(contig)
        if not contig_intervals:
            return []

        if self._nonoverlapping[contig]:
            return self._overlap_values_nonoverlapping(contig, marker_start, marker_end)

        values: list[float] = []
        for interval in contig_intervals:
            overlap_start = max(marker_start, interval.start)
            overlap_end = min(marker_end, interval.end)
            if overlap_start < overlap_end:
                values.extend([interval.mappability] * (overlap_end - overlap_start))
        return values

    def _overlap_values_nonoverlapping(
        self,
        contig: str,
        marker_start: int,
        marker_end: int,
    ) -> list[float]:
        sorted_intervals = self._sorted[contig]
        starts = self._starts[contig]
        if not sorted_intervals or marker_start >= marker_end:
            return []

        # First interval that could overlap: start < marker_end.
        end_index = bisect.bisect_left(starts, marker_end)
        # Start walking at the rightmost interval with start <= marker_start.
        index = bisect.bisect_right(starts, marker_start) - 1
        if index < 0:
            index = 0

        values: list[float] = []
        while index < end_index:
            interval = sorted_intervals[index]
            if interval.start >= marker_end:
                break
            overlap_start = max(marker_start, interval.start)
            overlap_end = min(marker_end, interval.end)
            if overlap_start < overlap_end:
                values.extend([interval.mappability] * (overlap_end - overlap_start))
            index += 1
        return values


def combine_genmap_min(
    primary: Sequence[GenMapInterval],
    secondary: Sequence[GenMapInterval],
    secondary_scale: float = 1.0,
) -> list[GenMapInterval]:
    """Per-base minimum of two GenMap tracks.

    ``secondary`` values are multiplied by ``secondary_scale`` and capped at 1.0
    first (a k-mer found once in each of N indexed genomes scores 1/N, so scale
    N turns that back into 1.0). Where only one track covers a base, its value
    is used. Each track must be non-overlapping per contig, as GenMap writes.
    """
    def group(intervals, scale):
        grouped: dict[str, list[GenMapInterval]] = {}
        for iv in intervals:
            value = iv.mappability if scale == 1.0 else min(1.0, iv.mappability * scale)
            grouped.setdefault(iv.contig, []).append(
                GenMapInterval(iv.contig, iv.start, iv.end, value)
            )
        for contig_intervals in grouped.values():
            contig_intervals.sort(key=lambda iv: iv.start)
        return grouped

    first = group(primary, 1.0)
    second = group(secondary, float(secondary_scale))
    combined: list[GenMapInterval] = []
    for contig in [*first, *(c for c in second if c not in first)]:
        a, b = first.get(contig, []), second.get(contig, [])
        if not a or not b:
            combined.extend(a or b)
            continue
        points = sorted({p for iv in (*a, *b) for p in (iv.start, iv.end)})
        ia = ib = 0
        for left, right in zip(points, points[1:]):
            while ia < len(a) and a[ia].end <= left:
                ia += 1
            while ib < len(b) and b[ib].end <= left:
                ib += 1
            values = [
                track[i].mappability
                for track, i in ((a, ia), (b, ib))
                if i < len(track) and track[i].start <= left
            ]
            if not values:
                continue
            value = min(values)
            last = combined[-1] if combined else None
            if last and last.contig == contig and last.end == left and last.mappability == value:
                combined[-1] = GenMapInterval(contig, last.start, right, value)
            else:
                combined.append(GenMapInterval(contig, left, right, value))
    return combined


def build_genmap_interval_index(intervals: Sequence[GenMapInterval]) -> GenMapIntervalIndex:
    """Build a query index over GenMap bedGraph intervals."""
    return GenMapIntervalIndex(intervals)


def _as_genmap_index(
    intervals: Sequence[GenMapInterval] | GenMapIntervalIndex,
) -> GenMapIntervalIndex:
    if isinstance(intervals, GenMapIntervalIndex):
        return intervals
    return GenMapIntervalIndex(intervals)


def aggregate_genmap_scores_linear(
    intervals: Sequence[GenMapInterval],
    contig: str,
    start_pos: int,
    end_pos: int,
    threshold: float = 0.0,
) -> dict[str, float]:
    """Reference linear implementation (kept for scientific regression tests)."""
    marker_start, marker_end = start_pos - 1, end_pos
    values: list[float] = []
    for interval in intervals:
        if interval.contig != contig:
            continue
        overlap_start = max(marker_start, interval.start)
        overlap_end = min(marker_end, interval.end)
        if overlap_start < overlap_end:
            values.extend([interval.mappability] * (overlap_end - overlap_start))
    if not values:
        raise ValueError(f"No GenMap scores cover {contig}:{start_pos}-{end_pos}")
    return {
        "mean": sum(values) / len(values),
        "minimum": min(values),
        "pass_fraction": sum(value >= threshold for value in values) / len(values),
    }


def mappability_at_linear(
    intervals: Sequence[GenMapInterval],
    contig: str,
    position: int,
) -> float | None:
    """Reference linear point lookup (first match in input order)."""
    for interval in intervals:
        if interval.contig == contig and interval.start <= position < interval.end:
            return interval.mappability
    return None


def aggregate_genmap_scores(
    intervals: Sequence[GenMapInterval] | GenMapIntervalIndex,
    contig: str,
    start_pos: int,
    end_pos: int,
    threshold: float = 0.0,
) -> dict[str, float]:
    #summarize bedgraph scores over a 1-based inclusive marker interval
    #convert the marker's 1-based coordinates to genmap's 0-based intervals.
    return _as_genmap_index(intervals).aggregate(contig, start_pos, end_pos, threshold)

@dataclass(frozen=True)
class BlastHit:
    query_id: str
    subject_id: str
    identity: float
    alignment_length: int
    query_coverage: float
    evalue: float
    subject_title: str = ""

def parse_blast_tabular(path: Path, query_lengths: dict[str, int]) -> list[BlastHit]:
    #read BLAST tabular fields emitted by blastn_short()
    #query coverage is calculated from aligned query coordinates, not just hit length
    hits: list[BlastHit] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE), 1):
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 12:
                raise ValueError(f"Invalid BLAST tabular row at {path}:{line_number}")
            query_id, subject_id = row[0], row[1]
            if query_id not in query_lengths:
                raise ValueError(f"Missing query length for BLAST query {query_id!r}")
            query_span = abs(int(row[7]) - int(row[6])) + 1 
            hits.append(BlastHit(query_id, subject_id, float(row[2]), int(row[3]), query_span / query_lengths[query_id], float(row[10]),
                                 "\t".join(row[12:])))
        return hits

def _qualifies(hit: BlastHit, min_identity: float, min_query_coverage: float, max_evalue: float) -> bool:
    return hit.identity >= min_identity and hit.query_coverage >= min_query_coverage and hit.evalue <= max_evalue

def qualifying_blast_hits(hits: list[BlastHit], min_identity: float, min_query_coverage: float, max_evalue: float) -> list[BlastHit]:
    return [hit for hit in hits if _qualifies(hit, min_identity, min_query_coverage, max_evalue)]

def count_blast_off_targets(hits: list[BlastHit], min_identity: float, min_query_coverage: float, max_evalue: float) -> dict[str, int]:
    #Count qualifying off-target hits per query using identity and coverage
    counts: dict[str, int] = {}
    for hit in hits:
        if _qualifies(hit, min_identity, min_query_coverage, max_evalue):
            counts[hit.query_id] = counts.get(hit.query_id, 0) + 1
    return counts

def blast_off_target_species(hits: list[BlastHit], min_identity: float, min_query_coverage: float, max_evalue: float) -> dict[str, dict[str, int]]:
    #Species of the qualifying hits per query, read from the subject title
    species: dict[str, dict[str, int]] = {}
    for hit in hits:
        if _qualifies(hit, min_identity, min_query_coverage, max_evalue):
            name = species_from_title(hit.subject_title) or UNKNOWN_SPECIES
            per_query = species.setdefault(hit.query_id, {})
            per_query[name] = per_query.get(name, 0) + 1
    return species


UNKNOWN_SPECIES = "unknown species"
_TITLE_PREFIXES = {"UNVERIFIED:", "MAG:", "TPA:", "TPA_asm:", "TPA_inf:", "TPA_exp:"}


def species_from_title(title: str) -> str | None:
    """Organism from a FASTA/BLAST title.

    ``NZ_X01.1 Leifsonia aquatica strain 1`` becomes ``Leifsonia aquatica``.
    ``NC_001886.1 Wheat streak mosaic virus, complete genome`` becomes
    ``Wheat streak mosaic virus``. A leading accession (any first word with a
    digit) and NCBI prefixes such as ``UNVERIFIED:`` are skipped. A name that
    contains ``virus`` or ``viroid`` is kept through that word. Unnamed
    bacterial species become ``<Genus> sp.``.
    """
    words = [word.strip(",;[]") for word in title.split()]
    words = [word for word in words if word]
    if words and any(char.isdigit() for char in words[0]):
        words = words[1:]
    while words and words[0] in _TITLE_PREFIXES:
        words = words[1:]
    prefix = []
    if words and words[0] in {"Candidatus", "Ca."}:
        prefix, words = ["Candidatus"], words[1:]
    if not words or not words[0].isalpha() or not words[0][0].isupper():
        return None
    for index, word in enumerate(words):
        if word.lower() in {"virus", "viroid"}:
            return " ".join([*prefix, *words[: index + 1]])
    genus = words[0]
    epithet = words[1] if len(words) > 1 else ""
    if epithet.isalpha() and epithet.islower() and epithet != "sp":
        return " ".join([*prefix, genus, epithet])
    return " ".join([*prefix, genus, "sp."])


def format_species_counts(counts: dict[str, int], limit: int = 3) -> str:
    """``Leifsonia aquatica (3); Curtobacterium sp. (1)``: the ``limit`` most frequent, then a remainder."""
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    text = "; ".join(f"{name} ({count})" for name, count in ranked[:limit])
    if len(ranked) > limit:
        text += f"; +{len(ranked) - limit} more species"
    return text


def blast_accession(header: str) -> str:
    """First token of a FASTA header, stripping common pipe prefixes."""
    token = header.strip().lstrip(">").split()[0] if header.strip() else ""
    return token.split("|")[0]


def _normalize_dna(sequence: str) -> str:
    return sequence.upper().replace("-", "").replace(".", "")


def _sha256_sequence(sequence: str) -> str:
    return hashlib.sha256(_normalize_dna(sequence).encode("ascii", errors="ignore")).hexdigest()


def _iter_fasta_records(path: Path):
    header = None
    chunks: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif line.strip():
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def index_panel_sequences(
    panel_paths: Sequence[Path],
    *,
    panel_label: str,
) -> tuple[dict[str, str], dict[str, str]]:
    """Map accession → label and sequence-hash → label for a target/neighbor panel."""
    by_id: dict[str, str] = {}
    by_hash: dict[str, str] = {}
    for path in panel_paths:
        for header, sequence in _iter_fasta_records(path):
            if not sequence:
                continue
            accession = blast_accession(header)
            label = f"{panel_label}:{accession} ({path.name})"
            by_id[accession] = label
            by_hash[_sha256_sequence(sequence)] = label
    return by_id, by_hash


def resolve_blast_sequence_sources(database: str | Path) -> list[Path]:
    """Locate FASTA sources that feed a configured blastn database prefix."""
    prefix = Path(database).expanduser().resolve()
    parent = prefix.parent
    candidates: list[Path] = []

    combined = parent / f"{prefix.name}_combined.fasta"
    if combined.is_file():
        candidates.append(combined)

    plain = Path(str(prefix) + ".fasta")
    if plain.is_file() and plain not in candidates:
        candidates.append(plain)

    if not candidates and parent.is_dir():
        numbered = re.compile(r"^\d+_.+\.fna$", re.IGNORECASE)
        for path in sorted(parent.iterdir()):
            if not path.is_file():
                continue
            name = path.name
            if name.startswith("sequences_") and path.suffix.lower() == ".fasta":
                candidates.append(path)
            elif numbered.match(name):
                candidates.append(path)

    return candidates


def dump_blast_db_accessions(database: str | Path, output: Path) -> Path:
    """Write sequence accessions only (%a) — reliable even when titles lack IDs."""
    execute(
        [
            "blastdbcmd",
            "-db", str(Path(database).expanduser()),
            "-entry", "all",
            "-outfmt", "%a",
            "-out", str(output),
        ]
    )
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"blastdbcmd produced no accessions for BLAST database {database!r}")
    return output


def _overlaps_from_fasta_sources(
    sources: Sequence[Path],
    panel_by_id: dict[str, str],
    panel_by_hash: dict[str, str],
) -> list[str]:
    overlaps: list[str] = []
    seen: set[str] = set()
    for source in sources:
        for header, sequence in _iter_fasta_records(source):
            if not sequence:
                continue
            accession = blast_accession(header)
            panel_hit = panel_by_id.get(accession)
            reason = None
            if panel_hit is not None:
                reason = f"accession {accession} matches panel {panel_hit}"
            else:
                panel_hit = panel_by_hash.get(_sha256_sequence(sequence))
                if panel_hit is not None:
                    reason = (
                        f"sequence hash of BLAST {accession} matches panel {panel_hit}"
                    )
            if reason is None:
                continue
            key = f"{source.name}:{accession}:{reason}"
            if key in seen:
                continue
            seen.add(key)
            overlaps.append(f"{source.name}: {reason}")
    return overlaps


def _overlaps_from_accession_dump(
    accession_path: Path,
    panel_by_id: dict[str, str],
) -> list[str]:
    """Match panel accessions against blastdbcmd %a lines (one accession per line)."""
    overlaps: list[str] = []
    seen: set[str] = set()
    with accession_path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            raw = line.strip()
            if not raw:
                continue
            accession = blast_accession(raw)
            panel_hit = panel_by_id.get(accession)
            if panel_hit is None:
                continue
            reason = f"accession {accession} matches panel {panel_hit}"
            key = f"{accession_path.name}:{accession}:{reason}"
            if key in seen:
                continue
            seen.add(key)
            overlaps.append(f"{accession_path.name}: {reason}")
    return overlaps


def find_blast_panel_duplicates(
    database: str | Path,
    panel_by_id: dict[str, str],
    panel_by_hash: dict[str, str],
    *,
    dump_dir: Path | None = None,
) -> list[str]:
    """Return human-readable overlap messages between a BLAST DB and panels.

    Prefers local FASTA sources next to the DB (accession + sequence-hash checks).
    When those are absent, dumps sequence *accessions* via blastdbcmd %a (not full
    FASTA). Titles (%t) alone are insufficient for volumes whose titles omit IDs.
    """
    sources = resolve_blast_sequence_sources(database)
    if sources:
        return _overlaps_from_fasta_sources(sources, panel_by_id, panel_by_hash)

    if dump_dir is None:
        raise RuntimeError(
            f"No FASTA sources found for BLAST database {database!r}; "
            "provide *_combined.fasta next to the DB or ensure blastdbcmd can list accessions"
        )
    dump_dir.mkdir(parents=True, exist_ok=True)
    accession_path = dump_dir / f"{Path(database).name}_accessions.txt"
    dump_blast_db_accessions(database, accession_path)
    # Accession dump cannot verify sequence-hash duplicates; ID match is enough
    # when the DB was built with panel accessions excluded.
    return _overlaps_from_accession_dump(accession_path, panel_by_id)


def assert_blast_dbs_exclude_panels(
    databases: Sequence[str | Path],
    targets: Sequence[Path],
    neighbors: Sequence[Path],
    *,
    dump_dir: Path | None = None,
) -> None:
    """Fail if any configured BLAST DB contains a target or neighbor duplicate."""
    target_ids, target_hashes = index_panel_sequences(targets, panel_label="target")
    neighbor_ids, neighbor_hashes = index_panel_sequences(neighbors, panel_label="neighbor")
    panel_by_id = {**target_ids, **neighbor_ids}
    panel_by_hash = {**target_hashes, **neighbor_hashes}

    problems: list[str] = []
    for database in databases:
        overlaps = find_blast_panel_duplicates(
            database, panel_by_id, panel_by_hash, dump_dir=dump_dir,
        )
        for message in overlaps:
            problems.append(f"BLAST DB {database}: {message}")

    if problems:
        preview = "; ".join(problems[:12])
        extra = f" (+{len(problems) - 12} more)" if len(problems) > 12 else ""
        raise RuntimeError(
            "BLAST database contains sequences that duplicate target/neighbor panels: "
            + preview
            + extra
        )