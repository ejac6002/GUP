# kmer_uniqueness.py — M.U.P. (Marker Uniquity Probability)
"""M.U.P. — Marker Uniquity Probability.

Discover marker regions shared by most targets and absent from neighbors using
packed canonical DNA k-mers (k ≤ 31). Speed path: collect representative
k-mers, find which of them occur in any neighbor, count every representative
k-mer across targets (saved as a per-base conservation track for primer
placement), then merge accepted stretches of neighbor-free k-mers. Panel scans
run in worker processes because the k-mer loop holds the GIL.
"""
from __future__ import annotations

import json
import logging
import math
from array import array
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .legacy_pipeline import (
    FastaRecord,
    PipelineError,
    assembly_accession,
    distinguishing_name,
    rank_targets_for_representative,
    read_fasta,
    write_fasta,
)
from .tool_output import (
    append_tool_output,
    mirror_file_to_tool_output,
    tool_output_enabled,
)

_BASE_TO_BITS = {
    ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3,
    ord("a"): 0, ord("c"): 1, ord("g"): 2, ord("t"): 3,
}
_COMPLEMENT = (3, 2, 1, 0)  # A↔T, C↔G for 2-bit codes

CONSERVATION_FILE = "mup_conservation.npz"
# Best run of 20 consecutive k-mers (~50 bp): room for one oligo, short enough to dodge SNPs.
CONSERVATION_WINDOW_KMERS = 20


@dataclass(frozen=True)
class UniqueRegion:
    contig: str
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive
    sequence: str
    discovery_target_fraction: float
    discovery_target_hits: int


def _validate_k(k: int) -> int:
    k = int(k)
    if k < 5 or k > 31:
        raise PipelineError(
            f"The uniqueness k-mer length is {k}, which is outside 5 to 31.",
            "Set uniqueness.k to a whole number from 5 to 31. 31 is the usual value.",
        )
    return k


def _iter_canonical_kmers(sequence: str, k: int):
    """Yield (0-based start, canonical packed k-mer) for ACGT windows only."""
    raw = sequence.encode("ascii", errors="ignore")
    if len(raw) < k:
        return
    mask = (1 << (2 * k)) - 1 if k < 32 else (1 << 64) - 1
    fwd = 0
    rev = 0
    filled = 0
    for i, byte in enumerate(raw):
        bits = _BASE_TO_BITS.get(byte)
        if bits is None:
            filled = 0
            fwd = 0
            rev = 0
            continue
        fwd = ((fwd << 2) | bits) & mask
        rev = (rev >> 2) | (_COMPLEMENT[bits] << (2 * (k - 1)))
        filled += 1
        if filled < k:
            continue
        start = i - k + 1
        yield start, fwd if fwd <= rev else rev


def _collect_path_kmers(path: Path, k: int) -> set[int]:
    found: set[int] = set()
    for record in read_fasta(path):
        for _, packed in _iter_canonical_kmers(record.sequence, k):
            found.add(packed)
    return found


def _query_kmers_in_path(path: Path, query: set[int], k: int) -> array:
    """Query k-mers present at least once in ``path`` (packed, as uint64)."""
    seen: set[int] = set()
    for record in read_fasta(path):
        for _, packed in _iter_canonical_kmers(record.sequence, k):
            if packed in query:
                seen.add(packed)
    return array("Q", seen)


# Set once per worker process by the pool initializer so each task only
# pickles an assembly path, not the multi-million k-mer query set.
_WORKER_QUERY: set[int] = set()
_WORKER_K = 31


def _init_query_worker(query: set[int], k: int) -> None:
    global _WORKER_QUERY, _WORKER_K
    _WORKER_QUERY = query
    _WORKER_K = k


def _query_worker_task(path: Path) -> array:
    return _query_kmers_in_path(path, _WORKER_QUERY, _WORKER_K)


def _scan_panel_for_query(
    paths: Sequence[Path],
    query: set[int],
    k: int,
    *,
    label: str,
    workers: int,
    on_hits: Callable[[array], None],
    on_progress: Callable[[int, int], None] | None,
    on_status: Callable[[str], None] | None,
) -> None:
    """Feed each assembly's present query k-mers to ``on_hits``."""
    total = len(paths)
    parallel = max(1, min(int(workers), total))
    done = 0

    def finished(path: Path, hits: array) -> None:
        nonlocal done
        on_hits(hits)
        done += 1
        if on_status is not None:
            on_status(f"MUP {label} {done}/{total}: {path.name}")
        if on_progress is not None:
            on_progress(done, total)

    if parallel == 1:
        for path in paths:
            finished(path, _query_kmers_in_path(path, query, k))
        return

    with ProcessPoolExecutor(
        max_workers=parallel,
        initializer=_init_query_worker,
        initargs=(query, k),
    ) as pool:
        futures = {pool.submit(_query_worker_task, path): path for path in paths}
        for future in as_completed(futures):
            finished(futures[future], future.result())


def build_neighbor_kmer_set(
    neighbor_paths: Sequence[Path],
    representative_kmers: set[int],
    k: int,
    *,
    workers: int = 1,
    on_progress: Callable[[int, int], None] | None = None,
    on_status: Callable[[str], None] | None = None,
) -> set[int]:
    """Representative k-mers that occur in at least one neighbor assembly.

    Only representative k-mers are ever looked up against neighbors, so the
    rest of each neighbor's k-mers never need to leave the worker.
    """
    k = _validate_k(k)
    neighbors = list(neighbor_paths)
    shared: set[int] = set()
    if not neighbors or not representative_kmers:
        return shared
    _scan_panel_for_query(
        neighbors, representative_kmers, k,
        label="neighbor", workers=workers, on_hits=shared.update,
        on_progress=on_progress, on_status=on_status,
    )
    return shared


def count_targets_for_candidates(
    target_paths: Sequence[Path],
    candidates: set[int],
    k: int,
    *,
    workers: int = 1,
    on_progress: Callable[[int, int], None] | None = None,
    on_status: Callable[[str], None] | None = None,
) -> dict[int, int]:
    """Map candidate k-mer → number of target genomes containing it."""
    k = _validate_k(k)
    targets = list(target_paths)
    if not targets or not candidates:
        return {}
    totals: Counter[int] = Counter()
    _scan_panel_for_query(
        targets, candidates, k,
        label="target", workers=workers, on_hits=totals.update,
        on_progress=on_progress, on_status=on_status,
    )
    return dict(totals)


def _min_hits_for_fraction(n_targets: int, min_target_fraction: float) -> int:
    threshold = float(min_target_fraction)
    if not 0.0 < threshold <= 1.0:
        raise PipelineError(
            f"The target fraction is {threshold}, which is outside 0 to 1.",
            "Set uniqueness.min_target_fraction between 0 and 1. "
            "1.00 means the region must be in every target genome.",
        )
    return max(1, int(math.ceil(threshold * n_targets - 1e-12)))


def _accepted_starts_on_sequence(
    sequence: str,
    target_counts: dict[int, int],
    neighbor_kmers: set[int],
    *,
    k: int,
    min_hits_needed: int,
) -> list[tuple[int, int]]:
    """Return (0-based start, hit count) for k-mers that pass the uniqueness gate."""
    accepted: list[tuple[int, int]] = []
    for start, packed in _iter_canonical_kmers(sequence, k):
        if packed in neighbor_kmers:
            continue
        hits = target_counts.get(packed, 0)
        if hits < min_hits_needed:
            continue
        accepted.append((start, hits))
    return accepted


def _neighbor_kmer_starts(sequence: str, neighbor_kmers: set[int], k: int) -> set[int]:
    """0-based starts whose k-mer occurs in at least one neighbor."""
    if not neighbor_kmers:
        return set()
    return {
        start
        for start, packed in _iter_canonical_kmers(sequence, k)
        if packed in neighbor_kmers
    }


def _gap_contains_neighbor(prev: int, start: int, neighbor_starts: set[int]) -> bool:
    """True when a skipped k-mer start between two accepted starts is in a neighbor."""
    return any(pos in neighbor_starts for pos in range(prev + 1, start))


def _merge_accepted_stretches(
    sequence: str,
    accepted: Sequence[tuple[int, int]],
    *,
    contig: str,
    k: int,
    n_targets: int,
    min_len: int,
    max_gap: int = 0,
    neighbor_starts: set[int] | None = None,
) -> list[UniqueRegion]:
    """Merge accepted k-mer starts into regions; allow gaps of ≤ max_gap bases.

    A gap that contains a neighbor k-mer is a hard split. The unique stretch
    on each side is kept on its own, so neighbor sequence in between cannot
    pull the island into a longer region that later filters throw out.
    """
    if not accepted:
        return []
    blocked = neighbor_starts or set()
    regions: list[UniqueRegion] = []
    run_start = accepted[0][0]
    prev = run_start
    hit_list = [accepted[0][1]]
    gap = max(0, int(max_gap))

    def flush(last_start: int, hits: list[int], rs: int) -> None:
        start_1 = rs + 1
        end_1 = last_start + k
        length = end_1 - start_1 + 1
        if length < min_len:
            return
        seq = sequence[rs:end_1]
        if len(seq) != length:
            return
        min_h = min(hits) if hits else 0
        regions.append(
            UniqueRegion(
                contig=contig,
                start=start_1,
                end=end_1,
                sequence=seq,
                discovery_target_fraction=min_h / n_targets,
                discovery_target_hits=min_h,
            )
        )

    for start, hits in accepted[1:]:
        # Consecutive starts differ by 1; a skipped base widens the start gap by 1.
        # Neighbor k-mers in that skip end the region even when the skip is short.
        if start - prev <= 1 + gap and not _gap_contains_neighbor(prev, start, blocked):
            prev = start
            hit_list.append(hits)
            continue
        flush(prev, hit_list, run_start)
        run_start = start
        prev = start
        hit_list = [hits]
    flush(prev, hit_list, run_start)
    return regions


def discover_unique_regions_on_representative(
    representative: Path,
    target_counts: dict[int, int],
    neighbor_kmers: set[int],
    *,
    k: int,
    n_targets: int,
    min_target_fraction: float,
    min_region_length: int,
    max_gap: int = 0,
) -> list[UniqueRegion]:
    """Walk the representative and merge stretches meeting the uniqueness gate.

    ``max_gap`` allows up to that many skipped bases between accepted k-mer
    starts (0 = strict consecutive). A skip that includes a neighbor k-mer
    starts a new region, so the unique island is not glued to sequence that
    matches a neighbor. Other skips are still included in the region.
    """
    k = _validate_k(k)
    if n_targets <= 0:
        raise PipelineError(
            "M.U.P. has no target genomes to scan.",
            "Put at least one FASTA file in the target folder.",
        )
    min_len = max(1, int(min_region_length))
    min_hits_needed = _min_hits_for_fraction(n_targets, min_target_fraction)

    regions: list[UniqueRegion] = []
    for record in read_fasta(representative):
        contig = record.id.split()[0]
        sequence = record.sequence.upper()
        accepted = _accepted_starts_on_sequence(
            sequence,
            target_counts,
            neighbor_kmers,
            k=k,
            min_hits_needed=min_hits_needed,
        )
        regions.extend(
            _merge_accepted_stretches(
                sequence,
                accepted,
                contig=contig,
                k=k,
                n_targets=n_targets,
                min_len=min_len,
                max_gap=max_gap,
                neighbor_starts=_neighbor_kmer_starts(sequence, neighbor_kmers, k),
            )
        )
    return regions


def summarize_acceptance_diagnostics(
    representative: Path,
    target_counts: dict[int, int],
    neighbor_kmers: set[int],
    *,
    k: int,
    n_targets: int,
    min_region_length: int,
    probe_fractions: Sequence[float] | None = None,
) -> dict:
    """Summarize hit distribution and longest stretches at probe fractions."""
    k = _validate_k(k)
    hit_values = sorted(target_counts.values())
    max_hits = hit_values[-1] if hit_values else 0
    max_frac = (max_hits / n_targets) if n_targets else 0.0

    def percentile(p: float) -> int:
        if not hit_values:
            return 0
        index = min(len(hit_values) - 1, int(round(p / 100.0 * (len(hit_values) - 1))))
        return hit_values[index]

    if probe_fractions is None:
        base = [0.95, 0.90, 0.85, 0.80, 0.70, 0.50]
        # Always probe at/under the best observed presence so suggestions stay useful.
        if max_frac > 0:
            rounded = math.floor(max_frac * 100) / 100.0
            for delta in (0.0, 0.05, 0.10):
                candidate = max(0.01, round(rounded - delta, 2))
                if candidate not in base:
                    base.append(candidate)
        probe_fractions = tuple(sorted({float(x) for x in base}, reverse=True))

    probes: list[dict] = []
    for frac in probe_fractions:
        if not 0.0 < float(frac) <= 1.0:
            continue
        regions = discover_unique_regions_on_representative(
            representative,
            target_counts,
            neighbor_kmers,
            k=k,
            n_targets=n_targets,
            min_target_fraction=float(frac),
            min_region_length=1,
        )
        lengths = [region.end - region.start + 1 for region in regions]
        probes.append(
            {
                "min_target_fraction": float(frac),
                "min_hits_needed": _min_hits_for_fraction(n_targets, float(frac)),
                "n_stretches": len(regions),
                "longest_bp": max(lengths) if lengths else 0,
                "regions_ge_min_length": sum(
                    1 for length in lengths if length >= min_region_length
                ),
            }
        )

    return {
        "n_targets": n_targets,
        "candidate_keys_with_hits": len(hit_values),
        "max_hits": max_hits,
        "max_hit_fraction": max_frac,
        "hit_percentiles": {
            str(p): percentile(p) for p in (50, 75, 90, 95, 99, 100)
        },
        "probes": probes,
    }


def _suggest_threshold_from_diagnostics(
    diagnostics: dict,
    *,
    configured_fraction: float,
    min_region_length: int,
) -> float | None:
    """Pick the highest probe fraction that still yields ≥1 region of min length."""
    best: float | None = None
    for probe in diagnostics.get("probes") or []:
        frac = float(probe.get("min_target_fraction") or 0.0)
        if frac >= configured_fraction:
            continue
        if int(probe.get("regions_ge_min_length") or 0) > 0:
            if best is None or frac > best:
                best = frac
    if best is not None:
        return best
    # Fall back: any probe with a stretch at all (even short).
    for probe in diagnostics.get("probes") or []:
        frac = float(probe.get("min_target_fraction") or 0.0)
        if int(probe.get("longest_bp") or 0) >= min_region_length and (
            best is None or frac > best
        ):
            best = frac
    return best


def targets_missing_sequences(
    sequences: Sequence[str],
    target_paths: Sequence[Path],
    *,
    k: int = 31,
) -> list[str]:
    """Name the targets in which each sequence is not intact.

    A target is listed when any canonical k-mer of the sequence is absent, so
    the exact region does not occur there. Each entry is ``accession (isolate or
    strain)``, without the species name repeated on every genome. An empty string means every target
    contains every k-mer. Sequences are checked in one pass over each genome.
    """
    k = _validate_k(k)
    region_kmers: list[set[int]] = []
    union: set[int] = set()
    for sequence in sequences:
        kmers = {kmer for _, kmer in _iter_canonical_kmers(sequence, k)}
        region_kmers.append(kmers)
        union.update(kmers)
    missing: list[list[str]] = [[] for _ in sequences]
    if union:
        for path in target_paths:
            seen: set[int] = set()
            try:
                records = list(read_fasta(path))
            except OSError:
                records = []
            header = records[0].description if records else ""
            for record in records:
                for _, kmer in _iter_canonical_kmers(record.sequence, k):
                    if kmer in union:
                        seen.add(kmer)
            if all(kmers <= seen for kmers in region_kmers if kmers):
                continue
            accession = assembly_accession(path.name)
            name = distinguishing_name(header) if header else ""
            label = f"{accession} ({name})" if name else accession
            for index, kmers in enumerate(region_kmers):
                if not kmers or not kmers <= seen:
                    missing[index].append(label)
    return ["; ".join(labels) for labels in missing]


def regions_to_fasta_records(regions: Sequence[UniqueRegion]) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    for region in regions:
        header_id = f"{region.contig}_({region.start}..{region.end})"
        records.append(FastaRecord(header_id, header_id, region.sequence))
    return records


def _neighbor_covered_bases(
    sequence: str,
    neighbor_kmers: set[int],
    k: int,
    target_counts: dict[int, int] | None = None,
    n_targets: int | None = None,
) -> np.ndarray:
    """1 where a base should be kept free of oligos because a neighbor carries that word.

    A neighbor word paints every base it covers. A word that is in every target
    and in no neighbor paints those bases back: the neighbor word hangs into the
    next oligo, and that oligo is still present in every target.
    """
    covered = np.zeros(len(sequence), dtype=np.uint8)
    protect = np.zeros(len(sequence), dtype=np.uint8)
    if not neighbor_kmers and not target_counts:
        return covered
    full = int(n_targets or 0)
    for start, packed in _iter_canonical_kmers(sequence, k):
        if neighbor_kmers and packed in neighbor_kmers:
            covered[start:start + k] = 1
        elif full and target_counts is not None and target_counts.get(packed, 0) >= full:
            protect[start:start + k] = 1
    covered[protect.astype(bool)] = 0
    return covered


def build_shared_site_track(
    representative: Path,
    target_paths: Sequence[Path],
    neighbor_paths: Sequence[Path],
    *,
    site_length: int,
    workers: int = 1,
    on_status: Callable[[str], None] | None = None,
    on_progress: Callable[[int, int], None] | None = None,
) -> ConservationTrack | None:
    """Track of primer-length words that are in every target and in no neighbor.

    M.U.P. often counts a longer word than a primer. A site that is identical
    in every target, and shorter than that word, then contains no accepted
    k-mer, so the main track never shows it. Counting at the primer length
    makes that site visible. A mutation between two sites leaves a gap, so
    the sites stay separate and the sequence between them is not treated as
    part of either primer.
    """
    k = _validate_k(min(31, max(5, int(site_length))))
    targets = [Path(path) for path in target_paths]
    if not targets:
        return None
    representative_kmers = _collect_path_kmers(representative, k)
    if not representative_kmers:
        return None

    def status(message: str) -> None:
        if on_status is not None:
            on_status(message)

    status(
        f"shared primer sites: {k}-base words across {len(targets)} target(s) "
        f"and {len(neighbor_paths)} neighbor(s)"
    )
    n_panel = len(neighbor_paths) + len(targets)

    def neighbor_progress(done: int, _total: int) -> None:
        if on_progress is not None and n_panel:
            on_progress(done, n_panel)

    def target_progress(done: int, _total: int) -> None:
        if on_progress is not None and n_panel:
            on_progress(len(neighbor_paths) + done, n_panel)

    neighbor_kmers = build_neighbor_kmer_set(
        neighbor_paths, representative_kmers, k,
        workers=workers, on_status=on_status, on_progress=neighbor_progress,
    )
    target_counts = count_targets_for_candidates(
        targets, representative_kmers, k,
        workers=workers, on_status=on_status, on_progress=target_progress,
    )
    n_targets = len(targets)
    hits_by_name: dict[str, np.ndarray] = {}
    blocked_by_name: dict[str, np.ndarray] = {}
    for record in read_fasta(representative):
        sequence = record.sequence.upper()
        name = record.id.split()[0]
        hits = np.zeros(len(sequence), dtype=np.uint16)
        for start, packed in _iter_canonical_kmers(sequence, k):
            hits[start] = target_counts.get(packed, 0)
        hits_by_name[name] = hits
        blocked_by_name[name] = _neighbor_covered_bases(
            sequence, neighbor_kmers, k, target_counts=target_counts, n_targets=n_targets,
        )
    usable = sum(
        1 for packed, count in target_counts.items()
        if count >= n_targets and packed not in neighbor_kmers
    )
    status(f"shared primer sites: {usable} word(s) of {k} bases in every target and in no neighbor")
    return ConservationTrack(hits_by_name, n_targets, k, blocked_by_name)


def write_conservation_track(
    representative: Path,
    target_counts: dict[int, int],
    path: Path,
    *,
    k: int,
    n_targets: int,
    neighbor_kmers: set[int] | None = None,
) -> Path:
    """Save, per representative contig, how many targets contain the k-mer starting at each base.

    When ``neighbor_kmers`` is given, also save which bases are covered by a
    word that occurs in a neighbor, so Primer3 can keep primers off that sequence.
    A base covered by a word present in every target is left clear: a neighbor
    word that only hangs into that oligo does not remove it.
    """
    names: list[str] = []
    arrays: dict[str, np.ndarray] = {}
    blocked = neighbor_kmers or set()
    for index, record in enumerate(read_fasta(representative)):
        sequence = record.sequence.upper()
        hits = np.zeros(len(sequence), dtype=np.uint16)
        for start, packed in _iter_canonical_kmers(sequence, k):
            hits[start] = target_counts.get(packed, 0)
        names.append(record.id.split()[0])
        arrays[f"c{index}"] = hits
        if neighbor_kmers is not None:
            arrays[f"n{index}"] = _neighbor_covered_bases(
                sequence, blocked, k, target_counts=target_counts, n_targets=n_targets,
            )
    np.savez_compressed(
        path, contigs=np.array(names), n_targets=n_targets, k=k, **arrays,
    )
    return path


@dataclass(frozen=True)
class ConservationTrack:
    """Per-base target conservation on the representative, from M.U.P.'s k-mer counts.

    A target containing a k-mer contains every oligo inside it, so the k-mer
    counts give lower bounds on how many targets carry an oligo exactly.
    """

    kmer_hits: dict[str, np.ndarray]
    n_targets: int
    k: int
    neighbor_bases: dict[str, np.ndarray] = field(default_factory=dict)

    @classmethod
    def load(cls, path: Path) -> "ConservationTrack":
        with np.load(path) as data:
            names = [str(name) for name in data["contigs"]]
            hits = {name: data[f"c{index}"] for index, name in enumerate(names)}
            neighbor = {
                name: data[f"n{index}"]
                for index, name in enumerate(names)
                if f"n{index}" in data.files
            }
            return cls(hits, int(data["n_targets"]), int(data["k"]), neighbor)

    def neighbor_spans(self, contig: str, left: int, right: int) -> list[tuple[int, int]]:
        """``(offset, length)`` runs in 0-based ``[left, right)`` covered by a neighbor k-mer."""
        covered = self.neighbor_bases.get(contig)
        if covered is None or left < 0 or right > len(covered) or right <= left:
            return []
        spans: list[tuple[int, int]] = []
        run_start = None
        for offset, flagged in enumerate(covered[left:right].tolist()):
            if flagged and run_start is None:
                run_start = offset
            elif not flagged and run_start is not None:
                spans.append((run_start, offset - run_start))
                run_start = None
        if run_start is not None:
            spans.append((run_start, len(covered[left:right]) - run_start))
        return spans

    def shared_runs(
        self, contig: str, min_length: int, min_count: int | None = None,
    ) -> list[tuple[int, int]]:
        """0-based ``[start, end)`` runs covered by words in enough targets and in no neighbor.

        ``min_count`` defaults to every target. A base counts when some k-mer
        covering it meets that count and the neighbor mask is clear across that
        k-mer. Without a neighbor mask there is no way to tell those words from
        a word that is also in a neighbor.
        """
        return [
            (start, end)
            for start, end, _support in self.scored_runs(contig, min_length, min_count)
        ]

    def scored_runs(
        self, contig: str, min_length: int, min_count: int | None = None,
    ) -> list[tuple[int, int, int]]:
        """Like ``shared_runs``, with the most targets carrying any word in the run."""
        hits = self.kmer_hits.get(contig)
        blocked = self.neighbor_bases.get(contig)
        if hits is None or blocked is None or not self.n_targets or self.k < 1:
            return []
        need = int(self.n_targets if min_count is None else min_count)
        if need < 1:
            return []
        covered = np.zeros(len(hits), dtype=np.uint8)
        strength = np.zeros(len(hits), dtype=np.uint16)
        k = int(self.k)
        for start in range(len(hits) - k + 1):
            count = int(hits[start])
            if count < need or int(blocked[start:start + k].sum()) != 0:
                continue
            covered[start:start + k] = 1
            strength[start:start + k] = np.maximum(strength[start:start + k], count)
        runs: list[tuple[int, int, int]] = []
        run_start = None
        for index, flagged in enumerate(covered.tolist()):
            if flagged and run_start is None:
                run_start = index
            elif not flagged and run_start is not None:
                if index - run_start >= min_length:
                    runs.append((run_start, index, int(strength[run_start:index].max())))
                run_start = None
        if run_start is not None and len(covered) - run_start >= min_length:
            runs.append((run_start, len(covered), int(strength[run_start:].max())))
        return runs

    def base_fractions(self, contig: str, start: int, end: int) -> np.ndarray | None:
        """Share of targets for each base in 0-based ``[start, end)``: best k-mer covering it."""
        hits = self.kmer_hits.get(contig)
        if hits is None or start < 0 or end > len(hits) or end <= start:
            return None
        low = max(0, start - self.k + 1)
        pad = self.k - 1 - (start - low)
        padded = np.concatenate([np.zeros(pad, dtype=hits.dtype), hits[low:end]])
        return sliding_window_view(padded, self.k).max(axis=1) / self.n_targets

    def oligo_fraction(self, contig: str, start: int, end: int) -> float | None:
        """Lower bound on the share of targets carrying 0-based ``[start, end)`` exactly."""
        hits = self.kmer_hits.get(contig)
        if hits is None or start < 0 or end > len(hits) or end <= start:
            return None
        if end - start > self.k:
            return None
        first = max(0, end - self.k)
        last = min(start, len(hits) - self.k)
        if last < first:
            return 0.0
        return int(hits[first:last + 1].max()) / self.n_targets

    def region_fraction(
        self, contig: str, start: int, end: int, window: int = CONSERVATION_WINDOW_KMERS,
    ) -> float | None:
        """Conservation of 1-based ``start..end``: the best ``window`` k-mers' weakest share."""
        hits = self.kmer_hits.get(contig)
        if hits is None or start < 1 or end > len(hits):
            return None
        kmers = hits[start - 1:end - self.k + 1]
        if kmers.size == 0:
            return None
        width = min(window, kmers.size)
        return float(sliding_window_view(kmers, width).min(axis=1).max()) / self.n_targets


def _resolve_representative(
    targets: Sequence[Path],
    representative: str | Path | None,
) -> Path:
    if representative is not None and Path(representative).is_file():
        return Path(representative)
    rep_name = Path(representative).name if representative else None
    if rep_name:
        matches = [path for path in targets if path.name == rep_name]
        if len(matches) == 1:
            return matches[0]
        if not matches:
            raise PipelineError(
                f"The coordinate reference {rep_name} is not in the target folder.",
                "Set Coordinate reference to the file name of one genome in the target folder, "
                "or leave it blank to use the longest target.",
            )
        raise PipelineError(
            f"The coordinate reference {rep_name} matches more than one target file.",
            "Keep only one file with that name in the target folder.",
        )
    return rank_targets_for_representative(list(targets))[0]


def _offset_progress(
    on_progress: Callable[[int, int], None] | None,
    *,
    offset: int,
    grand_total: int,
) -> Callable[[int, int], None] | None:
    """Map a local 1..n callback onto a global done/grand_total scale."""
    if on_progress is None:
        return None

    def callback(done: int, _local_total: int) -> None:
        on_progress(min(grand_total, offset + max(0, int(done))), grand_total)

    return callback


def run_kmer_uniqueness(
    target_paths: Sequence[Path],
    neighbor_paths: Sequence[Path],
    work: Path,
    *,
    k: int = 31,
    min_target_fraction: float = 0.95,
    min_region_length: int = 100,
    max_gap: int = 0,
    representative: str | Path | None = None,
    workers: int = 1,
    on_status: Callable[[str], None] | None = None,
    on_progress: Callable[[int, int], None] | None = None,
) -> Path:
    """Discover unique regions and write ``work/unique_regions.fasta``.

    Also writes ``work/kmer_uniqueness_stats.json`` with discovery fractions.

    ``on_progress(done, total)`` uses one continuous scale across phases:
    representative k-mers → neighbor scan → target counts → merge
    (total = n_neighbors + n_targets + 2).
    """
    k = _validate_k(k)
    targets = [Path(path) for path in target_paths]
    neighbors = [Path(path) for path in neighbor_paths]
    if not targets:
        raise PipelineError(
            "M.U.P. has no target genomes.",
            "Put at least one FASTA file (.fa, .fna, or .fasta) directly in the target folder.",
        )
    if not neighbors:
        raise PipelineError(
            "M.U.P. has no neighbor genomes.",
            "Put at least one FASTA file (.fa, .fna, or .fasta) directly in the neighbor folder. "
            "Do not include the target species there.",
        )

    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    output = work / "unique_regions.fasta"
    stats_path = work / "kmer_uniqueness_stats.json"
    rep_path = _resolve_representative(targets, representative)

    n_neighbors = len(neighbors)
    n_targets = len(targets)
    # Continuous bar units: +1 representative | neighbors | targets | +1 merge.
    grand_total = n_neighbors + n_targets + 2

    def emit_progress(done: int) -> None:
        if on_progress is not None:
            on_progress(min(grand_total, max(0, done)), grand_total)

    def status(message: str) -> None:
        logging.info("%s", message)
        # Prefer on_status (bar.print mirrors to tool_output when enabled).
        if on_status is not None:
            on_status(message)
        elif tool_output_enabled():
            append_tool_output(message)

    def detail(message: str) -> None:
        """Per-genome progress: tool_output only (avoids flooding the sticky bar)."""
        logging.info("%s", message)
        if tool_output_enabled():
            append_tool_output(message)

    status("===== M.U.P. (Marker Uniquity Probability) =====")

    status(
        f"M.U.P. (Marker Uniquity Probability): k={k}, "
        f"min_target_fraction={min_target_fraction}, "
        f"min_region_length={min_region_length}, representative={rep_path.name}"
    )
    emit_progress(0)

    status("collecting representative k-mers")
    representative_kmers = _collect_path_kmers(rep_path, k)
    status(f"representative k-mers: {len(representative_kmers):,}")
    emit_progress(1)

    status(
        f"scanning {n_neighbors} neighbor assemblies for representative k-mers "
        f"(workers={max(1, int(workers))})"
    )
    neighbor_kmers = build_neighbor_kmer_set(
        neighbors,
        representative_kmers,
        k,
        workers=workers,
        on_progress=_offset_progress(
            on_progress, offset=1, grand_total=grand_total,
        ),
        on_status=detail,
    )
    status(f"representative k-mers also in neighbors: {len(neighbor_kmers):,}")
    emit_progress(n_neighbors + 1)

    candidates = representative_kmers - neighbor_kmers
    status(f"candidate k-mers (rep − neighbors): {len(candidates):,}")
    if not candidates:
        raise PipelineError(
            "Every 31-base word on the coordinate reference also appears in a neighbor genome, "
            "so nothing unique is left.",
            "Remove genomes of the target species from the neighbor folder. "
            "Neighbors should be related species, not more copies of the organism you are designing for.",
        )

    # Neighbor-shared k-mers are counted too. Bases that belong only to those
    # words are saved on the conservation track so Primer3 will not place an
    # oligo on them. A word present in every target stays available.
    status(
        f"counting all representative k-mers across {n_targets} target(s) "
        f"(workers={max(1, int(workers))})"
    )
    target_counts = count_targets_for_candidates(
        targets,
        representative_kmers,
        k,
        workers=workers,
        on_progress=_offset_progress(
            on_progress,
            offset=n_neighbors + 1,
            grand_total=grand_total,
        ),
        on_status=detail,
    )
    del representative_kmers
    emit_progress(n_neighbors + 1 + n_targets)

    write_conservation_track(
        rep_path, target_counts, work / CONSERVATION_FILE,
        k=k, n_targets=n_targets, neighbor_kmers=neighbor_kmers,
    )
    status(f"per-base target conservation → {CONSERVATION_FILE}")

    status("merging accepted stretches on representative")
    regions = discover_unique_regions_on_representative(
        rep_path,
        target_counts,
        neighbor_kmers,
        k=k,
        n_targets=n_targets,
        min_target_fraction=min_target_fraction,
        min_region_length=min_region_length,
        max_gap=max_gap,
    )
    if not regions:
        status("no regions met the configured gate; writing acceptance diagnostics")
        diagnostics = summarize_acceptance_diagnostics(
            rep_path,
            target_counts,
            neighbor_kmers,
            k=k,
            n_targets=n_targets,
            min_region_length=min_region_length,
        )
        suggested = _suggest_threshold_from_diagnostics(
            diagnostics,
            configured_fraction=float(min_target_fraction),
            min_region_length=min_region_length,
        )
        fail_stats = {
            "method": "mup",
            "method_name": "M.U.P.",
            "method_full_name": "Marker Uniquity Probability",
            "status": "no_regions",
            "k": k,
            "min_target_fraction": min_target_fraction,
            "min_region_length": min_region_length,
            "max_gap": int(max_gap),
            "representative": rep_path.name,
            "n_targets": n_targets,
            "n_neighbors": n_neighbors,
            "neighbor_shared_kmers": len(neighbor_kmers),
            "candidate_kmers": len(candidates),
            "regions": [],
            "diagnostics": diagnostics,
            "suggested_min_target_fraction": suggested,
        }
        stats_path.write_text(json.dumps(fail_stats, indent=2) + "\n", encoding="utf-8")
        if tool_output_enabled():
            mirror_file_to_tool_output(stats_path, label="mup-stats")
        probe_bits = []
        for probe in diagnostics.get("probes") or []:
            probe_bits.append(
                f"{100 * float(probe['min_target_fraction']):.0f}%→"
                f"longest {int(probe['longest_bp'])} bp "
                f"({int(probe['regions_ge_min_length'])} ≥{min_region_length} bp)"
            )
        detail_line = "; ".join(probe_bits[:4])
        problem = (
            f"M.U.P. found no regions of at least {min_region_length} bp that are in "
            f"at least {100 * min_target_fraction:.0f}% of the target genomes and in no neighbor. "
            f"The best presence was {diagnostics.get('max_hits', 0)} of {n_targets} targets"
            + (f" ({detail_line})" if detail_line else "")
            + "."
        )
        if suggested is not None:
            fix = (
                f"Set the target fraction to {suggested:.2f} or lower, or lower the minimum region length. "
                f"The details are in {stats_path.name}."
            )
        else:
            fix = (
                "Lower the target fraction or the minimum region length. "
                "If the neighbors include the target species, remove those files. "
                f"The details are in {stats_path.name}."
            )
        raise PipelineError(problem, fix)

    records = regions_to_fasta_records(regions)
    write_fasta(records, output)
    stats = {
        "method": "mup",
        "method_name": "M.U.P.",
        "method_full_name": "Marker Uniquity Probability",
        "k": k,
        "min_target_fraction": min_target_fraction,
        "min_region_length": min_region_length,
        "max_gap": int(max_gap),
        "representative": rep_path.name,
        "n_targets": n_targets,
        "n_neighbors": n_neighbors,
        "neighbor_shared_kmers": len(neighbor_kmers),
        "candidate_kmers": len(candidates),
        "regions": [
            {
                "id": f"{region.contig}_({region.start}..{region.end})",
                "contig": region.contig,
                "start": region.start,
                "end": region.end,
                "length": region.end - region.start + 1,
                "discovery_target_fraction": region.discovery_target_fraction,
                "discovery_target_hits": region.discovery_target_hits,
            }
            for region in regions
        ],
    }
    stats_path.write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    lengths = [region.end - region.start + 1 for region in regions]
    fractions = [region.discovery_target_fraction for region in regions]
    status(
        f"M.U.P. summary: {len(regions)} region(s); "
        f"length {min(lengths)}–{max(lengths)} bp "
        f"(median {sorted(lengths)[len(lengths) // 2]} bp); "
        f"target presence {min(fractions):.1%}–{max(fractions):.1%}; "
        f"{len(candidates):,} candidate k-mers; "
        f"{len(neighbor_kmers):,} representative k-mers in neighbors → {output.name}"
    )
    if tool_output_enabled():
        for region in regions[:20]:
            rid = f"{region.contig}_({region.start}..{region.end})"
            length = region.end - region.start + 1
            append_tool_output(
                f"  {rid}: {length} bp, "
                f"{region.discovery_target_hits}/{n_targets} targets "
                f"({region.discovery_target_fraction:.1%})"
            )
        if len(regions) > 20:
            append_tool_output(f"  … +{len(regions) - 20} more region(s)")
        mirror_file_to_tool_output(stats_path, label="mup-stats")
    emit_progress(grand_total)
    status(f"M.U.P.: {len(regions)} region(s) → {output.name}")
    return output
