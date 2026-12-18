#training_log.py - keep the latest row per tested primer pair in a TSV for later model training.

from __future__ import annotations
import argparse, csv, datetime as dt, hashlib, json, re
from collections.abc import Iterable, Sequence
from pathlib import Path

RUN_ID_FILE = "training_run_id.txt"
# Shared Primer3 templates are not a M.U.P. region; the id carries the genome span.
_SHARED_SPAN = re.compile(r"(?:^|\|)shared\|(?P<contig>.+):(?P<start>\d+)\.\.(?P<end>\d+)$")
_COMPLEMENT = str.maketrans("ACGTRYKMBDHVN", "TGCAYRMKVHDBN")

# Features are limited to values known before SeqKit runs, so a model can rank regions for testing.
FEATURE_FIELDS = [
    "mup_length", "marker_gc", "mappability_mean", "mup_conservation_pct",
    "left_tm", "right_tm", "internal_tm", "left_gc", "right_gc", "penalty",
    "amplicon_length", "template_gc", "has_probe",
]
# Exact whole-region target presence, logged by runs before the conservation track; kept, not modelled.
RETIRED_FIELDS = ["mup_presence_pct"]
LABEL_FIELDS = [
    "test_errors", "strict_sensitivity", "tolerant_sensitivity",
    "off_target_count", "blast_off_target_hits", "pass",
]
TRAINING_FIELDS = [
    "run_id", "logged_at", "design_fingerprint", "target_label", "selected_by", "guppy_score",
    "candidate_id", "template_id", "contig", "start_pos", "end_pos",
    *FEATURE_FIELDS, *RETIRED_FIELDS, *LABEL_FIELDS,
]
# Same pair identity Guppy uses: marker coordinates plus the Primer3 features.
PAIR_FIELDS = [f for f in FEATURE_FIELDS if f not in ("mappability_mean", "mup_conservation_pct")]


def design_fingerprint(design_key: dict) -> str:
    """Short hash of the design settings; rows sharing it were produced under the same rules."""
    # Region selection changes which pairs are tested, not whether a tested pair passes.
    rules = {key: value for key, value in design_key.items() if key != "region_selection"}
    canonical = json.dumps(rules, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:12]


def _blank(value) -> bool:
    return value is None or value == ""


def _first(row: dict, *keys):
    for key in keys:
        if not _blank(row.get(key)):
            return row[key]
    return ""


def _gc_pct(sequence: str) -> float | str:
    if not sequence:
        return ""
    sequence = sequence.upper()
    return round(100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence), 2)


def marker_key(template_id: str) -> str:
    """Marker coordinates without the per-run region_N prefix."""
    return str(template_id or "").split("|", 1)[-1]


def pair_key(row: dict) -> tuple:
    """Identity of a tested pair: the marker plus the Primer3 features."""
    return (marker_key(row.get("template_id")), tuple(str(row.get(f, "") or "") for f in PAIR_FIELDS))


def shared_span(template_id: str) -> tuple[str, int, int] | None:
    """1-based inclusive contig span from a ``shared|contig:start..end`` template id."""
    match = _SHARED_SPAN.search(str(template_id or "").strip())
    if match is None:
        return None
    start, end = int(match.group("start")), int(match.group("end"))
    if end < start:
        return None
    return match.group("contig"), start, end


def _amplicon_sequence(row: dict) -> str:
    sequence = str(row.get("sequence") or "")
    if sequence:
        return sequence
    template = str(row.get("template_sequence") or "").upper()
    if not template:
        return ""
    left_start, right_start = row.get("left_start"), row.get("right_start")
    if _blank(left_start) or _blank(right_start):
        left = str(row.get("left") or "").upper()
        right = str(row.get("right") or "").upper()
        if not left or not right:
            return template
        left_at = template.find(left)
        right_site = right.translate(_COMPLEMENT)[::-1]
        right_at = template.find(right_site)
        if left_at < 0 or right_at < 0:
            return template
        left_start, right_start = left_at, right_at + len(right) - 1
    left_start, right_start = int(left_start), int(right_start)
    if right_start < left_start or left_start < 0 or right_start >= len(template):
        return template
    return template[left_start:right_start + 1]


def fill_shared_marker_fields(row: dict) -> dict:
    """Fill contig, coordinates, and marker sequence for a forced shared template."""
    filled = dict(row)
    span = shared_span(filled.get("template_id"))
    if span is None:
        return filled
    contig, start, end = span
    if _blank(filled.get("contig")):
        filled["contig"] = contig
    if _blank(filled.get("start_pos")):
        filled["start_pos"] = start
    if _blank(filled.get("end_pos")):
        filled["end_pos"] = end
    if _blank(filled.get("mup_length")):
        filled["mup_length"] = end - start + 1
    if _blank(filled.get("sequence")):
        sequence = _amplicon_sequence(filled)
        if sequence:
            filled["sequence"] = sequence
    return filled


def training_row(
    row: dict, *, run_id: str, fingerprint: str, target_label: str, logged_at: str,
) -> dict:
    """Map a results row (current or older column names) onto TRAINING_FIELDS."""
    row = fill_shared_marker_fields(row)
    start, end = row.get("start_pos"), row.get("end_pos")
    sequence = str(row.get("sequence") or "")
    mup_length = _first(row, "mup_length", "marker_length")
    if _blank(mup_length):
        if not _blank(start) and not _blank(end):
            mup_length = int(end) - int(start) + 1
        elif sequence:
            mup_length = len(sequence)
    template_gc = row.get("template_gc_content")
    if _blank(template_gc) and row.get("template_sequence"):
        template_gc = _gc_pct(str(row["template_sequence"]))
    elif not _blank(template_gc):
        template_gc = round(100.0 * float(template_gc), 2)
    passed = row.get("pass")
    return {
        "run_id": run_id,
        "logged_at": logged_at,
        "design_fingerprint": fingerprint,
        "target_label": target_label,
        "selected_by": row.get("selected_by") or "penalty",
        "guppy_score": _first(row, "guppy_score"),
        "candidate_id": row.get("candidate_id", ""),
        "template_id": row.get("template_id", ""),
        "contig": row.get("contig", ""),
        "start_pos": "" if _blank(start) else start,
        "end_pos": "" if _blank(end) else end,
        "mup_length": mup_length,
        "marker_gc": _gc_pct(sequence),
        "mappability_mean": _first(row, "mappability_mean"),
        "mup_conservation_pct": _first(row, "mup_conservation_pct"),
        "left_tm": _first(row, "left_tm"),
        "right_tm": _first(row, "right_tm"),
        "internal_tm": _first(row, "internal_tm"),
        "left_gc": _first(row, "left_gc"),
        "right_gc": _first(row, "right_gc"),
        "penalty": _first(row, "penalty"),
        "amplicon_length": _first(row, "amplicon_length", "primer_length", "product_size"),
        "template_gc": "" if _blank(template_gc) else template_gc,
        "has_probe": int(bool(row.get("internal"))),
        "mup_presence_pct": _first(row, "mup_presence_estimation_pct", "target_presence_pct"),
        "test_errors": _first(row, "test_errors"),
        "strict_sensitivity": _first(row, "strict_sensitivity"),
        "tolerant_sensitivity": _first(row, "tolerant_sensitivity"),
        "off_target_count": _first(row, "off_target_count"),
        "blast_off_target_hits": _first(row, "blast_off_target_hits"),
        "pass": "" if passed is None else int(bool(passed)),
    }


def read_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def logged_run_ids(path: Path) -> set[str]:
    return {row.get("run_id", "") for row in read_rows(path)}


def _upgrade_header(path: Path) -> None:
    """Rewrite a log made with an older column list so appended rows line up."""
    if not path.exists() or path.stat().st_size == 0:
        return
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames == TRAINING_FIELDS:
            return
        rows = list(reader)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRAINING_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in TRAINING_FIELDS})
    tmp.replace(path)


def write_rows(path: Path, rows: Sequence[dict]) -> None:
    """Rewrite a training log with TRAINING_FIELDS."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRAINING_FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in TRAINING_FIELDS})
    tmp.replace(path)


def dedupe_rows(rows: Sequence[dict]) -> list[dict]:
    """Keep the latest row for each primer pair, in original file order."""
    latest: dict[tuple, tuple[tuple[str, int], dict]] = {}
    for index, row in enumerate(rows):
        key = pair_key(row)
        order = (str(row.get("logged_at") or ""), index)
        if key not in latest or order >= latest[key][0]:
            latest[key] = (order, row)
    return [row for _, row in sorted(latest.values(), key=lambda item: item[0][1])]


def dedupe_training_file(path: Path) -> int:
    """Rewrite ``path`` without repeated primer pairs. Returns rows removed."""
    if not path.exists() or path.stat().st_size == 0:
        return 0
    rows = read_rows(path)
    kept = dedupe_rows(rows)
    removed = len(rows) - len(kept)
    if removed:
        write_rows(path, kept)
    return removed


def append_logged_rows(path: Path, rows: Sequence[dict]) -> int:
    """Append rows that already use TRAINING_FIELDS, then drop older copies of the same pair."""
    if not rows:
        return 0
    path.parent.mkdir(parents=True, exist_ok=True)
    _upgrade_header(path)
    new_file = not path.exists() or path.stat().st_size == 0
    with path.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRAINING_FIELDS, delimiter="\t")
        if new_file:
            writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in TRAINING_FIELDS})
    dedupe_training_file(path)
    return len(rows)


def append_training_rows(
    path: Path,
    rows: Sequence[dict],
    *,
    run_id: str,
    fingerprint: str,
    target_label: str,
    logged_at: str | None = None,
) -> int:
    """Append rows for one run; a run_id already in the file is skipped. Returns rows written."""
    if not rows or run_id in logged_run_ids(path):
        return 0
    logged_at = logged_at or dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    mapped = [
        training_row(
            row, run_id=run_id, fingerprint=fingerprint,
            target_label=target_label, logged_at=logged_at,
        )
        for row in rows
    ]
    return append_logged_rows(path, mapped)


def merge_training_rows(path: Path, rows: Sequence[dict]) -> int:
    """Add pooled rows whose run_id is not already in the local log. Returns rows kept from the pool.

    A pair already in the local log is kept only when the pooled row is newer, so a later
    pull cannot restore an older copy of a pair that was already collapsed.
    """
    if not rows:
        return 0
    existing_runs = logged_run_ids(path)
    incoming: dict[str, list[dict]] = {}
    for row in rows:
        run_id = str(row.get("run_id") or "").strip()
        if not run_id or run_id in existing_runs:
            continue
        incoming.setdefault(run_id, []).append(row)
    if not incoming:
        return 0
    before = dedupe_rows(read_rows(path))
    pooled = [row for group in incoming.values() for row in group]
    kept = dedupe_rows([*before, *pooled])
    write_rows(path, kept)
    kept_ids = {
        (row.get("run_id"), row.get("candidate_id"), row.get("template_id"), row.get("logged_at"))
        for row in kept
    }
    return sum(
        1 for row in pooled
        if (row.get("run_id"), row.get("candidate_id"), row.get("template_id"), row.get("logged_at"))
        in kept_ids
    )


def new_run_id(target_label: str) -> str:
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return f"{target_label}_{stamp}"


def backfill(run_dirs: Iterable[Path], path: Path) -> list[tuple[str, int]]:
    """Log finished runs that have results.json and panel_fingerprint.json."""
    written: list[tuple[str, int]] = []
    for run_dir in sorted(run_dirs):
        results = run_dir / "results.json"
        fingerprint_file = run_dir / "panel_fingerprint.json"
        if run_dir.name.endswith("_incomplete"):
            continue
        if not results.is_file() or not fingerprint_file.is_file():
            continue
        rows = json.loads(results.read_text()).get("candidates") or []
        key = json.loads(fingerprint_file.read_text()).get("key") or {}
        archived = re.match(r"run_\d+_", run_dir.name) is not None
        label = run_dir.name.split("_", 2)[-1] if archived else run_dir.name
        finished = dt.datetime.fromtimestamp(results.stat().st_mtime, dt.timezone.utc)
        logged_at = finished.isoformat(timespec="seconds")
        id_file = run_dir / RUN_ID_FILE
        if id_file.is_file():
            run_id = id_file.read_text().strip()
        elif archived:
            run_id = run_dir.name
        else:
            # A live output folder is renamed when archived; the saved ID keeps it from logging twice.
            run_id = f"{label}_{finished.strftime('%Y%m%dT%H%M%SZ')}"
            try:
                id_file.write_text(run_id + "\n")
            except OSError:
                pass
        count = append_training_rows(
            path, rows, run_id=run_id, fingerprint=design_fingerprint(key.get("design") or {}),
            target_label=label, logged_at=logged_at,
        )
        written.append((run_id, count))
    return written


def main(argv: Sequence[str] | None = None) -> None:
    p = argparse.ArgumentParser(description="G.U.P. training-data log")
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("backfill", help="Log finished run folders (skips runs already logged)")
    b.add_argument("run_dirs", nargs="+", type=Path)
    b.add_argument("--out", type=Path, required=True)
    args = p.parse_args(argv)
    if args.command == "backfill":
        results = backfill(args.run_dirs, args.out)
        for run_id, count in results:
            print(f"{run_id}: {count} row(s)" if count else f"{run_id}: already logged")
        print(f"{sum(c for _, c in results)} row(s) written to {args.out}")


if __name__ == "__main__":
    main()
