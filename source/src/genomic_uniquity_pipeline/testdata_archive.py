"""Archive the current run and consolidate test archives under TestDataArchive.

Destination folders use a date-time index:

    YYYYMMDD_HHMMSS_<slug>

Example: 20260921_163512_cmichiganensis

The GenMap index referenced by config (mappability.index) is copied—not moved—
into the archived current run as genmap_index/, so later panel/DB changes do not
erase the index that produced those results.

Usage:
    python -m genomic_uniquity_pipeline.testdata_archive
    python -m genomic_uniquity_pipeline.testdata_archive --config source/config/config.json
    python -m genomic_uniquity_pipeline.testdata_archive --dry-run
    python -m genomic_uniquity_pipeline.testdata_archive --backfill-genmap
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from .app.config_form import repo_root
from .pipeline import (
    _IGNORE_OUTPUT_NAMES,
    archive_destination_name,
    archive_existing_output,
    archive_slug,
    is_incomplete_run,
    next_archive_run_number,
)

_RUN_DIR_PATTERN = re.compile(r"^run_(\d+)_(.+)$")
_DATETIME_DIR_PATTERN = re.compile(r"^(\d{8})_(\d{6})_(.+)$")
_REPO_ROOT = repo_root()
_DEFAULT_TESTDATA = _REPO_ROOT / "TestDataArchive"
_GENMAP_COPY_NAME = "genmap_index"
_GENMAP_PROVENANCE_NAME = "genmap_index_provenance.txt"


@dataclass(frozen=True)
class ArchiveMove:
    source: Path
    destination: Path
    action: str  # "archive_current" | "move" | "rename" | "copy_genmap"


def load_config(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def resolve_paths(cfg: dict, testdata: Path | None = None) -> tuple[Path, Path, Path, str]:
    output = Path(cfg["output_prefix"]).expanduser().resolve()
    archive_dir = Path(cfg.get("archive_dir") or (output.parent / "archive")).expanduser().resolve()
    testdata_dir = (
        Path(testdata).expanduser().resolve()
        if testdata is not None
        else Path(cfg.get("test_data_archive") or _DEFAULT_TESTDATA).expanduser().resolve()
    )
    slug = archive_slug(cfg, output)
    return output, archive_dir, testdata_dir, slug


def resolve_genmap_index(cfg: dict) -> Path | None:
    """Return the configured GenMap index directory, if it exists."""
    raw = (cfg.get("mappability") or {}).get("index")
    if not raw:
        return None
    path = Path(raw).expanduser().resolve()
    return path if path.is_dir() else None


def stamp_from_path(path: Path) -> datetime:
    """Prefer results.json mtime when present; otherwise the directory mtime."""
    results = path / "results.json"
    if results.is_file():
        return datetime.fromtimestamp(results.stat().st_mtime)
    return datetime.fromtimestamp(path.stat().st_mtime)


def slug_from_archive_name(name: str, fallback: str) -> str:
    match = _RUN_DIR_PATTERN.match(name)
    if match:
        return match.group(2)
    match = _DATETIME_DIR_PATTERN.match(name)
    if match:
        return match.group(3)
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._-")
    return cleaned or fallback


def ensure_incomplete_slug(path: Path, slug: str) -> str:
    """Append ``_incomplete`` when the run folder looks unfinished and is unlabeled."""
    if slug.endswith("_incomplete") or "_incomplete_" in f"{slug}_":
        return slug
    if path.exists() and is_incomplete_run(path):
        return f"{slug}_incomplete"
    return slug


def unique_datetime_dest(
    root: Path,
    when: datetime,
    slug: str,
    reserved: set[str] | None = None,
) -> Path:
    reserved = reserved if reserved is not None else set()
    base = f"{when.strftime('%Y%m%d_%H%M%S')}_{slug}"
    candidate = root / base
    suffix = 2
    while candidate.exists() or candidate.name in reserved:
        candidate = root / f"{base}_{suffix}"
        suffix += 1
    return candidate


def iter_run_directories(directory: Path) -> list[Path]:
    if not directory.is_dir():
        return []
    return sorted(
        path
        for path in directory.iterdir()
        if path.is_dir() and path.name not in _IGNORE_OUTPUT_NAMES
    )


def preview_current_archive_dest(output: Path, archive_dir: Path, slug: str) -> Path | None:
    """Return where output_prefix would land in archive_dir, or None if empty/missing."""
    if not output.exists():
        return None
    meaningful = [path for path in output.iterdir() if path.name not in _IGNORE_OUTPUT_NAMES]
    if not meaningful:
        return None
    incomplete = is_incomplete_run(output)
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
    return dest


def newest_testdata_run(testdata_dir: Path, slug: str) -> Path | None:
    """Newest datetime-indexed archive folder for this slug."""
    candidates: list[tuple[str, Path]] = []
    for path in iter_run_directories(testdata_dir):
        match = _DATETIME_DIR_PATTERN.match(path.name)
        if not match:
            continue
        rest = match.group(3)
        if rest == slug or rest.startswith(f"{slug}_"):
            candidates.append((path.name, path))
    if not candidates:
        return None
    return sorted(candidates, key=lambda item: item[0])[-1][1]


def plan_consolidation(
    output: Path,
    archive_dir: Path,
    testdata_dir: Path,
    slug: str,
    *,
    archive_current: bool = True,
    genmap_index: Path | None = None,
    copy_genmap: bool = True,
) -> list[ArchiveMove]:
    """Build ordered moves: current -> archive_dir, then archives -> TestDataArchive."""
    plan: list[ArchiveMove] = []
    reserved: set[str] = set()
    pending_archive_sources: list[Path] = []
    current_interim: Path | None = None
    current_testdata_dest: Path | None = None

    if archive_current:
        interim = preview_current_archive_dest(output, archive_dir, slug)
        if interim is not None:
            plan.append(ArchiveMove(output, interim, "archive_current"))
            pending_archive_sources.append(interim)
            current_interim = interim

    pending_archive_sources.extend(iter_run_directories(archive_dir))

    seen_sources: set[Path] = set()
    for source in pending_archive_sources:
        if source in seen_sources:
            continue
        seen_sources.add(source)
        if source.exists():
            when = stamp_from_path(source)
        else:
            when = datetime.now()
        dest_slug = ensure_incomplete_slug(
            source, slug_from_archive_name(source.name, slug)
        )
        dest = unique_datetime_dest(testdata_dir, when, dest_slug, reserved)
        reserved.add(dest.name)
        plan.append(ArchiveMove(source, dest, "move"))
        if current_interim is not None and source == current_interim:
            current_testdata_dest = dest

    for source in iter_run_directories(testdata_dir):
        if _DATETIME_DIR_PATTERN.match(source.name):
            continue
        if not _RUN_DIR_PATTERN.match(source.name):
            continue
        when = stamp_from_path(source)
        dest_slug = ensure_incomplete_slug(
            source, slug_from_archive_name(source.name, slug)
        )
        dest = unique_datetime_dest(testdata_dir, when, dest_slug, reserved)
        reserved.add(dest.name)
        plan.append(ArchiveMove(source, dest, "rename"))

    # Snapshot the GenMap index used for this study into the current run archive only.
    # Older migrated runs keep their own artifacts; we do not attach today's index to them.
    if (
        copy_genmap
        and genmap_index is not None
        and genmap_index.is_dir()
        and current_testdata_dest is not None
    ):
        plan.append(
            ArchiveMove(
                genmap_index,
                current_testdata_dest / _GENMAP_COPY_NAME,
                "copy_genmap",
            )
        )

    return plan


def plan_backfill_genmap(
    testdata_dir: Path,
    slug: str,
    genmap_index: Path,
) -> list[ArchiveMove]:
    """Copy GenMap into the newest archived run for this slug if missing."""
    newest = newest_testdata_run(testdata_dir, slug)
    if newest is None:
        return []
    dest = newest / _GENMAP_COPY_NAME
    if dest.exists():
        return []
    return [ArchiveMove(genmap_index, dest, "copy_genmap")]


def _relocate(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    try:
        source.rename(destination)
    except OSError:
        shutil.copytree(source, destination)
        shutil.rmtree(source)


def _write_genmap_provenance(destination: Path, source: Path) -> None:
    note = destination.parent / _GENMAP_PROVENANCE_NAME
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    note.write_text(
        (
            f"copied_at_utc={stamp}\n"
            f"source={source}\n"
            f"note=Copy of the GenMap index used with this archived run. "
            f"The live index was left in place for future runs.\n"
        ),
        encoding="utf-8",
    )


def _copy_genmap_index(source: Path, destination: Path) -> None:
    if destination.exists():
        raise FileExistsError(f"GenMap archive destination already exists: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, destination)
    _write_genmap_provenance(destination, source)


def execute_plan(
    plan: list[ArchiveMove],
    *,
    archive_dir: Path,
    slug: str,
    dry_run: bool = False,
) -> list[ArchiveMove]:
    completed: list[ArchiveMove] = []
    source_remap: dict[Path, Path] = {}
    for move in plan:
        source = source_remap.get(move.source, move.source)
        if dry_run:
            print(f"[dry-run] {move.action}: {source} -> {move.destination}")
            completed.append(move)
            continue

        if move.action == "archive_current":
            archived = archive_existing_output(source, archive_dir, slug)
            if archived is None:
                raise FileNotFoundError(f"Nothing to archive at {source}")
            if archived != move.destination:
                print(f"note: archived to {archived} (planned {move.destination})")
                source_remap[move.destination] = archived
            print(f"{move.action}: {source.name} -> {archived}")
            completed.append(ArchiveMove(source, archived, move.action))
            continue

        if move.action == "copy_genmap":
            if not source.is_dir():
                raise FileNotFoundError(f"GenMap index missing: {source}")
            _copy_genmap_index(source, move.destination)
            print(f"{move.action}: {source} -> {move.destination} (live index kept)")
            completed.append(move)
            continue

        if not source.exists():
            raise FileNotFoundError(f"Archive source missing: {source}")
        if move.destination.exists():
            raise FileExistsError(f"Archive destination already exists: {move.destination}")
        _relocate(source, move.destination)
        print(f"{move.action}: {source.name} -> {move.destination}")
        completed.append(ArchiveMove(source, move.destination, move.action))
    return completed


def run_archive(
    cfg: dict,
    *,
    testdata: Path | None = None,
    archive_current: bool = True,
    copy_genmap: bool = True,
    backfill_genmap: bool = False,
    dry_run: bool = False,
) -> list[ArchiveMove]:
    output, archive_dir, testdata_dir, slug = resolve_paths(cfg, testdata)
    genmap_index = resolve_genmap_index(cfg)
    plan = plan_consolidation(
        output,
        archive_dir,
        testdata_dir,
        slug,
        archive_current=archive_current,
        genmap_index=genmap_index,
        copy_genmap=copy_genmap,
    )

    if (
        not plan
        and backfill_genmap
        and copy_genmap
        and genmap_index is not None
    ):
        plan = plan_backfill_genmap(testdata_dir, slug, genmap_index)

    if not plan:
        print("Nothing to archive or migrate.")
        if copy_genmap and archive_current and genmap_index is None:
            print("note: no GenMap index directory found in config")
        elif (
            copy_genmap
            and genmap_index is not None
            and not backfill_genmap
        ):
            newest = newest_testdata_run(testdata_dir, slug)
            if newest is not None and not (newest / _GENMAP_COPY_NAME).exists():
                print(
                    f"note: newest archive {newest.name} has no genmap_index/ copy; "
                    f"re-run with --backfill-genmap to attach one"
                )
        return []

    if copy_genmap and archive_current and genmap_index is None and any(
        move.action == "archive_current" for move in plan
    ):
        print("note: no GenMap index directory found in config; skipping genmap snapshot")

    return execute_plan(plan, archive_dir=archive_dir, slug=slug, dry_run=dry_run)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Archive the current pipeline output, then move all archived runs into "
            "TestDataArchive using YYYYMMDD_HHMMSS_<slug> folder names. "
            "Copies the configured GenMap index into the archived current run."
        )
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=_REPO_ROOT / "source" / "config" / "config.json",
        help="Pipeline config JSON (default: source/config/config.json)",
    )
    parser.add_argument(
        "--testdata",
        type=Path,
        default=None,
        help="Destination root (default: TestDataArchive or config test_data_archive)",
    )
    parser.add_argument(
        "--skip-current",
        action="store_true",
        help="Do not archive output_prefix; only migrate existing archive folders",
    )
    parser.add_argument(
        "--skip-genmap",
        action="store_true",
        help="Do not copy the configured GenMap index into the archived current run",
    )
    parser.add_argument(
        "--backfill-genmap",
        action="store_true",
        help=(
            "If there is nothing else to archive, copy the live GenMap index into the "
            "newest TestDataArchive run for this slug when genmap_index/ is missing"
        ),
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned moves without changing the filesystem",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    cfg = load_config(args.config.expanduser().resolve())
    run_archive(
        cfg,
        testdata=args.testdata,
        archive_current=not args.skip_current,
        copy_genmap=not args.skip_genmap,
        backfill_genmap=args.backfill_genmap,
        dry_run=args.dry_run,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
