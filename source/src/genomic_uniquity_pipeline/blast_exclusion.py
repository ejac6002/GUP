"""Build the keep-list that drops the current target from the plant-pathogen BLAST database."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

_ACC = re.compile(r"([A-Z]{1,3}_[A-Z0-9]+\.\d+)")
_FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
_EXCLUSION_NAME = "plant_pathogen_excl_panel"
_SOURCE_NAME = "plant_pathogen_full"
_STAMP_NAME = "built_for.json"


def panel_folders(text: str) -> list[Path]:
    """Folders from a newline-separated list. Blank lines are ignored."""
    return [Path(line.strip()).expanduser() for line in text.splitlines() if line.strip()]


def panel_accessions(folders: list[Path]) -> set[str]:
    """Accessions in FASTA files sitting directly in these folders."""
    found: set[str] = set()
    for folder in folders:
        if not folder.is_dir():
            continue
        for path in folder.iterdir():
            if path.suffix.lower() not in _FASTA_SUFFIXES:
                continue
            with path.open(encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    if not line.startswith(">"):
                        continue
                    match = _ACC.search(line)
                    if match:
                        found.add(match.group(1))
                        continue
                    token = line[1:].split()[0].split("|")[0] if line[1:].split() else ""
                    if token:
                        found.add(token)
    return found


def write_keep_list(
    titles_path: Path,
    keep_path: Path,
    exclude_path: Path,
    taxon_path: Path,
    targets: list[Path],
    neighbors: list[Path],
    taxon: str,
) -> None:
    """Write the accessions BLAST should keep, and the panel and taxon drops."""
    panel = panel_accessions(targets) | panel_accessions(neighbors)
    taxon_re = re.compile(rf"\b{re.escape(taxon)}\b", re.IGNORECASE) if taxon.strip() else None
    db_accessions: list[str] = []
    taxon_hits: dict[str, str] = {}
    with titles_path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            accession, _, title = line.rstrip("\n").partition("\t")
            if not accession:
                continue
            db_accessions.append(accession)
            if taxon_re is not None and taxon_re.search(title):
                taxon_hits[accession] = title
    overlap = sorted(set(db_accessions) & panel)
    drop = panel | set(taxon_hits)
    keep = [accession for accession in db_accessions if accession not in drop]
    exclude_path.write_text("\n".join(overlap) + ("\n" if overlap else ""), encoding="utf-8")
    taxon_path.write_text(
        "accession\ttitle\n" + "".join(f"{accession}\t{title}\n" for accession, title in sorted(taxon_hits.items())),
        encoding="utf-8",
    )
    keep_path.write_text("\n".join(keep) + "\n", encoding="utf-8")
    print(
        f"panel={len(panel)} db={len(db_accessions)} panel_overlap={len(overlap)} "
        f"taxon_matches={len(taxon_hits)} taxon_not_in_panel={len(set(taxon_hits) - panel)} "
        f"keep={len(keep)}"
    )


def _db_present(prefix: Path) -> bool:
    names = [prefix.with_suffix(suffix) for suffix in (".nal", ".nin", ".nhr", ".nsq")]
    names.append(Path(str(prefix) + ".00.nin"))
    return any(path.is_file() for path in names)


def exclusion_pair(broader_db: str) -> tuple[Path, Path] | None:
    """Full database and exclusion alias, when the field points at that alias."""
    alias = Path(broader_db).expanduser()
    if alias.name != _EXCLUSION_NAME:
        return None
    source = alias.parent / _SOURCE_NAME
    if not _db_present(source):
        return None
    return source.resolve(), alias.resolve()


def stamp_path(output_db: Path) -> Path:
    return output_db.expanduser().resolve().parent / "excl_panel" / _STAMP_NAME


def current_stamp(
    source_db: Path,
    output_db: Path,
    taxon: str,
    targets: list[Path],
    neighbors: list[Path],
) -> dict:
    """What the exclusion alias was built from, including the panel accessions."""
    target_paths = [path.expanduser().resolve() for path in targets]
    neighbor_paths = [path.expanduser().resolve() for path in neighbors]
    return {
        "source_db": str(source_db.expanduser().resolve()),
        "output_db": str(output_db.expanduser().resolve()),
        "taxon": taxon.strip(),
        "targets": [str(path) for path in target_paths],
        "neighbors": [str(path) for path in neighbor_paths],
        "accessions": sorted(panel_accessions(target_paths + neighbor_paths)),
    }


def stamp_matches(output_db: Path, stamp: dict) -> bool:
    path = stamp_path(output_db)
    try:
        saved = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return saved == stamp


def write_stamp(output_db: Path, stamp: dict) -> None:
    path = stamp_path(output_db)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(stamp, indent=2) + "\n", encoding="utf-8")


def _command_keep(args: argparse.Namespace) -> None:
    write_keep_list(
        Path(args.titles),
        Path(args.keep),
        Path(args.exclude),
        Path(args.taxon_hits),
        panel_folders(args.targets),
        panel_folders(args.neighbors),
        args.taxon,
    )


def _command_stamp(args: argparse.Namespace) -> None:
    output_db = Path(args.output_db)
    stamp = current_stamp(
        Path(args.source_db),
        output_db,
        args.taxon,
        panel_folders(args.targets),
        panel_folders(args.neighbors),
    )
    write_stamp(output_db, stamp)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    keep = commands.add_parser("keep")
    keep.add_argument("--titles", required=True)
    keep.add_argument("--keep", required=True)
    keep.add_argument("--exclude", required=True)
    keep.add_argument("--taxon-hits", required=True)
    keep.add_argument("--taxon", default="")
    keep.add_argument("--targets", default="")
    keep.add_argument("--neighbors", default="")
    keep.set_defaults(run=_command_keep)

    stamp = commands.add_parser("stamp")
    stamp.add_argument("--output-db", required=True)
    stamp.add_argument("--source-db", required=True)
    stamp.add_argument("--taxon", default="")
    stamp.add_argument("--targets", default="")
    stamp.add_argument("--neighbors", default="")
    stamp.set_defaults(run=_command_stamp)

    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main()
