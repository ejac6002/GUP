# disk_cache.py - keep runs from filling the disk, and clear files a later run can rebuild.
from __future__ import annotations

import os
import shutil
import tempfile
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

_FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
_TEMP_PREFIXES = ("gup_panel_cache_", "gup_skani_")
# Always leave this much free. A run that starts closer than this can fill the disk
# while SeqKit or the checkpoint is still writing.
MIN_FREE_BYTES = 1 * 1024 ** 3
_HEADROOM_BYTES = 512 * 1024 ** 2


def format_bytes(size: int) -> str:
    """Human size for a cache report."""
    value = float(max(0, int(size)))
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024 or unit == "TB":
            if unit == "B":
                return f"{int(value)} {unit}"
            return f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} TB"


def path_size(path: Path) -> int:
    """Bytes used by a file or folder. Symlinks count as the link, not the target."""
    try:
        if path.is_symlink() or path.is_file():
            return path.lstat().st_size
        if not path.is_dir():
            return 0
    except OSError:
        return 0
    total = 0
    for root, _dirs, files in os.walk(path, followlinks=False):
        for name in files:
            item = Path(root) / name
            try:
                total += item.lstat().st_size
            except OSError:
                continue
    return total


def link_or_copy(source: Path, destination: Path) -> None:
    """Hard-link ``source`` when the filesystem allows it, otherwise copy the bytes.

    A hard link keeps one copy of a genome on disk. Tools that only read the FASTA
    see the same file either way.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() or destination.is_symlink():
        destination.unlink()
    try:
        os.link(source, destination)
    except OSError:
        shutil.copy2(source, destination)


def copy_linked(source: Path, destination: Path) -> None:
    """Copy a file or folder, preferring hard links for regular files."""
    if source.is_dir() and not source.is_symlink():
        if destination.exists():
            shutil.rmtree(destination)
        destination.mkdir(parents=True, exist_ok=True)
        for dirpath, _dirnames, filenames in os.walk(source, followlinks=False):
            relative = Path(dirpath).relative_to(source)
            target_dir = destination / relative
            target_dir.mkdir(parents=True, exist_ok=True)
            for name in filenames:
                item = Path(dirpath) / name
                dest = target_dir / name
                if item.is_symlink():
                    shutil.copy2(item, dest, follow_symlinks=False)
                else:
                    link_or_copy(item, dest)
        return
    if destination.exists() or destination.is_symlink():
        if destination.is_dir() and not destination.is_symlink():
            shutil.rmtree(destination)
        else:
            destination.unlink()
    if source.is_symlink():
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination, follow_symlinks=False)
        return
    link_or_copy(source, destination)


def free_bytes(path: Path) -> int:
    """Free bytes on the filesystem that holds ``path``."""
    probe = path if path.exists() else path.parent
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    return int(shutil.disk_usage(probe).free)


def panel_bytes(paths: Sequence[Path]) -> int:
    total = 0
    for path in paths:
        try:
            total += path.stat().st_size
        except OSError:
            continue
    return total


def needed_run_bytes(
    panel_size: int,
    *,
    genmap_on: bool,
    reuse_bytes: int = 0,
) -> int:
    """Space a run should have free before it starts.

    Staging prefers hard links, but the check still budgets a full copy in case
    the panel and the output folder are on different disks. GenMap writes an
    index on the same order as the genomes it indexes. SeqKit and the checkpoint
    get a fixed headroom on top of the 1 GB floor.
    """
    needed = MIN_FREE_BYTES + _HEADROOM_BYTES + max(0, panel_size) + max(0, reuse_bytes)
    if genmap_on:
        needed += max(0, panel_size)
    return needed


def ensure_free_space(path: Path, needed: int, *, what: str) -> None:
    """Stop when ``path`` does not have ``needed`` free bytes."""
    available = free_bytes(path)
    if available >= needed:
        return
    from .legacy_pipeline import PipelineError

    raise PipelineError(
        f"This computer does not have enough free disk space to {what}. "
        f"{format_bytes(available)} is free, and the run needs about {format_bytes(needed)}.",
        "Free space on that disk, or use Clear cache to remove downloads, GenMap "
        "indexes, and other files a later run can rebuild. Results and your genome "
        "folders are kept.",
    )


def reuse_snapshot_bytes(run_dir: Path, names: Iterable[str]) -> int:
    total = 0
    if not run_dir.is_dir():
        return 0
    for name in names:
        total += path_size(run_dir / name)
    return total


def _project_root(root: Path | None) -> Path:
    if root is not None:
        return root.resolve()
    from .app.config_form import repo_root

    try:
        return repo_root()
    except RuntimeError:
        return Path.cwd().resolve()


def _resolve(value: str | Path, root: Path) -> Path:
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = root / path
    return path.resolve()


def ncbi_cache_parent(cfg: dict, root: Path | None = None) -> Path:
    """Folder that holds per-run NCBI downloads, identity reports, and GFF files."""
    base = _project_root(root)
    override = cfg.get("ncbi_cache")
    if override:
        return _resolve(str(override), base)
    return (base / "test_data" / "ncbi").resolve()


def _panel_folders(value) -> list[Path]:
    if isinstance(value, str) and value.strip():
        return [Path(value).expanduser()]
    if isinstance(value, list):
        return [Path(str(item)).expanduser() for item in value if str(item).strip()]
    return []


def protected_panel_dirs(cfg: dict, root: Path | None = None) -> list[Path]:
    """Genome folders the current config still reads. Clear cache leaves these FASTAs."""
    base = _project_root(root)
    found: list[Path] = []
    for key in ("targets", "neighbors"):
        for folder in _panel_folders(cfg.get(key)):
            path = folder if folder.is_absolute() else base / folder
            try:
                resolved = path.resolve()
            except OSError:
                continue
            if resolved.is_dir():
                found.append(resolved)
    return found


def genmap_index_paths(cfg: dict, root: Path | None = None) -> list[Path]:
    """Configured GenMap indexes, plus leftover ``genmap_index*`` folders under output."""
    base = _project_root(root)
    found: list[Path] = []
    seen: set[Path] = set()

    def add(path: Path) -> None:
        try:
            resolved = path.resolve()
        except OSError:
            return
        if resolved in seen or not resolved.exists():
            return
        seen.add(resolved)
        found.append(resolved)

    raw = (cfg.get("mappability") or {}).get("index")
    if raw:
        index = _resolve(str(raw), base)
        add(index)
        add(index.with_name(index.name + "_targets"))

    output = cfg.get("output_prefix")
    parents = [base / "output"]
    if output:
        parents.append(_resolve(str(output), base).parent)
    for parent in parents:
        if not parent.is_dir():
            continue
        for path in parent.glob("genmap_index*"):
            add(path)
    return found


def training_pool_cache(cfg: dict, root: Path | None = None) -> Path:
    from .training_pool import DEFAULT_CACHE, pool_config

    base = _project_root(root)
    pool = pool_config(cfg)
    return _resolve(str(pool.get("cache_dir") or DEFAULT_CACHE), base)


def temp_cache_dirs() -> list[Path]:
    """Leftover snapshot and identity-check folders in the system temp directory."""
    root = Path(tempfile.gettempdir())
    found: list[Path] = []
    try:
        children = list(root.iterdir())
    except OSError:
        return []
    for path in children:
        if path.is_dir() and path.name.startswith(_TEMP_PREFIXES):
            found.append(path)
    return found


def cleanup_temp_dirs() -> int:
    """Delete leftover temp folders from an interrupted run. Returns bytes freed."""
    freed = 0
    for path in temp_cache_dirs():
        freed += path_size(path)
        shutil.rmtree(path, ignore_errors=True)
    return freed


def remove_run_indexes(cfg: dict, root: Path | None = None) -> int:
    """Delete this run's GenMap indexes. BedGraph scores stay in the output folder."""
    freed = 0
    base = _project_root(root)
    raw = (cfg.get("mappability") or {}).get("index")
    if not raw:
        return 0
    index = _resolve(str(raw), base)
    for path in (index, index.with_name(index.name + "_targets")):
        if not path.exists() and not path.is_symlink():
            continue
        freed += path_size(path)
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path, ignore_errors=True)
        else:
            try:
                path.unlink()
            except OSError:
                pass
    return freed


@dataclass(frozen=True)
class CacheItem:
    label: str
    path: Path
    bytes: int
    kept: str = ""


def _ncbi_clear_plan(cfg: dict, root: Path) -> list[tuple[Path, int, str, bool]]:
    """Each NCBI cache child: path, bytes that can go, note, and whether to keep FASTAs."""
    parent = ncbi_cache_parent(cfg, root)
    if not parent.is_dir():
        return []
    protected = set(protected_panel_dirs(cfg, root))
    plan: list[tuple[Path, int, str, bool]] = []
    try:
        children = sorted(parent.iterdir())
    except OSError:
        return []
    for child in children:
        if not child.is_dir():
            size = path_size(child)
            if size:
                plan.append((child, size, "", False))
            continue
        keep_fastas = False
        kept_bytes = 0
        for folder_name in ("targets", "neighbors"):
            folder = (child / folder_name).resolve()
            if folder in protected:
                keep_fastas = True
                for item in folder.iterdir() if folder.is_dir() else []:
                    if item.is_file() and item.suffix.lower() in _FASTA_SUFFIXES:
                        kept_bytes += path_size(item)
        total = path_size(child)
        freeable = max(0, total - kept_bytes)
        if freeable <= 0 and not keep_fastas:
            continue
        if freeable <= 0:
            continue
        note = "genome FASTAs this config still uses stay" if keep_fastas else ""
        plan.append((child, freeable, note, keep_fastas))
    return plan


def cache_inventory(cfg: dict, root: Path | None = None) -> list[CacheItem]:
    """Files Clear cache can remove, with the bytes that would be freed."""
    base = _project_root(root)
    items: list[CacheItem] = []
    for path, size, note, _keep in _ncbi_clear_plan(cfg, base):
        items.append(CacheItem("NCBI cache", path, size, note))
    for path in genmap_index_paths(cfg, base):
        size = path_size(path)
        if size or path.exists():
            items.append(CacheItem("GenMap index", path, size))
    pool = training_pool_cache(cfg, base)
    if pool.exists():
        items.append(CacheItem("Training pool checkout", pool, path_size(pool)))
    for path in temp_cache_dirs():
        items.append(CacheItem("Temporary run files", path, path_size(path)))
    return items


def describe_cache(cfg: dict, root: Path | None = None, *, dry_run: bool = False) -> str:
    items = cache_inventory(cfg, root)
    total = sum(item.bytes for item in items)
    if not items or total == 0:
        return "The cache is empty. Nothing to clear."
    lines = [
        ("Would clear " if dry_run else "Cache on disk: ") + format_bytes(total) + ".",
    ]
    for item in items:
        extra = f" ({item.kept})" if item.kept else ""
        lines.append(f"  {item.label}: {item.path} — {format_bytes(item.bytes)}{extra}")
    lines.append(
        "Results, archives, the training log, and genome folders this config uses are kept."
    )
    return "\n".join(lines)


def _delete_ncbi_child(path: Path, keep_fastas: bool) -> None:
    if not keep_fastas:
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path, ignore_errors=True)
        elif path.exists() or path.is_symlink():
            path.unlink(missing_ok=True)
        return
    if not path.is_dir():
        return
    for dirpath, dirnames, filenames in os.walk(path, topdown=False, followlinks=False):
        current = Path(dirpath)
        keep_here = current.name in {"targets", "neighbors"} and current.parent == path
        for name in filenames:
            item = current / name
            if keep_here and item.suffix.lower() in _FASTA_SUFFIXES:
                continue
            try:
                item.unlink()
            except OSError:
                pass
        if current == path:
            continue
        try:
            next(current.iterdir())
        except StopIteration:
            current.rmdir()
        except OSError:
            pass


def clear_project_cache(cfg: dict, root: Path | None = None) -> str:
    """Delete rebuildable cache files. Returns the same style of report as describe_cache."""
    base = _project_root(root)
    before = cache_inventory(cfg, base)
    total = sum(item.bytes for item in before)
    if not before or total == 0:
        return "The cache is empty. Nothing to clear."
    for path, _size, _note, keep_fastas in _ncbi_clear_plan(cfg, base):
        _delete_ncbi_child(path, keep_fastas)
    for path in genmap_index_paths(cfg, base):
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path, ignore_errors=True)
        elif path.exists() or path.is_symlink():
            try:
                path.unlink()
            except OSError:
                pass
    pool = training_pool_cache(cfg, base)
    if pool.exists():
        shutil.rmtree(pool, ignore_errors=True)
    cleanup_temp_dirs()
    leftover = sum(item.bytes for item in cache_inventory(cfg, base))
    freed = max(0, total - leftover)
    return (
        f"Cleared {format_bytes(freed)} of cache.\n"
        "Results, archives, the training log, and genome folders this config uses were kept."
    )


def ensure_run_disk_space(
    cfg: dict,
    *,
    output: Path,
    panel_size: int,
    reuse_bytes: int = 0,
) -> None:
    """Refuse a run that would start with too little free disk space."""
    genmap_on = bool((cfg.get("mappability") or {}).get("enabled", True))
    needed = needed_run_bytes(panel_size, genmap_on=genmap_on, reuse_bytes=reuse_bytes)
    ensure_free_space(output, needed, what="start this run")
    ensure_free_space(Path(tempfile.gettempdir()), needed, what="start this run")
