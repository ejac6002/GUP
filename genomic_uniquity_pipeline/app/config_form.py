"""Editable slice of config.json. Keys the form does not show are copied through."""
from __future__ import annotations

import copy
import json
from dataclasses import dataclass
from pathlib import Path

_BLAST_SUFFIXES = {".nal", ".nin", ".nsq", ".nhr", ".ndb", ".not", ".ntf", ".njs"}


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_config_path() -> Path:
    return repo_root() / "config" / "config.json"


def load_config(path: Path) -> dict:
    cfg = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(cfg, dict):
        raise ValueError("config must be a JSON object")
    return cfg


def save_config(path: Path, cfg: dict) -> None:
    Path(path).write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")


def blast_db_prefix(path: str) -> str:
    """BLAST wants the database prefix, not the .nal / .nin file the dialog returns."""
    suffix = Path(path).suffix.lower()
    if suffix in _BLAST_SUFFIXES:
        return str(Path(path).with_suffix(""))
    return path


def first_folder(value) -> str:
    """First FASTA folder in a panel list. Accession lists have no folder."""
    if isinstance(value, list) and value:
        return str(value[0])
    return ""


def _section(cfg: dict, key: str) -> dict:
    value = cfg.get(key)
    if not isinstance(value, dict):
        value = {}
        cfg[key] = value
    return value


def _number(value, default: float) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return float(default)
    return float(value)


def _whole(value, default: int) -> int:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return int(default)
    return int(value)


def _pair(value, default: tuple[float, float]) -> tuple[float, float]:
    if isinstance(value, list) and len(value) == 2:
        return _number(value[0], default[0]), _number(value[1], default[1])
    return default


def _put(mapping: dict, key: str, value) -> None:
    """Skip the write when the stored value already compares equal.

    That keeps ``80`` from turning into ``80.0`` on a save that did not edit it.
    """
    if mapping.get(key) == value:
        return
    mapping[key] = value


def _stored_number(value: float, *, whole: bool) -> int | float:
    number = float(value)
    if whole and number.is_integer():
        return int(number)
    return number


def _put_pair(mapping: dict, key: str, left: float, right: float, *, whole: bool) -> None:
    pair = [_stored_number(left, whole=whole), _stored_number(right, whole=whole)]
    current = mapping.get(key)
    if (
        isinstance(current, list)
        and len(current) == 2
        and float(current[0]) == float(pair[0])
        and float(current[1]) == float(pair[1])
    ):
        return
    mapping[key] = pair


def _put_panel(cfg: dict, key: str, folder: str) -> None:
    folder = folder.strip()
    if not folder:
        return
    current = cfg.get(key)
    if isinstance(current, list) and current and str(current[0]) == folder:
        return
    cfg[key] = [folder]


@dataclass
class RunForm:
    targets: str = ""
    neighbors: str = ""
    output_prefix: str = ""
    archive_label: str = ""
    marker_type: str = "species_specific"
    assay: str = "qpcr"
    target_species: str = ""
    min_length: int = 80
    max_length: int = 1000
    gc_min: float = 55
    gc_max: float = 80
    mappability_threshold: float = 0.6
    max_blast_hits: int = 0
    min_target_sensitivity: float = 1.0
    min_tm: float = 60
    opt_tm: float = 62
    max_tm: float = 65
    product_min: int = 100
    product_max: int = 200
    num_return: int = 4
    blast_enabled: bool = True
    broader_db: str = ""
    evalue: float = 0.001
    min_identity: float = 80
    min_query_coverage: float = 0.7
    k: int = 31
    min_target_fraction: float = 0.75
    min_region_length: int = 100

    @classmethod
    def from_config(cls, cfg: dict) -> RunForm:
        filters = cfg.get("filters") if isinstance(cfg.get("filters"), dict) else {}
        primer3 = cfg.get("primer3") if isinstance(cfg.get("primer3"), dict) else {}
        blast = cfg.get("blast") if isinstance(cfg.get("blast"), dict) else {}
        uniqueness = cfg.get("uniqueness") if isinstance(cfg.get("uniqueness"), dict) else {}
        identity = cfg.get("identity_check") if isinstance(cfg.get("identity_check"), dict) else {}
        gc_min, gc_max = _pair(filters.get("gc_range"), (55.0, 80.0))
        product_min, product_max = _pair(primer3.get("product_range"), (100.0, 200.0))
        return cls(
            targets=first_folder(cfg.get("targets")),
            neighbors=first_folder(cfg.get("neighbors")),
            output_prefix=str(cfg.get("output_prefix") or ""),
            archive_label=str(cfg.get("archive_label") or ""),
            marker_type=str(cfg.get("marker_type") or "species_specific"),
            assay=str(cfg.get("assay") or "qpcr"),
            target_species=str(identity.get("target_species") or ""),
            min_length=_whole(filters.get("min_length"), 80),
            max_length=_whole(filters.get("max_length"), 1000),
            gc_min=gc_min,
            gc_max=gc_max,
            mappability_threshold=_number(filters.get("mappability_threshold"), 0.6),
            max_blast_hits=_whole(filters.get("max_blast_hits"), 0),
            min_target_sensitivity=_number(filters.get("min_target_sensitivity"), 1.0),
            min_tm=_number(primer3.get("min_tm"), 60),
            opt_tm=_number(primer3.get("opt_tm"), 62),
            max_tm=_number(primer3.get("max_tm"), 65),
            product_min=int(product_min),
            product_max=int(product_max),
            num_return=_whole(primer3.get("num_return"), 4),
            blast_enabled=bool(blast.get("enabled", True)),
            broader_db=str(blast.get("broader_db") or ""),
            evalue=_number(blast.get("evalue"), 0.001),
            min_identity=_number(blast.get("min_identity"), 80),
            min_query_coverage=_number(blast.get("min_query_coverage"), 0.7),
            k=_whole(uniqueness.get("k"), 31),
            min_target_fraction=_number(uniqueness.get("min_target_fraction"), 0.75),
            min_region_length=_whole(uniqueness.get("min_region_length"), 100),
        )


def apply_run_form(cfg: dict, form: RunForm) -> dict:
    """Return a new config with the form fields written in. Other keys stay."""
    out = copy.deepcopy(cfg)
    _put_panel(out, "targets", form.targets)
    _put_panel(out, "neighbors", form.neighbors)
    _put(out, "output_prefix", form.output_prefix.strip())
    label = form.archive_label.strip()
    if label:
        _put(out, "archive_label", label)
    elif "archive_label" in out:
        out.pop("archive_label")
    _put(out, "marker_type", form.marker_type.strip())
    _put(out, "assay", form.assay.strip())

    identity = _section(out, "identity_check")
    _put(identity, "target_species", form.target_species.strip())

    filters = _section(out, "filters")
    _put(filters, "min_length", int(form.min_length))
    _put(filters, "max_length", int(form.max_length))
    _put_pair(filters, "gc_range", form.gc_min, form.gc_max, whole=True)
    _put(filters, "mappability_threshold", float(form.mappability_threshold))
    _put(filters, "max_blast_hits", int(form.max_blast_hits))
    _put(filters, "min_target_sensitivity", float(form.min_target_sensitivity))

    primer3 = _section(out, "primer3")
    _put(primer3, "min_tm", float(form.min_tm))
    _put(primer3, "opt_tm", float(form.opt_tm))
    _put(primer3, "max_tm", float(form.max_tm))
    _put_pair(primer3, "product_range", form.product_min, form.product_max, whole=True)
    _put(primer3, "num_return", int(form.num_return))

    blast = _section(out, "blast")
    _put(blast, "enabled", bool(form.blast_enabled))
    _put(blast, "broader_db", form.broader_db.strip())
    _put(blast, "evalue", float(form.evalue))
    _put(blast, "min_identity", float(form.min_identity))
    _put(blast, "min_query_coverage", float(form.min_query_coverage))

    uniqueness = _section(out, "uniqueness")
    _put(uniqueness, "k", int(form.k))
    _put(uniqueness, "min_target_fraction", float(form.min_target_fraction))
    _put(uniqueness, "min_region_length", int(form.min_region_length))
    return out
