"""Editable slice of config.json. Keys the form does not show are copied through."""
from __future__ import annotations

import copy
import json
import shutil
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

_BLAST_SUFFIXES = {".nal", ".nin", ".nsq", ".nhr", ".ndb", ".not", ".ntf", ".njs"}
_FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
REQUIRED_TOOLS = ("genmap", "primer3_core", "seqkit", "blastn")
_TOOL_NAMES = {
    "genmap": "GenMap",
    "primer3_core": "Primer3",
    "seqkit": "SeqKit",
    "blastn": "BLAST",
}


def repo_root() -> Path:
    """Project folder: the one that holds README.md and source/config/."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "README.md").is_file() and (parent / "source" / "config").is_dir():
            return parent
    raise RuntimeError(
        "Could not find the project folder from the program files.\n\n"
        "How to fix it: Keep README.md and the source folder next to each other, "
        "and start the app from that project."
    )


def project_path(value: str | Path) -> Path:
    """A path from the config. Relative paths start at the project folder."""
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return repo_root() / path


def default_config_path() -> Path:
    return repo_root() / "source" / "config" / "config.json"


def starter_config_path() -> Path:
    """Starter settings, kept separate from the config the app is editing."""
    return repo_root() / "source" / "config" / "default.json"


def default_config() -> dict:
    """Starter settings. The app fills in the genome folders and species."""
    return {
        "targets": ["test_data/TESTDATA/targets"],
        "neighbors": ["test_data/TESTDATA/neighbors"],
        "output_prefix": "output/TESTDATA",
        "archive_dir": "output/archive",
        "archive_label": "TESTDATA",
        "open_results_in_browser": False,
        "marker_type": "species_specific",
        "assay": "qpcr",
        "diversity": "conserved",
        "mappability": {
            "enabled": True,
            "k": 25,
            "e": 2,
            "index": "output/genmap_index",
            "panel": [],
            "target_index_genomes": 20,
            "neighbor_index_genomes_per_species": 0,
        },
        "filters": {
            "min_length": 80,
            "max_length": 1000,
            "gc_range": [35, 80],
            "mappability_threshold": 0.6,
            "max_blast_hits": 0,
            "min_target_sensitivity": 1.0,
            "max_scored_target_contigs": 0,
        },
        "primer3": {
            "min_tm": 60,
            "opt_tm": 62,
            "max_tm": 65,
            "probe_min_tm": 68,
            "probe_opt_tm": 70,
            "probe_max_tm": 72,
            "product_range": [100, 200],
            "num_return": 4,
            "template_flank": 150,
            "min_site_conservation": 0.85,
            "min_size": 18,
            "opt_size": 20,
            "max_size": 25,
            "probe_min_size": 18,
            "probe_opt_size": 24,
            "probe_max_size": 30,
        },
        "blast": {
            "enabled": False,
            "exclude_target": False,
            "neighbor_db": "",
            "broader_db": "",
            "task": "blastn-short",
            "include_probe": True,
            "evalue": 0.001,
            "min_identity": 80,
            "min_query_coverage": 0.7,
        },
        "scoring": {
            "length": {"min": 80, "ideal": 300, "max": 1000},
            "gc": {"min": 35, "ideal": 50, "max": 80},
            "weights": {
                "length": 1.0,
                "gc": 1.0,
                "mappability": 2.0,
                "target_presence": 3.0,
                "blast": 3.0,
                "neighbor_absence": 4.0,
            },
        },
        "resources": {
            "timeout_seconds": 600,
            "max_candidates": 100,
            "target_mismatches": 2,
            "neighbor_mismatches": 3,
            "seqkit_mode": "per_assembly",
            "stop_failed_pairs": True,
        },
        "uniqueness": {
            "k": 31,
            "min_target_fraction": 0.75,
            "min_region_length": 100,
            "max_gap": 0,
            "method": "kmer",
        },
        "identity_check": {
            "enabled": False,
            "target_species": "",
            "min_ani": 96.0,
            "local_check": {
                "enabled": False,
                "min_ani": 95.0,
                "min_align_fraction": 50.0,
                "refs_per_species": 10,
            },
        },
        "training_log": {"enabled": True, "path": "source/data/training_data.tsv"},
        "training_pool": {
            "enabled": True,
            "repo": "ejac6002/GUP-training",
            "branch": "main",
            "contribute": True,
        },
        "guppy": {
            "enabled": True,
            "model": "source/src/models/guppy.joblib",
            "explore_regions": 0,
            "explore_seed": None,
            "penalty_slots": 0,
            "novel_slots": 0,
        },
        "reuse_unchanged_panels": True,
        "show_tool_output": False,
    }


def ensure_default_config(path: Path | None = None) -> Path:
    """Write the working config when that file is not there yet."""
    path = Path(path or default_config_path())
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        save_config(path, default_config())
    return path


def ensure_starter_config(path: Path | None = None) -> Path:
    """Write source/config/default.json when that file is not there yet.

    An existing file is left alone, so a later Reset uses whatever is saved there.
    """
    path = Path(path or starter_config_path())
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        save_config(path, default_config())
    return path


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


def panel_kind(value) -> str:
    """``accessions`` when the panel is an NCBI list, otherwise ``folder``."""
    if isinstance(value, dict) and isinstance(value.get("accessions"), list):
        return "accessions"
    return "folder"


def accessions_text(value) -> str:
    if not isinstance(value, dict):
        return ""
    items = value.get("accessions")
    if not isinstance(items, list):
        return ""
    return "\n".join(str(item).strip() for item in items if str(item).strip())


def parse_accessions(text: str) -> list[str]:
    """One accession per line. Blank lines are skipped. Order is kept."""
    found: list[str] = []
    for line in text.splitlines():
        token = line.strip()
        if token and token not in found:
            found.append(token)
    return found


def fasta_count(folder: str) -> int | None:
    """FASTA files directly in ``folder``, or None when that folder is not there."""
    text = folder.strip()
    if not text:
        return None
    path = project_path(text)
    if not path.is_dir():
        return None
    return sum(1 for item in path.iterdir() if item.is_file() and item.suffix.lower() in _FASTA_SUFFIXES)


def panel_summary(kind: str, folder: str, accessions: str, download_folder: str = "") -> str:
    """One line under a panel field: file count, or how many accessions will download."""
    if kind == "accessions":
        count = len(parse_accessions(accessions))
        if count == 0:
            return "No accessions yet. Put one accession on each line. They download when the run starts."
        noun = "accession" if count == 1 else "accessions"
        place = download_folder.strip() or "a folder named after this run"
        return (
            f"{count} {noun}. They download when the run starts into "
            f"{place}, and that folder then becomes this panel."
        )
    if not folder.strip():
        return "Choose a folder of FASTA files, or switch to NCBI accessions."
    count = fasta_count(folder)
    if count is None:
        return "That folder is not on this computer."
    if count == 0:
        return "That folder has no FASTA files. Use .fa, .fna, or .fasta. .gz files are not read."
    noun = "FASTA file" if count == 1 else "FASTA files"
    return f"{count} {noun}."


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


def _put_panel_choice(cfg: dict, key: str, kind: str, folder: str, accessions: str) -> None:
    """Write a folder list or an NCBI accession list. An unchanged folder keeps extra folders."""
    if kind == "accessions":
        value = {"accessions": parse_accessions(accessions)}
        if cfg.get(key) != value:
            cfg[key] = value
        return
    folder = folder.strip()
    current = cfg.get(key)
    if folder and isinstance(current, list) and current and str(current[0]) == folder:
        return
    cfg[key] = [folder] if folder else []


def _align_band(band: dict, low: float, high: float) -> None:
    """Copy a filter range into a scoring band. An ideal outside the range becomes the midpoint."""
    ideal = band.get("ideal")
    if isinstance(ideal, bool) or not isinstance(ideal, (int, float)):
        ideal_value = (float(low) + float(high)) / 2
    else:
        ideal_value = float(ideal)
    if ideal_value < float(low) or ideal_value > float(high):
        ideal_value = (float(low) + float(high)) / 2
    whole = float(low).is_integer() and float(high).is_integer() and float(ideal_value).is_integer()
    _put(band, "min", _stored_number(low, whole=whole))
    _put(band, "max", _stored_number(high, whole=whole))
    _put(band, "ideal", _stored_number(ideal_value, whole=whole))


@dataclass
class RunForm:
    targets: str = ""
    targets_kind: str = "folder"
    targets_accessions: str = ""
    neighbors: str = ""
    neighbors_kind: str = "folder"
    neighbors_accessions: str = ""
    output_prefix: str = ""
    archive_label: str = ""
    marker_type: str = "species_specific"
    assay: str = "qpcr"
    diversity: str = "conserved"
    target_species: str = ""
    identity_enabled: bool = False
    local_identity: bool = False
    min_ani: float = 96.0
    coordinate_reference: str = ""
    genmap_enabled: bool = True
    genmap_index: str = ""
    max_scored_contigs: int = 0
    min_length: int = 80
    max_length: int = 1000
    gc_min: float = 35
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
    template_flank: int = 150
    min_site_conservation: float = 0.85
    primer_min_size: int = 18
    primer_opt_size: int = 20
    primer_max_size: int = 25
    probe_min_size: int = 18
    probe_opt_size: int = 24
    probe_max_size: int = 30
    probe_min_tm: float = 68
    probe_opt_tm: float = 70
    probe_max_tm: float = 72
    neighbor_per_species: int = 0
    target_index_genomes: int = 20
    genmap_k: int = 25
    genmap_e: int = 2
    blast_enabled: bool = False
    exclude_target: bool = False
    broader_db: str = ""
    evalue: float = 0.001
    min_identity: float = 80
    min_query_coverage: float = 0.7
    include_probe: bool = True
    k: int = 31
    min_target_fraction: float = 0.75
    min_region_length: int = 100
    max_gap: int = 0
    max_candidates: int = 100
    target_mismatches: int = 2
    neighbor_mismatches: int = 3
    guppy_enabled: bool = True
    guppy_model: str = "source/src/models/guppy.joblib"
    explore_regions: int = 0
    penalty_slots: int = 0
    novel_slots: int = 0
    explore_seed: str = ""
    training_enabled: bool = True
    training_path: str = "source/data/training_data.tsv"
    pool_enabled: bool = True
    pool_repo: str = "ejac6002/GUP-training"
    pool_contribute: bool = True
    fresh: bool = False
    dry_run: bool = False
    open_results: bool = False
    show_tool_output: bool = False

    @classmethod
    def from_config(cls, cfg: dict) -> RunForm:
        filters = cfg.get("filters") if isinstance(cfg.get("filters"), dict) else {}
        primer3 = cfg.get("primer3") if isinstance(cfg.get("primer3"), dict) else {}
        blast = cfg.get("blast") if isinstance(cfg.get("blast"), dict) else {}
        uniqueness = cfg.get("uniqueness") if isinstance(cfg.get("uniqueness"), dict) else {}
        identity = cfg.get("identity_check") if isinstance(cfg.get("identity_check"), dict) else {}
        local = identity.get("local_check") if isinstance(identity.get("local_check"), dict) else {}
        mappability = cfg.get("mappability") if isinstance(cfg.get("mappability"), dict) else {}
        resources = cfg.get("resources") if isinstance(cfg.get("resources"), dict) else {}
        guppy = cfg.get("guppy") if isinstance(cfg.get("guppy"), dict) else {}
        training = cfg.get("training_log") if isinstance(cfg.get("training_log"), dict) else {}
        pool = cfg.get("training_pool") if isinstance(cfg.get("training_pool"), dict) else {}
        seed = guppy.get("explore_seed")
        gc_min, gc_max = _pair(filters.get("gc_range"), (35.0, 80.0))
        product_min, product_max = _pair(primer3.get("product_range"), (100.0, 200.0))
        return cls(
            targets=first_folder(cfg.get("targets")),
            targets_kind=panel_kind(cfg.get("targets")),
            targets_accessions=accessions_text(cfg.get("targets")),
            neighbors=first_folder(cfg.get("neighbors")),
            neighbors_kind=panel_kind(cfg.get("neighbors")),
            neighbors_accessions=accessions_text(cfg.get("neighbors")),
            output_prefix=str(cfg.get("output_prefix") or ""),
            archive_label=str(cfg.get("archive_label") or ""),
            marker_type=str(cfg.get("marker_type") or "species_specific"),
            assay=str(cfg.get("assay") or "qpcr"),
            diversity="virus" if str(cfg.get("diversity") or "").strip().lower() == "virus" else "conserved",
            target_species=str(identity.get("target_species") or ""),
            identity_enabled=bool(identity.get("enabled", False)),
            local_identity=bool(local.get("enabled", False)),
            min_ani=_number(identity.get("min_ani"), 96.0),
            coordinate_reference=str(cfg.get("coordinate_reference") or ""),
            genmap_enabled=bool(mappability.get("enabled", True)),
            genmap_index=str(mappability.get("index") or ""),
            max_scored_contigs=_whole(filters.get("max_scored_target_contigs"), 0),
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
            template_flank=_whole(primer3.get("template_flank"), 150),
            min_site_conservation=_number(primer3.get("min_site_conservation"), 0.85),
            primer_min_size=_whole(primer3.get("min_size"), 18),
            primer_opt_size=_whole(primer3.get("opt_size"), 20),
            primer_max_size=_whole(primer3.get("max_size"), 25),
            probe_min_size=_whole(primer3.get("probe_min_size"), 18),
            probe_opt_size=_whole(primer3.get("probe_opt_size"), 24),
            probe_max_size=_whole(primer3.get("probe_max_size"), 30),
            probe_min_tm=_number(primer3.get("probe_min_tm"), 68),
            probe_opt_tm=_number(primer3.get("probe_opt_tm"), 70),
            probe_max_tm=_number(primer3.get("probe_max_tm"), 72),
            neighbor_per_species=_whole(mappability.get("neighbor_index_genomes_per_species"), 0),
            target_index_genomes=_whole(mappability.get("target_index_genomes"), 20),
            genmap_k=_whole(mappability.get("k"), 25),
            genmap_e=_whole(mappability.get("e"), 2),
            blast_enabled=bool(blast.get("enabled", False)),
            exclude_target=bool(blast.get("exclude_target", False)),
            broader_db=str(blast.get("broader_db") or ""),
            evalue=_number(blast.get("evalue"), 0.001),
            min_identity=_number(blast.get("min_identity"), 80),
            min_query_coverage=_number(blast.get("min_query_coverage"), 0.7),
            include_probe=bool(blast.get("include_probe", True)),
            k=_whole(uniqueness.get("k"), 31),
            min_target_fraction=_number(uniqueness.get("min_target_fraction"), 0.75),
            min_region_length=_whole(uniqueness.get("min_region_length"), 100),
            max_gap=_whole(uniqueness.get("max_gap"), 0),
            max_candidates=_whole(resources.get("max_candidates"), 100),
            target_mismatches=_whole(resources.get("target_mismatches"), 2),
            neighbor_mismatches=_whole(resources.get("neighbor_mismatches"), 3),
            guppy_enabled=True,
            guppy_model=str(guppy.get("model") or "source/src/models/guppy.joblib"),
            explore_regions=_whole(guppy.get("explore_regions"), 0),
            penalty_slots=_whole(guppy.get("penalty_slots"), 0),
            novel_slots=_whole(guppy.get("novel_slots"), 0),
            explore_seed="" if seed is None else str(int(seed)),
            training_enabled=True,
            training_path=str(training.get("path") or "source/data/training_data.tsv"),
            pool_enabled=bool(pool.get("enabled", True)),
            pool_repo=str(pool.get("repo") or "ejac6002/GUP-training"),
            pool_contribute=bool(pool.get("contribute", True)),
            fresh=not bool(cfg.get("reuse_unchanged_panels", True)),
            dry_run=bool(cfg.get("dry_run", False)),
            open_results=bool(cfg.get("open_results_in_browser", False)),
            show_tool_output=bool(cfg.get("show_tool_output", False)),
        )


def apply_run_form(cfg: dict, form: RunForm) -> dict:
    """Return a new config with the form fields written in. Other keys stay."""
    out = copy.deepcopy(cfg)
    _put_panel_choice(out, "targets", form.targets_kind, form.targets, form.targets_accessions)
    _put_panel_choice(out, "neighbors", form.neighbors_kind, form.neighbors, form.neighbors_accessions)
    _put(out, "output_prefix", form.output_prefix.strip())
    label = form.archive_label.strip()
    if label:
        _put(out, "archive_label", label)
    elif "archive_label" in out:
        out.pop("archive_label")
    _put(out, "marker_type", form.marker_type.strip())
    _put(out, "assay", form.assay.strip())
    _put(out, "diversity", "virus" if form.diversity == "virus" else "conserved")

    identity = _section(out, "identity_check")
    _put(identity, "target_species", form.target_species.strip())
    _put(identity, "enabled", bool(form.identity_enabled))
    _put(identity, "min_ani", float(form.min_ani))
    local = _section(identity, "local_check")
    _put(local, "enabled", bool(form.local_identity))

    reference = form.coordinate_reference.strip()
    if reference:
        _put(out, "coordinate_reference", reference)
    else:
        out.pop("coordinate_reference", None)

    filters = _section(out, "filters")
    _put(filters, "min_length", int(form.min_length))
    _put(filters, "max_length", int(form.max_length))
    _put_pair(filters, "gc_range", form.gc_min, form.gc_max, whole=True)
    _put(filters, "mappability_threshold", float(form.mappability_threshold))
    _put(filters, "max_blast_hits", int(form.max_blast_hits))
    _put(filters, "min_target_sensitivity", float(form.min_target_sensitivity))
    _put(filters, "max_scored_target_contigs", int(form.max_scored_contigs))
    scoring = _section(out, "scoring")
    _align_band(_section(scoring, "length"), form.min_length, form.max_length)
    _align_band(_section(scoring, "gc"), form.gc_min, form.gc_max)

    mappability = _section(out, "mappability")
    genmap_on = bool(form.genmap_enabled) and sys.platform != "win32"
    _put(mappability, "enabled", genmap_on)
    index = form.genmap_index.strip()
    if genmap_on and not index:
        raise ValueError("Set a GenMap index folder.\n\nHow to fix it: Choose a folder for the GenMap index. Use a new folder for a new organism. Or turn GenMap off.")
    if index:
        _put(mappability, "index", index)
    _put(mappability, "neighbor_index_genomes_per_species", int(form.neighbor_per_species))
    _put(mappability, "target_index_genomes", int(form.target_index_genomes))
    _put(mappability, "k", int(form.genmap_k))
    _put(mappability, "e", int(form.genmap_e))

    primer3 = _section(out, "primer3")
    _put(primer3, "min_tm", float(form.min_tm))
    _put(primer3, "opt_tm", float(form.opt_tm))
    _put(primer3, "max_tm", float(form.max_tm))
    _put_pair(primer3, "product_range", form.product_min, form.product_max, whole=True)
    _put(primer3, "num_return", int(form.num_return))
    _put(primer3, "template_flank", int(form.template_flank))
    _put(primer3, "min_site_conservation", float(form.min_site_conservation))
    _put(primer3, "min_size", int(form.primer_min_size))
    _put(primer3, "opt_size", int(form.primer_opt_size))
    _put(primer3, "max_size", int(form.primer_max_size))
    _put(primer3, "probe_min_size", int(form.probe_min_size))
    _put(primer3, "probe_opt_size", int(form.probe_opt_size))
    _put(primer3, "probe_max_size", int(form.probe_max_size))
    _put(primer3, "probe_min_tm", float(form.probe_min_tm))
    _put(primer3, "probe_opt_tm", float(form.probe_opt_tm))
    _put(primer3, "probe_max_tm", float(form.probe_max_tm))

    blast = _section(out, "blast")
    _put(blast, "enabled", bool(form.blast_enabled))
    _put(blast, "exclude_target", bool(form.exclude_target))
    _put(blast, "broader_db", form.broader_db.strip())
    _put(blast, "evalue", float(form.evalue))
    _put(blast, "min_identity", float(form.min_identity))
    _put(blast, "min_query_coverage", float(form.min_query_coverage))
    _put(blast, "include_probe", bool(form.include_probe))

    uniqueness = _section(out, "uniqueness")
    _put(uniqueness, "k", int(form.k))
    _put(uniqueness, "min_target_fraction", float(form.min_target_fraction))
    _put(uniqueness, "min_region_length", int(form.min_region_length))
    _put(uniqueness, "max_gap", int(form.max_gap))

    resources = _section(out, "resources")
    _put(resources, "max_candidates", int(form.max_candidates))
    _put(resources, "target_mismatches", int(form.target_mismatches))
    _put(resources, "neighbor_mismatches", int(form.neighbor_mismatches))

    guppy = _section(out, "guppy")
    _put(guppy, "enabled", True)
    _put(guppy, "model", form.guppy_model.strip() or "source/src/models/guppy.joblib")
    _put(guppy, "explore_regions", int(form.explore_regions))
    _put(guppy, "penalty_slots", int(form.penalty_slots))
    _put(guppy, "novel_slots", int(form.novel_slots))
    _put_optional_whole(guppy, "explore_seed", form.explore_seed)

    training = _section(out, "training_log")
    _put(training, "enabled", True)
    _put(training, "path", form.training_path.strip() or "source/data/training_data.tsv")

    pool = _section(out, "training_pool")
    _put(pool, "enabled", bool(form.pool_enabled))
    _put(pool, "repo", form.pool_repo.strip() or "ejac6002/GUP-training")
    if not str(pool.get("branch") or "").strip():
        pool["branch"] = "main"
    _put(pool, "contribute", bool(form.pool_contribute))

    _put_default(out, "reuse_unchanged_panels", not form.fresh, True)
    _put_default(out, "dry_run", bool(form.dry_run), False)
    _put(out, "open_results_in_browser", bool(form.open_results))
    _put_default(out, "show_tool_output", bool(form.show_tool_output), False)
    return out


def _put_optional_whole(mapping: dict, key: str, text: str) -> None:
    """Blank leaves a missing seed missing, and keeps an existing null as null."""
    text = text.strip()
    if not text:
        if key not in mapping or mapping.get(key) is None:
            return
        mapping[key] = None
        return
    _put(mapping, key, int(text))


def guppy_train_args(form: RunForm, config_path: Path) -> list[str]:
    """Arguments for ``python -m genomic_uniquity_pipeline.guppy train``."""
    training = form.training_path.strip()
    model = form.guppy_model.strip()
    if not training:
        raise ValueError("Set the training data file before training Guppy")
    if not model:
        raise ValueError("Set the Guppy model file before training Guppy")
    share = (form.penalty_slots / form.max_candidates) if form.max_candidates else 0.0
    return [
        "-m",
        "genomic_uniquity_pipeline.guppy",
        "train",
        str(Path(training).expanduser()),
        "--out",
        str(Path(model).expanduser()),
        "--config",
        str(config_path),
        "--penalty-share",
        f"{share:.6g}",
    ]


def _put_default(mapping: dict, key: str, value, default) -> None:
    """Leave a missing key missing when the form still has its default."""
    if key not in mapping and value == default:
        return
    _put(mapping, key, value)


def _with_fix(text: str, fix: str) -> str:
    body = text.strip()
    if "How to fix it:" in body:
        return body
    return body + "\n\nHow to fix it: " + fix


def _folder_problem(value, label: str) -> str:
    """A plain message when a folder panel is missing or has no FASTA files."""
    if isinstance(value, dict) or not isinstance(value, list):
        return ""
    for item in value:
        path = Path(str(item)).expanduser()
        if path.is_file() and path.suffix.lower() in _FASTA_SUFFIXES:
            continue
        if not path.exists():
            return (
                f"The {label} folder is not on this computer: {path}\n\n"
                "How to fix it: Choose a folder of FASTA files, or switch that panel to NCBI accessions."
            )
        if not path.is_dir():
            return (
                f"The {label} path is not a folder of FASTA files: {path}\n\n"
                "How to fix it: Choose a folder whose genome files end in .fa, .fna, or .fasta. "
                ".gz files are not read."
            )
        names = [item.name for item in path.iterdir() if item.is_file()]
        fasta = [name for name in names if Path(name).suffix.lower() in _FASTA_SUFFIXES]
        if fasta:
            continue
        return (
            f"The {label} folder has no FASTA files.\n\n"
            "How to fix it: Put genome files ending in .fa, .fna, or .fasta directly in that folder, "
            "not in a subfolder. .gz files are not read."
        )
    return ""


def _reference_problem(cfg: dict) -> str:
    name = str(cfg.get("coordinate_reference") or "").strip()
    if not name:
        return ""
    targets = cfg.get("targets")
    if not isinstance(targets, list) or not targets:
        return ""
    folder = Path(str(targets[0])).expanduser()
    if not folder.is_dir():
        return ""
    if (folder / Path(name).name).is_file():
        return ""
    return (
        f"The coordinate reference {Path(name).name} is not in the target folder.\n\n"
        "How to fix it: Choose a FASTA file from the target folder, or leave the field blank "
        "to use the longest target."
    )


def preflight_message(cfg: dict, *, missing_tools: Sequence[str] | None = None) -> str:
    """Why this config should not start, or an empty string when it can.

    ``missing_tools`` skips the PATH lookup. Pass an empty list in tests.
    """
    from genomic_uniquity_pipeline.pipeline import validate_config

    try:
        validate_config(cfg)
    except ValueError as exc:
        return _with_fix(
            str(exc),
            "Fix the setting named above, then start the run again.",
        )
    for key, label in (("targets", "target"), ("neighbors", "neighbor")):
        problem = _folder_problem(cfg.get(key), label)
        if problem:
            return problem
    problem = _reference_problem(cfg)
    if problem:
        return problem
    if missing_tools is None:
        required = REQUIRED_TOOLS
        if sys.platform == "win32" or not bool((cfg.get("mappability") or {}).get("enabled", True)):
            required = tuple(name for name in required if name != "genmap")
        missing_tools = [name for name in required if shutil.which(name) is None]
    if missing_tools:
        shown = ", ".join(_TOOL_NAMES.get(name, name) for name in missing_tools)
        if sys.platform == "win32":
            fix = (
                "Open Genomic Uniquity Pipeline from the Start menu. If Primer3, SeqKit, "
                "or BLAST are still missing, double-click Windows Install."
            )
        else:
            fix = (
                "Start the app with ./source/run_app.sh so GenMap, Primer3, SeqKit, and BLAST "
                "are on PATH. If they are still missing, double-click Mac Install."
            )
        return f"These tools are not available: {shown}.\n\nHow to fix it: {fix}"
    from genomic_uniquity_pipeline.disk_cache import (
        MIN_FREE_BYTES,
        format_bytes,
        free_bytes,
    )

    output = project_path(str(cfg.get("output_prefix") or "output"))
    available = free_bytes(output)
    if available < MIN_FREE_BYTES:
        return (
            f"This computer has only {format_bytes(available)} free, and a run needs "
            f"at least {format_bytes(MIN_FREE_BYTES)}.\n\n"
            "How to fix it: Free space on that disk, or use Clear cache to remove "
            "downloads, GenMap indexes, and other files a later run can rebuild."
        )
    return ""


def run_flag_args(form: RunForm) -> list[str]:
    """Command-line flags the window passes for the checkboxes under the form."""
    flags: list[str] = []
    if form.fresh:
        flags.append("--fresh")
    if form.dry_run:
        flags.append("--dry-run")
    flags.append("--open-results" if form.open_results else "--no-open-results")
    flags.append("--show-tool-output" if form.show_tool_output else "--no-show-tool-output")
    return flags
