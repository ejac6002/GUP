# ncbi.py - download nucleotide FASTAs by NCBI accession for pipeline panels
#
# This module is NOT a BLAST database helper and does NOT call remote BLAST.
# When config (or a one-off call) passes accessions, download_accessions():
#   1) tries NCBI Datasets genome ZIP downloads (best for GCF_/GCA_ assemblies)
#   2) if that yields no FASTA (common for NC_/nucleotide IDs), falls back to
#      Entrez efetch db=nuccore rettype=fasta
# Cached under cache_dir/<panel_name>/ with ncbi_manifest.json (accessions,
# paths, SHA-256). Those FASTAs feed M.U.P./GenMap/SeqKit like any other local
# panel. Building a BLAST DB still requires makeblastdb separately.
from __future__ import annotations
import hashlib
import io
import json
import re
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from .legacy_pipeline import PipelineError

_DATASETS_GENOME = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/"
)
_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def run_download_name(label: str, output_prefix: str) -> str:
    """Folder name for genomes downloaded for one run.

    Uses the run name when it is filled in, and otherwise the output
    folder's name, so two runs do not share one pile of FASTA files.
    """
    raw = label.strip() or Path(output_prefix.strip() or "output/run").name
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", raw).strip("._-")
    return (cleaned or "run")[:64]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()

    with path.open("rb") as handle:

        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)

    return digest.hexdigest()


def _write_manifest(
    manifest_path: Path,
    *,
    source: str,
    accessions: list[str],
    url: str,
    fasta_paths: list[Path],
) -> None:
    manifest = {
        "source": source,
        "accessions": accessions,
        "url": url,
        "fasta_files": [str(path.resolve()) for path in fasta_paths],
        "sha256": {str(path.resolve()): _sha256(path) for path in fasta_paths},
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def _saved_fasta_name(member: str) -> str:
    """Name a downloaded FASTA after its accession so the file is easy to find."""
    path = Path(member)
    for part in reversed(path.parts[:-1]):
        if part.startswith(("GCF_", "GCA_", "NC_", "NZ_")):
            if path.stem.lower() in {"genomic", "genome"}:
                return f"{part}{path.suffix.lower() or '.fna'}"
            return f"{part}_{path.name}"
    return path.name


def _unique_name(name: str, used: set[str]) -> str:
    if name not in used:
        used.add(name)
        return name
    stem = Path(name).stem
    suffix = Path(name).suffix
    number = 2
    while True:
        candidate = f"{stem}_{number}{suffix}"
        if candidate not in used:
            used.add(candidate)
            return candidate
        number += 1


def _keep_only(panel_dir: Path, fasta_paths: list[Path]) -> None:
    """Leave only this download's FASTAs in the folder."""
    kept = {path.resolve() for path in fasta_paths}
    for item in panel_dir.iterdir():
        if item.is_file() and item.suffix.lower() in {".fa", ".fna", ".fasta"} and item.resolve() not in kept:
            item.unlink()


def _extract_datasets_fastas(archive: zipfile.ZipFile, panel_dir: Path) -> list[Path]:
    # Datasets returns a ZIP; keep only nucleotide FASTA members for panel staging.
    fasta_paths: list[Path] = []
    used: set[str] = set()
    for member in sorted(archive.namelist()):
        if not member.lower().endswith((".fna", ".fasta", ".fa")):
            continue
        output = panel_dir / _unique_name(_saved_fasta_name(member), used)
        output.write_bytes(archive.read(member))
        fasta_paths.append(output)
    return fasta_paths


def _split_fasta_records(text: str) -> list[tuple[str, str]]:
    """Return (header_id, full_record_text) pairs from a multi-FASTA string."""
    records: list[tuple[str, str]] = []
    chunks = re.split(r"(?=>)", text.strip())
    for chunk in chunks:
        chunk = chunk.strip()
        if not chunk.startswith(">"):
            continue
        header = chunk.splitlines()[0][1:].strip()
        record_id = header.split()[0] if header else f"record_{len(records) + 1}"
        records.append((record_id, chunk + "\n"))
    return records


def _download_nuccore_fastas(accessions: list[str], panel_dir: Path) -> tuple[list[Path], str]:
    """Fetch nucleotide FASTAs via Entrez efetch (works for NC_/NZ_/etc.)."""
    query = urllib.parse.urlencode(
        {
            "db": "nuccore",
            "id": ",".join(accessions),
            "rettype": "fasta",
            "retmode": "text",
        }
    )
    url = f"{_EFETCH}?{query}"
    try:
        with urllib.request.urlopen(url, timeout=300) as response:
            text = response.read().decode("utf-8", errors="replace")
    except Exception as exc:
        raise PipelineError(
            f"NCBI did not return the requested sequences: {exc}",
            "Check the accession numbers and your network connection, or use local FASTA files instead.",
        ) from exc

    records = _split_fasta_records(text)
    if not records:
        raise PipelineError(
            "NCBI returned no sequence for those accessions.",
            "Check the accession numbers, or download the FASTA files yourself and point the panel at that folder.",
        )

    by_id = {record_id: body for record_id, body in records}
    fasta_paths: list[Path] = []
    missing: list[str] = []
    used: set[str] = set()
    for accession in accessions:
        body = by_id.get(accession)
        if body is None:
            # Sometimes version suffixes differ; match by prefix.
            matches = [v for k, v in by_id.items() if k.startswith(accession.split(".")[0])]
            body = matches[0] if len(matches) == 1 else None
        if body is None:
            missing.append(accession)
            continue
        output = panel_dir / _unique_name(f"{accession}.fna", used)
        output.write_text(body, encoding="utf-8")
        fasta_paths.append(output)

    if missing:
        raise PipelineError(
            f"NCBI did not return a genome for: {', '.join(missing)}.",
            "Check those accession numbers, or remove them and use FASTA files instead.",
        )
    if len(fasta_paths) != len(accessions):
        raise PipelineError(
            "NCBI returned a different number of sequences than requested.",
            "Check the accession list for duplicates or retired accessions, then try again.",
        )
    return fasta_paths, url


def download_accessions(accessions: list[str], cache_dir: Path, panel_name: str) -> list[str]:
    """Download nucleotide FASTAs for accessions into cache_dir/panel_name.

    Prefers NCBI Datasets genome packages (assemblies). Falls back to Entrez
    nuccore FASTA for nucleotide accessions such as NC_*. Returns absolute paths
    to cached files. Reuses an existing ncbi_manifest.json when the accession
    list and files still match.
    """
    cleaned = [accession.strip() for accession in accessions if accession.strip()]

    if not cleaned:
        raise PipelineError(
            f"The {panel_name} accession list is empty.",
            "Add accession numbers, or switch that panel to a folder of FASTA files.",
        )

    panel_dir = cache_dir / panel_name
    manifest_path = panel_dir / "ncbi_manifest.json"
    datasets_url = (
        _DATASETS_GENOME
        + urllib.parse.quote(",".join(cleaned), safe=",.")
        + "/download?include_annotation_type=GENOME_FASTA&filename=ncbi_dataset.zip"
    )

    if manifest_path.exists():
        # A complete matching manifest lets repeated runs use local files without downloading again.
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

        if manifest.get("accessions") == cleaned:
            cached = [Path(path) for path in manifest.get("fasta_files", [])]

            if cached and all(path.exists() for path in cached):
                _keep_only(panel_dir, cached)
                return [str(path) for path in cached]

    panel_dir.mkdir(parents=True, exist_ok=True)

    fasta_paths: list[Path] = []
    source = ""
    used_url = datasets_url

    try:
        with urllib.request.urlopen(datasets_url, timeout=300) as response:
            payload = response.read()
        archive = zipfile.ZipFile(io.BytesIO(payload))
        fasta_paths = _extract_datasets_fastas(archive, panel_dir)
        if fasta_paths:
            source = "NCBI Datasets API (genome FASTA download; not a BLAST database)"
    except Exception:
        # Datasets often fails or returns README-only ZIPs for nucleotide NC_* IDs.
        fasta_paths = []

    if not fasta_paths:
        fasta_paths, used_url = _download_nuccore_fastas(cleaned, panel_dir)
        source = "NCBI Entrez efetch nuccore FASTA (not a BLAST database)"

    _keep_only(panel_dir, fasta_paths)
    _write_manifest(
        manifest_path,
        source=source,
        accessions=cleaned,
        url=used_url,
        fasta_paths=fasta_paths,
    )
    return [str(path.resolve()) for path in fasta_paths]
