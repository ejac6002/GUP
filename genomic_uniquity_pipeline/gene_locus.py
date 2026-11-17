# gene_locus.py - genic / intergenic / mixed label for passing amplicons
#
# Uses the annotation reference's NCBI gene (or pseudogene) features. A passing
# amplicon is genic when it sits entirely inside one gene, intergenic when it
# overlaps none, and mixed when it crosses a boundary or overlaps several.
from __future__ import annotations

import io
import re
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

_ACCESSION = re.compile(r"(GC[AF]_\d+\.\d+)")
_DATASETS_GFF = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{accession}"
    "/download?include_annotation_type=GENOME_GFF&filename=ncbi_dataset.zip"
)
_COMPLEMENT = str.maketrans("ACGTRYKMBDHVN", "TGCAYRMKVHDBN")
_GENE_TYPES = {"gene", "pseudogene"}


@dataclass(frozen=True)
class Gene:
    contig: str
    start: int  # 1-based inclusive
    end: int
    name: str
    product: str = ""
    synonym: str = ""
    locus_tag: str = ""


def accession_of(reference: Path) -> str | None:
    match = _ACCESSION.search(reference.name)
    return match.group(1) if match else None


def _attributes(field: str) -> dict[str, str]:
    parsed: dict[str, str] = {}
    for part in field.split(";"):
        part = part.strip()
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        parsed[key.strip()] = urllib.parse.unquote(value.strip())
    return parsed


def _clean(value: str) -> str:
    value = value.strip()
    return "" if not value or value == "-" else value


def _identifiers(attrs: dict[str, str]) -> set[str]:
    """Accessions and locus tags, which are not a gene's name."""
    keys = ("locus_tag", "old_locus_tag", "protein_id", "ID")
    return {cleaned for key in keys if (cleaned := _clean(attrs.get(key, "")))}


def _named_value(attrs: dict[str, str], key: str) -> str:
    """A name-bearing attribute, skipping values that only repeat an identifier."""
    name = _clean(attrs.get(key, ""))
    if not name:
        return ""
    if key != "gene" and name in _identifiers(attrs):
        return ""
    return name


def _annotation_fields(
    attrs: dict[str, str], child_products: Sequence[str] = (),
) -> tuple[str, str, str, str]:
    """name, product, synonym, and locus tag, each blank when NCBI has no value.

    NCBI copies the locus tag into ``Name`` for genes that have no symbol, and
    puts the descriptive name in ``product`` on the child CDS or RNA feature.
    """
    name = _named_value(attrs, "gene") or _named_value(attrs, "Name")
    product = _named_value(attrs, "product")
    if not product:
        identifiers = _identifiers(attrs)
        found: list[str] = []
        for item in child_products:
            if item and item not in identifiers and item not in found:
                found.append(item)
        product = " / ".join(found)
    synonym = _named_value(attrs, "gene_synonym")
    if synonym == name:
        synonym = ""
    locus_tag = _clean(attrs.get("locus_tag", ""))
    if locus_tag == name:
        locus_tag = ""
    return name, product, synonym, locus_tag


def gene_details(gene: Gene) -> str:
    """Labeled annotation values, omitting any field NCBI left blank."""
    parts = []
    if gene.name:
        parts.append(f"name: {gene.name}")
    if gene.product:
        parts.append(f"product: {gene.product}")
    if gene.synonym:
        parts.append(f"synonym: {gene.synonym}")
    if gene.locus_tag:
        parts.append(f"locus_tag: {gene.locus_tag}")
    return "\n".join(parts)


def parse_gff(text: str) -> list[Gene]:
    """Gene and pseudogene features. CDS is used only when the file has no genes.

    Each gene keeps its symbol, product, synonym, and locus tag separately.
    A missing symbol still picks up ``product`` from the child CDS or RNA.
    """
    rows: list[tuple[str, int, int, dict[str, str], str]] = []
    products: dict[str, list[str]] = {}
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        attrs = _attributes(parts[8])
        product = _clean(attrs.get("product", ""))
        if product:
            for parent in attrs.get("Parent", "").split(","):
                parent = parent.strip()
                if parent and product not in products.get(parent, []):
                    products.setdefault(parent, []).append(product)
        kind = parts[2]
        if kind not in _GENE_TYPES and kind != "CDS":
            continue
        try:
            start, end = int(parts[3]), int(parts[4])
        except ValueError:
            continue
        if end < start:
            start, end = end, start
        rows.append((parts[0], start, end, attrs, kind))

    genes: list[Gene] = []
    cds: list[Gene] = []
    for contig, start, end, attrs, kind in rows:
        child_products = products.get(attrs.get("ID", "").strip(), [])
        name, product, synonym, locus_tag = _annotation_fields(attrs, child_products)
        if not any((name, product, synonym, locus_tag)):
            continue
        feature = Gene(contig, start, end, name, product, synonym, locus_tag)
        if kind in _GENE_TYPES:
            genes.append(feature)
        else:
            cds.append(feature)
    chosen = genes or cds
    chosen.sort(key=lambda gene: (
        gene.contig, gene.start, gene.end, gene.name, gene.product, gene.locus_tag,
    ))
    return chosen


def load_gff(path: Path) -> list[Gene]:
    if path.suffix == ".gz":
        import gzip
        text = gzip.open(path, "rt", encoding="utf-8", errors="replace").read()
    else:
        text = path.read_text(encoding="utf-8", errors="replace")
    return parse_gff(text)


def cache_gff(reference: Path, cache_dir: Path) -> Path | None:
    """Return a cached GFF for this assembly, downloading it from NCBI when needed."""
    accession = accession_of(reference)
    if accession is None:
        return None
    folder = cache_dir / "gene_annotations"
    cached = folder / f"{accession}.gff"
    if cached.is_file() and cached.stat().st_size > 0:
        return cached
    url = _DATASETS_GFF.format(accession=urllib.parse.quote(accession))
    try:
        with urllib.request.urlopen(url, timeout=180) as response:
            payload = response.read()
        archive = zipfile.ZipFile(io.BytesIO(payload))
    except (OSError, zipfile.BadZipFile):
        return None
    members = [
        name for name in archive.namelist()
        if name.lower().endswith((".gff", ".gff.gz", ".gff3", ".gff3.gz"))
        and not name.endswith("/")
    ]
    preferred = [name for name in members if "genomic.gff" in name.lower()]
    chosen = preferred or members
    if not chosen:
        return None
    member = chosen[0]
    data = archive.read(member)
    if member.lower().endswith(".gz"):
        import gzip
        data = gzip.decompress(data)
    folder.mkdir(parents=True, exist_ok=True)
    cached.write_bytes(data)
    return cached if cached.stat().st_size else None


def amplicon_interval(row: dict) -> tuple[str, int, int] | None:
    """1-based inclusive genome span of a pair's amplicon on the annotation reference.

    Primer3's right-primer coordinate is the 5' base, so the product runs from
    ``left_start`` through ``right_start`` on the template.
    """
    contig = str(row.get("contig") or "").strip()
    marker = str(row.get("sequence") or "").upper()
    template = str(row.get("template_sequence") or "").upper()
    start_pos = row.get("start_pos")
    if not contig or not marker or not template or start_pos in (None, ""):
        return None
    offset = template.find(marker)
    if offset < 0:
        return None
    template_left = int(start_pos) - 1 - offset
    left_start = row.get("left_start")
    right_start = row.get("right_start")
    if left_start in (None, "") or right_start in (None, ""):
        left = str(row.get("left") or "").upper()
        right = str(row.get("right") or "").upper()
        if not left or not right:
            return None
        left_start = template.find(left)
        right_site = right.translate(_COMPLEMENT)[::-1]
        right_at = template.find(right_site)
        if left_start < 0 or right_at < 0:
            return None
        right_start = right_at + len(right) - 1
    left_start = int(left_start)
    right_start = int(right_start)
    if right_start < left_start:
        return None
    return contig, template_left + left_start + 1, template_left + right_start + 1


def genomity(contig: str, start: int, end: int, genes: Sequence[Gene]) -> float:
    """Fraction of the inclusive amplicon that lies inside any gene, from 0 to 1."""
    length = end - start + 1
    if length <= 0:
        return 0.0
    spans = []
    for gene in genes:
        if gene.contig != contig:
            continue
        low = max(start, gene.start)
        high = min(end, gene.end)
        if low <= high:
            spans.append((low, high))
    spans.sort()
    covered = 0
    previous_end = None
    for low, high in spans:
        if previous_end is not None and low <= previous_end:
            low = previous_end + 1
        if low <= high:
            covered += high - low + 1
            previous_end = high
    return round(covered / length, 3)


def locus_label(contig: str, start: int, end: int, genes: Sequence[Gene]) -> str:
    overlapping = [
        gene for gene in genes
        if gene.contig == contig and gene.start <= end and gene.end >= start
    ]
    if not overlapping:
        return "intergenic"
    labels: list[str] = []
    for gene in overlapping:
        label = gene_details(gene)
        if label and label not in labels:
            labels.append(label)
    contained = [
        gene for gene in overlapping if gene.start <= start and gene.end >= end
    ]
    contained_labels = []
    for gene in contained:
        label = gene_details(gene)
        if label and label not in contained_labels:
            contained_labels.append(label)
    if len(contained_labels) == 1 and contained_labels == labels:
        return "genic\n" + contained_labels[0]
    return "mixed\n" + "\n\n".join(labels)


def annotate_locus_column(rows: Sequence[dict], genes: Sequence[Gene] | None) -> int:
    """Fill ``locus`` and ``genomity`` on passing rows. Other rows stay blank.

    Genomity is the fraction of the amplicon inside a gene. Returns how many
    passing rows received a label.
    """
    labeled = 0
    for row in rows:
        if not row.get("pass") or not genes:
            row["locus"] = ""
            row["genomity"] = ""
            continue
        span = amplicon_interval(row)
        if span is None:
            row["locus"] = ""
            row["genomity"] = ""
            continue
        row["locus"] = locus_label(*span, genes)
        row["genomity"] = genomity(*span, genes)
        labeled += 1
    return labeled


def report_sort_key(row: dict) -> tuple:
    """Passing pairs first, and those ordered by genomity, highest first."""
    raw = row.get("genomity")
    score = float(raw) if raw not in (None, "") else -1.0
    return (
        0 if row.get("pass") else 1,
        -score,
        -float(row.get("strict_sensitivity") or 0),
        -float(row.get("tolerant_sensitivity") or 0),
        int(row.get("blast_off_target_hits") or 0),
        int(row.get("off_target_count") or 0),
        float(row.get("penalty") or 0),
    )
