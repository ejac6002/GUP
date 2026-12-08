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

_ASSEMBLY = re.compile(r"(GC[AF]_\d+\.\d+)")
# RefSeq and GenBank nucleotide records, e.g. NC_001886.1 or AF285170.1.
_NUCLEOTIDE = re.compile(
    r"((?:NC|NG|NT|NW|NM|NR|XM|XR|NZ)_[A-Z0-9]+\.\d+|[A-Z]{1,2}\d{5,}\.\d+)"
)
_DATASETS_GFF = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/{accession}"
    "/download?include_annotation_type=GENOME_GFF&filename=ncbi_dataset.zip"
)
_EFETCH_GFF = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={accession}&rettype=gff3&retmode=text"
)
_COMPLEMENT = str.maketrans("ACGTRYKMBDHVN", "TGCAYRMKVHDBN")
_GENE_TYPES = {"gene", "pseudogene"}
# Shared Primer3 templates are not a M.U.P. region, so the row has no marker
# coordinates. The template id carries the 1-based inclusive genome span.
_SHARED_SPAN = re.compile(r"shared\|(?P<contig>.+):(?P<start>\d+)\.\.(?P<end>\d+)$")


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
    """Assembly accession when the file has one, otherwise a nucleotide accession."""
    name = reference.name
    assembly = _ASSEMBLY.search(name)
    if assembly:
        return assembly.group(1)
    nucleotide = _NUCLEOTIDE.search(name)
    return nucleotide.group(1) if nucleotide else None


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


def _gff_from_datasets_zip(payload: bytes) -> bytes | None:
    """Genomic GFF inside an NCBI Datasets zip, or None when the zip has none."""
    try:
        archive = zipfile.ZipFile(io.BytesIO(payload))
    except zipfile.BadZipFile:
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
    return data or None


def _gff_from_eutils(text: str) -> bytes | None:
    """Nucleotide GFF3 from EFetch. Error pages and empty replies are dropped."""
    if not text.startswith("##gff-version"):
        return None
    return text.encode("utf-8")


def _download_gff(accession: str) -> bytes | None:
    """Datasets genome GFF, then the nucleotide GFF3 for records Datasets does not pack."""
    quoted = urllib.parse.quote(accession)
    try:
        with urllib.request.urlopen(_DATASETS_GFF.format(accession=quoted), timeout=180) as response:
            payload = response.read()
    except OSError:
        payload = b""
    data = _gff_from_datasets_zip(payload) if payload else None
    if data:
        return data
    try:
        with urllib.request.urlopen(_EFETCH_GFF.format(accession=quoted), timeout=180) as response:
            text = response.read().decode("utf-8", errors="replace")
    except OSError:
        return None
    return _gff_from_eutils(text)


def cache_gff(reference: Path, cache_dir: Path) -> Path | None:
    """Return a cached GFF for this reference, downloading it from NCBI when needed."""
    accession = accession_of(reference)
    if accession is None:
        return None
    folder = cache_dir / "gene_annotations"
    cached = folder / f"{accession}.gff"
    if cached.is_file() and cached.stat().st_size > 0:
        return cached
    data = _download_gff(accession)
    if not data:
        return None
    folder.mkdir(parents=True, exist_ok=True)
    cached.write_bytes(data)
    return cached if cached.stat().st_size else None


def _template_primer_bounds(row: dict) -> tuple[int, int] | None:
    """0-based inclusive primer bounds on the Primer3 template."""
    left_start = row.get("left_start")
    right_start = row.get("right_start")
    if left_start in (None, "") or right_start in (None, ""):
        template = str(row.get("template_sequence") or "").upper()
        left = str(row.get("left") or "").upper()
        right = str(row.get("right") or "").upper()
        if not template or not left or not right:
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
    return left_start, right_start


def _shared_amplicon(row: dict) -> tuple[str, int, int] | None:
    """Place a forced shared pair from ``shared|contig:start..end`` in its template id."""
    match = _SHARED_SPAN.search(str(row.get("template_id") or "").strip())
    if match is None:
        return None
    bounds = _template_primer_bounds(row)
    if bounds is None:
        return None
    left_start, right_start = bounds
    template_start = int(match.group("start"))
    template_end = int(match.group("end"))
    length = template_end - template_start + 1
    if length <= 0 or left_start < 0 or right_start >= length:
        return None
    return match.group("contig"), template_start + left_start, template_start + right_start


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
        return _shared_amplicon(row)
    offset = template.find(marker)
    if offset < 0:
        return None
    template_left = int(start_pos) - 1 - offset
    bounds = _template_primer_bounds(row)
    if bounds is None:
        return None
    left_start, right_start = bounds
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
    """Fill ``locus`` and ``genomity`` on every row whose amplicon can be placed.

    Genomity is the fraction of the amplicon inside a gene. A row with no
    placeable amplicon, or a run with no gene annotation, stays blank.
    Returns how many rows received a label.
    """
    labeled = 0
    for row in rows:
        span = amplicon_interval(row) if genes else None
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
