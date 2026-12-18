# test_primer_sites.py - seqkit locate parsing and PCR product pairing
from pathlib import Path

import genomic_uniquity_pipeline.legacy_pipeline as legacy
from genomic_uniquity_pipeline.legacy_pipeline import PrimerSite, parse_primer_sites, pcr_products

LEFT = "ATCGTCGTGTCGCTGCTC"
RIGHT = "ACCATGGCGACCGTGATG"
HEADER = "seqID\tpatternName\tpattern\tstrand\tstart\tend\tmatched\n"


def _primer() -> legacy.PrimerSet:
    return legacy.PrimerSet(
        candidate_id="P1", template_id="t", left=LEFT, right=RIGHT, internal=None,
        left_tm=60.0, right_tm=60.0, internal_tm=None, left_gc=60.0, right_gc=55.0,
        product_size=101, penalty=0.1, template_sequence="A" * 200,
    )


def _row(contig, pattern, strand, start, matched):
    end = start + len(pattern) - 1
    return f"{contig}\t{pattern}\t{pattern}\t{strand}\t{start}\t{end}\t{matched}\n"


def test_parse_counts_mismatches_against_primer(tmp_path: Path):
    path = tmp_path / "sites.tsv"
    path.write_text(
        HEADER
        + _row("c1", LEFT, "+", 824707, LEFT)
        + _row("c1", RIGHT, "-", 824790, "TCCATGGCGACCGTGATC"),
        encoding="utf-8",
    )
    sites = parse_primer_sites(path, _primer())
    assert sites == [
        PrimerSite("c1", "F", "+", 824707, 824724, 0),
        PrimerSite("c1", "R", "-", 824790, 824807, 2),
    ]


def test_parse_missing_or_header_only_is_no_site(tmp_path: Path):
    header_only = tmp_path / "h.tsv"
    header_only.write_text(HEADER, encoding="utf-8")
    assert parse_primer_sites(tmp_path / "missing.tsv", _primer()) == []
    assert parse_primer_sites(header_only, _primer()) == []


def test_forward_and_reverse_orientation_products():
    sites = [
        PrimerSite("c1", "F", "+", 824707, 824724, 0),
        PrimerSite("c1", "R", "-", 824790, 824807, 1),
        PrimerSite("c2", "R", "+", 100, 117, 0),
        PrimerSite("c2", "F", "-", 183, 200, 2),
    ]
    assert sorted(pcr_products(sites)) == [(101, 1), (101, 2)]


def test_distant_weak_site_does_not_mask_true_product():
    sites = [
        PrimerSite("c1", "F", "+", 1000, 1017, 0),
        PrimerSite("c1", "R", "-", 1083, 1100, 0),
        PrimerSite("c1", "R", "-", 2983, 3000, 3),
    ]
    assert sorted(pcr_products(sites)) == [(101, 0), (2001, 3)]


def test_non_products_are_rejected():
    sites = [
        PrimerSite("c1", "F", "+", 1000, 1017, 0),
        PrimerSite("c1", "R", "-", 500, 517, 0),       # upstream: diverging
        PrimerSite("c1", "F", "-", 1100, 1117, 0),     # same primer on both ends
        PrimerSite("c2", "R", "-", 1083, 1100, 0),     # different contig
        PrimerSite("c1", "R", "-", 9000, 9017, 0),     # beyond max product length
    ]
    assert pcr_products(sites) == []
