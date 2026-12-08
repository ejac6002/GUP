# test_gene_locus.py - genic / intergenic / mixed labels for passing amplicons
from genomic_uniquity_pipeline.gene_locus import (
    _gff_from_datasets_zip,
    _gff_from_eutils,
    accession_of,
    amplicon_interval,
    annotate_locus_column,
    genomity,
    locus_label,
    parse_gff,
    report_sort_key,
)
from pathlib import Path
from genomic_uniquity_pipeline.legacy_pipeline import write_reports


GFF = """\
##gff-version 3
NZ_1	RefSeq	gene	100	160	.	+	.	ID=gene1;gene=celA;locus_tag=CMM_RS00010
NZ_1	RefSeq	CDS	100	160	.	+	0	ID=cds1;Parent=gene1;gene=celA;product=cellulase
NZ_1	RefSeq	gene	200	240	.	+	.	ID=gene2;locus_tag=CMM_RS00020
NZ_1	RefSeq	pseudogene	300	340	.	+	.	ID=gene3;gene=pat-1;gene_synonym=pdx2
NZ_1	RefSeq	gene	400	500	.	+	.	ID=gene4;Name=CMM_RS00030;locus_tag=CMM_RS00030
NZ_1	RefSeq	CDS	400	500	.	+	0	ID=cds4;Parent=gene4;Name=WP_1;protein_id=WP_1;locus_tag=CMM_RS00030;product=DciA family protein
NZ_1	RefSeq	gene	600	700	.	+	.	ID=gene5;Name=CMM_RS00040;locus_tag=CMM_RS00040
NZ_1	RefSeq	tRNA	600	700	.	+	.	ID=rna5;Parent=gene5;product=tRNA-Ile
NZ_1	RefSeq	gene	800	900	.	+	.	ID=gene6;locus_tag=CMM_RS00050
"""


def _row(**overrides):
    # Marker AAAA at genome 100-103. Template is TT + marker + GG.
    # Left primer TTAA starts at template 0; right primer site ends at template 7.
    base = {
        "candidate_id": "P1",
        "pass": True,
        "contig": "NZ_1",
        "sequence": "AAAA",
        "start_pos": 100,
        "template_sequence": "TTAAAAGG",
        "left": "TTAA",
        "right": "CCTT",
        "left_start": 0,
        "right_start": 7,
    }
    base.update(overrides)
    return base


def test_parse_gff_prefers_gene_symbols_over_cds_duplicates():
    genes = parse_gff(GFF)
    assert [
        (gene.name, gene.product, gene.synonym, gene.locus_tag, gene.start, gene.end)
        for gene in genes
    ] == [
        ("celA", "cellulase", "", "CMM_RS00010", 100, 160),
        ("", "", "", "CMM_RS00020", 200, 240),
        ("pat-1", "", "pdx2", "", 300, 340),
        ("", "DciA family protein", "", "CMM_RS00030", 400, 500),
        ("", "tRNA-Ile", "", "CMM_RS00040", 600, 700),
        ("", "", "", "CMM_RS00050", 800, 900),
    ]


def test_cds_product_is_used_when_the_file_has_no_genes():
    text = (
        "NZ_1\tRefSeq\tCDS\t100\t160\t.\t+\t0\t"
        "ID=cds1;Name=WP_1;protein_id=WP_1;locus_tag=CMM_RS00010;"
        "product=chromosomal replication initiator protein DnaA\n"
    )
    gene = parse_gff(text)[0]
    assert gene.name == ""
    assert gene.product == "chromosomal replication initiator protein DnaA"
    assert gene.locus_tag == "CMM_RS00010"


def test_amplicon_interval_maps_template_coordinates_onto_the_reference():
    assert amplicon_interval(_row()) == ("NZ_1", 98, 105)


def test_a_shared_template_is_placed_from_its_id():
    whole = {
        "template_id": "region_68|shared|NC_004750.1:2921..3111",
        "left_start": 0,
        "right_start": 190,
    }
    assert amplicon_interval(whole) == ("NC_004750.1", 2921, 3111)
    partial = {
        "template_id": "region_1|shared|c1:100..200",
        "template_sequence": "N" * 20 + "ACGT" + "N" * 77,
        "left": "ACGT",
        "right": "ACGT",
    }
    assert amplicon_interval(partial) == ("c1", 120, 123)


def test_locus_label_is_genic_intergenic_or_mixed():
    genes = parse_gff(GFF)
    assert locus_label("NZ_1", 110, 130, genes) == (
        "genic\nname: celA\nproduct: cellulase\nlocus_tag: CMM_RS00010"
    )
    assert locus_label("NZ_1", 170, 190, genes) == "intergenic"
    assert locus_label("NZ_1", 150, 180, genes) == (
        "mixed\nname: celA\nproduct: cellulase\nlocus_tag: CMM_RS00010"
    )
    assert locus_label("NZ_1", 150, 210, genes) == (
        "mixed\nname: celA\nproduct: cellulase\nlocus_tag: CMM_RS00010\n\n"
        "locus_tag: CMM_RS00020"
    )
    assert locus_label("NZ_1", 310, 330, genes) == "genic\nname: pat-1\nsynonym: pdx2"
    assert genomity("NZ_1", 110, 130, genes) == 1.0
    assert genomity("NZ_1", 170, 190, genes) == 0.0
    assert genomity("NZ_1", 150, 169, genes) == 0.55


def test_accession_of_reads_assembly_and_nucleotide_ids():
    assert accession_of(Path("GCF_000219625.1_MYCGR_v2.0_genomic.fna")) == "GCF_000219625.1"
    assert accession_of(Path("NC_001886.1.fna")) == "NC_001886.1"
    assert accession_of(Path("AF285170.1.fna")) == "AF285170.1"
    assert accession_of(Path("targets.fasta")) is None


def test_eutils_gff_is_kept_and_a_zip_without_annotation_is_not():
    assert _gff_from_eutils("##gff-version 3\nNC_1\tRefSeq\tgene\t1\t9\t.\t+\t.\tID=g\n").startswith(b"##gff")
    assert _gff_from_eutils("<html>error</html>") is None
    assert _gff_from_datasets_zip(b"not a zip") is None


def test_rows_with_a_placed_amplicon_are_labeled():
    genes = parse_gff(GFF)
    passing = _row()
    failing = _row(candidate_id="P2", **{"pass": False})
    unlabeled = _row(candidate_id="P3", sequence="NNNN")
    assert annotate_locus_column([passing, failing, unlabeled], genes) == 2
    assert passing["locus"] == (
        "mixed\nname: celA\nproduct: cellulase\nlocus_tag: CMM_RS00010"
    )
    assert passing["genomity"] == 0.75
    assert failing["genomity"] == 0.75
    assert unlabeled["locus"] == ""
    assert unlabeled["genomity"] == ""
    blank = _row()
    assert annotate_locus_column([blank], None) == 0
    assert blank["genomity"] == ""


def test_passing_pairs_sort_highest_genomity_first():
    rows = [
        {"pass": True, "genomity": 0.0, "strict_sensitivity": 1, "tolerant_sensitivity": 1,
         "blast_off_target_hits": 0, "off_target_count": 0, "penalty": 1, "candidate_id": "low"},
        {"pass": True, "genomity": 1.0, "strict_sensitivity": 1, "tolerant_sensitivity": 1,
         "blast_off_target_hits": 0, "off_target_count": 0, "penalty": 9, "candidate_id": "high"},
        {"pass": False, "genomity": "", "strict_sensitivity": 1, "tolerant_sensitivity": 1,
         "blast_off_target_hits": 0, "off_target_count": 0, "penalty": 0, "candidate_id": "fail"},
    ]
    assert [row["candidate_id"] for row in sorted(rows, key=report_sort_key)] == ["high", "low", "fail"]


def test_results_table_has_locus_as_the_third_column(tmp_path):
    reference = tmp_path / "ref.fasta"
    reference.write_text(">NZ_1\n" + ("A" * 20) + "\n", encoding="utf-8")
    row = _row(
        contig="ctg", sequence="A" * 10, start_pos=1, end_pos=10,
        template_sequence="A" * 10, left="A", right="T",
        left_start=0, right_start=9, locus="genic\nname: celA",
    )
    row.update({
        "template_id": "t1", "internal": None, "left_tm": 60, "right_tm": 60,
        "product_size": 10, "penalty": 1, "strict_sensitivity": 1,
        "tolerant_sensitivity": 1, "off_target_count": 0, "specificity": 1,
        "test_errors": 0,
    })
    write_reports([row], [], tmp_path, target_paths=[reference], target_label="locus")
    header = (tmp_path / "results.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header[:4] == ["candidate_id", "template_id", "locus", "genomity"]
    tsv = (tmp_path / "results.tsv").read_text(encoding="utf-8")
    assert "genic\nname: celA" in tsv
    html = (tmp_path / "results.html").read_text(encoding="utf-8")
    assert "<th>locus</th>" in html
    assert "<b>genic</b><br>name: celA" in html
    assert "Fraction of the amplicon" in html
