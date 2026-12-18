# test_results_html.py - results.html row coloring for pass / compute-error / fail
import zipfile

from genomic_uniquity_pipeline.legacy_pipeline import AmpliconResult, result_row_class, write_reports


def _row(**overrides):
    base = {
        "strict_sensitivity": 1.0,
        "tolerant_sensitivity": 1.0,
        "off_target_count": 0,
        "blast_off_target_hits": 0,
        "max_blast_hits": 0,
        "test_errors": 0,
        "pass": True,
    }
    base.update(overrides)
    return base


def test_result_row_class_pass_error_fail():
    assert result_row_class(_row(**{"pass": True})) == "pass"
    assert result_row_class(_row(
        **{"pass": False}, tolerant_sensitivity=1.0, off_target_count=0, test_errors=2,
    )) == "error"
    assert result_row_class(_row(
        **{"pass": False}, strict_sensitivity=0.5, tolerant_sensitivity=0.5,
        off_target_count=0, blast_off_target_hits=None, test_errors=0,
    )) == "exclusive"
    assert result_row_class(_row(
        **{"pass": False}, tolerant_sensitivity=1.0, off_target_count=1, test_errors=3,
    )) == "fail"
    assert result_row_class(_row(
        **{"pass": False}, tolerant_sensitivity=1.0, off_target_count=0,
        blast_off_target_hits=3, max_blast_hits=0, test_errors=0,
    )) == "fail"


def test_write_reports_marks_compute_error_rows_yellow(tmp_path):
    rows = [
        {
            "candidate_id": "P1", "template_id": "t1", "left": "A", "right": "T",
            "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
            "penalty": 1.0, "strict_sensitivity": 1.0, "tolerant_sensitivity": 1.0,
            "off_target_count": 0, "blast_off_target_hits": 0, "max_blast_hits": 0,
            "specificity": 1.0, "test_errors": 0, "pass": True,
            "contig": "ctg1", "start_pos": 1, "end_pos": 10, "sequence": "ACGTACGTAC",
        },
        {
            "candidate_id": "P2", "template_id": "t2", "left": "A", "right": "T",
            "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
            "penalty": 1.0, "strict_sensitivity": 1.0, "tolerant_sensitivity": 1.0,
            "off_target_count": 0, "blast_off_target_hits": 0, "max_blast_hits": 0,
            "specificity": 1.0, "test_errors": 2, "pass": False,
            "contig": "ctg1", "start_pos": 21, "end_pos": 30, "sequence": "TTTTTTTTTT",
        },
        {
            "candidate_id": "P3", "template_id": "t3", "left": "A", "right": "T",
            "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
            "penalty": 1.0, "strict_sensitivity": 0.0, "tolerant_sensitivity": 0.0,
            "off_target_count": 1, "blast_off_target_hits": 2, "max_blast_hits": 0,
            "specificity": 0.0, "test_errors": 0, "pass": False,
            "contig": "ctg1", "start_pos": 41, "end_pos": 50, "sequence": "GGGGGGGGGG",
        },
        {
            "candidate_id": "P4", "template_id": "t4", "left": "A", "right": "T",
            "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
            "penalty": 1.0, "strict_sensitivity": 0.6, "tolerant_sensitivity": 0.8,
            "off_target_count": 0, "blast_off_target_hits": None, "max_blast_hits": None,
            "specificity": 1.0, "test_errors": 0, "pass": False,
            "contig": "ctg1", "start_pos": 51, "end_pos": 60, "sequence": "CCCCCCCCCC",
        },
    ]
    tests = [
        AmpliconResult("P2", "target", "a.fasta", 0, False, (), False, "out.fasta", "boom timeout"),
    ]
    target = tmp_path / "target.fasta"
    target.write_text(">ctg1\n" + ("A" * 60) + "\n", encoding="utf-8")
    neighbor = tmp_path / "neighbor_a.fasta"
    neighbor.write_text(
        ">NZ_TEST.1 Clavibacter nebraskensis strain DEMO chromosome, complete genome\n"
        + ("T" * 40) + "\n",
        encoding="utf-8",
    )
    write_reports(
        rows, tests, tmp_path,
        target_paths=[target],
        neighbor_paths=[neighbor],
        target_label="demo_target",
    )
    html = (tmp_path / "results.html").read_text(encoding="utf-8")
    with zipfile.ZipFile(tmp_path / "results.html.zip") as archive:
        assert archive.namelist() == ["results.html"]
        assert archive.read("results.html").decode("utf-8") == html
    assert "class='pass'" in html
    assert "class='exclusive'" in html
    assert "class='error'" in html
    assert "class='fail'" in html
    assert ".error{background:#ffe082}" in html
    assert "class='row-legend'" in html
    assert "biology OK but SeqKit/test errors" not in html
    assert "in no neighbor, and BLAST found nothing" in html
    assert "Error</span>" in html
    assert "annotated_demo_target.txt" in html
    assert "Annotated target map" in html or "Annotated target FASTA" in html
    assert 'id="annotated-map"' in html or "id='annotated-map'" in html
    assert "map-pass" in html
    assert "map-exclusive" in html
    assert "map-error" in html
    assert "map-fail" in html
    assert 'href="#marker-P1"' in html or "href='#marker-P1'" in html
    assert 'id="marker-P1"' in html or "id='marker-P1'" in html
    assert "jump-link" in html
    assert "scroll-progress" in html
    assert "to-top" in html
    assert 'id="top"' in html or "id='top'" in html
    assert "Computational error notes" not in html
    assert "<thead><tr><th class='row-index'>index</th><th>candidate_id" in html
    assert [html.count(f"<td class='row-index'>{n}</td>") for n in (1, 2, 3, 4, 5)] == [1, 1, 1, 1, 0]
    assert "<th>notes</th>" in html
    assert "<th>blast_off_target_hits</th>" in html
    assert "blast_off_target_hits" in html
    assert "boom timeout" in html
    assert 'id="neighbor-panel"' in html or "id='neighbor-panel'" in html
    assert "Neighbor genomes tested" in html
    assert "panel.tsv" in html
    panel = (tmp_path / "panel.tsv").read_text(encoding="utf-8").splitlines()
    assert panel[0].startswith("role\tfile\taccession\t")
    assert any(line.startswith("target\ttarget.fasta\t") for line in panel)
    assert any(line.startswith("neighbor\tneighbor_a.fasta\t") for line in panel)
    assert "neighbor_a.fasta" in html
    assert "Clavibacter nebraskensis strain DEMO" in html
    assert "Test panels:" in html
    assert "1 neighbor" in html
    assert 'id="how-it-works"' in html or "id='how-it-works'" in html
    assert "How this report was produced" in html
    assert "is a miss" in html
    assert "is not a miss" not in html
    assert "shaded amber (Error)" in html
    assert "Pass, Exclusive, Error, and Fail" in html
    assert "flow-step" in html
    assert "M.U.P." in html
    assert "Marker Uniquity Probability" in html
    assert "SeqKit" in html
    assert "how it works" in html
    tsv = (tmp_path / "results.tsv").read_text(encoding="utf-8")
    header = tsv.splitlines()[0]
    assert "blast_off_target_hits" in header
    assert "guppy_score" not in header.split("\t")
    assert "mup_conservation_pct" not in header.split("\t")
    assert "mup_region_conservation_pct" not in header.split("\t")
    assert "Cache-Control" in html
    assert "no-cache" in html
    assert "pageshow" in html
    annotated = (tmp_path / "annotated_demo_target.txt").read_text(encoding="utf-8")
    assert ">>> START P1[PASS]@1-10" in annotated
    assert "<<< END P1[PASS]@1-10" in annotated
    assert ">>> START P2[ERROR]@21-30" in annotated
    assert ">>> START P3[FAIL]@41-50" in annotated
    assert ">>> START P4[EXCLUSIVE]@51-60" in annotated
    assert "|" in annotated
    # Marker bases lowercase on covered lines.
    assert "aaaaaaaaaa" in annotated
    assert not (tmp_path / "annotated_demo_target.fasta").exists()
    assert "annotated_&lt;target&gt;.txt" in html
    payload = (tmp_path / "results.json").read_text(encoding="utf-8")
    assert "neighbor_panel" in payload
    assert "neighbor_a.fasta" in payload
    assert "target_panel" in payload




def test_write_reports_multi_target_lists_all_uses_one_map_reference(tmp_path):
    from genomic_uniquity_pipeline.legacy_pipeline import pick_annotation_reference

    short = tmp_path / "short_target.fasta"
    short.write_text(">other_ctg\n" + ("G" * 40) + "\n", encoding="utf-8")
    long = tmp_path / "long_target.fasta"
    long.write_text(">ctg1 desc long\n" + ("A" * 80) + "\n", encoding="utf-8")
    assert pick_annotation_reference([short, long]).name == "long_target.fasta"
    assert pick_annotation_reference(
        [short, long], preferred_contigs={"ctg1"},
    ).name == "long_target.fasta"

    rows = [{
        "candidate_id": "P1", "template_id": "t1", "left": "A", "right": "T",
        "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
        "penalty": 1.0, "strict_sensitivity": 1.0, "tolerant_sensitivity": 1.0,
        "off_target_count": 0, "blast_off_target_hits": 0, "max_blast_hits": 0,
        "specificity": 1.0, "test_errors": 0, "pass": True,
        "contig": "ctg1", "start_pos": 1, "end_pos": 10, "sequence": "AAAAAAAAAA",
    }]
    write_reports(
        rows, [], tmp_path,
        target_paths=[short, long],
        target_label="multi_demo",
    )
    html = (tmp_path / "results.html").read_text(encoding="utf-8")
    assert "Target genomes tested" in html
    assert "short_target.fasta" in html
    assert "long_target.fasta" in html
    assert "2 targets" in html
    assert "annotated-map reference" in html
    assert "Annotation reference" in html
    assert "1</b> of <b>2</b> target" in html or "1 of 2 targets" in html
    annotated = (tmp_path / "annotated_multi_demo.txt").read_text(encoding="utf-8")
    assert "Annotation reference assembly: long_target.fasta" in annotated
    assert "1 of 2 target" in annotated
    assert "## Contig ctg1" in annotated
    assert "## Contig other_ctg" not in annotated
    payload = (tmp_path / "results.json").read_text(encoding="utf-8")
    assert '"annotation_reference": "long_target.fasta"' in payload
    assert "short_target.fasta" in payload


def test_write_reports_neighbor_panel_optional(tmp_path):
    rows = [{
        "candidate_id": "P1", "template_id": "t1", "left": "A", "right": "T",
        "internal": None, "left_tm": 60, "right_tm": 60, "product_size": 100,
        "penalty": 1.0, "strict_sensitivity": 1.0, "tolerant_sensitivity": 1.0,
        "off_target_count": 0, "blast_off_target_hits": 0, "max_blast_hits": 0,
        "specificity": 1.0, "test_errors": 0, "pass": True,
    }]
    write_reports(rows, [], tmp_path)
    html = (tmp_path / "results.html").read_text(encoding="utf-8")
    assert "neighbor-panel" not in html
    assert "Neighbor genomes tested" not in html


def test_mup_length_column_sits_left_of_amplicon_length(tmp_path):
    base = {
        "template_id": "t1", "left": "A", "right": "T", "internal": None,
        "left_tm": 60, "right_tm": 60, "penalty": 1.0,
        "strict_sensitivity": 1.0, "tolerant_sensitivity": 1.0,
        "off_target_count": 0, "blast_off_target_hits": 0, "specificity": 1.0,
        "test_errors": 0, "pass": True,
    }
    rows = [
        {**base, "candidate_id": "P1", "amplicon_length": 180, "mup_length": 117},
        {**base, "candidate_id": "P2", "amplicon_length": 180, "start_pos": 21, "end_pos": 130},
        {**base, "candidate_id": "P3", "product_size": 150, "marker_length": 140},
    ]
    write_reports(rows, [], tmp_path)
    lines = (tmp_path / "results.tsv").read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    assert "product_size" not in header and "marker_length" not in header
    assert header.index("mup_length") < header.index("region_missing_targets") < header.index("amplicon_length")
    by_id = {line.split("\t")[0]: line.split("\t") for line in lines[1:]}
    assert by_id["P1"][header.index("mup_length")] == "117"
    assert by_id["P2"][header.index("mup_length")] == "110"
    assert by_id["P3"][header.index("mup_length")] == "140"
    assert by_id["P3"][header.index("amplicon_length")] == "150"
    html = (tmp_path / "results.html").read_text(encoding="utf-8")
    assert html.index("<th>mup_length") < html.index("<th>amplicon_length")


def test_output_keeps_a_panel_tsv_from_beside_the_genome_folders(tmp_path):
    from genomic_uniquity_pipeline.legacy_pipeline import write_panel_tsv

    source_root = tmp_path / "wsmv"
    target_dir = source_root / "targets"
    target_dir.mkdir(parents=True)
    genome = target_dir / "NC_001886.1.fna"
    genome.write_text(">NC_001886.1 Wheat streak mosaic virus isolate Sidney 81\nACGT\n", encoding="utf-8")
    inventory = source_root / "panel.tsv"
    inventory.write_text(
        "role\tfile\taccession\torganism\tisolate\thost\tlocation\tcontigs\tlength_bp\tgc_percent\n"
        "target\tNC_001886.1.fna\tNC_001886.1\tWheat streak mosaic virus\tSidney 81\t\t\t1\t9384\t44.63\n",
        encoding="utf-8",
    )
    written = write_panel_tsv([genome], [], tmp_path / "output")
    assert written is not None
    assert written.read_text(encoding="utf-8") == inventory.read_text(encoding="utf-8")
    assert "Sidney 81" in written.read_text(encoding="utf-8")
