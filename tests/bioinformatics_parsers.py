#bioinformatics_parsers.py - tests GenMap bedGraph and BLAST tabular parsers
from genomic_uniquity_pipeline.adapters import (
    aggregate_genmap_scores,
    count_blast_off_targets,
    parse_blast_tabular,
    parse_genmap_bedgraph
)
import genomic_uniquity_pipeline.adapters as adapters

def test_genmap_bedgraph_is_aggregated_over_marker_coordinates(tmp_path):
    path = tmp_path / "marker.bedgraph"
    path.write_text("track type=bedGraph\ncontigA 0 4 1.0\ncontigA 4 8 0.5\n", encoding = "utf-8")
    intervals = parse_genmap_bedgraph(path)
    scores = aggregate_genmap_scores(intervals, "contigA", 3, 6, threshold = 0.75)
    assert scores == {"mean": 0.75, 
                      "minimum": 0.5, 
                      "pass_fraction": 0.5
                      }


def test_load_genmap_bedgraphs_preserves_file_order(tmp_path):
    from genomic_uniquity_pipeline.adapters import load_genmap_bedgraphs

    first = tmp_path / "a.bedgraph"
    second = tmp_path / "b.bedgraph"
    first.write_text("contigA 0 4 1.0\n", encoding="utf-8")
    second.write_text("contigB 0 4 0.5\n", encoding="utf-8")

    progress: list[tuple[int, int, str]] = []
    intervals = load_genmap_bedgraphs(
        [first, second],
        workers=2,
        on_progress=lambda done, total, path: progress.append(
            (done, total, path.name)
        ),
    )
    assert [interval.contig for interval in intervals] == ["contigA", "contigB"]
    assert [interval.mappability for interval in intervals] == [1.0, 0.5]
    assert len(progress) == 2
    assert {name for _d, _t, name in progress} == {"a.bedgraph", "b.bedgraph"}


def test_select_genmap_bedgraphs_prefers_reference_stem(tmp_path):
    from genomic_uniquity_pipeline.adapters import select_genmap_bedgraphs_for_scoring

    reference = tmp_path / "ASM5972532v1_genomic.fna"
    ref_bg = tmp_path / "ASM5972532v1_genomic.genmap.bedgraph"
    neighbor_bg = tmp_path / "ASM6922v1_genomic.genmap.bedgraph"
    ref_bg.write_text("NZ_AP043668.1 0 4 1.0\n", encoding="utf-8")
    neighbor_bg.write_text("NZ_OTHER 0 4 0.5\n", encoding="utf-8")

    selected = select_genmap_bedgraphs_for_scoring(
        [neighbor_bg, ref_bg],
        reference=reference,
        marker_contigs=["NZ_AP043668.1"],
    )
    assert selected == [ref_bg]


def test_select_genmap_bedgraphs_falls_back_to_marker_contigs(tmp_path):
    from genomic_uniquity_pipeline.adapters import select_genmap_bedgraphs_for_scoring

    keep = tmp_path / "odd_name.bedgraph"
    skip = tmp_path / "neighbor.bedgraph"
    keep.write_text("marker_contig 0 10 1.0\n", encoding="utf-8")
    skip.write_text("other_contig 0 10 0.5\n", encoding="utf-8")

    selected = select_genmap_bedgraphs_for_scoring(
        [skip, keep],
        reference=tmp_path / "missing_reference.fna",
        marker_contigs=["marker_contig"],
    )
    assert selected == [keep]

def test_blast_hits_require_identity_and_query_coverage(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text(
        "q1\ts1\t95.0\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\n"
        "q1\ts2\t99.0\t40\t0\t0\t1\t40\t1\t40\t1e-20\t100\n"
        "q1\ts3\t80.0\t100\t0\t0\t1\t100\t1\t100\t1e-20\t100\n",
        encoding="utf-8"
    )
    hits = parse_blast_tabular(path, {"q1": 100})
    counts = count_blast_off_targets(hits, min_identity = 90, min_query_coverage = 0.8, max_evalue=1e-5)

    assert counts == {"q1": 1}

def test_genmap_adapter_requests_bedgraph_and_correct_thread_switch(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(adapters, "execute_streaming", lambda argv, **kwargs: calls.append(argv))
    adapters.genmap_mappability(tmp_path / "index", tmp_path / "out", 25, 2, 4)

    assert calls == [["genmap", "map", "-I", str(tmp_path / "index"),
                      "-O", str(tmp_path / "out"), "-K", "25", "-E", 
                      "2", "-T", "4", "-bg", "-v"]]