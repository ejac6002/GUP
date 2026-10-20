# test_marker_presence.py - exact panel presence annotation for scoring
from genomic_uniquity_pipeline.models import Marker
from genomic_uniquity_pipeline.pipeline import annotate_marker_panel_presence
from genomic_uniquity_pipeline.tool_output import (
    disable_tool_output_log,
    enable_tool_output_log,
)


def test_annotate_marker_panel_presence_counts_exact_matches(tmp_path):
    target_a = tmp_path / "t1.fasta"
    target_b = tmp_path / "t2.fasta"
    neighbor = tmp_path / "n1.fasta"
    target_a.write_text(">c1\nACGTACGTAAAA\n", encoding="utf-8")
    target_b.write_text(">c2\nCCCCACGTACGTCCCC\n", encoding="utf-8")
    neighbor.write_text(">c3\nGGGGACGTACGTGGGG\n", encoding="utf-8")

    shared = Marker(
        "M1", "g", "c1", 1, 8, "ACGTACGT", 8, 0.5,
    )
    unique = Marker(
        "M2", "g", "c1", 1, 4, "AAAA", 4, 0.0,
    )

    log = enable_tool_output_log(tmp_path / "tool_output.log")
    try:
        annotate_marker_panel_presence(
            [shared, unique], [target_a, target_b], [neighbor],
            workers=2,
        )
    finally:
        disable_tool_output_log()

    assert shared.presence_fraction_targets == 1.0
    assert shared.presence_in_all_targets is True
    assert shared.presence_neighbor_count == 1
    assert shared.presence_in_neighbors is True

    assert unique.presence_fraction_targets == 0.5
    assert unique.presence_in_all_targets is False
    assert unique.presence_neighbor_count == 0
    assert unique.presence_in_neighbors is False

    text = log.read_text(encoding="utf-8")
    assert "===== MUP panel presence:" in text
    assert "workers=2" in text
    assert "panel target" in text and "t1.fasta" in text
    assert "panel target" in text and "t2.fasta" in text
    assert "panel neighbor 1/1: n1.fasta" in text
    assert "MUP panel presence summary:" in text


def test_presence_matches_reverse_strand_but_not_across_contigs(tmp_path):
    forward = tmp_path / "fwd.fasta"
    reverse = tmp_path / "rev.fasta"
    split = tmp_path / "split.fasta"
    forward.write_text(">c1\nGGGAACCTTGCAGGG\n", encoding="utf-8")
    reverse.write_text(">c1\nCCCTGCAAGGTTCCC\n", encoding="utf-8")
    split.write_text(">c1\nGGGAACCT\n>c2\nTGCAGGG\n", encoding="utf-8")
    marker = Marker("M1", "g", "c1", 4, 12, "AACCTTGCA", 9, 0.0)

    annotate_marker_panel_presence([marker], [forward, reverse], [split], workers=1)

    assert marker.presence_fraction_targets == 1.0
    assert marker.presence_neighbor_count == 0
