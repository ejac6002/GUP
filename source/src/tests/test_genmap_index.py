# test_genmap_index.py - bit-identical GenMap index vs linear reference scans
"""Scientific regression: indexed GenMap lookups must match linear scans exactly.

These tests lock the historical semantics used for marker scoring and k-mer
evidence so Phase-1 speedups cannot silently change study results.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from genomic_uniquity_pipeline.adapters import (
    GenMapInterval,
    aggregate_genmap_scores,
    aggregate_genmap_scores_linear,
    build_genmap_interval_index,
    mappability_at_linear,
    parse_genmap_bedgraph,
)
from genomic_uniquity_pipeline.models import Marker
from genomic_uniquity_pipeline.pipeline import kmer_evidence


def _kmer_evidence_linear(markers, intervals, k, error_allowance, threshold):
    """Historical nested-loop implementation (copied for regression only)."""
    evidence = []
    for marker in markers:
        if len(marker.sequence) < k:
            continue
        for offset in range(len(marker.sequence) - k + 1):
            zero_based_position = (marker.start_pos or 1) - 1 + offset
            score = None
            for interval in intervals:
                if (
                    interval.contig == marker.contig
                    and interval.start <= zero_based_position < interval.end
                ):
                    score = interval.mappability
                    break
            sequence = marker.sequence[offset:offset + k]
            evidence.append({
                "marker_id": marker.marker_id,
                "contig": marker.contig,
                "start_pos": marker.start_pos,
                "kmer_start": offset + 1,
                "kmer_sequence": sequence,
                "k": k,
                "e": error_allowance,
                "mappability": score,
                "below_threshold": score is not None and score < threshold,
                "ambiguous_base": any(base not in "ACGT" for base in sequence.upper()),
            })
    return evidence


def test_aggregate_matches_linear_on_fixture_from_existing_parser_test():
    intervals = [
        GenMapInterval("contigA", 0, 4, 1.0),
        GenMapInterval("contigA", 4, 8, 0.5),
    ]
    indexed = aggregate_genmap_scores(intervals, "contigA", 3, 6, threshold=0.75)
    linear = aggregate_genmap_scores_linear(intervals, "contigA", 3, 6, threshold=0.75)
    assert indexed == linear == {
        "mean": 0.75,
        "minimum": 0.5,
        "pass_fraction": 0.5,
    }


def test_point_lookup_first_match_order_with_overlaps():
    # Overlapping tiles: linear scan takes the first in input order.
    intervals = [
        GenMapInterval("c", 0, 10, 0.1),   # first match for pos 5
        GenMapInterval("c", 5, 15, 0.9),   # would win if sorted-only were wrong
    ]
    index = build_genmap_interval_index(intervals)
    assert index.is_nonoverlapping("c") is False
    for position in range(0, 20):
        assert index.mappability_at("c", position) == mappability_at_linear(
            intervals, "c", position
        )


def test_aggregate_overlapping_intervals_preserves_double_counting():
    # Historical behavior double-counts bases covered by two intervals.
    intervals = [
        GenMapInterval("c", 0, 10, 1.0),
        GenMapInterval("c", 5, 15, 0.0),
    ]
    indexed = aggregate_genmap_scores(intervals, "c", 1, 15, threshold=0.5)
    linear = aggregate_genmap_scores_linear(intervals, "c", 1, 15, threshold=0.5)
    assert indexed == linear
    # 10 bases @1.0 + 10 bases @0.0 (positions 0-14 with double-count 5-9)
    assert indexed["mean"] == pytest.approx(0.5)
    assert indexed["minimum"] == 0.0


def test_gaps_and_uncovered_positions():
    intervals = [
        GenMapInterval("c", 0, 5, 1.0),
        GenMapInterval("c", 10, 15, 0.25),
    ]
    index = build_genmap_interval_index(intervals)
    assert index.is_nonoverlapping("c") is True
    assert index.mappability_at("c", 7) is None  # gap
    assert index.mappability_at("c", 4) == 1.0
    assert index.mappability_at("c", 10) == 0.25
    assert index.mappability_at("c", 15) is None  # half-open end

    indexed = aggregate_genmap_scores(index, "c", 1, 15, threshold=0.5)
    linear = aggregate_genmap_scores_linear(intervals, "c", 1, 15, threshold=0.5)
    assert indexed == linear


def test_multi_contig_isolation():
    intervals = [
        GenMapInterval("chr1", 0, 100, 1.0),
        GenMapInterval("chr2", 0, 100, 0.0),
    ]
    index = build_genmap_interval_index(intervals)
    assert index.mappability_at("chr1", 50) == 1.0
    assert index.mappability_at("chr2", 50) == 0.0
    assert index.mappability_at("chr3", 50) is None


def test_kmer_evidence_bit_identical_to_linear():
    intervals = [
        GenMapInterval("ctg", 0, 20, 1.0),
        GenMapInterval("ctg", 20, 40, 0.4),
        GenMapInterval("other", 0, 100, 0.0),
    ]
    markers = [
        Marker(
            marker_id="m1",
            genome_name="g",
            contig="ctg",
            start_pos=5,
            end_pos=34,
            length_bp=30,
            sequence="ACGT" * 7 + "NNNN",  # 32 bases
            gc_content=0.5,
        ),
        Marker(
            marker_id="m2",
            genome_name="g",
            contig="ctg",
            start_pos=18,
            end_pos=42,
            length_bp=25,
            sequence="T" * 25,
            gc_content=0.0,
        ),
    ]
    k, e, threshold = 5, 2, 0.5
    indexed_rows = kmer_evidence(markers, intervals, k, e, threshold)
    linear_rows = _kmer_evidence_linear(markers, intervals, k, e, threshold)
    assert indexed_rows == linear_rows
    assert any(row["mappability"] == 0.4 for row in indexed_rows)
    assert any(row["below_threshold"] for row in indexed_rows)
    assert any(row["ambiguous_base"] for row in indexed_rows)


def test_index_matches_linear_on_real_clavibacter_bedgraph_sample():
    candidates = sorted((Path(__file__).resolve().parents[3] / "output" / "clavibacter" / "mappability").glob("*.genmap.bedgraph"))
    path = candidates[0] if candidates else None
    if path is None:
        pytest.skip("No Clavibacter GenMap bedGraph available in output/")

    intervals = parse_genmap_bedgraph(path)
    index = build_genmap_interval_index(intervals)
    contig = intervals[0].contig
    assert index.is_nonoverlapping(contig)

    # Dense sample across the contig span (scientific spot-check, not every base).
    span_end = max(interval.end for interval in intervals if interval.contig == contig)
    sample_positions = list(range(0, span_end, max(1, span_end // 5000)))
    sample_positions.extend([0, 1, span_end - 1, span_end])
    for position in sample_positions:
        assert index.mappability_at(contig, position) == mappability_at_linear(
            intervals, contig, position
        )

    # Marker-sized windows across the genome.
    window = 250
    for start_pos in range(1, span_end, max(window, span_end // 200)):
        end_pos = min(span_end, start_pos + window - 1)
        if end_pos <= start_pos:
            continue
        try:
            indexed = aggregate_genmap_scores(index, contig, start_pos, end_pos)
            linear = aggregate_genmap_scores_linear(intervals, contig, start_pos, end_pos)
        except ValueError:
            # Both must agree that coverage is missing (e.g. entirely in a gap).
            with pytest.raises(ValueError):
                aggregate_genmap_scores_linear(intervals, contig, start_pos, end_pos)
            with pytest.raises(ValueError):
                aggregate_genmap_scores(index, contig, start_pos, end_pos)
            continue
        assert indexed == linear
