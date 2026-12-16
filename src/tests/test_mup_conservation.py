# test_mup_conservation.py - per-base target conservation from M.U.P. k-mer counts
from types import SimpleNamespace

import numpy as np

from genomic_uniquity_pipeline.kmer_uniqueness import (
    ConservationTrack,
    _collect_path_kmers,
    _iter_canonical_kmers,
    _neighbor_covered_bases,
    count_targets_for_candidates,
    write_conservation_track,
)
from genomic_uniquity_pipeline.legacy_pipeline import PrimerSet, primer3_input
from genomic_uniquity_pipeline.models import Marker
from genomic_uniquity_pipeline.pipeline import (
    annotate_marker_conservation,
    low_conservation_spans,
    pair_conservation_pct,
    primer3_templates,
)

REFERENCE = "ACGTTGCAAGGCTTACCGATGCATCGGATACGTTAGC"


def _track(hits, k=5, n_targets=4):
    return ConservationTrack({"c": np.array(hits, dtype=np.uint16)}, n_targets, k)


def test_track_counts_targets_and_drops_kmers_over_a_snp(tmp_path):
    reference = tmp_path / "ref.fasta"
    snp = tmp_path / "snp.fasta"
    reference.write_text(f">c desc\n{REFERENCE}\n")
    # One target differs at base 20 (0-based): k-mers covering it are only in the reference.
    snp.write_text(f">s\n{REFERENCE[:20]}{'A' if REFERENCE[20] != 'A' else 'C'}{REFERENCE[21:]}\n")
    counts = count_targets_for_candidates([reference, snp], _collect_path_kmers(reference, 9), 9)
    path = write_conservation_track(reference, counts, tmp_path / "track.npz", k=9, n_targets=2)

    track = ConservationTrack.load(path)
    hits = track.kmer_hits["c"]
    assert track.n_targets == 2 and track.k == 9 and len(hits) == len(REFERENCE)
    assert hits[0] == 2 and hits[11] == 2 and hits[21] == 2
    assert all(hits[start] == 1 for start in range(12, 21))
    assert hits[len(REFERENCE) - 8:].tolist() == [0] * 8


def test_base_oligo_and_region_fractions():
    #           0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
    track = _track([4, 4, 4, 1, 1, 1, 4, 4, 4, 4, 4, 2, 0, 0, 0, 0])

    # Base 3 is covered by the k-mers starting at 0..3, the best of which is in all 4 targets.
    assert track.base_fractions("c", 3, 4).tolist() == [1.0]
    # Base 5 is only covered by k-mers starting at 1..5; start 1 still has 4 hits.
    assert track.base_fractions("c", 5, 6).tolist() == [1.0]
    # Bases 15 and 16 are covered only by k-mers starting at 11..15 (best 2/4).
    assert track.base_fractions("c", 15, 16).tolist() == [0.5]

    # An oligo at 3..7 lies only inside the k-mer starting at 3.
    assert track.oligo_fraction("c", 3, 8) == 0.25
    assert track.oligo_fraction("c", 6, 9) == 1.0
    assert track.oligo_fraction("c", 0, 7) is None  # longer than k

    # 1-based 1..14 holds k-mer starts 0..9; the best 3 in a row are all in 4 targets.
    assert track.region_fraction("c", 1, 14, window=3) == 1.0
    assert track.region_fraction("c", 3, 10, window=3) == 0.25
    assert track.region_fraction("missing", 1, 10) is None


def test_annotate_marker_conservation_fills_presence_fields():
    track = _track([4, 4, 4, 1, 1, 1, 4, 4, 4, 4, 4, 2, 0, 0, 0, 0])
    marker = Marker("M1", "g", "c", 1, 14, "N" * 14, 14, 0.5)
    unmapped = Marker("M2", "g", "other", 1, 14, "N" * 14, 14, 0.5)

    annotate_marker_conservation([marker, unmapped], track)

    # Ten k-mer starts fit in 1..14, fewer than the 20-k-mer window, so their weakest counts.
    assert marker.presence_fraction_targets == 0.25
    assert marker.presence_in_all_targets is False
    assert marker.presence_in_neighbors is False and marker.presence_neighbor_count == 0
    assert unmapped.presence_fraction_targets is None
    assert unmapped.presence_in_all_targets is None


def test_low_conservation_bases_are_kept_free_of_every_oligo(tmp_path):
    sequence = "ACGTACGTAC" * 3
    reference = tmp_path / "ref.fasta"
    reference.write_text(f">c\n{sequence}\n")
    hits = [4] * 30
    hits[10:20] = [1] * 10  # bases 14..19 are covered only by these weak k-mers
    track = _track(hits)
    assert low_conservation_spans(track, "c", 0, 30, 0.9) == [(14, 6)]

    marker = Marker("M1", "g", "c", 6, 25, sequence[5:25], 20, 0.5)
    templates = primer3_templates([marker], reference, 5, conservation=track, min_conservation=0.9)
    assert templates[0].description == "M1 core=5,20 lowcons=14:6"

    unique = tmp_path / "templates.fasta"
    unique.write_text(f">{templates[0].description}\n{templates[0].sequence}\n")
    args = SimpleNamespace(
        assay="qpcr", product_min=10, product_max=30, primers_per_region=2,
        primer_min_tm=58, primer_opt_tm=60, primer_max_tm=62, primer_min_gc=20, primer_max_gc=80,
        primer_min_size=18, primer_opt_size=20, primer_max_size=25,
        probe_min_tm=63, probe_opt_tm=65, probe_max_tm=67,
    )
    out = tmp_path / "primer3.input"
    primer3_input(unique, out, args)
    text = out.read_text()
    assert "SEQUENCE_EXCLUDED_REGION=14,6\n" in text
    assert "SEQUENCE_INTERNAL_EXCLUDED_REGION=0,5 25,5 14,6\n" in text


def test_shared_runs_keep_a_word_in_every_target_and_drop_a_neighbor_word():
    hits = np.zeros(40, dtype=np.uint16)
    blocked = np.zeros(40, dtype=np.uint8)
    hits[0:4] = 4
    hits[20:24] = 4
    blocked[20:35] = 1
    track = ConservationTrack({"c": hits}, 4, 15, {"c": blocked})
    assert track.shared_runs("c", 18) == [(0, 18)]
    assert ConservationTrack({"c": hits}, 4, 15).shared_runs("c", 18) == []


def test_shared_runs_keep_a_word_present_in_part_of_the_panel():
    hits = np.zeros(40, dtype=np.uint16)
    blocked = np.zeros(40, dtype=np.uint8)
    hits[0:4] = 3
    track = ConservationTrack({"c": hits}, 4, 15, {"c": blocked})
    assert track.shared_runs("c", 18) == []
    assert track.shared_runs("c", 18, min_count=3) == [(0, 18)]
    assert track.scored_runs("c", 18, min_count=3) == [(0, 18, 3)]


def test_a_word_in_every_target_is_not_erased_by_an_overlapping_neighbor_word():
    sequence = ("G" * 10) + "ACGTACGTACGTACG"
    k = 15
    packed = {start: kmer for start, kmer in _iter_canonical_kmers(sequence, k)}
    covered = _neighbor_covered_bases(
        sequence, {packed[0]}, k, target_counts={packed[10]: 4}, n_targets=4,
    )
    assert covered[0] == 1
    assert int(covered[10:].sum()) == 0


def test_neighbor_sequence_is_kept_free_of_every_oligo(tmp_path):
    sequence = "ACGTACGTAC" * 3
    reference = tmp_path / "ref.fasta"
    reference.write_text(f">c\n{sequence}\n")
    covered = np.zeros(len(sequence), dtype=np.uint8)
    covered[0:5] = 1
    track = ConservationTrack(
        {"c": np.array([4] * len(sequence), dtype=np.uint16)},
        4,
        5,
        {"c": covered},
    )
    marker = Marker("M1", "g", "c", 6, 25, sequence[5:25], 20, 0.5)
    templates = primer3_templates([marker], reference, 5, conservation=track, min_conservation=0.0)
    assert templates[0].description == "M1 core=5,20 lowcons=0:5"

    unique = tmp_path / "templates.fasta"
    unique.write_text(f">{templates[0].description}\n{templates[0].sequence}\n")
    args = SimpleNamespace(
        assay="qpcr", product_min=10, product_max=30, primers_per_region=2,
        primer_min_tm=58, primer_opt_tm=60, primer_max_tm=62, primer_min_gc=20, primer_max_gc=80,
        primer_min_size=18, primer_opt_size=20, primer_max_size=25,
        probe_min_tm=63, probe_opt_tm=65, probe_max_tm=67,
    )
    out = tmp_path / "primer3.input"
    primer3_input(unique, out, args)
    text = out.read_text()
    assert "SEQUENCE_EXCLUDED_REGION=0,5\n" in text
    assert "SEQUENCE_INTERNAL_EXCLUDED_REGION=0,5 25,5 0,5\n" in text


def test_pair_conservation_sums_each_oligos_shortfall():
    contig = "GGGGG" + "ACGTTGCAAGGCTTACCGAT" + "CCCCC"
    hits = [4] * len(contig)
    hits[0] = 3  # the left primer (bases 0..4) fits only in the k-mer starting at 0
    track = _track(hits, k=5)
    marker = Marker("M1", "g", "c", 6, 25, contig[5:25], 20, 0.5)
    primer = PrimerSet(
        "P1", "region_1|M1", left=contig[0:5], right="CTTGC",
        internal=None, left_tm=60, right_tm=60, internal_tm=None, left_gc=50, right_gc=50,
        product_size=20, penalty=1.0, template_sequence=contig,
    )
    assert pair_conservation_pct(primer, marker, track) == 100.0 * (1 - 0.25)
    assert pair_conservation_pct(primer, marker, None) is None
