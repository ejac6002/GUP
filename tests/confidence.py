# confidence.py - tests for confidence_rating
from genomic_uniquity_pipeline.legacy_pipeline import confidence_rating


def test_confidence_rating_rewards_complete_clean_results():
    rating = confidence_rating(1.0, 1.0, 1.0, 0, 10, blast_off_target_hits=0, max_blast_hits=0)
    assert rating == 1.0


def test_confidence_rating_penalizes_blast_failures():
    clean = confidence_rating(1.0, 1.0, 1.0, 0, 10, blast_off_target_hits=0, max_blast_hits=0)
    blasted = confidence_rating(1.0, 1.0, 1.0, 0, 10, blast_off_target_hits=5, max_blast_hits=0)
    assert blasted < clean
    assert blasted == 0.8  # blast_ok term zeroed (weight 0.20)


def test_confidence_rating_penalizes_off_targets_and_errors():
    rating = confidence_rating(0.5, 0.75, 0.5, 2, 10)
    assert 0.0 < rating < 0.75
