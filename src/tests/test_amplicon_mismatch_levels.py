# test_amplicon_mismatch_levels.py - sparse SeqKit mismatch ladder
from genomic_uniquity_pipeline.legacy_pipeline import amplicon_mismatch_levels


def test_amplicon_mismatch_levels_middle_ground():
    assert amplicon_mismatch_levels(0) == [0]
    assert amplicon_mismatch_levels(1) == [0, 1]
    assert amplicon_mismatch_levels(2) == [0, 1, 2]
    assert amplicon_mismatch_levels(3) == [0, 1, 3]
    assert amplicon_mismatch_levels(4) == [0, 2, 4]
    assert amplicon_mismatch_levels(5) == [0, 2, 5]


def test_gate_levels_always_included():
    for max_mm in range(0, 8):
        levels = amplicon_mismatch_levels(max_mm)
        assert levels[0] == 0
        assert levels[-1] == max_mm
        assert levels == sorted(set(levels))
