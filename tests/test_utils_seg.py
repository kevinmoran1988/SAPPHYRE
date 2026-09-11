"""Unit tests for sapphyre/utils/seg.py.

Expected intervals were cross-checked against BLAST+ segmasker (default
window 12, locut 2.2, hicut 2.5), which reports the same intervals for
every sequence here.
"""
import numpy as np

from sapphyre.utils.seg import seg_intervals, seg_mask

UBIQUITIN = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'


def test_complex_protein_has_no_segments():
    assert seg_intervals(UBIQUITIN) == []


def test_poly_q_run_is_masked():
    seq = UBIQUITIN[:30] + 'Q' * 20 + UBIQUITIN[30:60]
    assert seg_intervals(seq) == [(30, 50)]


def test_dipeptide_repeat_is_masked():
    seq = UBIQUITIN[:25] + 'PA' * 10 + UBIQUITIN[25:50]
    assert seg_intervals(seq) == [(25, 44)]


def test_non_standard_residues_are_not_segments():
    assert seg_intervals('X' * 30) == []


def test_shorter_than_window_has_no_segments():
    assert seg_intervals('Q' * 10) == []


def test_mask_covers_inclusive_intervals():
    seq = UBIQUITIN[:30] + 'Q' * 20 + UBIQUITIN[30:60]
    mask = seg_mask(seq)
    assert mask.dtype == bool and len(mask) == len(seq)
    assert np.flatnonzero(mask).tolist() == list(range(30, 51))


def test_uint8_input_matches_str_input():
    seq = UBIQUITIN[:25] + 'PA' * 10 + UBIQUITIN[25:50]
    array = np.frombuffer(seq.encode(), dtype=np.uint8)
    assert seg_intervals(array) == seg_intervals(seq)
    np.testing.assert_array_equal(seg_mask(array), seg_mask(seq))
