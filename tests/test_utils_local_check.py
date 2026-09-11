"""Unit tests for sapphyre/utils/local_check.py.

The synthetic genes are ubiquitin variants: two substitutions each, one per
species. A "wrong model" swaps in unrelated GFP residues, the way a mispredicted
exon would.
"""
import math

import numpy as np

from sapphyre.utils.local_check import MIN_ALIGNED, MIN_VOTES, WINDOW, Failure
from sapphyre.utils.local_check import _window_similarity, _window_sums, local_check

UBIQUITIN = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
GFP = 'MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHD'
AA = 'ARNDCQEGHILKMFPSTWYV'
TAXA = [f'{1001 + k}_0' for k in range(8)]


def variant(k):
    seq = list(UBIQUITIN)
    for pos in (5 + 9 * k, 40 + 7 * k):
        pos %= len(seq)
        seq[pos] = AA[(AA.index(seq[pos]) + 7) % 20]
    return ''.join(seq)


def run(taxa, seqs):
    headers = [f'{taxon}:{k:06d}' for k, taxon in enumerate(taxa)]
    return local_check(headers, seqs, [h.split('_')[0] for h in headers])


def assert_failure(failure, kind, value, res_from, res_to):
    assert (failure.kind, failure.res_from, failure.res_to) == (kind, res_from, res_to)
    assert math.isclose(failure.value, value, abs_tol=1e-9)


def test_clean_gene_has_no_failures():
    assert run(TAXA, [variant(k) for k in range(8)]) == {}


def test_wrong_n_terminus_is_a_local_failure():
    seqs = [variant(k) for k in range(7)] + [GFP[:30] + variant(7)[30:]]
    failures = run(TAXA, seqs)
    assert list(failures) == ['1008_0:000007']
    assert_failure(failures['1008_0:000007'], 'local', 0.8461392847333482, 1, 30)


def test_same_species_copies_cannot_vouch_for_each_other():
    # Two assemblies of species 2000 carry the same wrong N-terminus; each is judged
    # only against other species, so both fail.
    taxa = TAXA[:6] + ['2000_0', '2000_1']
    seqs = [variant(k) for k in range(6)] + [GFP[:30] + variant(k)[30:] for k in (6, 7)]
    failures = run(taxa, seqs)
    assert sorted(failures) == ['2000_0:000006', '2000_1:000007']
    for failure in failures.values():
        assert_failure(failure, 'local', 0.8472403742705555, 1, 30)


def test_wholly_unrelated_sequence_is_a_whole_failure():
    failures = run(TAXA, [variant(k) for k in range(7)] + [GFP[:76]])
    assert list(failures) == ['1008_0:000007']
    assert_failure(failures['1008_0:000007'], 'whole', 1.1271228771228772, 46, 75)


def test_no_relatives_from_other_species_means_no_check():
    seqs = [variant(k) for k in range(7)] + [GFP[:30] + variant(7)[30:]]
    assert run([f'3000_{k}' for k in range(8)], seqs) == {}


def test_three_or_fewer_sequences_are_not_checked():
    seqs = [variant(5), variant(6), GFP[:30] + variant(7)[30:]]
    assert run(TAXA[:3], seqs) == {}


def test_short_sequences_are_not_checked():
    seqs = [variant(k) for k in range(7)] + [GFP[:30] + '-' * 46]
    assert run(TAXA, seqs) == {}


def test_failure_fields():
    assert Failure('local', 0.5, 1, 30)._asdict() == {'kind': 'local', 'value': 0.5, 'res_from': 1, 'res_to': 30}


def test_window_sums_match_direct_sums():
    values = (np.arange(3 * 70).reshape(3, 70) * 7) % 23 - 4
    starts = np.array([0, 5, 17, 40])
    expected = np.array([[row[s:s + WINDOW].sum() for s in starts] for row in values])
    np.testing.assert_array_equal(_window_sums(values, starts), expected)


def test_window_similarity_matches_nanmedian():
    rows, length = 5, 60
    cols = np.arange(length)
    scores = (np.arange(rows * length).reshape(rows, length) * 7) % 23 - 4
    self_scores = 4 + (np.arange(rows * length).reshape(rows, length) * 5) % 8
    counted = np.array([
        cols < 30,
        cols < 40,
        cols % 2 == 0,
        np.zeros(length, bool),
        cols >= 20,
    ])
    starts = np.array([0, 5, 10, 20, 30])

    total = _window_sums(scores, starts)
    best = _window_sums(self_scores, starts)
    counts = _window_sums(counted, starts)
    valid = counts >= MIN_ALIGNED
    values = np.where(valid, 2 * total / np.maximum(best, 1), np.nan)
    expected = np.full(len(starts), np.nan)
    enough = valid.sum(0) >= MIN_VOTES
    expected[enough] = np.nanmedian(values[:, enough], 0)

    result = _window_similarity(scores, self_scores, counted, starts)
    # The windows cover both even and odd numbers of valid rows, and too few.
    assert set(valid.sum(0).tolist()) >= {2, 3, 4}
    np.testing.assert_array_equal(result, expected)
