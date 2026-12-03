"""Auto-generated unit tests for sapphyre/outlier/blosum.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.outlier.blosum import is_same_variant
from sapphyre.outlier.blosum import remove_excluded_sequences
from sapphyre.outlier.blosum import nan_check
from sapphyre.outlier.blosum import find_index_groups, Record
from sapphyre.outlier.blosum import original_order_sort


def test_is_same_variant():
    assert (is_same_variant('geneA:0001abcd','geneA:0002efgh')) == (True)
    assert (is_same_variant('geneA:0001abcd','geneB:0002efgh')) == (False)


def test_remove_excluded_sequences():
    assert (remove_excluded_sequences(['>a','SEQA','>b','SEQB','>c','SEQC'], {'>b'})) == (['>a', 'SEQA', '>c', 'SEQC'])
    assert (remove_excluded_sequences(['>a','SEQA','>b','SEQB','>c','SEQC'], set())) == (['>a', 'SEQA', '>b', 'SEQB', '>c', 'SEQC'])
    assert (remove_excluded_sequences(['>a','SEQA','>b','SEQB','>c','SEQC'], {'>a','>b','>c'})) == ([])


def test_nan_check():
    assert (nan_check([1.0, float('nan'), 2.0])) == (True)
    assert (nan_check([float('nan'), float('nan')])) == (False)
    assert (nan_check([float('nan'), 3.0])) == (True)


def test_find_index_groups():
    assert ({k: [r.id for r in v] for k, v in find_index_groups([Record('>c1','--ABCD--',2,6), Record('>c2','--WXYZ--',2,6), Record('>c3','ABCD----',0,4)]).items()}) == ({(2, 6): ['>c1', '>c2'], (0, 4): ['>c3']})


def test_original_order_sort():
    assert ([r.id for r in original_order_sort(['>a','>b','>c'], [Record('>c','X',0,1), Record('>a','X',0,1)])]) == (['>a', '>c'])
    assert ([r.id for r in original_order_sort(['>c','>a','>b'], [Record('>a','X',0,1), Record('>b','X',0,1), Record('>c','X',0,1)])]) == (['>c', '>a', '>b'])


def test_genome_runs_skip_the_junk_skew_anchor():
    # Vertebrate ODB12 genome (GCF_002837175.3): fence residuals q05 -0.039, q25 -0.031, median 0.000, q95 0.56. Real genomic
    # candidates pile up against the low floor, which reads as junk skew; the lower-quartile anchor then sets the slack to
    # about zero and blosum discards ~440 real genes. Genome runs (skew_anchor=False) keep median + k sigma.
    from random import Random
    from sapphyre.outlier.blosum import calibrate_fence
    n = 2000
    res = [(-0.040 + 0.009 * i / (n // 4)) if i < n // 4 else (-0.031 + 0.031 * (i - n // 4) / (n // 4)) if i < n // 2
           else 0.6 * (i - n // 2) / (n // 2) for i in range(n)]
    rng = Random(1)
    rng.shuffle(res)
    xs = [rng.uniform(0.05, 0.5) for _ in range(n)]
    samples = [(x, 0.03 + 0.74 * x + r) for x, r in zip(xs, res)]
    _, _, anchored = calibrate_fence(samples, 3)
    _, _, genome = calibrate_fence(samples, 3, skew_anchor=False)
    assert anchored < 0.02
    assert genome > 0.1
