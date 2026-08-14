"""Auto-generated unit tests for sapphyre/outlier/blosum.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.blosum import is_same_variant
from sapphyre.outlier.blosum import remove_excluded_sequences
from sapphyre.outlier.blosum import nan_check
from sapphyre.outlier.blosum import find_index_groups, Record
from sapphyre.outlier.blosum import original_order_sort, Record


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
