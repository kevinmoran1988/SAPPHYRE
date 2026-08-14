"""Auto-generated unit tests for sapphyre/utils/prepare.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.prepare import truncate_taxa
from sapphyre.utils.prepare import chunk_iterator
from sapphyre.utils.prepare import check_nt_residues


def test_truncate_taxa():
    assert (truncate_taxa('sample_R1', '.fa')) == ('sample.fa')
    assert (truncate_taxa('sample', '.fa')) == ('sample.fa')


def test_chunk_iterator():
    assert (list(chunk_iterator([1,2,3,4,5], 2))) == ([[1, 2], [3, 4], [5]])


def test_check_nt_residues():
    assert (check_nt_residues('rec1', 'ACGTN')) == (None)
