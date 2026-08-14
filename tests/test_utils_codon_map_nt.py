"""Auto-generated unit tests for sapphyre/utils/codon_map_nt.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.codon_map_nt import _reconcile_pair_lengths
from sapphyre.utils.codon_map_nt import _sort_records_by_original_order
from sapphyre.utils.codon_map_nt import _parse_aligned_result


def test__reconcile_pair_lengths():
    assert (_reconcile_pair_lengths('G', 'ref.', 'AB-C', 'XXXXXX', 0)) == (('AB-C', 'XXXXXX'))
    assert (_reconcile_pair_lengths('G', 'h', 'A-B', 'XXXYYY', 0)) == (('A-B', 'XXXYYY'))
    assert (_reconcile_pair_lengths('G', 'h', 'A-B', 'XXXYYYZZZ', 0)) == (('A-B', 'XXXYYY'))
    assert (_reconcile_pair_lengths('G', 'h', 'ABC', 'XXXYYY', 0)) == (('AB-', 'XXXYYY'))


def test__sort_records_by_original_order():
    assert (_sort_records_by_original_order(['a', 'b', 'c'], [('c', 'CC'), ('a', 'AA'), ('b', 'BB')])) == ([('a', 'AA'), ('b', 'BB'), ('c', 'CC')])
    assert (_sort_records_by_original_order(['a', 'b', 'c'], [('a', 'AA'), ('z', 'ZZ')])) == ([('a', 'AA')])


def test__parse_aligned_result():
    assert (_parse_aligned_result('h1\nAAA\nh2\nCCC\n')) == ([('h1', 'AAA'), ('h2', 'CCC')])
    assert (_parse_aligned_result('>h1\nAAA\n')) == ([('h1', 'AAA')])
    assert (_parse_aligned_result('')) == ([])
