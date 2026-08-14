"""Auto-generated unit tests for sapphyre/hmmsearch/windows.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.hmmsearch.windows import nodes_within_range


def test_nodes_within_range():
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 's1', 20, 90)) == ([2, 3])
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 's1', 0, 5)) == ([])
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 'sX', 0, 100)) == ([])
