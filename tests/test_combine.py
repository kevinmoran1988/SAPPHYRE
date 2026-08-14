"""Auto-generated unit tests for sapphyre/combine.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.combine import _rewrite_candidate_header


def test__rewrite_candidate_header():
    assert (_rewrite_candidate_header('gene|ref|taxa|node|10-20|+|clus_5')) == ('gene|ref|taxa|clus_5')
    assert (_rewrite_candidate_header('gene|ref|taxa|node|10-20|+|clus_5_2')) == ('gene|ref|taxa|clus_5_2')
    assert (_rewrite_candidate_header('a|b|c|d|e|f|g')) == ('a|b|c|d|e|f|g')
