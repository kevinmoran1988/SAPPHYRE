"""Auto-generated unit tests for sapphyre/outlier/internal.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.internal import bundle_seqs_and_dupes, Record


def test_bundle_seqs_and_dupes():
    assert (bundle_seqs_and_dupes([Record('gene|a|b|NODE_1|d|5','ABCD'), Record('gene|a|b|NODE_2|d|12','WXYZ')])) == ([('ABCD', 5), ('WXYZ', 12)])
