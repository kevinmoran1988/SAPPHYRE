"""Auto-generated unit tests for sapphyre/outlier/hmmfilter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.hmmfilter import average_match


def test_average_match():
    assert (average_match('ABAB', {0:False,1:False,2:False,3:False}, {0:{'A'},1:{'B'},2:{'C'},3:{'B'}}, 0, 4)) == (0.75)
    assert (average_match('A-AB', {0:False,1:False,2:False,3:False}, {0:{'A'},1:{'B'},2:{'C'},3:{'B'}}, 0, 4)) == (0.25)
    assert (average_match('AA', {0:True,1:False}, {0:{'A'},1:{'A'}}, 0, 2)) == (1.0)
    assert (average_match('AA', {0:True,1:True}, {0:{'A'},1:{'A'}}, 0, 2)) == (0)
