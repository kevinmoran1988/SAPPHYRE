"""Auto-generated unit tests for sapphyre/utils/diamond_utils.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.diamond_utils import NodeWindow


def test_NodeWindow___contains__():
    assert (103 in NodeWindow([10, 100, 200], 5)) == (True)
    assert (106 in NodeWindow([10, 100, 200], 5)) == (False)
    assert (10 in NodeWindow([10, 100, 200], 5)) == (True)
    assert (10 in NodeWindow([], 5)) == (False)
