"""Auto-generated unit tests for sapphyre/utils/directional_cluster/emit.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.directional_cluster.emit import _compute_ambiguity


def test__compute_ambiguity():
    assert (_compute_ambiguity([type('M',(),{'rec':type('R',(),{'seq':'AAA'})()})(), type('M',(),{'rec':type('R',(),{'seq':'AAB'})()})()], {0,1,2})) == ((1, 0.3333333333333333))
    assert (_compute_ambiguity([], set())) == ((0, 0.0))
