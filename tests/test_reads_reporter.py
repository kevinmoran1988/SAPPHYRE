"""Auto-generated unit tests for sapphyre/reads/reporter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.reads.reporter import tag


def test_tag():
    assert (tag([('g|q|t|5|1','AAA')], {}, {})) == ([('g|q|t|5|1|1', 'AAA')])
    assert (tag([('g|q|t|5|1','AAA')], {5:2}, {})) == ([('g|q|t|5|1|3', 'AAA')])
