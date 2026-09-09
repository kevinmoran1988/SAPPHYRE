"""Auto-generated unit tests for sapphyre/tools/crosscontam.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.tools.crosscontam import _extract_taxa


def test__extract_taxa():
    assert (_extract_taxa('g|t|TAX99|node')) == ('TAX99')
    assert (_extract_taxa('short')) == ('')
