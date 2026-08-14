"""Auto-generated unit tests for sapphyre/iterate.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.iterate import clean
from sapphyre.iterate import group_balanced_mix


def test_clean():
    assert (clean('AB_CD')) == ('AB')
    assert (clean('HEX.aa')) == ('HEX.aa')
    assert (clean('nounderscore')) == ('nounderscore')
    assert (clean('a_b_c')) == ('a')


def test_group_balanced_mix():
    assert (group_balanced_mix([], 5)) == ([])
    assert (group_balanced_mix([['a','b','c'],['d'],['e','f']], 3)) == ([['a', 'b', 'c'], ['e', 'f', 'd']])
    assert (group_balanced_mix([['a','b','c','d','e','f']], 2)) == ([['a', 'b', 'c', 'd', 'e', 'f'], [], []])
    assert (group_balanced_mix([['a'],['b'],['c'],['d']], 2)) == ([['a', 'c'], ['b', 'd']])
