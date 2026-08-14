"""Auto-generated unit tests for sapphyre/utils/split_calc.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.split_calc import build_ref_columns
from sapphyre.utils.split_calc import conserved_ref_columns
from sapphyre.utils.split_calc import cluster_row_metrics
from sapphyre.utils.split_calc import _score
from sapphyre.utils.split_calc import calculate_split
from sapphyre.utils.split_calc import is_module_pair
from sapphyre.utils.split_calc import detect_module_slots


def test_build_ref_columns():
    assert (dict(build_ref_columns(['AB-','A-C']))) == ({0: Counter({'A': 2}), 1: Counter({'B': 1, '-': 1}), 2: Counter({'C': 1})})
    assert (dict(build_ref_columns(['ABC','ABC','A-C']))) == ({0: Counter({'A': 3}), 1: Counter({'B': 2, '-': 1}), 2: Counter({'C': 3})})


def test_conserved_ref_columns():
    assert (sorted(conserved_ref_columns({0: __import__('collections').Counter('AAA'), 1: __import__('collections').Counter('A--')}, 0.5))) == ([0])


def test_cluster_row_metrics():
    assert (cluster_row_metrics(['ABC','ABX'], {0,1,2}, 3)) == ((1.0, 1, 0.3333333333333333))
    assert (cluster_row_metrics([], {0}, 3)) == (None)
    assert (cluster_row_metrics(['ABC'], {0,1,2}, 0)) == (None)


def test__score():
    assert (_score('A', __import__('collections').Counter('AAB'))) == (2)
    assert (_score('Z', __import__('collections').Counter('AAB'))) == (-1)
    assert (_score('-', __import__('collections').Counter('AA-'))) == (0)


def test_calculate_split():
    assert (calculate_split('aaXX', 'XXbb', 0, 4, {0: __import__('collections').Counter('aaaa'), 1: __import__('collections').Counter('aaaa'), 2: __import__('collections').Counter('bbbb'), 3: __import__('collections').Counter('bbbb')})) == (2)
    assert (calculate_split('abc', 'abc', 3, 3, {})) == (3)


def test_is_module_pair():
    assert (is_module_pair('AAAA--', 'AAAA--', 'chr1', 100, 'chr1', 200)) == (True)
    assert (is_module_pair('AAA---', '---BBB', 'chr1', 100, 'chr2', 200)) == (False)
    assert (is_module_pair('AAA', 'AAA', 'chr1', 100, 'chr1', 101)) == (False)


def test_detect_module_slots():
    assert (detect_module_slots(['h1','h2','h3'], {'h1':'AAAA--','h2':'AAAA--','h3':'----CC'}, lambda h: {'h1':('chr1',100,'+'),'h2':('chr1',200,'+'),'h3':('chr1',300,'+')}[h])) == ([['h1', 'h2']])
