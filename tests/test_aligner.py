"""Auto-generated unit tests for sapphyre/aligner.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.aligner import _references_are_aligned
from sapphyre.aligner import _is_coord_span
from sapphyre.aligner import _make_exon_header
from sapphyre.aligner import _candidate_header_fields
from sapphyre.aligner import _parse_frame
from sapphyre.aligner import _exon_residue_mapping
from sapphyre.aligner import _sort_records_by_input_order


def test__references_are_aligned():
    assert (_references_are_aligned([('a','AB-'),('b','A-C')])) == (True)
    assert (_references_are_aligned([('a','AB'),('b','A-C')])) == (False)
    assert (_references_are_aligned([('a','AB')])) == (True)


def test__is_coord_span():
    assert (_is_coord_span('100-250')) == (True)
    assert (_is_coord_span('abc-def')) == (False)
    assert (_is_coord_span('100')) == (False)


def test__make_exon_header():
    assert (_make_exon_header('g|t|h|NODE_5|1|x', 2)) == ('g|t|h|NODE_5_E2|1|x')
    assert (_make_exon_header('a|b|c', 3)) == ('a|b|c_E3')


def test__candidate_header_fields():
    assert (_candidate_header_fields('g|t|h|node|1|100-250|+')) == (['g', 't', 'h', 'node', '1'])
    assert (_candidate_header_fields('g|t|h|node')) == (['g', 't', 'h', 'node'])


def test__parse_frame():
    assert (_parse_frame(['g','t','h','n','-2'])) == (-2)
    assert (_parse_frame(['g','t','h','n'])) == (1)


def test__exon_residue_mapping():
    assert (_exon_residue_mapping([(0,3),(5,2)], {1})) == (([0, 2, 5, 6], {0: 0, 2: 0, 5: 1, 6: 1}))


def test__sort_records_by_input_order():
    assert (_sort_records_by_input_order([('b','x'),('a','y')], {'a':0,'b':1})) == ([('a', 'y'), ('b', 'x')])
