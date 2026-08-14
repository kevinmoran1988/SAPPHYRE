"""Auto-generated unit tests for sapphyre/merge.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.merge import _is_coord_span
from sapphyre.merge import candidate_header_fields
from sapphyre.merge import expand_region
from sapphyre.merge import Sequence
from sapphyre.merge import grab_merge_start_end, Sequence
from sapphyre.merge import make_seq_dict, Sequence
from sapphyre.merge import disperse_into_overlap_groups, Sequence
from sapphyre.merge import non_overlap_chunks, Sequence
from sapphyre.merge import calculate_split


def test__is_coord_span():
    assert (_is_coord_span('10-20')) == (True)
    assert (_is_coord_span('10-')) == (False)
    assert (_is_coord_span('1-2-3')) == (False)


def test_candidate_header_fields():
    assert (candidate_header_fields('gene|ref|taxa|node|10-20|+')) == (['gene', 'ref', 'taxa', 'node'])
    assert (candidate_header_fields('gene|ref|taxa|node|count|extra')) == (['gene', 'ref', 'taxa', 'node', 'count', 'extra'])
    assert (candidate_header_fields('a|b|c')) == (['a', 'b', 'c'])


def test_expand_region():
    assert (expand_region((5,10),(2,8))) == ((2, 10))
    assert (expand_region((0,3),(4,9))) == ((0, 9))


def test_Sequence_get_count():
    assert (Sequence(0,5,'g|ref|taxa|n1|3|2','ABCDE').get_count(second_run=True)) == (3)
    assert (Sequence(0,5,'g|ref|taxa|n1|3|2','ABCDE').get_count(second_run=False)) == (2)
    assert (Sequence(3,8,'g|ref|taxa|n2','XYZ').get_count(second_run=False)) == (1)


def test_grab_merge_start_end():
    assert (grab_merge_start_end([Sequence(0,5,'A','ABCDE'), Sequence(3,8,'B','XYZ')])) == ((0, 8))


def test_make_seq_dict():
    assert (make_seq_dict([Sequence(0,5,'A','ABCDE'), Sequence(3,8,'B','XYZ')])[0]) == ({'A': 'ABCDE', 'B': 'XYZ'})


def test_disperse_into_overlap_groups():
    assert ([(reg,[s.header for s in g]) for reg,g in disperse_into_overlap_groups([Sequence(0,5,'A','AAAAA-----'), Sequence(3,8,'B','---BBBBB--'), Sequence(20,25,'C','CCCCC')])]) == ([((0, 8), ['A', 'B']), ((20, 25), ['C'])])


def test_non_overlap_chunks():
    assert ([(reg,[s.header for s in g]) for reg,g in non_overlap_chunks([Sequence(0,5,'A','AAAAA-----'), Sequence(3,8,'B','---BBBBB--'), Sequence(20,25,'C','CCCCC')])]) == ([((0, 8), ['A', 'B']), ((20, 25), ['C'])])


def test_calculate_split():
    assert (calculate_split('AAAAAAAAA-', '---BBBBBBB', {i: ({'A':10,'B':0} if i < 6 else {'A':0,'B':10}) for i in range(12)})) == (8)
