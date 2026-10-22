"""Auto-generated unit tests for sapphyre/aligner.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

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


from sapphyre.aligner import _merged_column_map, _match_columns, _placements, _place_in_merged


def test_profile_columns_map_to_merged_columns_through_shared_references():
    rows = {"r1": "AB-C", "r2": "A-DC", "1": "AxyC"}
    merged_cols = {"m1": [0, 2, 5], "m2": [0, 3, 5]}
    assert _merged_column_map(rows, {"r1": "m1", "r2": "m2"}, merged_cols) == [0, 2, 3, 5]


def test_match_columns_are_where_a_reference_is_uppercase():
    assert _match_columns({"r1": "Ab-C", "r2": "a-dC", "1": "XYZW"}, ["r1", "r2"]) == [True, False, False, True]


def test_residues_take_mapped_match_columns_in_order_and_the_rest_are_unplaced():
    # insert residue, then a residue mapped back before the last placed one
    placements = _placements("aB-CD", [None, 4, None, 2, 6], [False, True, False, True, True])
    assert placements == [("A", None), ("B", 4), ("C", None), ("D", 6)]


def test_unplaced_residues_become_insertion_columns_after_the_last_placed_column():
    out = _place_in_merged(
        [("r.", "AB-")],
        [("1", [("X", None), ("Y", 1), ("Z", None)]), ("2", [("P", 0), ("Q", 2)])],
    )
    assert out == [("r.", "-AB--"), ("1", "X-YZ-"), ("2", "-P--Q")]
