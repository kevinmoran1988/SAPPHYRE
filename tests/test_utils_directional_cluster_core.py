"""Auto-generated unit tests for sapphyre/utils/directional_cluster/core.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.directional_cluster.core import node_to_components
from sapphyre.utils.directional_cluster.core import node_to_ids
from sapphyre.utils.directional_cluster.core import get_min_distance
from sapphyre.utils.directional_cluster.core import _bare
from sapphyre.utils.directional_cluster.core import _has_wall_between
from sapphyre.utils.directional_cluster.core import determine_direction
from sapphyre.utils.directional_cluster.core import quick_rec, _data_block_summary
from sapphyre.utils.directional_cluster.core import _container_overhang
from sapphyre.utils.directional_cluster.core import _edge_touches
from sapphyre.utils.directional_cluster.core import _is_contained_fragment
from sapphyre.utils.directional_cluster.core import _chain_step_ok
from sapphyre.utils.directional_cluster.core import _paralog_check
from sapphyre.utils.directional_cluster.core import compute_wall_positions


def test_node_to_components():
    assert (node_to_components('NODE_5_1&&6_1')) == (['5_1', '6_1'])
    assert (node_to_components('NODE_12')) == (['12'])
    assert (node_to_components('5_1')) == (['5_1'])


def test_node_to_ids():
    assert (node_to_ids('NODE_5_1&&6_2')) == ([5, 6])
    assert (node_to_ids('NODE_12_0')) == ([12])


def test_get_min_distance():
    assert (get_min_distance([1, 10], [12, 3])) == (2)
    assert (get_min_distance([5], [5])) == (0)
    assert (get_min_distance([1, 2, 3], [100])) == (97)


def test__bare():
    assert (_bare('a|b|c|NODE_123|e')) == ('123')
    assert (_bare('NODE_45')) == ('45')
    assert (_bare('77')) == ('77')


def test__has_wall_between():
    assert (_has_wall_between([10, 20, 30], 5, 25)) == (True)
    assert (_has_wall_between([10, 20, 30], 21, 29)) == (False)
    assert (_has_wall_between([], 1, 100)) == (False)
    assert (_has_wall_between([10, 20, 30], 25, 5)) == (True)
    assert (_has_wall_between([10], 10, 20)) == (False)


def test_determine_direction():
    assert (determine_direction(0, 100, 0, 100, 'forward')) == ('forward')
    assert (determine_direction(50, 150, 0, 100, 'forward')) == ('forward')
    assert (determine_direction(50, 150, 0, 100, 'reverse')) == (None)
    assert (determine_direction(200, 300, 0, 100, 'reverse')) == (None)


def test__data_block_summary():
    assert (_data_block_summary(quick_rec('a|b|c|NODE_1|d', 1, '-AAA------AA', 0, 12))) == ((5, 1, 11, 7, 3, 10))
    assert (_data_block_summary(quick_rec('a|b|c|NODE_1|d', 1, '----', 0, 4))) == ((0, None, None, 0, None, None))
    assert (_data_block_summary(quick_rec('a|b|c|NODE_1|d', 1, '-----A', 0, 6))) == ((1, 5, 5, 0, None, None))


def test__container_overhang():
    assert (_container_overhang(quick_rec('a|b|c|NODE_1|d', 1, '-----AAA', 0, 8), quick_rec('a|b|c|NODE_2|d', 1, '-AAA-AAA'+'-'*12+'AA', 0, 22))) == ((3, 2))


def test__edge_touches():
    assert (_edge_touches(quick_rec('a|b|c|NODE_1|d', 1, '-----AAA', 0, 8), quick_rec('a|b|c|NODE_2|d', 1, '-AAA-AAA'+'-'*12+'AA', 0, 22))) == (True)


def test__is_contained_fragment():
    assert (_is_contained_fragment(quick_rec('a|b|c|NODE_1|d', 1, '-----AA', 5, 7), quick_rec('a|b|c|NODE_2|d', 1, '-AAAAAAAAAA', 1, 11), 0.8)) == (True)
    assert (_is_contained_fragment(quick_rec('a|b|c|NODE_2|d', 1, '-AAAAAAAAAA', 1, 11), quick_rec('a|b|c|NODE_1|d', 1, '-----AA', 5, 7), 0.8)) == (False)


def test__chain_step_ok():
    assert (_chain_step_ok(quick_rec('a|b|c|NODE_1|d', 1, 'AAA', 0, 200), quick_rec('a|b|c|NODE_2|d', 1, 'AAA', 0, 100))) == (True)
    assert (_chain_step_ok(quick_rec('a|b|c|NODE_1|d', 1, 'AAA', 0, 50), quick_rec('a|b|c|NODE_2|d', 1, 'AAA', 0, 100))) == (True)
    assert (_chain_step_ok(quick_rec('a|b|c|NODE_1|d', 1, 'AAA', 0, 40), quick_rec('a|b|c|NODE_2|d', 1, 'AAA', 60, 100))) == (False)


def test__paralog_check():
    assert (_paralog_check(quick_rec('a|b|c|NODE_1|d', 1, 'AAAAAAAAAA', 0, 10), set(range(10)), 10, 0.8)) == (True)
    assert (_paralog_check(quick_rec('a|b|c|NODE_1|d', 1, 'AAAAAAAAAA', 0, 10), {100, 101}, 10, 0.8)) == (False)
    assert (_paralog_check(quick_rec('a|b|c|NODE_1|d', 1, 'AAAAAAAAAA', 0, 10), {0}, 10, 0.8)) == (False)


def test_compute_wall_positions():
    assert (dict((k, dict(v)) for k, v in compute_wall_positions([quick_rec('a|b|c|NODE_5|d', 1, 'AAA', 0, 3)], {'5': ('contigA', 100, '+'), '9': ('contigA', 200, '+'), '7': ('contigA', 50, '-')}).items())) == ({'contigA': {'+': [200], '-': [50]}})


def _vm_pair(strand, e1, r):
    frame = -1 if strand == "-" else 1
    out = []
    for node, (c0, c1, gs) in (("100", e1), ("101", r)):
        seq = "-" * c0 + "A" * (c1 - c0) + "-" * (300 - c1)
        out.append(quick_rec(f"g|t|t|NODE_{node}|x", frame, seq, c0, c1, gs, "ctg1"))
    return out


def test_virtual_module_overlap_is_the_same_on_both_strands():
    from sapphyre.utils.directional_cluster.core import _is_virtual_module_partner
    # (minus layout, plus mirror, overlaps): a 50 bp gap, then a 20 bp overlap
    for minus, plus, overlaps in (
            (((100, 200, 1000), (0, 50, 800)), ((100, 200, 1000), (0, 50, 1350)), False),
            (((200, 300, 1000), (0, 20, 1280)), ((200, 300, 1000), (0, 20, 960)), True)):
        for strand, (e1, r) in (("-", minus), ("+", plus)):
            member, rec = _vm_pair(strand, e1, r)
            assert _is_virtual_module_partner(rec, [member]) is overlaps
