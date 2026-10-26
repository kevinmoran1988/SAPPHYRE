"""Auto-generated unit tests for sapphyre/flexcull.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.flexcull import get_data_difference
from sapphyre.flexcull import delete_empty_columns
from sapphyre.flexcull import do_cluster
from sapphyre.flexcull import column_cull_seqs


def test_get_data_difference():
    assert (get_data_difference(0, 5)) == (0.0)
    assert (get_data_difference(3, 0)) == (1.0)
    assert (get_data_difference(3, 6)) == (0.5)


def test_delete_empty_columns():
    assert (delete_empty_columns([('a','A-C'),('b','A-T')], False)) == (([('a', 'AC'), ('b', 'AT')], [0, 2]))
    assert (delete_empty_columns([('a','AB'),('b','CD')], False)) == (([('a', 'AB'), ('b', 'CD')], [0, 1]))


def test_do_cluster():
    assert (do_cluster([('1_0',{0,1,2,3,4},0,5),('2_0',{0,1,2,3,4},0,5),('3_0',{0,1,2,3,4},0,5)], {0,1,2,3,4,5,6,7,8,9})) == ([(1, 3)])
    assert (do_cluster([('1_0',{0,1,2,3,4,5,6,7,8,9},0,10)], {0,1,2,3,4,5,6,7,8,9})) == ([(1, 1)])
    assert (do_cluster([('1_0',{0,1},0,2)], {0,1,2,3,4,5,6,7,8,9})) == ([])
    # node ids run on across a scaffold end: 2 sits on another scaffold, so no shared cluster
    three = [('1_0',{0,1,2,3,4},0,5),('2_0',{0,1,2,3,4},0,5),('3_0',{0,1,2,3,4},0,5)]
    assert (do_cluster(three, set(range(10)), node_scaffold={1: 'A', 2: 'B', 3: 'B'})) == ([(2, 3)])


def test_column_cull_seqs():
    assert (column_cull_seqs([('a','AAAAA',0,4),('b','AAAAA',0,4),('c','AAAAA',0,4),('d','AAAAA',0,4),('e','TTTTT',0,4)], {0}, 1)) == (([('a', 'AAAAA'), ('b', 'AAAAA'), ('c', 'AAAAA'), ('d', 'AAAAA'), ('e', 'TTTTT')], [], set()))
