"""Auto-generated unit tests for sapphyre/consensus_merge.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.consensus_merge import get_IUPAC
from sapphyre.consensus_merge import expand_region
from sapphyre.consensus_merge import get_header_parts, Node
from sapphyre.consensus_merge import build_weighted_columns, Node
from sapphyre.consensus_merge import do_consensus, Node
from sapphyre.consensus_merge import get_node_gff_info
from sapphyre.consensus_merge import get_group_gff_coords_and_strand, Node
from sapphyre.consensus_merge import _build_merge_header, Node
from sapphyre.consensus_merge import detect_ambig_with_gaps, Node


def test_get_IUPAC():
    assert (get_IUPAC({'A','G'})) == ('R')
    assert (get_IUPAC({'A','C','G','T'})) == ('N')
    assert (get_IUPAC({'A','-'})) == ('A')
    assert (get_IUPAC(set())) == ('N')


def test_expand_region():
    assert (expand_region((5,10),(2,20))) == ((2, 20))


def test_get_header_parts():
    assert (get_header_parts([Node('gene|refA|taxa1|node1','node1','AAT',2,0,3), Node('gene|refA|taxa1|node2','node2','AGT',1,0,3), Node('gene|refB|taxa1|node3','node3','AAT',1,0,3)])) == (('node1&&node2&&node3', 'refA', 'taxa1'))


def test_build_weighted_columns():
    assert (build_weighted_columns([Node('h|r|t|n1','n1','AAT',2,0,3), Node('h|r|t|n2','n2','AGT',1,0,3)])) == (([{'A': 3}, {'A': 2, 'G': 1}, {'T': 3}], [3, 3, 3]))


def test_do_consensus():
    assert (do_consensus([Node('h|r|t|1','1','AC',1,0,2), Node('h|r|t|2','2','AG',1,0,2)], 0.5)) == ('AX')


def test_get_node_gff_info():
    assert (get_node_gff_info('node1&&node2', {'node1': ('parent1', 100, 200, '+'), 'node2': ('parent1', 150, 250, '-')})) == (('parent1', 100, 200, '+'))
    assert (get_node_gff_info('nodeX', {'node1': ('parent1', 100, 200, '+')})) == ((None, None, None, None))


def test_get_group_gff_coords_and_strand():
    assert (get_group_gff_coords_and_strand([Node('h|r|t|a','a','AA',1,0,2), Node('h|r|t|b','b','AA',1,0,2)], {'a':('p',10,20,'+'), 'b':('p',30,40,'-')})) == (('10-40', '+'))


def test__build_merge_header():
    assert (_build_merge_header('geneX', [Node('gene|refA|taxa1|node1','node1','AAA',3,0,3), Node('gene|refA|taxa1|node2','node2','AAA',2,0,3)], False, False, None, {})) == (('node1&&node2', 'geneX|refA|taxa1|node1&&node2|5'))


def test_detect_ambig_with_gaps():
    assert (detect_ambig_with_gaps([Node('h|r|t|1','1','AAAA',1,0,4), Node('h|r|t|2','2','A--A',1,0,4), Node('h|r|t|3','3','A--A',1,0,4)], 0.25)) == ([((1, 2), [(1, 2)])])
    assert (detect_ambig_with_gaps([Node('h|r|t|1','1','AAAA',1,0,4), Node('h|r|t|4','4','AAAA',1,0,4)], 0.25)) == ([])
