"""Auto-generated unit tests for sapphyre/outlier/cluster_consensus.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.cluster_consensus import _overlap_percent
from sapphyre.outlier.cluster_consensus import _consensus_ref_match
from sapphyre.outlier.cluster_consensus import within_highest_coverage, ClusterObj


def test__overlap_percent():
    assert (_overlap_percent({1,2,3}, {2,3,4})) == (0.6666666666666666)
    assert (_overlap_percent({1,2}, {3,4})) == (0)
    assert (_overlap_percent({1,2,3,4}, {2,3})) == (1.0)


def test__consensus_ref_match():
    assert (_consensus_ref_match({0:{'A'},1:{'B'}}, {0:{'A'},1:{'X'}})) == (0.5)
    assert (_consensus_ref_match({}, {})) == (0)
    assert (_consensus_ref_match({0:{'A'},1:{'B'},2:{'C'}}, {0:{'A'},1:{'B'},2:{'C'}})) == (1.0)


def test_within_highest_coverage():
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),0,10,0.5,[],set(range(10)),"2","")], 0.5)))()) == (['1'])
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),0,10,0.4,[],set(range(10)),"1_1","")], 0.5)))()) == (['1', '1_1'])
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),20,30,0.4,[],set(range(20,30)),"3","")], 0.5)))()) == (['1', '3'])
