"""Auto-generated unit tests for sapphyre/outlier/cluster_consensus.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from numpy import array, uint32, zeros

from sapphyre.outlier.cluster_consensus import _overlap_percent
from sapphyre.outlier.cluster_consensus import _consensus_ref_match
from sapphyre.outlier.cluster_consensus import within_highest_coverage, ClusterObj


def test__overlap_percent():
    assert (_overlap_percent({1,2,3}, {2,3,4})) == (0.6666666666666666)
    assert (_overlap_percent({1,2}, {3,4})) == (0)
    assert (_overlap_percent({1,2,3,4}, {2,3})) == (1.0)


def test__consensus_ref_match():
    # Columns are uint32 bitmasks, so a match is a non-zero bitwise AND.
    assert (_consensus_ref_match(array([1, 2], uint32), array([1, 4], uint32))) == (0.5)
    assert (_consensus_ref_match(array([1, 2, 4], uint32), array([1, 2, 4], uint32))) == (1.0)
    assert (_consensus_ref_match(array([1, 2], uint32), array([4, 8], uint32))) == (0.0)
    assert (_consensus_ref_match(zeros(0, uint32), zeros(0, uint32))) == (0)
    # A consensus of all-empty columns has nothing to match against.
    assert (_consensus_ref_match(zeros(3, uint32), array([1, 2, 4], uint32))) == (0)


def test_within_highest_coverage():
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),0,10,0.5,[],set(range(10)),"2","")], 0.5)))()) == (['1'])
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),0,10,0.4,[],set(range(10)),"1_1","")], 0.5)))()) == (['1', '1_1'])
    assert ((lambda ev=[]: sorted(c.cluster_index for c in within_highest_coverage("g", ev, [ClusterObj(set(),0,10,0.9,[],set(range(10)),"1",""), ClusterObj(set(),20,30,0.4,[],set(range(20,30)),"3","")], 0.5)))()) == (['1', '3'])


def test_a_group_with_a_surviving_row_keeps_its_base():
    from sapphyre.outlier.cluster_consensus import _restore_group_bases

    def c(ci):
        return ClusterObj(set(), 0, 10, 0.9, [], set(), ci)

    base17, alt17, top11, base5 = c("17"), c("17_1"), c("11"), c("5")
    clusters_in = [top11, base17, alt17, base5]
    # filter 1 removed base 17 from the list; base 5's whole group fell
    final_clusters = [top11, alt17]
    kept = {0: None, 1: None}
    assert _restore_group_bases(final_clusters, kept, clusters_in) == ["17"]
    assert final_clusters[2] is base17 and 2 in kept
    # nothing to restore when the base already survives
    assert _restore_group_bases(final_clusters, kept, clusters_in) == []
