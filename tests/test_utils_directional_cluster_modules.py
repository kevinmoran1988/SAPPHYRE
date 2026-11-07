"""Module-pair geometry for short pieces and the last exon slot in sapphyre/utils/directional_cluster."""

from sapphyre.utils.directional_cluster.core import _nothing_past_frontier, quick_rec
from sapphyre.utils.directional_cluster.detection import _is_module_pair


def _mod_rec(node, lo, hi, gstart, width=300):
    seq = "".join("A" if lo <= c <= hi else "-" for c in range(width))
    return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, lo, hi + 1, gstart, "c1")


def test_short_piece_inside_a_longer_record_is_not_a_module_partner():
    # Drosophila straw (stw): A/F's last exon (cols 936-970) shares the end edge of D's single last exon (674-967)
    # because A/F's three-exon block tiles D's columns; it is not a truncated copy and must not pair (span overlap
    # 32/293 < 0.40). The truncated-partner exemption that paired it (2cafba49) was reverted.
    up = _mod_rec(100, 0, 600, 1000, width=1000)
    d_last, af_last = _mod_rec(102, 674, 967, 9000, width=1000), _mod_rec(101, 936, 970, 5000, width=1000)
    assert not _is_module_pair(af_last, d_last, cluster_members=[up])
    # the same piece at the start edge is not a partner either
    assert not _is_module_pair(_mod_rec(101, 674, 708, 5000, width=1000), d_last, cluster_members=[up])


def test_nothing_past_frontier_only_in_the_last_slot():
    cols = set(range(150))
    last = _mod_rec(103, 120, 149, 6000)
    assert _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 140, 7000)], cols, 200)
    # a later neighbour reaching past the cluster's end means more exons follow
    assert not _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 180, 7000)], cols, 200)
    # rec short of the cluster's last columns is not in the last slot
    assert not _nothing_past_frontier(_mod_rec(103, 100, 130, 6000), 0, [], cols, 200)
