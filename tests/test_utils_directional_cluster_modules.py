"""Module-pair geometry for truncated alternatives in sapphyre/utils/directional_cluster."""

from sapphyre.utils.directional_cluster.core import _nothing_past_frontier, quick_rec
from sapphyre.utils.directional_cluster.detection import _is_module_pair


def _mod_rec(node, lo, hi, gstart, width=300):
    seq = "".join("A" if lo <= c <= hi else "-" for c in range(width))
    return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, lo, hi + 1, gstart, "c1")


def test_truncated_partner_pairs_with_the_full_exon():
    # a 14-col piece sharing the full exon's start edge (CCT8 C-terminal alternative): span overlap 14/36 < 0.40
    up = _mod_rec(100, 0, 99, 1000)
    full, piece = _mod_rec(102, 100, 135, 5000), _mod_rec(101, 100, 113, 3000)
    assert _is_module_pair(piece, full, cluster_members=[up])
    # one not touching either edge, or under 10 cols, still is not
    assert not _is_module_pair(_mod_rec(101, 108, 121, 3000), full, cluster_members=[up])
    assert not _is_module_pair(_mod_rec(101, 100, 108, 3000), full, cluster_members=[up])


def test_nothing_past_frontier_only_in_the_last_slot():
    cols = set(range(150))
    last = _mod_rec(103, 120, 149, 6000)
    assert _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 140, 7000)], cols, 200)
    # a later neighbour reaching past the cluster's end means more exons follow
    assert not _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 180, 7000)], cols, 200)
    # rec short of the cluster's last columns is not in the last slot
    assert not _nothing_past_frontier(_mod_rec(103, 100, 130, 6000), 0, [], cols, 200)
