"""Module-pair geometry for short pieces and the last exon slot in sapphyre/utils/directional_cluster."""

import random

from sapphyre.utils.directional_cluster.core import ClusterRec, _nothing_past_frontier, quick_rec
from sapphyre.utils.directional_cluster.detection import _GenomicOrder, _is_module_pair


def _mod_rec(node, lo, hi, gstart, width=300):
    seq = "".join("A" if lo <= c <= hi else "-" for c in range(width))
    return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, lo, hi + 1, gstart, "c1")


def test_truncated_partner_at_the_start_edge_pairs_with_the_full_exon():
    # a 14-col piece sharing the full exon's start edge (CCT8 C-terminal alternative): span overlap 14/36 < 0.40
    up = _mod_rec(100, 0, 99, 1000)
    full, piece = _mod_rec(102, 100, 135, 5000), _mod_rec(101, 100, 113, 3000)
    assert _is_module_pair(piece, full, cluster_members=[up])
    # one not touching either edge, or under 10 cols, still is not
    assert not _is_module_pair(_mod_rec(101, 108, 121, 3000), full, cluster_members=[up])
    assert not _is_module_pair(_mod_rec(101, 100, 108, 3000), full, cluster_members=[up])


def test_short_piece_at_the_end_edge_is_not_a_module_partner():
    # Drosophila straw (stw): A/F's last exon (cols 936-970) shares the end edge of D's single last exon (674-967)
    # because A/F's three-exon block tiles D's columns; it is not a truncated copy and must not pair (span overlap
    # 32/293 < 0.40). A piece sharing only the end edge is never exempt.
    up = _mod_rec(100, 0, 600, 1000, width=1000)
    d_last, af_last = _mod_rec(102, 674, 967, 9000, width=1000), _mod_rec(101, 936, 970, 5000, width=1000)
    assert not _is_module_pair(af_last, d_last, cluster_members=[up])


def test_start_edge_piece_of_a_tiled_record_is_not_a_module_partner():
    # Pogonognathellus Dscam1: 27777 (cols 419-445) shares the start edge of 27774_1 (420-502), but other members hold
    # 27774_1's other columns (it reads through them); 27777 is a constitutive exon, not a truncated alternative
    up = _mod_rec(100, 0, 400, 1000, width=600)
    big, piece = _mod_rec(104, 420, 502, 9000, width=600), _mod_rec(101, 419, 445, 3000, width=600)
    assert _is_module_pair(piece, big, cluster_members=[up, big, piece])
    nxt, nxt2 = _mod_rec(102, 446, 475, 5000, width=600), _mod_rec(103, 476, 502, 7000, width=600)
    assert not _is_module_pair(piece, big, cluster_members=[up, big, piece, nxt, nxt2])


def test_nothing_past_frontier_only_in_the_last_slot():
    cols = set(range(150))
    last = _mod_rec(103, 120, 149, 6000)
    assert _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 140, 7000)], cols, 200)
    # a later neighbour reaching past the cluster's end means more exons follow
    assert not _nothing_past_frontier(last, 0, [last, _mod_rec(104, 100, 180, 7000)], cols, 200)
    # rec short of the cluster's last columns is not in the last slot
    assert not _nothing_past_frontier(_mod_rec(103, 100, 130, 6000), 0, [], cols, 200)


def _older_order_test(cand, partner, members, module_ids):
    """The order test member by member: _GenomicOrder must answer the same."""
    if cand.genomic_start is None or not cand.seq_data_coords:
        return True
    minus = cand.strand == "-"
    for m in members:
        if m is cand or m is partner or m.genomic_start is None or not m.seq_data_coords or id(m) in module_ids:
            continue
        if cand.max_data_col < m.min_data_col:
            first = True
        elif m.max_data_col < cand.min_data_col:
            first = False
        else:
            continue
        if ((cand.genomic_start > m.genomic_start) == first) != minus:
            return False
    return True


def test_genomic_order_answers_as_a_member_by_member_check():
    rnd = random.Random(5)
    answers = set()
    for _ in range(300):
        strand, recs = rnd.choice("+-"), []
        for j in range(rnd.randint(2, 9)):
            lo = rnd.randrange(60)
            cols = {c for c in range(lo, lo + rnd.randint(0, 15)) if rnd.random() < 0.8}
            along = lo if strand == "+" else 60 - lo
            start = None if rnd.random() < 0.05 else rnd.randrange(80) if rnd.random() < 0.3 else along
            recs.append(ClusterRec("h", f"NODE_{j}", "", lo, lo + 15, start, "c1", cols, strand))
        members = recs[:rnd.randint(0, len(recs))]
        slotted = {id(m) for m in members if rnd.random() < 0.3}
        order = _GenomicOrder(members, slotted)
        for a in recs:
            for b in recs:
                if a is not b:
                    want = _older_order_test(a, b, members, slotted)
                    assert order.holds(a, b) == want
                    answers.add(want)
    assert answers == {True, False}


def test_a_copy_out_of_genomic_order_is_not_a_module_partner():
    # both share columns 100-135; the exon at 9000 lies past the constitutive exon that follows them in the gene
    up, down = _mod_rec(100, 0, 99, 1000), _mod_rec(104, 136, 200, 7000)
    full, near, far = _mod_rec(102, 100, 135, 5000), _mod_rec(101, 100, 135, 3000), _mod_rec(105, 100, 135, 9000)
    assert _is_module_pair(near, full, cluster_members=[up, full, down])
    assert not _is_module_pair(far, full, cluster_members=[up, full, down])
    # a member that holds a slot is no yardstick
    assert _is_module_pair(far, full, cluster_members=[up, full, down], module_rec_ids={id(down)})