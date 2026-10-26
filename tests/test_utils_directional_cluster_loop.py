"""Pass 1 walk tests for sapphyre/utils/directional_cluster/loop.py."""

from sapphyre.utils.directional_cluster import _cluster_ids_pass1
from sapphyre.utils.directional_cluster.core import quick_rec


def _rec(node, cols, gstart, width=400):
    seq = "".join("A" if i in cols else "-" for i in range(width))
    return quick_rec(f"x|g|t|NODE_{node}|-1|1", -1, seq, min(cols), max(cols) + 1,
                     gstart, "chr")


def _locus(fragment):
    # TcGr141 shape (- strand): exon 1 (cols 0-299 bar 285-286) + three C-terminal exons,
    # a fragment, then two alternative C-terminal units and the next copy.
    exon1 = set(range(300)) - {285, 286}
    recs = [_rec("100", exon1, 8495911), _rec("99_2", set(range(300, 330)), 8495816),
            _rec("99_1", set(range(330, 366)), 8495666), _rec("99", set(range(360, 380)), 8495577),
            _rec("98", fragment, 8493515),
            _rec("97_3", set(range(330, 365)), 8493258), _rec("97_2", set(range(360, 380)), 8493166),
            _rec("97_1", set(range(330, 364)), 8492685), _rec("97", set(range(360, 380)), 8492593),
            _rec("96", set(range(291)), 8491435)]
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 928, set(range(380)), 380)
    return next(cr for cr in res if "NODE_100" in cr.node_set)


def test_sub_exon_fragment_held_as_stray():
    # 35 cols, 33 inside exon 1's 3' end (94%, 2 uncovered): the alternative ends stay attached
    host = _locus(set(range(252, 287)))
    assert {"NODE_97_3", "NODE_97_2", "NODE_97_1", "NODE_97"} <= host.node_set
    assert "NODE_98" not in host.node_set
    assert sorted(sorted(s) for s in host.module_slots) == [
        ["NODE_97", "NODE_97_2", "NODE_99"], ["NODE_97_1", "NODE_97_3", "NODE_99_1"]]


def test_fragment_at_n_terminus_not_held():
    # restarts at the cluster's first column: a new copy's start, not a stray
    host = _locus(set(range(0, 33)) | {285, 286})
    assert "NODE_97_3" not in host.node_set


def test_exon_sized_piece_not_held():
    # covers most of exon 99_2: an alternative of it, not a fragment
    host = _locus(set(range(303, 328)) | {285, 286})
    assert "NODE_97_3" not in host.node_set


def _rec_on(node, cols, gstart, parent, width=400):
    seq = "".join("A" if i in cols else "-" for i in range(width))
    return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, seq, min(cols), max(cols) + 1, gstart, parent)


def test_scaffold_change_breaks_cluster():
    # exon 1 ends scaffold A, exon 2 starts scaffold B: node IDs adjacent, MSA a clean extension
    recs = [_rec_on("500", set(range(0, 200)), 990000, "scafA"),
            _rec_on("501", set(range(200, 380)), 1000, "scafB")]
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 928, set(range(380)), 380)
    assert all(len(cr.node_set) == 1 for cr in res)
