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


def _walk_rec(node, lo, hi, gstart, width=300):
    seq = "".join("A" if lo <= c <= hi else "-" for c in range(width))
    return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, lo, hi + 1, gstart, "c1")


def test_unrelated_held_piece_does_not_block_the_copy_head():
    # a stray (120) sorts before the next copy's held first piece (250), which 350 continues
    copy1 = [_walk_rec(100, 0, 49, 1000), _walk_rec(101, 50, 99, 2000), _walk_rec(102, 100, 149, 3000)]
    recs = copy1 + [_walk_rec(120, 60, 70, 3500), _walk_rec(250, 0, 20, 5000), _walk_rec(350, 150, 200, 6000)]
    res, kicks, _ = _cluster_ids_pass1("G", recs, 200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102"],
                                                         ["NODE_250", "NODE_350"]]
    assert set(kicks) == {"NODE_120"}


def test_failed_rewind_keeps_the_held_tail():
    # copy 1, then the next copy's first-exon fragment (held) and its continuation past a Path D break
    recs = [_walk_rec(100, 0, 63, 1000), _walk_rec(101, 64, 129, 2000),
            _walk_rec(250, 0, 25, 5000), _walk_rec(260, 280, 299, 6000)]
    res, kicks, _ = _cluster_ids_pass1("g1", recs, 200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101"], ["NODE_250", "NODE_260"]]
    assert not kicks


def _sparse_rec(node, cols, gstart, width=300):
    seq = "".join("A" if c in cols else "-" for c in range(width))
    return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, min(cols), max(cols) + 1, gstart, "c1")


def test_whole_copy_after_a_fragmented_one_starts_a_new_cluster():
    # turtle Pcdh Gamma shape: a frameshifted copy in pieces, each small next to the whole
    # copy 5 kb on, which restarts at the profile's start and ends past the last piece
    pieces = [_sparse_rec(100, set(range(10, 31)), 1000), _sparse_rec(101, set(range(35, 96)), 1150),
              _sparse_rec(102, set(range(100, 291, 2)), 1330)]
    res, _, _ = _cluster_ids_pass1("g", pieces + [_sparse_rec(200, set(range(300)), 6500)],
                                   200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102"], ["NODE_200"]]


def test_extension_starting_inside_the_cluster_still_joins():
    # re-covers over half of itself and reaches past the frontier, but starts mid-profile
    recs = [_sparse_rec(100, set(range(100)), 1000), _sparse_rec(101, set(range(100, 250)), 2000),
            _sparse_rec(102, set(range(200, 290)), 3000)]
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102"]]


def test_next_copy_head_inside_an_earlier_piece_starts_a_new_cluster():
    # turtle Pcdh Gamma copies X and Y: Y's first piece re-walks columns of X's second piece,
    # which the walk has passed, then Y continues past X's last column
    x = [_sparse_rec(100, set(range(10, 61)), 1000), _sparse_rec(101, set(range(61, 131)), 1100),
         _sparse_rec(102, set(range(140, 251)), 1300)]
    y = [_sparse_rec(200, set(range(70, 121)), 2000), _sparse_rec(201, set(range(125, 281)), 2200)]
    res, _, _ = _cluster_ids_pass1("g", x + y, 200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [
        ["NODE_100", "NODE_101", "NODE_102"], ["NODE_200", "NODE_201"]]


def test_next_copy_first_exon_is_not_a_stray_when_its_exon_2_follows_it():
    # CE1 shape: a partial copy, then 28 kb on the next copy's small first exon, whose exon 2 overlaps the
    # partial copy and ends past it; exon 2 continues exon 1, so exon 1 seeds the next copy
    a1, a2 = _sparse_rec(100, set(range(130, 215)), 1000, 320), _sparse_rec(101, set(range(215, 300)), 1300, 320)
    b1 = _sparse_rec(200, set(range(0, 40)), 30000, 320)
    b2 = _sparse_rec(201, set(range(45, 305)), 30500, 320)
    res, _, _ = _cluster_ids_pass1("g", [a1, a2, b1, b2], 200, 150, set(range(320)), 320)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101"], ["NODE_200", "NODE_201"]]


def test_next_alternative_first_exon_is_not_a_stray():
    # Nycticebus 478777 shape: the next record joins as the frontier's alternative and continues the small
    # record before it, so that record is the alternative's first exon and seeds it, not a stray
    anchor, frontier = _sparse_rec(100, set(range(40, 131)), 1000, 300), _sparse_rec(101, set(range(136, 230)), 2000, 300)
    first = _sparse_rec(200, set(range(2, 36)), 20000, 300)
    second = _sparse_rec(201, set(range(136, 192)), 21000, 300)
    res, _, _ = _cluster_ids_pass1("g", [anchor, frontier, first, second], 200, 150, set(range(300)), 300)
    assert any({"NODE_200", "NODE_201"} <= cr.node_set for cr in res)


def test_join_past_the_gap_cap_needs_the_genome_to_put_the_exon_next():
    # middle exons not found: the next exon starts 160 columns on (past the 150 cap), 2.5 kb downstream
    head = [_sparse_rec(100, set(range(0, 60)), 1000), _sparse_rec(101, set(range(60, 90)), 1500)]
    res, _, _ = _cluster_ids_pass1("g", head + [_sparse_rec(102, set(range(250, 300)), 4000)],
                                   200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102"]]
    # 38.5 kb on, past the cluster's 10 kb reach: not joined
    res, kicks, _ = _cluster_ids_pass1("g", head + [_sparse_rec(102, set(range(250, 300)), 40000)],
                                       200, 150, set(range(300)), 300)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101"]]
    assert set(kicks) == {"NODE_102"}


def test_exon_filling_columns_the_frontier_skipped_joins_within_reach():
    # 103 fills columns 40-140 the walk jumped over, 1 kb past the frontier in the genome
    walk = [_sparse_rec(100, set(range(0, 31)), 1000, 400), _sparse_rec(101, set(range(150, 171)), 2000, 400),
            _sparse_rec(102, set(range(300, 391)), 3000, 400)]
    res, _, _ = _cluster_ids_pass1("g", walk + [_sparse_rec(103, set(range(40, 141)), 4000, 400)],
                                   200, 150, set(range(400)), 400)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102", "NODE_103"]]
    # 27 kb past the frontier: another locus's exon
    res, kicks, _ = _cluster_ids_pass1("g", walk + [_sparse_rec(103, set(range(40, 141)), 30000, 400)],
                                       200, 150, set(range(400)), 400)
    assert sorted(sorted(cr.node_set) for cr in res) == [["NODE_100", "NODE_101", "NODE_102"]]
    assert set(kicks) == {"NODE_103"}
