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


def test_record_behind_the_frontier_downstream_does_not_join():
    # 103 holds columns 40-140, which the cluster skipped, but lies 1 kb past the frontier in the genome: an exon of
    # those columns would lie between 100 and 101, so 103 starts the next copy and stays out of this cluster
    walk = [_sparse_rec(100, set(range(0, 31)), 1000, 400), _sparse_rec(101, set(range(150, 171)), 2000, 400),
            _sparse_rec(102, set(range(300, 391)), 3000, 400)]
    res, _, _ = _cluster_ids_pass1("g", walk + [_sparse_rec(103, set(range(40, 141)), 4000, 400)],
                                   200, 150, set(range(400)), 400)
    assert {"NODE_100", "NODE_101", "NODE_102"} in [cr.node_set for cr in res]
    assert not any("NODE_103" in cr.node_set and "NODE_102" in cr.node_set for cr in res)


def _read_through_walk(donor):
    # exon 1 (cols 0-99) reads 44 codons past an in-frame donor onto exon 2's first columns (exon 2: cols 55-154);
    # the read-through residues (W) don't match the references (L), exon 2's own residues do
    from collections import Counter
    import sapphyre.utils.alt_splice_cluster as asc
    from test_utils_read_through import _Genome

    def seq(res):
        return "".join(res.get(i, "-") for i in range(160))
    e1_res = {i: ("L" if i <= 55 else "W") for i in range(100)}
    e2_res = {i: "L" for i in range(55, 155)}
    e1 = quick_rec("x|g|t|NODE_100|1|1", 1, seq(e1_res), 0, 100, 900_000, "chr")
    e2 = quick_rec("x|g|t|NODE_101|1|1", 1, seq(e2_res), 55, 155, 1_010_000, "chr")
    e1_nt = "GCT" * 55 + "GCG" + ((donor + "ATTTAAATTTTCATTTAAATTTTT") * 6)[:132]
    ctx = {e1.node: (list(range(100)), e1_nt, ("chr", 900_000, 900_299, "+")),
           e2.node: (list(range(55, 155)), "GCT" * 100, ("chr", 1_010_000, 1_010_299, "+"))}
    asc.set_read_through_context(ctx, _Genome())
    try:
        res, _, _ = _cluster_ids_pass1("g", [e1, e2], 200, 150, set(range(160)), 160,
                                       ref_columns={c: Counter({"L": 10}) for c in range(160)})
    finally:
        asc.set_read_through_context(None, None)
    return res


def test_next_exon_past_a_read_through_is_not_a_paralog():
    # exon 2 overlaps 45% of the lone exon 1, which reads that far into its intron: one gene, not two copies
    res = _read_through_walk("GTAAGT")
    assert any({"NODE_100", "NODE_101"} <= cr.node_set for cr in res)


def test_overlap_without_a_scored_donor_still_breaks():
    res = _read_through_walk("GTCCCC")
    assert not any({"NODE_100", "NODE_101"} <= cr.node_set for cr in res)


def _inside_pieces_walk(piece_res, exon_res):
    # exon 1, then two short pieces (cols 66-80, 85-100) the walk takes first, then the full exon over their
    # columns (60-150) and the exon after it; references read L everywhere
    from collections import Counter

    def rec(node, cols, g, res):
        seq = "".join(res if c in cols else "-" for c in range(260))
        return quick_rec(f"g|x|y|NODE_{node}|1", 1, seq, min(cols), max(cols) + 1, g, "c1")
    recs = [rec(100, set(range(0, 60)), 1000, "L"), rec(101, set(range(66, 81)), 2000, piece_res),
            rec(102, set(range(85, 101)), 2100, piece_res), rec(103, set(range(60, 151)), 2500, exon_res),
            rec(104, set(range(151, 251)), 3500, "L")]
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 150, set(range(260)), 260,
                                   ref_columns={c: Counter({"L": 10}) for c in range(260)})
    return res


def test_pieces_inside_the_full_exon_give_way_to_it():
    # the pieces match the references worse than the exon whose columns they sit in
    res = _inside_pieces_walk("W", "L")
    assert any({"NODE_100", "NODE_103", "NODE_104"} <= cr.node_set for cr in res)
    assert not any({"NODE_100", "NODE_101"} <= cr.node_set for cr in res)


def test_pieces_matching_better_than_the_exon_stay():
    res = _inside_pieces_walk("L", "W")
    assert not any({"NODE_100", "NODE_103"} <= cr.node_set for cr in res)


def _short_spike_walk(spike_lo, spike_hi, nxt_lo=85):
    # exon 1, then a record jumping ahead (an intron hit), then the real exon 2 and the rest of the gene
    recs = [_walk_rec(100, 20, 87, 1000), _walk_rec(101, spike_lo, spike_hi, 2000),
            _walk_rec(102, nxt_lo, 121, 3000), _walk_rec(103, 122, 166, 4000), _walk_rec(104, 167, 227, 5000),
            _walk_rec(105, 228, 290, 6000)]
    res, kicks, _ = _cluster_ids_pass1("g", recs, 200, 150, set(range(300)), 300)
    return next(cr for cr in res if "NODE_100" in cr.node_set), res


def test_short_spike_held_in_a_one_member_cluster():
    # a 13-col hit jumping from exon 1 (to col 87) to cols 150-162: held aside, exon 2 continues the gene
    gene, _ = _short_spike_walk(150, 162)
    assert {"NODE_102", "NODE_103", "NODE_104", "NODE_105"} <= gene.node_set
    assert "NODE_101" not in gene.node_set


def test_long_jump_in_a_one_member_cluster_still_accepted():
    # a 61-col record past the frontier is real structure in a small cluster: accepted as before
    gene, _ = _short_spike_walk(150, 210)
    assert "NODE_101" in gene.node_set


def test_short_spike_kept_when_next_does_not_continue():
    # exon 2 restarts at the cluster's first columns (a new copy), so the short jump is not a stray
    gene, _ = _short_spike_walk(150, 162, nxt_lo=20)
    assert "NODE_101" in gene.node_set


def _walled(recs, wall_at):
    walls = {"c1": {"+": sorted(wall_at), "-": []}}
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 150, set(range(300)), 300, wall_positions=walls)
    return res


def test_wall_bridged_for_the_next_exon():
    # another gene's hit sits in the intron (a nested gene or a repeat-derived hit): exon 2 still joins
    res = _walled([_walk_rec(100, 0, 149, 1000), _walk_rec(160, 150, 299, 9000)], [5000])
    assert any({"NODE_100", "NODE_160"} <= cr.node_set for cr in res)


def test_wall_breaks_a_gapped_extension():
    # 20 columns past the cluster's edge is not the next exon: the wall still breaks the walk
    recs = [_walk_rec(100, 0, 149, 1000), _walk_rec(160, 170, 299, 9000)]
    assert not any({"NODE_100", "NODE_160"} <= cr.node_set for cr in _walled(recs, [5000]))
    assert any({"NODE_100", "NODE_160"} <= cr.node_set for cr in _walled(recs, []))


def test_wall_breaks_the_next_copy():
    # the next copy restarts at column 0: separate across a wall
    recs = [_walk_rec(100, 0, 299, 1000), _walk_rec(160, 0, 299, 9000)]
    assert not any({"NODE_100", "NODE_160"} <= cr.node_set for cr in _walled(recs, [5000]))


def test_wall_breaks_an_overlapping_extension():
    # re-covers 20 of the cluster's columns (a clean extension otherwise): across a wall it is likely the next copy
    recs = [_walk_rec(100, 0, 149, 1000), _walk_rec(160, 130, 299, 9000)]
    assert not any({"NODE_100", "NODE_160"} <= cr.node_set for cr in _walled(recs, [5000]))
    assert any({"NODE_100", "NODE_160"} <= cr.node_set for cr in _walled(recs, []))


def test_wall_bridged_with_a_small_overlap():
    # re-covers 3 columns: still the next exon
    res = _walled([_walk_rec(100, 0, 149, 1000), _walk_rec(160, 147, 299, 9000)], [5000])
    assert any({"NODE_100", "NODE_160"} <= cr.node_set for cr in res)


def _repeat_rows(recs, width=300):
    res, _, _ = _cluster_ids_pass1("g", recs, 200, 150, set(range(width)), width)
    return sorted(sorted(n.replace("NODE_", "") for n in row.nodes) for c in res for row in c.isoform_rows)


def test_a_second_last_exon_is_an_alternative_not_the_next_exon():
    # GCA_059804115.1 Bitter shape: two last exons match one part of the protein, the second reaching a little further
    first = _walk_rec("1", 0, 200, 1000)
    a = _sparse_rec("2", set(range(230, 240)) | set(range(250, 280)), 5000)
    b = _sparse_rec("3", set(range(205, 218)) | set(range(240, 288)), 9000)
    assert _repeat_rows([first, a, b]) == [["1", "2"], ["1", "3"]]


def test_a_neighbor_whose_hit_reads_into_the_intron_stays_the_next_exon():
    # over half of the short last exon is shared, but it runs forward
    first = _walk_rec("1", 0, 100, 1000)
    a = _walk_rec("2", 100, 250, 5000)
    b = _walk_rec("3", 232, 262, 9000)
    assert _repeat_rows([first, a, b]) == [["1", "2", "3"]]


def test__backward_share():
    from sapphyre.utils.directional_cluster.loop import _backward_share
    assert _backward_share({1, 2}, {3, 4}) == 0
    assert _backward_share({3, 4}, {1, 2}) == 1
    assert _backward_share({1, 2}, {1, 2}) == 0.5


def test_ordered_base_takes_both_exons_from_one_copy():
    # GCA_987216935.1 shape (- strand): two copies of two alternative exons; the longer first exon lies in the second
    # copy, the longer second exon in the first, so picking slot by slot runs back along the genome
    from sapphyre.utils.directional_cluster.detection import _ordered_base

    def rec(node, lo, hi, g):
        seq = "".join("A" if lo <= c <= hi else "-" for c in range(300))
        return quick_rec(f"g|x|y|NODE_{node}|-1", -1, seq, lo, hi + 1, g, "c1")

    x1, y1, x2, y2 = rec("4", 0, 50, 9000), rec("3", 60, 130, 8000), rec("2", 0, 58, 5000), rec("1", 60, 120, 4000)
    slots = [([[x1], [x2]], "IMX"), ([[y1], [y2]], "IMX")]
    picked = _ordered_base(slots, [[x2], [y1]], "-")
    assert picked in ([[x1], [y1]], [[x2], [y2]])
    # a pick already in order is left alone
    base = [[x1], [y2]]
    assert _ordered_base(slots, base, "-") is base


def _wide_walk(recs, width=400, max_gap=200, conserved=None, **kw):
    res, _, _ = _cluster_ids_pass1("g", recs, max_gap, width, conserved or set(range(width)), width, **kw)
    return [{n.replace("NODE_", "") for n in cr.node_set} for cr in res]


def test_fragment_inside_a_gene_does_not_take_its_last_exon():
    # GCA_964205235.1 Bitter shape: the last exon could follow the fragment too, but is the gene's next one
    recs = [_walk_rec("1", 0, 116, 1000, 400), _walk_rec("2", 128, 203, 6000, 400), _walk_rec("3", 204, 304, 6400, 400),
            _walk_rec("4", 105, 161, 7000, 400), _walk_rec("5", 355, 376, 11000, 400)]
    assert any({"1", "2", "3", "5"} <= s and "4" not in s for s in _wide_walk(recs))


def test_decayed_module_after_a_single_module_keeps_the_shared_exon():
    # GCA_963243735.1 Bitter shape: one module is not a gene under way, so the piece after it is not a stray
    recs = [_walk_rec("1", 0, 262, 1000, 400), _walk_rec("2", 77, 171, 4000, 400), _walk_rec("3", 274, 373, 7000, 400)]
    assert any({"2", "3"} <= s for s in _wide_walk(recs))


def test_spike_in_a_long_protein_is_judged_by_exon_size():
    # GCA_964034955.1 Dscam1 shape: a 110-column jump is under a tenth of the protein but longer than an exon
    w = 2000
    recs = [_walk_rec("1", 0, 99, 1000, w), _walk_rec("2", 100, 199, 2000, w), _walk_rec("3", 200, 299, 3000, w),
            _walk_rec("4", 410, 529, 3500, w), _walk_rec("5", 290, 389, 4000, w), _walk_rec("6", 390, 489, 5000, w)]
    assert any({"1", "2", "3", "5", "6"} <= s for s in _wide_walk(recs, w, 1000))


def test_misplaced_hit_made_of_insert_columns_gives_way_to_the_exon_it_jumped():
    # 120 columns, 20 of them conserved, 55 columns too far on; the exon that belongs there has 55 conserved ones
    recs = [_walk_rec("1", 0, 99, 1000, 700), _walk_rec("2", 100, 199, 2000, 700), _walk_rec("3", 200, 299, 3000, 700),
            _walk_rec("4", 355, 474, 3500, 700), _walk_rec("5", 300, 354, 4000, 700)]
    conserved = set(range(700)) - set(range(375, 475))
    assert any({"1", "2", "3", "5"} <= s and "4" not in s for s in _wide_walk(recs, 700, 350, conserved, jump_rewind=True))
