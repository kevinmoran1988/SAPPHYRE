"""Auto-generated unit tests for sapphyre/utils/alt_splice_cluster.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.alt_splice_cluster import _msa_range_gap
from sapphyre.utils.directional_cluster.core import ResidueScale
from sapphyre.utils.alt_splice_cluster import _ref_end_cuts
from sapphyre.utils.alt_splice_cluster import _seam_tol
from sapphyre.utils.alt_splice_cluster import _seed_iso_counts
from sapphyre.utils.alt_splice_cluster import _renumber_isoforms
from sapphyre.utils.alt_splice_cluster import _label_base_isoforms


def test__msa_range_gap():
    assert (_msa_range_gap(type('R',(),{'start':0,'end':3})(), type('R',(),{'start':5,'end':8})(), ResidueScale(range(9)))) == (2)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':5})(), type('R',(),{'start':5,'end':8})(), ResidueScale(range(9)))) == (0)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':6})(), type('R',(),{'start':3,'end':9})(), ResidueScale(range(9)))) == (None)


def test_residue_scale_ignores_gappy_columns():
    # 100 residues, one conserved column in ten: the same protein in a ten times wider alignment
    narrow, wide = ResidueScale(range(100)), ResidueScale(range(0, 1000, 10))
    for a, b in ((0, 1), (0, 5), (20, 70), (70, 20)):
        assert narrow.gap(a, b) == wide.gap(10 * a, 10 * b)
    assert narrow.gap(0, 1) == 0 and narrow.gap(20, 70) == 49 and narrow.gap(70, 20) < 0
    assert len(wide) == 100


def test__seam_tol():
    assert (_seam_tol(type('A',(),{'seq_data_coords':set(range(40))})())) == (12)
    assert (_seam_tol(type('A',(),{'seq_data_coords':{1,2,3}})())) == (5)


def test__seed_iso_counts():
    assert (_seed_iso_counts([type('I',(),{'cluster_index':0,'isoform_suffix':None})(), type('I',(),{'cluster_index':0,'isoform_suffix':3})(), type('I',(),{'cluster_index':0,'isoform_suffix':1})(), type('I',(),{'cluster_index':2,'isoform_suffix':5})()])) == ({0: 3, 2: 5})


def test__renumber_isoforms():
    # Kevin's 395a457a added node_to_rec: base rows still compact to dense
    # 0-based indices in row order, but a cluster's alternatives are now
    # renumbered 1..N in GENOMIC order (each node's genomic_start via
    # node_to_rec), not in their original Pass-2 suffix order.
    def iso(ci, suf, nodes):
        return type('I', (), {'cluster_index': ci, 'isoform_suffix': suf, 'nodes': list(nodes)})()

    def rec(gs):
        return type('R', (), {'genomic_start': gs})()

    rows = [
        iso(5, None, ['100']),   # base of cluster 5
        iso(5, 1, ['300']),      # alt _1, but sits at the FARTHER genomic coord
        iso(5, 2, ['200']),      # alt _2, but sits at the NEARER genomic coord
        iso(2, None, ['50']),    # base of cluster 2
    ]
    node_to_rec = {'50': rec(500), '100': rec(1000), '200': rec(2000), '300': rec(3000)}
    _renumber_isoforms(rows, node_to_rec)  # sorts + renumbers in place
    # Assert per-node so the check is independent of the final row ordering
    # (the function re-sorts rows by assigned suffix). Bases lose their suffix
    # (None) and compact to dense cluster indices (cluster 2 -> 0, cluster 5 ->
    # 1); alternatives are numbered in genomic order, so node 200 (nearer) -> _1
    # and node 300 (farther) -> _2.
    by_node = {r.nodes[0]: (r.cluster_index, r.isoform_suffix) for r in rows}
    assert by_node == {
        '50': (0, None),
        '100': (1, None),
        '200': (1, 1),
        '300': (1, 2),
    }


def test__label_base_isoforms():
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})(), type('I',(),{'cluster_index':0,'isoform_suffix':1,'label':'Y'})()])) == (['BASE', 'Y'])
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})()])) == (['X'])


def test_alt_splice_log_buffer():
    import sapphyre.utils.alt_splice_cluster as asc
    asc._dbg_lines = None
    asc._log("dropped %d", 1)
    assert asc.take_alt_splice_log() == []
    asc._dbg_lines = []
    asc._log("kept %d", 2)
    asc._dbg_taken.extend(asc._dbg_lines)
    asc._dbg_lines = None
    assert asc.take_alt_splice_log() == ["kept 2"]
    assert asc.take_alt_splice_log() == []


def test_host_rejections_need_debug_3():
    import sapphyre.utils.alt_splice_cluster as asc
    for level, want in ((2, ["kept"]), (3, ["kept", "host 1"])):
        asc.enable_alt_splice_debug(level)
        asc._dbg_lines = []
        asc._log("kept")
        asc._log_host("host %d", 1)
        assert asc._dbg_lines == want
    asc.enable_alt_splice_debug(0)
    asc._dbg_lines = None


def test__final_host():
    from sapphyre.utils.alt_splice_cluster import _final_host
    assert _final_host(0, {}) == 0
    assert _final_host(0, {0: 1, 1: 2}) == 2
    assert _final_host(3, {0: 1, 1: 2}) == 3
    # A leftover two-way link stops instead of looping.
    assert _final_host(0, {0: 1, 1: 0}) == 1


def test__reparent_kept_isoforms_chain():
    from sapphyre.utils.alt_splice_cluster import _chain_anchors, _final_host, _reparent_kept_isoforms
    from sapphyre.utils.directional_cluster.core import IsoformRow

    def row(ci, suf, nodes, label=""):
        return IsoformRow(gene="g", cluster_index=ci, isoform_suffix=suf, count=len(nodes),
                          coverage=0.5, ambiguous_positions=0, ambiguous_fraction=0.0,
                          nodes=nodes, label=label)

    def rec(cols):
        return type("R", (), {"seq_data_coords": set(cols)})()

    # Cluster 0 joined host 1, then host 1 (with its alternative row) joined host 2.
    chain = {0: 1, 1: 2}
    final = {c: _final_host(c, chain) for c in chain}
    rows = [row(0, None, ["10"]), row(1, None, ["20"]), row(1, 1, ["21"], "N-terminal"),
            row(2, None, ["30"])]
    node_to_rec = {"10": rec(range(0, 10)), "20": rec(range(10, 20)), "21": rec(range(10, 20)),
                   "30": rec(range(20, 40))}
    # each hop's host exons, composed along the chain as cluster_ids does
    anchors = {c: _chain_anchors(c, chain, {0: {"20"}, 1: {"30"}}) for c in chain}
    out = _reparent_kept_isoforms(rows, final, anchors, {}, node_to_rec,
                                  frozenset(range(40)), 40, {2: 0}, "g")
    assert sorted((r.cluster_index, r.isoform_suffix or 0) for r in out) == [(2, 0), (2, 1), (2, 2), (2, 3)]
    # cluster 0's row reaches host 2 with both hops' anchors, not only host 1's
    assert sorted(r.nodes for r in out if r.source_cluster == 0) == [["10", "20", "30"]]


def test__chain_anchors():
    from sapphyre.utils.alt_splice_cluster import _chain_anchors
    assert _chain_anchors(0, {0: 1, 1: 2}, {0: {"b"}, 1: {"c"}}) == {"b", "c"}
    assert _chain_anchors(1, {0: 1, 1: 2}, {0: {"b"}, 1: {"c"}}) == {"c"}
    assert _chain_anchors(0, {0: 1, 1: 0}, {0: {"b"}, 1: {"a"}}) == {"a", "b"}


def test__nearest_pair():
    import random
    from sapphyre.utils.alt_splice_cluster import _nearest_pair
    rnd = random.Random(1)
    for _ in range(300):
        xs, ys = ([rnd.randrange(40) for _ in range(rnd.randint(1, 6))] for _ in range(2))
        # the plain search over every pair, ties included
        assert _nearest_pair(sorted(xs), sorted(ys)) == min((abs(x - y), x, y) for x in xs for y in ys)


def test__breaks_order():
    from sapphyre.utils.alt_splice_cluster import _breaks_order
    rec = lambda lo, hi, g, st="-": type("R", (), {"min_data_col": lo, "max_data_col": hi, "genomic_start": g,
                                                   "strand": st, "parent": "c"})()
    # Bitter 344_4: an exon 215 kb past the last exons of the gene its host was absorbed into (minus strand)
    last = [rec(2726, 2819, 12961038), rec(2760, 2932, 12957819)]
    assert _breaks_order([rec(879, 2512, 12742173)], last)
    assert not _breaks_order([rec(1204, 2497, 12968700)], last)
    # the reverse: an end that lies before the exons gained at the start
    assert _breaks_order([rec(900, 1200, 500, "+")], [rec(0, 300, 900, "+")])
    assert not _breaks_order([rec(900, 1200, 900, "+")], [rec(0, 300, 500, "+")])
    # one exon inside the other's columns, or on another strand, says nothing
    assert not _breaks_order([rec(100, 200, 900, "+")], [rec(0, 300, 500, "+")])
    assert not _breaks_order([rec(879, 2512, 100, "+")], last)


def test__reparent_alt_isoforms_keeps_the_alternative_s_end():
    from sapphyre.utils.alt_splice_cluster import _reparent_alt_isoforms, _retype_extended
    from sapphyre.utils.directional_cluster.core import IsoformRow

    rec = lambda g: type("R", (), {"seq_data_coords": {g}, "genomic_start": g, "strand": "+"})()
    row = lambda ci, suf, nodes, label: IsoformRow(
        gene="g", cluster_index=ci, isoform_suffix=suf, count=len(nodes), coverage=0.5,
        ambiguous_positions=0, ambiguous_fraction=0.0, nodes=nodes, label=label, source_cluster=ci)
    node_to_rec = {n: rec(int(n)) for n in ("100", "200", "300", "400")}
    # a C-terminal alt of host 1 (its own last exon 400); host 1 was absorbed into host 2
    alt = row(1, 1, ["300", "400"], "C-terminal")
    moved = _reparent_alt_isoforms([alt], {1: 2}, {1: {"100", "200"}}, node_to_rec,
                                   frozenset(range(500)), 40, {2: 0}, "g")
    assert [(r.cluster_index, r.label) for r in moved] == [(2, "C-terminal")]  # not forced to N-terminal
    # typed against host 2's BASE in genome order: its own exon 400 lies past the shared 100-300
    rows = [row(2, None, ["100", "200", "300"], "BASE"), row(2, 1, ["100", "250"], "N-terminal"), *moved]
    moved[0].label = "N-terminal"
    _retype_extended(rows, {2}, {**node_to_rec, "250": rec(250)}, rows=moved)
    assert [r.label for r in rows] == ["BASE", "N-terminal", "C-terminal"]  # only the moved row is retyped


def _rec(node, cols, start=None):
    cols = set(cols)
    return type("R", (), {"node": node, "seq_data_coords": cols, "parent": "s", "strand": "+",
                          "genomic_start": 3 * min(cols) if start is None else start,
                          "min_data_col": min(cols), "max_data_col": max(cols)})()


def test__base_extension():
    from sapphyre.utils.alt_splice_cluster import _base_extension
    host = [_rec("h1", range(0, 50)), _rec("h2", range(50, 100))]
    cand = {"recs": [_rec("c1", range(50, 100)), _rec("c2", range(100, 150))]}
    # Alternative end: c1 replaces h2, c2 lies past the host and is owed to its BASE.
    assert [r.node for r in _base_extension(cand, host, [host[1]], "C")] == ["c2"]
    # Completion: every candidate record extends the host.
    comp = {"recs": [_rec("c3", range(100, 150))]}
    assert [r.node for r in _base_extension(comp, host, [], "C")] == ["c3"]
    # An alternative start with nothing before the host gives no extension.
    start = {"recs": [_rec("c4", range(0, 50))]}
    assert _base_extension(start, host, [host[0]], "N") == []


def test__extend_rows():
    from sapphyre.utils.alt_splice_cluster import _extend_rows
    from sapphyre.utils.directional_cluster.core import IsoformRow

    def row(suf, nodes, label=""):
        return IsoformRow(gene="g", cluster_index=0, isoform_suffix=suf, count=len(nodes),
                          coverage=0.5, ambiguous_positions=0, ambiguous_fraction=0.0,
                          nodes=list(nodes), label=label)

    recs = {"h1": _rec("h1", range(0, 50)), "h2": _rec("h2", range(50, 100)),
            "m1": _rec("m1", range(0, 50)), "c1": _rec("c1", range(50, 100)),
            "c2": _rec("c2", range(100, 150)), "e2": _rec("e2", range(100, 150))}
    rows = [row(None, ["h1", "h2"]), row(1, ["m1", "h2"], "IMX"),
            row(2, ["h1", "c1", "c2"], "C-terminal"), row(3, ["h1", "h2", "e2"], "C-terminal")]
    out = _extend_rows(rows, {0: [("C", [recs["c2"]], [frozenset({"h1", "m1"})], False)]}, {}, [], recs, frozenset(range(150)), 150)
    by = {r.isoform_suffix: sorted(r.nodes) for r in out}
    assert by[None] == ["c2", "h1", "h2"]          # BASE gets the shared 3' exon
    assert by[1] == ["c2", "h2", "m1"]             # so does its IMX variant, m1 being h1's slot-mate
    assert by[2] == ["c1", "c2", "h1"]             # the alternative already has it
    assert by[3] == ["e2", "h1", "h2"]             # a same-end alternative keeps its own end
    # A completion row equal to the extended BASE is dropped.
    rows = [row(None, ["h1", "h2"]), row(1, ["c2", "h1", "h2"], "N-terminal")]
    out = _extend_rows(rows, {0: [("C", [recs["c2"]], [frozenset({"h1"}), frozenset({"h2"})], True)]}, {}, [], recs, frozenset(range(150)), 150)
    assert [(r.isoform_suffix, r.nodes) for r in out] == [(None, ["c2", "h1", "h2"])]
    # A completion after a same-end alternative's own exon extends that row, not the BASE (Dmel sdscam 50).
    rows = [row(None, ["h1", "h2"]), row(1, ["h1", "e2"], "C-terminal")]
    recs["e2"] = _rec("e2", range(50, 100))
    out = _extend_rows(rows, {0: [("C", [recs["c2"]], [frozenset({"h1"}), frozenset({"e2"})], True)]}, {}, [], recs, frozenset(range(150)), 150)
    assert {r.isoform_suffix: sorted(r.nodes) for r in out} == {None: ["h1", "h2"], 1: ["c2", "e2", "h1"]}


def test__reparent_kept_isoforms_base_label():
    from sapphyre.utils.alt_splice_cluster import _reparent_kept_isoforms
    from sapphyre.utils.directional_cluster.core import IsoformRow
    rec = lambda cols: type("R", (), {"seq_data_coords": set(cols)})()
    row = IsoformRow(gene="g", cluster_index=0, isoform_suffix=None, count=1, coverage=0.5,
                     ambiguous_positions=0, ambiguous_fraction=0.0, nodes=["10"], label="BASE")
    out = _reparent_kept_isoforms([row], {0: 1}, {0: {"20"}}, {}, {"10": rec(range(50, 60)), "20": rec(range(0, 10))},
                                  frozenset(range(60)), 60, {}, "g", {0: "C"})
    # The absorbed cluster's own BASE becomes the host's C-terminal alternative.
    assert [(r.cluster_index, r.label) for r in out] == [(1, "C-terminal")]


def test__extend_rows_skips_only_the_nested_piece():
    # GT1 41 shape: the completion brings a new exon and a piece inside the host's first exon
    from sapphyre.utils.alt_splice_cluster import _extend_rows
    from sapphyre.utils.directional_cluster.core import IsoformRow
    recs = {"h1": _rec("h1", range(269, 405)), "h2": _rec("h2", range(405, 499)),
            "c1": _rec("c1", range(96, 268)), "c2": _rec("c2", range(324, 359))}
    base = IsoformRow(gene="g", cluster_index=0, isoform_suffix=None, count=2, coverage=0.4,
                      ambiguous_positions=0, ambiguous_fraction=0.0, nodes=["h1", "h2"])
    copy = IsoformRow(gene="g", cluster_index=0, isoform_suffix=1, count=3, coverage=0.8,
                      ambiguous_positions=0, ambiguous_fraction=0.0, nodes=["c1", "h1", "h2"], label="N-terminal")
    out = _extend_rows([base, copy], {0: [("N", [recs["c1"], recs["c2"]], [frozenset({"h1"}), frozenset({"h2"})], True)]},
                       {}, [], recs, frozenset(range(500)), 500)
    assert [(r.isoform_suffix, sorted(r.nodes)) for r in out] == [(None, ["c1", "h1", "h2"])]


def test__retype_extended():
    from sapphyre.utils.alt_splice_cluster import _retype_extended
    from sapphyre.utils.directional_cluster.core import IsoformRow
    rec = lambda g: type("R", (), {"genomic_start": g, "strand": "+"})()
    recs = {"a": rec(100), "b": rec(200), "b2": rec(250), "c": rec(300), "z": rec(50)}

    def row(suf, nodes, label):
        return IsoformRow(gene="g", cluster_index=0, isoform_suffix=suf, count=len(nodes), coverage=0.5,
                          ambiguous_positions=0, ambiguous_fraction=0.0, nodes=nodes, label=label)
    rows = [row(None, ["a", "b", "c"], "BASE"), row(1, ["a", "b2", "c"], "N-terminal"),
            row(2, ["z", "b", "c"], "IMX"), row(3, ["a", "b2", "c"], "N-terminal")]
    _retype_extended(rows, {0}, recs)
    # Belonocnema 17a shape: swapped exon between shared ones is internal; an upstream own exon is N-terminal.
    assert [r.label for r in rows] == ["BASE", "IMX", "N-terminal", "IMX"]
    rows = [row(None, ["a", "b", "c"], "BASE"), row(1, ["a", "b2", "c"], "N-terminal")]
    _retype_extended(rows, set(), recs)
    assert rows[1].label == "N-terminal"           # hosts without an extension are left alone


def test__extend_rows_leaves_out_an_end_behind_the_rows_own_alternative():
    # GR 5A shape: a shared first exon, then two arrays of a middle and a last exon; both last exons complete the host
    from sapphyre.utils.alt_splice_cluster import _extend_rows
    from sapphyre.utils.directional_cluster.core import IsoformRow
    recs = {"f": _rec("f", range(0, 50), 1000), "m1": _rec("m1", range(50, 200), 2000), "l1": _rec("l1", range(200, 250), 3000),
            "m2": _rec("m2", range(50, 200), 4000), "l2": _rec("l2", range(200, 250), 5000)}

    def rows():
        return [IsoformRow(gene="g", cluster_index=0, isoform_suffix=suf, count=2, coverage=0.8, ambiguous_positions=0,
                           ambiguous_fraction=0.0, nodes=nodes, label=label)
                for suf, nodes, label in ((None, ["f", "m1"], ""), (1, ["f", "m2"], "C-terminal"))]

    slots = [frozenset({"f"}), frozenset({"m1", "m2"})]
    ends = [("C", [recs[n]], slots, True) for n in ("l1", "l2")]
    out = _extend_rows(rows(), {0: ends}, {}, [], recs, frozenset(range(250)), 250)
    assert [sorted(r.nodes) for r in out] == [["f", "l1", "m1"], ["f", "l2", "m2"]]
    # with only the first array's end to give, the second array's row stays short
    out = _extend_rows(rows(), {0: ends[:1]}, {}, [], recs, frozenset(range(250)), 250)
    assert [sorted(r.nodes) for r in out] == [["f", "l1", "m1"], ["f", "m2"]]


def test__extend_rows_adds_a_mostly_new_overlapping_exon():
    # Episyrphus spt16: the completion's first exon shares 20 of its 44 columns with the BASE's first exon
    from sapphyre.utils.alt_splice_cluster import _extend_rows
    from sapphyre.utils.directional_cluster.core import IsoformRow
    recs = {"e1": _rec("e1", range(0, 44)), "e2": _rec("e2", range(24, 59)), "e3": _rec("e3", range(59, 110))}
    base = IsoformRow(gene="g", cluster_index=0, isoform_suffix=None, count=2, coverage=0.5,
                      ambiguous_positions=0, ambiguous_fraction=0.0, nodes=["e2", "e3"])
    out = _extend_rows([base], {0: [("N", [recs["e1"]], [frozenset({"e2"}), frozenset({"e3"})], True)]},
                       {}, [], recs, frozenset(range(110)), 110)
    assert sorted(out[0].nodes) == ["e1", "e2", "e3"]


def test_ref_end_cuts_ignore_insert_columns():
    plain = _ref_end_cuts(set(range(100)))
    # 50 hit-only insert columns after reference column 39 shift raw indices, not ranks
    padded = _ref_end_cuts(set(range(40)) | set(range(90, 150)))
    assert plain == (9, 90)
    assert padded == (9, 140)  # the same reference position (rank 90)


def test_folded_cluster_keeps_its_module_variants(monkeypatch):
    import sapphyre.utils.alt_splice_cluster as asc
    import sapphyre.utils.directional_cluster as dc
    monkeypatch.setattr(dc, "cluster_ids", asc.cluster_ids)
    width = 120
    # a partial copy with alternative exon-2 variants 11 / 12, then a complete copy downstream
    layout = [("NODE_10", 0, 30, 1000), ("NODE_11", 30, 60, 2000), ("NODE_12", 30, 60, 2500),
              ("NODE_20", 0, 30, 10000), ("NODE_21", 30, 60, 11000), ("NODE_22", 60, 120, 12000)]
    cands, gff = [], {}
    for node, lo, hi, gpos in layout:
        cands.append((f"g1|ref|taxA|{node}|1|1", 1, "-" * lo + "A" * (hi - lo) + "-" * (width - hi)))
        gff[node.removeprefix("NODE_")] = ("chr1", gpos, "+")
    res, _, csv = dc.cluster_gene("g1", cands, gff, frozenset(range(width)), width, width, output_csv=True)
    in_csv = {"NODE_" + n for row in csv for n in row.split(",")[5].split("; ")}
    assert in_csv <= set().union(*(c.node_set for c in res))
    folded = next(c for c in res if "NODE_12" in c.node_set)
    assert [m.role for m in folded.members if m.rec.node == "NODE_12"] == ["module"]


def test__term_eval_rejects_a_candidate_holding_an_inner_kept_exon():
    from sapphyre.utils import alt_splice_cluster as asc
    from sapphyre.utils.directional_cluster.core import quick_rec

    def rec(node, cols, g):
        seq = "".join("A" if i in cols else "-" for i in range(300))
        return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, seq, min(cols), max(cols) + 1, g, "chr")

    # host copy Y: a head, an inner exon reaching past the cut, a last exon
    host = [rec("61", set(range(50, 91)), 3000), rec("62", set(range(100, 201)), 3500),
            rec("63", set(range(210, 291)), 5000)]
    # candidate copy X ends inside h2: its c2 is h2's front, a second copy of that exon
    c1, c2 = rec("51", set(range(10, 61)), 1000), rec("52", set(range(110, 151)), 1500)
    cand = {"source": "cluster", "cluster_idx": 5, "recs": [c1, c2], "nodes": {c1.node, c2.node},
            "cols": c1.seq_data_coords | c2.seq_data_coords, "ids": set(c1.ids) | set(c2.ids),
            "cov": 0.3, "strand": "+", "parent": "chr"}
    cand["span"] = min(cand["cols"]), max(cand["cols"])
    ok, why = asc._term_eval(cand, asc.HostPlace(0, host, "+", asc.ResidueScale(range(300))), 0.9, 0, "N", frozenset(range(300)), 230, [], {}, None, (), 10**6)
    assert not ok and why == "candidate has its own NODE_62 (NODE_52)"


def test__ext_crossing_blocks_a_junction_past_a_sibling_alternative():
    from sapphyre.utils import alt_splice_cluster as asc
    from sapphyre.utils.directional_cluster.core import quick_rec

    def rec(node, cols, g):
        seq = "".join("A" if i in cols else "-" for i in range(300))
        return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, seq, min(cols), max(cols) + 1, g, "chr")

    ext = rec("1", set(range(0, 50)), 1000)          # candidate's first exon, owed to the BASE
    own = rec("2", set(range(50, 150)), 1500)        # candidate's next exon: replaces the host's first
    whole = rec("3", set(range(5, 149)), 3000)       # a sibling alternative covering both sides of the junction
    host = [rec("4", set(range(60, 111)), 5000), rec("5", set(range(150, 201)), 6000)]
    # a skipped alternative exon between the two is an ordinary array
    assert asc._ext_crossing([ext], host, "N", [own]) is None
    assert asc._ext_crossing([ext], host, "N", [own, whole]) is whole
    # past the host exon it is not between them
    late = rec("6", set(range(5, 149)), 5500)
    assert asc._ext_crossing([ext], host, "N", [late]) is None


def test__link_allowed():
    from sapphyre.utils.alt_splice_cluster import _link_allowed
    # within the bp limit: always, even across another gene's exon
    assert _link_allowed(40_000, 50_000, 0, 40_000, 40_000, [20_000])
    # past it: only across an empty gap and near the host's own exons
    assert _link_allowed(120_000, 50_000, 0, 120_000, 300_000, [150_000])
    assert not _link_allowed(120_000, 50_000, 0, 120_000, 300_000, [60_000])
    assert not _link_allowed(120_000, 50_000, 0, 120_000, 600_000, [])


def _end_case(change, end_at=(9000, 9500), codon="GGA"):
    """A host whose last two exons (columns 60-140) recur past its end, their DNA changed by ``change``."""
    from sapphyre.utils import alt_splice_cluster as asc
    from sapphyre.utils.directional_cluster.core import quick_rec

    def rec(node, lo, hi, g):
        return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, "-" * lo + "G" * (hi - lo) + "-" * (140 - hi), lo, hi, g, "chr")

    host = [rec("1", 0, 60, 1000), rec("2", 60, 100, 4000), rec("3", 100, 140, 7000)]
    ends = [rec("4", 60, 100, end_at[0]), rec("5", 100, 140, end_at[1])]
    dna = {r.node: "".join(change(i) if r in ends else codon for i in range(r.min_data_col, r.max_data_col + 1))
           for r in host + ends}
    ctx = {r.node: (list(range(r.min_data_col, r.max_data_col + 1)), dna[r.node], None) for r in host + ends}
    cand = {"source": "cluster", "recs": ends, "cov": 0.5 * 80 / 140, "strand": "+", "span": (60, 139)}
    place = asc.HostPlace(0, host, "+", asc.ResidueScale(range(140)))
    asc.set_read_through_context(ctx, None)
    try:
        return asc._is_kept_end(cand, place, host[1:], end_at[0] - 7000, frozenset(range(140)))
    finally:
        asc.set_read_through_context(None, None)


def test__is_kept_end_takes_an_end_changed_at_silent_sites():
    assert _end_case(lambda i: "GGC" if i % 8 == 0 else "GGA")


def test__is_kept_end_refuses_leftovers_of_a_copy():
    # protein changes as fast as silent ones, a stop codon, no change at all
    assert not _end_case(lambda i: "GGC" if i % 16 == 0 else "GCA" if i % 8 == 0 else "GAA" if i % 8 == 4 else "GGA")
    assert not _end_case(lambda i: "TGA" if i == 90 else "GGC" if i % 8 == 0 else "GGA")
    assert not _end_case(lambda i: "GGA")


def test__is_kept_end_refuses_an_end_farther_or_longer_than_the_host():
    silent = lambda i: "GGC" if i % 8 == 0 else "GGA"
    assert not _end_case(silent, end_at=(14000, 14500))
    assert not _end_case(silent, end_at=(9000, 16000))   # other copies lie inside it
