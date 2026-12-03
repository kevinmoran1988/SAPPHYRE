"""Auto-generated unit tests for sapphyre/utils/directional_cluster/emit.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.directional_cluster.emit import _compute_ambiguity


def test__compute_ambiguity():
    assert (_compute_ambiguity([type('M',(),{'rec':type('R',(),{'seq':'AAA'})()})(), type('M',(),{'rec':type('R',(),{'seq':'AAB'})()})()], {0,1,2})) == ((1, 0.3333333333333333))
    assert (_compute_ambiguity([], set())) == ((0, 0.0))


from sapphyre.utils.directional_cluster.core import ClusterMember, ClusterRec
from sapphyre.utils.directional_cluster.emit import _claim_spanned_members


def _member(node, cols, gstart, slot=None):
    rec = ClusterRec(f"AA1|r|t|{node}|1|1", node, "", min(cols), max(cols), gstart, "NT_033778.4", set(cols), "+")
    return ClusterMember(rec, "module" if slot is not None else "extending", slot)


def test_exons_inside_a_long_alternative_join_its_partner_in_the_slot():
    # Drosophila straw: one long last exon of isoform D (43048) against isoform A/F's three last exons
    m = {n: _member(n, c, g, s) for n, c, g, s in [
        ("43034", range(12, 299), 5435707, None),
        ("43037", range(296, 400), 5439566, None),
        ("43038", range(499, 621), 5440863, 0),
        ("43042", range(624, 724), 5446546, None),
        ("43043", range(721, 751), 5446827, None),
        ("43048", range(501, 749), 5453567, 0),
    ]}
    _claim_spanned_members(list(m.values()))
    assert {n: x.module_slot for n, x in m.items()} == {
        "43034": None, "43037": None, "43038": 0, "43042": 0, "43043": 0, "43048": 0}


def test_a_member_outside_the_pair_on_the_genome_stays_out_of_the_slot():
    m = {n: _member(n, c, g, s) for n, c, g, s in [
        ("a", range(499, 621), 1000, 0),
        ("b", range(624, 724), 9000, None),   # inside c's columns but past c on the genome
        ("c", range(501, 749), 5000, 0),
    ]}
    _claim_spanned_members(list(m.values()))
    assert m["b"].module_slot is None


def _strand_rows(layout, frame, via_walk):
    import random
    from sapphyre.utils.directional_cluster.core import quick_rec
    from sapphyre.utils.directional_cluster.emit import finalize_cluster
    from sapphyre.utils.directional_cluster.loop import cluster_ids
    width = 200
    rng = random.Random(7)
    ref = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(width))
    recs = {}
    for name, (node, lo, hi, gpos, slot) in layout.items():
        seq = "".join(ref[c] if lo <= c < hi else "-" for c in range(width))
        recs[name] = (quick_rec(f"G|t|x|NODE_{node}|{frame}", frame, seq, lo, hi,
                                gpos if frame > 0 else 5000 - gpos, "chr1"), slot)
    if via_walk:
        res, _, _ = cluster_ids("G", [r for r, _ in recs.values()], 200, 100,
                                set(range(width)), width, output_csv=True)
    else:
        res = []
        members = [ClusterMember(r, "extending" if s is None else "module", s) for r, s in recs.values()]
        finalize_cluster(0, members, set(range(width)), res, set(), 0.5, width, "G")
    name_of = {r.node.replace("NODE_", ""): k for k, (r, _) in recs.items()}
    return sorted((row.index_string(), row.label, tuple(sorted(name_of[n] for n in row.nodes)))
                  for cr in res for row in cr.isoform_rows)


def test_minus_strand_isoform_rows_mirror_plus():
    # alternative exons a1/a2 and bX/b1/b2 between constitutive cup and cdn; tandem copies interleave
    s1 = {"cup": (1, 0, 30, 500, None), "a1": (2, 40, 80, 1000, 0), "a2": (3, 40, 80, 1380, 0),
          "bX": (4, 100, 140, 1200, 1), "b1": (5, 100, 140, 1600, 1), "b2": (6, 100, 140, 1800, 1),
          "cdn": (7, 160, 200, 2500, None)}
    s2 = {"cup": (1, 0, 30, 500, None), "a1": (2, 40, 80, 1000, 0), "a2": (3, 40, 80, 1800, 0),
          "b1": (4, 100, 140, 1200, 1), "b2": (5, 100, 140, 1300, 1), "cdn": (6, 160, 200, 2500, None)}
    for layout, via_walk in ((s1, True), (s2, False)):
        assert _strand_rows(layout, 1, via_walk) == _strand_rows(layout, -1, via_walk)


def test_base_copy_keeps_its_row_without_the_first_slot():
    # three tandem copies on '-'; the most complete one (1012-1015) has no exon in the first slot
    from sapphyre.utils.directional_cluster import cluster_gene
    width = 900
    spec = [(1003, 40, 99, 897700), (1004, 112, 169, 897600), (1005, 172, 219, 897500),
            (1006, 220, 279, 897400), (1007, 280, 339, 897300), (1008, 112, 169, 895700),
            (1009, 222, 279, 895600), (1010, 280, 339, 895500), (1011, 342, 387, 895400),
            (1012, 170, 219, 891300), (1013, 222, 267, 891200), (1014, 280, 327, 891100),
            (1015, 340, 397, 891000), (1016, 400, 479, 888400)]
    cands, gff = [], {}
    for node, a, b, gpos in spec:
        cands.append((f"G|tax|tax|NODE_{node}|-1", -1, "-" * a + "A" * (b - a + 1) + "-" * (width - b - 1)))
        gff[str(node)] = ("c1", gpos, "-")
    res, _, _ = cluster_gene("G", cands, gff, set(range(width)), 480, width, output_csv=True)
    for cr in res:
        in_rows = set().union(*(r.nodes for r in cr.isoform_rows))
        assert {m.rec.node.replace("NODE_", "") for m in cr.members} <= in_rows


def test_module_slot_stands_with_the_partner_a_container_reads_through(monkeypatch):
    import sapphyre.utils.directional_cluster.emit as emit
    a = _member("a", range(100, 132), 5000, slot=0)
    b = _member("b", range(100, 133), 6000, slot=0)
    host = _member("host", range(90, 136), 7000)
    monkeypatch.setattr(emit, "_retained_intron", lambda c, r, *_: c is host.rec and r is b.rec)
    kept, _ = emit._evict_subset_fragments([a, b, host], None, ref_columns=None)
    assert a in kept and b in kept
    a.module_slot = None
    kept, _ = emit._evict_subset_fragments([a, b, host], None, ref_columns=None)
    assert a not in kept


def test_whole_gene_tandem_copies_give_one_row_per_copy():
    # Hylyphantes graminicola mDscam locus 21: shared first exon, two tandem copies of the gene body, shared C-terminal
    # exon (RNA: first exon splices into either copy, both copies splice into the C-terminus, no copy-to-copy read).
    # Each copy is longer than the gap between them, so the far exons of copy X lie nearer copy Y's anchor exon;
    # rows must still pick every slot from one copy (no X/Y staircase hybrids).
    layout = {"s": (1, 0, 29, 500, None), "c": (12, 180, 200, 1300, None)}
    for k in range(5):
        layout[f"x{k}"] = (2 + k, 30 + 30 * k, 59 + 30 * k, 1000 + 20 * k, k)
        layout[f"y{k}"] = (7 + k, 30 + 30 * k, 59 + 30 * k, 1113 + 15 * k, k)
    rows = _strand_rows(layout, 1, False)
    assert sorted(r[2] for r in rows) == [
        ("c", "s", "x0", "x1", "x2", "x3", "x4"), ("c", "s", "y0", "y1", "y2", "y3", "y4")]
    # which copy is BASE follows genomic order (lowest start), not reading order, so compare contents only
    assert sorted(r[2] for r in _strand_rows(layout, -1, False)) == sorted(r[2] for r in rows)
