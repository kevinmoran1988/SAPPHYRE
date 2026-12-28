"""Read-through tests for sapphyre/utils/read_through.py and its use in Pass 2's kept share."""

from sapphyre.utils.read_through import acceptor_score, donor_score, read_through


class _Genome:
    """Pyrimidines and a CAG just before 1,010,000, A elsewhere."""
    def fetch(self, contig, a, b):
        s = ["A"] * (b - a + 1)
        for p in range(a, b + 1):
            if 1_009_984 <= p <= 1_009_996:
                s[p - a] = "T"
        for p, c in ((1_009_997, "C"), (1_009_998, "A"), (1_009_999, "G")):
            if a <= p <= b:
                s[p - a] = c
        return "".join(s)


def _recs(donor="GTAAGT"):
    # a: 180 coding codons, one more, then a donor and 9 codons of intron on b's first columns
    a_nt = "GCT" * 180 + "GCG" + (donor + "ATTTAAATTTTCATTTAAATTTTT")[:27]
    a = (list(range(190)), a_nt, ("chr", 900_000, 900_000 + len(a_nt) - 1, "+"))
    b = (list(range(180, 230)), "GCT" * 50, ("chr", 1_010_000, 1_010_149, "+"))
    return a, b


def test_site_scores_follow_the_engine_tables():
    assert donor_score("TTTGCGGTAAGTAT", 6) == 10.0
    assert donor_score("AAAAAAGTCCCCAA", 6) < 4
    assert acceptor_score("TTTTTTTTTTTTTCAGATA", 15) >= 0


def test_read_through_past_a_scored_donor_is_found():
    a, b = _recs()
    tail, head = read_through(a, b, _Genome())
    assert tail == set(range(181, 190)) and head == set()


def test_a_weak_donor_explains_nothing():
    a, b = _recs(donor="GTCCCC")
    assert read_through(a, b, _Genome()) is None


def test_kept_share_counts_without_the_read_through():
    import sapphyre.utils.alt_splice_cluster as asc
    from sapphyre.utils.directional_cluster.core import quick_rec

    def rec(node, cols, g):
        seq = "".join("A" if i in cols else "-" for i in range(300))
        return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, seq, min(cols), max(cols) + 1, g, "chr")

    a, b = _recs()
    host = [rec("10", set(range(0, 180)), 1_000_000), rec("11", set(range(180, 230)), 1_010_000)]
    c = rec("50", set(range(190)), 900_000)
    cand = {"source": "cluster", "cluster_idx": 5, "recs": [c], "nodes": {c.node}, "cols": set(c.seq_data_coords),
            "ids": set(c.ids), "cov": 0.5, "strand": "+", "parent": "chr"}
    cand["span"] = min(cand["cols"]), max(cand["cols"])

    def judge():
        return asc._term_eval(cand, asc.HostPlace(0, host, "+", asc.ResidueScale(range(300))), 0.9, 0, "N", frozenset(range(300)), 230, [], {}, None, (), 10**6)

    ok, why = judge()
    assert not ok and "kept share 0.17" in why
    asc.set_read_through_context({"NODE_50": a, "NODE_11": b, "NODE_10": (list(range(180)), "GCT" * 180, ("chr", 1_000_000, 1_000_539, "+"))}, _Genome())
    try:
        ok, det = judge()
    finally:
        asc.set_read_through_context(None, None)
    assert ok, det


def test_flanks_come_from_the_record_s_own_sides_on_both_strands():
    from sapphyre.utils.read_through import _flank

    class Genome:
        # the base at p is "G" left of 100, "C" right of 200
        def fetch(self, contig, a, b):
            return "".join("G" if p < 100 else "C" if p > 200 else "A" for p in range(a, b + 1))

    loc = lambda st: ("chr", 100, 200, st)
    assert _flank(Genome(), loc("+"), True) == "C" * 16 and _flank(Genome(), loc("+"), False) == "G" * 16
    # '-': past its end is the low side, before its start the high side, both reverse-complemented
    assert _flank(Genome(), loc("-"), True) == "C" * 16 and _flank(Genome(), loc("-"), False) == "G" * 16
