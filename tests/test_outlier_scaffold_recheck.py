"""Pass 2's deferred joins and outlier/scaffold_recheck.py."""

import numpy as np

import sapphyre.outlier.genome_resolve  # noqa: F401  (directional_cluster before alt_splice_cluster)
import sapphyre.utils.alt_splice_cluster as asc
from sapphyre.outlier.scaffold_recheck import OWN_BITS, _phase_matched, _profile, own_scaffold_bits
from sapphyre.utils.directional_cluster.core import quick_rec


def _rec(node, cols, g):
    seq = "".join("A" if i in cols else "-" for i in range(300))
    return quick_rec(f"x|g|t|NODE_{node}|1|1", 1, seq, min(cols), max(cols) + 1, g, "chr")


def _judge():
    host = [_rec("10", set(range(0, 180)), 1_000_000), _rec("11", set(range(180, 210)), 1_010_000)]
    c = _rec("50", set(range(180)), 900_000)
    cand = {"source": "cluster", "cluster_idx": 5, "recs": [c], "nodes": {c.node}, "cols": set(c.seq_data_coords),
            "ids": set(c.ids), "cov": 0.5, "strand": "+", "parent": "chr"}
    return asc._term_eval(cand, host, 0.9, 0, "N", frozenset(range(300)), 230, [], {}, None, (), 10**6)


def test_a_join_refused_for_the_kept_share_alone_is_deferred_then_allowed_when_approved():
    asc.set_approved_joins(())
    ok, why = _judge()
    assert not ok and "kept share" in why
    ((cand, kept, gap, share),) = asc.take_deferred_joins()
    assert (cand, kept, gap) == ("50", "11", 110_000) and share < 0.20
    asc.set_approved_joins([(cand, kept)])
    try:
        ok, _ = _judge()
        assert ok and asc.take_deferred_joins() == []
    finally:
        asc.set_approved_joins(())


_SCAFFOLD = "TYFVILLQFNPSWDTHKMECRYWGLA"
_CODON = dict(zip("ACDEFGHIKLMNPQRSTVWY", "GCA TGC GAC GAA TTC GGA CAC ATC AAA CTC ATG AAC CCA CAA CGA TCA ACA GTC TGG TAC".split()))
_EXON = "".join(_CODON[c] for c in _SCAFFOLD)


def test_an_own_scaffold_is_seen_only_where_there_is_one():
    prof = _profile([_SCAFFOLD] * 5, 0)
    lead, tail = "ACATTA" * 30 + "T" * 18 + "CAG", "TAA" + "ACATTA" * 30
    assert own_scaffold_bits(lead + _EXON + tail, prof) >= OWN_BITS
    assert own_scaffold_bits(lead + "ACATTA" * 13 + tail, prof) < OWN_BITS
    assert own_scaffold_bits("", prof) == 0.0 and own_scaffold_bits(lead, np.zeros((0, 22))) == 0.0


class _Genome:
    """Donor after 1,000, acceptor before 2,000."""
    def fetch(self, contig, a, b):
        s = {p: c for p, c in zip(range(1001, 1017), "GTAAGTATTTTTTTTT")}
        s.update(zip(range(1984, 2000), "TTTTTTTTTTTTTCAG"))
        return "".join(s.get(p, "A") for p in range(a, b + 1))


def test_the_junction_must_be_in_phase():
    b = (list(range(100, 130)), "GCT" * 30, ("chr", 2000, 2089, "+"))
    assert _phase_matched((list(range(100)), "GCT" * 100, ("chr", 701, 1000, "+")), b, _Genome())
    assert not _phase_matched((list(range(100)), "GCT" * 100 + "G", ("chr", 700, 1000, "+")), b, _Genome())
