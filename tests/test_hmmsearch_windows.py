"""Auto-generated unit tests for sapphyre/hmmsearch/windows.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.hmmsearch.windows import nodes_within_range


def test_nodes_within_range():
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 's1', 20, 90)) == ([2, 3])
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 's1', 0, 5)) == ([])
    assert (nodes_within_range({'s1':[(10,1),(50,2),(90,3)]}, 'sX', 0, 100)) == ([])


def test__rank_loci():
    from types import SimpleNamespace as H
    from sapphyre.hmmsearch.windows import _rank_loci

    weak = lambda score: [H(score=score, evalue=1e-6)]
    strong = [H(score=50, evalue=1e-30)]
    three = [H(score=5, evalue=1e-3)] * 3
    loci = [("a", 0, 0, weak(10), {"+"}), ("b", 0, 0, weak(90), {"+"}),
            ("c", 0, 0, strong, {"+"}), ("d", 0, 0, three, {"+"})]
    # Weak top locus kept; weak non-top dropped; qualifying ones follow by score.
    assert [l[0] for l in _rank_loci(loci, 5)] == ["b", "c", "d"]
    assert [l[0] for l in _rank_loci(loci, 2)] == ["b", "c"]
    assert _rank_loci([], 5) == []


def test_scaffold_neighbour_needs_the_same_scaffold():
    from sapphyre.hmmsearch.exhaustive import scaffold_neighbour
    coords = {"150": ("scafA", 0, 1, 0, 1), "200": ("scafB", 0, 1, 0, 1), "230": ("scafB", 0, 1, 0, 1)}
    assert scaffold_neighbour([150, 230], 200, 200, coords) == 230
    # node IDs run on across the scaffold end, but 150 sits on another scaffold
    assert scaffold_neighbour([150], 200, 200, coords) is None
    assert scaffold_neighbour([230], 999, 200, coords) is None  # no coordinates for the hit


def _record_end_hits(strand):
    import random
    from sapphyre.hmmsearch import exhaustive, windows
    from sapphyre_tools import bio_revcomp
    rng = random.Random(7)
    gene = "".join(rng.choice("ACGT") for _ in range(300))
    flank = "".join(rng.choice("ACGT") for _ in range(200))
    rec = flank + (gene if strand == "+" else bio_revcomp(gene))  # the gene ends on the record's last base
    length = len(rec)
    row = (201, 500, 100.0, 1, 100, 1e-30) if strand == "+" else (500, 201, 100.0, 1, 100, 1e-30)

    class Seqs:
        def get_slice(self, name, start, end):
            return rec[start:end + 1]

    meta = (rec, ("r", 0, length - 1, length, length - 1), {"r": [(0, length - 1, 1)]})
    w_out, e_out = [], []
    windows.add_new_result(False, "G", "r", [row], {}, {}, {}, Seqs(), {}, {}, set(), set(),
                           w_out, [], "{},{},{},{}", 0, {"r": meta})
    exhaustive.add_new_result(False, "G", "r", [row], Seqs(), {}, set(), set(), e_out, [],
                              "{},{},{},{}", 0, scaffold_coords={"r": ("r", 0, length - 1, length, length - 1)},
                              window_index={"r": [(0, length - 1, 1)]})
    return gene, w_out, e_out


def test_hits_ending_on_the_record_last_base_are_kept():
    for strand in ("+", "-"):
        gene, w_out, e_out = _record_end_hits(strand)
        assert [h.seq for h in w_out] == [gene] and [h.seq for h in e_out] == [gene]


_L = 2738
# windows as prepare cuts a 2738 bp scaffold (window 1494, overlap 249); element 4 is the last index
_COORDS = {"1": ("chr1", 0, 1493, _L, 1493), "2": ("chr1", 1245, 2737, _L, 1492), "3": ("chr1", 2490, 2737, _L, 247)}
_TBL_HEADER = ("# hit ID  target name         accession  query name           accession"
               "   hmm len  hmm from    hmm to   seq len  ali from    ali to  env from"
               "    env to    E-value  score  bias   PID  description of target\n")


class _Seqs:
    def __init__(self, seq):
        self.seq = seq

    def get_slice(self, name, start, end):
        return self.seq[start:end + 1]


def _rescues(monkeypatch, tmp_path, mode, strand):
    """A 160-codon ORF at 0-based [1300, 1780) that diamond hits on both windows, plus a separate
    diamond-only exon at [300, 600) on window 1; returns the scaffold spans of the rescued hits."""
    import random
    import msgspec
    from sapphyre_tools import bio_revcomp
    from sapphyre.genomic.diamond import ReporterHit
    from sapphyre.hmmsearch import exhaustive, windows
    from sapphyre.utils.hmmsearch_utils import assign_genomic_coords, build_window_index
    rng = random.Random(52)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in ("TAA", "TAG", "TGA")]
    orf = "".join(rng.choice(sense) for _ in range(160))
    flank = "".join(rng.choice("ACGT") for _ in range(_L))
    gs, ge = 1300, 1780
    seq = (flank[:gs] + (orf if strand > 0 else bio_revcomp(orf)) + flank[gs:])[:_L]

    def hit(node, lo, hi, evalue, score):
        _, w0, w1, _, _ = _COORDS[str(node)]
        qstart, qend = lo - w0 + 1, hi - w0
        hseq = seq[w0:w1 + 1][qstart - 1:qend]
        return ReporterHit(node, strand * ((qstart - 1) % 3 + 1), evalue, qstart, qend, "G", "ref1", score,
                           f"d{node}", hseq if strand > 0 else bio_revcomp(hseq))

    hits = [hit(2, gs, ge, 1e-60, 300.0), hit(1, gs, gs + (1494 - gs) // 3 * 3, 1e-20, 200.0),
            hit(1, 300, 600, 1e-20, 150.0)]

    def bath_stub(target):
        a, b = (gs + 1, ge) if strand > 0 else (ge, gs + 1)
        row = f"1 {target} - G - 160 1 160 {_L} {a} {b} {a} {b} 4.3e-114 367.0 6.5 100.00 -\n"

        def run_bath(gene, aln_file, nt_input_path, tbl_output, *_args, **_kw):
            with open(tbl_output, "w") as f:
                f.write(_TBL_HEADER + row)
        return run_bath

    out = str(tmp_path)
    if mode == "normal":
        monkeypatch.setattr(windows, "run_bath", bath_stub("chr1|0"))
        searcher = windows.Hmmsearch(False, out, out, False, 0, 0, 5, 200, False, 1,
                                     {"chr1": [(0, 1), (1245, 2), (2490, 3)]}, _COORDS, 50000, 20000, 5,
                                     _Seqs(seq), None)
    else:
        monkeypatch.setattr(exhaustive, "run_bath", bath_stub("chr1"))
        searcher = exhaustive.Hmmsearch(_Seqs(seq), False, out, out, False, 0, 0, 5, 200, False, table=1,
                                        scaffold_coords={"chr1": ("chr1", 0, _L - 1, _L, _L - 1)},
                                        window_index=build_window_index(_COORDS), node_coords=_COORDS)
    result = searcher.search("G", msgspec.json.encode(hits))
    by_gene = {"G": []}
    assign_genomic_coords([result], _COORDS, by_gene, [], [], set())
    return sorted((h.chomp_start, h.chomp_end) for h in by_gene["G"] if h.uid in result[4])


def test_rescue_skips_a_locus_bath_already_holds(monkeypatch, tmp_path):
    for mode in ("normal", "exhaustive"):
        for strand in (1, -1):
            out = tmp_path / f"{mode}{strand}"
            out.mkdir()
            rescued = _rescues(monkeypatch, out, mode, strand)
            # only the separate exon is rescued; the ORF's second diamond hit is the BATH locus again
            assert len(rescued) == 1 and rescued[0][1] < 700, (mode, strand, rescued)


def test_evalue_zero_is_the_strongest_hit():
    from types import SimpleNamespace

    from sapphyre.hmmsearch.exhaustive import _evalue_passes
    from sapphyre.hmmsearch.windows import _locus_qualifies_for_expansion

    assert _evalue_passes(0.0, 5) and _evalue_passes(1e-30, 5) and not _evalue_passes(1e-3, 5)
    assert _locus_qualifies_for_expansion([SimpleNamespace(evalue=0.0)])
    assert not _locus_qualifies_for_expansion([SimpleNamespace(evalue=1e-5)])
