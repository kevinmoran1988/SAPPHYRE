"""Unit tests for sapphyre/outlier/exonfill_place.py: splitting a terminal isoform row
into its internal and terminal swaps (P_sulf 5A cluster 11 shape), the rows
exonfill rebased onto a recovered tail (with exonfill_stage's renumbering), and
which exons start or end every row they are in, and the kept piece of an exon exonfill cut."""

import re
from types import SimpleNamespace

import pytest

from sapphyre.outlier.exonfill_place import (SPLIT_ROWS, _by_gene, _cut_pieces, _least_trims, _recovered, _is_recovered_token, _lay_row, _move_rows, _row_cds, _row_ends,
                                             _shed_tokens, _split_genes, _split_terminal, _two_steps, _widening, _widening_join, _widening_need,
                                             _widening_sides, write_layout, write_rows)
from sapphyre.utils.split_calc import residue_runs, ungapped
from sapphyre.outlier import exonfill_stage
from sapphyre.outlier.exonfill_stage import _moved_rows

# minus strand: gene order runs down the genome
LOC = {
    "A": ("s", 54908272, 54908436, "-"), "B": ("s", 54900781, 54901083, "-"), "C": ("s", 54900600, 54900742, "-"),
    "g28": ("s", 54893313, 54893380, "-"), "g27": ("s", 54888336, 54888398, "-"), "g26": ("s", 54883452, 54883525, "-"),
    "e1": ("s", 54880095, 54880241, "-"), "f9": ("s", 54875454, 54875507, "-"),
    "g29": ("s", 54895725, 54895857, "-"), "g25": ("s", 54874280, 54874333, "-"),
    "e2": ("s", 54858260, 54858406, "-"), "f8": ("s", 54853635, 54853688, "-"),
    "g28b": ("s", 54893313, 54893410, "-"),  # g28 called with another end
}
COLS = {t: set(range(a, b + 1)) for t, (a, b) in {
    "A": (21, 74), "B": (75, 175), "C": (193, 243), "g28": (245, 265), "g27": (267, 287), "g26": (289, 312),
    "e1": (313, 362), "f9": (366, 381), "g29": (249, 289), "g25": (296, 312), "e2": (313, 362), "f8": (366, 381),
    "g28b": (245, 275)}.items()}
BASE = ["A", "B", "C", "g28", "g27", "g26", "e1", "f9"]


def test_split_terminal_internal_and_c_terminal_swap():
    row = ["A", "B", "C", "g29", "g25", "e2", "f8"]
    assert _split_terminal(BASE, row, LOC, COLS) == (["g28", "g27"], ["g29"], ["g26", "e1", "f9"], ["g25", "e2", "f8"])


def test_split_terminal_pure_terminal_swap_is_left_alone():
    row = ["A", "B", "C", "g28", "g27", "g25", "e2", "f8"]
    assert _split_terminal(BASE, row, LOC, COLS) is None


def test_split_terminal_same_exon_other_ends_is_not_an_alternative():
    row = ["A", "B", "C", "g28b", "g27", "g25", "e2", "f8"]
    assert _split_terminal(BASE, row, LOC, COLS) is None


def test_split_terminal_n_terminal_plus_strand():
    loc = {"n1": ("s", 100, 200, "+"), "i1": ("s", 1000, 1100, "+"), "s1": ("s", 2000, 2100, "+"),
           "n2": ("s", 10, 60, "+"), "i2": ("s", 700, 800, "+")}
    cols = {"n1": set(range(1, 40)), "i1": set(range(50, 90)), "s1": set(range(100, 150)),
            "n2": set(range(1, 40)), "i2": set(range(50, 90))}
    assert _split_terminal(["n1", "i1", "s1"], ["n2", "i2", "s1"], loc, cols) == (["i1"], ["i2"], ["n1"], ["n2"])

HEADER = "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,pseudogenic,isoform_type,pass2_group,group_primary"
RESOLVE = [
    HEADER,
    "X.aa.fa,4,2,0.9,0,p; q,,,,",
    "X.aa.fa,5,4,0.9,0,n3; s1; s2; s3,,BASE,,",
    "X.aa.fa,5_1,4,0.9,0,n2; s1; s2; s3,,N-terminal,1,1",
    "X.aa.fa,5_2,4,0.9,0,n1; s1; s2; s3,,N-terminal,0,1",
    "Y.aa.fa,0,2,0.9,0,a; b,,,,",
]
# n2's own tail (t1..t3) lies between n2 and n3; n1 is upstream of n2
CHAINS_IN = """G\tX#5\tX\tsc\t+\t1\t400
E\tX#5\t3000\t3900\t1\t300
E\tX#5\t4000\t4100\t301\t330
E\tX#5\t4200\t4300\t331\t360
E\tX#5\t4400\t4500\t361\t400
G\tX#5_1\tX\tsc\t+\t1\t400\tflank_only
E\tX#5_1\t1500\t2400\t1\t300
E\tX#5_1\t4000\t4100\t301\t330
E\tX#5_1\t4200\t4300\t331\t360
E\tX#5_1\t4400\t4500\t361\t400
G\tX#5_2\tX\tsc\t+\t1\t400\tflank_only
E\tX#5_2\t100\t1000\t1\t300
E\tX#5_2\t4000\t4100\t301\t330
E\tX#5_2\t4200\t4300\t331\t360
E\tX#5_2\t4400\t4500\t361\t400
"""
CHAINS_OUT = """G\tX#5\tX\tsc\t+\t1\t400
E\tX#5\t3000\t3900\t1\t300\tinput
E\tX#5\t4000\t4100\t301\t330\tinput
E\tX#5\t4200\t4300\t331\t360\tinput
E\tX#5\t4400\t4500\t361\t400\tinput
G\tX#5_1\tX\tsc\t+\t1\t400\t-\trebased=X#5_1
E\tX#5_1\t1500\t2400\t1\t300\tinput
E\tX#5_1\t2500\t2600\t301\t330\ttail
E\tX#5_1\t2650\t2750\t331\t360\ttail
E\tX#5_1\t2800\t2900\t361\t400\ttail
G\tX#5_2\tX\tsc\t+\t1\t400\tflank_only\trebased=X#5_1
E\tX#5_2\t100\t1000\t1\t300\tinput
E\tX#5_2\t2500\t2600\t301\t330\ttail
E\tX#5_2\t2650\t2750\t331\t360\ttail
E\tX#5_2\t2800\t2900\t361\t400\ttail
"""
TAIL_LOC = {"n1": ("sc", 100, 1000, "+"), "n2": ("sc", 1500, 2400, "+"), "n3": ("sc", 3000, 3900, "+"),
       "s1": ("sc", 4000, 4100, "+"), "s2": ("sc", 4200, 4300, "+"), "s3": ("sc", 4400, 4500, "+")}


def _files(tmp_path):
    bf, resolve = tmp_path / "exonfill", tmp_path / "resolve"
    bf.mkdir()
    resolve.mkdir()
    (bf / "chains.tsv").write_text(CHAINS_IN)
    (bf / "exonfill.chains.tsv").write_text(CHAINS_OUT)
    (resolve / "resolve_clusters.csv").write_text("\n".join(RESOLVE) + "\n")
    return str(bf), str(resolve)


def test_moved_rows_owner_takes_a_new_index_and_the_upstream_row_follows(tmp_path):
    bf, resolve = _files(tmp_path)
    rows = {"X#5": ("X", "5"), "X#5_1": ("X", "5_1"), "X#5_2": ("X", "5_2")}
    moved = _moved_rows(bf, rows, resolve)
    assert moved == {("X", "5_1"): ("6", "BASE", "", ""), ("X", "5_2"): ("6_1", "N-terminal", "0", "1")}
    assert rows == {"X#5": ("X", "5"), "X#5_1": ("X", "6"), "X#5_2": ("X", "6_1")}


def test_an_alternative_of_an_alternative_row_takes_the_next_root_index(tmp_path):
    from sapphyre.outlier.exonfill_stage import _alt_rows
    bf, resolve = _files(tmp_path)
    (tmp_path / "exonfill" / "exonfill.chains.tsv").write_text(
        "G\tX#5_1~m1\tX\tsc\t+\t1\t400\t-\talt_of=X#5_1:4000-4100\n"
        "G\tX#5~m1\tX\tsc\t+\t1\t400\t-\talt_of=X#5:4200-4300\n"
    )
    rows = {"X#5": ("X", "5"), "X#5_1": ("X", "5_1"), "X#5_2": ("X", "5_2")}
    alts = _alt_rows(bf, rows, resolve)
    # under root 5, after 5_1 and 5_2: never 5_1_1
    assert alts == {("X", "5_3"): ("5_1", "sc", "+", 4000, 4100), ("X", "5_4"): ("5", "sc", "+", 4200, 4300)}
    assert rows["X#5_1~m1"] == ("X", "5_3") and rows["X#5~m1"] == ("X", "5_4")


def test_moved_rows_none_without_a_rebase(tmp_path):
    bf, resolve = _files(tmp_path)
    (tmp_path / "exonfill" / "exonfill.chains.tsv").write_text(CHAINS_IN)
    rows = {"X#5": ("X", "5"), "X#5_1": ("X", "5_1")}
    assert _moved_rows(bf, rows, resolve) == {}
    assert rows["X#5_1"] == ("X", "5_1")


def test_shed_tokens_are_the_exons_a_chain_lost(tmp_path):
    bf, _ = _files(tmp_path)
    rows = {"X#5": ("X", "5"), "X#5_1": ("X", "6"), "X#5_2": ("X", "6_1")}
    assert dict(_shed_tokens(bf, rows, TAIL_LOC)) == {("X", "6"): {"s1", "s2", "s3"}, ("X", "6_1"): {"s1", "s2", "s3"}}


def test_move_rows_renumbers_and_a_host_left_alone_is_no_base():
    moved = {("X", "5_1"): ("6", "BASE", "", ""), ("X", "5_2"): ("6_1", "N-terminal", "0", "1")}
    assert _move_rows(RESOLVE, moved) == [
        HEADER,
        "X.aa.fa,4,2,0.9,0,p; q,,,,",
        "X.aa.fa,5,4,0.9,0,n3; s1; s2; s3,,,,",
        "X.aa.fa,6,4,0.9,0,n2; s1; s2; s3,,BASE,,",
        "X.aa.fa,6_1,4,0.9,0,n1; s1; s2; s3,,N-terminal,0,1",
        "Y.aa.fa,0,2,0.9,0,a; b,,,,",
    ]


def test_move_rows_host_with_rows_left_stays_base():
    moved = {("X", "5_1"): ("6", "", "", "")}
    out = _move_rows(RESOLVE, moved)
    assert out[2] == "X.aa.fa,5,4,0.9,0,n3; s1; s2; s3,,BASE,,"
    assert out[3] == "X.aa.fa,5_2,4,0.9,0,n1; s1; s2; s3,,N-terminal,0,1"
    assert out[4] == "X.aa.fa,6,4,0.9,0,n2; s1; s2; s3,,,,"

ENDS_LOC = {"a": ("s", 100, 200, "+"), "b": ("s", 400, 500, "+"), "c": ("s", 800, 900, "+"), "o": ("t", 10, 90, "+"),
            "x": ("s", 800, 900, "-"), "y": ("s", 400, 500, "-"), "z": ("s", 100, 200, "-")}


def test_row_ends_plus_strand():
    assert _row_ends("a", {"b", "c"}, ENDS_LOC, set()) == (True, False)
    assert _row_ends("b", {"a", "c"}, ENDS_LOC, set()) == (False, False)
    assert _row_ends("c", {"a", "b"}, ENDS_LOC, set()) == (False, True)
    assert _row_ends("a", set(), ENDS_LOC, set()) == (True, True)


def test_row_ends_minus_strand_runs_down_the_genome():
    assert _row_ends("x", {"y", "z"}, ENDS_LOC, set()) == (True, False)
    assert _row_ends("z", {"x", "y"}, ENDS_LOC, set()) == (False, True)


def test_row_ends_absorbed_mates_are_ignored_and_strangers_end_it():
    assert _row_ends("b", {"a", "c"}, ENDS_LOC, {"a"}) == (True, False)
    assert _row_ends("a", {"b", "o"}, ENDS_LOC, set()) == (False, False)
    assert _row_ends("a", {"b", "nowhere"}, ENDS_LOC, set()) == (False, False)


def test_cut_pieces_map_the_kept_piece_to_its_exon(tmp_path):
    (tmp_path / "exonfill.cut.tsv").write_text(
        "# model scaffold strand start end intron_start intron_end score free nodes_first nodes_second rows kept\n"
        "Bitter\tsc\t+\t100\t1173\t796\t834\t15\t0.85\t13-223\t231-346\t1\t100-795\n"
        "Bitter\tsc\t-\t5000\t5600\t5100\t5165\t14\t1.00\t15-89\t90-226\t2\t5166-5600\n")
    assert _cut_pieces(str(tmp_path)) == {("sc", "+", 100, 795): ("sc", "+", 100, 1173),
                                          ("sc", "-", 5166, 5600): ("sc", "-", 5000, 5600)}


def test_cut_pieces_none_without_a_cut_log(tmp_path):
    assert _cut_pieces(str(tmp_path)) == {}


def test__is_recovered_token():
    assert (_is_recovered_token('GAP_gene_3')) == (True)
    assert (_is_recovered_token('FLANK_gene_1')) == (True)
    assert (_is_recovered_token('NODE_5')) == (False)


# exon 1 ATG AAA C | intron | TG GGC TAA: a codon (CTG) across the intron, then the stop
CDS_PLUS = "ATGAAAC" + "GTAAGTTTTAG" + "TGGGCTAA"
CDS_EXONS = [(1, 7), (19, 26)]


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_row_cds_keeps_the_codon_across_the_intron():
    prot, codons, firsts, exon_of, split, fs = _row_cds([("s", "+", a, b, f) for (a, b), f in zip(CDS_EXONS, (0, 2))],
                                                        {"s": CDS_PLUS}, 1)
    assert prot == "MKLG" and codons == ["ATG", "AAA", "CTG", "GGC"]
    assert firsts == [1, 4, 7, 21] and exon_of == [0, 0, 1, 1] and split == [False, False, True, False] and fs == set()


def test_row_cds_minus_strand():
    n = len(CDS_PLUS)
    exons = [("s", "-", n - b + 1, n - a + 1, f) for (a, b), f in zip(CDS_EXONS, (0, 2))]
    prot, _, firsts, _, split, _ = _row_cds(exons, {"s": _revcomp(CDS_PLUS)}, 1)
    assert prot == "MKLG" and firsts == [n, n - 3, n - 6, n - 20] and split[2]


def test_row_cds_out_of_frame_exon_drops_the_open_codon():
    prot, _, _, _, split, fs = _row_cds([("s", "+", 1, 7, 0), ("s", "+", 19, 26, 0)], {"s": CDS_PLUS}, 1)
    assert prot == "MKWA" and fs == {1} and not any(split)


def test_lay_row_node_columns_then_insert_columns_between():
    # MAP columns 2, 3, 5 for nodes 1-3; insert columns 0, 1, 4, 6, 7
    assert _lay_row("ABCD", [1, 0, 3, 0], [None] * 4, [2, 3, 5], 8) == [2, 4, 5, 6]


def test_lay_row_out_of_order_residues_go_after_the_fixed_one():
    assert _lay_row("ABCD", [1, 2, 3, 0], [5, None, None, None], [2, 3, 5], 8) == [5, ("new", 5, 0), 6, 7]


def test_lay_row_leading_residues_take_the_nearest_insert_column_else_a_new_one():
    assert _lay_row("AB", [0, 2], [None, None], [2, 3, 5], 8) == [1, 3]
    assert _lay_row("AB", [0, 1], [None, None], [0, 1, 2], 3) == [("newr", -1, 0), 0]


def test_widening_puts_new_columns_after_the_one_they_follow():
    at, widen, nwidth = _widening([[("new", 5, 0)]], 8)
    assert nwidth == 9 and at(("new", 5, 0)) == 6 and at(7) == 8
    assert widen("ABCDEFGH") == "ABCDEF-GH"
    assert widen("AAACCCGGGTTTAAACCCGGGTTT", 3) == "AAACCCGGGTTTAAACCC---GGGTTT"


def _lead_files(tmp_path, src):
    bf = tmp_path / "lead"
    bf.mkdir()
    (bf / "exonfill.chains.tsv").write_text(f"G\tX#1\tX\tsc\t+\t1\t60\nE\tX#1\t11\t19\t0\t0\t{src}\nE\tX#1\t100\t180\t1\t27\tinput\n")
    (bf / "exonfill.refined.tsv").write_text("X#1\tsc\t+\t0\t11\t19\t11\t19\t--\tGT\t-1\t0\tdon\tlead\n"
                                           "X#1\tsc\t+\t1\t100\t180\t100\t180\tAG\t--\t0\t0\tacc\tinput\n")
    (bf / "exonfill.exonscores.tsv").write_text(f"X#1\t1\tsc\t+\t11\t19\t0\t0\t{src}\t0\t3\tNaN\tNaN\t0,0,0\t\n")
    return str(bf)


def test_recovered_keeps_a_lead_exon_of_a_few_codons(tmp_path):
    seq = "C" * 10 + "ATGGCCCAG" + "C" * 200
    got = _recovered(_lead_files(tmp_path, "lead"), {"sc": seq}, {"X#1": ("X", "1")})
    assert got["X#1"] == [(("sc", "+", 11, 19), "FLANK", "lead", 0, ("ATGGCCCAG", [0, 0, 0]))]


def test_recovered_still_drops_an_orf_piece_that_short(tmp_path):
    seq = "C" * 10 + "ATGGCCCAG" + "C" * 200
    assert _recovered(_lead_files(tmp_path, "orf"), {"sc": seq}, {"X#1": ("X", "1")}) == {}


def _old_widen(plans, width):
    from collections import defaultdict
    need_l, need_r = defaultdict(int), defaultdict(int)
    for pl in plans:
        for c in pl:
            if not isinstance(c, int):
                d = need_l if c[0] == "new" else need_r
                d[c[1]] = max(d[c[1]], c[2] + 1)
    need = defaultdict(int, {a: need_l[a] + need_r[a] for a in set(need_l) | set(need_r)})
    pos, shift = [], need.get(-1, 0)
    for c in range(width):
        pos.append(c + shift)
        shift += need.get(c, 0)
    nwidth = width + shift

    def widen(sq, k=1):
        if not need:
            return sq
        out = ["-" * k] * nwidth
        for c in range(width):
            x = sq[k * c:k * c + k]
            if x != "-" * k:
                out[pos[c]] = x
        return "".join(out)
    return widen


def test__widening_matches_column_copy():
    import random
    from sapphyre.outlier.exonfill_place import _widening
    rnd = random.Random(7)
    for _ in range(300):
        width = rnd.randint(1, 40)
        plans = [[rnd.choice([rnd.randrange(width), ("new", rnd.randrange(-1, width), rnd.randrange(3)),
                              ("newr", rnd.randrange(-1, width), rnd.randrange(3))]) for _ in range(rnd.randint(0, 6))]
                 for _ in range(rnd.randint(1, 3))]
        old = _old_widen(plans, width)
        _, new, _ = _widening(plans, width)
        for k in (1, 3):
            sq = "".join(rnd.choice("AC-") * k for _ in range(width))
            assert new(sq, k) == old(sq, k)


def _old_row_cds(exons, seqs, table):
    from sapphyre.outlier.exonfill_place import _COMP
    from sapphyre_tools import translate
    codons, firsts, exon_of, split, fs = [], [], [], [], set()
    carry = []
    for j, (sc, st, s, e, fr) in enumerate(exons):
        nt, pos = seqs[sc][s - 1:e].upper(), range(s, e + 1)
        if st == "-":
            nt, pos = nt.translate(_COMP)[::-1], pos[::-1]
        if j and fr != (3 - len(carry)) % 3:
            carry = []
            fs.add(j)
        bases = carry + [(nt[k], pos[k], j) for k in range(0 if carry else fr, len(nt))]
        n = len(bases) // 3 * 3
        for k in range(0, n, 3):
            c = bases[k:k + 3]
            codons.append("".join(b for b, _, _ in c))
            firsts.append(c[0][1])
            exon_of.append(c[1][2])
            split.append(c[0][2] != c[2][2])
        carry = bases[n:]
    prot = translate("".join(codons), table) if codons else ""
    if prot.endswith("*"):
        prot = prot[:-1]
        for v in (codons, firsts, exon_of, split):
            v.pop()
    return prot, codons, firsts, exon_of, split, fs


def test__row_cds_matches_base_by_base():
    import random
    from sapphyre.outlier.exonfill_place import _row_cds
    rnd = random.Random(11)
    genome = "".join(rnd.choice("ACGT") for _ in range(3000))
    seqs = {"s": genome}
    for _ in range(400):
        st = rnd.choice("+-")
        pos, exons = rnd.randint(1, 200), []
        for _ in range(rnd.randint(1, 5)):
            ln = rnd.randint(0, 40)
            s = pos
            e = s + ln - 1 if ln else s - 1
            exons.append(("s", st, s, max(e, s - 1), rnd.randrange(3)))
            pos = s + ln + rnd.randint(20, 80)
        if st == "-":
            exons = exons[::-1]
        assert _row_cds(exons, seqs, 1) == _old_row_cds(exons, seqs, 1)


def test_no_resolve_clusters_leaves_no_cluster_csv_and_no_rows(tmp_path):
    # every gene coverage-kicked: resolve wrote no GFF or cluster CSV, exonfill found nothing
    resolve, bf, out = tmp_path / "resolve", tmp_path / "bf", tmp_path / "root" / "outlier" / "exonfill"
    for d in (resolve / "aa", resolve / "nt", bf, out):
        d.mkdir(parents=True)
    for name in ("exonfill.chains.tsv", "exonfill.refined.tsv", "exonfill.exonscores.tsv", "chains.tsv"):
        (bf / name).write_text("")
    (out / "exonfill_clusters.csv").write_text("gene,cluster_index\nold.aa.fa,1\n")  # an earlier run's
    args = SimpleNamespace()
    assert write_layout(str(tmp_path / "root"), "os", str(resolve), str(bf), {}, {}, args, {}, {}, {}) == 0
    assert not (out / "exonfill_clusters.csv").exists()
    assert write_rows(str(out), str(bf), {}, {}, args, {}) == {}


def test_least_trims_a_chain_whose_junction_found_no_site_does_not_keep_the_record_whole():
    # n1 101-190: chain 0 moves the acceptor 6 nt in, chain 1's junction found no acceptor
    assert _least_trims([("n1", "+", 101, 190, 107, 190, "AG", "GT"), ("n1", "+", 101, 190, 101, 190, "--", "GT")]) \
        == {"n1": (2, 0, 107, 190)}
    # the same on '-', where the acceptor is the high end
    assert _least_trims([("n1", "-", 101, 190, 101, 184, "AG", "GT"), ("n1", "-", 101, 190, 101, 190, "--", "GT")]) \
        == {"n1": (2, 0, 101, 184)}


def test_least_trims_a_chain_that_found_the_site_at_the_edge_keeps_the_record_whole():
    for st, trimmed in (("+", (107, 190)), ("-", (101, 184))):
        assert _least_trims([("n1", st, 101, 190, *trimmed, "AG", "GT"), ("n1", st, 101, 190, 101, 190, "AG", "GT")]) == {}


def test_least_trims_merge_each_side_on_its_own():
    # chain 0 trims the acceptor and found no donor; chain 1 trims the donor and found no acceptor
    assert _least_trims([("n1", "+", 101, 190, 107, 190, "AG", "--"), ("n1", "+", 101, 190, 101, 181, "--", "GT")]) \
        == {"n1": (2, 3, 107, 181)}
    # a trim backed by a site still loses to a smaller one on the same side
    assert _least_trims([("n1", "+", 101, 190, 110, 190, "AG", "GT"), ("n1", "+", 101, 190, 104, 190, "AG", "GT")]) \
        == {"n1": (1, 0, 104, 190)}


def test_fetch_regions_cover_every_flank_round(tmp_path):
    class Genome:
        def length(self, sc):
            return 500000

        def fetch(self, sc, a, b):
            return "A" * (b - a + 1)

    reach = exonfill_stage.FLANK * (exonfill_stage.FLANK_ROUNDS + 1)
    chains = tmp_path / "chains.tsv"
    chains.write_text("G\tg1\tm\tsc1\t+\t1\t100\nE\tg1\t200001\t200300\t1\t100\n")
    (start, seq), = exonfill_stage._fetch_regions(Genome(), str(chains))["sc1"].segs
    assert start <= 200001 - reach and start + len(seq) - 1 >= 200300 + reach


def test_a_recovered_exon_rereads_the_record_it_extends():
    # Endeis spinosa mDscam: record 39739_1 (10,839,507-599, 46 aa) is GAP_mDscam_12 (10,839,461-627, 55 aa) read on to its
    # splice sites; the record must be reused, not copied into a second token
    from sapphyre.outlier.exonfill_place import _rereads
    rec = "WYRIKDGIRYKAEGLVFETGSIFKTKISHADDGIYECEVSNDISSD"
    gap = rec + "SRRTKLIIR"
    assert _rereads((10839461, 10839627), (10839507, 10839599), rec, gap)
    assert not _rereads((10839461, 10839627), (10839507, 10839599), rec, "W" + gap[2:])   # another frame / sequence
    assert not _rereads((10839461, 10839627), (10839300, 10839599), rec, gap)              # record mostly outside
    assert not _rereads((10839507, 10839599), (10839507, 10839599), rec, rec)              # same span: the old rule


def test_rows_split_by_a_misplaced_record_merge_but_alternatives_do_not():
    # Pycnogonum mDscam 56: the base row lacks the Ig7 exon (cols 946-1071) that 56_1 has; together they read in order
    from sapphyre.outlier.exonfill_place import _row_mergeable
    ig6 = (6863722, 6863861, set(range(869, 934)))
    ig7 = (6863970, 6864251, set(range(946, 1072)))
    ig8 = (6865168, 6865293, set(range(1072, 1105)))
    assert _row_mergeable([ig6, ig7, ig8])
    # a mutually exclusive partner of the Ig7 exon holds residues in the same columns: never merged
    alt7 = (6864400, 6864680, set(range(950, 1070)))
    assert not _row_mergeable([ig6, ig7, alt7, ig8])
    # out of order along the alignment (an exon aligned on an earlier domain): not merged
    early = (6864400, 6864680, set(range(300, 380)))
    assert not _row_mergeable([ig6, ig7, early, ig8])
    # overlapping on the genome: not merged
    assert not _row_mergeable([ig6, (6863800, 6863990, set(range(940, 945))), ig7])


def test_local_alignment_places_an_exon_in_the_gap():
    from sapphyre.outlier.exonfill_place import _local_align, _best_in_columns
    sc, pairs = _local_align("KLVSVLSIQSAKVSDAGKYVC", "XXKLVSVLSIQSAKVSDAGKYVCXX")
    assert sc > 80 and pairs[0] == (0, 2) and pairs[-1] == (20, 22)
    # two references: the exon matches the second one's residues at columns 40-60, not the first one's at 0-20
    ref1 = "MSTNPKPQRKTKRNTNRRPQ" + "-" * 70
    ref2 = "-" * 40 + "KLVSVLSIQSAKVSDAGKYVC" + "-" * 29
    sc, placed = _best_in_columns("KLVSVLSIQSAKVSDAGKYVC", [ref1, ref2], 30, 80)
    assert placed[0] == (0, 40) and placed[-1] == (20, 60)
    assert _best_in_columns("KLVSVLSIQSAKVSDAGKYVC", [ref1, ref2], 0, 25)[0] < sc


def test_backbone_keeps_the_in_order_exons():
    from sapphyre.outlier.exonfill_place import _backbone
    # Pycnogonum mDscam 19: two exons aligned on earlier Ig domains (450, 408) inside an otherwise ordered row
    firsts = [25, 155, 248, 348, 395, 482, 684, 714, 788, 809, 946, 408, 1055, 450, 1869]
    bb = _backbone(firsts)
    assert 11 not in bb and 13 not in bb and len(bb) == 13
    # Odiellus 254937at6656 row 1_3: scrambled; the backbone is only half of it
    assert len(_backbone([364, 1761, 1170, 924, 502, 860])) == 3


def test_body_ignores_a_few_parked_leading_residues():
    # ATPase alpha first exons: 3 residues parked at the alignment start (cols 4-6), the rest at 35-90
    from sapphyre.outlier.exonfill_place import _body
    lo, med, hi = _body([4, 5, 6] + list(range(35, 80)))
    assert lo >= 35 and 50 <= med <= 60 and hi <= 80


def test_join_split_rows_merges_a_row_split_by_a_moved_record_but_not_alternatives(tmp_path):
    # Endeis mDscam 27 in miniature: row 1 lost exon b to a misplacement, row 1_1 holds b alone; row 1_2 is a real
    # alternative (exon x in b's columns) and stays
    from sapphyre.outlier.exonfill_place import _join_split_rows
    out = tmp_path
    (out / "aa").mkdir()
    def rec(name, lo, hi, width=40):
        return f">G|r|tx|{name}|1|1\n" + "-" * lo + "A" * (hi - lo + 1) + "-" * (width - hi - 1) + "\n"
    (out / "aa" / "G.aa.fa").write_text(rec("a", 0, 9) + rec("b", 10, 19) + rec("c", 20, 29) + rec("x", 10, 19))
    gff = "".join(f"c\tsrc\texon\t{s}\t{e}\t.\t+\t.\tName={n};Parent=G;\n"
                  for n, s, e in (("a", 100, 130), ("b", 200, 230), ("x", 250, 280), ("c", 300, 330)))
    (out / "os_exonfill_coords.gff").write_text(gff)
    head = "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,x,y,isoform_type"
    rows = ["G.aa.fa,1,2,0.6,0,a; c,,,BASE", "G.aa.fa,1_1,1,0.2,0,b,,,IMX", "G.aa.fa,1_2,3,0.7,0,a; x; c,,,IMX"]
    got, merged, dropped = _join_split_rows(str(out), head, rows, {"G": {"b"}})
    assert merged == 1 and dropped == 0
    assert [r.split(",")[1] for r in got] == ["1", "1_2"]
    assert got[0].split(",")[5] == "a; b; c"
    assert _join_split_rows(str(out), head, rows, {}) == (rows, 0, 0)  # nothing moved: rows left alone


def test_drop_double_reads_drops_a_row_made_by_an_exon_read_twice_but_keeps_alternatives(tmp_path):
    # Endeis mDscam 27 in miniature: row 1 holds record r, row 1_1 the same exon read on to its splice sites (GAP copy GAP_G_0)
    # plus more exons; row 1_2 holds a different exon x in that slot (a real alternative)
    from sapphyre.outlier.exonfill_place import _drop_double_reads
    out = tmp_path
    (out / "aa").mkdir()
    def rec(name, seq, lo=0, width=40):
        return f">G|ref|tx|{name}|1|1\n" + "-" * lo + seq + "-" * (width - lo - len(seq)) + "\n"
    (out / "aa" / "G.aa.fa").write_text(rec("a", "MKTAY") + rec("r", "WVDLNILVPA", 10) + rec("GAP_G_0", "TLWVDLNILVPARL", 8)
                                         + rec("x", "QQSTPEGHLA", 10) + rec("c", "GGKLM", 25))
    gff = "".join(f"c\tsrc\texon\t{s}\t{e}\t.\t+\t.\tName={n};Parent=G;\n"
                  for n, s, e in (("a", 100, 114), ("GAP_G_0", 194, 235), ("r", 200, 229), ("x", 300, 329), ("c", 400, 414)))
    (out / "os_exonfill_coords.gff").write_text(gff)
    head = "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,x,y,isoform_type"
    rows = ["G.aa.fa,1,2,0.2,0,a; r,,,BASE", "G.aa.fa,1_1,3,0.6,0,a; GAP_G_0; c,,,C-terminal", "G.aa.fa,1_2,3,0.6,0,a; x; c,,,IMX"]
    got, n = _drop_double_reads(str(out), head, rows)
    assert n == 1
    assert [r.split(",")[1] for r in got] == ["1", "1_2"]  # 1_1 takes the base index of the row it absorbed
    assert got[0].split(",")[5] == "a; GAP_G_0; c"


def test_drop_double_reads_hands_the_base_index_on_to_the_chain_links(tmp_path):
    # GCA_965194735.1 DscamOUT locus 9 in miniature: base row 1 is dropped and row 1_1 takes index 1. The chain of 1_1 must
    # then point to row 1 (so write_rows builds the row from its own chain and merge's pseudogene calls read its findings),
    # and the dropped row's chain to no row (before, row 1 was looked up through the dropped row's chain).
    from sapphyre.outlier.exonfill_place import _drop_double_reads, _relink
    out = tmp_path
    (out / "aa").mkdir()
    def rec(name, seq, lo=0, width=40):
        return f">G|ref|tx|{name}|1|1\n" + "-" * lo + seq + "-" * (width - lo - len(seq)) + "\n"
    (out / "aa" / "G.aa.fa").write_text(rec("a", "MKTAY") + rec("r", "WVDLNILVPA", 10) + rec("GAP_G_0", "TLWVDLNILVPARL", 8)
                                         + rec("x", "QQSTPEGHLA", 10) + rec("c", "GGKLM", 25))
    gff = "".join(f"c\tsrc\texon\t{s}\t{e}\t.\t+\t.\tName={n};Parent=G;\n"
                  for n, s, e in (("a", 100, 114), ("GAP_G_0", 194, 235), ("r", 200, 229), ("x", 300, 329), ("c", 400, 414)))
    (out / "os_exonfill_coords.gff").write_text(gff)
    head = "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_fraction,nodes_in_cluster,x,y,isoform_type"
    rows = ["G.aa.fa,1,2,0.2,0,a; r,,,BASE", "G.aa.fa,1_1,3,0.6,0,a; GAP_G_0; c,,,C-terminal", "G.aa.fa,1_2,3,0.6,0,a; x; c,,,IMX"]
    changes = {}
    got, n = _drop_double_reads(str(out), head, rows, changes)
    assert n == 1 and [r.split(",")[1] for r in got] == ["1", "1_2"]
    assert changes == {"deleted": {("G", "1")}, "renamed": {("G", "1_1"): "1"}}
    chain_rows = {"G#1": ("G", "1"), "G#1_1": ("G", "1_1"), "G#1_2": ("G", "1_2")}
    _relink(chain_rows, changes)
    assert chain_rows == {"G#1": ("G", "1~dropped"), "G#1_1": ("G", "1"), "G#1_2": ("G", "1_2")}
    # without a changes dict the function behaves as before
    assert _drop_double_reads(str(out), head, rows) == (got, 1)


# building every row in exonfill: a row without a chain of its own name is built from a chain of its gene that holds exactly
# its records, else from its records' own exons (each at exactly the record's own coordinates)
def _ba_chains():
    # G#1 holds a short version of B (100-130); G#2 holds A and B at their own coordinates; G#3 holds C on another scaffold
    chains = {"G#1": ("s", "+", False, [0, 1]), "G#2": ("s", "+", False, [0, 1]), "G#3": ("t", "+", False, [0]),
              "G#4": ("s", "-", False, [0])}
    span = {("G#1", 0): (10, 40), ("G#1", 1): (100, 130), ("G#2", 0): (10, 40), ("G#2", 1): (100, 160),
            ("G#3", 0): (5, 50), ("G#4", 0): (200, 260)}
    frame = {k: (0, [1, 2, 3]) for k in span}
    loc = {"A": ("s", 10, 40, "+"), "B": ("s", 100, 160, "+"), "C": ("t", 5, 50, "+"), "D": ("s", 200, 260, "-"),
           "E": ("s", 30, 70, "+")}
    return chains, span, frame, loc


def test_own_exon_index_takes_the_exon_at_the_record_s_own_coordinates():
    from sapphyre.outlier.exonfill_place import _own_exon_index
    chains, span, frame, loc = _ba_chains()
    own = _own_exon_index([("0", ["A", "B", "E"])], chains, span, frame, loc)
    assert own["A"] == ("G#1", 0)
    assert own["B"] == ("G#2", 1)       # not G#1's shorter 100-130
    assert "E" not in own                # no chain exon at E's own coordinates


def test_own_exons_in_coding_order_and_refused_across_scaffolds_strands_or_overlaps():
    from sapphyre.outlier.exonfill_place import _own_exon_index, _own_exons
    chains, span, frame, loc = _ba_chains()
    rows = [("0", ["A", "B", "C", "D"])]
    own = _own_exon_index(rows, chains, span, frame, loc)
    exons, toks, srcs = _own_exons(["B", "A"], own, chains, span, frame)
    assert toks == ["A", "B"] and [e[2:4] for e in exons] == [(10, 40), (100, 160)] and srcs == [("G#1", 0), ("G#2", 1)]
    assert _own_exons(["A", "C"], own, chains, span, frame) is None     # two scaffolds: never one row
    assert _own_exons(["A", "D"], own, chains, span, frame) is None     # two strands
    assert _own_exons(["A", "E"], own, chains, span, frame) is None     # E has no exon at its own coordinates
    own["E"] = ("G#1", 0)
    assert _own_exons(["A", "E"], own, chains, span, frame) is None     # two records on one exon


def test_own_exons_refuses_overlapping_exons():
    from sapphyre.outlier.exonfill_place import _own_exons
    chains = {"G#1": ("s", "+", False, [0]), "G#2": ("s", "+", False, [0])}
    span = {("G#1", 0): (10, 40), ("G#2", 0): (35, 80)}
    frame = {k: (0, []) for k in span}
    assert _own_exons(["A", "B"], {"A": ("G#1", 0), "B": ("G#2", 0)}, chains, span, frame) is None


def test_own_exons_minus_strand_runs_down_the_genome():
    from sapphyre.outlier.exonfill_place import _own_exons
    chains = {"G#1": ("s", "-", False, [0, 1])}
    span = {("G#1", 0): (10, 40), ("G#1", 1): (100, 160)}
    frame = {k: (0, []) for k in span}
    exons, toks, _ = _own_exons(["A", "B"], {"A": ("G#1", 0), "B": ("G#1", 1)}, chains, span, frame)
    assert toks == ["B", "A"] and [e[2] for e in exons] == [100, 10]


def test_chain_exons_none_when_an_exon_reads_no_record():
    from sapphyre.outlier.exonfill_place import _chain_exons
    chains, span, frame, loc = _ba_chains()
    exons, toks, srcs = _chain_exons("G#2", ["A", "B"], chains, span, frame, loc)
    assert toks == ["A", "B"] and srcs == [("G#2", 0), ("G#2", 1)]
    assert _chain_exons("G#2", ["A"], chains, span, frame, loc) is None

def test_a_wide_rows_runs_are_found_past_its_gaps():
    for sq in ("", "----", "AC", "--AC-G--", "A----", "---T"):
        want = [(m.start(), m.end()) for m in re.finditer("[^-]+", sq)]
        assert residue_runs(sq) == want
        assert ungapped(sq) == sq.replace("-", "")


def test_widening_joined_from_parts_is_that_of_all_plans():
    plans = [{0: "A", ("new", 0, 1): "C"}, {("newr", 0, 0): "D", ("new", 3, 0): "E"}, {("new", 0, 0): "F", ("newr", 0, 2): "G"}]
    assert _widening_join([_widening_sides(plans[:1]), _widening_sides(plans[1:])]) == _widening_need(plans) == {0: 5, 3: 1}


def test_two_steps_keeps_each_parts_own_state_and_passes_errors_on():
    seen = []

    def first(part):
        seen.append(part)
        return sum(part)
    assert _two_steps([[1, 2], [3], [4, 5]], first, sum, lambda total: (seen, total)) == [([[1, 2]], 15), ([[3]], 15), ([[4, 5]], 15)]
    assert seen == []
    with pytest.raises(RuntimeError, match="ZeroDivisionError"):
        _two_steps([[1], [0]], lambda p: 1 // p[0], sum, lambda x: x)


def test_genes_come_back_in_order_whether_shared_out_or_not():
    rows = {"a": [0] * 5, "b": [0] * (3 * SPLIT_ROWS), "c": [0] * 5}
    fns = ["a.aa.fa", "b.aa.fa", "c.aa.fa"]
    assert _split_genes(fns, rows, 2) == {"b.aa.fa": 2} and _split_genes(fns, rows, 1) == {}
    assert list(_by_gene(_named, fns, {"b.aa.fa": 2}, 2)) == [("a.aa.fa", 1), ("b.aa.fa", 2), ("c.aa.fa", 1)]


def _named(fn, parts=1):
    return fn, parts
