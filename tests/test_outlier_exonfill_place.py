"""Unit tests for sapphyre/outlier/exonfill_place.py: splitting a terminal isoform row
into its internal and terminal swaps (P_sulf 5A cluster 11 shape), the rows
exonfill rebased onto a recovered tail (with exonfill_stage's renumbering), and
which exons start or end every row they are in, and the kept piece of an exon exonfill cut."""

from types import SimpleNamespace

from sapphyre.outlier.exonfill_place import (_cut_pieces, _least_trims, _recovered, _is_recovered_token, _lay_row, _move_rows, _row_cds, _row_ends,
                                             _shed_tokens, _split_terminal, _widening, write_layout, write_rows)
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
