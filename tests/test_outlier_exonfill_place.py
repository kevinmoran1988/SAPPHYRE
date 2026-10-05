"""Unit tests for sapphyre/outlier/exonfill_place.py: splitting a terminal isoform row
into its internal and terminal swaps (P_sulf 5A cluster 11 shape), the rows
exonfill rebased onto a recovered tail (with exonfill_stage's renumbering), and
which exons start or end every row they are in, and the kept piece of an exon exonfill cut."""

from sapphyre.outlier.exonfill_place import _cut_pieces, _is_recovered_token, _move_rows, _row_ends, _shed_tokens, _split_terminal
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
