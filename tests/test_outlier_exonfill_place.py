"""Unit tests for sapphyre/outlier/exonfill_place.py: splitting a terminal isoform row
into its internal and terminal swaps (P_sulf 5A cluster 11 shape)."""

from sapphyre.outlier.exonfill_place import _split_terminal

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
