"""Tests for sapphyre/outlier/repeat_copy.py."""
import random

from sapphyre.outlier.repeat_copy import detect_repeat_copies


def _seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(s, every):
    """s with a substitution at every `every`-th base."""
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(swap[c] if i % every == every - 1 else c for i, c in enumerate(s))


def _case(units, base_exon_len=150):
    """A base row of three exons; one alternative per unit, swapping exon 1 (n1) for it."""
    ex = {"n0": _seq(120, 10), "n1": _seq(base_exon_len, 11), "n2": _seq(130, 12)}
    rows = [("g_0", "g", "0", ["n0", "n1", "n2"])]
    for i, u in enumerate(units):
        ex[f"u{i}"] = u
        rows.append((f"g_0_{i + 1}", "g", f"0_{i + 1}", ["n0", f"u{i}", "n2"]))
    return rows, ex.get


def test_two_partial_copies_of_an_exon_are_repeat_copies():
    e = _seq(150, 11)
    rows, seq_of = _case([e[10:100], e[40:130]])
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2"}


def test_one_partial_copy_is_a_repeat_copy():
    e = _seq(150, 11)
    rows, seq_of = _case([e[10:100]])
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1"}


def test_a_copy_at_the_partial_bound_is_partial():
    e = _seq(150, 11)
    rows, seq_of = _case([e[15:135]])   # 120 of 150 nt
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1"}


def test_siblings_of_a_repeat_locus_take_looser_copies():
    e = _seq(150, 11)
    full = [_mutate(e, 20), _mutate(e, 25)]   # same-length copies, too few on their own
    rows, seq_of = _case(full)
    assert detect_repeat_copies(rows, seq_of) == set()
    rows, seq_of = _case([e[10:100]] + full)
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2", "g_0_3"}


def test_a_repeat_locus_takes_looser_partial_copies():
    e, e0 = _seq(150, 11), _seq(120, 10)
    loose = _mutate(e0[10:100], 8)   # 88% identical, of an exon no other row copies
    rows, seq_of = _case([loose])
    assert detect_repeat_copies(rows, seq_of) == set()
    rows, seq_of = _case([e[10:100], loose])
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2"}


def test_same_length_copies_need_four():
    e = _seq(150, 11)
    rows, seq_of = _case([_mutate(e, 30 + i) for i in range(3)])
    assert detect_repeat_copies(rows, seq_of) == set()
    rows, seq_of = _case([_mutate(e, 30 + i) for i in range(4)])
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2", "g_0_3", "g_0_4"}


def test_diverged_copies_are_not_repeat_copies():
    e = _seq(150, 11)
    rows, seq_of = _case([_mutate(e[10:100], 4) for _ in range(3)])   # 75% identical
    assert detect_repeat_copies(rows, seq_of) == set()


def test_a_copy_with_an_indel_is_found():
    e = _seq(150, 11)
    rows, seq_of = _case([e[10:60] + e[64:110], e[20:120]])
    assert detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2"}


def test_unrelated_alternatives_are_kept():
    rows, seq_of = _case([_seq(150, 20 + i) for i in range(5)])
    assert detect_repeat_copies(rows, seq_of) == set()


def test_threads_do_not_change_the_result():
    e = _seq(150, 11)
    rows, seq_of = _case([e[10:100], e[40:130], _seq(150, 30)])
    assert detect_repeat_copies(rows, seq_of, threads=4) == detect_repeat_copies(rows, seq_of) == {"g_0_1", "g_0_2"}
