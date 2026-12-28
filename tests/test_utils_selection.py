"""Silent against protein-changing differences in sapphyre/utils/selection.py."""
from sapphyre.utils.selection import _silent_sites, compare_codons, has_stop


def _map(nt):
    return {i: nt[3 * i:3 * i + 3] for i in range(len(nt) // 3)}


def test_silent_sites_of_a_codon():
    assert _silent_sites("ATG") == 0
    assert _silent_sites("GGA") == 1


def test_silent_changes_only_give_omega_zero():
    n, identity, silent, omega = compare_codons(_map("GGAGCTCCACTG" * 5), _map("GGCGCACCACTG" * 5))
    assert (n, identity, silent, omega) == (20, 1.0, 10, 0)


def test_changes_at_random_sites_give_omega_near_one():
    # every codon position hit equally often: no selection
    a = "GCTGAAGTTAAAGGTCATCTT" * 6
    b = list(a)
    for i in range(0, len(b), 4):
        b[i] = {"A": "G", "G": "A", "C": "T", "T": "C"}[b[i]]
    omega = compare_codons(_map(a), _map("".join(b)))[3]
    assert 0.4 < omega < 2.5


def test_identical_and_missing_say_nothing():
    a = _map("GGAGCTCCACTG")
    assert compare_codons(a, a)[2:] == (0, None)
    assert compare_codons(a, {}) == (0, 0.0, 0.0, None)
    assert has_stop(_map("GGATAA")) and not has_stop(a)
