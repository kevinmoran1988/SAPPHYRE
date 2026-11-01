"""Auto-generated unit tests for sapphyre/iterate.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.iterate import clean
from sapphyre.iterate import group_balanced_mix
from sapphyre.iterate import has_tandem_run


def test_clean():
    assert (clean('AB_CD')) == ('AB')
    assert (clean('HEX.aa')) == ('HEX.aa')
    assert (clean('nounderscore')) == ('nounderscore')
    assert (clean('a_b_c')) == ('a')


def test_group_balanced_mix():
    assert (group_balanced_mix([], 5)) == ([])
    assert (group_balanced_mix([['a','b','c'],['d'],['e','f']], 3)) == ([['a', 'b', 'c'], ['e', 'f', 'd']])
    assert (group_balanced_mix([['a','b','c','d','e','f']], 2)) == ([['a', 'b', 'c', 'd', 'e', 'f'], [], []])
    assert (group_balanced_mix([['a'],['b'],['c'],['d']], 2)) == ([['a', 'c'], ['b', 'd']])


GR = ("MLTRAESQTNFKFLQLLCYLGLQPFQICIKTGKLSEQLSSWRFYTFRLIFVCALLYSAYSTILFLELVLFSEEIIPEVVAVYFFVVV"
      "ITWFTNLIGFKCQVQDRSTFITVWNSIFFQRIENGLVHQRRLRETCTWLRRLQMDIQLFNQLQKYIIHSFKQFAILVSVTYIFFAIRF")


def test_a_diverged_satellite_is_a_tandem_run():
    units = ["VKCSIYMFLKS", "VKCSIYMFLKN", "VKCSIYMFMKK", "VKCSIYMFLKS", "VKCSIYLFLKK", "FKCSIYMFLKK"]
    assert has_tandem_run(GR[:60] + "".join(units * 2) + GR[60:])


def test_a_long_period_counts_too():
    unit = "".join(chr(65 + i) for i in range(20)) + "YWVTSRQPNMLKIHG"
    assert has_tandem_run(GR[:40] + unit * 3 + GR[40:])


def test_a_short_tandem_run_is_not_enough():
    assert not has_tandem_run(GR[:60] + "VKCSIYMFLKS" * 4 + GR[60:])


def test_a_plain_gene_has_no_tandem_run():
    assert not has_tandem_run(GR)
    assert not has_tandem_run("MKV")
