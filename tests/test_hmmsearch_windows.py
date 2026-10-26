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
