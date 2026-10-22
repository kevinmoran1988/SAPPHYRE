"""Auto-generated unit tests for sapphyre/utils/directional_cluster/emit.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.directional_cluster.emit import _compute_ambiguity


def test__compute_ambiguity():
    assert (_compute_ambiguity([type('M',(),{'rec':type('R',(),{'seq':'AAA'})()})(), type('M',(),{'rec':type('R',(),{'seq':'AAB'})()})()], {0,1,2})) == ((1, 0.3333333333333333))
    assert (_compute_ambiguity([], set())) == ((0, 0.0))


from sapphyre.utils.directional_cluster.core import ClusterMember, ClusterRec
from sapphyre.utils.directional_cluster.emit import _claim_spanned_members


def _member(node, cols, gstart, slot=None):
    rec = ClusterRec(f"AA1|r|t|{node}|1|1", node, "", min(cols), max(cols), gstart, "NT_033778.4", set(cols), "+")
    return ClusterMember(rec, "module" if slot is not None else "extending", slot)


def test_exons_inside_a_long_alternative_join_its_partner_in_the_slot():
    # Drosophila straw: one long last exon of isoform D (43048) against isoform A/F's three last exons
    m = {n: _member(n, c, g, s) for n, c, g, s in [
        ("43034", range(12, 299), 5435707, None),
        ("43037", range(296, 400), 5439566, None),
        ("43038", range(499, 621), 5440863, 0),
        ("43042", range(624, 724), 5446546, None),
        ("43043", range(721, 751), 5446827, None),
        ("43048", range(501, 749), 5453567, 0),
    ]}
    _claim_spanned_members(list(m.values()))
    assert {n: x.module_slot for n, x in m.items()} == {
        "43034": None, "43037": None, "43038": 0, "43042": 0, "43043": 0, "43048": 0}


def test_a_member_outside_the_pair_on_the_genome_stays_out_of_the_slot():
    m = {n: _member(n, c, g, s) for n, c, g, s in [
        ("a", range(499, 621), 1000, 0),
        ("b", range(624, 724), 9000, None),   # inside c's columns but past c on the genome
        ("c", range(501, 749), 5000, 0),
    ]}
    _claim_spanned_members(list(m.values()))
    assert m["b"].module_slot is None
