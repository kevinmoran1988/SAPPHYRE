"""Auto-generated unit tests for sapphyre/utils/alt_splice_cluster.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.alt_splice_cluster import _msa_range_gap
from sapphyre.utils.alt_splice_cluster import _seam_tol
from sapphyre.utils.alt_splice_cluster import _seed_iso_counts
from sapphyre.utils.alt_splice_cluster import _renumber_isoforms
from sapphyre.utils.alt_splice_cluster import _label_base_isoforms


def test__msa_range_gap():
    assert (_msa_range_gap(type('R',(),{'start':0,'end':3})(), type('R',(),{'start':5,'end':8})())) == (2)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':5})(), type('R',(),{'start':5,'end':8})())) == (0)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':6})(), type('R',(),{'start':3,'end':9})())) == (None)


def test__seam_tol():
    assert (_seam_tol(type('A',(),{'seq_data_coords':set(range(40))})())) == (12)
    assert (_seam_tol(type('A',(),{'seq_data_coords':{1,2,3}})())) == (5)


def test__seed_iso_counts():
    assert (_seed_iso_counts([type('I',(),{'cluster_index':0,'isoform_suffix':None})(), type('I',(),{'cluster_index':0,'isoform_suffix':3})(), type('I',(),{'cluster_index':0,'isoform_suffix':1})(), type('I',(),{'cluster_index':2,'isoform_suffix':5})()])) == ({0: 3, 2: 5})


def test__renumber_isoforms():
    # Kevin's 395a457a added node_to_rec: base rows still compact to dense
    # 0-based indices in row order, but a cluster's alternatives are now
    # renumbered 1..N in GENOMIC order (each node's genomic_start via
    # node_to_rec), not in their original Pass-2 suffix order.
    def iso(ci, suf, nodes):
        return type('I', (), {'cluster_index': ci, 'isoform_suffix': suf, 'nodes': list(nodes)})()

    def rec(gs):
        return type('R', (), {'genomic_start': gs})()

    rows = [
        iso(5, None, ['100']),   # base of cluster 5
        iso(5, 1, ['300']),      # alt _1, but sits at the FARTHER genomic coord
        iso(5, 2, ['200']),      # alt _2, but sits at the NEARER genomic coord
        iso(2, None, ['50']),    # base of cluster 2
    ]
    node_to_rec = {'50': rec(500), '100': rec(1000), '200': rec(2000), '300': rec(3000)}
    _renumber_isoforms(rows, node_to_rec)  # sorts + renumbers in place
    # Assert per-node so the check is independent of the final row ordering
    # (the function re-sorts rows by assigned suffix). Bases lose their suffix
    # (None) and compact to dense cluster indices (cluster 2 -> 0, cluster 5 ->
    # 1); alternatives are numbered in genomic order, so node 200 (nearer) -> _1
    # and node 300 (farther) -> _2.
    by_node = {r.nodes[0]: (r.cluster_index, r.isoform_suffix) for r in rows}
    assert by_node == {
        '50': (0, None),
        '100': (1, None),
        '200': (1, 1),
        '300': (1, 2),
    }


def test__label_base_isoforms():
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})(), type('I',(),{'cluster_index':0,'isoform_suffix':1,'label':'Y'})()])) == (['BASE', 'Y'])
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})()])) == (['X'])


def test_alt_splice_log_buffer():
    import sapphyre.utils.alt_splice_cluster as asc
    asc._dbg_lines = None
    asc._log("dropped %d", 1)
    assert asc.take_alt_splice_log() == []
    asc._dbg_lines = []
    asc._log("kept %d", 2)
    asc._dbg_taken.extend(asc._dbg_lines)
    asc._dbg_lines = None
    assert asc.take_alt_splice_log() == ["kept 2"]
    assert asc.take_alt_splice_log() == []
