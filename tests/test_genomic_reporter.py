"""Auto-generated unit tests for sapphyre/genomic/reporter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.genomic.reporter import normalize_gene_name
from sapphyre.genomic.reporter import _csv_format_field
from sapphyre.genomic.reporter import _csv_format_row
from sapphyre.genomic.reporter import pick_most_common_value
from sapphyre.genomic.reporter import node_sort_key
from sapphyre.genomic.reporter import should_emit_gene
from sapphyre.genomic.reporter import log_count_change
from sapphyre.genomic.reporter import _format_change_log
from sapphyre.genomic.reporter import Hit
from sapphyre.genomic.reporter import cluster_correct_hits
from sapphyre.genomic.reporter import merge_gene_subgroups


def test_normalize_gene_name():
    assert (normalize_gene_name('iteration3_EOG7abc_group1_group2')) == ('EOG7abc')
    assert (normalize_gene_name('EOG7abc')) == ('EOG7abc')


def test__csv_format_field():
    assert (_csv_format_field(None)) == ('')
    assert (_csv_format_field('a,b')) == ('"a,b"')
    assert (_csv_format_field('he said "hi"')) == ('"he said ""hi"""')
    assert (_csv_format_field(42)) == ('42')


def test__csv_format_row():
    assert (_csv_format_row(['a', 'b,c', None])) == ('a,"b,c",')


def test_pick_most_common_value():
    assert (pick_most_common_value(['a','b','a'])) == ('a')
    assert (pick_most_common_value(['b','a'])) == ('b')
    assert (pick_most_common_value([])) == ('')


def test_node_sort_key():
    assert (node_sort_key(5)) == ((5, ''))
    assert (node_sort_key('12_3')) == ((12, '12_3'))
    assert (node_sort_key('abc')) == ((0, 'abc'))


def test_should_emit_gene():
    assert (should_emit_gene('g', {'g','h'}, set())) == (True)
    assert (should_emit_gene('g', set(), {'g'})) == (False)
    assert (should_emit_gene('g', set(), set())) == (True)


def test_log_count_change():
    assert ((lambda l: (log_count_change(l,'EOG','merge',10,7), l)[1])([])) == (['EOG: merge: 10 -> 7 (3 removed)'])


def test__format_change_log():
    assert (_format_change_log(['EOG: merge_hits: 10 -> 7 (3 removed)'])) == ('--- Hit Merging (Initial) ---\nEOG: merge_hits: 10 -> 7 (3 removed)\n')


def _hit(node, raw, frame, gene, score, start, end):
    return Hit(
        node=node, score=score, frame=frame, evalue=1e-10, qstart=0, qend=end - start,
        hmm_start=1, hmm_end=90, gene=gene, query=f"q_{gene}", uid=None,
        chomp_start=start, chomp_end=end, strand="-", raw_node=raw, parent="chr2R",
    )


def test_cluster_correct_hits_multi_exon_raw_node():
    # Drosophila Dscam1 exon-9 array: raw node 44559 holds two exons in one frame.
    # A sibling family tops exon 44559 while the winner's hit there is weaker.
    hits = []
    for node, raw, frame, start, end, scores in [
        ("44558", 44558, -2, 7333688, 7333978, {"Dscam1": 48.8, "mDscam": 49.2, "sdscam": 52.7, "DscamOUT": 38.2}),
        ("44559", 44559, -3, 7334389, 7334664, {"Dscam1": 47.2, "mDscam": 67.8, "sdscam": 61.5, "DscamOUT": 58.4}),
        ("44559_1", 44559, -3, 7334935, 7335222, {"Dscam1": 60.7, "mDscam": 54.1, "sdscam": 60.9, "DscamOUT": 39.2}),
        ("44560", 44560, -1, 7335720, 7336004, {"Dscam1": 75.8, "mDscam": 65.5, "sdscam": 62.2, "DscamOUT": 53.0}),
        ("44560_1", 44560, -2, 7336118, 7336411, {"Dscam1": 77.8, "sdscam": 61.6}),
        ("44561", 44561, -1, 7337495, 7337785, {"Dscam1": 85.4, "mDscam": 73.4, "DscamOUT": 68.9}),
    ]:
        for gene, score in scores.items():
            hits.append(_hit(node, raw, frame, gene, score, start, end))
    log = []
    cluster_correct_hits(hits, "taxon", cluster_gap_bp=1500, change_log=log)
    assert {h.gene for h in hits if h.raw_node == 44559} == {"Dscam1"}
    assert not [line for line in log if "no-evidence run" in line]


def test_merge_gene_subgroups_single_group():
    # A taxon whose split gene hit one reference group only still gets the base name.
    a = _hit("1", 1, 1, "iteration1_clan2_group0", 50.0, 100, 400)
    b = _hit("2", 2, 1, "clan3", 40.0, 900, 1200)
    merged, raw = merge_gene_subgroups({a.gene: [a], b.gene: [b]}, "taxon")
    assert sorted(merged) == ["clan2", "clan3"]
    assert a.gene == "clan2" and "clan2" in a.header
    assert raw["clan2"] == {"iteration1_clan2_group0"}


def test_merge_gene_subgroups_two_groups():
    a = _hit("1", 1, 1, "iteration1_clan2_group0", 50.0, 100, 400)
    c = _hit("3", 3, 1, "iteration1_clan2_group1", 45.0, 2000, 2300)
    merged, raw = merge_gene_subgroups({a.gene: [a], c.gene: [c]}, "taxon")
    assert list(merged) == ["clan2"] and len(merged["clan2"]) == 2
    assert raw["clan2"] == {"iteration1_clan2_group0", "iteration1_clan2_group1"}
