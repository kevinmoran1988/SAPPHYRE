"""Auto-generated unit tests for sapphyre/genomic/reporter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

import gzip
import tarfile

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
from sapphyre.genomic.reporter import flanking_consensus_overrides
from sapphyre.genomic.reporter import merge_gene_subgroups
from sapphyre.genomic.reporter import load_model_lengths
from sapphyre.utils.bhmm_cache import CACHE_VERSION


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


def test_is_blacklisted():
    from sapphyre.genomic.reporter import is_blacklisted
    assert is_blacklisted('g', set(), {'g'})
    assert not is_blacklisted('h', set(), {'g'})
    assert not is_blacklisted('g', set(), set())
    # a whitelist takes precedence, as in should_emit_gene: the blacklist is not applied
    assert not is_blacklisted('g', {'g'}, {'g'})
    assert not is_blacklisted('h', {'g'}, {'h'})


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


def _model_hit(node, gene, score, start, end, hmm, strand="+"):
    return Hit(
        node=str(node), score=score, frame=1 if strand == "+" else -1, evalue=1e-10, qstart=0,
        qend=end - start, hmm_start=hmm[0], hmm_end=hmm[1], gene=gene, query=f"q_{gene}", uid=None,
        chomp_start=start, chomp_end=end, strand=strand, raw_node=node, parent="chr1",
    )


def _cluster_of(hits, **kw):
    meta = {}
    cluster_correct_hits(hits, "taxon", cluster_gap_bp=1500, change_log=[], cluster_meta_by_id=meta, **kw)
    return {h.raw_node: (meta[id(h)]["cluster_id"], meta[id(h)]["winning_norm"]) for h in hits}


def test_cluster_correct_hits_single_exon_copies():
    # Tandem one-exon genes: each copy reaches its model end and the next restarts it.
    def hits():
        out = []
        for i, node in enumerate((10, 11, 12)):
            start = 1000 + 4000 * i
            out.append(_model_hit(node, "Beta", 1300, start, start + 2400, (2, 795)))
            out.append(_model_hit(node, "Gamma", 900, start, start + 2400, (10, 780)))
        return out
    lengths = {"Beta": 806, "Gamma": 935}
    assert len({c for c, _ in _cluster_of(hits(), model_len_by_gene=lengths).values()}) == 3
    # Without model lengths only backtracks cut, and these copies have none.
    assert len({c for c, _ in _cluster_of(hits()).values()}) == 1


def test_cluster_correct_hits_constant_exons_follow_array():
    # Variable exons, then the constant exons continuing their model, then another gene.
    hits = []
    for node, start in ((20, 1000), (21, 5000), (22, 9000)):
        hits.append(_model_hit(node, "Alpha", 1100, start, start + 2300, (10, 780)))
        hits.append(_model_hit(node, "Delta", 900, start, start + 2300, (10, 790)))
    hits.append(_model_hit(23, "Alpha", 60, 12000, 12100, (800, 860)))
    hits.append(_model_hit(24, "Alpha", 150, 13000, 13200, (860, 945)))
    hits.append(_model_hit(25, "Delta", 1200, 14000, 16800, (5, 960)))
    hits.append(_model_hit(25, "Alpha", 850, 14000, 16800, (10, 780)))
    calls = _cluster_of(hits, model_len_by_gene={"Alpha": 949, "Delta": 970})
    assert len({calls[n] for n in (20, 21, 22, 23, 24)}) == 1 and calls[24][1] == "Alpha"
    assert calls[25][1] == "Delta" and calls[25][0] != calls[24][0]


def test_cluster_correct_hits_unplaced_locus_stays_with_its_copy():
    # A hit without model positions just before its own copy goes with that copy, not the one ending.
    hits = [
        _model_hit(30, "Alpha", 800, 1000, 2500, (0, 500)),
        _model_hit(31, "Alpha", 800, 3000, 4500, (500, 990)),
        _model_hit(32, "Beta", 300, 6000, 6300, (None, None)),
        _model_hit(33, "Beta", 900, 7000, 8800, (0, 600)),
        _model_hit(34, "Beta", 700, 9000, 10200, (600, 990)),
    ]
    calls = _cluster_of(hits, model_len_by_gene={"Alpha": 1000, "Beta": 1000})
    assert calls[32] == calls[33] == calls[34] and calls[32][1] == "Beta"
    assert calls[30] == calls[31] and calls[30][0] != calls[32][0]


def _locus(node, start, scores):
    return [_model_hit(node, gene, score, start, start + 2400, (10, 780)) for gene, score in scores.items()]


def test_flanking_consensus_overrides_needs_nearby_majority():
    # Lungfish Pcdh: gamma clusters megabases away outvoted lone alpha exons and turned an alpha exon gamma.
    tie = {"Alpha": 900.0, "Gamma": 895.0}
    far = [_locus(1, 1000, tie)]
    far += [_locus(10 + i, 3_000_000 + 50_000 * i, {"Gamma": 900.0, "Alpha": 600.0}) for i in range(3)]
    assert flanking_consensus_overrides(far) == {}
    assert flanking_consensus_overrides(far, max_bp=10_000_000) == {0: "Gamma"}
    # Three of six nearby candidate votes is a plurality, not a majority.
    near = [_locus(1, 1000, {**tie, "Delta": 890.0})]
    for i, gene in enumerate(("Gamma", "Gamma", "Gamma", "Alpha", "Alpha", "Delta")):
        near.append(_locus(20 + i, 10_000 * (i + 1), {gene: 900.0, "Epsilon": 500.0}))
    assert flanking_consensus_overrides(near) == {}
    near[-1] = _locus(25, 60_000, {"Gamma": 900.0, "Epsilon": 500.0})
    assert flanking_consensus_overrides(near) == {0: "Gamma"}


def test_flanking_consensus_overrides_ignores_unrelated_neighbours():
    # Cubilin (vertebrateODB12): two nearby clean calls for the right gene, two for unrelated genes; only candidates vote.
    loci = [_locus(1, 1000, {"og_a": 900.0, "og_b": 880.0})]
    for i, gene in enumerate(("og_b", "og_b", "og_x", "og_y")):
        loci.append(_locus(20 + i, 10_000 * (i + 1), {gene: 900.0, "og_z": 500.0}))
    assert flanking_consensus_overrides(loci) == {0: "og_b"}
    # One candidate vote is not enough.
    assert flanking_consensus_overrides(loci[:2] + loci[3:]) == {}


def _profile(path, length):
    path.write_bytes(gzip.compress(f"HMMER3/f\nNAME  x\nLENG  {length}\nALPH  amino\n".encode()))


def test_model_length_is_read_from_an_older_cache_version(tmp_path):
    # searches stored before the cache moved to v2: their lengths were all missed, and the copy ends with them
    folder = tmp_path / "bhmm"
    folder.mkdir()
    _profile(folder / "Alpha.ct1.v1.bhmm.gz", 948)
    _profile(folder / "Beta.ct1.v1.bhmm.gz", 700)
    _profile(folder / f"Beta.ct1.v{CACHE_VERSION}.bhmm.gz", 801)
    _profile(folder / "Delta.ct2.v1.bhmm.gz", 900)
    (folder / "Alpha.ct1.v1.template.afa.gz").write_bytes(b"")
    genes = ["Alpha", "Beta", "Delta", "Mu"]
    assert load_model_lengths(str(tmp_path), genes, 1) == {"Alpha": 948, "Beta": 801}


def test_model_length_is_read_from_a_sealed_older_cache(tmp_path):
    folder = tmp_path / "bhmm"
    folder.mkdir()
    _profile(folder / "Alpha.ct1.v1.bhmm.gz", 948)
    with tarfile.open(folder / ".checkpoint.tar", "w") as tar:
        tar.add(folder / "Alpha.ct1.v1.bhmm.gz", arcname="./Alpha.ct1.v1.bhmm.gz")
    (folder / "Alpha.ct1.v1.bhmm.gz").unlink()
    assert load_model_lengths(str(tmp_path), {"Alpha"}, 1) == {"Alpha": 948}