"""Reads-mode hmmsearch tests for sapphyre/hmmsearch/reads.py, and the -mfs guard in sapphyre/hmmsearch."""

import random
from types import SimpleNamespace

import msgspec
from sapphyre_tools import bio_revcomp

from sapphyre.hmmsearch import reads
from sapphyre.utils.diamond_utils import ReporterHit

_RNG = random.Random(17)
_READ = "".join(_RNG.choice("ACGT") for _ in range(400))


def _hit(qstart, qend, frame, gene="G"):
    seq = _READ[qstart - 1:qend]
    return ReporterHit(7, frame, 1e-20, qstart, qend, gene, "q", 50.0, "u", seq if frame > 0 else bio_revcomp(seq))


def test_node_segments_are_read_forward_with_overlaps_merged():
    segs = reads._node_segments([_hit(201, 300, -2), _hit(1, 120, 1), _hit(101, 180, 2)])
    assert segs == [(0, _READ[0:180]), (200, _READ[200:300])]


def test_bath_coordinates_map_back_to_the_read():
    seg = _READ[200:300]
    parents = {(7, 1): _hit(201, 300, 1), (7, -1): _hit(201, 300, -1)}
    done, out = set(), []
    # rows: 1-based on the record, forward then reverse
    reads.add_new_result(False, "G", "7_200", [(11, 70, 40.0, 1, 20, 1e-10), (90, 31, 30.0, 1, 20, 1e-8)],
                         {"7_200": seg}, parents, done, out)
    assert [(h.node, h.qstart, h.qend) for h in out] == [(7, 210, 270), (7, 230, 290)]
    assert out[0].seq == seg[10:70] and out[1].seq == bio_revcomp(seg[30:90])
    assert done == {("7_200", 1), ("7_200", -1)}


def test_every_diamond_slice_of_a_read_is_searched(monkeypatch, tmp_path):
    written = {}

    def run_bath(gene, aln_file, nt_input_path, tbl_output, *_args, **_kw):
        for rec in open(nt_input_path).read().lstrip(">").split("\n>"):
            name, seq = rec.split("\n", 1)
            written[name] = seq.strip()
        open(tbl_output, "w").close()

    monkeypatch.setattr(reads, "run_bath", run_bath)
    monkeypatch.setattr(reads, "get_bath_results", lambda _tbl: [])
    searcher = reads.Hmmsearch(False, str(tmp_path), str(tmp_path), False, 0, 0, 5, False, 1)
    searcher.search("G", msgspec.json.encode([_hit(1, 120, 1), _hit(201, 300, 2)]))
    assert written == {"7_0": _READ[0:120], "7_200": _READ[200:300]}


def test_mfs_is_refused_where_hits_come_from_scaffold_records():
    from sapphyre.hmmsearch import main
    for mode, gfm in (("exhaustive", "normal"), ("global_windows", "normal"), ("normal", "multi")):
        assert main(SimpleNamespace(mode=mode, gene_finding_mode=gfm, map_full_seq=True)) is False


def test_multi_filter_only_sees_multi_gene_reads():
    one_gene = [SimpleNamespace(gene="G1"), SimpleNamespace(gene="G1")]
    two_genes = [SimpleNamespace(gene="G1"), SimpleNamespace(gene="G2")]
    jobs = reads._multi_filter_jobs({1: one_gene, 2: two_genes}, 0, False)
    assert jobs == [(two_genes, 0, {"G1", "G2"})]


def test_keep_all_mappings_skips_the_multi_filter():
    two_genes = [SimpleNamespace(gene="G1"), SimpleNamespace(gene="G2")]
    assert reads._multi_filter_jobs({2: two_genes}, 0, True) == []
