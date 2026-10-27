"""Tests for the isoform tool's worker (sapphyre/tools/isoform.py), with famsa scoring."""

import json

import pytest

from sapphyre.tools import isoform
from sapphyre.utils.parsers import parse_fasta

GOOD = "ATGAAACTGGCGGGCGTGGAAAGCACCCCGCGCGATTTTTGGCTGGCGGGCGTG"  # MKLAGVESTPRDFWLAGV, as the OG
BAD = "ATGAAACTGGCGGGCGTGGAAAGCACCCCGCGCGATGCGTGGCTGGCGGGCGTG"   # MKLAGVESTPRDAWLAGV


@pytest.fixture
def run(monkeypatch, tmp_path):
    def mafft(cmd, *_a, stdout=None, **_kw):
        # the final output alignment; the records are already the same length
        stdout.write(open(cmd[-1]).read())
        stdout.flush()
    monkeypatch.setattr(isoform, "run_tool", mafft)
    og = tmp_path / "OG1.fa"
    og.write_text(">GENE_A {\"pub_gene_id\":\"GENE_A\"}\nMKLAGVESTPRDFWLAGV\n"
                  ">GENE_B {\"pub_gene_id\":\"GENE_B\"}\nMKLAGVESTPRDFWLAGV\n")

    def go(rows, src=og):
        data = [{"pub_gene_id": g, "description": d, "genome_sequence": s} for g, d, s in rows]
        out = tmp_path / "out.fa"
        log = isoform.worker(str(src), str(out), data, "famsa", 1)
        return log, list(parse_fasta(str(out), True))
    return go


def test_isoform_for_a_missing_gene_is_inserted_and_reads_back(run, tmp_path):
    log, out = run([("GENE_C", "isoform X1", GOOD)])
    assert log == ["Inserted: isoform X1"]
    header, seq = out[0]
    assert header == 'GENE_C ' + json.dumps({"pub_gene_id": "GENE_C", "description": "isoform X1"})
    assert seq.replace("-", "") == "MKLAGVESTPRDFWLAGV"
    (tmp_path / "again.fa").write_text("".join(f">{h}\n{s}\n" for h, s in out))
    assert run([], src=tmp_path / "again.fa")[0] == []


@pytest.mark.parametrize("rows", [
    [("GENE_A", "isoform X1", BAD), ("GENE_A", "isoform X2", GOOD)],
    [("GENE_A", "isoform X2", GOOD), ("GENE_A", "isoform X1", BAD)],
])
def test_isoform_matching_the_references_is_kept_in_any_order(run, rows):
    log, out = run(rows)
    assert log == []
    assert [s for _h, s in out] == ["MKLAGVESTPRDFWLAGV"] * 2
