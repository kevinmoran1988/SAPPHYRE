"""Unit tests for sapphyre/tools/decontam.py.

Small hand-checkable inputs, no BLAST run; see tests/README.md.
"""

import csv
from argparse import Namespace

from sapphyre.tools.decontam import _batch_table
from sapphyre.tools.decontam import _clustered
from sapphyre.tools.decontam import _decide
from sapphyre.tools.decontam import _gc3
from sapphyre.tools.decontam import _gene_evidence
from sapphyre.tools.decontam import _infer_in_clade
from sapphyre.tools.decontam import _library_verdict
from sapphyre.tools.decontam import _pair_rows
from sapphyre.tools.decontam import _parse_hits
from sapphyre.tools.decontam import _private_sites
from sapphyre.tools.decontam import _reference_of
from sapphyre.tools.decontam import _reference_rows
from sapphyre.tools.decontam import _runs
from sapphyre.tools.decontam import _summarise_libraries
from sapphyre.tools.decontam import scan_main


def test__reference_of():
    assert (_reference_of('g|Sitophilus_oryzae|TAX1|node|3')) == ('Sitophilus_oryzae')
    assert (_reference_of('short')) == ('')


def test__gc3():
    assert (_gc3('ATGAACTTT')) == ((2, 3))
    assert (_gc3('ATNAA-')) == ((0, 0))


def test__parse_hits():
    assert (list(_parse_hits(['a\tb\t99.5\t1\t120\t30\t149\n', 'a\ta\t100\t1\t10\t1\t10\n', 'bad\n']))) == ([('a', 'b', 99.5, 120, 120)])


def test__gene_evidence():
    lengths = {'a1': 120, 'b1': 120, 'c1': 120, 'r1': 900}
    taxa_of = {'a1': 'A', 'b1': 'B', 'c1': 'C', 'r1': 'REF'}
    hits = [
        ('a1', 'r1', 92.0, 110, 110),
        ('b1', 'a1', 99.8, 118, 118),
        ('c1', 'b1', 90.0, 40, 40),
    ]
    anchored, pairs = _gene_evidence(hits, lengths, taxa_of, {'REF'})
    assert (sorted(anchored)) == (['a1', 'b1'])
    assert (pairs) == ({('A', 'B'): [118, 99.8, True]})


def test__infer_in_clade():
    assert (_infer_in_clade({'W1': 60, 'W2': 30, 'O': 10}, {'W1': 5, 'W2': 5, 'O': 90})) == ({'W1', 'W2'})
    assert (_infer_in_clade({'W1': 3}, {})) == ({'W1'})
    assert (_infer_in_clade({}, {'O': 4})) == (set())


def test__library_verdict():
    assert (_library_verdict(0.10, 0.80, 0.30, 0.15)) == ('drop')
    assert (_library_verdict(0.55, 0.36, 0.30, 0.15)) == ('mixed')
    assert (_library_verdict(0.93, 0.04, 0.30, 0.15)) == ('clean')


def test__decide():
    assert (_decide(True, False, 'mixed')) is None
    assert (_decide(False, True, 'mixed')) == ('unanchored')
    assert (_decide(False, True, 'clean')) is None
    assert (_decide(False, False, 'clean')) == ('unanchored_out_of_clade_ref')
    assert (_decide(True, True, 'drop', True)) == ('library_dropped')


def test__summarise_libraries():
    gene_results = [
        ('g1', [('A', 'g1|W|A|1|2', True, 'W', 1, 2), ('A', 'g1|O|A|2|2', False, 'O', 1, 2),
                ('B', 'g1|O|B|1|2', False, 'O', 2, 2), ('B', 'g1|W|B|2|2', False, 'W', 2, 2)], set(), {}),
        ('g2', [('A', 'g2|W|A|1|2', True, 'W', 0, 2), ('A', 'g2|W|A|2|2', False, 'W', 1, 2),
                ('B', 'g2|O|B|1|2', False, 'O', 2, 2)], set(), {}),
    ]
    rows, verdicts, kicks, removed = _summarise_libraries(gene_results, {'W'}, 0.30, 0.30, False)
    assert (verdicts) == ({'A': 'clean', 'B': 'drop'})
    assert ({gene: sorted(headers) for gene, headers in kicks.items()}) == ({'g1': ['g1|O|A|2|2', 'g1|O|B|1|2', 'g1|W|B|2|2'], 'g2': ['g2|O|B|1|2']})
    assert ([(row['library'], row['anchored_pct'], row['foreign_pct'], row['gc3_pct'], row['removed'], row['loci_before'], row['loci_after']) for row in rows]) == ([('B', 0.0, 66.7, 100.0, 3, 2, 0), ('A', 50.0, 25.0, 37.5, 1, 2, 2)])
    assert (sorted(reason for _gene, _taxa, reason, _header in removed)) == (['unanchored', 'unanchored', 'unanchored', 'unanchored_out_of_clade_ref'])


def test__reference_rows():
    assert (_reference_rows({'W': 3, 'O': 1}, {'O': 4}, {'W'})) == ([
        {'reference': 'W', 'anchored_pct': 75.0, 'unanchored_pct': 0.0, 'in_clade': 'yes'},
        {'reference': 'O', 'anchored_pct': 25.0, 'unanchored_pct': 100.0, 'in_clade': 'no'},
    ])


def test__pair_rows(monkeypatch):
    monkeypatch.setattr('sapphyre.tools.decontam.MIN_ALIGNED_LOCI', 2)
    gene_results = [
        ('g1', [], {'A', 'B', 'C'}, {('A', 'B'): [120, 96.0, True], ('A', 'C'): [150, 94.0, False]}),
        ('g2', [], {'A', 'B', 'C'}, {('A', 'B'): [130, 98.0, False], ('A', 'C'): [150, 92.0, False]}),
    ]
    rows = _pair_rows(gene_results, {'A', 'B', 'C'}, {'A': 'x', 'B': 'x', 'C': 'y'}, {})
    assert ([(r['library_a'], r['library_b'], r['same_batch'], r['shared_loci'], r['identical_pct'], r['identity_pct']) for r in rows]) == ([('A', 'B', 'yes', 2, 50.0, 97.0), ('A', 'C', 'no', 2, 0.0, 93.0)])
    assert (_pair_rows(gene_results, {'A', 'B', 'C'}, {}, {'A': 's', 'B': 's'})[0]['library_b']) == ('C')


def test__batch_table():
    pairs = [
        {'identity_pct': 92.0, 'identical_pct': 1.0, 'same_batch': 'yes'},
        {'identity_pct': 92.5, 'identical_pct': 0.5, 'same_batch': 'no'},
        {'identity_pct': 97.0, 'identical_pct': 6.0, 'same_batch': 'no'},
        {'identity_pct': 98.0, 'identical_pct': 9.0, 'same_batch': 'no'},
    ]
    assert (_batch_table(pairs, bins=2)) == ([
        {'identity_from': 92.0, 'identity_to': 92.5, 'pairs_same_batch': 1, 'pairs_different_batch': 1, 'identical_pct_same_batch': 1.0, 'identical_pct_different_batch': 0.5, 'excess': 0.5},
        {'identity_from': 97.0, 'identity_to': 98.0, 'pairs_same_batch': 0, 'pairs_different_batch': 2, 'identical_pct_same_batch': '', 'identical_pct_different_batch': 7.5, 'excess': ''},
    ])
    assert (_batch_table([])) == ([])


def test__private_sites():
    columns = [(13, 'A', 13), (13, 'A', 12), (13, 'A', 8), (5, 'A', 5)]
    assert (_private_sites('ACAA', columns)) == ((2, [1]))
    assert (_private_sites('A-CC', columns)) == ((1, []))
    assert (_private_sites('ACAC', columns, 5)) == ((3, [1, 3]))


def test__runs_and_clustered():
    assert (_runs([1, 3, 5, 9, 30, 31, 32, 60])) == ([[1, 3, 5, 9]])
    assert (_clustered([1, 3, 5, 9, 30, 31, 32, 60])) == (7)
    assert (_runs([])) == ([])


def test_scan_main(tmp_path):
    folder = tmp_path / "run"
    aa = folder / "Processed" / "Target" / "aa"
    aa.mkdir(parents=True)
    records = {f"T{i}": "A" * 60 for i in range(13)}
    records["BAD"] = "A" * 30 + "C" * 30
    records["FAR"] = "".join("C" if i % 20 == 0 else "A" for i in range(60))
    (aa / "g1.aa.fa").write_text("".join(f">{taxon}\n{seq}\n" for taxon, seq in records.items()))
    assert scan_main(Namespace(INPUT=[str(folder)], processes=1))
    with open(folder / "decontam_scan.csv") as fp:
        rows = {row["taxon"]: row for row in csv.DictReader(fp)}
    assert (rows["BAD"]["private_sites"], rows["BAD"]["clustered_pct"], rows["BAD"]["runs"], rows["BAD"]["flagged"]) == ('30', '100.0', '1', 'yes')
    assert (rows["FAR"]["private_sites"], rows["FAR"]["clustered_pct"], rows["FAR"]["flagged"]) == ('3', '0.0', 'no')
    assert (rows["T0"]["private_sites"], rows["T0"]["flagged"]) == ('0', 'no')
    with open(folder / "decontam_scan_runs.tsv") as fp:
        assert (fp.read().splitlines()[1]) == ('BAD\tg1\t30\t59\t30')


def test_scan_main_small_alignment(tmp_path):
    folder = tmp_path / "run"
    aa = folder / "Processed" / "Target" / "aa"
    aa.mkdir(parents=True)
    records = {f"T{i}": "A" * 40 for i in range(5)}
    records["BAD"] = "A" * 5 + "C" * 35
    (aa / "g1.aa.fa").write_text("".join(f">{taxon}\n{seq}\n" for taxon, seq in records.items()))
    assert scan_main(Namespace(INPUT=[str(folder)], processes=1))
    with open(folder / "decontam_scan.csv") as fp:
        rows = {row["taxon"]: row for row in csv.DictReader(fp)}
    assert (rows["BAD"]["private_sites"], rows["BAD"]["flagged"]) == ('35', 'yes')
