"""Auto-generated unit tests for sapphyre/finalize.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

import csv
from argparse import Namespace

from sapphyre.finalize import gene_name_from_fasta_filename
from sapphyre.finalize import split_gene_subclusters
from sapphyre.finalize import _contained_fraction
from sapphyre.finalize import _cluster_required_coverage
from sapphyre.finalize import kick_taxa
from sapphyre.finalize import align_kick_nt
from sapphyre.finalize import kick_empty_columns
from sapphyre.finalize import stopcodon
from sapphyre.finalize import kick_gene
from sapphyre.finalize import strip_gap_columns
from sapphyre.finalize import convert_gaps
from sapphyre.finalize import kick_ambigs
from sapphyre.finalize import _parse_clus_node
from sapphyre.finalize import _header_is_isoform
from sapphyre.finalize import coverage_kick_masked
from sapphyre.finalize import apply_global_completeness
from sapphyre.finalize import gene_column_stats
from sapphyre.finalize import taxon_present
from sapphyre.finalize import process_folder


def test_gene_name_from_fasta_filename():
    assert (gene_name_from_fasta_filename('EOG7abc.aa.fa.gz')) == ('EOG7abc')
    assert (gene_name_from_fasta_filename('EOG7abc.nt.fa')) == ('EOG7abc')
    assert (gene_name_from_fasta_filename('weird.txt')) == ('weird.txt')


def test_split_gene_subclusters():
    assert (split_gene_subclusters('EOG7abc_1.2')) == (('EOG7abc', (1, 2)))
    assert (split_gene_subclusters('EOG7abc')) == (('EOG7abc', ()))


def test__contained_fraction():
    assert (_contained_fraction(2, 8, 0, 10)) == (1.0)
    assert (_contained_fraction(0, 10, 3, 5)) == (0.2)
    assert (_contained_fraction(5, 5, 0, 10)) == (1.0)


def test__cluster_required_coverage():
    assert (_cluster_required_coverage(3, 0.9, 5, 15)) == (0.9)
    assert (_cluster_required_coverage(15, 0.9, 5, 15)) == (0.5)
    assert (_cluster_required_coverage(10, 0.9, 5, 15)) == (0.6)
    assert (_cluster_required_coverage(10, 0.4, 5, 15)) == (0.4)


def test_kick_taxa():
    assert (kick_taxa([('g|Homo|h1','AA'),('g|Mus|h2','CC')], {'mus'}, False, {})) == ([('g|Homo|h1', 'AA')])


def test_align_kick_nt():
    assert (align_kick_nt([('h','AAATTTCCC')], {3}, set())) == ([('h', 'AAACCC')])
    assert (align_kick_nt([('h','AAATTTCCC')], {3}, {'h'})) == ([])


def test_kick_empty_columns():
    assert (kick_empty_columns([('a','A-C'),('b','A-C')], 0.5, 1)) == (([('a', 'AC'), ('b', 'AC')], set(), {3}))


def test_stopcodon():
    assert (stopcodon([('h','A*C')], [('h','AAATAGCCC')], False)) == (([('h', 'AXC')], [('h', 'AAANNNCCC')]))
    assert (stopcodon([('h','A*C')], [('h','AAATAGCCC')], True)) == (([], []))


def test_stopcodon_with_kept_references(capsys):
    # -kr: the AA file leads with references, which have no nucleotide row
    aa = [('g|r1|.', 'M*K'), ('g|r2|.', 'MKK'), ('g|q|T|1', 'A*C'), ('g|q|T|2', 'AKC')]
    nt = [('g|q|T|1', 'AAATAGCCC'), ('g|q|T|2', 'AAAAAGCCC')]
    assert stopcodon(aa, nt, False) == (
        [('g|r1|.', 'M*K'), ('g|r2|.', 'MKK'), ('g|q|T|1', 'AXC'), ('g|q|T|2', 'AKC')],
        [('g|q|T|1', 'AAANNNCCC'), ('g|q|T|2', 'AAAAAGCCC')])
    assert stopcodon(aa, nt, True) == (
        [('g|r1|.', 'M*K'), ('g|r2|.', 'MKK'), ('g|q|T|2', 'AKC')], [('g|q|T|2', 'AAAAAGCCC')])
    assert "Warning" not in capsys.readouterr().out


def test_kick_gene():
    assert (kick_gene({'a','b'}, 0.5, {'a','b','c','d'})) == (False)
    assert (kick_gene({'a','b','c'}, 0.5, {'a','b','c','d'})) == (False)
    assert (kick_gene(set(), 0.0, {'a'})) == (True)


def test_strip_gap_columns():
    assert (strip_gap_columns([('h','A-C')], [('h','AAA---CCC')])) == (([('h', 'AC')], [('h', 'AAACCC')]))


def test_convert_gaps():
    assert (convert_gaps([('h','-A-C-')], [('h','---AAA---CCC---')], 'X')) == (([('h', '-AXC-')], [('h', '---AAAXXXCCC---')]))


def test_kick_ambigs():
    assert (kick_ambigs([('h','AAXX')], [('h','x')], 0.5)) == (([], [], ['h,0.5']))


def test__parse_clus_node():
    assert (_parse_clus_node('clus_5')) == (('5', None))
    assert (_parse_clus_node('clus_5_2')) == (('5', '2'))
    assert (_parse_clus_node('NODE_3')) == ((None, None))


def test__header_is_isoform():
    assert (_header_is_isoform('g|t|h|clus_5_2|1')) == (True)
    assert (_header_is_isoform('g|t|h|clus_5|1')) == (False)


def test_coverage_kick_masked():
    assert (coverage_kick_masked([('g|t|A|n','AAAAAAAAAA'),('g|t|B|n','AAAA------')], 0.5)) == (([('g|t|A|n', 'AAAAAAAAAA')], ['g|t|B|n'], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]))
    assert (coverage_kick_masked([('g|t|A|n','AAAAAAAAAA'),('g|t|B|n','AAAA------')], 0.9)) == (([('g|t|A|n', 'AAAAAAAAAA')], ['g|t|B|n'], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]))


def test_apply_global_completeness():
    assert (apply_global_completeness([('g|A|A','ABC'),('g|B|B','A-C')], [('g|A|A','GCTGCTGCT'),('g|B|B','GCT---GCT')], {'A','B'}, 1.0, 1)) == (([('g|A|A', 'AC'), ('g|B|B', 'AC')], [('g|A|A', 'GCTGCT'), ('g|B|B', 'GCTGCT')]))
    assert (apply_global_completeness([('g|A|A','ABC'),('g|B|B','A-C')], [('g|A|A','GCTGCTGCT'),('g|B|B','GCT---GCT')], {'A','B'}, 0.5, 1)) == (([('g|A|A', 'ABC'), ('g|B|B', 'A-C')], [('g|A|A', 'GCTGCTGCT'), ('g|B|B', 'GCT---GCT')]))


def test_completeness_counts_kept_references_in_the_taxa_test():
    # -kr: 3 references and 2 complete samples; only R1 fills the last column
    refs = [('g|R1|R1|.', 'MKLK'), ('g|R2|R2|.', 'MKL-'), ('g|R3|R3|.', 'MKL-')]
    samples = [('g|A|A|n', 'MKL-'), ('g|B|B|n', 'MKL-')]
    nt = [(h, 'ATGAAACTG---') for h, _ in samples]
    aa, nt_out = apply_global_completeness(refs + samples, nt, {'R1', 'R2', 'R3', 'A', 'B'}, 0.5, 1)
    assert aa == [(h, 'MKL') for h, _ in refs + samples]
    assert nt_out == [(h, 'ATGAAACTG') for h, _ in samples]


def test_gene_column_stats():
    assert (gene_column_stats([('g|A|A|n','ATGAAA'),('g|B|B|n','ATGAAN'),('g|C|C|n','ACG---')])) == (({0: (3, 3, 3, 3, False, False), 1: (3, 3, 2, 2, False, False), 2: (3, 3, 3, 3, False, False), 3: (3, 2, 2, 2, False, False), 4: (3, 2, 2, 2, False, False), 5: (3, 1, 2, 1, True, False)}, 3))
    assert (gene_column_stats([])) == (({}, 0))


def test_taxon_present():
    counts, taxon_to_taxa, taxa = taxon_present([('g|A|a1|n','MKL'),('g|B|b1|n','MX-'),('g|R|r1|.','M?L')])
    assert (dict(counts), taxon_to_taxa, sorted(taxa)) == (({'A': {'p': 1, 'bp': 3}, 'B': {'p': 1, 'bp': 1}, 'R': {'p': 1, 'bp': 2}}, {'A': 'a1', 'B': 'b1'}, ['a1', 'b1']))


_CODON = {'M': 'ATG', 'K': 'AAA', 'L': 'CTG', '-': '---'}


def _run_finalize(tmp_path, genes, **overrides):
    folder = tmp_path / "run"
    for kind in ("aa", "nt"):
        (folder / "merge" / kind).mkdir(parents=True)
    taxa = sorted({taxon for records in genes.values() for taxon in records})
    (folder / "names.csv").write_text("".join(f"{t},{t}\n" for t in taxa))
    for gene, records in genes.items():
        (folder / "merge" / "aa" / f"{gene}.aa.fa").write_text(
            "".join(f">{gene}|{t}|{t}|n\n{seq}\n" for t, seq in records.items()))
        (folder / "merge" / "nt" / f"{gene}.nt.fa").write_text(
            "".join(f">{gene}|{t}|{t}|n\n{''.join(_CODON[c] for c in seq)}\n" for t, seq in records.items()))
    args = Namespace(
        append=False, column_stats=True, completeness=0, compress=False, concat=True,
        count=True, coverage=0, exon_curve=True, gene_finding_mode="normal",
        keep_references=False, kick=None, kick_ambiguities=0.5, localcull=0, min_bp=4,
        names_csv="names.csv", orthoset=None, position="123", processes=1,
        ref_coverage=0, rename=False, replace_internals=None, root=None, scrape=False,
        stopcodon=False, strip_gaps=False, target_file="", taxacull=0, verbose=0,
    )
    vars(args).update(overrides)
    process_folder(args, str(folder))
    processed = folder / "Processed"
    with open(processed / "TaxaPresent_run.csv") as fp:
        present = {row["Organism name"]: (int(row["Present"]), int(row["Total AA"])) for row in csv.DictReader(fp)}
    with open(processed / "ColumnStats_run.csv") as fp:
        columns = {row["Gene"]: row for row in csv.DictReader(fp)}
    with open(processed / "run.aa.fas") as fp:
        concat = [line[1:].strip() for line in fp if line.startswith(">")]
    return present, columns, concat


_GENES = {
    'g1': {'A': 'MKL', 'B': 'MKL', 'C': 'MK-'},
    'g2': {'A': 'MKL', 'B': 'MK-', 'D': 'M--'},
}


def test_finalize_stats_follow_completeness_cull(tmp_path):
    present, columns, concat = _run_finalize(tmp_path, _GENES, completeness=50)
    assert present == {'A': (2, 5), 'B': (2, 5), 'C': (1, 2)}
    assert concat == ['A', 'B', 'C']
    assert (columns['g1']['Lax'], columns['g1']['Columns Above 75% Data']) == ('6', '6')
    assert (columns['g2']['Lax'], columns['g2']['Columns Above 75% Data']) == ('0', '6')


def test_finalize_column_stats_follow_position(tmp_path):
    present, columns, concat = _run_finalize(tmp_path, _GENES, position="12")
    assert present == {'A': (2, 6), 'B': (2, 5), 'C': (1, 2), 'D': (1, 1)}
    assert (columns['g1']['Lax'], columns['g1']['Columns Above 50% Data']) == ('4', '6')


def test_cluster_metadata_drops_repeat_and_truncated_copies(tmp_path):
    from sapphyre.finalize import _load_cluster_metadata
    with open(tmp_path / "x_combined_cluster.csv", "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["taxa", "gene", "cluster_index", "a", "b", "c", "nodes", "pseudogenic"])
        w.writerow(["t1", "g.aa.fa", "0", "", "0.9", "", "n1; n2", ""])
        w.writerow(["t1", "g.aa.fa", "0_1", "", "0.8", "", "n1; n3", "repeat_copy"])
        w.writerow(["t1", "g.aa.fa", "0_2", "", "0.8", "", "n1; n4", "truncated"])
        w.writerow(["t1", "g.aa.fa", "0_3", "", "0.8", "", "n1; n5", "fs:1"])
    _, dropped, _ = _load_cluster_metadata([str(tmp_path)])
    assert dropped["g"] == {("t1", "0_1"), ("t1", "0_2")}


def test_pick_best_isoforms_groups_per_taxa_not_reference():
    from sapphyre.finalize import pick_best_isoforms

    # Two genomes whose copies share a reference and a cluster number.
    aa = [
        ("g|refA|taxa1|clus_3", "MKV-LLA"),
        ("g|refA|taxa2|clus_3", "MKVQLLA"),
    ]
    out_aa, out_nt, dropped = pick_best_isoforms(aa, list(aa))
    assert dropped == set()
    assert out_aa == aa and out_nt == aa


def test_pick_best_isoforms_collapses_siblings_of_one_copy():
    from sapphyre.finalize import pick_best_isoforms

    # Renamed headers: parts[1] differs per row, parts[2] is the genome.
    aa = [
        ("g|T_g_1_Isoform1|taxa1|clus_3", "MKVQLLA"),
        ("g|T_g_1_Isoform2|taxa1|clus_3_1", "--VQLLA"),
        ("g|T_g_1|taxa2|clus_3", "MKVQLLA"),
    ]
    out_aa, _, dropped = pick_best_isoforms(aa, list(aa))
    assert dropped == {"g|T_g_1_Isoform2|taxa1|clus_3_1"}
    assert [h for h, _ in out_aa] == [
        "g|T_g_1_Isoform1|taxa1|clus_3",
        "g|T_g_1|taxa2|clus_3",
    ]
