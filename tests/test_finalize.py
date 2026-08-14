"""Auto-generated unit tests for sapphyre/finalize.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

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
