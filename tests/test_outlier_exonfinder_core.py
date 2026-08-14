"""Auto-generated unit tests for sapphyre/outlier/exonfinder/core.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.exonfinder.core import _ungap
from sapphyre.outlier.exonfinder.core import _tag_from_header
from sapphyre.outlier.exonfinder.core import _gff_name
from sapphyre.outlier.exonfinder.core import _set_gff_aa_len
from sapphyre.outlier.exonfinder.core import _is_recovered_token
from sapphyre.outlier.exonfinder.core import _is_final_recovery_tag
from sapphyre.outlier.exonfinder.core import _data_cols
from sapphyre.outlier.exonfinder.core import _rewrite_gff_lines, _DROP_LINE
from sapphyre.outlier.exonfinder.core import Locus


def test__ungap():
    assert (_ungap('A-B.C-D')) == ('ABCD')
    assert (_ungap('----')) == ('')


def test__tag_from_header():
    assert (_tag_from_header('taxon|c|s|TAG|1|0')) == ('TAG')
    assert (_tag_from_header('noPipes')) == ('noPipes')


def test__gff_name():
    assert (_gff_name(['s','src','exon','1','120','.','+','.','ID=1;Name=foo;x=2'])) == ('foo')
    assert (_gff_name(['s','src','exon','1','120','.','+','.','ID=1;x=2'])) == (None)


def test__set_gff_aa_len():
    assert ((lambda parts: (_set_gff_aa_len(parts, 40), parts[8])[1])(['s','src','exon','1','120','.','+','.','Name=foo;aa_len=39;note=x'])) == ('Name=foo;aa_len=40;note=x')
    assert ((lambda parts: (_set_gff_aa_len(parts, 7), parts[8])[1])(['s','src','exon','1','120','.','+','.','aa_len=39,PARTIAL'])) == ('aa_len=7,PARTIAL')


def test__is_recovered_token():
    assert (_is_recovered_token('GAP_gene_3')) == (True)
    assert (_is_recovered_token('DP_x')) == (True)
    assert (_is_recovered_token('NODE_5')) == (False)


def test__is_final_recovery_tag():
    assert (_is_final_recovery_tag('FLANK_gene_1')) == (True)
    assert (_is_final_recovery_tag('DP_x')) == (False)


def test__data_cols():
    assert (_data_cols('A-B.C')) == ({0, 2, 4})
    assert (_data_cols('--..')) == (set())


def test__rewrite_gff_lines():
    assert (_rewrite_gff_lines(['scaf\tsrc\texon\t1\t120\t.\t+\t.\tName=x;aa_len=39'], lambda parts, name: (10, 40))) == (['scaf\tsrc\texon\t10\t40\t.\t+\t.\tName=x;aa_len=10'])
    assert (_rewrite_gff_lines(['#c', 'a\tb', 'scaf\tsrc\texon\t1\t120\t.\t+\t.\tName=x;aa_len=39'], lambda parts, name: _DROP_LINE if name == 'x' else None)) == (['#c', 'a\tb'])


def test_Locus_trim_aa():
    assert (Locus('scaf','+',100,200,frozenset(),0).trim_aa(2,3)) == (Locus(scaffold='scaf', strand='+', bp_start=106, bp_end=191, msa_cols=frozenset(), frame=0))
    assert (Locus('scaf','-',100,200,frozenset(),0).trim_aa(2,3)) == (Locus(scaffold='scaf', strand='-', bp_start=109, bp_end=194, msa_cols=frozenset(), frame=0))
    assert (Locus('scaf','+',100,200,frozenset(),0).trim_aa(0,0)) == (Locus(scaffold='scaf', strand='+', bp_start=100, bp_end=200, msa_cols=frozenset(), frame=0))
