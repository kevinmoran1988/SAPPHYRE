"""Auto-generated unit tests for sapphyre/makeref.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.makeref import _is_fasta_file
from sapphyre.makeref import del_cols
from sapphyre.makeref import delete_nt_columns
from sapphyre.makeref import calculate_splice
from sapphyre.makeref import cull, AlignedRecord
from sapphyre.makeref import internal_cull, AlignedRecord
from sapphyre.makeref import delete_empty_columns, AlignedRecord
from sapphyre.makeref import short_seq_check, AlignedRecord


def test__is_fasta_file():
    assert (_is_fasta_file('x.fa.gz')) == (True)
    assert (_is_fasta_file('x.txt')) == (False)


def test_del_cols():
    assert (del_cols('ABCDE', {1,3})) == ('A-C-E')
    assert (del_cols('AAATTTCCC', {1}, True)) == ('AAA---CCC')


def test_delete_nt_columns():
    assert (delete_nt_columns([('h','AAATTTCCC')], [0,2])) == ([('h', 'AAACCC')])


def test_calculate_splice():
    assert (calculate_splice('AAA','BBB',0,{0:['A'],1:['B'],2:['B']})) == (1)


def test_cull():
    assert ([(r.header, r.seq) for r in cull([AlignedRecord('a','--ABC--','g'), AlignedRecord('b','--ABD--','g')], 0.5, False)[1]]) == ([('a', 'ABC'), ('b', 'ABD')])


def test_internal_cull():
    assert ([(r.header, r.seq) for r in internal_cull([AlignedRecord('a','A-C','g'), AlignedRecord('b','A-C','g')], 0.4, False)[1]]) == ([('a', 'AC'), ('b', 'AC')])


def test_delete_empty_columns():
    assert (delete_empty_columns([AlignedRecord('a','A-C','g'), AlignedRecord('b','A-T','g')])) == ([0, 2])


def test_short_seq_check():
    assert (([r.header for r in short_seq_check([AlignedRecord('a','AAAAA','g'), AlignedRecord('b','A','g')], 3)[0]], [r.header for r in short_seq_check([AlignedRecord('a','AAAAA','g'), AlignedRecord('b','A','g')], 3)[1]])) == ((['a'], ['b']))
