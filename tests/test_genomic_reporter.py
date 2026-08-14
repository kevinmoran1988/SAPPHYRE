"""Auto-generated unit tests for sapphyre/genomic/reporter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.genomic.reporter import normalize_gene_name
from sapphyre.genomic.reporter import _csv_format_field
from sapphyre.genomic.reporter import _csv_format_row
from sapphyre.genomic.reporter import pick_most_common_value
from sapphyre.genomic.reporter import node_sort_key
from sapphyre.genomic.reporter import should_emit_gene
from sapphyre.genomic.reporter import log_count_change
from sapphyre.genomic.reporter import _format_change_log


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
