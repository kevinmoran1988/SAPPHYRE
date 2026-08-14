"""Auto-generated unit tests for sapphyre/utils/alt_splice_cluster.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.alt_splice_cluster import _msa_range_gap
from sapphyre.utils.alt_splice_cluster import _seam_tol
from sapphyre.utils.alt_splice_cluster import _seed_iso_counts
from sapphyre.utils.alt_splice_cluster import _renumber_isoforms
from sapphyre.utils.alt_splice_cluster import _label_base_isoforms


def test__msa_range_gap():
    assert (_msa_range_gap(type('R',(),{'start':0,'end':3})(), type('R',(),{'start':5,'end':8})())) == (2)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':5})(), type('R',(),{'start':5,'end':8})())) == (0)
    assert (_msa_range_gap(type('R',(),{'start':0,'end':6})(), type('R',(),{'start':3,'end':9})())) == (None)


def test__seam_tol():
    assert (_seam_tol(type('A',(),{'seq_data_coords':set(range(40))})())) == (12)
    assert (_seam_tol(type('A',(),{'seq_data_coords':{1,2,3}})())) == (5)


def test__seed_iso_counts():
    assert (_seed_iso_counts([type('I',(),{'cluster_index':0,'isoform_suffix':None})(), type('I',(),{'cluster_index':0,'isoform_suffix':3})(), type('I',(),{'cluster_index':0,'isoform_suffix':1})(), type('I',(),{'cluster_index':2,'isoform_suffix':5})()])) == ({0: 3, 2: 5})


def test__renumber_isoforms():
    assert ((lambda rows: (_renumber_isoforms(rows), [r.cluster_index for r in rows])[1])([type('I',(),{'cluster_index':5,'isoform_suffix':None})(), type('I',(),{'cluster_index':5,'isoform_suffix':1})(), type('I',(),{'cluster_index':2,'isoform_suffix':None})()])) == ([0, 1, 1])


def test__label_base_isoforms():
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})(), type('I',(),{'cluster_index':0,'isoform_suffix':1,'label':'Y'})()])) == (['BASE', 'Y'])
    assert ((lambda rows: (_label_base_isoforms(rows), [r.label for r in rows])[1])([type('I',(),{'cluster_index':0,'isoform_suffix':None,'label':'X'})()])) == (['X'])
