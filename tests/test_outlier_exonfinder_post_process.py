"""Auto-generated unit tests for sapphyre/outlier/exonfinder/post_process.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.exonfinder.post_process import _header_node
from sapphyre.outlier.exonfinder.post_process import _flatten_flank


def test__header_node():
    assert (_header_node('taxon|c|s|NODE_5|1|0')) == ('NODE_5')
    assert (_header_node('short')) == ('')


def test__flatten_flank():
    assert (_flatten_flank(({'aa_seq':'MK','nt_seq':'ATGAAA','scaffold':'scaf1','strand':'+','hit_start':'10','hit_end':'40','frame':'1'}, 'hdr', 'FLANK_g', 'g'))) == ({'header': 'hdr', 'tag': 'FLANK_g', 'gene_key': 'g', 'aa_seq': 'MK', 'nt_seq': 'ATGAAA', 'scaffold': 'scaf1', 'strand': '+', 'hit_start': 10, 'hit_end': 40, 'frame': 1, 'gap_start': 0, 'gap_end': 0, 'node_name': '', 'is_leading': False, 'cluster_key': ''})
