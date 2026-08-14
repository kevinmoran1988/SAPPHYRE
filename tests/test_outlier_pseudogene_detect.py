"""Auto-generated unit tests for sapphyre/outlier/pseudogene_detect.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.pseudogene_detect import _suffix_rank
from sapphyre.outlier.pseudogene_detect import _genomic_gap, NodeInfo


def test__suffix_rank():
    assert (_suffix_rank("5")) == (0)
    assert (_suffix_rank("5_3")) == (3)
    assert (_suffix_rank("5_x")) == (1073741824)
    assert (_suffix_rank("clus")) == (0)


def test__genomic_gap():
    assert (_genomic_gap(NodeInfo("a","s",100,200,"+",frozenset(),""), NodeInfo("b","s",250,300,"+",frozenset(),""))) == (49)
    assert (_genomic_gap(NodeInfo("c","s",250,300,"-",frozenset(),""), NodeInfo("d","s",100,200,"-",frozenset(),""))) == (49)
    assert (_genomic_gap(NodeInfo("a","s",100,200,"+",frozenset(),""), NodeInfo("b","s",205,260,"+",frozenset(),""))) == (4)
    assert (_genomic_gap(NodeInfo("a","s",100,200,"+",frozenset(),""), NodeInfo("b","s",150,260,"+",frozenset(),""))) == (-51)
