"""Auto-generated unit tests for sapphyre/utils/parsers.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.parsers import make_nt_name


def test_make_nt_name():
    assert (make_nt_name('gene.aa.fa')) == ('gene.nt.fa')
    assert (make_nt_name('path/to/HEX.aa.gz')) == ('path/to/HEX.nt.gz')
    assert (make_nt_name('noext.fasta')) == ('noext.fasta')
