"""Auto-generated unit tests for sapphyre/outlier/genome_resolve.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.outlier.genome_resolve import del_cols
from sapphyre.outlier.genome_resolve import get_coverage
from sapphyre.outlier.genome_resolve import count_trimmed_codons
from sapphyre.outlier.genome_resolve import check_covered_bad_regions


def test_del_cols():
    assert (del_cols("ABCDE", {1,3})) == ('A-C-E')
    assert (del_cols("ABCDEF", {1}, True)) == ('ABC---')
    assert (del_cols("ABCDE", set())) == ('ABCDE')
    assert (del_cols("ABCDE", {10})) == ('ABCDE')


def test_get_coverage():
    assert (get_coverage(["A-C-","-B-D"], 4)) == (1.0)
    assert (get_coverage(["----"], 4)) == (0.0)


def test_count_trimmed_codons():
    assert (count_trimmed_codons("AAABBBCCC","---BBB---")) == ((1, 1))
    assert (count_trimmed_codons("AAABBBCCC","---------")) == (None)
    assert (count_trimmed_codons("AAABBBCCCDDD","---BBBCCC---")) == ((1, 1))


def test_check_covered_bad_regions():
    assert (check_covered_bad_regions("AAXXXAA", 2)) == ((2, 5))
    assert (check_covered_bad_regions("AXXXXA", 2)) == ((1, 5))
    assert (check_covered_bad_regions("AAXAXAA", 3)) == ((None, None))
    assert (check_covered_bad_regions("AAAAA", 2)) == ((None, None))
