"""Auto-generated unit tests for sapphyre/utils/common.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.common import _extract_gff_name
from sapphyre.utils.common import _ungapped_len
from sapphyre.utils.common import _overlap_identity
from sapphyre.utils.common import to_percent
from sapphyre.utils.common import trim_to_codon
from sapphyre.utils.common import has_non_refrence_entry
from sapphyre.utils.common import get_overlap_amount
from sapphyre.utils.common import get_score_difference
from sapphyre.utils.common import make_duped_consensus


def test__extract_gff_name():
    assert (_extract_gff_name('ID=x;Name=Gene1;foo=bar')) == ('Gene1')
    assert (_extract_gff_name('ID=x;Name=Gene1')) == ('Gene1')
    assert (_extract_gff_name('ID=x;foo=bar')) == (None)


def test__ungapped_len():
    assert (_ungapped_len('AB-CD-EF', 0, 8)) == (6)
    assert (_ungapped_len('A--BC', 1, 4)) == (1)


def test__overlap_identity():
    assert (_overlap_identity('ABCD', 'ABXD', 0, 4)) == (0.75)
    assert (_overlap_identity('A-CD', 'A-XD', 0, 4)) == (0.6666666666666666)
    assert (_overlap_identity('----', 'ABCD', 0, 4)) == (1.0)


def test_to_percent():
    assert (to_percent(50)) == (0.5)
    assert (to_percent(0.5)) == (0.5)
    assert (to_percent(None)) == (None)


def test_trim_to_codon():
    assert (trim_to_codon('ABCDE')) == ('ABC')
    assert (trim_to_codon('ABCDEF')) == ('ABCDEF')
    assert (trim_to_codon('')) == ('')


def test_has_non_refrence_entry():
    assert (has_non_refrence_entry([('header1|x','AAA'),('ref.','BBB')])) == (True)
    assert (has_non_refrence_entry([('ref1.','AAA'),('ref2.','BBB')])) == (False)


def test_get_overlap_amount():
    assert (get_overlap_amount(0, 10, 5, 15)) == (5)
    assert (get_overlap_amount(0, 10, 20, 30)) == (0)


def test_get_score_difference():
    assert (get_score_difference(10.0, 5.0)) == (2.0)
    assert (get_score_difference(0.0, 5.0)) == (0.0)


def test_make_duped_consensus():
    assert (make_duped_consensus([('taxon|g|x|y|z|3','AAAA'),('taxon|g|x|y|z|1','AAAT'),('ref|g|0|0|0|0.','AAAA')], 0.5)) == ('AAAA')


def test_stage_outcome():
    from sapphyre.utils.common import PARTIAL, stage_outcome

    assert stage_outcome(0, 0) is False
    assert stage_outcome(3, 0) is True
    assert stage_outcome(3, 1) is PARTIAL
    assert stage_outcome(3, 3) is False
    assert not PARTIAL
