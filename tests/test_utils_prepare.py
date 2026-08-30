"""Auto-generated unit tests for sapphyre/utils/prepare.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.utils.prepare import truncate_taxa
from sapphyre.utils.prepare import check_nt_residues


def test_truncate_taxa():
    assert (truncate_taxa('sample_R1', '.fa')) == ('sample.fa')
    assert (truncate_taxa('sample', '.fa')) == ('sample.fa')
    # bcl2fastq segment index after the mate marker: both come off, so every
    # chunk of one library lands on the same taxa name.
    assert (truncate_taxa('sample_L002_R1_002', '.fa')) == ('sample_L002.fa')
    assert (truncate_taxa('sample_L002_R2_004', '.fa')) == ('sample_L002.fa')
    assert (truncate_taxa('SRR11262222_1', '.fa')) == ('SRR11262222.fa')
    assert (truncate_taxa('AB59883955_S39_L001_R1', '.fa')) == ('AB59883955_S39_L001.fa')
    assert (truncate_taxa('GCA_905146935.1_idScaPyra1.1_genomic', '.fa')) == (
        'GCA_905146935.1_idScaPyra1.1_genomic.fa'
    )


def test_check_nt_residues():
    assert (check_nt_residues('rec1', 'ACGTN')) == (None)
