"""Auto-generated unit tests for sapphyre/tools/crosscontam.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""
from collections import Counter, defaultdict, OrderedDict
import math

from sapphyre.tools.crosscontam import _extract_taxa
from sapphyre.tools.crosscontam import _build_filtered_result


def test__extract_taxa():
    assert (_extract_taxa('g|t|TAX99|node')) == ('TAX99')
    assert (_extract_taxa('short')) == ('')


def test__build_filtered_result():
    assert (_build_filtered_result('EOG.nt.fa','g|t|A|n1','AAAAAA',1,6,'g|t|B|n2','AAA',1,3,99.456)) == ({'gene': 'EOG.nt.fa', 'identity_pct': 99.46, 'kept_header': 'g|t|A|n1', 'kept_taxa': 'A', 'kept_length_bp': 6, 'kept_match_start': 1, 'kept_match_end': 6, 'kept_match_span_bp': 6, 'kept_match_coverage_pct': 100.0, 'kicked_header': 'g|t|B|n2', 'kicked_taxa': 'B', 'kicked_length_bp': 3, 'kicked_match_start': 1, 'kicked_match_end': 3, 'kicked_match_span_bp': 3, 'kicked_match_coverage_pct': 100.0, 'length_delta_bp': 3})
