"""Auto-generated unit tests for sapphyre/outlier/pseudogene_detect.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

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


from sapphyre.outlier.forced_splice import Findings


def test_findings_counts_only_disablements_with_no_room_for_an_intron():
    # (genomic, nt|ref_col, region, no_intron_fits)
    f = Findings(frameshifts=[(100, 1, 0, True), (900, 2, 1, False)],
                 stops=[(200, 40, 0, True), (950, 70, 1, False)],
                 noncanonical=1)
    assert f.strict == 3          # two tight disablements plus the bad splice site
    assert f.flags() == "fs:1;stop:1;noncanonical:1"
    assert f.flags(gap=True) == "fs:1;stop:1"   # the pair sitting in a gap an intron could fill


def test_findings_are_clean_when_nothing_is_disabled():
    f = Findings()
    assert f.strict == 0
    assert f.flags() == "" and f.flags(gap=True) == ""


def test_one_stop_or_frameshift_calls_but_one_bad_site_does_not():
    from sapphyre.outlier.pseudogene_detect import _splice_called
    assert _splice_called(Findings(stops=[(200, 40, 0, True)]))
    assert _splice_called(Findings(frameshifts=[(100, 1, 0, True)]))
    assert not _splice_called(Findings(stops=[(950, 70, 1, False)]))  # in a gap an intron fits
    assert not _splice_called(Findings(frameshifts=[(900, 2, 1, False)]))
    assert not _splice_called(Findings(noncanonical=1))
    assert _splice_called(Findings(noncanonical=2))


def test_tags_are_counted_by_kind():
    from sapphyre.outlier.pseudogene_detect import _tag_breakdown, _tag_kind
    assert _tag_kind("truncated") == "truncated"
    assert _tag_kind("stop:1") == _tag_kind("stops:2") == "stop"   # splice scan / '*' count
    assert _tag_kind("fs:2") == "fs"
    assert _tag_kind("fs:1;stop:1") == _tag_kind("stops:1;fragment") == "mixed"
    assert _tag_kind("noncanonical:2") == "noncanonical"
    assert _tag_breakdown(["truncated", "stop:1", "stop:2", "fs:1", "fs:1;stop:1"]) == (
        5, "1 truncated, 2 stop, 1 fs, 1 mixed")
    assert _tag_breakdown(["fragment", "noncanonical:2"]) == (
        2, "0 truncated, 0 stop, 0 fs, 0 mixed, 1 noncanonical, 1 fragment")


def test_splice_scan_is_skipped_without_a_dataset_dir():
    from sapphyre.outlier.pseudogene_detect import _splice_scan
    assert _splice_scan([], {}, {}, "aa", None, 1) == {}


def test_codons_translate_with_the_runs_table():
    from sapphyre.outlier.forced_splice import translate_codon
    assert translate_codon("TGA", 1) == "*"   # standard: stop
    assert translate_codon("TGA", 2) == "W"   # vertebrate mitochondrial
    assert translate_codon("AGA", 2) == "*"
    assert translate_codon("ATG", 1) == "M"
    assert translate_codon("ANG", 1) == "X"
