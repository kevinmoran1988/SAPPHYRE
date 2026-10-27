"""Auto-generated unit tests for sapphyre/reads/reporter.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from types import SimpleNamespace

from sapphyre.reads.reporter import do_dupe_check, tag


def test_tag():
    assert (tag([('g|q|t|5|1','AAA')], {}, {})) == ([('g|q|t|5|1|1', 'AAA')])
    assert (tag([('g|q|t|5|1','AAA')], {5:2}, {})) == ([('g|q|t|5|1|3', 'AAA')])


def _tagged(hits, prepare_dupes):
    hits = [SimpleNamespace(node=n, frame=f, gene="G1", query="q1", seq=nt, aa_sequence=aa)
            for n, f, nt, aa in hits]
    kept, dupes = do_dupe_check(hits, "{}|{}|{}|{}|{}", "TAXA", False)
    return [h for h, _ in tag([(h.header, h.aa_sequence) for h in kept], prepare_dupes, dupes)]


S1 = ("ATGGCTAAATGGCCC", "MAKWP")
S2 = ("TTTGGGCATGAACGT", "FGHER")


def test_nt_dupe_goes_to_the_renamed_hit_that_holds_the_sequence():
    # read 100 holds S1 then S2 (renamed 100_1); read 200 is S2 again, with 4 prepare dupes
    assert _tagged([(100, 1, *S1), (100, -2, *S2), (200, 1, *S2)], {200: 4}) == [
        "G1|q1|TAXA|100|1|1", "G1|q1|TAXA|100_1|-2|6"]
    assert _tagged([(100, -2, *S2), (200, 1, *S2)], {200: 4}) == ["G1|q1|TAXA|100|-2|6"]
