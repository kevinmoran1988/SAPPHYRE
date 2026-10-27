"""Unit tests for the diamond-rescue coverage helpers in sapphyre/utils/hmmsearch_utils.py."""

from collections import defaultdict

from sapphyre.utils.hmmsearch_utils import (
    HmmHit, assign_genomic_coords, covered_spans, hit_genomic_span, rescue_is_covered,
)

# two 1494 bp windows overlapping by 249 bp; element 4 is the window's last index
COORDS = {"1": ("chr1", 0, 1493, 1494, 1493), "2": ("chr1", 1245, 2738, 1494, 1493)}


def _hit(node, frame, qstart, qend):
    return HmmHit(node=node, score=50.0, frame=frame, evalue=1e-20, qstart=qstart, qend=qend,
                  hmm_start=1, hmm_end=100, gene="G", query="q", uid=None)


def _window_span(node, frame, lo, hi):
    """Window-relative (qstart, qend) of scaffold span lo..hi."""
    _p, win_start, _e, _l, chomp_len = COORDS[node]
    if frame < 0:
        return chomp_len - (hi - win_start + 1), chomp_len - (lo - win_start)
    return lo - win_start, hi - win_start + 1


def test_hit_genomic_span_matches_assign_genomic_coords():
    for frame in (2, -2):
        hit = _hit(2, frame, *_window_span("2", frame, 1301, 1780))
        res = defaultdict(list)
        assign_genomic_coords([("G", [hit], [], [], set())], COORDS, res, [], [], set())
        assert hit_genomic_span(COORDS["2"], frame, hit.qstart, hit.qend) == (res["G"][0].chomp_start, res["G"][0].chomp_end) == (1301, 1780)


def test_covered_spans_merge_per_scaffold_and_strand():
    hits = [_hit(2, 1, *_window_span("2", 1, 1301, 1500)), _hit(2, 1, *_window_span("2", 1, 1501, 1780)),
            _hit(1, -1, *_window_span("1", -1, 100, 200))]
    assert covered_spans(hits, COORDS) == {("chr1", 1): [[1301, 1780]], ("chr1", -1): [[100, 200]]}


def test_rescue_covered_only_when_the_gene_already_holds_the_locus():
    for frame in (2, -2):
        covered = covered_spans([_hit(2, frame, *_window_span("2", frame, 1301, 1780))], COORDS)
        # the same locus seen from the earlier window, inside the overlap
        assert rescue_is_covered(COORDS["1"], frame, *_window_span("1", frame, 1301, 1492), covered)
        # a separate exon on that window, the other strand, and a hit only 39% inside the locus
        assert not rescue_is_covered(COORDS["1"], frame, *_window_span("1", frame, 301, 600), covered)
        assert not rescue_is_covered(COORDS["1"], -frame, *_window_span("1", -frame, 1301, 1492), covered)
        assert not rescue_is_covered(COORDS["1"], frame, *_window_span("1", frame, 1001, 1492), covered)
