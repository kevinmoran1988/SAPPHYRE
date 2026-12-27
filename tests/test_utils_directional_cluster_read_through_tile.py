"""Two halves of one module that overlap by reading into the intron between them (Arrhopalites Dscam1 exon 9, modules 1 and 11)."""

from collections import Counter

import pytest

import sapphyre.utils.alt_splice_cluster as asc
from sapphyre.utils.directional_cluster.core import quick_rec
from sapphyre.utils.directional_cluster.detection import _coalesce_split_fragments, _flag_module_pseudogenes

REF = {c: Counter({"W": 5}) for c in range(300)}


def _rec(node, good, bad, lo, hi, strand="+"):
    """Matches the references (W) in columns good, reads as noise (G) in columns bad; genomic lo..hi."""
    seq = "".join("W" if c in good else "G" if c in bad else "-" for c in range(300))
    cols = sorted(set(good) | set(bad))
    rec = quick_rec(f"g|x|y|NODE_{node}|1", 1 if strand == "+" else -1, seq, cols[0], cols[-1] + 1, lo, "c1")
    return rec, (rec.node, (cols, "NNN" * len(cols), ("c1", lo, hi, strand)))


@pytest.fixture
def context():
    def use(*recs):
        asc.set_read_through_context(dict(x[1] for x in recs), object())
        return [x[0] for x in recs]
    yield use
    asc.set_read_through_context(None, None)


def _module_1(gap=70, noise=True, strand="+"):
    # 86 columns, the last 10 read into the intron; the other half's 26 columns, the first 3 before its acceptor
    a_bad, b_bad = (range(176, 186), range(173, 176)) if noise else ((), ())
    a = (set(range(100, 186)) - set(a_bad), a_bad)
    b = (set(range(173, 199)) - set(b_bad), b_bad)
    if strand == "+":
        return _rec(10, *a, 10_000, 10_257), _rec(11, *b, 10_258 + gap, 10_335 + gap)
    return _rec(10, *a, 10_000, 10_257, "-"), _rec(11, *b, 9_999 - gap - 77, 9_999 - gap, "-")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_two_halves_with_no_room_for_a_second_module_are_one(context, strand):
    slot, trims = context(*_module_1(strand=strand)), {}
    assert _coalesce_split_fragments(slot, REF, trims) == [slot]
    assert trims == {slot[0].node: set(range(176, 186)), slot[1].node: set(range(173, 176))}


def test_a_module_of_its_own_fits_between_them(context):
    # the second lacks 73 columns, 219 nt; with 219 nt before it, it may be a module whose beginning was not found
    slot = context(*_module_1(gap=219))
    assert _coalesce_split_fragments(slot, REF, {}) == [[slot[0]], [slot[1]]]


def test_alternatives_that_both_read_well_stay_apart(context):
    slot, trims = context(*_module_1(noise=False)), {}
    assert _coalesce_split_fragments(slot, REF, trims) == [[slot[0]], [slot[1]]] and trims == {}


def test_records_sharing_most_of_their_columns_stay_apart(context):
    # DscamOUT (Stylops): a long exon and a copy of its second half, 99 shared columns, the copy reading poorly
    a = _rec(20, set(range(29, 199)), (), 10_000, 10_509)
    b = _rec(21, set(range(180, 208)), range(100, 180), 10_582, 10_905)
    slot = context(a, b)
    assert _coalesce_split_fragments(slot, REF, {}) == [[slot[0]], [slot[1]]]


def test_without_the_genome_nothing_changes():
    slot = [x[0] for x in _module_1()]
    assert _coalesce_split_fragments(slot, REF, {}) == [[slot[0]], [slot[1]]]


def test_the_short_half_is_not_flagged_as_a_fragment(context):
    (a, b), full = _module_1(), _rec(12, set(range(100, 199)), (), 11_000, 11_296)
    slot = context(a, b, full)
    assert _coalesce_split_fragments(slot, REF, {}) == [slot[:2], [slot[2]]]
    assert _flag_module_pseudogenes([slot], REF) == set()
    assert _flag_module_pseudogenes([slot]) == {"11"}