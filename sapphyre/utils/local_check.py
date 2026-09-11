"""Local reference check for makeref.

Flags reference sequences with a stretch that matches their closest relatives
much worse than those relatives match each other: the signature of a gene-model
error, such as a wrong exon, start or end joined to a correct core.

It replaced a filter that scored each sequence by its median distance to every
other sequence, which made real sequences from a divergent or sparsely sampled
order look like outliers. Here each sequence is compared only with its own
closest relatives, and each stretch with the rest of the same sequence, so a
lineage that is uniformly far from the rest is never flagged for that alone.

For every sequence:

1. Take its ``RELATIVES`` closest sequences from other species (BLOSUM62
   similarity over shared columns; a relative must share at least
   ``MIN_SHARED`` of the sequence's residues).
2. Slide a ``WINDOW``-residue window along it. In each window
   ``score`` is the median over relatives of the sequence's similarity to that
   relative, and ``expected`` the median over pairs of relatives of their
   similarity to each other. Both count only columns where both sides have an
   unmasked residue, so indels don't count.
3. ``gap = expected - score``. The sequence fails locally when a window's gap
   exceeds its median gap by at least ``drop``, and as a whole when the median
   gap itself is at least ``whole_gap``.

Low-complexity residues (SEG) are left out of every score. The aligner places
repeat residues arbitrarily, so column-by-column comparisons there mean nothing.
"""

from itertools import combinations
from typing import NamedTuple

import numpy as np
from Bio.Align import substitution_matrices

from .seg import seg_mask

RELATIVES = 10
WINDOW = 30
STEP = 5
MIN_SHARED = 0.5
MIN_ALIGNED = 15  # residues in a window scored against one relative (or relative pair)
MIN_VOTES = 3  # relatives (or relative pairs) needed to score a window
DEFAULT_DROP = 0.4
DEFAULT_WHOLE_GAP = 0.5

_AA = "ARNDCQEGHILKMFPSTWYV"
_GAP = ord("-")
_RELATIVE_PAIRS = list(combinations(range(RELATIVES), 2))


def _blosum_table() -> np.ndarray:
    matrix = substitution_matrices.load("BLOSUM62")
    table = np.full((256, 256), -4, dtype=np.int16)
    for a in matrix.alphabet:
        for b in matrix.alphabet:
            table[ord(a), ord(b)] = int(matrix[a][b])
    return table


_BLOSUM = _blosum_table()
_STANDARD = np.zeros(256, bool)
_STANDARD[[ord(c) for c in _AA]] = True
_AA_BYTES = np.array([ord(c) for c in _AA])
_AA_INDEX = np.full(256, -1, np.int64)
_AA_INDEX[_AA_BYTES] = np.arange(len(_AA))
# Each standard letter's score against every byte, with gaps scoring 0: relative
# selection only sums columns where the other sequence has a residue.
_SELECT_BY_AA = _BLOSUM[_AA_BYTES].astype(np.int8)
_SELECT_BY_AA[:, _GAP] = 0
_SELF_BY_AA = _BLOSUM[_AA_BYTES, _AA_BYTES].astype(np.int64)


class Failure(NamedTuple):
    kind: str  # "local" or "whole"
    value: float  # the window's excess gap for "local", the median gap for "whole"
    res_from: int  # 1-based residues of the worst window
    res_to: int


def _window_sums(values: np.ndarray, starts: np.ndarray) -> np.ndarray:
    csum = np.cumsum(values, 1, dtype=np.int64)
    sums = csum[:, starts + WINDOW - 1]
    inner = starts > 0
    sums[:, inner] -= csum[:, starts[inner] - 1]
    return sums


def _window_similarity(scores, self_scores, counted, starts) -> np.ndarray:
    """Median similarity per window across rows, NaN where too few rows have data."""
    total = _window_sums(scores, starts)
    best = _window_sums(self_scores, starts)
    counts = _window_sums(counted, starts)
    valid = counts >= MIN_ALIGNED
    # Sorting with invalid rows pushed to the end gives the same medians as
    # np.nanmedian, whose small-array path goes through masked arrays and is slow.
    values = np.where(valid, 2 * total / np.maximum(best, 1), np.inf)
    values.sort(axis=0)
    n_valid = valid.sum(0)
    windows = np.arange(values.shape[1])
    median = (values[np.maximum(n_valid - 1, 0) // 2, windows] + values[n_valid // 2, windows]) / 2
    median[n_valid < MIN_VOTES] = np.nan
    return median


def local_check(
    headers: list[str],
    seqs: list[str],
    species: list[str],
    drop: float = DEFAULT_DROP,
    whole_gap: float = DEFAULT_WHOLE_GAP,
) -> dict[str, Failure]:
    """Return the failing sequences of one aligned gene, keyed by header.

    ``seqs`` must be aligned (equal length). ``species`` names each sequence's
    species; sequences of the same species are never each other's relatives.
    """
    n = len(seqs)
    if n <= MIN_VOTES:
        return {}
    aln = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(n, -1)
    residue = aln != _GAP
    masked = np.zeros_like(residue)
    for i in range(n):
        cols = np.flatnonzero(residue[i])
        masked[i, cols] = seg_mask(aln[i, cols])
    scorable = _STANDARD[aln] & ~masked
    species_arr = np.asarray(species)
    residues_before = np.concatenate([np.zeros((n, 1), np.int64), np.cumsum(residue, 1)], 1)

    # select[a, c, j]: standard letter a's score against sequence j's column c. A
    # sequence's scores against everyone are then one contiguous copy per residue.
    select = _SELECT_BY_AA[:, aln.T]
    # Column-major residue flags; float32 dot products stay exact at these sizes.
    residue_by_col = residue.T.astype(np.float32)
    self_weights = np.zeros(aln.shape[1], np.float32)
    col_weights = np.zeros(aln.shape[1], np.float32)

    failures: dict[str, Failure] = {}
    for i in range(n):
        cols = np.flatnonzero(scorable[i])
        r = len(cols)
        if r < WINDOW + STEP:
            continue
        letters = aln[i, cols]
        aa = _AA_INDEX[letters]
        pair_scores = select[aa, cols]
        self_scores = _SELF_BY_AA[aa]

        total = pair_scores.sum(0, dtype=np.int32)
        self_weights[:] = 0
        self_weights[cols] = self_scores
        best = (self_weights @ residue_by_col).astype(np.int64)
        col_weights[:] = 0
        col_weights[cols] = 1
        shared_count = col_weights @ residue_by_col
        similarity = np.where(best > 0, total / np.maximum(best, 1), -np.inf)
        eligible = (species_arr != species_arr[i]) & (shared_count >= MIN_SHARED * r)
        similarity = np.where(eligible, similarity, -np.inf)
        relatives = np.argsort(-similarity)[:RELATIVES]
        relatives = relatives[np.isfinite(similarity[relatives])]
        k = len(relatives)
        if k < MIN_VOTES:
            continue

        starts = np.arange(0, r - WINDOW + 1, STEP)
        if starts[-1] != r - WINDOW:
            starts = np.append(starts, r - WINDOW)

        rel_letters = aln[relatives][:, cols]
        rel_scorable = scorable[relatives][:, cols]
        rel_self = _BLOSUM[rel_letters, rel_letters].astype(np.int64)
        score = _window_similarity(
            pair_scores[:, relatives].T.astype(np.int64) * rel_scorable,
            (self_scores[None, :] + rel_self) * rel_scorable,
            rel_scorable,
            starts,
        )

        pairs = [(p, q) for p, q in _RELATIVE_PAIRS if q < k]
        p_idx = np.array([p for p, _ in pairs])
        q_idx = np.array([q for _, q in pairs])
        both = rel_scorable[p_idx] & rel_scorable[q_idx]
        expected = _window_similarity(
            _BLOSUM[rel_letters[p_idx], rel_letters[q_idx]].astype(np.int64) * both,
            (rel_self[p_idx] + rel_self[q_idx]) * both,
            both,
            starts,
        )

        gap = expected - score
        finite = np.isfinite(gap)
        if finite.sum() < 2:
            continue
        median_gap = float(np.median(gap[finite]))
        excess = np.where(finite, gap - median_gap, -np.inf)
        worst = int(np.argmax(excess))
        local = excess[worst] >= drop
        if not local and median_gap < whole_gap:
            continue
        first = cols[starts[worst]]
        last = cols[starts[worst] + WINDOW - 1]
        failures[headers[i]] = Failure(
            "local" if local else "whole",
            float(excess[worst]) if local else median_gap,
            int(residues_before[i, first] + 1),
            int(residues_before[i, last] + 1),
        )
    return failures
