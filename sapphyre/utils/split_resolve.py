"""Split-point calculation for overlapping aligned candidates.

Shared by genome_resolve and exonfinder to resolve MSA-column overlaps
between candidate sequences. The split maximises the combined BLOSUM-ish
score (ref-consensus presence count) of the left half of one candidate
and the right half of the other.
"""
from __future__ import annotations

from typing import Dict, List, Sequence


def _score(letter: str, ref_col: Sequence[str]) -> int:
    """Score a residue against a reference consensus column.

    Presence count of *letter* in ref_col, with gaps penalised.  Matches
    the scoring used historically in genome_resolve.calculate_split.
    """
    score = ref_col.count(letter) if letter in ref_col else -1
    if letter == "-":
        score -= 1
    return score


def calculate_split(
    seq_a: str,
    seq_b: str,
    overlap_start: int,
    overlap_end: int,
    ref_consensus: Dict[int, List[str]],
) -> int:
    """Find the optimal split column between two overlapping aligned seqs.

    Returns the MSA column index ``split`` in ``[overlap_start, overlap_end]``
    that maximises::

        score(seq_a on [overlap_start, split))
        + score(seq_b on [split, overlap_end))

    i.e. ``seq_a`` keeps the left half up to but not including ``split``
    and ``seq_b`` keeps the right half from ``split`` onwards.  Ties
    prefer the later position.

    ``ref_consensus`` maps an MSA column index to a list of residues
    (one per reference sequence at that column) used for scoring.
    """
    L = overlap_end - overlap_start
    if L <= 0:
        return overlap_start

    contrib_a = [0] * L
    contrib_b = [0] * L
    for j, x in enumerate(range(overlap_start, overlap_end)):
        ra = ref_consensus[x]
        contrib_a[j] = _score(seq_a[x], ra)
        contrib_b[j] = _score(seq_b[x], ra)

    pref_a = [0] * (L + 1)
    pref_b = [0] * (L + 1)
    for i in range(L):
        pref_a[i + 1] = pref_a[i] + contrib_a[i]
        pref_b[i + 1] = pref_b[i] + contrib_b[i]

    total_b = pref_b[L]

    highest_score = -1
    highest_scoring_pos = overlap_start
    for i in range(overlap_start, overlap_end + 1):
        j = i - overlap_start
        score = pref_a[j] + (total_b - pref_b[j])
        if score >= highest_score:
            highest_score = score
            highest_scoring_pos = i

    return highest_scoring_pos
