"""Shared split-point calculator for resolve and exonfinder.

Both callers face the same problem: two aligned sequences overlap on
some MSA window, and we need to pick a column ``k`` in that window
where seq_a yields to seq_b so that the combined score against the
reference consensus is maximised.  Historically each caller owned a
near-duplicate of this routine; this module is the single source of
truth.

Scoring rule (mirrors ``genome_resolve._score`` verbatim):

* ``ref_columns[col]`` is the raw list of reference characters at MSA
  column ``col``, gaps included.  Build it with :func:`build_ref_columns`.
* For a candidate letter present in ``ref_columns[col]``: score is the
  count of that letter in the column.
* For a candidate letter absent from ``ref_columns[col]``: score is
  ``-1``.
* For a candidate gap ("-"): score starts from the above (count or
  -1) and then takes an additional ``-1``.

Tie-break: when two split positions yield the same score, the later
position wins (``>=`` comparison), so A keeps as much window as it
legitimately scores for.
"""

from collections import defaultdict
from typing import Dict, List

from sapphyre_tools import find_index_pair


def build_ref_columns(ref_seqs: List[str]) -> Dict[int, List[str]]:
    """Return ``{msa_col: [ref_char, ...]}`` including gaps.

    Only the residue-spanning window of each ref (between the first
    and last non-gap position) contributes, matching the pre-existing
    build loop in ``genome_resolve.log_resolved_consensus``.
    """
    columns: Dict[int, List[str]] = defaultdict(list)
    for seq in ref_seqs:
        start, end = find_index_pair(seq, "-")
        for i, bp in enumerate(seq[start:end], start):
            columns[i].append(bp)
    return columns


def _score(letter: str, ref_col: List[str]) -> int:
    score = ref_col.count(letter) if letter in ref_col else -1
    if letter == "-":
        score -= 1
    return score


def calculate_split(
    seq_a: str,
    seq_b: str,
    overlap_start: int,
    overlap_end: int,
    ref_columns: Dict[int, List[str]],
) -> int:
    """Pick the optimal handoff column in ``[overlap_start, overlap_end]``.

    Columns ``[overlap_start, k)`` stay with seq_a; ``[k, overlap_end)``
    go to seq_b.  Returns the absolute MSA column k.
    """
    L = overlap_end - overlap_start
    if L <= 0:
        return overlap_start

    contrib_a = [0] * L
    contrib_b = [0] * L
    for j, col in enumerate(range(overlap_start, overlap_end)):
        ref_col = ref_columns[col] if col in ref_columns else []
        ca = seq_a[col] if col < len(seq_a) else "-"
        cb = seq_b[col] if col < len(seq_b) else "-"
        contrib_a[j] = _score(ca, ref_col)
        contrib_b[j] = _score(cb, ref_col)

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
