"""Shared split-point calculator for resolve and exonfinder.

Both callers face the same problem: two aligned sequences overlap on
some MSA window, and we need to pick a column ``k`` in that window
where seq_a yields to seq_b so that the combined score against the
reference consensus is maximised.  Historically each caller owned a
near-duplicate of this routine; this module is the single source of
truth.

Scoring rule (mirrors ``genome_resolve._score`` verbatim):

* ``ref_columns[col]`` is the per-column ``Counter`` of reference
  characters, gaps included.  Build it with :func:`build_ref_columns`.
* For a candidate letter present in ``ref_columns[col]``: score is the
  count of that letter in the column.
* For a candidate letter absent from ``ref_columns[col]``: score is
  ``-1``.
* For a candidate gap ("-"): score starts from the above (count or
  -1) and then takes an additional ``-1``.

Tie-break: when two split positions yield the same score, the
EARLIER position wins (``>`` comparison). When A and B carry
identical residues across the trailing part of an overlap, the
score plateaus; cutting at the start of the plateau lets B keep
the agreeing tail (which it depends on for its native span past
the overlap) instead of donating those columns to A.
"""

from collections import Counter, defaultdict
from typing import Callable, Dict, List, Optional, Tuple

from sapphyre_tools import find_index_pair


_EMPTY_COUNTER: Counter = Counter()


def build_ref_columns(ref_seqs: List[str]) -> Dict[int, Counter]:
    """Return ``{msa_col: Counter(ref_chars)}`` including gaps.

    Only the residue-spanning window of each ref (between the first
    and last non-gap position) contributes.
    """
    columns: Dict[int, Counter] = defaultdict(Counter)
    for seq in ref_seqs:
        start, end = find_index_pair(seq, "-")
        for i, bp in enumerate(seq[start:end], start):
            columns[i][bp] += 1
    return columns


def _score(letter: str, ref_counts: Counter) -> int:
    score = ref_counts[letter] if letter in ref_counts else -1
    if letter == "-":
        score -= 1
    return score


def calculate_split(
    seq_a: str,
    seq_b: str,
    overlap_start: int,
    overlap_end: int,
    ref_columns: Dict[int, Counter],
) -> Tuple[int, int, int]:
    """Pick the optimal handoff column in ``[overlap_start, overlap_end]``.

    Returns ``(seam, dz_start, dz_end)``:

    * ``seam`` is the absolute MSA column k.  Columns ``[dz_start, k)``
      stay with seq_a; ``[k, dz_end)`` go to seq_b.
    * ``[dz_start, dz_end)`` is the disagreement zone within the
      overlap.  Callers must restrict their trims to this zone so
      neither sequence loses agreement columns.
    * For full-agreement overlaps, ``dz_start == dz_end`` and the
      caller should trim nothing.
    """
    L = overlap_end - overlap_start
    if L <= 0:
        return overlap_start, overlap_start, overlap_start

    # Shrink to disagreement zone.
    dz_start = overlap_start
    while dz_start < overlap_end and seq_a[dz_start] == seq_b[dz_start]:
        dz_start += 1
    dz_end = overlap_end
    while dz_end > dz_start and seq_a[dz_end - 1] == seq_b[dz_end - 1]:
        dz_end -= 1

    if dz_start >= dz_end:
        return overlap_start, dz_start, dz_start

    DL = dz_end - dz_start
    contrib_a = [0] * DL
    contrib_b = [0] * DL
    for j, col in enumerate(range(dz_start, dz_end)):
        ref_col = ref_columns[col] if col in ref_columns else _EMPTY_COUNTER
        ca = seq_a[col] if col < len(seq_a) else "-"
        cb = seq_b[col] if col < len(seq_b) else "-"
        contrib_a[j] = _score(ca, ref_col)
        contrib_b[j] = _score(cb, ref_col)

    pref_a = [0] * (DL + 1)
    pref_b = [0] * (DL + 1)
    for i in range(DL):
        pref_a[i + 1] = pref_a[i] + contrib_a[i]
        pref_b[i + 1] = pref_b[i] + contrib_b[i]

    total_b = pref_b[DL]

    # Earliest tied position wins (> not >=): if cumulative score
    # plateaus inside the zone, prefer the earlier seam so B keeps more.
    highest_score = -1
    highest_scoring_pos = dz_start
    for i in range(dz_start, dz_end + 1):
        j = i - dz_start
        score = pref_a[j] + (total_b - pref_b[j])
        if score > highest_score:
            highest_score = score
            highest_scoring_pos = i

    return highest_scoring_pos, dz_start, dz_end


# Defaults for cassette detection, matching genome_resolve / directional_cluster
# (see sapphyre/utils/directional_cluster.py _MIN_CASSETTE_OVERLAP / _MIN_INTRON_BP).
_CASSETTE_MIN_SIZE_RATIO = 0.75
_CASSETTE_MIN_INTRON_BP = 15
_CASSETTE_MIN_OVERLAP = 0.80


def is_cassette_pair(
    seq_a: str,
    seq_b: str,
    parent_a: str,
    gpos_a: int,
    parent_b: str,
    gpos_b: int,
    min_size_ratio: float = _CASSETTE_MIN_SIZE_RATIO,
    min_intron_bp: int = _CASSETTE_MIN_INTRON_BP,
    min_cassette_overlap: float = _CASSETTE_MIN_OVERLAP,
) -> bool:
    """Return True if two MSA-aligned sequences look like cassette exons.

    Mirrors ``genome_resolve._is_cassette_pair``:

    * same parent scaffold / contig
    * genomic distance >= ``min_intron_bp`` (one intron apart)
    * comparable data content (size ratio >= ``min_size_ratio``)
    * reciprocal MSA-data-column overlap >= ``min_cassette_overlap`` (of
      the smaller member)
    """
    if parent_a != parent_b:
        return False
    if abs(gpos_a - gpos_b) < min_intron_bp:
        return False

    a_start, a_end = find_index_pair(seq_a, "-")
    b_start, b_end = find_index_pair(seq_b, "-")

    coords_a = {
        i for i, c in enumerate(seq_a[a_start:a_end], a_start) if c != "-"
    }
    coords_b = {
        i for i, c in enumerate(seq_b[b_start:b_end], b_start) if c != "-"
    }

    if not coords_a or not coords_b:
        return False

    smaller = min(len(coords_a), len(coords_b))
    larger = max(len(coords_a), len(coords_b))
    if smaller / larger < min_size_ratio:
        return False

    overlap = len(coords_a & coords_b)
    return (overlap / smaller) >= min_cassette_overlap


def detect_cassette_groups(
    members: List[str],
    records_map: Dict[str, str],
    header_to_gff: Callable[[str], Optional[Tuple[str, int, str]]],
    min_size_ratio: float = _CASSETTE_MIN_SIZE_RATIO,
    min_intron_bp: int = _CASSETTE_MIN_INTRON_BP,
    min_cassette_overlap: float = _CASSETTE_MIN_OVERLAP,
) -> List[List[str]]:
    """Pairwise-detect cassette pairs and union-find them into groups.

    Inputs:
        members: candidate headers to consider (one cluster's worth).
        records_map: header -> MSA-aligned sequence.
        header_to_gff: header -> (parent, gpos, strand) or None.

    Returns: list of groups (size >= 2).  Each group is sorted by
    genomic start, reversed on minus strand, so the first member is the
    genomic-first representative -- same rule genome_resolve uses to
    pick its rep.
    """
    parent = {h: h for h in members}

    def find(h: str) -> str:
        while parent[h] != h:
            parent[h] = parent[parent[h]]
            h = parent[h]
        return h

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for i in range(len(members)):
        hi = members[i]
        gi = header_to_gff(hi)
        seq_i = records_map.get(hi)
        if gi is None or seq_i is None:
            continue
        parent_i, gpos_i, _strand_i = gi
        for j in range(i + 1, len(members)):
            hj = members[j]
            gj = header_to_gff(hj)
            seq_j = records_map.get(hj)
            if gj is None or seq_j is None:
                continue
            parent_j, gpos_j, _strand_j = gj
            if is_cassette_pair(
                seq_i, seq_j,
                parent_i, gpos_i,
                parent_j, gpos_j,
                min_size_ratio, min_intron_bp, min_cassette_overlap,
            ):
                union(hi, hj)

    groups_dict: Dict[str, List[str]] = defaultdict(list)
    for h in members:
        groups_dict[find(h)].append(h)

    result: List[List[str]] = []
    for group in groups_dict.values():
        if len(group) < 2:
            continue
        is_minus = any(
            (header_to_gff(h) or ("", 0, "+"))[2] == "-"
            for h in group
        )
        group_sorted = sorted(
            group,
            key=lambda h: (header_to_gff(h) or ("", 0, "+"))[1],
            reverse=is_minus,
        )
        result.append(group_sorted)
    return result
