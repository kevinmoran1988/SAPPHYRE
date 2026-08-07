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

Tie-break: when two split positions yield the same score, the later
position wins (``>=`` comparison), so A keeps as much window as it
legitimately scores for.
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
    if not ref_seqs:
        return defaultdict(Counter)
    length = len(ref_seqs[0])
    for seq in ref_seqs:
        if len(seq) != length:
            # Ragged lengths: fall back to the exact row-wise build.
            columns: Dict[int, Counter] = defaultdict(Counter)
            for seq2 in ref_seqs:
                start, end = find_index_pair(seq2, "-")
                for i, bp in enumerate(seq2[start:end], start):
                    columns[i][bp] += 1
            return columns

    # Column-wise fast path for the usual equal-length MSA.  For any ref,
    # find_index_pair(seq, "-") gives its [start, end) residue window; every
    # position outside that window is a "-" by definition.  So a full-column
    # Counter already holds the correct non-gap counts, and its gap count only
    # over-counts by the number of refs whose window excludes that column
    # (leading/trailing gaps).  A difference array yields that per-column
    # "outside" count; subtracting it restores the windowed gap count.  Columns
    # spanned by no ref end up empty and are dropped, exactly as before.
    diff = [0] * (length + 1)
    for seq in ref_seqs:
        start, end = find_index_pair(seq, "-")
        if start > 0:
            diff[0] += 1
            diff[start] -= 1
        if end < length:
            diff[end] += 1
            diff[length] -= 1

    columns: Dict[int, Counter] = defaultdict(Counter)
    running = 0
    col_idx = 0
    for col_chars in zip(*ref_seqs):
        running += diff[col_idx]
        counts = Counter(col_chars)
        if running:
            dash = counts.get("-", 0) - running
            if dash > 0:
                counts["-"] = dash
            elif "-" in counts:
                del counts["-"]
        if counts:
            columns[col_idx] = counts
        col_idx += 1
    return columns


REF_COL_THRESHOLD = 0.33


def conserved_ref_columns(
    ref_columns: Dict[int, Counter],
    threshold: float = REF_COL_THRESHOLD,
) -> set:
    """Return the set of MSA columns where >= ``threshold`` of spanning
    refs have a non-gap residue.

    Use this instead of the union of any-ref-has-data columns whenever
    you intend to measure candidate coverage against the reference: an
    outlier ref's long tail should not contribute equal weight to a
    column where 90% of refs agree.
    """
    conserved = set()
    for col, counts in ref_columns.items():
        total = sum(counts.values())
        if total <= 0:
            continue
        occupied = total - counts.get("-", 0)
        if occupied / total >= threshold:
            conserved.add(col)
    return conserved


def cluster_row_metrics(member_seqs, ref_coords, median_ref_len):
    """Per-row coverage and ambiguity for a single isoform/cluster row.

    Single source of truth shared by resolve, blosum, and exonfinder. Given a
    row's OWN MSA-aligned member sequences, returns
    ``(coverage, ambiguous_positions, ambiguous_fraction)``:

    * ``coverage = |data_cols ∩ ref_coords| / median_ref_len`` -- fraction of a
      typical reference the row covers, counting only conserved-reference
      columns (``ref_coords`` from :func:`conserved_ref_columns`). ``data_cols``
      is the union of columns any member occupies with a residue ('-' and '.'
      are gaps, so 'X' counts as data).
    * ambiguity spans ALL ``data_cols`` (NOT ref-anchored): a column is
      ambiguous when >= 2 members carry a residue and they disagree.

    Returns ``None`` when there are no members or ``median_ref_len <= 0``.
    ``cluster_gene`` keeps its own pooled variant for the whole-cluster
    keep/kick gate; this is only for the per-row CSV columns.
    """
    if not member_seqs or median_ref_len <= 0:
        return None
    data_cols = set()
    for s in member_seqs:
        for i, ch in enumerate(s):
            if ch not in "-.":
                data_cols.add(i)
    coverage = len(data_cols & ref_coords) / median_ref_len
    total = len(data_cols)
    if total == 0:
        return coverage, 0, 0.0
    ambig = 0
    lens = [len(s) for s in member_seqs]
    if min(lens) == max(lens):
        # Uniform-length MSA rows (the common case): the col < len(s) guard is
        # always satisfied, so drop it.  Track the first non-gap residue plus a
        # "saw a different one" flag instead of building a set per column --
        # that flag is True iff there are >= 2 distinct residues.
        for col in data_cols:
            first = None
            support = 0
            distinct = False
            for s in member_seqs:
                ch = s[col]
                if ch not in "-.":
                    support += 1
                    if first is None:
                        first = ch
                    elif ch != first:
                        distinct = True
            if distinct and support >= 2:
                ambig += 1
    else:
        # Ragged rows keep the per-cell length guard.
        seqs_lens = list(zip(member_seqs, lens))
        for col in data_cols:
            first = None
            support = 0
            distinct = False
            for s, ln in seqs_lens:
                if col < ln:
                    ch = s[col]
                    if ch not in "-.":
                        support += 1
                        if first is None:
                            first = ch
                        elif ch != first:
                            distinct = True
            if distinct and support >= 2:
                ambig += 1
    return coverage, ambig, ambig / total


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
        ref_col = ref_columns[col] if col in ref_columns else _EMPTY_COUNTER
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

    highest_score = float("-inf")
    highest_scoring_pos = overlap_start
    for i in range(overlap_start, overlap_end + 1):
        j = i - overlap_start
        score = pref_a[j] + (total_b - pref_b[j])
        if score >= highest_score:
            highest_score = score
            highest_scoring_pos = i

    return highest_scoring_pos


# Defaults for module detection, matching genome_resolve / directional_cluster
# (see sapphyre/utils/directional_cluster.py _MIN_MODULE_OVERLAP / _MIN_INTRON_BP).
_MODULE_MIN_SIZE_RATIO = 0.75
_MODULE_MIN_INTRON_BP = 15
_MODULE_MIN_OVERLAP = 0.80


def is_module_pair(
    seq_a: str,
    seq_b: str,
    parent_a: str,
    gpos_a: int,
    parent_b: str,
    gpos_b: int,
    min_size_ratio: float = _MODULE_MIN_SIZE_RATIO,
    min_intron_bp: int = _MODULE_MIN_INTRON_BP,
    min_module_overlap: float = _MODULE_MIN_OVERLAP,
) -> bool:
    """Return True if two MSA-aligned sequences look like module exons.

    Mirrors ``genome_resolve._is_module_pair``:

    * same parent contig
    * genomic distance >= ``min_intron_bp`` (one intron apart)
    * comparable data content (size ratio >= ``min_size_ratio``)
    * reciprocal MSA-data-column overlap >= ``min_module_overlap`` (of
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
    return (overlap / smaller) >= min_module_overlap


def detect_module_slots(
    members: List[str],
    records_map: Dict[str, str],
    header_to_gff: Callable[[str], Optional[Tuple[str, int, str]]],
    min_size_ratio: float = _MODULE_MIN_SIZE_RATIO,
    min_intron_bp: int = _MODULE_MIN_INTRON_BP,
    min_module_overlap: float = _MODULE_MIN_OVERLAP,
) -> List[List[str]]:
    """Pairwise-detect module pairs and union-find them into slots.

    Inputs:
        members: candidate headers to consider (one cluster's worth).
        records_map: header -> MSA-aligned sequence.
        header_to_gff: header -> (parent, gpos, strand) or None.

    Returns: list of slots (size >= 2).  Each slot is sorted by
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

    # Precompute each header's gff once (O(n)) instead of recomputing it
    # inside the pairwise loop (O(n^2)) and again below.
    gff = {h: header_to_gff(h) for h in members}

    for i in range(len(members)):
        hi = members[i]
        gi = gff[hi]
        seq_i = records_map.get(hi)
        if gi is None or seq_i is None:
            continue
        parent_i, gpos_i, _strand_i = gi
        for j in range(i + 1, len(members)):
            hj = members[j]
            gj = gff[hj]
            seq_j = records_map.get(hj)
            if gj is None or seq_j is None:
                continue
            parent_j, gpos_j, _strand_j = gj
            if is_module_pair(
                seq_i, seq_j,
                parent_i, gpos_i,
                parent_j, gpos_j,
                min_size_ratio, min_intron_bp, min_module_overlap,
            ):
                union(hi, hj)

    slots_dict: Dict[str, List[str]] = defaultdict(list)
    for h in members:
        slots_dict[find(h)].append(h)

    result: List[List[str]] = []
    for slot in slots_dict.values():
        if len(slot) < 2:
            continue
        is_minus = any(
            (gff[h] or ("", 0, "+"))[2] == "-"
            for h in slot
        )
        slot_sorted = sorted(
            slot,
            key=lambda h: (gff[h] or ("", 0, "+"))[1],
            reverse=is_minus,
        )
        result.append(slot_sorted)
    return result
