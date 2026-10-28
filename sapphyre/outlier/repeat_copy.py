"""Repeat copies: alternatives built from many near-identical copies of their base row's exons."""
from __future__ import annotations

from collections import defaultdict
from typing import Callable, Iterable, List, Optional, Set, Tuple

from sapphyre_tools import repeat_copy_matches

MIN_IDENTITY = 0.90
MIN_COVER = 0.90
PARTIAL_MAX = 0.8
MIN_SAME_COPIES = 4
SIBLING_IDENTITY = 0.85
LOCUS_IDENTITY = 0.80    # a partial copy in a locus that already has repeat copies
MIN_UNIT_NT = 30


def detect_repeat_copies(rows: Iterable[Tuple[str, str, str, List[str]]],
                         seq_of: Callable[[str], Optional[str]], threads: int = 1) -> Set[str]:
    """Ids of rows (id, family, cluster index, nodes) adding a partial copy of a base exon, a same-length one with >= 4, or a looser copy beside them."""
    groups = defaultdict(list)
    for rid, fam, idx, nodes in rows:
        groups[(fam, str(idx).split("_")[0])].append((rid, str(idx), nodes))
    jobs, meta = [], []
    for grp in groups.values():
        base = next((g for g in grp if "_" not in g[1]), None)
        alts = [g for g in grp if "_" in g[1]]
        if base is None or not alts:
            continue
        exons = [s for s in (seq_of(n) for n in base[2]) if s]
        added = {rid: [n for n in nodes if n not in base[2]] for rid, _, nodes in alts}
        units = sorted({s for ns in added.values() for n in ns if (s := seq_of(n)) and len(s) >= MIN_UNIT_NT})
        if exons and units:
            jobs.append((exons, units))
            meta.append((added, units))
    out: Set[str] = set()
    # each unit's best match among its base row's exons: (exon or -1, identity, cover, length ratio)
    for (added, units), matches in zip(meta, repeat_copy_matches(jobs, threads)):
        by_seq = dict(zip(units, matches))
        best = {n: by_seq.get(seq_of(n), (-1, 0.0, 0.0, 0.0)) for ns in added.values() for n in ns}
        copies = defaultdict(set)   # (base exon, partial) -> copy nodes
        by_rows = defaultdict(set)  # (base exon, partial) -> rows holding a copy
        for rid, ns in added.items():
            for node in ns:
                ex, ident, cover, ratio = best[node]
                if ex >= 0 and ident >= MIN_IDENTITY and cover >= MIN_COVER:
                    copies[(ex, ratio <= PARTIAL_MAX)].add(node)
                    by_rows[(ex, ratio <= PARTIAL_MAX)].add(rid)

        def is_repeat(node):
            ex, ident, cover, ratio = best[node]
            if ex < 0 or ident < MIN_IDENTITY or cover < MIN_COVER:
                return False
            return ratio <= PARTIAL_MAX or len(copies[(ex, False)]) >= MIN_SAME_COPIES

        # siblings decide together: in a locus with repeat copies, a looser copy of a base exon another row copies
        def is_sibling_copy(rid, node):
            ex, ident, cover, ratio = best[node]
            return ex >= 0 and ident >= SIBLING_IDENTITY and cover >= MIN_COVER and bool(
                by_rows[(ex, ratio <= PARTIAL_MAX)] - {rid})

        def is_locus_copy(node):
            ex, ident, cover, ratio = best[node]
            return ex >= 0 and ident >= LOCUS_IDENTITY and cover >= MIN_COVER and ratio <= PARTIAL_MAX

        tagged = {rid for rid, ns in added.items() if any(is_repeat(n) for n in ns)}
        if tagged:
            tagged |= {rid for rid, ns in added.items() if any(is_sibling_copy(rid, n) or is_locus_copy(n) for n in ns)}
        out |= tagged
    return out
