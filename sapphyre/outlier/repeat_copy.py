"""Repeat copies: alternatives built from many near-identical copies of their base row's exons."""
from __future__ import annotations

from collections import defaultdict
from typing import Callable, Iterable, List, Optional, Set, Tuple

from sapphyre_tools import repeat_copy_matches

MIN_IDENTITY = 0.90
MIN_COVER = 0.90
PARTIAL_MAX = 0.8
MIN_PARTIAL_COPIES = 2
MIN_SAME_COPIES = 4
MIN_UNIT_NT = 30


def detect_repeat_copies(rows: Iterable[Tuple[str, str, str, List[str]]],
                         seq_of: Callable[[str], Optional[str]], threads: int = 1) -> Set[str]:
    """Ids of rows (id, family, cluster index, nodes) adding a partial copy of a base exon with >= 2, or a same-length one with >= 4."""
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
        for node, (ex, ident, cover, ratio) in best.items():
            if ex >= 0 and ident >= MIN_IDENTITY and cover >= MIN_COVER:
                copies[(ex, ratio < PARTIAL_MAX)].add(node)

        def is_repeat(node):
            ex, ident, cover, ratio = best[node]
            if ex < 0 or ident < MIN_IDENTITY or cover < MIN_COVER:
                return False
            if ratio < PARTIAL_MAX:
                return len(copies[(ex, True)]) >= MIN_PARTIAL_COPIES
            return len(copies[(ex, False)]) >= MIN_SAME_COPIES

        out.update(rid for rid, ns in added.items() if any(is_repeat(n) for n in ns))
    return out
