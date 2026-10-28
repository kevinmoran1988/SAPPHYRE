"""Intron read-through at a junction (a hit past its donor or before its acceptor), with splice sites scored as in sites.rs."""

import math

# A C G T, as in sites.rs
_SS5 = [[28, 40, 17, 14], [59, 14, 13, 14], [8, 5, 81, 6], [0, 0, 100, 0], [0, 0, 0, 100],
        [54, 2, 42, 2], [74, 8, 11, 8], [5, 6, 85, 4], [16, 18, 21, 45]]
_SS5_AFTER = 3
_SS3 = [[24, 16, 11, 48], [24, 16, 11, 50], [22, 16, 11, 52], [20, 16, 10, 54], [20, 18, 9, 53],
        [19, 19, 10, 51], [21, 19, 11, 49], [21, 17, 12, 50], [10, 14, 6, 70], [9, 14, 4, 73],
        [27, 13, 21, 39], [4, 58, 0, 38], [100, 0, 0, 0], [0, 0, 100, 0], [31, 14, 41, 14]]
_SS3_LAST = 13
_BASE = {"A": 0, "C": 1, "G": 2, "T": 3}
_DONOR_MIN, _ACCEPTOR_MIN = 4.0, 0.0   # exonfill's lead-exon site floors (gate.rs)
_MIN_OVERLAP = 5                      # residues of a record's end on the next record's columns
_MAX_TAIL, _MAX_HEAD = 40, 20          # codons read past a donor / before an acceptor
_FLANK = 16                            # genome read past a record's end / before its start
_SPILL_CODONS = 6                      # codons of b's read-in past a's columns (spill)
_COMP = str.maketrans("ACGTN", "TGCAN")


def _lod(f):
    return math.log((1 + f) / 26) * 1.5


_LOD5 = [[_lod(f) for f in row] for row in _SS5]
_LOD3 = [[_lod(f) for f in row] for row in _SS3]


def _score(s, start, table):
    t = 0.0
    for i, row in enumerate(table):
        j = start + i
        if 0 <= j < len(s) and s[j] in _BASE:
            t += row[_BASE[s[j]]]
    return float(math.floor(t + 0.5) if t >= 0 else math.ceil(t - 0.5))


def donor_score(s, g):
    """Donor score of the GT whose G is at s[g]."""
    return _score(s, g - _SS5_AFTER, _LOD5)


def acceptor_score(s, g):
    """Acceptor score of the AG whose G is at s[g]."""
    return _score(s, g - _SS3_LAST, _LOD3)


def _flank(genome, loc, after):
    """_FLANK bases of genome just after (or before) a record, on its strand."""
    sc, lo, hi, st = loc
    # past a '+' record's end, or before a '-' record's start, is its high side
    try:
        if (st == "+") == after:
            s = genome.fetch(sc, hi + 1, hi + _FLANK)
        else:
            s = genome.fetch(sc, max(1, lo - _FLANK), lo - 1)
    except (KeyError, ValueError):
        return ""
    s = s.upper()
    return s if st == "+" else s[::-1].translate(_COMP)


def read_through(a, b, genome, acceptor_min=_ACCEPTOR_MIN, max_tail=_MAX_TAIL, max_head=_MAX_HEAD, spill=False, min_intron=0):
    """(columns of a past its donor, columns of b before its acceptor) when a's end runs onto b's
    columns and a scored donor in a is in phase with a scored acceptor at b's start; None otherwise.
    a and b: (columns, ungapped nt, (scaffold, start, end, strand)), a before b in the protein.
    spill: the donor may sit at or just past a's end (a hit stopping short of its site) and b's head may read in
    up to _SPILL_CODONS codons past a's columns."""
    a_cols, a_nt, a_loc = a
    b_cols, b_nt, b_loc = b
    if a_loc[0] != b_loc[0] or a_loc[3] != b_loc[3] or len(a_nt) != 3 * len(a_cols) or len(b_nt) != 3 * len(b_cols):
        return None
    bset = set(b_cols)
    ov = [k for k, c in enumerate(a_cols) if c in bset]
    if len(ov) < _MIN_OVERLAP:
        return None
    nh = 0
    while nh < len(b_cols) and b_cols[nh] <= a_cols[-1]:
        nh += 1
    a_ext = a_nt + _flank(genome, a_loc, True)
    pre = _flank(genome, b_loc, False)
    b_ext = pre + b_nt
    best = None
    for x in range(3 * ov[0], len(a_nt) + (_FLANK - 2 if spill else 0)):
        if a_ext[x:x + 2] != "GT" or len(a_nt) - x > 3 * max_tail:
            continue
        ds = donor_score(a_ext, x)
        if ds < _DONOR_MIN:
            continue
        for g in range(len(pre) - 1, min(len(b_ext) - 1, len(pre) + 3 * min(nh + (_SPILL_CODONS if spill else 0), max_head))):
            if b_ext[g - 1:g + 1] != "AG":
                continue
            y = g + 1 - len(pre)           # first exon base, in b's nt
            if (x - y) % 3:
                continue
            # genomic intron between the donor and the acceptor
            if min_intron and ((b_loc[1] + y) - (a_loc[1] + x) if a_loc[3] == "+" else (a_loc[2] - x) - (b_loc[2] - y)) < min_intron:
                continue
            acs = acceptor_score(b_ext, g)
            if acs < acceptor_min:
                continue
            keep_a, from_b = min(x // 3, len(a_cols)), max(0, -(-y // 3))
            if keep_a == 0 or from_b >= len(b_cols):
                continue
            left = len(set(a_cols[:keep_a]) & set(b_cols[from_b:]))
            key = (left >= _MIN_OVERLAP, -(ds + acs))
            if best is None or key < best[0]:
                best = (key, keep_a, from_b)
    if best is None or best[0][0]:
        return None
    return set(a_cols[best[1]:]), set(b_cols[:best[2]])
