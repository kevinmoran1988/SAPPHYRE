"""Silent and protein-changing differences between two aligned coding sequences (Nei-Gojobori counts)."""

import math
from functools import lru_cache
from itertools import permutations, product

_BASES = "TCAG"
_CODE = dict(zip(("".join(c) for c in product(_BASES, repeat=3)),
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


@lru_cache(maxsize=None)
def _silent_sites(codon):
    """Silent sites of a codon (0 to 3)."""
    return sum(_CODE[codon[:i] + b + codon[i + 1:]] == _CODE[codon]
               for i in range(3) for b in _BASES if b != codon[i]) / 3


@lru_cache(maxsize=None)
def _changes(p, q):
    """(silent, protein-changing) differences between two codons, over the paths that avoid a stop."""
    where = [i for i in range(3) if p[i] != q[i]]
    silent = changing = paths = 0
    for order in permutations(where):
        c, s = p, 0
        for i in order:
            e = c[:i] + q[i] + c[i + 1:]
            if _CODE[e] == "*":
                break
            s += _CODE[e] == _CODE[c]
            c = e
        else:
            silent += s
            changing += len(where) - s
            paths += 1
    return (silent / paths, changing / paths) if paths else (0, len(where))


def _distance(p):
    """Jukes-Cantor distance; saturated differences count as 3."""
    return -0.75 * math.log(1 - 4 * p / 3) if p < 0.74 else 3.0


def compare_codons(a, b):
    """Compare two {column: codon} maps on their shared columns.

    Returns (codons compared, protein identity, silent differences, omega); omega is the rate of
    protein-changing over silent differences, None without a silent one."""
    n = same = 0
    sites = [0.0, 0.0]
    diffs = [0.0, 0.0]
    for col in a.keys() & b.keys():
        p, q = a[col], b[col]
        if _CODE.get(p, "*") == "*" or _CODE.get(q, "*") == "*":
            continue
        n += 1
        same += _CODE[p] == _CODE[q]
        s = (_silent_sites(p) + _silent_sites(q)) / 2
        sites[0] += s
        sites[1] += 3 - s
        if p != q:
            for k, d in enumerate(_changes(p, q)):
                diffs[k] += d
    if not n:
        return 0, 0.0, 0.0, None
    omega = None
    if diffs[0] and sites[0] and sites[1]:
        omega = _distance(diffs[1] / sites[1]) / _distance(diffs[0] / sites[0])
    return n, same / n, diffs[0], omega


def has_stop(codons):
    """True if a {column: codon} map holds a stop codon."""
    return any(_CODE.get(c) == "*" for c in codons.values())