"""SEG low-complexity masking for protein sequences.

A numpy port of NCBI SEG (Wootton & Federhen 1993, as in BLAST+ blast_seg.c)
with segmasker's defaults: window 12, trigger entropy <= 2.2 bits, extension
<= 2.5 bits, maxtrim 100, at most 2 non-standard residues per window.

1. Every 12-residue window gets a Shannon entropy.
2. A window at or under the trigger starts a segment, which extends left and
   right over neighbouring windows at or under the extension cutoff.
3. The segment is trimmed to its sub-window whose composition is least likely
   by chance. If trimming drops the trigger window, the trimmed-off left part
   is searched again.

Ties: windows with equal composition probability are exact ties that the C
code breaks through floating-point rounding we can't reproduce. Here
probabilities are rounded before comparing and the first (longest, leftmost)
minimum wins. On 13,956 endopterygota ODB12.2 references this gives
segmasker's intervals for 13,950 sequences; the other 6 differ by one residue
at a segment edge.
"""

import math

import numpy as np

WINDOW = 12
LOCUT = 2.2
HICUT = 2.5
MAXTRIM = 100
MAXBOGUS = 2

_DOWNSET = (WINDOW + 1) // 2 - 1
_UPSET = WINDOW - _DOWNSET
_LN2 = math.log(2)
_LN20 = 2.9957322735539909
_AA = "ACDEFGHIKLMNPQRSTVWY"
_INDEX = np.full(256, -1, np.int64)
for _i, _c in enumerate(_AA):
    _INDEX[ord(_c)] = _i
_LNFAC = np.array([math.lgamma(i + 1) for i in range(4096)])


def _prefix_counts(idx: np.ndarray) -> np.ndarray:
    """Cumulative per-letter counts; row k covers idx[:k]. Non-standard letters count nowhere."""
    onehot = np.zeros((len(idx), 20), np.int64)
    standard = idx >= 0
    onehot[np.flatnonzero(standard), idx[standard]] = 1
    return np.concatenate([np.zeros((1, 20), np.int64), np.cumsum(onehot, 0)])


def _window_entropy(idx: np.ndarray) -> np.ndarray:
    """Entropy of the window centred at each position; -1 where there is none."""
    n = len(idx)
    entropy = np.full(n, -1.0)
    if n < WINDOW:
        return entropy
    prefix = _prefix_counts(idx)
    counts = (prefix[WINDOW:] - prefix[:-WINDOW]).astype(float)
    total = counts.sum(1)
    ratio = np.where(counts > 0, counts, 1.0) / np.maximum(total, 1)[:, None]
    ent = np.where(counts > 0, counts * np.log(ratio), 0.0).sum(1)
    bits = np.where(total > 0, -ent / np.maximum(total, 1) / _LN2, 0.0)
    entropy[_DOWNSET:n - _UPSET + 1] = np.where(WINDOW - total <= MAXBOGUS, bits, -1.0)
    return entropy


def _log_probability(counts: np.ndarray, length: int) -> np.ndarray:
    """ln probability of each row's composition in a random sequence of this length."""
    rows = counts.shape[0]
    ln_perm = _LNFAC[length] - _LNFAC[counts].sum(1)
    flat = (counts + np.arange(rows)[:, None] * (length + 1)).ravel()
    multiplicity = np.bincount(flat, minlength=rows * (length + 1)).reshape(rows, length + 1)
    ln_assign = _LNFAC[20] - _LNFAC[multiplicity].sum(1)
    return ln_assign + ln_perm - length * _LN20


def _trim(idx: np.ndarray, leftend: int, rightend: int) -> tuple[int, int]:
    segment = idx[leftend:rightend + 1]
    n = len(segment)
    prefix = _prefix_counts(segment)
    minlen = max(1, n - MAXTRIM)
    minprob, lend, rend = 1.0, 0, n - 1
    for length in range(n, minlen, -1):
        probs = np.round(_log_probability(prefix[length:] - prefix[:-length], length), 9)
        best = int(np.argmin(probs))
        if probs[best] < minprob:
            minprob, lend, rend = probs[best], best, best + length - 1
    return leftend + lend, rightend - (n - rend - 1)


def _find_segments(idx: np.ndarray, offset: int, out: list) -> None:
    n = len(idx)
    if n < WINDOW:
        return
    entropy = _window_entropy(idx)
    last = n - _UPSET
    lowlim = i = _DOWNSET
    while i <= last:
        if entropy[i] != -1 and entropy[i] <= LOCUT:
            j = i
            while j >= lowlim and entropy[j] != -1 and entropy[j] <= HICUT:
                j -= 1
            low = j + 1
            j = i
            while j <= last and entropy[j] != -1 and entropy[j] <= HICUT:
                j += 1
            high = j - 1
            leftend, rightend = _trim(idx, low - _DOWNSET, high + _UPSET - 1)
            if i + _UPSET - 1 < leftend:
                start = low - _DOWNSET
                _find_segments(idx[start:leftend], offset + start, out)
            out.append((leftend + offset, rightend + offset))
            i = min(high, rightend + _DOWNSET)
            lowlim = i + 1
        i += 1


def _as_bytes(sequence) -> np.ndarray:
    if isinstance(sequence, str):
        return np.frombuffer(sequence.encode(), dtype=np.uint8)
    return sequence


def seg_intervals(sequence) -> list[tuple[int, int]]:
    """0-based inclusive low-complexity intervals of an ungapped protein (str or uint8 array)."""
    out: list[tuple[int, int]] = []
    _find_segments(_INDEX[_as_bytes(sequence)], 0, out)
    return out


def seg_mask(sequence) -> np.ndarray:
    """Boolean mask over an ungapped protein, True for low-complexity residues."""
    residues = _as_bytes(sequence)
    mask = np.zeros(len(residues), bool)
    for start, end in seg_intervals(residues):
        mask[start:end + 1] = True
    return mask
