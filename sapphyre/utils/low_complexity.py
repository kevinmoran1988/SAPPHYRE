"""Nucleotide-level low-complexity sequence detection.

Scans nucleotide sequences using a sliding window and flags sequences
whose composition is dominated by simple repeats or heavily biased
nucleotide usage.  Designed to catch microsatellites like (AT)n,
(CA)n, homopolymeric runs, and short-period tandem repeats that
survive translation and alignment but produce unreliable hits.

Two entropy checks run on each window (either one triggers a flag):

1. **Dinucleotide entropy** -- Shannon entropy over the 16 possible
   dinucleotide pairs.  Catches mono- and dinucleotide repeats
   (poly-A, ATATAT, CACACA, etc.).  Max possible is 4.0 bits;
   default threshold is 2.5.

2. **Trinucleotide entropy** -- Shannon entropy over the 64 possible
   trinucleotide triplets.  Catches tri- and tetranucleotide repeats
   (AATAAT, TATTTATT, etc.) that distribute across enough dinucleotide
   bins to evade the dinucleotide check.  Max possible is 6.0 bits;
   default threshold is 3.75.

A sequence is flagged if *any* window in *any* non-N segment trips
either check.
"""

import math
from typing import Iterable

# ---- Alphabet -----------------------------------------------------------

NT_SET = frozenset("ACGT")

_DINUCS = [a + b for a in "ACGT" for b in "ACGT"]
_DINUC_INDEX = {dn: i for i, dn in enumerate(_DINUCS)}

_TRINUCS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
_TRINUC_INDEX = {tn: i for i, tn in enumerate(_TRINUCS)}


# ---- Helpers ------------------------------------------------------------

def _normalize_nt(seq: str) -> str:
    """Uppercase and replace non-ACGT characters with N."""
    s = seq.upper()
    return "".join(ch if ch in NT_SET else "N" for ch in s)


def _split_on_n(seq: str) -> list[tuple[int, int]]:
    """Return (start, end_inclusive) spans of contiguous non-N bases."""
    segs = []
    i = 0
    n = len(seq)
    while i < n:
        if seq[i] == "N":
            i += 1
            continue
        j = i
        while j < n and seq[j] != "N":
            j += 1
        segs.append((i, j - 1))
        i = j
    return segs


def _sliding_windows(n: int, size: int, step: int) -> Iterable[tuple[int, int]]:
    """Yield (start, end_inclusive) window coordinates."""
    if n <= 0:
        return
    if size >= n:
        yield (0, n - 1)
        return
    i = 0
    while i + size <= n:
        yield (i, i + size - 1)
        i += step
    # Ensure the tail is covered
    last_start = n - size
    if last_start > i - step:
        yield (last_start, n - 1)


# ---- Entropy calculations -----------------------------------------------

def _dinuc_entropy(seq: str, start: int, end: int) -> float:
    """Shannon entropy over dinucleotide frequencies in a window.

    Max possible: 4.0 bits (16 equally frequent dinucleotides).
    """
    counts = [0] * 16
    for i in range(start, end):
        dn = seq[i] + seq[i + 1]
        idx = _DINUC_INDEX.get(dn)
        if idx is not None:
            counts[idx] += 1
    total = sum(counts)
    if total == 0:
        return 4.0
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / total
            h -= p * math.log2(p)
    return h


def _trinuc_entropy(seq: str, start: int, end: int) -> float:
    """Shannon entropy over trinucleotide frequencies in a window.

    Max possible: 6.0 bits (64 equally frequent trinucleotides).
    """
    counts = [0] * 64
    for i in range(start, end - 1):
        tn = seq[i] + seq[i + 1] + seq[i + 2]
        idx = _TRINUC_INDEX.get(tn)
        if idx is not None:
            counts[idx] += 1
    total = sum(counts)
    if total == 0:
        return 6.0
    h = 0.0
    for c in counts:
        if c > 0:
            p = c / total
            h -= p * math.log2(p)
    return h


# ---- Main scanner -------------------------------------------------------

def is_low_complexity_nt(
    seq: str,
    window_size: int = 60,
    step: int = 15,
    dinuc_entropy_threshold: float = 2.5,
    trinuc_entropy_threshold: float = 3.75,
    min_segment_length: int = 30,
) -> bool:
    """Return True if the nucleotide sequence contains a low-complexity region.

    Args:
        seq: Raw nucleotide sequence (will be normalized internally).
        window_size: Sliding window size in bases.
        step: Sliding window step in bases.
        dinuc_entropy_threshold: Flag if dinucleotide entropy falls below
            this value (max possible is 4.0 bits for 16 dinucleotides).
        trinuc_entropy_threshold: Flag if trinucleotide entropy falls below
            this value (max possible is 6.0 bits for 64 trinucleotides).
        min_segment_length: Skip non-N segments shorter than this.

    Returns:
        True if any window in the sequence is flagged as low-complexity.
    """
    seq = _normalize_nt(seq)
    segments = _split_on_n(seq)
    if not segments:
        return False

    for seg_start, seg_end in segments:
        seg_len = seg_end - seg_start + 1
        if seg_len < min_segment_length:
            continue

        s = seq[seg_start : seg_end + 1]
        n = len(s)

        for wstart, wend in _sliding_windows(n, window_size, step):
            if _dinuc_entropy(s, wstart, wend) < dinuc_entropy_threshold:
                return True
            if _trinuc_entropy(s, wstart, wend) < trinuc_entropy_threshold:
                return True

    return False
