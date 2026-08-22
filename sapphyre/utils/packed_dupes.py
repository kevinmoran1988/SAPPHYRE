"""Packed encoding for the per-node prepare duplicate counts.

``getall:dupes`` holds one entry per input read -- 111.7M on a large reads set,
costing ~9.3 GB as a Python dict and ~10s to decode. 84% of those entries are
zero and carry no information: the only consumer reads them as
``prepare_dupes.get(node, 0)``, so an absent key and a stored 0 are identical.
Zeros are dropped at pack time and the rest stored as two sorted flat arrays,
read back with ``numpy.frombuffer``.

A magic prefix distinguishes packed bytes from the legacy JSON blob, so
``decode_dupes`` transparently handles datasets prepared before this change.
"""

import struct

import numpy as np
from msgspec import json

_MAGIC = b"SPKD1\0\0\0"                  # sapphyre packed dupes, v1, padded to 8
_HDR = struct.Struct("<Q")              # entry count
# Arrays start at len(_MAGIC) + _HDR.size, which must stay a multiple of 8:
# numpy tolerates a misaligned int64 view but searchsorted on one runs
# ~3000x slower.
_OFF = len(_MAGIC) + _HDR.size
assert _OFF % 8 == 0


def _columns(counts):
    """Return sorted ``(keys, vals)`` arrays for the non-zero entries.

    Stays in numpy: building and sorting tens of millions of Python tuples
    costs more than the decode it follows.
    """
    n = len(counts)
    keys = np.fromiter(counts.keys(), np.int64, n)
    vals = np.fromiter(counts.values(), np.int64, n)
    keep = vals != 0
    keys, vals = keys[keep], vals[keep]
    order = np.argsort(keys, kind="stable")
    return keys[order], vals[order]


def pack_dupes(counts):
    """Pack ``{node: count}`` into the columnar layout, dropping zero counts."""
    keys, vals = _columns(counts)
    return b"".join(
        (_MAGIC, _HDR.pack(len(keys)), keys.tobytes(), vals.tobytes())
    )


def is_packed(raw):
    """Return whether *raw* carries the packed magic prefix."""
    return raw[: len(_MAGIC)] == _MAGIC


class PackedDupes:
    """Read-only ``{node: count}`` view over two sorted arrays."""

    __slots__ = ("_keys", "_vals")

    def __init__(self, keys, vals):
        self._keys = keys
        self._vals = vals

    def __len__(self):
        return len(self._keys)

    def __contains__(self, node):
        i = np.searchsorted(self._keys, node)
        return i < len(self._keys) and self._keys[i] == node

    def get(self, node, default=0):
        """Return the count for *node*, or *default* when absent."""
        i = np.searchsorted(self._keys, node)
        if i < len(self._keys) and self._keys[i] == node:
            return int(self._vals[i])
        return default

    def subset(self, nodes):
        """Return ``{node: count}`` for *nodes*, omitting absent entries.

        One vectorised lookup for the whole set; the per-node ``get`` costs a
        searchsorted call each, which is wasteful for the millions of hit nodes
        Diamond asks about.
        """
        if len(self._keys) == 0:
            return {}
        q = np.fromiter(nodes, np.int64)
        if q.size == 0:
            return {}
        i = np.searchsorted(self._keys, q)
        np.clip(i, 0, len(self._keys) - 1, out=i)
        found = self._keys[i] == q
        return dict(zip(q[found].tolist(), self._vals[i[found]].tolist()))


def decode_dupes(raw):
    """Decode ``getall:dupes``; accepts packed bytes or the legacy JSON blob."""
    if is_packed(raw):
        (n,) = _HDR.unpack_from(raw, len(_MAGIC))
        keys = np.frombuffer(raw, np.int64, n, _OFF)
        vals = np.frombuffer(raw, np.int64, n, _OFF + n * 8)
        if not (keys.flags.aligned and vals.flags.aligned):
            keys, vals = keys.copy(), vals.copy()
        return PackedDupes(keys, vals)

    # Legacy JSON. The dict is transient: converting to the compact form here
    # keeps the ~9 GB peak from staying resident alongside the hits frame.
    counts = json.decode(raw, type=dict[int, int])
    keys, vals = _columns(counts)
    counts.clear()
    return PackedDupes(keys, vals)
