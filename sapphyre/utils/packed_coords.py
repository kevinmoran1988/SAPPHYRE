"""Packed columnar encoding for the per-window coordinate maps.

``original_coords`` (``{node: (scaffold, start, end, parent_len, child_len)}``)
and ``n_coords`` (``{node: (n_start, n_end)}``) carry one entry per chomped
genome window -- over a million for a large genome. As a JSON blob they cost
~1s *just to rebuild the Python dict* on load; the wire format is irrelevant,
the cost is constructing a million dict entries + tuples (msgpack is no faster).

Node ids are contiguous integers, so we store each column as a flat int array
plus a small scaffold string table, and expose a lazy, dict-like reader:
decode is a few ``numpy.frombuffer`` views (~0.1ms), per-node ``.get()`` indexes
directly, and only the tuples actually requested are materialised. Consumers
that iterate every entry (e.g. hmmsearch's scaffold index) still pay tuple
construction; per-node consumers (the genome reporter) skip the whole rebuild.

A magic prefix distinguishes packed bytes from the legacy JSON blob, so
``decode_coords`` transparently handles datasets prepared before this change.
"""

import struct
from array import array

import numpy as np

_MAGIC = b"SPKC1"                       # sapphyre packed coords, v1
_HDR = struct.Struct("<qQBB")           # min_id (i64), n (u64), has_scaffold (u8), n_int_cols (u8)
_LEN = struct.Struct("<I")              # scaffold-table byte length


class CoordColumns:
    """Both coordinate maps as columns, appended one window at a time in node
    order. ~60 bytes a window, where the dicts of tuples they replace took ~500.

    ``scaffolds`` maps a name to its table index in order of first window, the
    order the scaffold table is written in.
    """

    __slots__ = (
        "nodes", "scaffold_idx", "scaffolds", "starts", "ends", "parent_lens",
        "child_lens", "n_starts", "n_ends",
    )

    def __init__(self):
        self.nodes = array("q")
        self.scaffold_idx = array("i")
        self.scaffolds = {}
        self.starts = array("q")
        self.ends = array("q")
        self.parent_lens = array("q")
        self.child_lens = array("q")
        self.n_starts = array("q")
        self.n_ends = array("q")

    def __len__(self):
        return len(self.nodes)


def _pack(nodes, int_cols, scaffolds=None, scaffold_idx=None):
    """Columnar byte layout: header, scaffold table, node ids, scaffold index
    (when there is a table), then each int column."""
    scaf_bytes = "\n".join(scaffolds).encode() if scaffolds is not None else b""
    out = [
        _MAGIC,
        _HDR.pack(nodes[0] if nodes else 0, len(nodes), int(scaffolds is not None), len(int_cols)),
        _LEN.pack(len(scaf_bytes)),
        scaf_bytes,
        nodes,
    ]
    if scaffolds is not None:
        out.append(scaffold_idx)
    out.extend(int_cols)
    return b"".join(out)


def pack_original_coords(cols):
    """Pack ``{node: (scaffold, start, end, parent_len, child_len)}``."""
    return _pack(
        cols.nodes, (cols.starts, cols.ends, cols.parent_lens, cols.child_lens),
        cols.scaffolds, cols.scaffold_idx,
    )


def pack_n_coords(cols):
    """Pack ``{node: (n_start, n_end)}``."""
    return _pack(cols.nodes, (cols.n_starts, cols.n_ends))


def is_packed(raw):
    """True when ``raw`` is a packed-coords blob (vs a legacy JSON blob)."""
    return bool(raw) and raw[:len(_MAGIC)] == _MAGIC


class PackedCoords:
    """Read-only, dict-like view over a packed-coords blob.

    Supports the access the consumers use: ``.get(node)``, ``node in coords``,
    truthiness, ``len()``, and ``.items()`` iteration. Keys are strings (as they
    were in the JSON dict); values are plain tuples identical to the JSON form
    (``int`` scalars, ``str`` scaffold), so callers see no difference.
    """

    __slots__ = ("_min", "_n", "_scaf_tbl", "_scaf_idx", "_node_ids", "_cols")

    def __init__(self, raw):
        if not is_packed(raw):
            raise ValueError("not a packed-coords blob")
        off = len(_MAGIC)
        min_id, n, has_scaffold, n_int = _HDR.unpack_from(raw, off)
        off += _HDR.size
        (tbl_len,) = _LEN.unpack_from(raw, off)
        off += _LEN.size
        if has_scaffold:
            self._scaf_tbl = raw[off:off + tbl_len].decode().split("\n")
        else:
            self._scaf_tbl = None
        off += tbl_len
        self._node_ids = np.frombuffer(raw, np.int64, n, off)
        off += n * 8
        if has_scaffold:
            self._scaf_idx = np.frombuffer(raw, np.int32, n, off)
            off += n * 4
        else:
            self._scaf_idx = None
        self._cols = []
        for _ in range(n_int):
            self._cols.append(np.frombuffer(raw, np.int64, n, off))
            off += n * 8
        self._min = min_id
        self._n = n

    def _locate(self, key):
        """Row index for ``key`` (a node id / str), or -1. Direct index on the
        contiguous fast path, sorted-search fallback for any gaps."""
        try:
            k = int(key)
        except (TypeError, ValueError):
            return -1
        i = k - self._min
        if 0 <= i < self._n and self._node_ids[i] == k:
            return i
        j = int(np.searchsorted(self._node_ids, k))
        if 0 <= j < self._n and self._node_ids[j] == k:
            return j
        return -1

    def _row(self, i):
        vals = tuple(int(c[i]) for c in self._cols)
        if self._scaf_tbl is not None:
            return (self._scaf_tbl[int(self._scaf_idx[i])], *vals)
        return vals

    def get(self, key, default=None):
        i = self._locate(key)
        return self._row(i) if i >= 0 else default

    def __getitem__(self, key):
        i = self._locate(key)
        if i < 0:
            raise KeyError(key)
        return self._row(i)

    def __contains__(self, key):
        return self._locate(key) >= 0

    def __len__(self):
        return self._n

    def __bool__(self):
        return self._n > 0

    def __iter__(self):
        for i in range(self._n):
            yield str(int(self._node_ids[i]))

    def keys(self):
        return iter(self)

    def items(self):
        for i in range(self._n):
            yield str(int(self._node_ids[i])), self._row(i)

    def values(self):
        for i in range(self._n):
            yield self._row(i)


def decode_coords(raw, json_type, name="coords"):
    """Return a dict-like coord map from ``raw`` bytes.

    Packed blobs (new coords DB) become a lazy ``PackedCoords``; legacy JSON
    blobs (datasets prepared before the split, read via the nt fallback) are
    decoded into a plain dict. ``None``/empty yields an empty dict.
    """
    if not raw:
        return {}
    if is_packed(raw):
        return PackedCoords(raw)
    from .common import decode_db
    return decode_db(raw, json_type, name, "Prepare") or {}
