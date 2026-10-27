"""Convert genome nt stores in place from chunk-v1 text chunks to chunk-v2 2-bit chunks.

Per store: write every chunk packed under ``pseq2:`` and verify it against the
text, flip ``get:seq_format`` to chunk-v2 (the commit point: until then the store
reads as chunk-v1), delete the ``pseq:`` keys and compact, then check every chunk
again through PseqStore. A rerun after an interruption finishes the job.
"""

import hashlib
import os
from multiprocessing import get_context
from time import perf_counter

from sapphyre_tools import pack_pseq, unpack_pseq
from wrap_rocks import RocksDB

from ..utils.common import (
    NT_COMPRESSION_DEFAULT,
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_CHUNKED,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_PACKED,
    PSEQ_PACKED_PREFIX,
    SEQUENCES_DB_SUBPATH,
    PseqStore,
)
from ..utils.core import logerr, logv

# Seconds per chunk for read, pack, verify, compaction and the final check; for --dry-run estimates.
_SECS_PER_CHUNK = 700e-6


class RepackError(Exception):
    """A store that cannot be converted safely; it is left as it was."""


def find_taxa(path):
    """``path`` if it is a taxon folder (holds ``sequences``), else the taxon folders in it."""
    if os.path.lexists(os.path.join(path, "sequences")):
        return [path]
    return sorted(
        os.path.join(path, d)
        for d in os.listdir(path)
        if os.path.lexists(os.path.join(path, d, "sequences"))
    )


def _chunk_keys(db):
    """(sid, block) of every chunk the store's scaffold_index implies."""
    for row in (db.get("scaffold_index") or "").splitlines():
        parts = row.split("\t")
        if len(parts) == 4:
            for blk in range(-(-int(parts[3]) // PARENT_CHUNK_SIZE)):
                yield int(parts[1]), blk


def classify(taxon):
    """(action, detail, chunks): convert, cleanup (a v2 store with pseq: keys left) or skip."""
    if os.path.islink(os.path.join(taxon, "sequences")):
        return "skip", "sequences is a symlink", 0
    nt = os.path.join(taxon, SEQUENCES_DB_SUBPATH)
    if not os.path.isfile(os.path.join(nt, "CURRENT")):
        return "skip", "no nt store", 0
    db = RocksDB(nt, read_only=True)
    try:
        if db.get("get:isgenome") != "True":
            return "skip", "not a genome", 0
        fmt = db.get(PARENT_SEQ_FORMAT_KEY)
        keys = list(_chunk_keys(db))
        if fmt == PARENT_SEQ_FORMAT_CHUNKED:
            return "convert", "chunk-v1", len(keys)
        if fmt == PARENT_SEQ_FORMAT_PACKED:
            if any(db.get_bytes(f"pseq:{sid}:{blk}") is not None for sid, blk in keys):
                return "cleanup", "chunk-v2 with pseq: keys left", len(keys)
            return "skip", "already chunk-v2", 0
        if fmt is None:
            return "skip", "no format tag: rebuild it with prepare", 0
        return "skip", f"unknown format {fmt!r}", 0
    finally:
        db.close()


def open_by_others(path):
    """PIDs of other processes holding a file open inside ``path`` (Linux /proc; else none)."""
    root = os.path.realpath(path) + os.sep
    me, pids = os.getpid(), []
    try:
        procs = [p for p in os.listdir("/proc") if p.isdigit() and int(p) != me]
    except OSError:
        return pids
    for pid in procs:
        try:
            fds = os.listdir(f"/proc/{pid}/fd")
        except OSError:
            continue
        for fd in fds:
            try:
                if os.readlink(f"/proc/{pid}/fd/{fd}").startswith(root):
                    pids.append(int(pid))
                    break
            except OSError:
                continue
    return pids


def _sst_mb(nt):
    return sum(os.path.getsize(os.path.join(nt, f)) for f in os.listdir(nt) if f.endswith(".sst")) / 1e6


def _writable(nt):
    db = RocksDB(nt, compression=NT_COMPRESSION_DEFAULT)
    # close() flushes and raises on failure, and a crash before the format flip is
    # redone by a rerun, so the WAL buys nothing here.
    db.disable_wal()
    return db


def convert(nt):
    """Convert one store; returns its chunk count. Raises RepackError, leaving it readable."""
    digests = {}
    db = _writable(nt)
    try:
        keys = list(_chunk_keys(db))
        v1 = db.get(PARENT_SEQ_FORMAT_KEY) == PARENT_SEQ_FORMAT_CHUNKED
        if v1:
            for sid, blk in keys:
                text = db.get_bytes(f"pseq:{sid}:{blk}")
                if text is None:
                    raise RepackError(f"pseq:{sid}:{blk} is missing")
                db.put_bytes(f"{PSEQ_PACKED_PREFIX}:{sid}:{blk}", pack_pseq(text))
                digests[sid, blk] = hashlib.md5(text).digest()
    finally:
        db.close()

    if v1:
        db = _writable(nt)
        try:
            for sid, blk in keys:
                packed = db.get_bytes(f"{PSEQ_PACKED_PREFIX}:{sid}:{blk}")
                if packed is None or unpack_pseq(packed) != db.get_bytes(f"pseq:{sid}:{blk}"):
                    raise RepackError(f"{PSEQ_PACKED_PREFIX}:{sid}:{blk} does not unpack to its text")
            db.put(PARENT_SEQ_FORMAT_KEY, PARENT_SEQ_FORMAT_PACKED)
        finally:
            db.close()

    db = _writable(nt)
    try:
        for sid, blk in keys:
            db.delete(f"pseq:{sid}:{blk}")
        db.compact_range()
    finally:
        db.close()

    db = RocksDB(nt, read_only=True)
    try:
        store = PseqStore(db)
        for sid, blk in keys:
            text = store.chunk(sid, blk)
            if text is None or (digests and hashlib.md5(text).digest() != digests[sid, blk]):
                raise RepackError(f"chunk {sid}:{blk} reads back wrong after the conversion")
    finally:
        db.close()
    return len(keys)


def repack_one(taxon):
    """Convert or clean up one taxon's store; a result dict for the report."""
    nt = os.path.join(taxon, SEQUENCES_DB_SUBPATH)
    out = {"taxon": taxon, "before": _sst_mb(nt)}
    pids = open_by_others(nt)
    if pids:
        out["error"] = f"in use by PID {', '.join(map(str, pids))}"
        return out
    t = perf_counter()
    try:
        out["chunks"] = convert(nt)
    except (RepackError, OSError, ValueError, KeyError) as e:
        out["error"] = f"{type(e).__name__}: {e}"
    out["secs"] = perf_counter() - t
    out["after"] = _sst_mb(nt)
    return out


def main(args):
    """Run the repack entry point."""
    taxa = []
    for path in args.INPUT:
        if not os.path.isdir(path):
            logerr(f"ERROR: {path} is not a folder.")
            return False
        taxa.extend(find_taxa(path))
    plans = [(taxon, *classify(taxon)) for taxon in taxa]
    todo = sorted((p for p in plans if p[1] != "skip"), key=lambda p: -p[3])
    skipped = [p for p in plans if p[1] == "skip"]
    for taxon, _, detail, _ in skipped:
        logv(f"skip {taxon}: {detail}", level=0)
    chunks = sum(p[3] for p in todo)
    procs = max(1, min(args.processes, len(todo)))
    logv(f"{len(todo)} stores to convert ({chunks:,} chunks), {len(skipped)} skipped", level=0)
    if args.dry_run:
        for taxon, action, detail, n in todo:
            logv(f"{action} {taxon}: {detail}, {n:,} chunks, about {n * _SECS_PER_CHUNK:.0f}s", level=0)
        logv(f"About {chunks * _SECS_PER_CHUNK / procs / 60:.1f} min with {procs} processes. Nothing written.", level=0)
        return True
    if not todo:
        return True

    failed = 0
    before = after = 0.0
    with get_context("forkserver").Pool(procs) as pool:
        for res in pool.imap_unordered(repack_one, [p[0] for p in todo]):
            if "error" in res:
                failed += 1
                logerr(f"FAILED {res['taxon']}: {res['error']} (left readable as it was)")
                continue
            before += res["before"]
            after += res["after"]
            logv(f"{res['taxon']}: {res['chunks']:,} chunks, {res['before']:.1f} -> {res['after']:.1f} MB, {res['secs']:.1f}s", level=0)
    logv(f"Converted {len(todo) - failed} stores, {before / 1e3:.2f} -> {after / 1e3:.2f} GB; {failed} failed.", level=0)
    return failed == 0
