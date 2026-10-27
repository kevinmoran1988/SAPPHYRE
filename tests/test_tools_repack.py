"""toolset repack: converting genome stores from chunk-v1 to chunk-v2 in place."""

import os
import random
import subprocess
import sys
import time
from argparse import Namespace

import pytest
from wrap_rocks import RocksDB

import sapphyre_tools
from sapphyre.tools import repack
from sapphyre.utils.common import (
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_CHUNKED,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_PACKED,
    PseqStore,
)

rnd = random.Random(5)
SCAFFOLDS = {
    "chr1": bytes(rnd.choice(b"ACGTacgtN") for _ in range(2 * PARENT_CHUNK_SIZE + 999)),
    "chr2": b"ACGTRYnn" * 100,
}
META = {"get:isgenome": b"True", "getall:original_coords": b"\x01\x02coords", "getall:input_tags": b"{}"}


def _nt(taxon):
    return str(taxon / "sequences" / "nt")


def _build(taxon, fmt=PARENT_SEQ_FORMAT_CHUNKED, genome=True):
    """A taxon folder whose store holds SCAFFOLDS in format ``fmt``."""
    db = RocksDB(_nt(taxon))
    rows = []
    for sid, (name, seq) in enumerate(SCAFFOLDS.items()):
        for blk in range(-(-len(seq) // PARENT_CHUNK_SIZE)):
            chunk = seq[blk * PARENT_CHUNK_SIZE:(blk + 1) * PARENT_CHUNK_SIZE]
            if fmt == PARENT_SEQ_FORMAT_PACKED:
                db.put_bytes(f"pseq2:{sid}:{blk}", sapphyre_tools.pack_pseq(chunk))
            else:
                db.put_bytes(f"pseq:{sid}:{blk}", chunk)
        rows.append(f"{name}\t{sid}\t0\t{len(seq)}")
    db.put("scaffold_index", "\n".join(rows))
    if fmt:
        db.put(PARENT_SEQ_FORMAT_KEY, fmt)
    for k, v in META.items():
        db.put_bytes(k, v if genome or k != "get:isgenome" else b"False")
    db.close()
    return taxon


def _read_all(taxon):
    db = RocksDB(_nt(taxon), read_only=True)
    store = PseqStore(db)
    text = [store.span(sid, 0, -(-len(s) // PARENT_CHUNK_SIZE) - 1) for sid, s in enumerate(SCAFFOLDS.values())]
    v1_left = any(db.get_bytes(f"pseq:{sid}:{b}") is not None for sid, b in [(0, 0), (0, 2), (1, 0)])
    meta = {k: db.get_bytes(k) for k in META}
    fmt = db.get(PARENT_SEQ_FORMAT_KEY)
    db.close()
    return fmt, text, v1_left, meta


def test_converts_a_v1_store_and_keeps_everything_else(tmp_path):
    taxon = _build(tmp_path / "t")
    assert repack.classify(str(taxon)) == ("convert", "chunk-v1", 4)
    res = repack.repack_one(str(taxon))
    assert "error" not in res and res["chunks"] == 4
    fmt, text, v1_left, meta = _read_all(taxon)
    assert fmt == PARENT_SEQ_FORMAT_PACKED and not v1_left
    assert text == list(SCAFFOLDS.values())
    assert meta == {k: v for k, v in META.items()}
    assert repack.classify(str(taxon))[:2] == ("skip", "already chunk-v2")


def test_a_rerun_after_an_interruption_finishes_the_job(tmp_path):
    taxon = _build(tmp_path / "t")
    db = RocksDB(_nt(taxon))
    db.put_bytes("pseq2:0:0", b"half-written")  # stopped before the format flip
    db.close()
    assert "error" not in repack.repack_one(str(taxon))
    assert _read_all(taxon)[:3] == (PARENT_SEQ_FORMAT_PACKED, list(SCAFFOLDS.values()), False)


def test_a_v2_store_with_v1_keys_left_is_only_cleaned_up(tmp_path):
    taxon = _build(tmp_path / "t", PARENT_SEQ_FORMAT_PACKED)
    db = RocksDB(_nt(taxon))
    db.put_bytes("pseq:0:1", b"ACGT")  # stopped after the flip, before the deletes
    db.close()
    assert repack.classify(str(taxon))[0] == "cleanup"
    assert "error" not in repack.repack_one(str(taxon))
    assert _read_all(taxon)[:3] == (PARENT_SEQ_FORMAT_PACKED, list(SCAFFOLDS.values()), False)


def test_stores_it_must_not_touch_are_skipped(tmp_path):
    assert repack.classify(str(_build(tmp_path / "v2", PARENT_SEQ_FORMAT_PACKED)))[:2] == ("skip", "already chunk-v2")
    assert repack.classify(str(_build(tmp_path / "reads", genome=False)))[:2] == ("skip", "not a genome")
    assert repack.classify(str(_build(tmp_path / "old", fmt=None)))[0:2] == ("skip", "no format tag: rebuild it with prepare")
    (tmp_path / "link").mkdir()
    os.symlink(tmp_path / "v2" / "sequences", tmp_path / "link" / "sequences")
    assert repack.classify(str(tmp_path / "link"))[:2] == ("skip", "sequences is a symlink")


def test_a_failed_verify_leaves_the_store_as_v1(tmp_path, monkeypatch):
    taxon = _build(tmp_path / "t")
    real = sapphyre_tools.pack_pseq
    monkeypatch.setattr(repack, "pack_pseq", lambda c: real(c.swapcase()))
    res = repack.repack_one(str(taxon))
    assert "does not unpack to its text" in res["error"]
    fmt, text, v1_left, _ = _read_all(taxon)
    assert fmt == PARENT_SEQ_FORMAT_CHUNKED and v1_left and text == list(SCAFFOLDS.values())


def test_a_store_open_in_another_process_is_left_alone(tmp_path):
    taxon = _build(tmp_path / "t")
    holder = subprocess.Popen(
        [sys.executable, "-c", f"f = open({os.path.join(_nt(taxon), 'CURRENT')!r}); input()"],
        stdin=subprocess.PIPE,
    )
    try:
        deadline = time.monotonic() + 30
        while not repack.open_by_others(_nt(taxon)):
            assert time.monotonic() < deadline, "the holder never opened the store"
            time.sleep(0.05)
        res = repack.repack_one(str(taxon))
        assert res["error"] == f"in use by PID {holder.pid}"
    finally:
        holder.communicate(b"\n")
    assert _read_all(taxon)[0] == PARENT_SEQ_FORMAT_CHUNKED


def test_main_dry_run_writes_nothing_and_a_real_run_converts_a_folder(tmp_path):
    for name in ("a", "b"):
        _build(tmp_path / "ds" / name)
    _build(tmp_path / "ds" / "c", genome=False)
    args = Namespace(INPUT=[str(tmp_path / "ds")], dry_run=True, processes=2)
    assert repack.main(args)
    assert all(_read_all(tmp_path / "ds" / n)[0] == PARENT_SEQ_FORMAT_CHUNKED for n in "ab")
    args.dry_run = False
    assert repack.main(args)
    assert all(_read_all(tmp_path / "ds" / n)[:3] == (PARENT_SEQ_FORMAT_PACKED, list(SCAFFOLDS.values()), False) for n in "ab")
    assert _read_all(tmp_path / "ds" / "c")[0] == PARENT_SEQ_FORMAT_CHUNKED  # reads store untouched


def test_find_taxa_takes_a_taxon_or_a_folder_of_them(tmp_path):
    _build(tmp_path / "ds" / "a")
    _build(tmp_path / "ds" / "b")
    (tmp_path / "ds" / "notes").mkdir()
    assert repack.find_taxa(str(tmp_path / "ds")) == [str(tmp_path / "ds" / "a"), str(tmp_path / "ds" / "b")]
    assert repack.find_taxa(str(tmp_path / "ds" / "a")) == [str(tmp_path / "ds" / "a")]
