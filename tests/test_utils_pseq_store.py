"""The genome chunk store read back the same from chunk-v1 (text) and chunk-v2 (2-bit) stores."""

import random

import numpy as np
import pytest
from wrap_rocks import RocksDB

import sapphyre_tools
from sapphyre.utils.common import (
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_CHUNKED,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_PACKED,
    PSEQ_PACKED_PREFIX,
    PseqStore,
)


def _scaffold(n, seed):
    """Soft-masked sequence with an N run across the first chunk edge and IUPAC codes."""
    rnd = random.Random(seed)
    seq = bytearray(rnd.choice(b"ACGT") for _ in range(n))
    for _ in range(n // 500):
        s = rnd.randrange(n - 300)
        e = s + rnd.randrange(1, 300)
        seq[s:e] = bytes(seq[s:e]).lower()
    edge = PARENT_CHUNK_SIZE
    seq[edge - 40:edge + 60] = b"N" * 100
    for i, c in enumerate(b"RYSWKMBDHVUryswkmbdhvun"):
        seq[1000 + 7 * i] = c
    return bytes(seq)


SCAFFOLDS = {"chr1": _scaffold(150_000, 1), "chr2": _scaffold(4_321, 2)}


def _build(root, fmt):
    """A sequences/nt store holding SCAFFOLDS in format ``fmt``."""
    db = RocksDB(str(root / "sequences" / "nt"))
    rows = []
    for sid, (name, seq) in enumerate(SCAFFOLDS.items()):
        for blk in range(-(-len(seq) // PARENT_CHUNK_SIZE)):
            chunk = seq[blk * PARENT_CHUNK_SIZE:(blk + 1) * PARENT_CHUNK_SIZE]
            if fmt == PARENT_SEQ_FORMAT_PACKED:
                db.put_bytes(f"{PSEQ_PACKED_PREFIX}:{sid}:{blk}", sapphyre_tools.pack_pseq(chunk))
            else:
                db.put_bytes(f"pseq:{sid}:{blk}", chunk)
        rows.append(f"{name}\t{sid}\t0\t{len(seq)}")
    db.put("scaffold_index", "\n".join(rows))
    db.put(PARENT_SEQ_FORMAT_KEY, fmt)
    db.close()
    return root


@pytest.fixture(params=[PARENT_SEQ_FORMAT_CHUNKED, PARENT_SEQ_FORMAT_PACKED])
def taxon(request, tmp_path):
    return _build(tmp_path, request.param)


def _open(taxon):
    return RocksDB(str(taxon / "sequences" / "nt"), read_only=True)


def test_store_reads_back_both_formats(taxon):
    store = PseqStore(_open(taxon))
    seq = SCAFFOLDS["chr1"]
    assert store.span(0, 0, 2) == seq
    assert store.span(0, 0, 2, upper=True) == seq.upper()
    assert store.chunk(0, 1) == seq[PARENT_CHUNK_SIZE:2 * PARENT_CHUNK_SIZE]
    assert store.chunk(1, 0, upper=True) == SCAFFOLDS["chr2"].upper()
    assert store.chunk(0, 3) is None
    with pytest.raises(KeyError):
        store.span(0, 2, 3)


@pytest.mark.parametrize("fmt", [None, "chunk-v9"])
def test_store_refuses_an_unknown_format(tmp_path, fmt):
    db = RocksDB(str(tmp_path / "db"))
    if fmt:
        db.put(PARENT_SEQ_FORMAT_KEY, fmt)
    with pytest.raises(ValueError, match="rerun prepare"):
        PseqStore(db)


def test_exonfill_genome_fetch(taxon):
    from sapphyre.outlier.exonfill_stage import DbGenome

    g = DbGenome(str(taxon))
    seq = SCAFFOLDS["chr1"]
    a, b = PARENT_CHUNK_SIZE - 100, PARENT_CHUNK_SIZE + 200  # across a chunk edge, 1-based
    assert g.fetch("chr1", a, b) == seq[a - 1:b].decode().upper()
    assert g.length("chr2") == len(SCAFFOLDS["chr2"])


def test_reporter_parent_views(taxon):
    from sapphyre.genomic.reporter import _load_parent_seqs

    views = _load_parent_seqs(_open(taxon), {"chr1", "chr2"})
    seq = SCAFFOLDS["chr1"]
    assert len(views["chr1"]) == len(seq)
    assert views["chr1"][PARENT_CHUNK_SIZE - 50:2 * PARENT_CHUNK_SIZE + 5] == \
        seq[PARENT_CHUNK_SIZE - 50:2 * PARENT_CHUNK_SIZE + 5].decode().upper()
    assert views["chr2"][:] == SCAFFOLDS["chr2"].decode().upper()


def test_exhaustive_scaffold_reads(taxon, tmp_path):
    from sapphyre.hmmsearch.exhaustive import _ScaffoldSeqs, build_scaffold_nt

    seqs = _ScaffoldSeqs(_open(taxon))
    seq = SCAFFOLDS["chr1"]
    assert seqs.get_slice("chr1", 70_000, 140_000) == seq[70_000:140_001].decode()
    assert seqs.get("chr1") == seq.decode()
    out = tmp_path / "scaffolds.fa"
    coords = build_scaffold_nt(out, _open(taxon))
    assert out.read_bytes() == b"".join(b">%s\n%s\n" % (n.encode(), s) for n, s in SCAFFOLDS.items())
    assert coords["chr2"] == ("chr2", 0, len(SCAFFOLDS["chr2"]) - 1, len(SCAFFOLDS["chr2"]), len(SCAFFOLDS["chr2"]) - 1)


def test_diamond_window_reads(taxon):
    import io

    from sapphyre.utils.diamond_utils import _load_touched_chunks, _render_windows

    seq = SCAFFOLDS["chr1"]
    windows = [(1, 0, 1493), (2, PARENT_CHUNK_SIZE - 700, 1493), (3, 140_000, 1493)]
    cols = tuple(np.array(c, np.int64) for c in (
        [w[0] for w in windows], [0] * 3, [3] * 3, [w[1] for w in windows], [w[2] for w in windows]))
    out = io.BytesIO()
    _render_windows(_open(taxon), cols, out)
    assert out.getvalue() == b"".join(b">%d\n%s\n" % (n, seq[s:s + c + 1]) for n, s, c in windows)
    chunks = _load_touched_chunks(PseqStore(_open(taxon)), 0, windows[1:2], 3)
    assert chunks == {0: seq[:PARENT_CHUNK_SIZE], 1: seq[PARENT_CHUNK_SIZE:2 * PARENT_CHUNK_SIZE]}


def test_prepare_writes_2bit_chunks(tmp_path):
    from sapphyre.utils.prepare import PrepareTaxaJob, map_taxa_runs

    fa = tmp_path / "in" / "genome.fa"
    fa.parent.mkdir()
    fa.write_bytes(b"".join(b">%s some description\n%s\n" % (n.encode(), s) for n, s in SCAFFOLDS.items()))
    map_taxa_runs(PrepareTaxaJob(
        formatted_taxa_out="genome", components=[fa], secondary_directory=tmp_path / "out",
        verbose=0, minimum_sequence_length=90, overlap_length=250, rename=True,
        keep_prepared=False, gene_finding_mode="multi", processes=1,
        input_type="genomic", force_overwrite=False))
    db = _open(tmp_path / "out" / "genome")
    assert db.get(PARENT_SEQ_FORMAT_KEY) == PARENT_SEQ_FORMAT_PACKED
    assert db.get_bytes("pseq:0:0") is None
    store = PseqStore(db)
    for sid, seq in enumerate(SCAFFOLDS.values()):
        assert store.span(sid, 0, -(-len(seq) // PARENT_CHUNK_SIZE) - 1) == seq


def test_prepare_fails_a_genome_with_no_parsable_fasta(tmp_path):
    from sapphyre.utils.prepare import PrepareTaxaJob, map_taxa_runs

    fa = tmp_path / "in" / "genome.fa"
    fa.parent.mkdir()
    fa.write_bytes(b"ACGTACGT\n>s1\nACGTACGT\n")  # data before the first header
    with pytest.raises(ValueError, match="could be parsed"):
        map_taxa_runs(PrepareTaxaJob(
            formatted_taxa_out="genome", components=[fa], secondary_directory=tmp_path / "out",
            verbose=0, minimum_sequence_length=90, overlap_length=250, rename=True,
            keep_prepared=False, gene_finding_mode="multi", processes=1,
            input_type="genomic", force_overwrite=False))
