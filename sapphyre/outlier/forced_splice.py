"""Forced profile-HMM-to-genome alignment over a cluster's exons.

Every record of a cluster is forced through the alignment: an intron may not sit
inside a record's core, codons inside a record keep that record's frame, and
there is no score threshold, so a divergent exon is aligned rather than dropped.
What comes back is the exon structure the family implies -- splice sites, split
codons, frameshifts and in-frame stops -- which ``pseudogene_detect`` turns into
its disablement flags.

Scoring is ported from exonerate 2.4.0 (GPL-3+, Guy St.C. Slater): the primate
splice PSSMs and their log-odds scaling (splice.c), intron open -30 with a 30 nt
minimum (intron.c), phase 1/2 introns scoring the codon assembled across the
intron (phase.c) and 1 or 2 nt frameshifts at -28 (frameshift.c). Stops score as
BLOSUM62 '*'. The query is a profile HMM built with bathbuild from the gene's
reference rows, converted from nats to half-bits so those constants keep their
scale; its insert and delete transitions score protein gaps. Codons translate
with the run's NCBI table.
"""
import gzip
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import get_context

import numpy as np
from numba import njit
from Bio.Align import substitution_matrices
from sapphyre_tools import translate

from ..utils.prepare import PARENT_CHUNK_SIZE
from ..utils.core import logv

FRAMESHIFT = -28
INTRON_OPEN = -30
MIN_INTRON = 30
SKIP_INTRON = 60  # introns at least this long may skip family residues
NONCANON = -30
SKIP = -1
SPACER = "#"

NT = {"T": 0, "C": 1, "A": 2, "G": 3}

# exonerate splice.c, Senapathy et al. 1990 primate frequencies (A C G T).
SS5 = [[28, 40, 17, 14], [59, 14, 13, 14], [8, 5, 81, 6],
       [0, 0, 100, 0], [0, 0, 0, 100],
       [54, 2, 42, 2], [74, 8, 11, 8], [5, 6, 85, 4], [16, 18, 21, 45]]
SS5_AFTER = 3  # exonic bases before the first intron base
SS3 = [[10, 31, 14, 44], [8, 36, 14, 43], [6, 34, 12, 48], [6, 34, 8, 52],
       [9, 37, 9, 45], [9, 38, 10, 44], [8, 44, 9, 40], [9, 41, 8, 41],
       [6, 44, 6, 45], [6, 40, 6, 48], [23, 28, 26, 23], [2, 79, 1, 18],
       [100, 0, 0, 0], [0, 0, 100, 0],
       [28, 14, 47, 11]]
SS3_LAST = 13  # model index of the last intron base (the G of AG)


def _pssm(freqs):
    return [[np.log((1 + f) / 26.0) * 1.5 for f in row] + [0.0] for row in freqs]


SS5_LOG, SS3_LOG = _pssm(SS5), _pssm(SS3)


def splice_scores(T, pssm, first_offset, idx):
    """PSSM score at every position; idx is T as base codes (base_codes)."""
    n = len(T)
    idx = np.minimum(idx, 4)  # spacer (5) scores as the PSSM's "other" slot, like N
    acc = np.zeros(n, dtype=np.float64)
    for i, row in enumerate(pssm):
        row = np.asarray(row, dtype=np.float64)
        off = first_offset + i          # column i sits at p + off
        lo, hi = max(0, -off), min(n, n - off)
        if lo < hi:
            acc[lo:hi] += row[idx[lo + off:hi + off]]
    return np.where(acc < 0, np.ceil(acc - 0.5), np.floor(acc + 0.5)).astype(np.int32)


_BASE_LUT = np.full(256, 4, dtype=np.int32)
for _c, _v in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    _BASE_LUT[ord(_c)] = _v
_BASE_LUT[ord(SPACER)] = 5


def base_codes(T):
    """T as base codes: 0-3 ACGT, 4 other (N), 5 spacer."""
    return _BASE_LUT[np.frombuffer(T.encode("ascii"), dtype=np.uint8)]


_CODES = {}


def genetic_code(table=1):
    """The 64 residues of an NCBI translation table, in TCAG order."""
    code = _CODES.get(table)
    if code is None:
        code = "".join(translate(a + b + c, table) for a in "TCAG" for b in "TCAG" for c in "TCAG")
        _CODES[table] = code
    return code


def translate_codon(c, table=1):
    if SPACER in c:
        return None
    if all(x in NT for x in c):
        return genetic_code(table)[NT[c[0]] * 16 + NT[c[1]] * 4 + NT[c[2]]]
    return "X"


_TCAG_LUT = np.full(256, 4, dtype=np.int64)
for _c, _v in NT.items():
    _TCAG_LUT[ord(_c)] = _v


def translate_frame(nt, off, table=1):
    """nt translated codon by codon from off, as translate_codon would ('X' unless pure ACGT)."""
    n = (len(nt) - off) // 3
    if n <= 0:
        return ""
    b = _TCAG_LUT[np.frombuffer(nt.encode("ascii"), dtype=np.uint8)[off:off + 3 * n]].reshape(n, 3)
    ok = (b < 4).all(axis=1)
    code = np.frombuffer(genetic_code(table).encode("ascii"), dtype=np.uint8)
    aa = np.where(ok, code[np.where(ok, b[:, 0] * 16 + b[:, 1] * 4 + b[:, 2], 0)], ord("X"))
    return aa.astype(np.uint8).tobytes().decode("ascii")


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


# ---------------------------------------------------------------- inputs

def load_msa(path):
    refs, recs, seqs, h = {}, {}, {}, None
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        line = line.rstrip()
        if line.startswith(">"):
            h = line[1:]
            seqs[h] = []
        else:
            seqs[h].append(line)
    for h, s in seqs.items():
        s, f = "".join(s), h.split("|")
        if h.endswith("."):
            refs[f[1] if len(f) > 1 else h] = s
        elif len(f) > 3:
            recs[f[3]] = s
    return refs, recs


class DbGenome:
    """Scaffold windows from the taxon's nt RocksDB (pseq chunks), with a chunk cache.

    Opened lazily per process: a RocksDB handle must not be inherited across fork.
    """

    def __init__(self, dataset_dir, cache_chunks=64):
        self._dir = dataset_dir
        self._cache_chunks = cache_chunks
        self._pid = None
        self._db = self._meta = None
        self._chunks = {}

    def _open(self):
        import wrap_rocks
        self._db = wrap_rocks.RocksDB(f"{self._dir}/sequences/nt", read_only=True)
        self._meta = {}
        for row in (self._db.get("scaffold_index") or "").splitlines():
            parts = row.split("\t")
            if len(parts) == 4:
                self._meta[parts[0]] = (int(parts[1]), int(parts[3]))
        self._pid = os.getpid()
        self._chunks = {}

    def _chunk(self, sid, blk):
        key = (sid, blk)
        got = self._chunks.get(key)
        if got is None:
            raw = self._db.get_bytes(f"pseq:{sid}:{blk}")
            if raw is None:
                raise KeyError(f"pseq:{sid}:{blk} missing from the nt db")
            got = raw.decode("ascii").upper()
            if len(self._chunks) >= self._cache_chunks:
                self._chunks.clear()
            self._chunks[key] = got
        return got

    def _scaffold(self, contig):
        if self._pid != os.getpid():
            self._open()
        meta = self._meta.get(contig)
        if meta is None:
            raise KeyError(f"{contig} not in the nt db")
        return meta

    def length(self, contig):
        return self._scaffold(contig)[1]

    def fetch(self, contig, a, b):
        sid, length = self._scaffold(contig)
        start, end = a - 1, min(b - 1, length - 1)
        first, last = start // PARENT_CHUNK_SIZE, end // PARENT_CHUNK_SIZE
        buf = "".join(self._chunk(sid, blk) for blk in range(first, last + 1))
        off = start - first * PARENT_CHUNK_SIZE
        return buf[off:off + (end - start + 1)]


# ---------------------------------------------------------------- setup

def record_frame(nt, aln, table=1):
    """Offset (0-2) of the reading frame whose translation holds the record's protein."""
    aa = aln.replace("-", "")
    probe = aa[:20]
    frames = [translate_frame(nt, off, table) for off in range(3)]
    for off, t in enumerate(frames):
        if probe and probe in t:
            return off
    best, best_hits = 0, -1  # no exact hit: the frame with most near-matches
    for off, t in enumerate(frames):
        hits = sum(1 for i in range(0, len(t) - len(probe) + 1)
                   if sum(x == y for x, y in zip(t[i:i + len(probe)], probe)) >= 0.8 * len(probe))
        if hits > best_hits:
            best, best_hits = off, hits
    return best


def build_problem(nodes, gff, msa_recs, genome, w_in, w_out, g_full, table=1):
    recs = []
    for n in nodes:
        s = msa_recs[n]
        c0, c1 = len(s) - len(s.lstrip("-")), len(s.rstrip("-")) - 1
        if c1 < c0:
            raise ValueError(f"{n} has no residues in the MSA")
        recs.append(dict(name=n, contig=gff[n][0], gs=gff[n][1], ge=gff[n][2],
                         strand=gff[n][3], c0=c0, c1=c1, aln=s))
    recs.sort(key=lambda r: r["c0"])
    contig, strand = recs[0]["contig"], recs[0]["strand"]
    if not all(r["contig"] == contig and r["strand"] == strand for r in recs):
        return None

    # Transcript coordinates x: 0 at the 5' end of the padded locus. The pad
    # stops at the scaffold ends so the fetched window is exactly lo..hi, which
    # x and the genomic mapping both assume.
    lo = max(1, min(r["gs"] for r in recs) - w_out)
    hi = min(genome.length(contig), max(r["ge"] for r in recs) + w_out)
    for r in recs:
        if strand == "+":
            r["xs"], r["xe"] = r["gs"] - lo, r["ge"] - lo + 1
        else:
            r["xs"], r["xe"] = hi - r["ge"], hi - r["gs"] + 1
    if [r["name"] for r in sorted(recs, key=lambda r: r["xs"])] != [r["name"] for r in recs]:
        raise ValueError("order conflict: MSA order and genomic order disagree")
    X = genome.fetch(contig, lo, hi)
    if strand == "-":
        X = rc(X)

    # Segments: a gap wider than g_full is replaced by a spacer only an intron crosses.
    segs = [[recs[0]["xs"], None]]
    for u, v in zip(recs, recs[1:]):
        if v["xs"] - u["xe"] > g_full:
            segs[-1][1] = u["xe"] + w_out
            segs.append([v["xs"] - w_out, None])
    segs[-1][1] = recs[-1]["xe"]
    T, tx = [], []
    for i, (a, b) in enumerate(segs):
        if i:
            T.append(SPACER * SKIP_INTRON)
            tx.append(np.full(SKIP_INTRON, -1, dtype=np.int64))
        T.append(X[a:b])
        tx.append(np.arange(a, b, dtype=np.int64))
    T = "".join(T)
    tx = np.concatenate(tx)
    # x -> t, -1 where x is not in T (inside a spacer)
    x2t = np.full(max(len(X), int(tx.max()) + 1), -1, dtype=np.int64)
    kept = np.flatnonzero(tx >= 0)
    x2t[tx[kept]] = kept

    def t_of(a, b):
        t = x2t[a:b]
        if len(t) != b - a or (t < 0).any():
            raise KeyError(next(x for x in range(a, b) if x >= len(x2t) or x2t[x] < 0))
        return t

    # Codons starting inside a record must use one of the covering records' frames;
    # the frame is the one whose translation contains the record's protein (older
    # GFF spans are not codon-aligned).
    fmask = np.zeros(len(X), dtype=np.int8)
    for r in recs:
        r["foff"] = record_frame(X[r["xs"]:r["xe"]], r["aln"], table)
        fmask[r["xs"]:r["xe"]] |= np.int8(1 << ((r["xs"] + r["foff"]) % 3))

    # Region: 0 record, 1 between records, 2 pad.
    region = np.full(len(T), 2, dtype=np.int8)
    for u, v in zip(recs, recs[1:]):
        t = x2t[u["xe"]:v["xs"]]
        region[t[t >= 0]] = 1
    for r in recs:
        region[t_of(r["xs"], r["xe"])] = 0

    # Introns: between records, reaching at most w_in into a record.
    core = np.zeros(len(T), dtype=bool)
    for i, r in enumerate(recs):
        cs = r["xs"] if i == 0 else r["xs"] + w_in
        ce = r["xe"] if i == len(recs) - 1 else r["xe"] - w_in
        if ce <= cs:
            mid = (r["xs"] + r["xe"]) // 2
            cs, ce = mid, mid + 1
        r["core"] = (int(t_of(cs, cs + 1)[0]), int(t_of(ce - 1, ce)[0]) + 1)
        core[r["core"][0]:r["core"][1]] = True
    first = int(np.argmax(core))
    last = len(core) - int(np.argmax(core[::-1]))
    core[:first] = True  # nothing before the first record's core
    core[last:] = True
    return dict(recs=recs, contig=contig, strand=strand, lo=lo, hi=hi, T=T, tx=tx, table=table,
                core=core, region=region, fmask=fmask)


HALF_BITS = 2.0 / math.log(2.0)  # nats -> half-bits (BLOSUM62 units)
STOP = -4.0  # a stop codon at a match node (BLOSUM62 '*' vs residue)
NEGF = -1e18  # the kernel treats anything above -1e17 as a real score
HMM_AA = "ACDEFGHIKLMNPQRSTVWY"
BAND_FULL_FRAC = 0.6  # if the band is this much of the locus, don't band at all
BAND_DIAG = 450  # nt either side of a row's expected codon inside its record
BAND_JUNCTION = 40  # rows this many residues from a record end also span the gap
BAND_DIAG_MIN_RES = 150  # shorter records keep the full span on every row
ALPHA = substitution_matrices.load("BLOSUM62").alphabet  # residue codes the kernel uses
_AIDX = {a: i for i, a in enumerate(ALPHA)}
_COD64 = {}


def codon_residues(table=1):
    """ALPHA index of each codon's residue (codons in ACGT order) under an NCBI table."""
    got = _COD64.get(table)
    if got is None:
        got = np.array([_AIDX[translate_codon("ACGT"[i // 16] + "ACGT"[(i // 4) % 4] + "ACGT"[i % 4], table)]
                        for i in range(64)], dtype=np.int32)
        _COD64[table] = got
    return got


# ---------------------------------------------------------------- HMM

def build_hmm(gene, refs, table=1):
    """bathbuild from the reference rows only (candidates would make it circular).

    BATH3/f is HMMER3's layout plus a CODON TABLE line, which parse_hmm skips.
    """
    with tempfile.TemporaryDirectory(prefix="forced_splice_") as tmp:
        afa, bhmm = os.path.join(tmp, "refs.afa"), os.path.join(tmp, "model.bhmm")
        with open(afa, "w") as f:
            for name, s in refs.items():
                f.write(f">{name}\n{s.replace('*', 'X')}\n")
        subprocess.run(["bathbuild", "--informat", "afa", "--cpu", "1", "--ct", str(table),
                        *_CALIBRATION, "-n", gene, bhmm, afa], check=True, stdout=subprocess.DEVNULL)
        return parse_hmm(bhmm)


# E-value calibration only fills the STATS lines, which nothing here reads; a
# token sample (1 makes bathbuild fail) leaves the parameters we use unchanged.
_CALIBRATION = ("--EmL", "10", "--EmN", "10", "--EvL", "10", "--EvN", "10", "--EfL", "10", "--EfN", "10")


def _ln_probs(text, cols):
    """A run of '-ln p' fields ('*' is p = 0) as rows of ln p."""
    return -np.array(text.replace("*", "inf").split(), dtype=np.float64).reshape(-1, cols)


def parse_hmm(path):
    """The model body as arrays of ln p: match/ins (node x 20), t (node x 7), plus MAP and consensus."""
    lines = open(path).read().split("\n")
    i = next(n for n, l in enumerate(lines) if l.startswith("HMM "))
    i += 2  # skip the transition header
    if lines[i].split()[0] == "COMPO":
        i += 1
    end = next(n for n in range(i, len(lines)) if lines[n].startswith("//"))
    body = lines[i + 2:end]
    m = [l.split() for l in body[0::3]]
    return dict(t0=_ln_probs(lines[i + 1], 7)[0],
                match=_ln_probs(" ".join(" ".join(x[1:21]) for x in m), 20),
                ins=_ln_probs(" ".join(body[1::3]), 20), t=_ln_probs(" ".join(body[2::3]), 7),
                map=[int(x[21]) - 1 if x[21] != "-" else None for x in m], cons=[x[22] for x in m])


def node_problem(prob, hmm):
    """Replace the single-reference query with the HMM nodes spanning the isoform."""
    c0 = min(r["c0"] for r in prob["recs"])
    c1 = max(r["c1"] for r in prob["recs"])
    idx = [j for j, m in enumerate(hmm["map"]) if m is not None and c0 <= m <= c1]
    prob = dict(prob)
    prob["nodes"] = idx
    prob["Pcol"] = [hmm["map"][j] for j in idx]
    prob["P"] = "".join(hmm["cons"][j].upper() for j in idx)
    return prob


def hmm_tables(hmm):
    """Every node's emissions (BLOSUM alphabet) and transitions in half-bits, built once per model."""
    got = hmm.get("tables")
    if got is None:
        n = len(hmm["map"])
        with np.errstate(invalid="ignore"):  # -inf - -inf, as the per-value arithmetic gave
            # HMMER3 insert emissions are the background
            lo = (hmm["match"] - hmm["ins"]) * HALF_BITS
        col = {a: i for i, a in enumerate(HMM_AA)}
        em = np.zeros((n, len(ALPHA)), dtype=np.float64)
        for c, a in enumerate(ALPHA):
            if a in col:
                em[:, c] = lo[:, col[a]]
            elif a == "*":
                em[:, c] = STOP
            elif a == "B":
                em[:, c] = (lo[:, col["D"]] + lo[:, col["N"]]) / 2
            elif a == "Z":
                em[:, c] = (lo[:, col["E"]] + lo[:, col["Q"]]) / 2
        t = hmm["t"]
        t = np.ascontiguousarray(np.where(t > -np.inf, t * HALF_BITS, NEGF).T)
        got = hmm["tables"] = (em, t)
    return got


def hmm_arrays(prob, hmm):
    """Emission log-odds per node (in the BLOSUM alphabet) and transitions, in half-bits."""
    em_all, t_all = hmm_tables(hmm)
    idx = np.asarray(prob["nodes"], dtype=np.int64)
    Lp = len(idx)
    em = em_all[idx]
    # t[r] = transitions from node r to r+1 (row r = r nodes consumed); t order
    # in the file: m->m m->i m->d i->m i->i d->m d->d
    T = np.full((7, Lp + 1), NEGF, dtype=np.float64)
    first = prob["nodes"][0]
    prev = hmm["t0"] if first == 0 else hmm["t"][first - 1]
    T[0, 0] = 0.0                                    # entry into the first node's M
    T[2, 0] = max(prev[2], math.log(1e-3)) * HALF_BITS  # or its D
    T[6, 0] = 0.0
    T[:, 1:Lp] = t_all[:, idx[:-1]]
    T[0, Lp] = 0.0  # M -> end
    T[5, Lp] = 0.0  # D -> end
    return em, T


# ---------------------------------------------------------------- DP kernel

@njit(cache=True)
def _kernel_hmm(em, T, codaa, frame_ok, Tb, don, acc, zstart, cod64, fs, skip, L, LS,
                lo, hi, rs, re, off):
    """Banded Viterbi: row r only visits DNA lo[r]..hi[r] (its record and neighbours).

    Pointer arrays are ragged: row r's band sits at off[r] + (k - lo[r]). Value rows are
    reused buffers, reset over rs[r]..re[r] each row, which covers everything this
    row reads and everything the next row reads back from it.

    A split-codon intron keeps, per zone, the best open entry for each donor-side
    base (phase 1) or base pair (phase 2); at each acceptor the row folds those
    into the one value the next row reads (h1/h2), scored with the next node.
    """
    Lp, D1 = em.shape[0], codaa.shape[0]
    D = D1 - 1
    neg = -1e18
    half = -1e17
    shp = off[Lp + 1]
    pBin = np.full(shp, -1, np.int8)
    pML = np.full(shp, -1, np.int8)
    pM = np.full(shp, -1, np.int8)
    pMd = np.full(shp, -1, np.int32)
    pX = np.full(shp, -1, np.int8)
    pY = np.full(shp, -1, np.int8)
    pF = np.full(shp, -1, np.int8)
    pBP = np.full(shp, -1, np.int8)
    pE = np.full(shp, -1, np.int8)
    pI = np.full(shp, -1, np.int8)
    pIL = np.full(shp, -1, np.int8)
    pA = np.full(shp, -1, np.int8)

    # carried between rows
    Binp = np.full(D1, neg); Binc = np.full(D1, neg)
    MLp = np.full(D1, neg); MLc = np.full(D1, neg)
    Xp = np.full(D1, neg); Xc = np.full(D1, neg)
    Ip = np.full(D1, neg); Ic = np.full(D1, neg)
    ILp = np.full(D1, neg); ILc = np.full(D1, neg)
    # best split-codon entry with its acceptor at a, and its donor
    h1p = np.full(D1, neg); h1c = np.full(D1, neg)
    h1dp = np.full(D1, -1, np.int32); h1dc = np.full(D1, -1, np.int32)
    h2p = np.full(D1, neg); h2c = np.full(D1, neg)
    h2dp = np.full(D1, -1, np.int32); h2dc = np.full(D1, -1, np.int32)
    # row-local
    BPc = np.full(D1, neg)
    Yc = np.full(D1, neg)
    e0 = np.full(D1, neg)
    e1 = np.full(D1, neg)  # phase 1 entry at donor k; its channel is Tb[k-1]
    e2 = np.full(D1, neg)  # phase 2; channel Tb[k-2]*4 + Tb[k-1]
    o1 = np.full(4, neg); o1d = np.full(4, -1, np.int32)    # open in this zone
    o2 = np.full(16, neg); o2d = np.full(16, -1, np.int32)
    emr = np.zeros(64)  # the next node's emission for each codon

    # Row and cell invariants are hoisted into locals: numba can't prove the
    # value arrays don't alias, so it reloads every array read after a store.
    # M, F and A are only read in their own cell and stay scalars.
    for r in range(Lp + 1):
        a0, a1 = rs[r], re[r]
        Yc[a0:a1] = neg; BPc[a0:a1] = neg; e0[a0:a1] = neg
        Binc[a0:a1] = neg; MLc[a0:a1] = neg; Xc[a0:a1] = neg
        Ic[a0:a1] = neg; ILc[a0:a1] = neg
        e1[a0:a1] = neg; e2[a0:a1] = neg
        h1c[a0:a1] = neg; h1dc[a0:a1] = -1; h2c[a0:a1] = neg; h2dc[a0:a1] = -1
        if r < Lp:
            for i in range(64):
                emr[i] = em[r, cod64[i]]
        lo_r, hi_r, ro = lo[r], hi[r], off[r]
        t_mm, t_mi, t_ym, t_yy, t_xm = T[0, r], T[1, r], T[3, r], T[4, r], T[5, r]
        if r > 0:
            emj = em[r - 1]
            t_mx, t_xx = T[2, r - 1], T[6, r - 1]
        else:
            emj = em[0]
            t_mx = t_xx = neg
        for k in range(lo_r, hi_r + 1):
            kk = k - lo_r
            ck = codaa[k]
            cod_ok = k >= 3 and ck >= 0 and frame_ok[k]
            dk = don[k] if k < D else neg
            mk = xk = yk = fk = ak = neg
            if r > 0:
                best, ptr, dn = neg, -1, -1
                if cod_ok and Binp[k - 3] > half:
                    best, ptr = Binp[k - 3] + emj[ck], 0
                if k >= 3 and h1p[k - 3] > best:
                    best, ptr, dn = h1p[k - 3], 5, h1dp[k - 3]
                if k >= 2 and h2p[k - 2] > best:
                    best, ptr, dn = h2p[k - 2], 6, h2dp[k - 2]
                if best > half:
                    mk, pM[ro + kk], pMd[ro + kk] = best, ptr, dn
                # delete state of node r
                vo, ve = MLp[k] + t_mx, Xp[k] + t_xx
                if vo > half or ve > half:
                    if ve > vo:
                        xk, pX[ro + kk] = ve, 1
                    else:
                        xk, pX[ro + kk] = vo, 0
                    Xc[k] = xk
                if mk >= xk:
                    BPc[k], pBP[ro + kk] = mk, 0
                else:
                    BPc[k], pBP[ro + kk] = xk, 1
            # insert state after node r
            if cod_ok:
                vo, ve = MLc[k - 3] + t_mi, Yc[k - 3] + t_yy
                if vo > half or ve > half:
                    if ve > vo:
                        yk, pY[ro + kk] = ve, 1
                    else:
                        yk, pY[ro + kk] = vo, 0
                    Yc[k] = yk
            # frameshift
            if k >= 1:
                tb1 = Tb[k - 1]
                bp1 = BPc[k - 1]
                if tb1 != 5 and bp1 > half:
                    fk, pF[ro + kk] = bp1 + fs, 1
                if k >= 2 and tb1 != 5 and Tb[k - 2] != 5:
                    bp2 = BPc[k - 2]
                    if bp2 > half and bp2 + fs > fk:
                        fk, pF[ro + kk] = bp2 + fs, 2
            # phase 0 intron entry
            e, pe = mk, 0
            if xk > e:
                e, pe = xk, 1
            if yk > e:
                e, pe = yk, 2
            if fk > e:
                e, pe = fk, 3
            pE[ro + kk] = pe
            if dk > half and e > half:
                e0[k] = e + dk
            z = zstart[k] if k < D else -1
            if z >= 0:
                v, p = neg, -1
                if k - 1 >= z and Ic[k - 1] > half:
                    v, p = Ic[k - 1], 0
                d = k - L + 1
                if d >= z and e0[d] > v:
                    v, p = e0[d], 1
                if p >= 0:
                    Ic[k], pI[ro + kk] = v, p
                # long intron (>= LS nt): may skip family residues (deletion / missed exon)
                v, p = neg, -1
                if k - 1 >= z and ILc[k - 1] > half:
                    v, p = ILc[k - 1], 0
                d = k - LS + 1
                if d >= z and e0[d] > v:
                    v, p = e0[d], 1
                if r > 0 and ILp[k] > half and ILp[k] + skip > v:
                    v, p = ILp[k] + skip, 2
                if p >= 0:
                    ILc[k], pIL[ro + kk] = v, p
            if k >= 1:
                ak1 = acc[k - 1]
                if ak1 > half:
                    i1 = Ic[k - 1]
                    if i1 > half:
                        ak, pA[ro + kk] = i1 + ak1, 0
                    il1 = ILc[k - 1]
                    if il1 > half and il1 + ak1 > ak:
                        ak, pA[ro + kk] = il1 + ak1, 1
            # match-like states (M, after a frameshift, after an intron); row 0 is the start
            if r == 0:
                if Tb[k] != 5 or k == D:
                    MLc[k], pML[ro + kk] = 0.0, 9
                mlk = MLc[k]
            else:
                mlk, pml = mk, 0
                if fk > mlk:
                    mlk, pml = fk, 3
                if ak > mlk:
                    mlk, pml = ak, 4
                MLc[k], pML[ro + kk] = mlk, pml
            # ready to enter node r+1
            bi, pbi = mlk + t_mm, 0
            if yk + t_ym > bi:
                bi, pbi = yk + t_ym, 1
            if xk + t_xm > bi:
                bi, pbi = xk + t_xm, 2
            if bi > half:
                Binc[k], pBin[ro + kk] = bi, pbi
            # split-codon intron entries (exit into the next row)
            if dk > half:
                if k >= 1 and Tb[k - 1] < 4 and Binc[k - 1] > half:
                    e1[k] = Binc[k - 1] + dk
                if k >= 2 and Tb[k - 2] < 4 and Tb[k - 1] < 4 and Binc[k - 2] > half:
                    e2[k] = Binc[k - 2] + dk
            if z >= 0:
                if k - 1 < z or k == lo_r:  # a new zone, or the band's first column
                    o1[:] = neg; o1d[:] = -1; o2[:] = neg; o2d[:] = -1
                d = k - L + 1
                if d >= z:
                    if e1[d] > half:
                        b = Tb[d - 1]
                        if e1[d] > o1[b]:
                            o1[b], o1d[b] = e1[d], d
                    if e2[d] > half:
                        c = Tb[d - 2] * 4 + Tb[d - 1]
                        if e2[d] > o2[c]:
                            o2[c], o2d[c] = e2[d], d
                # fold for the next row: acceptor at k, codon completed after it
                ak0 = acc[k]
                if r < Lp and ak0 > half and Tb[k + 1] < 4:
                    if k + 2 <= D and Tb[k + 2] < 4:
                        x = Tb[k + 1] * 4 + Tb[k + 2]
                        bv, bd = neg, -1
                        for b in range(4):
                            if o1[b] > half:
                                v = o1[b] + ak0 + emr[b * 16 + x]
                                if v > bv:
                                    bv, bd = v, o1d[b]
                        h1c[k], h1dc[k] = bv, bd
                    y = Tb[k + 1]
                    bv, bd = neg, -1
                    for c in range(16):
                        if o2[c] > half:
                            v = o2[c] + ak0 + emr[(c >> 2) * 16 + (c & 3) * 4 + y]
                            if v > bv:
                                bv, bd = v, o2d[c]
                    h2c[k], h2dc[k] = bv, bd
        Binp, Binc = Binc, Binp
        MLp, MLc = MLc, MLp
        Xp, Xc = Xc, Xp
        Ip, Ic = Ic, Ip
        ILp, ILc = ILc, ILp
        h1p, h1c = h1c, h1p
        h1dp, h1dc = h1dc, h1dp
        h2p, h2c = h2c, h2p
        h2dp, h2dc = h2dc, h2dp
    return pBin, pML, pM, pMd, pX, pY, pF, pBP, pE, pI, pIL, pA, Binp


def row_bands(prob, D, margin=90):
    """DNA window each row may use.

    An intron may not cross a record core (zstart), so within one row a path can
    only move between the zone before its record and the zone after it. A row
    between records gets that whole span: the previous record's core end to the
    next record's core start. A row inside its record follows the record's
    codons, BAND_DIAG either side of where its residue sits, and takes the full
    span only within BAND_JUNCTION residues of a record end, where the introns
    are.
    """
    recs, pcol = prob["recs"], np.asarray(prob["Pcol"])
    n = len(recs)
    cs = np.array([r["core"][0] for r in recs], dtype=np.int64)
    ce = np.array([r["core"][1] for r in recs], dtype=np.int64)
    c0 = np.array([r["c0"] for r in recs], dtype=np.int64)
    Lp = len(pcol)
    lo = np.empty(Lp + 1, dtype=np.int64)
    hi = np.empty(Lp + 1, dtype=np.int64)
    i = np.clip(np.searchsorted(c0, pcol, side="right") - 1, 0, n - 1)
    # The span reaches past short records to the nearest long one on each side:
    # a path often bypasses a short record, placing its residues in the gap beyond.
    rec_res = np.array([sum(c != "-" for c in r["aln"][r["c0"]:r["c1"] + 1]) for r in recs])
    anchor = rec_res > 2 * BAND_JUNCTION
    prev_ce = np.zeros(n, dtype=np.int64)
    next_cs = np.full(n, D, dtype=np.int64)
    for j in range(1, n):
        prev_ce[j] = ce[j - 1] if anchor[j - 1] else prev_ce[j - 1]
    for j in range(n - 2, -1, -1):
        next_cs[j] = cs[j + 1] if anchor[j + 1] else next_cs[j + 1]
    zlo = prev_ce[i] - margin
    zhi = next_cs[i] + margin
    # Residue index of each row within its record, and the codon end it implies.
    inside = np.zeros(Lp, dtype=bool)
    ridx = np.zeros(Lp, dtype=np.int64)
    nres = np.zeros(Lp, dtype=np.int64)
    x = np.zeros(Lp, dtype=np.int64)
    for j, r in enumerate(recs):
        rows = np.flatnonzero(i == j)
        if not len(rows):
            continue
        filled = np.frombuffer(r["aln"].encode("ascii"), dtype=np.uint8) != ord("-")
        cum = np.concatenate(([0], np.cumsum(filled)))
        p = pcol[rows]
        inside[rows] = p <= r["c1"]
        ridx[rows] = cum[np.minimum(p, r["c1"])] - cum[r["c0"]]
        nres[rows] = cum[r["c1"] + 1] - cum[r["c0"]]
        x[rows] = r["xs"] + r["foff"] + 3 * ridx[rows] + 3
    tx = prob["tx"]
    kept = np.flatnonzero(tx >= 0)
    t = kept[np.clip(np.searchsorted(tx[kept], x), 0, len(kept) - 1)]
    # A junction row may place its residue in either neighbouring gap (a short
    # record is often bypassed), so it gets the whole span, not just its side.
    junction = ((ridx < BAND_JUNCTION) | (nres - ridx <= BAND_JUNCTION)
                | (nres <= BAND_DIAG_MIN_RES))
    # Columns with no HMM node between two rows are crossed as inserts on the
    # first row, so each row also reaches its neighbours' positions.
    t_prev = np.concatenate((t[:1], t[:-1]))
    t_next = np.concatenate((t[1:], t[-1:]))
    dlo = np.where(junction, zlo, np.minimum(t_prev, t) - BAND_DIAG)
    dhi = np.where(junction, zhi, np.maximum(t, t_next) + BAND_DIAG)
    lo[1:] = np.where(inside, dlo, zlo)
    hi[1:] = np.where(inside, dhi, zhi)
    lo[0], hi[0] = lo[1] - 3, hi[1]
    np.clip(lo, 0, D, out=lo)
    np.clip(hi, 0, D, out=hi)
    if (hi - lo + 1).mean() > BAND_FULL_FRAC * (D + 1):
        lo[:] = 0
        hi[:] = D
    nlo = np.append(lo[1:], lo[-1])
    nhi = np.append(hi[1:], hi[-1])
    # e0 is read up to SKIP_INTRON back (the long intron), so reset that far.
    rs = np.clip(np.minimum(lo, nlo) - max(MIN_INTRON, SKIP_INTRON) - 3, 0, D + 1)
    re = np.clip(np.maximum(hi, nhi) + 2, 0, D + 1)
    return lo, hi, rs, re, _row_offsets(lo, hi)


def _row_offsets(lo, hi):
    """Start of each row in the ragged pointer arrays; the last entry is the total."""
    return np.concatenate(([0], np.cumsum(hi - lo + 1))).astype(np.int64)


def _warm_kernel():
    """Load the compiled kernel before forking, so the workers inherit it
    instead of each reading numba's cache at once. Same argument types as
    align_hmm, on an empty one-node problem."""
    D = 6
    lo, hi = np.zeros(2, dtype=np.int64), np.full(2, D, dtype=np.int64)
    _kernel_hmm(np.zeros((1, len(ALPHA))), np.zeros((7, 2)), np.full(D + 1, -1, dtype=np.int32),
                np.ones(D + 1, dtype=np.bool_), np.full(D + 1, 4, dtype=np.int32),
                np.full(D, NEGF), np.full(D, NEGF), np.full(D, -1, dtype=np.int32),
                codon_residues(1), float(FRAMESHIFT), float(SKIP), MIN_INTRON, SKIP_INTRON,
                lo, hi, np.zeros(2, dtype=np.int64), np.full(2, D + 1, dtype=np.int64),
                _row_offsets(lo, hi))


def align_hmm(prob, hmm, bands=None):
    """Banded when given row_bands' output, else the full grid."""
    T, D = prob["T"], len(prob["T"])
    em, trans = hmm_arrays(prob, hmm)
    codes = base_codes(T)                       # 0-3 ACGT, 4 N, 5 spacer
    Tb = np.append(codes, 4).astype(np.int32)
    cod64 = codon_residues(prob["table"])
    # codon ending at k: spacer -> -1, any N -> 'X', else the translated residue
    codaa = np.full(D + 1, -1, dtype=np.int32)
    if D >= 3:
        b1, b2, b3 = codes[:-2], codes[1:-1], codes[2:]
        real = (b1 < 4) & (b2 < 4) & (b3 < 4)
        spacer_in = (b1 == 5) | (b2 == 5) | (b3 == 5)
        body = np.where(real, cod64[np.clip(b1 * 16 + b2 * 4 + b3, 0, 63)],
                        np.where(spacer_in, -1, _AIDX["X"]))
        codaa[3:] = body
    tx, fmask = prob["tx"], prob["fmask"]
    frame_ok = np.ones(D + 1, dtype=np.bool_)
    if D >= 3:
        xs = tx[:D - 2]
        bits = np.where(xs >= 0, fmask[np.clip(xs, 0, None)], 0)
        frame_ok[3:] = (xs < 0) | (bits == 0) | (((bits >> (np.abs(xs) % 3)) & 1) != 0)
    ss5 = splice_scores(T, SS5_LOG, -SS5_AFTER, codes)
    ss3 = splice_scores(T, SS3_LOG, -SS3_LAST, codes)
    core = prob["core"]
    spacer = codes == 5
    # a splice window may not reach into the spacer: no spacer base in the model's span
    cs = np.concatenate(([0], np.cumsum(spacer)))
    idx = np.arange(D)
    d_lo, d_hi = np.maximum(0, idx - 3), np.minimum(D, idx + 6)
    a_lo, a_hi = np.maximum(0, idx - 13), np.minimum(D, idx + 2)
    d_clean = (cs[d_hi] - cs[d_lo]) == 0
    a_clean = (cs[a_hi] - cs[a_lo]) == 0
    nxt = np.append(codes[1:], 4)
    prv = np.append(4, codes[:-1])
    gt_gc = (codes == 2) & ((nxt == 3) | (nxt == 1))      # GT or GC
    ag = (prv == 0) & (codes == 2)                        # AG, scored at its G
    ok = ~core[:D] & ~spacer
    don = np.where(ok & d_clean, ss5 + INTRON_OPEN + np.where(gt_gc, 0, NONCANON), NEGF).astype(np.float64)
    acc = np.where(ok & a_clean, ss3 + np.where(ag, 0, NONCANON), NEGF).astype(np.float64)
    # zone = maximal run of non-core positions; an intron may not cross a record core
    last_core = np.maximum.accumulate(np.where(core[:D], idx, -1))
    zstart = np.where(core[:D], -1, last_core + 1).astype(np.int32)
    if bands is None:
        Lp = len(prob["P"])
        lo = np.zeros(Lp + 1, dtype=np.int64)
        hi = np.full(Lp + 1, D, dtype=np.int64)
        rs = np.zeros(Lp + 1, dtype=np.int64)
        re = np.full(Lp + 1, D + 1, dtype=np.int64)
        off = _row_offsets(lo, hi)
    else:
        lo, hi, rs, re, off = bands
    out = _kernel_hmm(em, trans, codaa, frame_ok, Tb, don, acc, zstart, cod64,
                      float(FRAMESHIFT), float(SKIP), MIN_INTRON, SKIP_INTRON,
                      lo, hi, rs, re, off)
    names = ("pBin", "pML", "pM", "pMd", "pX", "pY", "pF", "pBP", "pE", "pI", "pIL", "pA", "lastBin")
    dp = dict(zip(names, out))
    dp.update(don=don, acc=acc, codaa=codaa, lo=lo, hi=hi, off=off,
              banded=not (lo[0] == 0 and hi[0] == D))
    return dp


def _run_end(row, k, base):
    """Walking an intron down from column k: the first column below k whose pointer isn't 0.

    row is band-relative (column c at row[c - base]). A run that leaves the band
    returns base - 1, so the next lookup fails as a column-by-column walk would.
    """
    j, step = k - 1 - base, 64
    while j >= 0:
        i0 = max(0, j - step + 1)
        nz = np.flatnonzero(row[i0:j + 1])
        if len(nz):
            return base + i0 + int(nz[-1])
        j, step = i0 - 1, step * 4
    return base - 1


class BandExit(RuntimeError):
    """The traceback stepped outside the band; only the full grid can follow it."""


class LocusTooLarge(Exception):
    """The grid this locus needs is over max_cells."""


def traceback_hmm(prob, dp):
    Lp = len(prob["P"])
    raw = {k: dp[k] for k in ("pBin", "pML", "pM", "pMd", "pX", "pY", "pF", "pBP", "pE", "pI", "pIL", "pA")}
    lo, hi, off = dp["lo"], dp["hi"], dp["off"]

    class _Band:  # ragged pointer arrays: row's column k at off[row] + k - lo[row]
        def __init__(self, arr):
            self.arr = arr

        def __getitem__(self, rk):
            row, col = rk
            j = col - lo[row]
            if j < 0 or j > hi[row] - lo[row]:
                raise BandExit(f"traceback left the band at row {row}, dna {col}")
            return self.arr[off[row] + j]

    touched = [False]

    Dna = len(prob["T"])

    def note(row, col):
        # only a real band edge counts; lo=0 / hi=D are the ends of the locus
        if dp["banded"] and ((col <= lo[row] and lo[row] > 0)
                             or (col >= hi[row] and hi[row] < Dna)):
            touched[0] = True

    g = {name: _Band(arr) for name, arr in raw.items()}
    last = dp["lastBin"][lo[Lp]:hi[Lp] + 1]
    k = int(lo[Lp] + np.argmax(last))
    score = float(dp["lastBin"][k])
    if score <= -1e17:
        raise BandExit("no path inside the band")
    r, st, ev = Lp, "Bin", []
    a_end = None
    while True:
        note(r, k)
        if st == "Bin":
            if r == 0:
                break
            st = {0: "ML", 1: "Y", 2: "X"}[int(g["pBin"][r, k])]
        elif st == "ML":
            p = int(g["pML"][r, k])
            if p == 9:
                break
            st = {0: "M", 3: "F", 4: "A"}[p]
        elif st == "BP":
            st = {0: "M", 1: "X"}[int(g["pBP"][r, k])]
        elif st == "E":
            st = {0: "M", 1: "X", 2: "Y", 3: "F"}[int(g["pE"][r, k])]
        elif st == "M":
            p = int(g["pM"][r, k])
            if p == 0:
                ev.append(("M", r, k))
                r, k, st = r - 1, k - 3, "Bin"
            else:
                ph = 1 if p == 5 else 2
                a = k - 3 if ph == 1 else k - 2
                d = int(g["pMd"][r, k])
                ev.append(("S", r, k, d, a, ph))
                ev.append(("I", d, a))
                r, k, st = r - 1, d - ph, "Bin"
        elif st == "X":
            p = int(g["pX"][r, k])
            r, st = r - 1, ("X" if p == 1 else "ML")
        elif st == "Y":
            p = int(g["pY"][r, k])
            k, st = k - 3, ("Y" if p == 1 else "ML")
        elif st == "F":
            n = int(g["pF"][r, k])
            ev.append(("F", r, k, n))
            k, st = k - n, "BP"
        elif st == "A":
            a_end = k - 1
            st = "I" if int(g["pA"][r, k]) == 0 else "IL"
            k -= 1
        elif st == "I":
            p = int(g["pI"][r, k])
            if p == 0:
                k = _run_end(raw["pI"][off[r]:off[r + 1]], k, int(lo[r]))
            elif p == 1:
                d = k - MIN_INTRON + 1
                ev.append(("I", d, a_end))
                k, st = d, "E"
            else:
                raise RuntimeError(f"bad intron pointer r={r} k={k}")
        elif st == "IL":
            p = int(g["pIL"][r, k])
            if p == 0:
                k = _run_end(raw["pIL"][off[r]:off[r + 1]], k, int(lo[r]))
            elif p == 1:
                d = k - SKIP_INTRON + 1
                ev.append(("I", d, a_end))
                k, st = d, "E"
            elif p == 2:
                r -= 1
            else:
                raise RuntimeError(f"bad long-intron pointer r={r} k={k}")
        else:
            raise RuntimeError(st)
    ev.reverse()
    return score, ev, touched[0]


def align_trace(prob, hmm, max_cells=None):
    """Banded run; redo unbanded if the best path reached or left a band edge.

    max_cells caps each grid as it is allocated: the band first, the full grid
    only when the redo needs it. Over the cap raises LocusTooLarge.
    """
    rows, D = len(prob["P"]) + 1, len(prob["T"])
    bands = row_bands(prob, D)
    if max_cells is not None and bands[4][-1] > max_cells:
        raise LocusTooLarge
    dp = align_hmm(prob, hmm, bands)
    try:
        score, ev, touched = traceback_hmm(prob, dp)
    except BandExit:
        touched = True
    if touched:
        if max_cells is not None and rows * (D + 1) > max_cells:
            raise LocusTooLarge
        dp = align_hmm(prob, hmm)
        score, ev, _ = traceback_hmm(prob, dp)
    return dp, score, ev


_CANON = {("GT", "AG"), ("GC", "AG")}


def summarize(prob, dp, ev):
    """Frameshifts, in-frame stops and the non-canonical intron count along the
    traceback, each disablement marked by whether no intron fits there: inside
    a record, or in a gap between records shorter than MIN_INTRON."""
    T, tx, strand, recs = prob["T"], prob["tx"], prob["strand"], prob["recs"]
    codaa, region = dp["codaa"], prob["region"]

    def g(t):
        x = int(tx[t])
        return prob["lo"] + x if strand == "+" else prob["hi"] - x

    def tight(gpos):
        x = gpos - prob["lo"] if strand == "+" else prob["hi"] - gpos
        for rec in recs:
            if rec["xs"] <= x < rec["xe"]:
                return True
        for u, v in zip(recs, recs[1:]):
            if u["xe"] <= x < v["xs"]:
                return v["xs"] - u["xe"] < MIN_INTRON
        return False

    fs, stops, nonc = [], [], 0
    for e in ev:
        kind = e[0]
        if kind == "M":
            _, r, k = e
            if ALPHA[codaa[k]] == "*":
                gp = g(k - 3)
                stops.append((gp, prob["Pcol"][r - 1], int(region[k - 3]), tight(gp)))
        elif kind == "S":
            _, r, k, d, a, ph = e
            if translate_codon(T[d - ph:d] + T[a + 1:a + 1 + 3 - ph], prob["table"]) == "*":
                gp = g(a + 1)
                stops.append((gp, prob["Pcol"][r - 1], int(region[a + 1]), tight(gp)))
        elif kind == "F":
            _, r, k, n = e
            gp = g(k - n)
            fs.append((gp, n, int(region[k - n]), tight(gp)))
        elif kind == "I":
            d, a = e[1], e[2]
            if (T[d:d + 2], T[a - 1:a + 1]) not in _CANON:
                nonc += 1
    return fs, stops, nonc


# ---------------------------------------------------------------- entry point

_WORKER = {}


def _msa_path(aa_dir, gene):
    """The MSA pseudogene_detect reads, so both analyses see the same file."""
    from .pseudogene_detect import _find_msa_file
    got = _find_msa_file(aa_dir, gene)
    if got is None:
        raise FileNotFoundError(f"no MSA for {gene} in {aa_dir}")
    return got


class Findings:
    """What the alignment found for one cluster, as plain data for the caller."""

    __slots__ = ("frameshifts", "stops", "noncanonical", "note")

    def __init__(self, frameshifts=(), stops=(), noncanonical=0, note=""):
        self.frameshifts = list(frameshifts)   # (genomic, nt, region, no_intron_fits)
        self.stops = list(stops)               # (genomic, ref_col, region, no_intron_fits)
        self.noncanonical = noncanonical
        self.note = note

    @property
    def strict(self):
        """Disablements where no intron could fit: in a record, or a gap < 30 nt."""
        return (sum(1 for f in self.frameshifts if f[3])
                + sum(1 for s in self.stops if s[3]) + self.noncanonical)

    def flags(self, gap=False):
        """Tag string, e.g. 'fs:2;stop:1;noncanonical:1'."""
        fs = sum(1 for f in self.frameshifts if bool(f[3]) != gap)
        st = sum(1 for s in self.stops if bool(s[3]) != gap)
        out = []
        if fs:
            out.append(f"fs:{fs}")
        if st:
            out.append(f"stop:{st}")
        if not gap and self.noncanonical:
            out.append(f"noncanonical:{self.noncanonical}")
        return ";".join(out)


def _init_worker(aa_dir, dataset_dir, opts, prebuilt):
    _WORKER.update(aa_dir=aa_dir, genome=DbGenome(dataset_dir), opts=opts, prebuilt=prebuilt)


def _load_gene(aa_dir, gene, table):
    """(record MSA rows, profile HMM) for a gene."""
    refs, msa = load_msa(_msa_path(aa_dir, gene))
    return msa, build_hmm(gene, refs, table)


def _try_load_gene(aa_dir, gene, table):
    try:
        return _load_gene(aa_dir, gene, table)
    except Exception as exc:  # noqa: BLE001
        return exc


def _gene_inputs(gene):
    got = _WORKER["prebuilt"].get(gene)
    if got is None:
        return _load_gene(_WORKER["aa_dir"], gene, _WORKER["opts"]["table"])
    if isinstance(got, Exception):
        raise got
    return got


def _scan_chunk(job):
    gene, gff, rows = job
    out = []
    try:
        msa, hmm = _gene_inputs(gene)
    except Exception as exc:  # noqa: BLE001
        return [(gene, idx, Findings(note=f"setup failed: {exc}")) for idx, _ in rows]
    o = _WORKER["opts"]
    for idx, nodes in rows:
        try:
            prob = build_problem(nodes, gff, msa, _WORKER["genome"],
                                 o["w_in"], o["w_out"], o["g_full"], o["table"])
            if prob is None:
                out.append((gene, idx, Findings(note="records span contigs or strands")))
                continue
            prob = node_problem(prob, hmm)
            if not prob["P"]:
                out.append((gene, idx, Findings(note="no HMM nodes span the records")))
                continue
            try:
                dp, _score, ev = align_trace(prob, hmm, o["max_cells"])
            except LocusTooLarge:
                out.append((gene, idx, Findings(note="locus too large")))
                continue
            fs, stops, nonc = summarize(prob, dp, ev)
            out.append((gene, idx, Findings(frameshifts=fs, stops=stops, noncanonical=nonc)))
        except Exception as exc:  # noqa: BLE001
            out.append((gene, idx, Findings(note=f"{type(exc).__name__}: {exc}")))
    return out


def scan(jobs_by_gene, aa_dir, dataset_dir, processes=1, table=1,
         w_in=60, w_out=60, g_full=2000, max_cells=80_000_000, chunk=8):
    """Align every cluster listed in ``jobs_by_gene`` -> {(gene, cluster_index): Findings}.

    ``jobs_by_gene`` maps gene -> (gff_nodes, [(cluster_index, [node, ...]), ...]).
    Clusters go out ``chunk`` at a time so a large family spreads over the
    workers. A gene split over several chunks has its HMM built once, here,
    before the pool forks; the workers inherit it. A single-chunk gene builds
    in its worker, overlapping the alignments.
    """
    opts = dict(w_in=w_in, w_out=w_out, g_full=g_full, max_cells=max_cells, table=table)
    chunks = []
    for gene, (gff, rows) in jobs_by_gene.items():
        for i in range(0, len(rows), chunk):
            chunks.append((gene, gff, rows[i:i + chunk]))
    if not chunks:
        return {}
    split = [gene for gene, (_gff, rows) in jobs_by_gene.items() if len(rows) > chunk]
    with ThreadPoolExecutor(max_workers=max(1, processes)) as ex:  # bathbuild is a subprocess
        prebuilt = dict(zip(split, ex.map(lambda g: _try_load_gene(aa_dir, g, table), split)))
    results = {}
    if processes > 1 and len(chunks) > 1:
        _warm_kernel()
        ctx = get_context("fork")
        with ctx.Pool(processes, initializer=_init_worker,
                      initargs=(aa_dir, dataset_dir, opts, prebuilt)) as pool:
            for batch in pool.imap_unordered(_scan_chunk, chunks):
                for gene, idx, found in batch:
                    results[(gene, idx)] = found
    else:
        _init_worker(aa_dir, dataset_dir, opts, prebuilt)
        for job in chunks:
            for gene, idx, found in _scan_chunk(job):
                results[(gene, idx)] = found
    notes = sum(1 for f in results.values() if f.note)
    logv(f"  forced splice: {len(results)} clusters aligned"
         + (f", {notes} skipped" if notes else ""))
    if notes:
        for (gene, idx), f in sorted(results.items()):
            if f.note:
                logv(f"    {gene} cluster {idx}: {f.note}", 2)
    return results
