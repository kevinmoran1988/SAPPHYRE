"""Write exonfill's recovered exons as the stage's output, in the layout
cluster_consensus and merge read.

outlier/exonfill/ gets aa/ and nt/ (resolve MSAs plus recovered rows),
<orthoset>_exonfill_coords.gff (resolve GFF plus recovery lines) and
exonfill_clusters.csv (resolve rows with recovered tokens inserted in genomic
order; a row exonfill rebased onto a recovered tail sheds its old tail and is
renumbered). Every row holds every codon of its GFF span (bar the gene's stop
codon): residues keep the columns they already had, else take their model
node's MAP column, else a free insert column or a new column. A recovered exon
between two exons of its chain is a GAP_ token, one at a chain end a FLANK_
token. An exon exonfill cut at an intron keeps its record for the piece that
stays; the other piece is a recovered exon in the record's columns.
"""

import bisect
import functools
import heapq
import os
import pickle
import shutil
import traceback
from collections import Counter, defaultdict
from multiprocessing import get_context

from isal import isal_zlib
from sapphyre_tools import translate

from ..utils.codon_map_nt import align_nt_from_records, aligned_nt_records
from ..utils.common import sequence_region
from ..utils.core import logv
from ..utils.checkpoint import pack_flat
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.split_calc import build_ref_columns, cluster_row_metrics, conserved_ref_columns, residue_runs, ungapped
from .genome_resolve import drop_duplicate_rows

_RECOVERED = ("GAP_", "FLANK_")
_COMP = str.maketrans("ACGTN", "TGCAN")
MIN_AA = 5
# an exon's unaligned end looks END_REACH columns, plus 3 per residue, to its
# side for free insert columns; one within END_NODES model nodes of that end of
# the model goes to the end's shared block at once
END_NODES = 5
END_REACH = 30
# up to STRAY_MAX residues set on model nodes STRAY_JUMP nodes or more beyond
# the rest of an exon are not aligned there: they stay with the exon
STRAY_JUMP = 5
STRAY_MAX = 7
# a recovered exon re-reads a record when the record lies inside it (REREAD_COVER of the record) and the
# record's residues are a run of the recovered exon's translation: the same exon read on to its splice sites
REREAD_COVER = 0.9
# an input exon out of genomic order in a row (its columns outside the gap between its neighbours' columns), when the rest
# of the row is in order and no other exon of the row sits in the gap, is aligned again to the references within that gap; it moves there when the best gap alignment scores at least GAP_SCORE_RATIO of
# the best alignment at its current columns and the gap holds GAP_MIN_FILL of its residues (GAP_MAX_REFS references tried)
GAP_SCORE_RATIO = 0.8
GAP_MIN_FILL = 0.6
# a row is repaired only when its in-order backbone (longest run of exons, in genomic order, whose first columns increase)
# holds BACKBONE_MIN of its residues and its locus passes merge's coverage floor (--cluster-min-coverage; a scrambled or
# low-coverage row is left)
BACKBONE_MIN = 0.7
GAP_MAX_REFS = 40
GAP_OPEN, GAP_EXTEND = 11, 1
# a gene is laid out and written in one process per SPLIT_ROWS of its rows, the other genes in one per POOL_GENES of them
# (at most --processes): starting one takes about 30 ms, as this process holds the genome
SPLIT_ROWS = 400
POOL_GENES = 4
_CTX = {}  # write_layout's state, read by _place_gene in forked workers
_ROWS_CTX = {}  # write_rows' state, read by _write_gene_rows in forked workers
# write_rows' two per-taxon tables (format 2, 2026-11-05 trial); merge also reads the per-gene files of earlier runs
ROWS_TABLE, EXONS_TABLE = "rows.tsv", "exons.tsv"
ROWS_HEADER = ("# exonfill rows 2: W gene width widening(col:new,...) | R gene cluster_index aligned_aa aligned_nt protein cds\n")
EXONS_HEADER = "# gene cluster_index exon record start end strand first_residue last_residue split_in split_out fs\n"


def _min_aa(src):
    """Residues a recovered exon needs: a lead or trail exon (the gene's first or last, from splice signals) may be one codon."""
    return 1 if src in ("lead", "trail") else MIN_AA


def _is_recovered_token(token):
    """A recovered exon's token (GAP_ or FLANK_)."""
    return token.startswith(_RECOVERED)


def _rereads(span, rec_span, rec_aa, recovered_aa):
    """True when a recovered exon (span, its translation) is a record (rec_span, its residues) read on to its
    splice sites: same strand assumed, the record inside it and its residues a run of the translation."""
    s, e = span
    ns, ne = rec_span
    ov = min(e, ne) - max(s, ns) + 1
    return (ov >= REREAD_COVER * (ne - ns + 1) and (e - s) > (ne - ns)
            and len(rec_aa) >= MIN_AA and rec_aa in recovered_aa)


_SUB = None


def _local_align(q, t):
    """Smith-Waterman with affine gaps (BLOSUM62, open 11, extend 1): (score, [(q index, t index)] of aligned pairs)."""
    global _SUB
    if _SUB is None:
        from ..utils.blosum62 import ncbi_blosum62
        _SUB = ncbi_blosum62()
    n, m = len(q), len(t)
    if not n or not m:
        return 0, []
    NEG = -10 ** 9
    H = [[0] * (m + 1) for _ in range(n + 1)]
    E = [[NEG] * (m + 1) for _ in range(n + 1)]
    F = [[NEG] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        row = _SUB.get(q[i - 1], {})
        Hi, Hp, Ei, Fi, Fp = H[i], H[i - 1], E[i], F[i], F[i - 1]
        for j in range(1, m + 1):
            Ei[j] = max(Hi[j - 1] - GAP_OPEN, Ei[j - 1] - GAP_EXTEND)
            Fi[j] = max(Hp[j] - GAP_OPEN, Fp[j] - GAP_EXTEND)
            h = max(0, Hp[j - 1] + row.get(t[j - 1], -4), Ei[j], Fi[j])
            Hi[j] = h
            if h > best:
                best, bi, bj = h, i, j
    pairs, i, j, state = [], bi, bj, "H"
    while i > 0 and j > 0:
        if state == "H":
            h = H[i][j]
            if h == 0:
                break
            if h == H[i - 1][j - 1] + _SUB.get(q[i - 1], {}).get(t[j - 1], -4):
                pairs.append((i - 1, j - 1)); i -= 1; j -= 1
            elif h == E[i][j]:
                state = "E"
            else:
                state = "F"
        elif state == "E":
            state = "H" if E[i][j] == H[i][j - 1] - GAP_OPEN else "E"
            j -= 1
        else:
            state = "H" if F[i][j] == H[i - 1][j] - GAP_OPEN else "F"
            i -= 1
    return best, pairs[::-1]


def _best_in_columns(res, refs, lo, hi):
    """Best local alignment of residues res to any aligned reference's residues within columns lo..hi:
    (score, [(residue index, column)]) or (0, [])."""
    best = (0, [])
    for r in refs[:GAP_MAX_REFS]:
        cols = [c for c in range(max(lo, 0), min(hi, len(r) - 1) + 1) if r[c] != "-"]
        if len(cols) < MIN_AA:
            continue
        sc, pairs = _local_align(res, "".join(r[c] for c in cols))
        if sc > best[0]:
            best = (sc, [(qi, cols[tj]) for qi, tj in pairs])
    return best


def _columns(sq):
    """Columns of an aligned row that hold a residue, in order."""
    out = []
    for a, b in residue_runs(sq):
        out.extend(range(a, b))
    return out


def _by_column(sq):
    """{column: residue} of an aligned row."""
    return dict(zip(_columns(sq), ungapped(sq)))


def _body(cols):
    """(10th percentile, median, 90th percentile) of an exon's columns: where its residues mostly sit, so a few leading or
    trailing residues parked in the alignment's shared end blocks do not count as its position."""
    c = sorted(cols)
    n = len(c)
    return c[int(0.1 * (n - 1))], c[(n - 1) // 2], c[int(round(0.9 * (n - 1)))]


def _backbone(firsts):
    """Indices of the longest non-decreasing subsequence of firsts (earliest-ending choice on ties)."""
    n = len(firsts)
    best, prev = [1] * n, [-1] * n
    for i in range(n):
        for j in range(i):
            if firsts[j] <= firsts[i] and best[j] + 1 > best[i]:
                best[i], prev[i] = best[j] + 1, j
    if not n:
        return set()
    i = max(range(n), key=lambda k: (best[k], -k))
    out = set()
    while i >= 0:
        out.add(i)
        i = prev[i]
    return out


def _split_genes(fns, row_toks, procs):
    """{gene file: processes} of the genes with rows enough for two or more."""
    n = {fn: min(procs, len(row_toks.get(fn.split(".aa.fa")[0], ())) // SPLIT_ROWS) for fn in fns}
    return {fn: k for fn, k in n.items() if k > 1}


def _by_gene(work, fns, split, procs):
    """work(fn) of each gene in order: genes in split (_split_genes) in this process, which shares them out, the rest in a pool.
    The shared-out genes go first: no process is forked while a pool's threads run."""
    if procs <= 1:
        yield from map(work, fns)
        return
    big = {fn: work(fn, split[fn]) for fn in fns if fn in split}
    small = [fn for fn in fns if fn not in split]
    if not small:
        yield from (big.pop(fn) for fn in fns)
        return
    procs = min(procs, -(-len(small) // POOL_GENES))
    pool = get_context("fork").Pool(procs)
    try:
        rest = pool.imap(work, small, chunksize=max(1, min(8, len(small) // (4 * procs))))
        for fn in fns:
            yield big.pop(fn) if fn in big else next(rest)
    finally:
        pool.close()
        pool.join()


def _two_steps(parts, first, join, second):
    """[second(j) of each part], j = join([first(part) of each part]). A part has a forked process of its own, which keeps
    what first leaves behind for second; join is called here."""
    def give(conn, err, got):
        # aligned rows are nearly all gaps: packing them takes far less time than a pipe does with them unpacked
        conn.send_bytes(isal_zlib.compress(pickle.dumps((err, got), pickle.HIGHEST_PROTOCOL), 1))

    def run(conn, part):
        try:
            give(conn, None, first(part))
            give(conn, None, second(conn.recv()))
        except BaseException:
            give(conn, traceback.format_exc(), None)

    def take(conn):
        err, got = pickle.loads(isal_zlib.decompress(conn.recv_bytes()))
        if err:
            raise RuntimeError(err)
        return got

    ctx = get_context("fork")
    procs, conns = [], []
    try:
        for part in parts:
            here, there = ctx.Pipe()
            conns.append(here)
            procs.append(ctx.Process(target=run, args=(there, part), daemon=True))
            procs[-1].start()
            there.close()
        joined = join([take(c) for c in conns])
        for c in conns:
            c.send(joined)
        return [take(c) for c in conns]
    except BaseException:
        # the others would wait for join's result
        for p in procs:
            p.terminate()
        raise
    finally:
        for c in conns:
            c.close()
        for p in procs:
            p.join()


def _build_gene_metrics_ctx(aa_path):
    return _gene_metrics_ctx(parse_fasta(aa_path))


def _gene_metrics_ctx(records):
    """({tag: seq}, conserved reference columns, median reference length) of a gene's
    (header, seq) records."""
    node_data, ref_seqs, ref_lens = {}, [], []
    for header, seq in records:
        if header.endswith("."):
            ref_lens.append(len(seq) - seq.count("-"))
            ref_seqs.append(seq)
            continue
        parts = header.split("|")
        node_data[parts[3] if len(parts) > 3 else header] = seq
    ref_coords = conserved_ref_columns(build_ref_columns(ref_seqs))
    ref_lens.sort()
    n = len(ref_lens)
    if n == 0:
        median = 0.0
    elif n % 2 == 1:
        median = ref_lens[n // 2]
    else:
        median = (ref_lens[n // 2 - 1] + ref_lens[n // 2]) / 2
    return node_data, ref_coords, float(median)


def _recompute_cluster_metrics(tokens, node_data, ref_coords, median_ref_len):
    """(coverage, ambiguous positions, ambiguous fraction) of a cluster row; zeros when empty."""
    return cluster_row_metrics(
        [node_data[tok] for tok in tokens], ref_coords, median_ref_len
    ) or (0.0, 0, 0.0)



def _alt_label(toks, got, kept, loc):
    """An alternative that takes the row's first or last exon is an N-/C-terminal
    alternative, not an internal (IMX) one."""
    alt = [t for t in got if kept.get(t, ("", ""))[1] == "alt" and t in loc]
    ex = [t for t in set(toks) | set(got) if t in loc]
    if not alt or not ex:
        return "IMX"
    key = (lambda t: loc[t][1]) if loc[alt[0]][3] == "+" else (lambda t: -loc[t][2])
    # an alternative exon holds an end only by reaching past every other exon; level is not past
    lo, hi = min(map(key, ex)), max(map(key, ex))
    alt_set = set(alt)
    if any(key(t) == lo for t in alt) and not any(key(t) == lo for t in ex if t not in alt_set):
        return "N-terminal"
    if any(key(t) == hi for t in alt) and not any(key(t) == hi for t in ex if t not in alt_set):
        return "C-terminal"
    return "IMX"

def _split_terminal(base, row, loc, cols):
    """A terminal row against its base: (base's internal exons, row's internal exons,
    base's terminal exons, row's terminal exons) when the row differs from the base both
    at its end and, by separate exons, inside; else None. The row's terminal unit is its
    exons past every base exon; the base's is its differing exons past the boundary."""
    toks = [t for t in set(base) | set(row) if t in loc and t in cols and cols[t]]
    if not toks:
        return None
    plus = loc[toks[0]][3] != "-"
    pos = (lambda t: loc[t][1]) if plus else (lambda t: -loc[t][2])
    bset, rset = set(base), set(row)
    b_only = [t for t in base if t not in rset and t in loc and t in cols and cols[t]]
    r_only = [t for t in row if t not in bset and t in loc and t in cols and cols[t]]
    b_all = [t for t in base if t in loc]
    if not b_only or not r_only or not b_all:
        return None
    for side in (1, -1):  # C-terminal: past the base's last exon; N-terminal: before its first
        edge = max(pos(t) for t in b_all) if side == 1 else min(pos(t) for t in b_all)
        r_term = [t for t in r_only if side * (pos(t) - edge) > 0]
        r_int = [t for t in r_only if t not in r_term]
        if not r_term or not r_int:
            continue
        mid = lambda t: (min(cols[t]) + max(cols[t])) / 2
        if side == 1:
            cut = (max(max(cols[t]) for t in r_int) + min(min(cols[t]) for t in r_term)) / 2
            b_term = [t for t in b_only if mid(t) > cut]
        else:
            cut = (min(min(cols[t]) for t in r_int) + max(max(cols[t]) for t in r_term)) / 2
            b_term = [t for t in b_only if mid(t) < cut]
        b_int = [t for t in b_only if t not in b_term]
        # the same exon called with other ends in another row is not an alternative
        if any(loc[x][1] <= loc[y][2] and loc[y][1] <= loc[x][2] for x in b_int for y in r_int):
            return None
        if b_int and b_term:
            return b_int, r_int, b_term, r_term
    return None


def _mark_new_base(fam, parent):
    """An untyped root row at ``fam[parent]`` that gained alternatives after it becomes
    its group's BASE; a row kept as its source line keeps every other field as is."""
    f, toks, line = fam[parent]
    if len(fam) - 1 == parent or "_" in f[1] or f[7]:
        return
    f = list(f)
    f[7] = "BASE"
    fam[parent] = (f, toks, None if line is None else ",".join(f))


def _move_rows(lines, moved):
    """Cluster CSV lines with the rebased rows renumbered and relabelled, each
    gene's after its other rows; a host left alone is no longer a BASE row."""
    out, tail, left = [lines[0]], defaultdict(list), set()
    for line in lines[1:]:
        f = line.split(",")
        v = moved.get((f[0].split(".aa.fa")[0], f[1])) if len(f) > 9 else None
        if v is None:
            out.append(line)
            continue
        left.add((f[0], f[1].split("_")[0]))
        f[1], f[7], f[8], f[9] = v
        tail[f[0]].append(",".join(f))
    size = defaultdict(int)
    for line in out[1:]:
        f = line.split(",")
        size[(f[0], f[1].split("_")[0])] += 1
    res, n = [out[0]], len(out)
    for i in range(1, n):
        f = out[i].split(",")
        if len(f) > 7 and f[7] == "BASE" and (f[0], f[1]) in left and size[(f[0], f[1])] == 1:
            f[7] = ""
        res.append(",".join(f))
        if f[0] in tail and (i + 1 == n or out[i + 1].split(",")[0] != f[0]):
            res += sorted(tail.pop(f[0]), key=lambda x: [int(p) for p in x.split(",")[1].split("_")])
    return res + [x for v in tail.values() for x in v]


def _row_ends(tok, mates, loc, absorbed):
    """(first, last): tok is the first / the last exon of every row it is in; neither with a mate elsewhere."""
    if tok not in loc:
        return False, False
    sc, s, e, st = loc[tok]
    first = last = True
    for m in mates:
        if m in absorbed:
            continue
        if m not in loc or loc[m][0] != sc:
            return False, False
        up, down = (loc[m][2] > e, loc[m][2] < e) if st == "-" else (loc[m][1] < s, loc[m][1] > s)
        first, last = first and not up, last and not down
    return first, last


def _shed_tokens(bf, chain_rows, loc):
    """{(gene, cluster_index): tokens} of the exons a chain went into exonfill with and came out without."""
    native_at = {(sc, st, s, e): name for name, (sc, s, e, st) in loc.items()}
    ex_in, ex_out = defaultdict(list), defaultdict(list)
    for path, d in ((os.path.join(bf, "chains.tsv"), ex_in), (os.path.join(bf, "exonfill.chains.tsv"), ex_out)):
        for f in _tsv(path):
            if f[0] == "G":
                cur = (f[1], f[3], f[4])
            elif f[0] == "E":
                d[cur].append((int(f[2]), int(f[3])))
    shed = defaultdict(set)
    for (gid, sc, st), exs in ex_in.items():
        if gid not in chain_rows or (gid, sc, st) not in ex_out:
            continue
        for s, e in exs:
            if not any(a <= e and s <= b for a, b in ex_out[(gid, sc, st)]) and (sc, st, s, e) in native_at:
                shed[chain_rows[gid]].add(native_at[(sc, st, s, e)])
    return shed


def _tsv(path):
    return [line.rstrip("\n").split("\t") for line in open(path) if line.strip() and not line.startswith("#")]


def _exon_frames(bf):
    """{(chain, exon index): (frame, model node of each residue, as text: see _nodes)}. Few exons' nodes are looked at."""
    return {(f[0], int(f[1]) - 1): (int(f[9]), f[13] if len(f) > 13 else "")
            for f in _tsv(os.path.join(bf, "exonfill.exonscores.tsv"))}


def _nodes(text):
    """The model nodes of an exon's residues (_exon_frames)."""
    return [int(x) for x in text.split(",")] if text else []


def _cut_pieces(bf):
    """{kept piece: exon} of the exons exonfill cut at an intron, each (scaffold, strand, start, end)."""
    path = os.path.join(bf, "exonfill.cut.tsv")
    out = {}
    for f in (_tsv(path) if os.path.exists(path) else []):
        a, b = f[12].split("-")
        out[(f[1], f[2], int(a), int(b))] = (f[1], f[2], int(f[3]), int(f[4]))
    return out


def _recovered(bf, seqs, chain_rows):
    """Recovered exons per chain: [(key, kind, src, frame, codons)]; key = (scaffold, strand, start, end)."""
    chains = {}
    for f in _tsv(os.path.join(bf, "exonfill.chains.tsv")):
        if f[0] == "G":
            chains[f[1]] = {"sc": f[3], "st": f[4], "passive": "passive" in f[7:], "ex": []}
        elif f[0] == "E":
            chains[f[1]]["ex"].append((int(f[2]), int(f[3]), f[6] if len(f) > 6 else "input"))
    span = {(f[0], int(f[3])): (int(f[6]), int(f[7])) for f in _tsv(os.path.join(bf, "exonfill.refined.tsv"))}
    frame = _exon_frames(bf)
    out = defaultdict(list)
    for gid, c in chains.items():
        if c["passive"] or gid not in chain_rows:
            continue
        n = len(c["ex"])
        for j, (a, b, src) in enumerate(c["ex"]):
            if src == "input":
                continue
            s, e = span.get((gid, j), (a, b))
            fr, nodes = frame.get((gid, j), (-1, ""))
            if fr < 0 or c["sc"] not in seqs:
                continue
            nodes = _nodes(nodes)
            nt = seqs[c["sc"]][s - 1:e].upper()
            if c["st"] == "-":
                nt = nt.translate(_COMP)[::-1]
            codons = nt[fr:fr + 3 * ((len(nt) - fr) // 3)]
            if len(codons) < 3 * _min_aa(src):
                continue
            kind = "GAP" if 0 < j < n - 1 else "FLANK"
            if len(nodes) != len(codons) // 3:
                continue
            out[gid].append(((c["sc"], c["st"], s, e), kind, src, fr, (codons, nodes)))
    return out


def _row_cds(exons, seqs, table):
    """A row's spliced coding sequence over its exons in coding order, each (scaffold, strand,
    start, end, frame). A codon across an intron is kept; an exon entered out of frame drops the
    open codon and starts at its own frame. Returns (protein, codons, genomic first base of each
    codon, exon of each codon, codons across an intron, exons entered out of frame), the gene's
    stop codon left out."""
    codons, firsts, exon_of, split, fs = [], [], [], [], set()
    carry = []  # (base, position, exon) of the open codon
    for j, (sc, st, s, e, fr) in enumerate(exons):
        nt = seqs[sc][s - 1:e].upper()
        minus = st == "-"
        if minus:
            nt = nt.translate(_COMP)[::-1]
        if j and fr != (3 - len(carry)) % 3:
            carry = []
            fs.add(j)
        k, n_nt = (0 if carry else fr), len(nt)
        if carry:
            # the codon open across the intron, base by base
            take = min(3 - len(carry), n_nt)
            carry = carry + [(nt[q], e - q if minus else s + q, j) for q in range(take)]
            k = take
            if len(carry) < 3:
                continue
            codons.append("".join(b for b, _, _ in carry))
            firsts.append(carry[0][1])
            exon_of.append(carry[1][2])
            split.append(carry[0][2] != carry[2][2])
            carry = []
        whole = max(0, n_nt - k) // 3
        end = k + 3 * whole
        codons.extend([nt[q:q + 3] for q in range(k, end, 3)])
        firsts.extend(range(e - k, e - end, -3) if minus else range(s + k, s + end, 3))
        exon_of.extend([j] * whole)
        split.extend([False] * whole)
        carry = [(nt[q], e - q if minus else s + q, j) for q in range(end, n_nt)]
    prot = translate("".join(codons), table) if codons else ""
    if prot.endswith("*"):
        prot = prot[:-1]
        for v in (codons, firsts, exon_of, split):
            v.pop()
    return prot, codons, firsts, exon_of, split, fs


def _lay_row(res, nodes, fixed, mcols, width):
    """Column key of each residue of a row: its fixed column, else its model node's MAP column
    when that keeps the row in order, else a free insert column between its placed neighbours,
    else a new column beside them: ("new", after, k) or, before the first placed residue,
    ("newr", after, k) counted back from the next column."""
    mset, n = set(mcols), len(res)
    col = list(fixed)
    nxt, bound = [width] * (n + 1), width
    for j in range(n - 1, -1, -1):
        if col[j] is not None:
            bound = col[j]
        nxt[j] = bound
    prev = -1
    for j in range(n):
        if col[j] is not None:
            prev = col[j]
            continue
        if 0 < nodes[j] <= len(mcols) and prev < mcols[nodes[j] - 1] < nxt[j + 1]:
            col[j] = prev = mcols[nodes[j] - 1]
    used = {c for c in col if c is not None}
    keys, j = list(col), 0
    while j < n:
        if col[j] is not None:
            j += 1
            continue
        i = j
        while j < n and col[j] is None:
            j += 1
        lo = col[i - 1] if i > 0 else -1
        hi = col[j] if j < n else width
        free = [c for c in range(lo + 1, hi) if c not in mset and c not in used]
        m = j - i
        extra = max(0, m - len(free))
        if i == 0 and j < n:
            # before the first placed residue: the free insert columns nearest it, then new ones against it
            near = free[len(free) - (m - extra):]
            for q in range(m):
                keys[i + q] = near[q] if q < len(near) else ("newr", hi - 1, m - 1 - q)
        else:
            for q in range(m):
                keys[i + q] = ("new", lo, q) if q < extra else free[q - extra]
    return keys


def _widening(plans, width):
    """(column of a plan key, a row widened, new width) once the plans' new columns are in:
    after the existing column they follow, those filled from the left ("new", after, k)
    first, then those filled from the right ("newr", after, k), k counted back from the next
    column. A row widens k characters per column (3 for codon-aligned rows)."""
    return _widening_from(_widening_need(plans), width)


def _widening_need(plans):
    """{existing column (-1: before the first): new columns after it} of the plans."""
    return _widening_join([_widening_sides(plans)])


def _widening_sides(plans):
    """New columns after each existing one, those filled from the left and those filled from the right apart."""
    need_l, need_r = defaultdict(int), defaultdict(int)
    for pl in plans:
        for c in pl:
            if not isinstance(c, int):
                d = need_l if c[0] == "new" else need_r
                d[c[1]] = max(d[c[1]], c[2] + 1)
    return need_l, need_r


def _widening_join(sides):
    """_widening_need of all the plans of several _widening_sides."""
    need_l, need_r = defaultdict(int), defaultdict(int)
    for part in sides:
        for d, more in zip((need_l, need_r), part):
            for a, n in more.items():
                d[a] = max(d[a], n)
    return {a: need_l[a] + need_r[a] for a in set(need_l) | set(need_r)}


def _widening_from(need, width):
    """_widening for a known need (see _widening_need); merge widens exonfill's MSA from it."""
    need = defaultdict(int, need)
    pos, shift = [], need.get(-1, 0)
    for c in range(width):
        pos.append(c + shift)
        shift += need.get(c, 0)
    nwidth = width + shift
    base = lambda a: pos[a] if a >= 0 else -1

    def at(c):
        if isinstance(c, int):
            return pos[c]
        return base(c[1]) + 1 + c[2] if c[0] == "new" else base(c[1]) + need[c[1]] - c[2]

    cuts = sorted(need)

    def widen(sq, k=1):
        if not need:
            return sq
        # whole runs of columns between the new ones
        parts, prev = [], 0
        for a in cuts:
            parts.append(sq[prev:k * (a + 1)])
            parts.append("-" * (k * need[a]))
            prev = k * (a + 1)
        parts.append(sq[prev:k * width])
        return "".join(parts)
    return at, widen, nwidth


def _place_gene(fn, parts=1):
    """One gene's rows (run in a forked worker; parts > 1: here, over that many processes): returns None when the gene's
    files are copied unchanged, else (file, rows placed, cluster metrics context
    of the rows written or None, final state of the gene's tokens)."""
    c = _CTX
    out, aa_dir, nt_dir, by_gene, token, add, row_toks = c["out"], c["aa_dir"], c["nt_dir"], c["by_gene"], c["token"], c["add"], c["row_toks"]
    trim, grow, absorbed, joined_into, loc, loc0, kept = c["trim"], c["grow"], c["absorbed"], c["joined_into"], c["loc"], c["loc0"], c["kept"]
    locus_cov = c.get("locus_cov", {})
    floor = float(getattr(c["args"], "cluster_min_coverage", 0.5) or 0.5)  # merge's coverage floor
    seqs, gene_cols, args = c["seqs"], c["gene_cols"], c["args"]
    gene_toks = []
    moved_toks = []  # records placed into the gap between their row neighbours (rows they split are joined after)

    def _state(toks):
        # tokens of this gene only, so workers never touch the same one; None: absent
        return [(t, loc.get(t), trim.get(t), kept.get(t), t in absorbed) for t in toks]

    gene = fn.split(".aa.fa")[0]
    nt_fn = fn.replace(".aa.", ".nt.")
    dst_aa, dst_nt = os.path.join(out, "aa", fn), os.path.join(out, "nt", nt_fn)
    keys = by_gene.get(gene, {})
    aa = list(parse_fasta(os.path.join(aa_dir, fn)))
    if not keys and not any(h.split("|")[3] in trim or h.split("|")[3] in grow or h.split("|")[3] in absorbed
                            for h, _ in aa if not h.endswith(".")):
        shutil.copy(os.path.join(aa_dir, fn), dst_aa)
        shutil.copy(os.path.join(nt_dir, nt_fn), dst_nt)
        return None
    nt = list(parse_fasta(os.path.join(nt_dir, nt_fn)))
    refs = [(h, s) for h, s in aa if h.endswith(".")]
    natives = [(h, s) for h, s in aa if not h.endswith(".")]
    f0 = natives[0][0].split("|")
    width = len(natives[0][1])
    mcols = gene_cols.get(gene, [])
    mset = set(mcols)
    ntd = dict(nt)
    by_tok = {h.split("|")[3]: (h, s) for h, s in natives}
    nt_of = functools.cache(lambda h: ungapped(ntd.get(h, "")))
    ins_cols = [c for c in range(width) if c not in mset]  # insert columns
    # the gene's rows with the exons added to them, and the rows each token is in
    row_sets, rows_of = [], defaultdict(list)
    for ck, toks in row_toks[gene]:
        ts = set(toks) | add.get((gene, ck), set())
        for t in ts:
            rows_of[t].append(len(row_sets))
        row_sets.append((ck, ts))
    gene_toks += [h.split("|")[3] for h, _ in natives]
    recs = sorted(keys.items(), key=lambda kv: kv[0][2])  # recovered exons
    gene_toks += [token[(gene, key)] for key, _ in recs]
    # rows as {column: residue}; a column is an int or ("new", after, k), a
    # column added after an existing one
    plan, row_nt = {}, {}
    unmoved = {}  # header -> aligned row, of the rows that keep their columns: not in plan

    def mates(tok):
        out = set()
        for i in rows_of.get(tok, ()):
            out |= row_sets[i][1]
        out.discard(tok)
        return out

    def lay(tok, res, nodes, fixed):
        """res: residues in order; nodes: model node per residue (0 none);
        fixed: existing column per residue or None. Residues keep their fixed
        column, else their node's column when it is free, in order and agrees
        with the row's other exons; the rest go to free insert columns between
        or beside their neighbours, or to new columns. A few residues at an
        end whose nodes lie well past the rest (STRAY_JUMP, STRAY_MAX) count as
        unplaced. The unplaced end of a
        row's first or last exon stays beside the exon when free insert columns
        there hold all of it; else, or when the exon reaches that end of the
        model (END_NODES), it goes to the alignment's shared leading or
        trailing block, which costs no column of its own."""
        ms = mates(tok)
        first, last = _row_ends(tok, ms, loc, absorbed)
        others = [held[t] for t in ms if t in held]
        ok = lambda c, x: all(o.get(c, x) == x for o in others)
        n = len(res)
        col = list(fixed)
        nxt, bound = [width] * (n + 1), width
        for j in range(n - 1, -1, -1):
            if col[j] is not None:
                bound = col[j]
            nxt[j] = bound
        prev = -1
        for j in range(n):
            if col[j] is not None:
                prev = col[j]
                continue
            k = nodes[j]
            if 0 < k <= len(mcols):
                c = mcols[k - 1]
                if prev < c < nxt[j + 1] and c < width and ok(c, res[j]):
                    col[j] = prev = c
        # a few residues at either end set alone past a run of skipped model nodes
        for step in (1, -1):
            while True:
                at = [j for j in range(n) if col[j] is not None][::step]
                # only a jump within the first STRAY_MAX residues can cut (a later one breaks the loop anyway)
                cut = next((q for q in range(1, min(len(at), STRAY_MAX + 1)) if bisect.bisect_left(mcols, max(col[at[q - 1]], col[at[q]]))
                            - bisect.bisect_right(mcols, min(col[at[q - 1]], col[at[q]])) >= STRAY_JUMP), None)
                if cut is None or cut > STRAY_MAX or any(fixed[j] is not None for j in at[:cut]):
                    break
                for j in at[:cut]:
                    col[j] = None
        out, j, taken = {}, 0, None
        while j < n:
            if col[j] is not None:
                out[col[j]] = res[j]
                j += 1
                continue
            i = j
            while j < n and col[j] is None:
                j += 1
            lo = col[i - 1] if i > 0 else -1
            hi = col[j] if j < n else width
            m = j - i
            if taken is None:
                taken = set().union(*others)
            # an unplaced end only looks at the insert columns near it
            a = max(lo + 1, hi - 3 * m - END_REACH) if i == 0 and j < n else lo + 1
            b = min(hi, lo + 3 * m + END_REACH + 1) if j == n and i > 0 else hi
            free = [c for c in ins_cols[bisect.bisect_left(ins_cols, a):bisect.bisect_left(ins_cols, b)] if c not in taken]
            extra = max(0, m - len(free))
            if i == 0 and j < n:
                # residues before the first placed one: the free insert columns nearest
                # to it, then the leading block or new columns right against it
                near = [c for c in free if hi - c <= 3 * m + END_REACH][-m:]
                if first and (len(near) < m or bisect.bisect_left(mcols, hi) <= END_NODES):
                    for q in range(m):
                        out[("newr", -1, m - 1 - q)] = res[i + q]
                else:
                    for q, c in enumerate(near):
                        out[c] = res[i + q]
                    for q in range(m - len(near)):
                        out[("newr", hi - 1, m - len(near) - 1 - q)] = res[i + len(near) + q]
            elif j == n and i > 0:
                # residues after the last placed one: the free insert columns nearest
                # to it, after the trailing block or new columns right after it
                near = [c for c in free if c - lo <= 3 * m + END_REACH][:m]
                if last and (len(near) < m or len(mcols) - bisect.bisect_right(mcols, lo) <= END_NODES):
                    for q in range(m):
                        out[("new", width - 1, q)] = res[i + q]
                else:
                    extra = m - len(near)
                    for q in range(extra):
                        out[("new", lo, q)] = res[i + q]
                    for q, c in enumerate(near):
                        out[c] = res[i + extra + q]
            else:
                for q in range(m):
                    c = ("new", lo, q) if q < extra else free[q - extra]
                    out[c] = res[i + q]
        return out

    def codons_of(sc, st, s, e, fr):
        ex = seqs.get(sc, "")[s - 1:e].upper()
        if st == "-":
            ex = ex.translate(_COMP)[::-1]
        return ex[fr:fr + 3 * ((len(ex) - fr) // 3)]

    def key_of(st, s, e, off):
        """genomic first base (coding orientation) of the codon at offset off"""
        return e - off if st == "-" else s + off

    codon_cols = {}

    def anchors(t):
        """{genomic first base of each codon record t holds: its column}"""
        if t in codon_cols:
            return codon_cols[t]
        into = codon_cols[t] = {}
        th, ts = by_tok[t]
        sc, os_, oe, st = loc0[t]
        span = seqs.get(sc, "")[os_ - 1:oe].upper()
        if st == "-":
            span = span.translate(_COMP)[::-1]
        q = span.find(nt_of(th).upper())
        if q >= 0:
            cols = _columns(ts)
            if st == "-":
                into.update(zip(range(oe - q, oe - q - 3 * len(cols), -3), cols))
            else:
                into.update(zip(range(os_ + q, os_ + q + 3 * len(cols), 3), cols))
        return into

    joined = defaultdict(list)  # token: records joined into it
    for x in sorted(absorbed):
        joined[joined_into.get(x)].append(x)

    def record_codons(tok):
        """anchors of record tok and of the records joined into it"""
        more = [x for x in joined.get(tok, ()) if x in absorbed]
        if not more:
            return anchors(tok)
        into = dict(anchors(tok))
        for t in more:
            for k, c in anchors(t).items():
                into.setdefault(k, c)
        return into

    off_frame = set()
    held = {}  # residues each row holds, by column, for the disagreement check
    notes = []  # (record, message, log level)

    ref_rows = [sq for _, sq in refs]

    bodies = {}

    def body_of(t):
        """_body of the columns t holds, kept until t is placed again"""
        cur = bodies.get(t)
        if cur is None or cur[0] is not held[t]:
            cur = bodies[t] = (held[t], _body(held[t]))
        return cur[1]

    def gap_fixed(tok, res, cur_lo, cur_hi):
        """Positions are each exon's median column and body (_body), not its first column.
        Columns (one per residue, None = unplaced) for an input exon off the in-order backbone of one of its rows: res
        aligned to the references within the gap between its nearest backbone neighbours' columns. None when it is on
        the backbone of every row, the row is scrambled (BACKBONE_MIN) or under the coverage floor, the gap holds
        another exon, or it does not fit there (GAP_SCORE_RATIO, GAP_MIN_FILL)."""
        if len(res) < MIN_AA or tok not in loc0:
            return None
        for i in rows_of.get(tok, ()):
            ck, toks = row_sets[i]
            ex = sorted([t for t in toks if held.get(t) and t in loc0 and t not in absorbed],
                        key=lambda t: loc0[t][1], reverse=loc0[tok][3] == "-")
            k = ex.index(tok) if tok in ex else -1
            if k < 0 or locus_cov.get((gene, ck.split("_")[0]), 1.0) < floor:
                continue
            body = {t: body_of(t) for t in ex}
            bb = _backbone([body[t][1] for t in ex])
            if k in bb:
                continue
            if sum(len(held[ex[q]]) for q in bb) < BACKBONE_MIN * sum(len(held[t]) for t in ex):
                # a scrambled row, not a few misplaced exons: left alone
                notes.append((tok, f"exonfill: {gene}: {tok} off the in-order backbone of row {ck}, but the backbone is under "
                                   f"{BACKBONE_MIN:.0%} of the row: left", 3))
                continue
            before, after = [q for q in sorted(bb) if q < k], [q for q in sorted(bb) if q > k]
            if not before or not after:
                continue
            lo, hi = body[ex[before[-1]]][2] + 1, body[ex[after[0]]][0] - 1
            if any(lo <= body[t][1] <= hi for t in ex if t != tok):
                # another exon of the row already sits in the gap
                notes.append((tok, f"exonfill: {gene}: {tok} off the backbone of row {ck}, gap {lo}-{hi} not empty: left", 3))
                continue
            if hi - lo + 1 < GAP_MIN_FILL * len(res):
                notes.append((tok, f"exonfill: {gene}: {tok} out of order in row {ck}, gap {lo}-{hi} too narrow for {len(res)} aa: left", 3))
                continue
            q = "".join(res)
            now, win = _best_in_columns(q, ref_rows, cur_lo, cur_hi), _best_in_columns(q, ref_rows, lo, hi)
            if not win[1] or win[0] < GAP_SCORE_RATIO * now[0]:
                notes.append((tok, f"exonfill: {gene}: {tok} out of order in row {ck}, gap {lo}-{hi}: score {now[0]} now vs {win[0]} in the gap: left", 3))
                continue
            fixed = [None] * len(res)
            for qi, c in win[1]:
                fixed[qi] = c
            notes.append((tok, f"exonfill: {gene}: {tok} out of genomic order in row {ck}: moved from columns {cur_lo}-{cur_hi} "
                               f"into the gap {lo}-{hi} (score {now[0]} -> {win[0]})", 2))
            return fixed
        return None

    rec_head = {}  # recovered token -> its header

    def lay_out(nats, recs_):
        """plan, row_nt, held and the token state of these natives and recovered exons. No row may hold one of them and an
        exon that is not among them."""
        # a grown span that holds none of its records' codons was read in another
        # frame: those records stay as they are
        for tok in dict.fromkeys(h.split("|")[3] for h, _ in nats):
            if tok not in grow or tok in absorbed:
                continue
            ns, ne, fr, _ = grow[tok]
            own = record_codons(tok)
            if own and not any(key_of(loc0[tok][3], ns, ne, fr + 3 * j) in own for j in range((ne - ns + 1 - fr) // 3)):
                off_frame.add(tok)
                absorbed.difference_update([x for x in absorbed if joined_into.get(x) == tok])
        held.update((h.split("|")[3], _by_column(sq)) for h, sq in nats if h.split("|")[3] not in absorbed)

        # natives: unchanged, trimmed, or grown over their refined span
        for h, s in nats:
            tok = h.split("|")[3]
            if tok in absorbed:
                continue
            g = None if tok in off_frame else grow.get(tok)
            if g is not None:
                sc, _, _, st = loc0[tok]
                cod = codons_of(sc, st, g[0], g[1], g[2])
                res = list(translate(cod, args.table))
                nodes = list(g[3])
                if len(res) == len(nodes) and len(res) >= MIN_AA:
                    if res and res[-1] == "*":  # the gene's stop codon: in the span, not in the row
                        res, nodes, cod = res[:-1], nodes[:-1], cod[:-3]
                    # residues the records already hold keep their columns
                    anchor = record_codons(tok)
                    fixed, last = [], -1
                    for j in range(len(res)):
                        c = anchor.get(key_of(st, g[0], g[1], g[2] + 3 * j))
                        if c is not None and c > last:
                            fixed.append(c)
                            last = c
                        else:
                            fixed.append(None)
                    # out of genomic order in a row: placed in the gap between its neighbours (gap_fixed), else as aligned
                    gf = gap_fixed(tok, res, min(held[tok]), max(held[tok])) if held.get(tok) else None
                    if gf:
                        fixed = gf
                        moved_toks.append(tok)
                    plan[h] = lay(tok, res, nodes, fixed)
                    held[tok] = {c: x for c, x in plan[h].items() if isinstance(c, int)}
                    row_nt[h] = cod
                    loc[tok] = (sc, g[0], g[1], st)
                    trim[tok] = (0, 0, g[0], g[1])  # mark: GFF takes the new span
                    continue
            a = s
            ntu = nt_of(h)
            t = trim.get(tok)
            rs = _columns(a)
            if t and len(ntu) == 3 * len(rs):
                # keep the residues whose codon lies inside the trimmed span
                sc, os_, oe, st = loc0[tok]
                span = seqs.get(sc, "")[os_ - 1:oe].upper()
                if st == "-":
                    span = span.translate(_COMP)[::-1]
                q = span.find(ntu.upper())
                _, lo, hi, _ = loc[tok]
                # a codon's genomic extent: its first base (coding orientation) and the two after
                ext = lambda k: (k - 2, k) if st == "-" else (k, k + 2)
                keep = [n for n in range(len(rs)) if q >= 0 and lo <= ext(key_of(st, os_, oe, q + 3 * n))[0]
                        and ext(key_of(st, os_, oe, q + 3 * n))[1] <= hi]
                if len(keep) >= MIN_AA:
                    ks = set(keep)
                    la = list(a)
                    for n, i in enumerate(rs):
                        if n not in ks:
                            la[i] = "-"
                    a = "".join(la)
                    ntu = "".join(ntu[3 * n:3 * n + 3] for n in keep)
                else:
                    loc[tok] = loc0[tok]
                    trim.pop(tok, None)
            elif t:
                loc[tok] = loc0[tok]
                trim.pop(tok, None)
            rc = _columns(a)
            gf = None if tok in off_frame or not rc else gap_fixed(tok, [a[i] for i in rc], rc[0], rc[-1])
            if gf:
                plan[h] = lay(tok, [a[i] for i in rc], [0] * len(rc), gf)
                held[tok] = {c: x for c, x in plan[h].items() if isinstance(c, int)}
                row_nt[h] = ntu
                moved_toks.append(tok)
                continue
            if not (a is s and by_tok[tok][0] == h):
                held[tok] = _by_column(a)
            unmoved[h] = a
            row_nt[h] = ntu

        # recovered exons: every residue of the span, laid out the same way
        for key, (kind, src, fr, (codons, nodes)) in recs_:
            tok = token[(gene, key)]
            h = "|".join(f0[:3] + [tok, f"{'-' if key[1] == '-' else ''}{fr + 1}", "1"])
            res, nodes = list(translate(codons, args.table)), list(nodes)
            if res and res[-1] == "*":
                res, nodes, codons = res[:-1], nodes[:-1], codons[:-3]
            if len(res) < _min_aa(src):
                continue
            fixed = [None] * len(res)
            if src == "cut":
                # a cut piece keeps the columns its residues had in the record
                rec = next((t for t in by_tok if t not in absorbed and loc0[t][0] == key[0] and loc0[t][3] == key[1]
                            and loc0[t][1] <= key[3] and key[2] <= loc0[t][2]), None)
                if rec is not None:
                    if loc[rec][1] <= key[3] and key[2] <= loc[rec][2]:
                        continue  # the record was left whole
                    anchor, last = anchors(rec), -1
                    for j in range(len(res)):
                        c = anchor.get(key_of(key[1], key[2], key[3], fr + 3 * j))
                        if c is not None and c > last:
                            fixed[j] = last = c
            plan[h] = lay(tok, res, nodes, fixed)
            held[tok] = {c: x for c, x in plan[h].items() if isinstance(c, int)}
            row_nt[h] = codons
            kept[tok] = (kind, src, fr, codons)
            rec_head[tok] = h

    def shares(n):
        """The gene's natives and recovered exons in at most n lay_out calls: exons linked by a row, a join or a cut together."""
        up = {t: t for t in gene_toks}

        def root(t):
            while up[t] != t:
                up[t] = t = up[up[t]]
            return t

        def link(ts):
            ts = [t for t in ts if t in up]
            for t in ts[1:]:
                up[root(t)] = root(ts[0])
        for _, ts in row_sets:
            link(ts)
        for x, t in joined_into.items():
            link((x, t))
        for key, (_, src, _, _) in recs:
            if src == "cut":
                link([token[(gene, key)]] + [t for t in by_tok if loc0[t][0] == key[0] and loc0[t][3] == key[1]
                                             and loc0[t][1] <= key[3] and key[2] <= loc0[t][2]])
        size = Counter(map(root, gene_toks))
        load, part = [(0, i) for i in range(n)], {}
        for t, k in sorted(size.items(), key=lambda x: -x[1]):
            m, i = heapq.heappop(load)
            part[t] = i
            heapq.heappush(load, (m + k, i))
        got = [([], []) for _ in range(n)]
        for h, sq in natives:
            got[part[root(h.split("|")[3])]][0].append((h, sq))
        for r in recs:
            got[part[root(token[(gene, r[0])])]][1].append(r)
        return [x for x in got if x[0] or x[1]]

    def first(share):
        lay_out(*share)
        toks = [h.split("|")[3] for h, _ in share[0]] + [token[(gene, key)] for key, _ in share[1]]
        return _widening_sides(plan.values()), _state(toks), rec_head, off_frame, moved_toks, notes

    def join(got):
        state = {x[0]: x for g in got for x in g[1]}
        _take_state((state[t] for t in gene_toks), loc, trim, kept, absorbed)
        for g in got:
            rec_head.update(g[2])
            off_frame.update(g[3])
            moved_toks.extend(g[4])
            notes.extend(g[5])
        return _widening_join([g[0] for g in got])

    def rendered(need):
        at, widen, nwidth = _widening_from(need, width)
        lines = {h: widen(sq) for h, sq in unmoved.items()}
        for h, pl in plan.items():
            out = ["-"] * nwidth
            for c, x in pl.items():
                out[at(c)] = x
            lines[h] = "".join(out)
        return lines, row_nt

    if parts > 1:
        need = None

        def join_(got):
            nonlocal need
            need = join(got)
            return need
        lines, nt_lines = {}, {}

        def rendered_nt(need):
            """rendered, and the aligned NT of those rows (None: an error)."""
            ln, rn = rendered(need)
            return ln, rn, aligned_nt_records(list(ln.items()), [(h, rn[h]) for h in ln], args.table, args.verbose, fn)
        for ln, rn, nl in _two_steps(shares(parts), first, join_, rendered_nt):
            lines.update(ln)
            row_nt.update(rn)
            nt_lines = None if nl is None or nt_lines is None else {**nt_lines, **dict(nl)}
        order = {t: i for i, t in enumerate(gene_toks)}
        moved_toks.sort(key=order.get)
        notes.sort(key=lambda x: order[x[0]])
    else:
        nt_lines = None
        lay_out(natives, recs)
        need = _widening_need(plan.values())
        lines, _ = rendered(need)
    if off_frame:
        logv(f"exonfill: {gene}: {len(off_frame)} grown exons off their record's frame; records kept")
    for _, msg, level in notes:
        logv(msg, level=level)

    _, widen, _ = _widening_from(need, width)
    rec_rows = [rec_head[t] for t in (token[(gene, key)] for key, _ in recs) if t in rec_head]
    aligned = {h: widen(s) for h, s in refs}
    rows = [(h, lines[h]) for h, _ in natives if h in lines] + [(h, lines[h]) for h in rec_rows]
    nat_nt = {h: row_nt[h] for h, _ in natives if h in row_nt}
    cand_nt = {h: row_nt[h] for h in rec_rows}
    rec_rows = [(h, lines[h]) for h in rec_rows]

    def gkey(r):
        sc, s, e, _ = loc.get(r[0].split("|")[3], ("", 0, 0, ""))
        return (sc, s, e)
    rows.sort(key=gkey)
    aa_out = [(h, aligned[h]) for h, _ in refs] + rows
    nt_rec = [(h, nat_nt[h]) for h, _ in natives if h in nat_nt] + [(h, cand_nt[h]) for h, _ in rec_rows]
    # write_fasta adds .gz itself when compressing
    base_aa, base_nt = dst_aa.removesuffix(".gz"), dst_nt.removesuffix(".gz")
    if nt_lines is not None:
        write_fasta(base_nt, [(h, nt_lines[h]) for h, _ in rows], args.compress)
    elif not align_nt_from_records(aa_out, nt_rec, base_nt, args.table, args.verbose, args.compress, gene=fn):
        logv(f"exonfill: NT threading failed for {gene}; kept resolve rows")
        shutil.copy(os.path.join(aa_dir, fn), dst_aa)
        shutil.copy(os.path.join(nt_dir, nt_fn), dst_nt)
        for h, _ in rec_rows:
            kept.pop(h.split("|")[3], None)
        absorbed -= {h.split("|")[3] for h, _ in natives}
        for h, _ in natives:
            if trim.pop(h.split("|")[3], None):
                loc[h.split("|")[3]] = loc0[h.split("|")[3]]
        return fn, 0, None, _state(gene_toks), []
    write_fasta(base_aa, aa_out, args.compress)
    return fn, len(rec_rows), _gene_metrics_ctx(aa_out), _state(gene_toks), [(gene, t) for t in moved_toks]


def _take_state(state, loc, trim, kept, absorbed):
    """Takes over the token state (_place_gene's _state) another process ended with."""
    for t, lv, tv, kv, ab in state:
        if lv is not None:
            loc[t] = lv
        if tv is None:
            trim.pop(t, None)
        else:
            trim[t] = tv
        kept.pop(t, None)  # kept stays in the order the states come in
        if kv is not None:
            kept[t] = kv
        if ab:
            absorbed.add(t)
        else:
            absorbed.discard(t)


def _least_trims(spans):
    """{native token: (left aa, right aa, new start, new end)}: per side, the least trim over the chains that trimmed
    that side or found its splice site there; a chain whose junction found no site abstains."""
    votes = {}  # token -> [left, right, strand, start, end]; a side is (aa trimmed, refined coordinate)
    for name, st, s, e, ns, ne, acc, don in spans:
        lo, hi = max(s, ns), min(e, ne)
        ln, rn = (e - hi, lo - s) if st == "-" else (lo - s, e - hi)
        lc, rc = (hi, lo) if st == "-" else (lo, hi)
        v = votes.setdefault(name, [None, None, st, s, e])
        for i, (n, c, site) in enumerate(((ln, lc, acc), (rn, rc, don))):
            if n > 0 or site != "--":
                vote = (-(-n // 3), c)
                if v[i] is None or vote[0] < v[i][0]:
                    v[i] = vote
    trim = {}
    for name, (lv, rv, st, s, e) in votes.items():
        (l, lc), (r, rc) = lv or (0, e if st == "-" else s), rv or (0, s if st == "-" else e)
        if l or r:
            trim[name] = (l, r, rc, lc) if st == "-" else (l, r, lc, rc)
    return trim


def write_layout(root, orthoset, resolve, bf, seqs, chain_rows, args, gene_cols, alt_rows=None, moved=None):
    """chain_rows: chain id -> (gene, cluster_index); gene_cols: gene -> MAP column of each
    model node; moved: rows exonfill rebased, by old index (_moved_rows).
    Returns the number of recovered rows placed."""
    out = os.path.join(root, "outlier", "exonfill")
    for sub in ("aa", "nt"):
        shutil.rmtree(os.path.join(out, sub), ignore_errors=True)
        os.makedirs(os.path.join(out, sub))
    # written again below unless resolve wrote none; an earlier run's must not be read
    if os.path.exists(os.path.join(out, "exonfill_clusters.csv")):
        os.remove(os.path.join(out, "exonfill_clusters.csv"))

    rec = _recovered(bf, seqs, chain_rows)

    # one token per distinct exon and gene, numbered per kind in genomic order
    by_gene = defaultdict(dict)  # gene -> key -> (kind, src, frame, codons)
    for gid, lst in rec.items():
        gene = chain_rows[gid][0]
        for key, kind, src, fr, codons in lst:
            old = by_gene[gene].get(key)
            # an exon internal in any chain is a gap exon
            if old is None or (old[0] == "FLANK" and kind == "GAP"):
                by_gene[gene][key] = (kind, src, fr, codons)
    # a recovered exon that is an existing record of the gene (same span, give or
    # take a few bases) joins its rows as that record
    natives = defaultdict(list)  # (gene, scaffold, strand) -> [(start, end, name)]
    for p in sorted(p for p in os.listdir(resolve) if p.endswith("_coords.gff"))[:1]:
        for line in open(os.path.join(resolve, p)):
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "exon":
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                if "Name" in a and "Parent" in a:
                    natives[(a["Parent"], f[0], f[6])].append((int(f[3]), int(f[4]), a["Name"]))
    reuse = {}  # (gene, key) -> record name
    for gene, d in by_gene.items():
        for key in list(d):
            sc, st, s, e = key
            for ns, ne, name in natives.get((gene, sc, st), ()):
                ov = min(e, ne) - max(s, ns) + 1
                if ov >= 0.9 * (e - s + 1) and ov >= 0.9 * (ne - ns + 1):
                    reuse[(gene, key)] = name
                    del d[key]
                    break
    token = {}
    for gene, d in by_gene.items():
        base = gene.split(".")[0]
        for kind in ("GAP", "FLANK"):
            for i, key in enumerate(sorted(k for k, v in d.items() if v[0] == kind)):
                token[(gene, key)] = f"{kind}_{base}_{i}"
    token.update(reuse)

    # which cluster rows each recovered token joins, and the rows' own tokens
    add = defaultdict(set)  # (gene, cluster_index) -> tokens
    for gid, lst in rec.items():
        gene, ck = chain_rows[gid]
        for key, *_ in lst:
            add[(gene, ck)].add(token[(gene, key)])
    cpath = os.path.join(resolve, "resolve_clusters.csv")
    src_csv = open(cpath).read().splitlines() if os.path.exists(cpath) else []
    locus_cov = {}  # (gene, base index) -> best row coverage, for gap repairs (merge's floor)
    for line in src_csv[1:]:
        f = line.split(",")
        try:
            k = (f[0].split(".aa.fa")[0], f[1].split("_")[0])
            locus_cov[k] = max(locus_cov.get(k, 0.0), float(f[3]))
        except (IndexError, ValueError):
            continue
    if moved:
        src_csv = _move_rows(src_csv, moved)

    # resolve GFF
    gffs = sorted(p for p in os.listdir(resolve) if p.endswith("_coords.gff"))
    version, regions, lines, loc = "", {}, [], {}
    for line in (open(os.path.join(resolve, gffs[0])) if gffs else []):
        line = line.rstrip("\n")
        if line.startswith("##gff-version"):
            version = " ".join(line.split())
        elif line.startswith("##sequence-region"):
            seqid, region = sequence_region(line)
            regions[seqid] = region
        elif line and not line.startswith("#"):
            lines.append(line)
            f = line.split("\t")
            a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if "Name" in a:
                loc[a["Name"]] = (f[0], int(f[3]), int(f[4]), f[6])
    shed = _shed_tokens(bf, chain_rows, loc)
    row_toks = defaultdict(list)  # gene -> [(cluster_index, tokens)]
    for line in src_csv[1:]:
        f = line.split(",")
        if len(f) > 5:
            gene = f[0].split(".aa.fa")[0]
            row_toks[gene].append((f[1], [t.strip() for t in f[5].split(";")
                                          if t.strip() and t.strip() not in shed.get((gene, f[1]), ())]))
    for (gene, key), tok in token.items():
        if (gene, key) in reuse:
            continue
        sc, st, s, e = key
        loc[tok] = (sc, s, e, st)

    cut = _cut_pieces(bf)
    piece = {v: k for k, v in cut.items()}  # cut exon -> its kept piece

    def replaced(t, sc, st, xs, xe):
        """t's exon, or the kept piece of one exonfill cut, overlaps xs..xe"""
        if t not in loc or loc[t][0] != sc or loc[t][3] != st:
            return False
        k = (sc, st, loc[t][1], loc[t][2])
        _, _, s, e = piece.get(k, k)
        return s <= xe and xs <= e

    # alternative isoforms: the parent row without the exon they replace
    alt_rows = alt_rows or {}
    for (gene, new), (pck, sc, st, xs, xe) in alt_rows.items():
        base = next((toks for ck, toks in row_toks[gene] if ck == pck), None)
        if base is not None:
            row_toks[gene].append((new, [t for t in base if not replaced(t, sc, st, xs, xe)]))

    # existing exons trimmed to, or grown over, their refined spans
    name_at = {}
    for name, (sc, s, e, st) in loc.items():
        name_at.setdefault((sc, st, s, e), name)
    spans = []  # (native token, strand, start, end, refined start, refined end, acceptor site, donor site) per chain
    grow = {}  # native token -> (new start, new end, frame): refined span reaches past the record
    frame = _exon_frames(bf)
    for f in _tsv(os.path.join(bf, "exonfill.refined.tsv")):
        if f[13] != "input":
            continue
        sc, st, s, e, ns, ne = f[1], f[2], int(f[4]), int(f[5]), int(f[6]), int(f[7])
        # the kept piece of a cut exon is its record, trimmed
        _, _, s, e = cut.get((sc, st, s, e), (sc, st, s, e))
        name = name_at.get((sc, st, s, e))
        if name is None:
            continue
        fr, nodes = frame.get((f[0], int(f[3])), (-1, ""))
        if (ns < s or ne > e) and name not in grow and fr >= 0 and nodes:
            grow[name] = (ns, ne, fr, _nodes(nodes))
            continue
        spans.append((name, st, s, e, ns, ne, f[8], f[9]))
    trim = _least_trims(spans)
    # joined exons: one record grows over the merged span, the others go
    absorbed = set()
    joined_into = {}  # absorbed record -> the record it went into
    jpath = os.path.join(bf, "exonfill.joins.tsv")
    refined = {(f[0], int(f[3])): (int(f[6]), int(f[7])) for f in _tsv(os.path.join(bf, "exonfill.refined.tsv"))}
    chain_at = {}
    for f in _tsv(os.path.join(bf, "exonfill.chains.tsv")):
        if f[0] == "G":
            chain_at[f[1]] = (f[3], f[4])
    for f in (_tsv(jpath) if os.path.exists(jpath) else []):
        gid, j = f[0], int(f[1])
        if gid not in chain_rows or gid not in chain_at:
            continue
        sc, st = chain_at[gid]
        spans = [(sc, st, *map(int, m.split(":")[0].split("-"))) for m in f[2].split(";") if m.endswith(":input")]
        names = [name_at.get(cut.get(k, k)) for k in spans]
        names = [n for n in names if n is not None]
        fr, nodes = frame.get((gid, j), (-1, ""))
        if not names or fr < 0 or not nodes or (gid, j) not in refined:
            continue
        keeper, gone = names[0], set(names[1:])
        gene = chain_rows[gid][0]
        # every row holding a dropped record must hold the kept one
        if any(t in gone and keeper not in toks for ck, toks in row_toks[gene] for t in toks):
            continue
        if keeper in absorbed or gone & (absorbed | set(grow)):
            continue
        grow[keeper] = (*refined[(gid, j)], fr, _nodes(nodes))
        absorbed |= gone
        for t in gone:
            joined_into[t] = keeper
    for name in grow:
        trim.pop(name, None)
    for name in absorbed:
        trim.pop(name, None)
    loc0 = dict(loc)
    for name, (l, r, lo, hi) in list(trim.items()):
        sc, s, e, st = loc[name]
        if (l, r) == (0, 0):
            del trim[name]
            continue
        # a trimmed side ends on its refined site; an untrimmed side keeps its coordinate
        if st == "-":
            s2, e2 = (lo if r else s), (hi if l else e)
        else:
            s2, e2 = (lo if l else s), (hi if r else e)
        loc[name] = (sc, s2, e2, st)

    # MSAs
    aa_dir, nt_dir = os.path.join(resolve, "aa"), os.path.join(resolve, "nt")
    placed = 0
    written = {}  # gene file -> cluster metrics context of the rows written
    kept = {}  # token -> (kind, src, frame, codons) after overlap masking
    global _CTX
    _CTX = dict(out=out, aa_dir=aa_dir, nt_dir=nt_dir, by_gene=by_gene, token=token, add=add, row_toks=row_toks,
                trim=trim, grow=grow, absorbed=absorbed, joined_into=joined_into, loc=loc, loc0=loc0, kept=kept,
                seqs=seqs, gene_cols=gene_cols, args=args, locus_cov=locus_cov)
    fns = sorted(os.listdir(aa_dir))
    procs = max(1, int(getattr(args, "processes", 1) or 1))
    moved = defaultdict(set)  # gene -> records placed into the gap between their row neighbours
    try:
        # genes in order; each one's tokens are its own, so its final state is copied back as is
        for r in _by_gene(_place_gene, fns, _split_genes(fns, row_toks, procs), procs):
            if r is None:
                continue
            fn, n, mctx, state, mv = r
            for g_, t_ in mv:
                moved[g_].add(t_)
            _take_state(state, loc, trim, kept, absorbed)
            if mctx is not None:
                written[fn.removesuffix(".gz")] = mctx
                placed += n
    finally:
        _CTX = {}
    reused = set(reuse.values())
    for k in add:
        add[k] = {t for t in add[k] if t in kept or t in reused}

    # GFF: resolve lines (trimmed exons at their refined sites) plus the placed recoveries
    lines = [line for line in lines
             if dict(x.split("=", 1) for x in line.split("\t")[8].split(";") if "=" in x).get("Name") not in absorbed]
    for n, line in enumerate(lines):
        f = line.split("\t")
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if a.get("Name") in trim:
            f[3], f[4] = str(loc[a["Name"]][1]), str(loc[a["Name"]][2])
            lines[n] = "\t".join(f)
    for tok, (kind, src, fr, codons) in kept.items():
        sc, s, e, st = loc[tok]
        what = "ExonFinder" if kind == "GAP" else "FlankScan"
        note = "gap_recovered" if kind == "GAP" else "flank_recovered"
        sign = "-" if st == "-" else ""
        lines.append(f"{sc}\t{what}\texon\t{s}\t{e}\t.\t{st}\t.\tID={tok};Name={tok};Parent={tok.split('_', 1)[1].rsplit('_', 1)[0]};"
                     f"Note={note},frame={sign}{fr + 1},aa_len={len(codons) // 3},exonfill={src}")
    lines.sort(key=lambda x: (x.split("\t")[0], int(x.split("\t")[3]), int(x.split("\t")[4])))
    gff_out = [version] if version else []
    cur = None
    for line in lines:
        sc = line.split("\t", 1)[0]
        if sc != cur:
            cur = sc
            if sc in regions:
                gff_out.append(regions[sc])
        gff_out.append(line)
    with open(os.path.join(out, f"{orthoset}_exonfill_coords.gff"), "w") as o:
        o.write("\n".join(gff_out) + "\n")

    # cluster CSV (none when resolve wrote none)
    if not src_csv:
        return placed
    ctx = {}
    children = defaultdict(list)  # (gene, parent index) -> alternative rows
    for (gene, new), v in alt_rows.items():
        children[(gene, v[0])].append(new)

    def placed_toks(toks, new):
        """row tokens without absorbed records, recovered ones inserted in genomic order"""
        toks = [t for t in toks if t not in absorbed]
        for tok in sorted(set(new or ()) - set(toks), key=lambda t: loc[t][1]):
            sc, s = loc[tok][0], loc[tok][1]
            same = [i for i, t in enumerate(toks) if t in loc and loc[t][0] == sc]
            before = [i for i in same if loc[toks[i]][1] < s]
            at = before[-1] + 1 if before else (same[0] if same else len(toks))
            toks.insert(at, tok)
        return toks

    def emit(o, f, toks, new):
        toks = placed_toks(toks, new)
        if f[0] not in ctx:
            p = os.path.join(out, "aa", f[0])
            ctx[f[0]] = (written[f[0]] if f[0] in written
                         else _build_gene_metrics_ctx(p if os.path.exists(p) else p + ".gz"))
        nd, rc, mrl = ctx[f[0]]
        cov, _, amb = _recompute_cluster_metrics([t for t in toks if t in nd], nd, rc, mrl)
        f[2] = str(len(toks))
        f[3] = "0" if round(cov, 4) == 0 else f"{cov:.4f}"
        f[4] = "0" if round(amb, 4) == 0 else f"{amb:.4f}"
        f[5] = "; ".join(toks)
        o.write(",".join(f) + "\n")

    def expanded(gene, fam):
        """A terminal row that also swaps an internal part adds the two swaps on their
        own: the base with the internal swap (IMX) and with the terminal one."""
        root = fam[0][0][1].split("_")[0]
        base = next(((f, t) for f, t, _ in fam if f[1] == root and f[7] == "BASE"), None)
        if base is None or not any(f[7] in ("N-terminal", "C-terminal") for f, _, _ in fam):
            return []
        f0 = base[0][0]
        if f0 not in ctx:
            p = os.path.join(out, "aa", f0)
            p = p if os.path.exists(p) else p + ".gz"
            if f0 not in written and not os.path.exists(p):
                return []
            ctx[f0] = written[f0] if f0 in written else _build_gene_metrics_ctx(p)
        nd = ctx[f0][0]
        cols = {t: set(_columns(nd[t].replace(".", "-"))) for t in {t for _, ts, _ in fam for t in ts} if t in nd}
        have = {frozenset(t) for _, t, _ in fam}
        used = {f[1] for f, _, _ in fam} | {ck for ck, _ in row_toks[gene]}
        extra = []
        for f, toks, _ in fam:
            if f[7] not in ("N-terminal", "C-terminal"):
                continue
            sp = _split_terminal(base[1], toks, loc, cols)
            if sp is None:
                continue
            b_int, r_int, b_term, r_term = sp
            for drop, put, label in ((b_int, r_int, "IMX"), (b_term, r_term, f[7])):
                nt = placed_toks([t for t in base[1] if t not in drop], put)
                if frozenset(nt) in have:
                    continue
                have.add(frozenset(nt))
                k = 1
                while f"{base[0][1]}_{k}" in used:
                    k += 1
                used.add(f"{base[0][1]}_{k}")
                g = list(base[0])
                g[1], g[7] = f"{base[0][1]}_{k}", label
                extra.append((g, nt, None))
        return extra

    toks_at = {}  # (gene, cluster index) -> its first row's tokens
    for gene, rows in row_toks.items():
        for ck, toks in rows:
            toks_at.setdefault((gene, ck), toks)
    with open(os.path.join(out, "exonfill_clusters.csv"), "w") as o:
        o.write(src_csv[0] + "\n")
        fam, fam_key = [], None

        def flush():
            if fam:
                gene = fam[0][0][0].split(".aa.fa")[0]
                for f, toks, line in fam + expanded(gene, fam):
                    if line is not None:
                        o.write(line + "\n")
                    else:
                        emit(o, f, toks, None)
            fam.clear()

        for line in src_csv[1:]:
            if not line.strip():
                continue
            f = line.split(",")
            gene = f[0].split(".aa.fa")[0]
            key = (f[0], f[1].split("_")[0])
            if key != fam_key:
                flush()
                fam_key = key
            new = add.get((gene, f[1]))
            toks = toks_at[(gene, f[1])]
            kids = children.get((gene, f[1]), ())
            if new or (gene, f[1]) in shed or any(t in absorbed for t in toks):
                fam.append((list(f), placed_toks(toks, new), None))
            else:
                fam.append((f, toks, line))
            parent = len(fam) - 1
            # alternative isoform rows follow their parent, when the alternative was placed
            for kid in kids:
                got = add.get((gene, kid), set())
                if not any(kept.get(t, ("", ""))[1] == "alt" for t in got):
                    continue
                g = list(f)
                kid_toks = list(toks_at[(gene, kid)])
                g[1], g[7] = kid, _alt_label(kid_toks, got, kept, loc)
                fam.append((g, placed_toks(kid_toks, got), None))
            _mark_new_base(fam, parent)
        flush()
    # filling a row's gaps can give it exactly an alternative's records; one row then stands for both
    path = os.path.join(out, "exonfill_clusters.csv")
    lines = open(path).read().splitlines()
    rows, dropped = drop_duplicate_rows(lines[1:])
    if dropped:
        logv(f"exonfill: {len(dropped)} rows identical to another row of their group after filling, dropped")
    # rows that look like alternatives only because one exon was read twice (a record and a GAP_/FLANK_ copy that
    # re-reads it) are dropped
    ch = {}
    rows, doubled = _drop_double_reads(out, lines[0], rows, ch)
    _relink(chain_rows, ch)
    if doubled:
        logv(f"exonfill: {doubled} rows made by an exon read twice, dropped")
    # rows a misplaced record had split apart are joined again, and rows inside another row dropped
    ch = {}
    rows, joined, contained = _join_split_rows(out, lines[0], rows, moved, ch)
    _relink(chain_rows, ch)
    if joined:
        logv(f"exonfill: {joined} rows split by a misplaced record merged back")
    if dropped or doubled or joined or contained:
        with open(path, "w") as o:
            o.write("\n".join(lines[:1] + rows) + "\n")
    return placed


def _relink(chain_rows, changes):
    """Pass a clean-up step's row changes on to the chain -> row links (chain_rows, in place), which write_rows (each row's
    own isoform) and, through exonfill.alt_rows.tsv, merge's pseudogene calls read: a chain of a dropped row points to no
    row; a chain of a renamed row (a dropped base row's index handed on) points to its new index."""
    gone, renamed = changes.get("deleted", set()), changes.get("renamed", {})
    for cid, (gene, ci) in list(chain_rows.items()):
        if (gene, ci) in gone:
            chain_rows[cid] = (gene, f"{ci}~dropped")
        elif (gene, ci) in renamed:
            chain_rows[cid] = (gene, renamed[(gene, ci)])


def _drop_double_reads(out, head, rows, changes=None):
    """write_layout's clean-up of rows an exon read twice made: a GAP_/FLANK_ copy that re-reads a record (_rereads: the
    record inside it, its residues a run of the copy's) is read as that record; a row whose exons are then the same as, or
    all inside, another row of its locus is dropped, when that holds only because of the double read (a row already inside
    another is left as resolve made it). Of two rows with the same exons the better-covered one stays (the base row first
    on a tie); a dropped base row hands its index to the row holding it, and a locus left with one row loses its isoform
    label. changes (dict, filled when given): "deleted" {(gene, index)} and "renamed" {(gene, old index): new index},
    which write_layout passes on to the chain -> row links (_relink). Reads the layout's GFF and aa in out.
    Returns (rows, dropped)."""
    if not rows:
        return rows, 0
    idx = {name: i for i, name in enumerate(head.split(","))}
    pos = {}
    for p in [p for p in os.listdir(out) if p.endswith("_exonfill_coords.gff")][:1]:
        for f in _tsv(os.path.join(out, p)):
            if len(f) > 8:
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                if "Name" in a and "Parent" in a:
                    pos.setdefault((a["Parent"], a["Name"]), (f[0], int(f[3]), int(f[4]), f[6]))
    body = [line.split(",") for line in rows]
    ci_, nodes_ = idx["cluster_index"], idx["nodes_in_cluster"]
    loci = defaultdict(list)
    for i, f in enumerate(body):
        loci[(f[idx["gene"]].split(".aa.fa")[0], f[ci_].split("_")[0])].append(i)
    aa_of = {}

    def residues(gene):
        if gene not in aa_of:
            fn = next((x for x in os.listdir(os.path.join(out, "aa")) if x.split(".aa.fa")[0] == gene), None)
            aa_of[gene] = ({h.split("|")[3]: sq.replace("-", "") for h, sq in parse_fasta(os.path.join(out, "aa", fn))
                            if not h.endswith(".")} if fn else {})
        return aa_of[gene]

    drop = set()
    for (gene, base), members in loci.items():
        fam = gene.split(".")[0]
        toks = {i: [t.strip() for t in body[i][nodes_].split(";") if t.strip()] for i in members}
        copies = {t for i in members for t in toks[i] if _is_recovered_token(t) and (fam, t) in pos}
        if len(members) < 2 or not copies:
            continue
        swap = {}
        for t in copies:
            sc, s, e, st = pos[(fam, t)]
            for (f2, n), (sc2, s2, e2, st2) in pos.items():
                if f2 != fam or _is_recovered_token(n) or sc2 != sc or st2 != st or min(e, e2) < max(s, s2):
                    continue
                if _rereads((s, e), (s2, e2), residues(gene).get(n, ""), residues(gene).get(t, "")):
                    swap[t] = n
                    break
        if not swap:
            continue
        raw = {i: frozenset(t.split("&&")[0] for t in toks[i]) for i in members}
        key = {i: frozenset(swap.get(t, t).split("&&")[0] for t in toks[i]) for i in members}
        touched = {i for i in members if any(t in swap or t in swap.values() for t in raw[i])}
        cov = {i: float(body[i][idx["cluster_coverage"]] or 0) if "cluster_coverage" in idx else 0.0 for i in members}
        order = sorted(members, key=lambda i: (-cov[i], "_" in body[i][ci_], body[i][ci_]))
        live = list(order)
        for i in order:
            if i not in touched:
                continue
            holder = next((j for j in live if j != i and (key[i] < key[j] or (key[i] == key[j] and live.index(j) < live.index(i)))
                           and not raw[i] <= raw[j]), None)
            if holder is None:
                continue
            live.remove(i)
            drop.add(i)
            logv(f"exonfill: {gene}: row {body[i][ci_]} dropped (an exon read twice; its exons "
                 f"{'are those of' if key[i] == key[holder] else 'all in'} row {body[holder][ci_]})", level=2)
            if changes is not None:
                changes.setdefault("deleted", set()).add((gene, body[i][ci_]))
            if "_" not in body[i][ci_] and "_" in body[holder][ci_]:
                if changes is not None:
                    changes.setdefault("renamed", {})[(gene, body[holder][ci_])] = body[i][ci_]
                body[holder][ci_] = body[i][ci_]
                if "isoform_type" in idx:
                    body[holder][idx["isoform_type"]] = body[i][idx["isoform_type"]]
        if len(live) == 1 and len(members) > 1 and any(i in drop for i in members):
            for k in ("isoform_type", "pass2_group", "group_primary", "start_block", "nested_imx"):
                if k in idx:
                    body[live[0]][idx[k]] = ""
    return [",".join(f) for i, f in enumerate(body) if i not in drop], len(drop)


def _row_mergeable(exons):
    """exons: [(genomic start, genomic end, residue columns)] of a candidate merged row, in coding order. True when no two
    exons overlap on the genome, each starts at or after the previous one's first column, and no column holds two
    exons' residues (mutually exclusive alternatives hold residues in the same columns, so they never pass)."""
    spans = sorted((a, b) for a, b, _ in exons)
    if any(spans[i][1] >= spans[i + 1][0] for i in range(len(spans) - 1)):
        return False
    prev, seen = -1, set()
    for _, _, cols in exons:
        if not cols:
            continue
        if min(cols) < prev or seen & cols:
            return False
        prev = min(cols)
        seen |= cols
    return True


def _join_split_rows(out, head, rows, moved, changes=None):
    """write_layout's last clean-up of its cluster rows (head: CSV header, rows: CSV lines), in each locus where a
    record was placed into the gap between its row neighbours (moved: gene -> records): rows the misplacement had split
    apart are joined. Two rows merge when their exons together pass _row_mergeable; the merged row keeps the earlier
    (base first) row's index and the other row is dropped. Then any row whose exons all lie in another row of the locus
    is dropped (a dropped base row hands its index to the row holding it), and a locus left with one row loses its
    isoform label. The merged row takes the higher coverage of the two (a lower bound for the union) so merge's
    coverage floor does not drop it. changes (dict, filled when given): rows dropped or renamed, as in _drop_double_reads.
    Reads the layout's GFF and aa in out. Returns (rows, merged, dropped)."""
    if not moved or not rows:
        return rows, 0, 0
    body = [line.split(",") for line in rows]
    idx = {name: i for i, name in enumerate(head.split(","))}
    pos = {}
    for p in [p for p in os.listdir(out) if p.endswith("_exonfill_coords.gff")][:1]:
        for f in _tsv(os.path.join(out, p)):
            if len(f) > 8:
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                if "Name" in a:
                    pos.setdefault(a["Name"], (int(f[3]), int(f[4]), f[6]))
    loci = defaultdict(list)  # (gene, base index) -> row numbers in body
    for i, f in enumerate(body):
        gene = f[idx["gene"]].split(".aa.fa")[0]
        loci[(gene, f[idx["cluster_index"]].split("_")[0])].append(i)
    cols_of = {}

    def columns(gene, tok):
        if gene not in cols_of:
            fn = next((x for x in os.listdir(os.path.join(out, "aa")) if x.split(".aa.fa")[0] == gene), None)
            cols_of[gene] = ({h.split("|")[3]: {i for i, c in enumerate(sq) if c != "-"}
                              for h, sq in parse_fasta(os.path.join(out, "aa", fn)) if not h.endswith(".")} if fn else {})
        c = cols_of[gene]
        return c.get(tok) or next((c[x] for x in tok.split("&&") if x in c), set())

    def exons_of(gene, toks):
        ex = []
        for t in toks:
            p = pos.get(t) or next((pos[x] for x in t.split("&&") if x in pos), None)
            if p is None:
                return None
            ex.append((p[0], p[1], p[2], t))
        minus = bool(ex) and ex[0][2] == "-"
        ex.sort(key=lambda e: e[0], reverse=minus)
        return [(a, b, columns(gene, t)) for a, b, _, t in ex], [t for *_, t in ex]

    drop, merged_n = set(), 0
    for (gene, base), members in loci.items():
        toks = {i: [t.strip() for t in body[i][idx["nodes_in_cluster"]].split(";") if t.strip()] for i in members}
        if len(members) < 2 or not any(t in moved.get(gene, ()) for v in toks.values() for t in v):
            continue
        live = sorted(members, key=lambda i: ("_" in body[i][idx["cluster_index"]], body[i][idx["cluster_index"]]))
        merged_into, changed = set(), True
        while changed:
            changed = False
            # the earlier row (the base first) takes the later one; a later row already inside it is left as it is
            for a, i in enumerate(live):
                for j in live[a + 1:]:
                    union = set(toks[i]) | set(toks[j])
                    if union == set(toks[i]):
                        continue
                    got = exons_of(gene, union)
                    if got is None or not _row_mergeable(got[0]):
                        continue
                    toks[i] = got[1]
                    # the merged row covers at least what either row did (merge's coverage floor reads this)
                    if "cluster_coverage" in idx and float(body[j][idx["cluster_coverage"]] or 0) > float(body[i][idx["cluster_coverage"]] or 0):
                        for k in ("cluster_coverage", "ambiguous_fraction"):
                            if k in idx:
                                body[i][idx[k]] = body[j][idx[k]]
                    live.remove(j)
                    drop.add(j)
                    if changes is not None:
                        changes.setdefault("deleted", set()).add((gene, body[j][idx["cluster_index"]]))
                    merged_into.add(i)
                    merged_n += 1
                    logv(f"exonfill: {gene}: row {body[j][idx['cluster_index']]} merged into "
                         f"{body[i][idx['cluster_index']]} (split by a misplaced record)", level=2)
                    changed = True
                    break
                if changed:
                    break
        # a row whose exons all lie in another row has no exon of its own, so it is no alternative: it goes; a base
        # row that goes hands its index to the row holding it
        ci = idx["cluster_index"]
        dropped_here = False
        for j in list(live):
            holder = next((i for i in live if i != j and set(toks[j]) <= set(toks[i])
                           and (set(toks[j]) < set(toks[i]) or live.index(i) < live.index(j))), None)
            if holder is None:
                continue
            live.remove(j)
            drop.add(j)
            dropped_here = True
            logv(f"exonfill: {gene}: row {body[j][ci]} dropped (its exons all in row {body[holder][ci]})", level=2)
            if changes is not None:
                changes.setdefault("deleted", set()).add((gene, body[j][ci]))
            if "_" not in body[j][ci] and "_" in body[holder][ci]:
                if changes is not None:
                    changes.setdefault("renamed", {})[(gene, body[holder][ci])] = body[j][ci]
                body[holder][ci] = body[j][ci]
                if "isoform_type" in idx:
                    body[holder][idx["isoform_type"]] = body[j][idx["isoform_type"]]
        for i in merged_into:
            body[i][idx["nodes_in_cluster"]] = "; ".join(toks[i])
            body[i][idx["total_nodes_in_cluster"]] = str(len(toks[i]))
        if len(live) == 1 and (merged_into or dropped_here):
            for k in ("isoform_type", "pass2_group", "group_primary", "start_block", "nested_imx"):
                if k in idx:
                    body[live[0]][idx[k]] = ""
    return [",".join(f) for i, f in enumerate(body) if i not in drop], merged_n, len(drop) - merged_n


def _same_aa(a, b):
    """the same residue in a row and a record (stops are X in recovered records)"""
    return a == b or {a, b} <= {"X", "*"}


def _chain_exons(gid, toks, chains, span, frame, loc):
    """Exons of chain gid in coding order, each (scaffold, strand, start, end, frame), with the record of toks each reads and
    each exon's (chain, index): (exons, records, sources). None when an exon has no refined span or frame, or reads no record."""
    sc, st, _, idx = chains[gid]
    exons, tok_of = [], []
    for j in idx:
        if (gid, j) not in span or frame.get((gid, j), (-1,))[0] < 0:
            return None
        s, e = span[(gid, j)]
        ov = [(min(e, loc[t][2]) - max(s, loc[t][1]), t) for t in toks
              if t in loc and loc[t][0] == sc and loc[t][3] == st and loc[t][1] <= e and s <= loc[t][2]]
        if not ov:
            return None
        exons.append((sc, st, s, e, frame[(gid, j)][0]))
        tok_of.append(max(ov)[1])
    return (exons, tok_of, [(gid, j) for j in idx]) if exons else None


def _own_exon_index(rows, chains, span, frame, loc):
    """{record: (chain, exon index)}: for each record of the gene's rows, an exon of one of chains (the gene's) at exactly the
    record's own refined span (its exonfill GFF coordinates), with a frame; the first such chain in chain order."""
    want = defaultdict(list)
    for _, toks in rows:
        for t in toks:
            if t in loc:
                want[loc[t]].append(t)
    got = {}
    for gid, (sc, st, _, idx) in chains.items():
        for j in idx:
            if (gid, j) in span and frame.get((gid, j), (-1,))[0] >= 0:
                for t in want.get((sc, *span[(gid, j)], st), ()):
                    got.setdefault(t, (gid, j))
    return got


def _own_exons(toks, own_at, chains, span, frame):
    """A row's exons from its own records, each the chain exon at exactly the record's own span: (exons in coding order as
    (scaffold, strand, start, end, frame), the records in that order, each exon's (chain, index)). None when a record has no
    such exon, the records lie on more than one scaffold or strand (a row is never built across scaffolds), or two exons
    overlap on the genome."""
    src = [own_at.get(t) for t in toks]
    if not toks or any(x is None for x in src) or len(set(src)) != len(src):
        return None
    where = {chains[g][:2] for g, _ in src}
    if len(where) != 1:
        return None
    sc, st = where.pop()
    order = sorted(range(len(toks)), key=lambda i: span[src[i]][0], reverse=(st == "-"))
    sp = sorted(span[x] for x in src)
    if any(a[1] >= b[0] for a, b in zip(sp, sp[1:])):
        return None
    return ([(sc, st, *span[src[i]], frame[src[i]][0]) for i in order], [toks[i] for i in order], [src[i] for i in order])


def write_rows(out, bf, seqs, chain_rows, args, gene_cols):
    """Each row's own isoform, from its chain's refined exons, in outlier/exonfill/rows/:
    rows.tsv (per gene a W line, the widening of its MSA for its rows, then one R line per row:
    aligned aa and nt, exact protein and CDS, codons across an intron included) and exons.tsv
    (each row exon's record, span and residues). A residue whose codon a row
    record holds takes that record's column. A row whose chain does not hold exactly its
    records has none, and merge builds it from its records. Returns Counter of rows written
    and of rows left out, by reason. The folder is then gzipped and sealed into its
    .checkpoint.tar (checkpoint.pack_flat); merge reads it in place."""
    rows_dir = os.path.join(out, "rows")
    shutil.rmtree(rows_dir, ignore_errors=True)
    os.makedirs(rows_dir)
    got = Counter()
    if not os.path.exists(os.path.join(out, "exonfill_clusters.csv")):
        return got  # resolve wrote no clusters, so there are no rows
    chains = {}
    for f in _tsv(os.path.join(bf, "exonfill.chains.tsv")):
        if f[0] == "G":
            chains[f[1]] = (f[3], f[4], "passive" in f[7:], [])
        elif f[0] == "E":
            chains[f[1]][3].append(len(chains[f[1]][3]))
    span = {(f[0], int(f[3])): (int(f[6]), int(f[7])) for f in _tsv(os.path.join(bf, "exonfill.refined.tsv"))}
    frame = _exon_frames(bf)
    gid_of = defaultdict(list)
    for gid, row in chain_rows.items():
        if gid in chains and not chains[gid][2]:
            gid_of[row].append(gid)
    loc = {}
    for p in [p for p in os.listdir(out) if p.endswith("_exonfill_coords.gff")][:1]:
        for f in _tsv(os.path.join(out, p)):
            if len(f) > 8:
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                if "Name" in a:
                    loc[a["Name"]] = (f[0], int(f[3]), int(f[4]), f[6])
    row_toks = defaultdict(list)
    lines = open(os.path.join(out, "exonfill_clusters.csv")).read().splitlines()
    for line in lines[1:]:
        f = line.split(",")
        if len(f) > 5:
            row_toks[f[0].split(".aa.fa")[0]].append((f[1], [t.strip() for t in f[5].split(";") if t.strip()]))
    by_name = defaultdict(dict)  # chain id up to its "#" -> its chains
    for gid, ch in chains.items():
        by_name[gid.partition("#")[0]][gid] = ch

    def chains_of(gene):
        """The chains named <gene>#..., in chain order."""
        named = by_name.get(gene.partition("#")[0], {})
        return {gid: ch for gid, ch in named.items() if gid.startswith(gene + "#")}

    global _ROWS_CTX
    _ROWS_CTX = dict(out=out, chains_of=chains_of, rows_dir=rows_dir, seqs=seqs, args=args, gene_cols=gene_cols, chains=chains,
                     span=span, frame=frame, gid_of=gid_of, loc=loc, row_toks=row_toks)
    fns = [fn for fn in sorted(os.listdir(os.path.join(out, "aa"))) if fn.split(".aa.fa")[0] in row_toks]
    procs = max(1, int(getattr(args, "processes", 1) or 1))
    try:
        # genes in order, so the counts keep the serial order of their reasons
        with open(os.path.join(rows_dir, ROWS_TABLE), "w") as rt, open(os.path.join(rows_dir, EXONS_TABLE), "w") as et:
            rt.write(ROWS_HEADER)
            et.write(EXONS_HEADER)
            for g, made in _by_gene(_write_gene_rows, fns, _split_genes(fns, row_toks, procs), procs):
                got.update(g)
                if made:
                    rt.write(made[0])
                    et.write(made[1])
    finally:
        _ROWS_CTX = {}
    pack_flat(rows_dir)
    return got


def _write_gene_rows(fn, parts=1):
    """write_rows for one gene file (run in a forked worker; parts > 1: here, over that many processes): (Counter of its rows
    by outcome, (its rows.tsv lines, its exons.tsv lines) or None)."""
    c = _ROWS_CTX
    out, seqs, args, gene_cols = c["out"], c["seqs"], c["args"], c["gene_cols"]
    chains, span, frame, gid_of, loc, row_toks = c["chains"], c["span"], c["frame"], c["gid_of"], c["loc"], c["row_toks"]
    got = Counter()
    gene = fn.split(".aa.fa")[0]
    nt_fn = fn.replace(".aa.", ".nt.")
    aa = list(parse_fasta(os.path.join(out, "aa", fn)))
    nt = dict(parse_fasta(os.path.join(out, "nt", nt_fn)))
    recs = {h.split("|")[3]: (h, s) for h, s in aa if not h.endswith(".")}
    if not recs:
        return got, None
    width, mcols = len(aa[0][1]), gene_cols.get(gene, [])
    anchor = {}

    def anchors(t):
        """{genomic first base of each codon record t holds: (column, residue)}"""
        if t not in anchor:
            anchor[t] = {}
            h, s = recs[t]
            sc, a, b, st = loc[t]
            runs, nts = residue_runs(s), nt.get(h, "")
            cols = [c for a_, b_ in runs for c in range(a_, b_)]
            cod = "".join(nts[3 * a_:3 * b_] for a_, b_ in runs).upper()
            gs = seqs[sc][a - 1:b].upper() if sc in seqs else ""
            if st == "-":
                gs = gs.translate(_COMP)[::-1]
            q = gs.find(cod) if cod else -1
            if q >= 0:
                firsts = range(b - q, b - q - 3 * len(cols), -3) if st == "-" else range(a + q, a + q + 3 * len(cols), 3)
                anchor[t] = dict(zip(firsts, zip(cols, ungapped(s))))
        return anchor[t]

    gene_chains = c["chains_of"](gene)
    own_at = _own_exon_index(row_toks[gene], gene_chains, span, frame, loc)
    gene_gids = [g for g, x in gene_chains.items() if not x[2]]
    made = []  # (ck, keys, residues, codons, exon rows)

    def make(rows):
        """Adds these rows to made and got."""
        for ck, toks in rows:
            gids = gid_of.get((gene, ck), [])
            ce = _chain_exons(gids[0], toks, chains, span, frame, loc) if len(gids) == 1 else None
            if len(gids) != 1:
                reason = "no single chain"
            elif ce is None or ce[0][0][0] not in seqs:
                reason = "exon without a record"
            elif set(ce[1]) != set(toks) or any(t not in recs for t in toks):
                reason = "chain and row differ"
            else:
                reason = None
            own = False
            if reason is not None:
                # the row has no chain of its own: a chain of its gene that holds exactly its records, else its own records' exons
                if any(t not in recs for t in toks):
                    got[reason] += 1
                    continue
                ce = None
                for g_ in gene_gids:
                    c_ = _chain_exons(g_, toks, chains, span, frame, loc) if gids != [g_] else None
                    if c_ and len(c_[1]) == len(toks) and set(c_[1]) == set(toks) and c_[0][0][0] in seqs:
                        gids, ce = [g_], c_
                        break
                if ce is None:
                    ce = _own_exons(toks, own_at, chains, span, frame)
                    if ce is None or ce[0][0][0] not in seqs:
                        got[reason] += 1
                        continue
                    own = True
            exons, tok_of, srcs = ce
            st = exons[0][1]
            prot, codons, firsts, exon_of, split, fs = _row_cds(exons, seqs, args.table)
            if own and fs:
                got[reason + " (own exons out of frame)"] += 1
                continue
            if not prot:
                got["no codons"] += 1
                continue
            of_exon = [[] for _ in exons]  # residues of each exon, in order
            for r, x in enumerate(exon_of):
                of_exon[x].append(r)
            nodes = [0] * len(prot)
            for j in range(len(exons)):
                own = [r for r in of_exon[j] if not split[r]]
                path = _nodes(frame[srcs[j]][1])
                if len(path) >= len(own):
                    for r, k in zip(own, path):
                        nodes[r] = k
            fixed, last, bad = [None] * len(prot), -1, False
            res = list(prot)
            anc = [anchors(t) for t in tok_of]
            for r in range(len(prot)):
                hit = anc[exon_of[r]].get(firsts[r])
                if hit is None or split[r]:
                    continue
                c, x = hit
                if not _same_aa(x, res[r]):
                    bad = True
                    break
                if c > last:
                    fixed[r], last, res[r] = c, c, x
            if bad:
                got["residue differs from its record"] += 1
                continue
            keys = _lay_row(res, nodes, fixed, mcols, width)
            ex_rows = []
            for j, (_, _, s, e, _) in enumerate(exons):
                rs = of_exon[j]
                ex_rows.append((j + 1, tok_of[j], s, e, st, rs[0] + 1 if rs else 0, rs[-1] + 1 if rs else 0,
                                int(bool(rs) and split[rs[0]]), int(bool(rs) and split[rs[-1]]), int(j in fs)))
            made.append((ck, keys, res, codons, ex_rows))
            got["written"] += 1
            if reason is not None:
                got[f"written from {'its own records' if own else 'another chain'} ({reason})"] += 1

    def first(rows):
        make(rows)
        return got, _widening_sides([k for _, k, _, _, _ in made])

    def written(need):
        at, _, nwidth = _widening_from(need, width)
        lines = []
        for ck, keys, res, codons, _ in made:
            a, n_ = ["-"] * nwidth, ["---"] * nwidth
            for k, x, cod in zip(keys, res, codons):
                p = at(k)
                a[p], n_[p] = x, cod
            lines.append(f"R\t{gene}\t{ck}\t{''.join(a)}\t{''.join(n_)}\t{''.join(res)}\t{''.join(codons)}\n")
        ex_lines = ["\t".join(map(str, (gene, ck) + x)) + "\n" for ck, _, _, _, ex_rows in made for x in ex_rows]
        return "".join(lines), "".join(ex_lines)

    if parts > 1:
        rows, need = row_toks[gene], None

        def join(done):
            nonlocal need
            for g, _ in done:
                got.update(g)
            need = _widening_join([x for _, x in done])
            return need
        texts = _two_steps([rows[len(rows) * i // parts:len(rows) * (i + 1) // parts] for i in range(parts)], first, join, written)
    else:
        make(row_toks[gene])
        need = _widening_need([k for _, k, _, _, _ in made])
        texts = [written(need)]
    if not any(x for x, _ in texts):
        return got, None
    # the gene's MSA widened for its rows is not written: merge widens exonfill's aa/nt from the W line
    head = f"W\t{gene}\t{width}\t" + ",".join(f"{a}:{n}" for a, n in sorted(need.items())) + "\n"
    return got, (head + "".join(x for x, _ in texts), "".join(x for _, x in texts))
