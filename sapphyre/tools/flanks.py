"""Optional flank and intron recovery from the reads behind each merged row.

Runs on a reconcile output after crosscontam, so it starts from screened reads. For every sample, the reads
behind its nt_blasted sequences are fetched whole from the sample's sequences/nt RocksDB. Read bases past
the merged row's ends are flanks. Bases where a read leaves the row inside it are intron sides, and a read
that leaves and comes back holds a whole intron. Intron boundaries two or more samples of a folder hold are
then seeded in every sample that lacks them, as are both row ends, from the sample's own exon ends. Every
edge grows over all of the sample's reads for a few rounds, seeded through ripgrep or grep -F. Per gene,
each intron is one block holding whole introns and the sides of other samples, every block is aligned with
FAMSA, and crosscontam's foreign block rule cuts pieces native to another input folder. Intron columns that
align poorly or that few samples hold are trimmed, and flanks are cut back to where most samples hold them.
Coding columns are kept as merged; blocks are written beside them to <out>/<folder>/merge/nt, with the layout in flank_blocks.tsv.
"""
import csv
import os
import shutil
import subprocess
import threading
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from multiprocessing import Pool
from tempfile import NamedTemporaryFile

import numpy as np
import wrap_rocks
from sapphyre_tools import NtBatchScanner

try:
    from sapphyre_tools import SeedScanner
except ImportError:  # sapphyre_tools before the seed scanner: fall back to ripgrep or grep
    SeedScanner = None
try:
    from sapphyre_tools import SeedHits, flank_extend, flank_first_pass, flank_grow, flank_overlap_tails
except ImportError:  # older sapphyre_tools: the Python versions below
    SeedHits = flank_extend = flank_first_pass = flank_grow = flank_overlap_tails = None

from ..utils.common import famsa_align
from ..utils.parsers import parse_fasta, write_fasta
from . import crosscontam as cc

K = 15             # row k-mers that place a read on its row
MIN_PIECE = 10     # shortest leftover run kept
DEPTH = 2          # reads needed at every extended column
AGREE = 0.7        # majority needed at every extended column
SEED = 25          # grep seed length
EDGE = 45          # seeds come from this many outer bases
READ_AGREE = 0.9   # a recruited read must match the end this well over the overlap
MAX_HITS = 300     # more reads than this on one end is a repeat; stop the end
MAX_GROW = 1000    # longest growth past the row or into an intron
JUMP = 3.0         # stop an edge whose reads in a later round exceed both JUMP x and JUMP_FLOOR + its first round's (0: off)
JUMP_FLOOR = 20    # so an edge at low depth is not stopped by a few extra reads
SIDE_TRIM = 10     # bases dropped from the open end of a one-sided intron piece, where its last reads thin out
TAIL_MATCH = 0.8   # a leftover that still matches the row's continuation is a mismatch, not a piece
JOIN = 20          # overlap that joins the two sides of an intron
JOIN_ID = 0.9      # identity the two sides need over that overlap
MATCH, MISMATCH, GAP = 2, -3, -5  # scores placing an unjoined side on a block of whole introns
SCAFFOLD_TRIES = 5  # longest 5' and 3' sides tried when joining sides across samples
SNAP = 12          # intron boundaries this close, in merge columns, are one intron
MIN_ROWS = 3       # blocks held by fewer samples add no column the statistics count
ANCHOR = 20        # exon bases each piece carries into its alignment, stripped after
EXIT_SHARE = 0.1   # reads leaving the row at a boundary, as a share of all reads there; fewer is a stray read
TRIM_WINDOW = 20   # intron columns averaged for the trim
TRIM_ID = 0.8      # intron columns whose window mean identity falls below this are trimmed
TRIM_ID_SIDES = 0.9  # the same, in intron blocks with no whole intron, whose halves align worse
SIDE_ALIGN = "place"  # unjoined intron sides: place (each alone on the block), add (MAFFT --add, all together), group
BLOCK_FIT = "slide"  # a piece whose own junction is not at its block's column: slide over shared junction bases, or none
BLOCK_COLUMN = "ranges"  # the column an intron block goes after: ranges (most pieces can slide to), fewest, median
OCCUPANCY = 0.65   # intron columns held by fewer than this share of the gene's samples are dropped, and
                   # flank blocks are cut back from their outer end to the first column that reaches it

COMP = str.maketrans("ACGTN", "TGCAN")
_NT = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate(b"ACGT"):
    _NT[_c] = _i
_FOUR = np.arange(4, dtype=np.uint8)[None, :, None]


def rc(seq):
    return seq.translate(COMP)[::-1]


def extend(overhangs, follow=False):
    """Majority consensus of overhangs read outward from a shared edge.

    Where reads split under AGREE the consensus stops, or with follow, as for introns, whose growth ends where
    it runs back into the row, the reads carrying the majority base are followed past a heterozygous site.
    """
    if flank_extend is not None:
        return flank_extend(overhangs, follow, DEPTH, AGREE)
    if len(overhangs) < DEPTH:
        return ""
    width = max(len(o) for o in overhangs)
    rows = np.full((len(overhangs), width), 4, dtype=np.uint8)
    for r, o in enumerate(overhangs):
        rows[r, :len(o)] = _NT[np.frombuffer(o.encode(), dtype=np.uint8)]
    out, counts = [], None
    for c in range(width):
        if counts is None:
            # base counts and each base's first row for every column of the reads still followed
            hit = rows[:, None, :] == _FOUR
            counts = hit.sum(0)
            first = np.where(hit.any(0), hit.argmax(0), len(rows))
        col = counts[:, c]
        n = int(col.sum())
        if n < DEPTH:
            break
        votes = int(col.max())
        tied = np.flatnonzero(col == votes)
        # ties go to the base seen first, as Counter.most_common gives
        base = int(tied[np.argmin(first[tied, c])]) if len(tied) > 1 else int(tied[0])
        if votes / n < AGREE:
            if not follow or votes < DEPTH:
                break
            rows, counts = rows[rows[:, c] == base], None
        out.append("ACGT"[base])
    return "".join(out)


def row_index(seq):
    """Start position of every 15-mer seen once in the row."""
    seen = Counter(seq[i:i + K] for i in range(len(seq) - K + 1))
    return {seq[i:i + K]: i for i in range(len(seq) - K + 1) if seen[seq[i:i + K]] == 1 and set(seq[i:i + K]) <= set("ACGT")}


def place(read, index):
    pos = [-1] * len(read)
    for i in range(len(read) - K + 1):
        p = index.get(read[i:i + K])
        if p is not None:
            pos[i:i + K] = range(p, p + K)
    return pos


def uncovered(pos):
    runs, i = [], 0
    while i < len(pos):
        if pos[i] >= 0:
            i += 1
            continue
        j = i
        while j < len(pos) and pos[j] < 0:
            j += 1
        runs.append((i, j))
        i = j
    return runs


def mismatch_tail(piece, continuation):
    n = min(len(piece), len(continuation))
    return n >= MIN_PIECE and sum(a == b for a, b in zip(piece, continuation)) / n >= TAIL_MATCH


def batches(db):
    return [b for b in str(db.get("getall:batches")).split(",") if b]


def fetch(db, wanted):
    if not wanted:
        return {}
    scanner, found = NtBatchScanner(list(wanted)), {}
    for b in batches(db):
        scanner.scan_into(db.get_bytes(f"ntbatch:{b}"), found)
    return {node: seq.decode().upper() for node, seq in found.items()}


def grep(db, patterns):
    """Every read of the sample that holds one of the patterns, in database order.

    sapphyre_tools' SeedScanner hashes each read's k-mers against the patterns, about 6x faster than ripgrep
    with tens of thousands of them; without it ripgrep, else grep -F.
    """
    if SeedScanner is not None and patterns:
        scanner, out = SeedScanner(patterns, len(patterns[0])), []
        for b in batches(db):
            out += scanner.scan(db.get_bytes(f"ntbatch:{b}"))
        return [x.decode() for x in out]
    with NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write("\n".join(patterns) + "\n")
        name = fh.name
    if shutil.which("rg"):
        cmd = ["rg", "-F", "--no-config", "-N", "--color", "never", "-j1", "-f", name, "-"]
    else:
        cmd = ["grep", "-F", "-f", name]
    try:
        p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, env={**os.environ, "LC_ALL": "C"})
        out = []
        reader = threading.Thread(target=lambda: out.append(p.stdout.read()))
        reader.start()
        for b in batches(db):
            p.stdin.write(db.get_bytes(f"ntbatch:{b}").upper())
        p.stdin.close()
        reader.join()
        p.wait()
    finally:
        os.unlink(name)
    return [x.decode() for x in out[0].split(b"\n") if x and not x.startswith(b">")]


def inside(read, index):
    """Both end k-mers on the row, the read's length apart: nothing of the read is left over."""
    a, b = index.get(read[:K]), index.get(read[-K:])
    return a is not None and b is not None and b - a == len(read) - K


def first_pass(seq, reads):
    """Overhangs per growing edge, held outward, and whole introns, from the reads behind one row.

    An exit inside the row is kept only where its reads are EXIT_SHARE or more of the reads there, counting
    the reads that run on along the row across the same boundary.
    """
    if flank_first_pass is not None:
        edges, whole = flank_first_pass(seq, reads, K, MIN_PIECE, TAIL_MATCH, EXIT_SHARE)
        return dict(edges), dict(whole)
    index = row_index(seq)
    edges, whole = defaultdict(list), defaultdict(list)
    across = np.zeros(len(seq) + 1, dtype=np.int64)  # difference array: reads running on from p to p + 1
    for read in reads:
        for r in (read, rc(read)):
            if inside(r, index):
                a = index[r[:K]]
                across[a] += 1
                across[a + len(r) - 1] -= 1
                break
        else:
            fw, bw = place(read, index), place(rc(read), index)
            if bw.count(-1) < fw.count(-1):
                read, pos = rc(read), bw
            else:
                pos = fw
            if pos.count(-1) == len(pos):
                continue
            for i in range(len(pos) - 1):
                if pos[i] >= 0 and pos[i + 1] == pos[i] + 1:
                    across[pos[i]] += 1
                    across[pos[i] + 1] -= 1
            _exits(seq, read, pos, edges, whole)
    across = np.cumsum(across)

    def enough(leaving, p):
        return leaving >= EXIT_SHARE * (leaving + across[p])

    edges = {k: v for k, v in edges.items()
             if k[0] in ("left", "right") or enough(len(v), k[1] if k[0] == "out" else k[1] - 1)}
    whole = {p: v for p, v in whole.items() if enough(len(v), p)}
    return edges, whole


def fit_junction(piece, seq, p, q):
    """The intron that, written after row base p, gives back the read: the read holds seq[..p] + piece + seq[q..],
    the row is written as seq[..p] + intron + seq[p + 1..]. Junction bases both exons share move q: with q <= p the
    read holds seq[q..p] again after the piece; with q > p + 1 the row holds bases the read lacks, removed from the
    piece's end when it ends with them. None when it does not."""
    if q == p + 1:
        return piece
    if q <= p:
        return piece + seq[q:p + 1]
    extra = seq[p + 1:q]
    if len(piece) > len(extra) and piece.endswith(extra):
        return piece[:len(piece) - len(extra)]
    return None


def _exits(seq, read, pos, edges, whole):
    """Record where one placed read leaves the row."""
    for a, b in uncovered(pos):
        if b - a < MIN_PIECE:
            continue
        piece = read[a:b]
        if a == 0 and b < len(read):
            first = pos[b]
            if first <= 3:
                edges[("left", 0)].append(rc(piece))
            elif not mismatch_tail(piece[::-1], seq[:first][::-1]):
                edges[("in", first)].append(rc(piece))
        elif b == len(read) and a > 0:
            last = pos[a - 1]
            if last >= len(seq) - 4:
                edges[("right", 0)].append(piece)
            elif not mismatch_tail(piece, seq[last + 1:]):
                edges[("out", last)].append(piece)
        elif 0 < a and b < len(read) and 0 <= pos[b] - pos[a - 1] <= 3:
            fit = fit_junction(piece, seq, pos[a - 1], pos[b])
            if fit is not None and len(fit) >= MIN_PIECE:
                whole[pos[a - 1]].append(fit)


def anchor(seq, key):
    """The row side of an edge, held outward so every edge grows by appending."""
    side, p = key
    if side == "right":
        return seq
    if side == "left":
        return rc(seq)
    if side == "out":
        return seq[:p + 1]
    return rc(seq[p:])


def grow(db, seqs, ends, rounds):
    """Extend every edge of a sample over all its reads, one read pass per round for all genes.

    ends maps (gene, side, position) to the outward growth so far.
    """
    if flank_grow is not None:
        # all rounds in sapphyre_tools; blobs are read from the database one at a time, each round
        keys, genes = list(ends), list(seqs)
        row_of = {g: i for i, g in enumerate(genes)}
        sides = [anchor(seqs[k[0]], k[1:]) for k in keys]
        names = batches(db)
        grown = flank_grow([seqs[g] for g in genes], [row_of[k[0]] for k in keys], [a + ends[k] for a, k in zip(sides, keys)],
                           [len(a) for a in sides], [k[1] in ("in", "out") for k in keys], rounds,
                           lambda i: db.get_bytes(f"ntbatch:{names[i]}"), len(names),
                           SEED, K, MAX_HITS, READ_AGREE, DEPTH, AGREE, MAX_GROW, JUMP, JUMP_FLOOR)
        return dict(zip(keys, grown))
    hold = {k: anchor(seqs[k[0]], k[1:]) + g for k, g in ends.items()}
    base = {k: len(anchor(seqs[k[0]], k[1:])) for k in ends}
    row_kmers = {g: set(row_index(s)) | set(row_index(rc(s))) for g, s in seqs.items()}
    live = set(ends)
    first_hits = {}
    for _ in range(rounds):
        # seeds from the outer bases only, so reads lying wholly inside the row do not match
        owner, seeds = Counter(), {}
        for k in live:
            s = hold[k]
            for back in (SEED, SEED + 10):
                q = s[-back:len(s) - back + SEED]
                if len(q) == SEED and set(q) <= set("ACGT"):
                    owner[q] += 1
                    seeds[q] = (k, len(s) - back)
        seeds = {q: v for q, v in seeds.items() if owner[q] == 1}
        if not seeds:
            break
        hits = defaultdict(dict)
        if SeedHits is not None:
            # each read holding a seed, as the strand that holds it and the seed's offset on it
            order = list(seeds)
            finder = SeedHits(order, SEED)
            for b in batches(db):
                for strand, n, i in finder.scan(db.get_bytes(f"ntbatch:{b}")):
                    k, j = seeds[order[n]]
                    hits[k][strand.decode()] = j - i
        else:
            for read in grep(db, list(seeds) + [rc(q) for q in seeds]):
                for strand in (read, rc(read)):
                    found = next(((i, seeds[strand[i:i + SEED]]) for i in range(len(strand) - SEED + 1)
                                  if strand[i:i + SEED] in seeds), None)
                    if found is not None:
                        i, (k, j) = found
                        hits[k][strand] = j - i
                        break
        for k in list(live):
            if len(hits[k]) > MAX_HITS:
                live.discard(k)
                continue
            # a jump in reads at the edge, past both the ratio and the floor, is growth into a repeat
            if k not in first_hits:
                first_hits[k] = len(hits[k])
            elif JUMP and len(hits[k]) > max(JUMP * first_hits[k], first_hits[k] + JUMP_FLOOR):
                live.discard(k)
                continue
            s, over = hold[k], []
            if flank_overlap_tails is not None:
                over = flank_overlap_tails(s, list(hits[k]), list(hits[k].values()), READ_AGREE)
            else:
                for r, start in hits[k].items():
                    tail = r[len(s) - start:]
                    if not tail:
                        continue
                    lap = [(x, y) for x, y in zip(s[max(0, start):], r[max(0, -start):]) if x in "ACGT" and y in "ACGT"]
                    if lap and sum(x == y for x, y in lap) / len(lap) >= READ_AGREE:
                        over.append(tail)
            new = extend(over, follow=k[1] in ("in", "out"))
            # growth that runs back into the row has crossed the intron, or a repeat: keep what came before.
            # The k-mer may start in bases earlier rounds grew, so their last K - 1 are checked with these.
            old = len(s) - max(base[k], len(s) - (K - 1))
            both = s[len(s) - old:] + new
            cut = next((i for i in range(len(both) - K + 1) if both[i:i + K] in row_kmers[k[0]]), None)
            if cut is not None and cut < old:
                hold[k] = s[:len(s) - old + cut]
                live.discard(k)
                continue
            if cut is not None:
                new = new[:cut - old]
            if not new:
                live.discard(k)
                continue
            hold[k] = s + new
            if cut is not None or len(hold[k]) - base[k] >= MAX_GROW:
                live.discard(k)
    return {k: hold[k][base[k]:] for k in ends}


def join(out_piece, in_piece):
    """One intron from its two sides, placed on their most common shared k-mer diagonal.

    A side often runs the whole intron, offset from the other by junction bases both exons share, so the
    sides join where they overlap by JOIN bases or more at JOIN_ID identity. The intron runs from the 5' side's
    start to the 3' side's end, where their exons are; the 5' side's bases are kept where they differ.
    """
    at = {}
    for i in range(len(in_piece) - K + 1):
        at.setdefault(in_piece[i:i + K], i)
    diagonals = Counter(at[out_piece[i:i + K]] - i for i in range(len(out_piece) - K + 1) if out_piece[i:i + K] in at)
    if not diagonals:
        return None
    shift = diagonals.most_common(1)[0][0]  # out_piece[i] sits on in_piece[i + shift]
    lo, hi = max(0, -shift), min(len(out_piece), len(in_piece) - shift)
    if hi - lo < JOIN or sum(out_piece[i] == in_piece[i + shift] for i in range(lo, hi)) < JOIN_ID * (hi - lo):
        return None
    return out_piece[:max(0, len(in_piece) - shift)] + in_piece[max(0, len(out_piece) + shift):]


def sample_first(job):
    """First pass of one sample: per gene, its row, the row's merge columns, edge starts and whole introns."""
    sample, db_path, genes, introns = job
    db = wrap_rocks.RocksDB(db_path, read_only=True)
    reads = fetch(db, set().union(*(n for _, n in genes.values())) if genes else set())
    out = {}
    for gene, (row, nodes) in genes.items():
        cols = [i for i, c in enumerate(row) if c != "-"]
        seq = "".join(row[i] for i in cols).upper()
        edges, whole = first_pass(seq, [reads[n] for n in nodes if n in reads])
        if not introns:
            edges = {k: v for k, v in edges.items() if k[0] in ("left", "right")}
            whole = {}
        start = {k: extend(v, follow=k[0] in ("in", "out")) for k, v in edges.items()}
        whole = {p: extend(v, follow=True) for p, v in whole.items()}
        out[gene] = (seq, cols, {k: v for k, v in start.items() if len(v) >= MIN_PIECE},
                     {p: v for p, v in whole.items() if len(v) >= MIN_PIECE})
    return sample, out


def boundary_columns(cols, start, whole):
    """Merge column of each intron boundary a sample holds: the last exon column before the intron."""
    found = [cols[p] for (side, p) in start if side == "out"] + [cols[p] - 1 for (side, p) in start if side == "in"]
    return found + [cols[p] for p in whole]


def shared_boundaries(first):
    """Per gene, column ranges of intron boundaries that two or more samples hold."""
    held = defaultdict(lambda: defaultdict(set))
    for sample, genes in first.items():
        for gene, (_, cols, start, whole) in genes.items():
            for c in boundary_columns(cols, start, whole):
                held[gene][c].add(sample)
    out = {}
    for gene, per in held.items():
        ranges = []
        for c in sorted(per):
            if ranges and c - ranges[-1][1] <= SNAP:
                ranges[-1][1] = c
                ranges[-1][2].update(per[c])
            else:
                ranges.append([c, c, set(per[c])])
        out[gene] = [(lo, hi) for lo, hi, who in ranges if len(who) >= 2]
    return out


def propagate(seq, cols, start, whole, ranges, outer):
    """Seed both row ends, and both sides of every shared boundary the row spans, that the sample lacks.

    A boundary needs a crossing read in the first pass, and reads merge or the outlier steps dropped
    never offer one. Seeded from the sample's own exon end, the edge grows over all its reads.
    A row end counts only where the row reaches the gene's outer coding column across the folder: a row
    that stops inside the coding region stops where coverage ends, and what lies past it is coding
    sequence other rows hold in their coding columns, not flank.
    """
    start = dict(start)
    lo, hi = outer
    for side, at_end in (("left", cols[0] - lo <= SNAP), ("right", hi - cols[-1] <= SNAP)):
        if at_end:
            start.setdefault((side, 0), "")
        else:
            start.pop((side, 0), None)
    mine = boundary_columns(cols, start, whole)
    for lo, hi in ranges:
        if any(lo - SNAP <= c <= hi + SNAP for c in mine):
            continue
        p = bisect_right(cols, hi) - 1
        if SEED <= p + 1 < len(cols) and cols[p] >= lo - SNAP:
            start[("out", p)] = ""
        q = bisect_left(cols, lo + 1)
        if 0 < q <= len(cols) - SEED and cols[q] <= hi + 1 + SNAP:
            start[("in", q)] = ""
    return start


def sample_pieces(job):
    """Grow one sample's edges and assemble its flanks and introns, in forward orientation and merge columns."""
    sample, db_path, genes, rounds = job
    db = wrap_rocks.RocksDB(db_path, read_only=True)
    out, counts = {}, Counter()
    seqs = {g: v[0] for g, v in genes.items()}
    start = {(g,) + k: s for g, v in genes.items() for k, s in v[2].items()}
    seeded = {k for k, s in start.items() if not s}
    grown_all = grow(db, seqs, start, rounds) if rounds else start
    per_gene = defaultdict(dict)
    for (gene, side, p), g in grown_all.items():
        per_gene[gene][(side, p)] = g
    for gene, (seq, cols, _, whole) in genes.items():
        grown = per_gene.get(gene, {})
        origin = {k: "seeded" if (gene,) + k in seeded else "first" for k in grown}
        pieces = {"left": rc(grown.get(("left", 0), "")), "right": grown.get(("right", 0), ""), "introns": [],
                  "origin": {"left": origin.get(("left", 0), ""), "right": origin.get(("right", 0), "")},
                  "anchor": {"left": seq[:ANCHOR], "right": seq[-ANCHOR:]}}
        sides = defaultdict(dict)
        side_origin = defaultdict(dict)
        # the sample's own exon bases on each side of the intron: last bases before it, first bases after it
        side_anchor = defaultdict(dict)
        for (side, p), g in grown.items():
            if side == "out" and g:
                sides[cols[p]]["5"] = g
                side_origin[cols[p]]["5"] = origin[(side, p)]
                side_anchor[cols[p]]["5"] = (seq[max(0, p + 1 - ANCHOR):p + 1], seq[p + 1:p + 1 + ANCHOR])
            elif side == "in" and g:
                sides[cols[p] - 1]["3"] = rc(g)
                side_origin[cols[p] - 1]["3"] = origin[(side, p)]
                side_anchor[cols[p] - 1]["3"] = (seq[max(0, p - ANCHOR):p], seq[p:p + ANCHOR])
        for p, full in whole.items():
            sides[cols[p]]["full"] = full
            side_origin[cols[p]]["full"] = "read"
            side_anchor[cols[p]]["full"] = (seq[max(0, p + 1 - ANCHOR):p + 1], seq[p + 1:p + 1 + ANCHOR])
        # pair each 5' side with the nearest 3' side; shared junction bases can put the 3' side a few columns first
        fives = sorted(c for c, v in sides.items() if "5" in v)
        for c in fives:
            near = [d for d, v in sides.items() if "3" in v and abs(d - c) <= SNAP]
            if near and "full" not in sides[c]:
                d = min(near, key=lambda d: (abs(d - c), d))
                joined = join(sides[c]["5"], sides[d]["3"])
                p5 = bisect_left(cols, c)
                if joined:
                    # the 5' side follows row base p5, the 3' side precedes the one at column d + 1
                    joined = fit_junction(joined, seq, p5, bisect_left(cols, d + 1))
                if joined and len(joined) >= MIN_PIECE:
                    both = {side_origin[c]["5"], side_origin[d]["3"]}
                    # the intron is written after row base p5, so the row bases after p5 follow it
                    side_anchor[c]["full"] = (side_anchor[c]["5"][0], seq[p5 + 1:p5 + 1 + ANCHOR])
                    sides[c] = {"full": joined}
                    side_origin[c]["full"] = "+".join(sorted(both))
                    if d != c:
                        sides[d].pop("3", None)
        for c, v in sides.items():
            if "full" in v:
                pieces["introns"].append((c, "full", v["full"], side_origin[c]["full"], side_anchor[c]["full"]))
            else:
                if SIDE_TRIM:
                    # the open end of a side is where its last reads thin out: drop SIDE_TRIM bases there
                    v = {kind: (x[:-SIDE_TRIM] if kind == "5" else x[SIDE_TRIM:]) for kind, x in v.items() if kind in ("5", "3")}
                    v = {kind: x for kind, x in v.items() if len(x) >= MIN_PIECE}
                pieces["introns"] += [(c, kind, v[kind], side_origin[c][kind], side_anchor[c][kind])
                                      for kind in ("5", "3") if kind in v]
        counts["flank"] += len(pieces["left"]) + len(pieces["right"])
        counts["intron"] += sum(len(x) for _, _, x, *_ in pieces["introns"])
        out[gene] = pieces
    return sample, out, counts


def align(seqs):
    """FAMSA alignment of one block, without refinement, so every run aligns a block the same way."""
    if len(seqs) == 1:
        return dict(seqs)
    return {h: a.upper() for h, a in famsa_align(list(seqs.items()), refine=False)}


def anchored(seqs, marks):
    """Align pieces carrying exon anchors, then remove the anchor bases and the columns left empty.

    marks gives, per sequence, how many leading and trailing bases are anchor. Exon bases agree across
    samples, so they pin a partial 5' side to the intron's start and a 3' side to its end.
    """
    al = align(seqs)
    rows = {}
    for h, a in al.items():
        lead, trail = marks[h]
        at = [i for i, x in enumerate(a) if x != "-"]
        drop = set(at[:lead]) | set(at[len(at) - trail:] if trail else [])
        rows[h] = "".join("-" if i in drop else x for i, x in enumerate(a))
    return drop_empty(rows)


def strip_anchors(al, marks):
    """Remove each row's anchor bases (marks: leading and trailing anchor counts) and the columns left empty."""
    rows = {}
    for h, a in al.items():
        lead, trail = marks[h]
        at = [i for i, x in enumerate(a) if x != "-"]
        drop = set(at[:lead]) | set(at[len(at) - trail:] if trail else [])
        rows[h] = "".join("-" if i in drop else x for i, x in enumerate(a))
    return drop_empty(rows)


def mafft_add(block, new, marks):
    """Add unjoined sides to an aligned block in one MAFFT --add run (L-INS-i), so they align with each other as
    well as with the block. Rows of both carry their exon anchors, which keep a 5' side at the intron's start and a
    3' side at its end; marks gives every row's anchor counts, removed afterwards."""
    names = list(block) + list(new)
    ids = {f"s{i}": h for i, h in enumerate(names)}
    back = {h: i for i, h in ids.items()}
    with NamedTemporaryFile("w", suffix=".fa", delete=False) as old_fh, NamedTemporaryFile("w", suffix=".fa", delete=False) as new_fh:
        old_fh.writelines(f">{back[h]}\n{block[h]}\n" for h in block)
        new_fh.writelines(f">{back[h]}\n{new[h].replace('-', '')}\n" for h in new)
    try:
        if len(block) == 1:
            # a one-row block is not an alignment to add to: align everything at once instead
            with open(old_fh.name, "a") as fh:
                fh.write(open(new_fh.name).read())
            cmd = ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "1", "--preservecase", "--quiet", old_fh.name]
        else:
            cmd = ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "1", "--preservecase", "--quiet",
                   "--add", new_fh.name, old_fh.name]
        out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    finally:
        os.unlink(old_fh.name)
        os.unlink(new_fh.name)
    al = {ids[h]: s.upper() for h, s in parse_fasta_text(out)}
    return strip_anchors(al, marks)


def parse_fasta_text(text):
    h, parts = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if h is not None:
                yield h, "".join(parts)
            h, parts = line[1:].strip(), []
        elif h is not None:
            parts.append(line.strip())
    if h is not None:
        yield h, "".join(parts)


def placed_groups(block, groups):
    """Add unjoined sides to an aligned block one group at a time: each kind's sides are already aligned among
    themselves (groups maps kind to {key: aligned row}); the group's consensus is placed as placed() places a side,
    so members keep their shared columns, and a group's bases between block columns share columns of their own."""
    names = list(block)
    rows = np.array([list(block[h]) for h in names])
    held = rows != "-"
    cons = np.array([Counter(c[c != "-"]).most_common(1)[0][0] for c in rows.T])
    occupied = held.mean(0)
    width = len(cons)
    out, extra = {}, defaultdict(list)  # extra[k]: columns inserted before block column k, each {key: base}
    for kind, msa in groups.items():
        keys = list(msa)
        g = np.array([list(msa[k]) for k in keys])
        gcons = np.array([Counter(c[c != "-"]).most_common(1)[0][0] for c in g.T])
        if kind == "5":
            cols, _ = side_path(gcons, cons, occupied)
        else:
            rev, _ = side_path(gcons[::-1], cons[::-1], occupied[::-1])
            cols = [None if c is None else width - 1 - c for c in rev[::-1]]
        rows_k = {k: ["-"] * width for k in keys}
        prev = -1
        for gi, c in enumerate(cols):
            if c is None:
                extra[prev + 1].append({k: msa[k][gi] for k in keys})
            else:
                for k in keys:
                    if msa[k][gi] != "-":
                        rows_k[k][c] = msa[k][gi]
                prev = c
        out.update(rows_k)
    result = {}
    for h in names + list(out):
        base = list(block[h]) if h in block else out[h]
        parts, at = [], 0
        for k in sorted(extra):
            parts.append("".join(base[at:k]))
            at = k
            parts.extend(col.get(h, "-") for col in extra[k])
        parts.append("".join(base[at:]))
        result[h] = "".join(parts)
    return result


def side_groups(seqs, marks, sides):
    """Each kind's unjoined sides aligned among themselves with their exon anchors, anchors then removed."""
    groups = {}
    for kind in ("5", "3"):
        keys = [k for k in sides if sides[k][0] == kind]
        if keys:
            groups[kind] = anchored({k: seqs[k] for k in keys}, {k: marks[k] for k in keys})
    return groups


def drop_empty(rows):
    """Remove the columns no row holds."""
    width = len(next(iter(rows.values())))
    keep = [i for i in range(width) if any(r[i] != "-" for r in rows.values())]
    return {h: "".join(r[i] for i in keep) for h, r in rows.items()}


def side_path(x, cons, occupied):
    """Anchored alignment of one 5' side to a block's column consensus: both start at the block's first column,
    the side is used to its end, and the block's far end is free. Skipping a column costs GAP times the share
    of rows holding it. Returns the column of each base, None for bases between columns, and the score.
    """
    n, m = len(x), len(cons)
    skip = np.concatenate(([0.0], np.cumsum(-GAP * occupied)))  # cost of skipping columns 0..j-1
    H = np.empty((n + 1, m + 1))
    H[0] = -skip
    for i in range(1, n + 1):
        row = np.full(m + 1, H[i - 1, 0] + GAP)
        row[1:] = np.maximum(H[i - 1, :-1] + np.where(cons == x[i - 1], MATCH, MISMATCH), H[i - 1, 1:] + GAP)
        H[i] = np.maximum.accumulate(row + skip) - skip
    i, j = n, int(np.argmax(H[n]))
    score, cols = H[n, j], [None] * n
    while i > 0:
        if j > 0 and np.isclose(H[i, j], H[i - 1, j - 1] + (MATCH if cons[j - 1] == x[i - 1] else MISMATCH)):
            cols[i - 1] = j - 1
            i, j = i - 1, j - 1
        elif np.isclose(H[i, j], H[i - 1, j] + GAP):
            i -= 1
        else:
            j -= 1
    return cols, score


def placed(block, sides):
    """Add unjoined intron sides to an aligned block of whole introns, each anchored at its own exon end.

    sides maps a key to (kind, bases). A 5' side starts at the block's first column, a 3' side ends at its
    last. Bases a side holds between block columns get columns of their own.
    """
    names = list(block)
    rows = np.array([list(block[h]) for h in names])
    held = rows != "-"
    cons = np.array([Counter(c[c != "-"]).most_common(1)[0][0] for c in rows.T])
    occupied = held.mean(0)
    width = len(cons)
    out, extra = {}, defaultdict(dict)  # extra[gap before column k][key] = bases there
    for key, (kind, x) in sides.items():
        if kind == "5":
            cols, _ = side_path(np.array(list(x)), cons, occupied)
        else:
            back, _ = side_path(np.array(list(x[::-1])), cons[::-1], occupied[::-1])
            cols = [None if c is None else width - 1 - c for c in back[::-1]]
        row, prev = ["-"] * width, -1
        for b, c in zip(x, cols):
            if c is None:
                extra[prev + 1][key] = extra[prev + 1].get(key, "") + b
            else:
                row[c], prev = b, c
        out[key] = row
    # each side's own between-column bases, before column k, k = width meaning after the last
    order = [(k, key) for k in sorted(extra) for key in extra[k]]
    result = {}
    for h in names + list(out):
        base = list(block[h]) if h in block else out[h]
        parts, at = [], 0
        for k, key in order:
            parts.append("".join(base[at:k]))
            at = k
            parts.append(extra[k][key] if h == key else "-" * len(extra[k][key]))
        parts.append("".join(base[at:]))
        result[h] = "".join(parts)
    return result


def scaffold(sides):
    """A stand-in whole intron for a block that has none: one sample's 5' side joined to another's 3' side.

    Of the joins among the longest sides, the one holding most of the block's sides wins, then the longest.
    """
    by_kind = {kind: sorted((x for k, x in sides.values() if k == kind), key=len, reverse=True)[:SCAFFOLD_TRIES]
               for kind in ("5", "3")}
    held = [kmers for kmers in (frozenset(x[i:i + K] for i in range(len(x) - K + 1)) for _, x in sides.values()) if kmers]
    best, best_key = None, None
    for a in by_kind["5"]:
        for b in by_kind["3"]:
            joined = join(a, b)
            if not joined:
                continue
            own = {joined[i:i + K] for i in range(len(joined) - K + 1)}
            key = (sum(len(h & own) >= len(h) / 2 for h in held), len(joined))
            if best_key is None or key > best_key:
                best, best_key = joined, key
    return best


def panel(gene_pieces, groups):
    """crosscontam's shared k-mer panel, built from the pieces of every input folder at one gene."""
    held = defaultdict(lambda: defaultdict(list))
    for folder, per in gene_pieces.items():
        for sample, p in per.items():
            for s in [p["left"], p["right"]] + [x for _, _, x, *_ in p["introns"]]:
                _, values = cc._kmer_windows(cc._base_codes(s))
                if len(values):
                    held[groups[folder]][sample].append(values)
    if len(held) < 2:
        return None
    order = sorted(held)
    tables = []
    for g in order:
        per_lib = [np.unique(np.concatenate(v)) for v in held[g].values()]
        tables.append(np.unique(np.concatenate(per_lib), return_counts=True))
    values, seen_in = np.unique(np.concatenate([t[0] for t in tables]), return_counts=True)
    shared = values[seen_in >= 2]
    if not len(shared):
        return None
    holders = np.zeros((len(shared), len(order)), dtype=float)
    for i, (kmers, counts) in enumerate(tables):
        pos = np.searchsorted(kmers, shared).clip(max=len(kmers) - 1)
        hit = kmers[pos] == shared
        holders[hit, i] = counts[pos[hit]]
    return order, shared, holders


def screen(block, own, pan, group_size):
    """Cut foreign blocks from each row of one aligned block; drop a row that is mostly foreign."""
    if pan is None or not block:
        return block, []
    names = list(block)
    rows = np.array([cc._base_codes(block[n]) for n in names])
    counts = np.stack([(rows == b).sum(0) for b in range(4)])
    out, log = dict(block), []
    for n, row in zip(names, rows):
        found = list(cc._foreign_blocks(row, own, pan, group_size, counts))
        if not found:
            continue
        residues = row < 4
        inside = np.zeros(len(row), dtype=bool)
        for a, b, _ in found:
            inside[a:b + 1] = True
        whole = (residues & inside).sum() >= cc.OUTLIER_COVERAGE * residues.sum()
        if whole:
            out.pop(n)
        else:
            s = bytearray(block[n].encode())
            for a, b, _ in found:
                s[a:b + 1] = b"-" * (b - a + 1)
            out[n] = s.decode()
        log += [(n, a, b, donor, int(residues[a:b + 1].sum()), "drop" if whole else "cut") for a, b, donor in found]
    return out, log


def trim(block, threshold=TRIM_ID):
    """Drop intron columns whose identity, averaged over TRIM_WINDOW columns, falls below threshold.

    Identity is the share of rows holding a base that match the column's most common base; columns held
    by fewer than two rows are left out of the mean. Rows left empty are dropped.
    """
    names = list(block)
    rows = np.array([cc._base_codes(block[n]) for n in names])
    held = (rows < 4).sum(0)
    top = np.stack([(rows == b).sum(0) for b in range(4)]).max(0)
    ok = held >= 2
    ident = np.where(ok, top / np.maximum(held, 1), 0.0)
    pad = (TRIM_WINDOW // 2, TRIM_WINDOW - 1 - TRIM_WINDOW // 2)
    box = np.ones(TRIM_WINDOW)
    total = np.convolve(np.pad(ident, pad), box, "valid")
    n = np.convolve(np.pad(ok.astype(float), pad), box, "valid")
    keep = np.flatnonzero((n == 0) | (total >= threshold * n))
    out = {h: "".join(block[h][i] for i in keep) for h in names}
    return {h: s for h, s in out.items() if s.strip("-")}, len(rows[0]) - len(keep)


def fit_block(kind, x, S, p, ps):
    """A sample's intron piece written after row base ps, its block's column, not after p, its own junction.
    The row is written as S[..ps] + piece + S[ps + 1..]. Where the piece's attached end shares the bases between with
    the exon, the piece slides over them and no base changes column; otherwise it is written as it was. Returns the
    piece and what was done."""
    m = ps - p
    if m == 0:
        return x, "at column"
    if m > 0:
        between = S[p + 1:ps + 1]  # in the row before the block, but after the intron in the genome
        if kind in ("full", "5") and x[:m] == between:
            return (x[m:] + between if kind == "full" else x[m:]), "slid"
        return x, "left"
    k = -m
    between = S[ps + 1:p + 1]  # in the row after the block, but before the intron in the genome
    if kind in ("full", "3") and x[-k:] == between:
        return (between + x[:-k] if kind == "full" else x[:-k]), "slid"
    return x, "left"


def clusters(keys):
    """Boundary columns within SNAP of each other, as (insert after column, members)."""
    out = []
    for c in sorted(keys):
        if out and c - out[-1][-1] <= SNAP:
            out[-1].append(c)
        else:
            out.append([c])
    return [(int(np.median(g)), set(g)) for g in out]


def gene_job(job):
    """Align, screen and write one gene in every input folder."""
    gene_file, folders, gene_pieces, groups, group_size, out_root, compress, trimming = job
    pan = panel(gene_pieces, groups)
    layout, foreign, kept, trimmed = [], [], [], 0
    fit = Counter()
    for folder in folders:
        per = gene_pieces.get(folder)
        path = os.path.join(folder, "merge", "nt", gene_file)
        if not per or not os.path.exists(path):
            continue
        records = list(parse_fasta(path))
        sample_of = {h: h.split("|")[2] for h, _ in records if "|" in h and not h.endswith(".")}
        # each sample's bases and their columns, for fitting pieces to their block's column
        rowcols = {}
        for i, (h, r) in enumerate(records):
            if h in sample_of:
                cs = [j for j, ch in enumerate(r) if ch != "-"]
                rowcols[sample_of[h]] = (i, cs, "".join(r[j] for j in cs).upper())
        blocks = []  # (insert after column, name, {sample: aligned})
        sides_only = set()  # intron blocks with no whole intron
        origin = {}  # (block, sample) -> where the piece came from
        for side, at in (("left", -1), ("right", None)):
            have = [s for s, p in per.items() if len(p[side]) >= MIN_PIECE]
            if len(have) >= MIN_ROWS:
                if side == "left":
                    seqs = {s: per[s]["left"] + per[s]["anchor"]["left"] for s in have}
                    marks = {s: (0, len(per[s]["anchor"]["left"])) for s in have}
                else:
                    seqs = {s: per[s]["anchor"]["right"] + per[s]["right"] for s in have}
                    marks = {s: (len(per[s]["anchor"]["right"]), 0) for s in have}
                blocks.append((at, side, anchored(seqs, marks)))
                origin.update({(side, s): per[s]["origin"][side] for s in have})
        found = defaultdict(dict)
        for s, p in per.items():
            for c, kind, x, how, anchor in p["introns"]:
                found[c][s] = found[c].get(s, []) + [(kind, x, how, anchor)]
        # one block per intron: whole introns and the 5' and 3' sides of other samples aligned together,
        # which on Chrysis A6 introns kept 97.5% of true residue pairs against 89.4% for split halves
        for at, members in clusters(found):
            if BLOCK_COLUMN == "fewest":
                at = fewest_column(found, members, rowcols, at)
            elif BLOCK_COLUMN == "ranges":
                at = range_column(found, members, rowcols, at)
            pieces_here = defaultdict(dict)
            for c in members:
                for s, items in found[c].items():
                    for kind, x, how, anchor in items:
                        if len(x) >= MIN_PIECE and len(x) > len(pieces_here[s].get(kind, ("",))[0]):
                            pieces_here[s][kind] = (x, how, anchor, c)
            for s, v in pieces_here.items():
                for kind, (x, how, anchor, c) in list(v.items()):
                    if BLOCK_FIT != "none" and s in rowcols:
                        _, cs, S = rowcols[s]
                        p = bisect_left(cs, c) if kind != "3" else bisect_left(cs, c + 1) - 1
                        ps = bisect_right(cs, at) - 1
                        x2, done = fit_block(kind, x, S, p, ps)
                        fit[(kind, done)] += 1
                        if done == "slid" and len(x2) >= MIN_PIECE:
                            # the exon bases either side of where the piece is now written
                            anchor = (S[max(0, ps + 1 - ANCHOR):ps + 1], S[ps + 1:ps + 1 + ANCHOR])
                            x = x2
                    v[kind] = (x, how, anchor)
            seqs, marks = {}, {}
            for s, v in pieces_here.items():
                if "full" in v:
                    x, how, (tail, head) = v["full"]
                    seqs[s], marks[s] = tail + x + head, (len(tail), len(head))
                    origin[(f"intron{at}", s)] = how
                    continue
                for kind, (x, _, (tail, head)) in v.items():
                    key = f"{s}|{kind}"
                    if kind == "5":
                        seqs[key], marks[key] = tail + x, (len(tail), 0)
                    else:
                        seqs[key], marks[key] = x + head, (0, len(head))
                origin[(f"intron{at}", s)] = "+".join(f"{kind}:{how}" for kind, (_, how, _) in sorted(v.items()))
            if len({k.split("|")[0] for k in seqs}) < MIN_ROWS:
                continue
            whole = {k: v for k, v in seqs.items() if "|" not in k}
            if not whole:
                sides_only.add(f"intron{at}")
            sides = {k: (k.split("|")[1], v[marks[k][0]:len(v) - marks[k][1]]) for k, v in seqs.items() if "|" in k}
            ref = scaffold(sides) if sides and not whole else None
            if whole and sides:
                if SIDE_ALIGN == "add":
                    al = mafft_add(align(whole), {k: seqs[k] for k in sides}, marks)
                elif SIDE_ALIGN == "group":
                    al = placed_groups(anchored(whole, {k: marks[k] for k in whole}), side_groups(seqs, marks, sides))
                else:
                    # unjoined sides placed on the whole introns, not aligned among themselves
                    al = placed(anchored(whole, {k: marks[k] for k in whole}), sides)
            elif ref:
                # no whole intron: sides placed on a join of two samples' sides, which is then dropped
                if SIDE_ALIGN == "add":
                    tail = Counter(seqs[k][:marks[k][0]] for k in sides if sides[k][0] == "5").most_common(1)[0][0]
                    head = Counter(seqs[k][len(seqs[k]) - marks[k][1]:] for k in sides if sides[k][0] == "3").most_common(1)[0][0]
                    al = mafft_add({"": tail + ref + head}, {k: seqs[k] for k in sides}, {**marks, "": (len(tail), len(head))})
                elif SIDE_ALIGN == "group":
                    al = placed_groups({"": ref}, side_groups(seqs, marks, sides))
                else:
                    al = placed({"": ref}, sides)
                del al[""]
                al = drop_empty(al)
            else:
                halves = [{k: v for k, v in seqs.items() if k.endswith(end)} for end in ("|5", "|3")]
                if all(halves):
                    # nothing ties the two halves of the intron together, so they are aligned apart and laid
                    # out in order: 5' sides against the exon before, 3' sides against the exon after
                    parts = [anchored(h, {k: marks[k] for k in h}) for h in halves]
                    w5, w3 = (len(next(iter(part.values()))) for part in parts)
                    al = {k: row + "-" * w3 for k, row in parts[0].items()}
                    al.update({k: "-" * w5 + row for k, row in parts[1].items()})
                else:
                    al = anchored(seqs, marks)
            # a sample's two unjoined sides share its row: 5' residues first, then 3' where the 5' side has none
            rows_here = {}
            for k, a in al.items():
                s = k.split("|")[0]
                prev = rows_here.get(s)
                rows_here[s] = a if prev is None else "".join(x if x != "-" else y for x, y in zip(prev, a))
            blocks.append((at, f"intron{at}", rows_here))
        if not blocks:
            continue
        screened = []
        for at, name, al in blocks:
            al, log = screen(al, groups[folder], pan, group_size)
            foreign += [(os.path.basename(folder.rstrip("/")), gene_file, name) + x for x in log]
            if trimming and name.startswith("intron") and al:
                al, cut = trim(al, TRIM_ID_SIDES if name in sides_only else TRIM_ID)
                trimmed += cut
            if trimming and al:
                held = np.array([[c != "-" for c in a] for a in al.values()]).sum(0) >= OCCUPANCY * len(sample_of)
                ok = np.flatnonzero(held)
                if name.startswith("intron"):
                    al = {h: "".join(a[i] for i in ok) for h, a in al.items()}
                elif not len(ok):
                    al = {}
                else:
                    # as PHYLUCE's edge trim: a flank keeps everything from its exon out to its last well-held column
                    lo, hi = (ok[0], None) if name == "left" else (0, ok[-1] + 1)
                    al = {h: a[lo:hi] for h, a in al.items()}
                al = {h: a for h, a in al.items() if a.strip("-")}
            if len(al) >= MIN_ROWS and len(next(iter(al.values()))):
                screened.append((at, name, al))
                here = os.path.basename(folder.rstrip("/"))
                kept += [(here, gene_file, name, s, origin.get((name, s), ""), sum(x in "ACGT" for x in a))
                         for s, a in al.items()]
        width = len(records[0][1])
        order = sorted(screened, key=lambda b: b[0] if b[0] is not None else width)
        rows, col, cuts = {h: [] for h, _ in records}, 0, []
        layout_here = []
        prev = 0
        for at, name, al in order:
            stop = width if at is None else at + 1
            for h, s in records:
                rows[h].append(s[prev:stop])
            col += stop - prev
            prev = stop
            w = len(next(iter(al.values())))
            for h, _ in records:
                rows[h].append(al.get(sample_of.get(h), "-" * w))
            layout_here.append((name, col, col + w - 1, len(al)))
            col += w
        for h, s in records:
            rows[h].append(s[prev:])
        dest = os.path.join(out_root, os.path.basename(folder.rstrip("/")), "merge", "nt")
        os.makedirs(dest, exist_ok=True)
        write_fasta(os.path.join(dest, gene_file), [(h, "".join(rows[h])) for h, _ in records], compress)
        layout += [(os.path.basename(folder.rstrip("/")), gene_file) + x for x in layout_here]
    return layout, foreign, kept, trimmed, fit


def slide_range(kind, x, S, p):
    """Row bases a piece can be written after with its sequence kept, from its own junction p: whole introns slide
    either way over bases their ends share with the exon, 5' sides only later, 3' sides only earlier; up to SNAP."""
    right = left = 0
    if kind in ("full", "5"):
        while right < min(SNAP, len(x)) and p + 1 + right < len(S) and x[right] == S[p + 1 + right]:
            right += 1
    if kind in ("full", "3"):
        while left < min(SNAP, len(x)) and p - left >= 0 and x[len(x) - 1 - left] == S[p - left]:
            left += 1
    return p - left, p + right


def range_column(found, members, rowcols, at):
    """The column the most pieces can be written after exactly (slide_range); ties to the fewest row bases between
    junctions and block, then to the nearest the median."""
    spans = []  # per piece: (first, last column it fits, own row junction, the sample's columns)
    for c in members:
        for s, items in found[c].items():
            if s not in rowcols:
                continue
            _, cs, S = rowcols[s]
            for kind, x, *_ in items:
                p = bisect_left(cs, c) if kind != "3" else bisect_left(cs, c + 1) - 1
                r0, r1 = slide_range(kind, x, S, p)
                if r0 < 0:
                    r0 = 0
                lo = cs[r0]
                hi = cs[r1 + 1] - 1 if r1 + 1 < len(cs) else cs[-1] + SNAP
                spans.append((lo, hi, p, cs))
    if not spans:
        return at
    best = None
    for cand in range(min(m for m in members) - SNAP, max(m for m in members) + SNAP + 1):
        fits = sum(lo <= cand <= hi for lo, hi, _, _ in spans)
        cost = sum(abs(bisect_right(cs, cand) - 1 - p) for _, _, p, cs in spans)
        key = (-fits, cost, abs(cand - at), cand)
        if best is None or key < best[0]:
            best = (key, cand)
    return best[1]


def fewest_column(found, members, rowcols, at):
    """The member column that leaves the fewest row bases between the samples' own junctions and the block."""
    best = None
    for cand in sorted(members, key=lambda c: (abs(c - at), c)):
        cost = 0
        for c in members:
            for s, items in found[c].items():
                if s not in rowcols:
                    continue
                cs = rowcols[s][1]
                for kind, *_ in items:
                    p = bisect_left(cs, c) if kind != "3" else bisect_left(cs, c + 1) - 1
                    cost += abs(bisect_right(cs, cand) - 1 - p)
        if best is None or cost < best[0]:
            best = (cost, cand)
    return best[1]


def load_folder(folder, reads_root):
    """Per sample: its read database and, per gene, its merged row and the nodes behind it."""
    name = os.path.basename(folder.rstrip("/"))
    merged = os.path.join(folder, "merge", "nt")
    rows = defaultdict(dict)
    for f in sorted(os.listdir(merged)):
        if ".fa" not in f:
            continue
        for h, s in parse_fasta(os.path.join(merged, f)):
            if "|" in h and not h.endswith("."):
                rows[h.split("|")[2]][f] = s
    nodes = defaultdict(lambda: defaultdict(set))
    blasted = os.path.join(folder, "nt_blasted")
    for f in sorted(os.listdir(blasted)):
        if ".fa" not in f:
            continue
        for h, _ in parse_fasta(os.path.join(blasted, f)):
            p = h.split("|")
            if len(p) > 3 and not h.endswith("."):
                nodes[p[2]][f].update(int(n) for n in p[3].split("&&") if n.isdigit())
    out = {}
    for sample, genes in rows.items():
        for root in (os.path.join(reads_root, name), reads_root):
            db = os.path.join(root, f"{sample}.fa", "sequences", "nt")
            if os.path.isdir(db):
                out[sample] = (db, {g: (r, nodes[sample].get(g, set())) for g, r in genes.items()})
                break
        else:
            print(f"{name}: no read database for {sample}, skipped")
    return out


def settings(occupancy, agree, side_align="place", block_fit="slide", block_column="ranges", jump=3.0, jump_floor=20,
             side_trim=10):
    """Set the occupancy trim, the agreement rule, the side alignment, the block fit and the growth limits, here and
    in each pool worker."""
    global OCCUPANCY, AGREE, SIDE_ALIGN, BLOCK_FIT, BLOCK_COLUMN, JUMP, JUMP_FLOOR, SIDE_TRIM
    OCCUPANCY, AGREE, SIDE_ALIGN, BLOCK_FIT, BLOCK_COLUMN = occupancy, agree, side_align, block_fit, block_column
    JUMP, JUMP_FLOOR, SIDE_TRIM = jump, jump_floor, side_trim


def main(args):
    params = (getattr(args, "occupancy", OCCUPANCY), getattr(args, "agree", AGREE), getattr(args, "side_align", SIDE_ALIGN),
              getattr(args, "block_fit", BLOCK_FIT), getattr(args, "block_column", BLOCK_COLUMN),
              getattr(args, "depth_jump", JUMP), getattr(args, "depth_jump_floor", JUMP_FLOOR), getattr(args, "side_trim", SIDE_TRIM))
    settings(*params)
    folders = [f.rstrip("/") for f in args.INPUT]
    groups = {f: os.path.basename(f) for f in folders}
    jobs, owner, dbs = [], {}, {}
    for f in folders:
        for sample, (db, genes) in load_folder(f, args.reads).items():
            jobs.append((sample, db, genes, not args.no_introns))
            owner[sample], dbs[sample] = f, db
    print(f"Flanks: {len(jobs)} samples in {len(folders)} folders, {args.rounds} rounds, occupancy {OCCUPANCY}, agree {AGREE}, side align {SIDE_ALIGN}, block fit {BLOCK_FIT}, block column {BLOCK_COLUMN}"
          + (f", depth jump {JUMP} floor {JUMP_FLOOR}" if JUMP else "") + (f", side trim {SIDE_TRIM}" if SIDE_TRIM else ""))
    first = defaultdict(dict)
    with Pool(args.processes, initializer=settings, initargs=params) as pool:
        for sample, per in pool.imap_unordered(sample_first, jobs):
            first[owner[sample]][sample] = per
    # samples in name order, not in the order workers finish, so every run aligns and trims the same way
    first = {f: dict(sorted(first[f].items())) for f in folders if f in first}
    # boundaries two or more samples of a folder hold are tried in every sample of that folder
    grow_jobs, seeded = [], 0
    for f in folders:
        shared = shared_boundaries(first[f]) if not args.no_introns else {}
        outer = {}
        for genes in first[f].values():
            for g, (_, cols, _, _) in genes.items():
                lo, hi = outer.get(g, (cols[0], cols[-1]))
                outer[g] = (min(lo, cols[0]), max(hi, cols[-1]))
        for sample, genes in first[f].items():
            ready = {}
            for g, (seq, cols, start, whole) in genes.items():
                more = propagate(seq, cols, start, whole, shared.get(g, []), outer[g])
                seeded += len(more) - len(start)
                ready[g] = (seq, cols, more, whole)
            grow_jobs.append((sample, dbs[sample], ready, args.rounds))
    first.clear()
    print(f"Flanks: {seeded} edges seeded from boundaries or row ends the first pass did not reach")
    pieces = defaultdict(lambda: defaultdict(dict))
    totals = Counter()
    with Pool(args.processes, initializer=settings, initargs=params) as pool:
        for sample, per, counts in pool.imap_unordered(sample_pieces, grow_jobs):
            for gene, p in per.items():
                pieces[gene][owner[sample]][sample] = p
            totals.update(counts)
    print(f"Flanks: {totals['flank']} flank and {totals['intron']} intron bases before alignment and screening")
    group_size = Counter()
    for f in folders:
        group_size[groups[f]] = sum(1 for s in owner if owner[s] == f)
    gene_jobs = [(g, folders, {f: dict(sorted(per[f].items())) for f in folders if f in per}, groups, group_size, args.out,
                  args.compress, not args.no_trim) for g, per in sorted(pieces.items())]
    layout, foreign, kept, trimmed = [], [], [], 0
    with Pool(args.processes, initializer=settings, initargs=params) as pool:
        fits = Counter()
        for lay, fo, pc, cut, ft in pool.imap_unordered(gene_job, gene_jobs, chunksize=2):
            fits.update(ft)
            layout += lay
            foreign += fo
            kept += pc
            trimmed += cut
    # genes with no block are copied as merged, so the output holds every gene
    for f in folders:
        src = os.path.join(f, "merge", "nt")
        dest = os.path.join(args.out, os.path.basename(f), "merge", "nt")
        os.makedirs(dest, exist_ok=True)
        for g in os.listdir(src):
            if ".fa" in g and not os.path.exists(os.path.join(dest, g)):
                shutil.copy2(os.path.join(src, g), os.path.join(dest, g))
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "flank_blocks.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["folder", "gene", "block", "first", "last", "rows"])
        w.writerows(sorted(layout))
    with open(os.path.join(args.out, "flank_pieces.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["folder", "gene", "block", "sample", "origin", "bases"])
        w.writerows(sorted(kept))
    with open(os.path.join(args.out, "flank_foreign.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["folder", "gene", "block", "sample", "first", "last", "donor", "bases", "action"])
        w.writerows(sorted(foreign))
    cols = sum(b[4] - b[3] + 1 for b in layout)
    print(f"Flanks: {len(layout)} blocks, {cols} columns; foreign: {len(foreign)} cuts, "
          f"{sum(x[7] for x in foreign)} bases, {sum(x[8] == 'drop' for x in foreign)} rows dropped; "
          f"{trimmed} intron columns trimmed")
    if fits:
        print(f"Flanks: block fit {BLOCK_FIT}, block column {BLOCK_COLUMN}: " + ", ".join(f"{k[0]} {k[1]} {v}" for k, v in sorted(fits.items())))
    return True
