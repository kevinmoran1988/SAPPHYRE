"""Alignment refinement against the other samples.

Each contig is aligned to the distant references alone, so a contig can sit in
columns where the other samples of its own dataset disagree with it. Here each
contig is aligned again, at the amino-acid level, to a profile of the other
samples' contigs at the same gene, within the columns the alignment already has.
The new placement is kept only when clearly more of its residues match the other
samples' most common residue. Nucleotide rows follow codon by codon.

Reads aa_blasted/nt_blasted, or align/aa and align/nt when there is no blasted
folder, writes aa_blasted/nt_blasted and refine_moves.tsv, then merge reruns.
"""
import csv
import os
from multiprocessing import Pool

import numpy as np

from ..utils.blosum62 import BLOSUM62
from ..utils.parsers import parse_fasta, write_fasta

AMINO = "ARNDCQEGHILKMFPSTWYV"
UNKNOWN = len(AMINO)  # X, *, ambiguity codes
GAP = -1
CODE = np.full(256, UNKNOWN, dtype=np.int64)
for _i, _a in enumerate(AMINO):
    CODE[ord(_a)] = _i
CODE[ord("-")] = GAP
SCORES = np.zeros((UNKNOWN + 1, UNKNOWN + 1))
SCORES[:UNKNOWN, :UNKNOWN] = [[BLOSUM62[a][b] for b in AMINO] for a in AMINO]

OPEN = -10.0       # opening a run of skipped columns inside the contig
SKIP = -1.0        # each skipped column, scaled by the share of spanning other rows holding it
EMPTY = 0.0        # placing a residue in a column no other sample holds
WINDOW = 60        # columns searched beyond the contig's current span, each side
MIN_OTHERS = 2     # other samples' residues a column needs before it votes on a match
MIN_GAIN = 3       # matching residues a move must add
MIN_JUDGED = 10    # residues in voting columns before a contig's placement is judged
RATE_GAIN = 0.2    # rise in the share of judged residues that match


def _codes(seq):
    return CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]


def _profile(rows, samples):
    """Per sample: score of each residue at each column against the other samples' residues,
    the cost of skipping each column, and the other samples' most common residue."""
    n_rows, width = rows.shape
    names = sorted(set(samples))
    which = np.array([names.index(x) for x in samples])
    member = np.zeros((len(names), n_rows))
    member[which, np.arange(n_rows)] = 1.0
    onehot = (rows[:, None, :] == np.arange(UNKNOWN + 1)[None, :, None]).reshape(n_rows, -1)
    counts = (member @ onehot).reshape(len(names), UNKNOWN + 1, width)
    held = rows != GAP
    some = held.any(1)
    first = held.argmax(1)
    last = width - 1 - held[:, ::-1].argmax(1)
    span = np.zeros((len(names), width + 1))
    np.add.at(span, (which[some], first[some]), 1)
    np.add.at(span, (which[some], last[some] + 1), -1)
    spans = np.cumsum(span, axis=1)[:, :width]
    total = counts.sum(0)
    spanning = spans.sum(0)
    out = {}
    for k, s in enumerate(names):
        others = total - counts[k]
        known = others[:UNKNOWN].sum(0)
        score = SCORES @ others / np.maximum(known, 1)
        score[:, known == 0] = EMPTY
        score[UNKNOWN] = 0.0
        reach = spanning - spans[k]
        skip = SKIP * np.where(reach > 0, known / np.maximum(reach, 1), 0.0)
        top = np.where(known >= MIN_OTHERS, others[:UNKNOWN].argmax(0), -1)
        out[s] = (score, skip, top)
    return out


def _place(x, score, skip):
    """Best placement of residues x in increasing columns, ends free. A run of skipped columns
    between two residues costs OPEN plus skip for each column in it."""
    n, m = len(x), score.shape[1]
    run = np.concatenate(([0.0], np.cumsum(skip)))
    M = np.full((n + 1, m + 1), -np.inf)  # last column holds residue i
    G = np.full((n + 1, m + 1), -np.inf)  # last column skipped after residue i
    M[0] = 0.0
    for i in range(1, n + 1):
        before = np.maximum(M[i - 1], G[i - 1]) if i > 1 else M[0]
        M[i, 1:] = before[:-1] + score[x[i - 1]]
        best_open = np.maximum.accumulate(M[i] - run)
        G[i, 1:] = run[1:] + OPEN + best_open[:-1]
    j = int(np.argmax(M[n]))
    if not np.isfinite(M[n, j]):
        return None, -np.inf
    best, cols, i, state = M[n, j], [0] * n, n, "M"
    while i > 0:
        if state == "M":
            cols[i - 1] = j - 1
            i, j = i - 1, j - 1
            if i > 0:
                state = "M" if M[i, j] >= G[i, j] else "G"
        else:
            came = M[i, j - 1] + OPEN + skip[j - 1]
            state = "M" if abs(G[i, j] - came) <= 1e-8 + 1e-5 * abs(came) else "G"
            j -= 1
    return cols, best


def _score_of(x, cols, score, skip):
    total = sum(score[a, c] for a, c in zip(x, cols))
    for a, b in zip(cols, cols[1:]):
        if b > a + 1:
            total += OPEN + skip[a + 1:b].sum()
    return total


def _matches(x, cols, top):
    """Residues that match the other samples' most common residue, and residues in voting columns."""
    t = top[np.asarray(cols)]
    judged = (x < UNKNOWN) & (t >= 0)
    return int((judged & (t == x)).sum()), int(judged.sum())


def refine_gene(job):
    """Refine one gene; return its new records and the moves made."""
    aa_path, nt_path, aa_out, nt_out, compress = job
    aa = list(parse_fasta(aa_path))
    nt = dict(parse_fasta(nt_path))
    cand = [(h, s) for h, s in aa if not h.endswith(".") and h in nt]
    moves = []
    if len(cand) >= 3:
        rows = np.array([_codes(s) for _, s in cand])
        samples = [h.split("|")[2] for h, _ in cand]
        prof = _profile(rows, samples)
        width = rows.shape[1]
        new_aa, new_nt = {}, {}
        for idx, ((h, s), sample, row) in enumerate(zip(cand, samples, rows)):
            cols = np.flatnonzero(row != GAP)
            bases = nt[h].replace("-", "")
            if len(cols) < 10 or len(bases) != 3 * len(cols):
                continue
            score, skip, top = prof[sample]
            x = row[cols]
            old_hit, old_n = _matches(x, cols, top)
            # a move must raise the matching share by RATE_GAIN: skip contigs that cannot
            if old_n < MIN_JUDGED or 1.0 - old_hit / old_n < RATE_GAIN:
                continue
            # the sample's other contigs hold other parts of its gene: their columns are closed to this one
            own = np.zeros(width, bool)
            for j, s2 in enumerate(samples):
                if s2 == sample and j != idx:
                    own |= rows[j] != GAP
            if own.any():
                score = score.copy()
                score[:, own] = -np.inf
            lo, hi = max(0, cols[0] - WINDOW), min(width, cols[-1] + 1 + WINDOW)
            placed, new_score = _place(x, score[:, lo:hi], skip[lo:hi])
            if placed is None:
                continue
            placed = [c + lo for c in placed]
            old_score = _score_of(x, list(cols), score, skip)
            new_hit, new_n = _matches(x, placed, top)
            if (not np.isfinite(new_score) or new_score <= old_score or old_n < MIN_JUDGED
                    or new_n < 0.8 * old_n or new_hit - old_hit < MIN_GAIN
                    or new_hit / new_n - old_hit / old_n < RATE_GAIN):
                continue
            a_row, n_row = ["-"] * width, ["-"] * (3 * width)
            residues = s.replace("-", "")
            for k, c in enumerate(placed):
                a_row[c] = residues[k]
                n_row[3 * c:3 * c + 3] = bases[3 * k:3 * k + 3]
            new_aa[h], new_nt[h] = "".join(a_row), "".join(n_row)
            shift = float(np.median(np.abs(np.array(placed) - cols)))
            moves.append((os.path.basename(aa_path), h, len(cols), old_hit, new_hit, round(old_score, 1), round(new_score, 1), shift))
        aa = [(h, new_aa.get(h, s)) for h, s in aa]
        nt = {h: new_nt.get(h, s) for h, s in nt.items()}
    write_fasta(aa_out, aa, compress)
    write_fasta(nt_out, list(nt.items()), compress)
    return moves


def main(args):
    for folder in args.INPUT:
        aa_in, nt_in = (os.path.join(folder, "aa_blasted"), os.path.join(folder, "nt_blasted"))
        if not os.path.isdir(nt_in):
            aa_in, nt_in = os.path.join(folder, "align", "aa"), os.path.join(folder, "align", "nt")
        if not os.path.isdir(nt_in):
            print(f"{folder}: no nt_blasted or align/nt.")
            return False
        aa_out, nt_out = os.path.join(folder, "aa_blasted"), os.path.join(folder, "nt_blasted")
        os.makedirs(aa_out, exist_ok=True)
        os.makedirs(nt_out, exist_ok=True)
        jobs = []
        for f in sorted(os.listdir(nt_in)):
            if ".fa" not in f:
                continue
            a = f.replace(".nt.", ".aa.")
            if os.path.exists(os.path.join(aa_in, a)):
                jobs.append((os.path.join(aa_in, a), os.path.join(nt_in, f), os.path.join(aa_out, a),
                             os.path.join(nt_out, f), args.compress))
        with Pool(args.processes) as pool:
            moves = [m for ms in pool.imap(refine_gene, jobs, chunksize=4) for m in ms]
        with open(os.path.join(folder, "refine_moves.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["gene", "header", "residues", "old_matches", "new_matches", "old_score", "new_score", "median_shift"])
            w.writerows(moves)
        print(f"{folder}: {len(moves)} contigs moved in {len({m[0] for m in moves})} of {len(jobs)} genes")
    return True
