"""Joins Pass 2 refused only for the host's kept share, judged again with the scaffolds completed by exonfill.

Pass 2 runs on search hits. A shared region of two short exons with one of them missed looks like a copy
borrowing its neighbour's last exon (kept share under 20%), and the join is refused; exonfill then recovers the
missed exon, but nothing looked at the refusal again. So before the genome's exonfill, exonfill is run on the few
rows around the refused joins alone (_trial). A refused alternative start is approved when
  - its own chain still ends with it: exonfill found no exon of its own after it;
  - the host's chain now has two or more exons after the exon it would replace;
  - the host's row passes merge's coverage floor on its own after exonfill (a weaker one would be dropped there,
    and the join would keep it only as a low-coverage copy);
  - its donor and the host's acceptor are in phase;
  - the genome after it holds nothing like the scaffold (reference profile, acceptor at the exon start), and no
    assembly gap where one could be hidden.
The approved pairs' genes are then resolved again, and exonfill runs once on the whole genome.
"""
import csv
import os
import re
import shutil
from collections import Counter, defaultdict

import numpy as np

from ..utils.blosum62 import BLOSUM62
from ..utils.checkpoint import FlatFolder
from ..utils.common import run_root
from ..utils.core import logv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.read_through import _COMP, _flank, acceptor_score, donor_score
from . import exonfill_stage
from .exonfill_stage import REACH, DbGenome

OWN_WINDOW = 6000      # bases searched for an own scaffold, up to the family's next long exon
OWN_BITS = 30.0        # profile bits (best exon, or two colinear exons less 3) that make one
LONG_EXON = 450        # a family exon this long starts the next copy
MIN_GAP_RUN = 10       # Ns in a row that count as an assembly gap
DONOR_MIN, ACCEPTOR_MIN = 4.0, 0.0
MAX_TAIL = 40          # codons a hit may run past its donor
_AA = "ARNDCQEGHILKMFPSTWYV"
_BG = np.array([.078, .051, .045, .054, .019, .043, .063, .074, .022, .051, .091, .057, .022, .039, .052, .071, .058, .013, .032, .064])
_BG = _BG / _BG.sum()
_CODON = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * i + 4 * j + k]
          for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}


def _blosum_cond():
    q = np.exp(np.array([[BLOSUM62[a][b] for b in _AA] for a in _AA], float) * 0.3176) * _BG
    return q / q.sum(1, keepdims=True)


def _profile(refs, start):
    """Log2-odds rows of the reference columns from start on that half the references fill."""
    cols = [i for i in range(max(0, start), len(refs[0])) if 2 * sum(s[i] != "-" for s in refs) >= len(refs)]
    q, out = _blosum_cond(), []
    for i in cols:
        n = np.zeros(20)
        for s in refs:
            k = _AA.find(s[i])
            if k >= 0:
                n[k] += 1
        t = n.sum()
        if not t:
            continue
        v = n / t
        out.append(np.log2((t * v + 5 * (v @ q)) / (t + 5) / _BG))
    p = np.array(out) if out else np.zeros((0, 20))
    return np.hstack([p, np.full((len(p), 1), -8.0), np.zeros((len(p), 1))])   # stop, unknown


def own_scaffold_bits(window, prof):
    """Best profile score of one exon, or of two colinear exons less 3 bits, each starting at a scored acceptor."""
    n_col = len(prof)
    if n_col < 10 or len(window) < 60:
        return 0.0
    hits = []
    pad = np.vstack([prof, np.full((130, 22), -50.0)])
    acc = [g + 1 for g in range(20, len(window) - 30)
           if window[g - 1:g + 1] == "AG" and acceptor_score(window[max(0, g - 24):g + 8], min(g, 24)) >= ACCEPTOR_MIN]
    idx = {c: i for i, c in enumerate(_AA)}
    idx["*"] = 20
    k = np.arange(n_col - 9)
    for a in acc:
        for fr in range(3):
            p = np.array([idx.get(_CODON.get(window[i:i + 3], "X"), 21)
                          for i in range(a + fr, min(len(window) - 2, a + fr + 330), 3)])
            if len(p) < 12:
                continue
            j = np.arange(len(p))
            cs = np.cumsum(pad[k[:, None] + j[None, :], p[None, :]], axis=1)
            e = cs.argmax(1)
            s = cs[k, e]
            for kk in np.nonzero(s > 6)[0]:
                hits.append((float(s[kk]), int(kk), int(kk + e[kk]), a, a + fr + 3 * (int(e[kk]) + 1)))
    if not hits:
        return 0.0
    hits.sort(reverse=True)
    top = hits[:60]
    two = max((x[0] + y[0] for x in top for y in top if y[1] >= x[2] - 3 and y[3] >= x[4] + 30), default=0.0)
    return max(top[0][0], two - 3.0)


def _phase_matched(a, b, genome):
    """A donor near a's end in phase with an acceptor near b's start; a, b: (columns, nt, location)."""
    n = len(a[1])
    ax = a[1] + _flank(genome, a[2], True)
    pre = _flank(genome, b[2], False)
    bx = pre + b[1]
    left = {x % 3 for x in range(max(0, n - 3 * MAX_TAIL), n + 14) if ax[x:x + 2] == "GT" and donor_score(ax, x) >= DONOR_MIN}
    # bases of b's first codon the acceptor leaves to the exon before it
    need = {(g + 1 - len(pre)) % 3 for g in range(1, len(pre) + 60)
            if bx[g - 1:g + 1] == "AG" and acceptor_score(bx, g) >= ACCEPTOR_MIN}
    return bool(left & need)


def _names(resolve):
    """(GFF file, its lines, {record: (gene, scaffold, start, end, strand)}) of a resolve folder."""
    fn = next((f for f in sorted(os.listdir(resolve)) if f.endswith("_coords.gff")), None)
    lines = open(os.path.join(resolve, fn)).read().split("\n") if fn else []
    at = {}
    for l in lines:
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            at[a["Name"].replace("%26%26", "&&")] = (a.get("Parent"), f[0], int(f[3]), int(f[4]), f[6])
    return fn, lines, at


def _trial(root, trial):
    """The rows and records within exonfill's reach of a refused join, as a resolve folder of their own under trial.
    False when no join was refused."""
    resolve, dest = os.path.join(root, "outlier", "resolve"), os.path.join(trial, "outlier", "resolve")
    path = os.path.join(resolve, "resolve_deferred.tsv")
    deferred = [l.rstrip("\n").split("\t") for l in open(path)] if os.path.exists(path) else []
    if not deferred:
        return False
    gff, lines, at = _names(resolve)
    rows = open(os.path.join(resolve, "resolve_clusters.csv")).read().split("\n")
    nodes = lambda l: [n.strip() for n in l.split(",")[5].split(";") if n.strip() in at]
    pairs = {(d[0], n) for d in deferred for n in d[1:3]}
    # the rows of either record of a join, then every row and record near those
    near = defaultdict(list)
    for l in rows[1:]:
        gene = l.split(",")[0].split(".aa.fa")[0]
        if l and any((gene, n) in pairs for n in nodes(l)):
            for n in nodes(l):
                _, sc, a, b, st = at[n]
                near[(sc, st)].append((a - REACH, b + REACH))
    close = lambda n: any(at[n][2] <= b and at[n][3] >= a for a, b in near.get((at[n][1], at[n][4]), ()))
    keep_rows = [l for l in rows[1:] if l and any(close(n) for n in nodes(l))]
    keep = {n for l in keep_rows for n in nodes(l)} | {n for n in at if close(n)}
    genes = {at[n][0] for n in keep} | {d[0] for d in deferred}
    for sub in ("aa", "nt"):
        os.makedirs(os.path.join(dest, sub))
        for fn in os.listdir(os.path.join(resolve, sub)):
            if fn.split(f".{sub}.fa")[0] in genes:
                recs = [(h, s) for h, s in parse_fasta(os.path.join(resolve, sub, fn)) if h.endswith(".") or h.split("|")[3] in keep]
                write_fasta(os.path.join(dest, sub, fn.removesuffix(".gz")), recs, fn.endswith(".gz"))
    with open(os.path.join(dest, "resolve_clusters.csv"), "w") as fp:
        fp.write("\n".join([rows[0], *keep_rows]))
    name = lambda l: next((x[5:] for x in l.split("\t")[8].split(";") if x.startswith("Name=")), "").replace("%26%26", "&&")
    with open(os.path.join(dest, gff), "w") as fp:
        fp.write("\n".join(l for l in lines if l.startswith("#") or (l.count("\t") >= 8 and name(l) in keep)))
    shutil.copy(path, dest)
    logv(f"Scaffold recheck: {len(deferred)} refused joins, {len(keep_rows)} of {sum(map(bool, rows[1:]))} rows near them")
    return True


def decide(folder, args):
    """approve() on an exonfill run of the refused joins' neighbourhoods."""
    root = run_root(folder, args.orthoset)
    trial = os.path.join(root, "outlier", "recheck")
    shutil.rmtree(trial, ignore_errors=True)
    try:
        if not _trial(root, trial) or not exonfill_stage.do_folder(folder, args, "resolve", trial, os.path.join(root, "outlier", "resolve")):
            return set(), Counter()
        return approve(folder, args, trial)
    finally:
        shutil.rmtree(trial, ignore_errors=True)


def approve(folder, args, root=None):
    """{(gene, candidate node, kept node)} to join when the gene is resolved again."""
    root = root or run_root(folder, args.orthoset)
    resolve = os.path.join(root, "outlier", "resolve")
    work = FlatFolder(os.path.join(root, "outlier", "exonfill", "work"))
    path = os.path.join(resolve, "resolve_deferred.tsv")
    if not os.path.exists(path):
        return set(), Counter()
    deferred = [l.rstrip("\n").split("\t") for l in open(path)]
    why = Counter()
    row_of = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(resolve, "resolve_clusters.csv"))):
        gene = r["gene"].split(".aa.fa")[0]
        for n in r["nodes_in_cluster"].split(";"):
            row_of[(gene, n.strip())].append((r["cluster_index"], r["isoform_type"]))
    chains = defaultdict(list)
    for l in (work.read("exonfill.refined.tsv") or b"").decode().splitlines():
        f = l.split("\t")
        if len(f) > 13:
            chains[f[0]].append((f[1], f[2], int(f[6]), int(f[7])))
    loc, by_gene = {}, defaultdict(list)
    for gff in [f for f in os.listdir(resolve) if f.endswith("_coords.gff")][:1]:
        for l in open(os.path.join(resolve, gff)):
            f = l.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "exon":
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                n = a["Name"].replace("%26%26", "&&")
                loc[n] = (f[0], int(f[3]), int(f[4]), f[6])
                by_gene[a.get("Parent")].append(n)
    fill_cov = {}
    fill = os.path.join(root, "outlier", "exonfill", "exonfill_clusters.csv")
    if os.path.exists(fill):
        for r in csv.DictReader(open(fill)):
            fill_cov[(r["gene"].split(".aa.fa")[0], r["cluster_index"])] = float(r["cluster_coverage"] or 0)
    floor = float(getattr(args, "cluster_min_coverage", 0.5) or 0.5)   # merge's coverage floor
    genome = DbGenome(folder)
    approved = set()
    per_gene = defaultdict(list)
    for d in deferred:
        per_gene[d[0]].append(d)
    for gene, rows in per_gene.items():
        aa = next((os.path.join(resolve, "aa", f) for f in os.listdir(os.path.join(resolve, "aa")) if f.split(".aa.fa")[0] == gene), None)
        if aa is None:
            continue
        refs, cols = [], {}
        nt = {h: s for h, s in parse_fasta(aa.replace("/aa/", "/nt/").replace(".aa.fa", ".nt.fa"))}
        for h, s in parse_fasta(aa):
            if h.endswith("."):
                refs.append(s)
            else:
                c = [i for i, x in enumerate(s) if x != "-"]
                cols[h.split("|")[3]] = (c, "".join(nt[h][3 * i:3 * i + 3] for i in c).upper())
        if not refs:
            continue
        long_ex = defaultdict(list)
        for n in by_gene[gene]:
            if n in loc and loc[n][2] - loc[n][1] >= LONG_EXON:
                long_ex[(loc[n][0], loc[n][3])].append(loc[n])
        profs = {}
        for _, cand, kept, gap, share in sorted(rows, key=lambda r: int(r[3])):
            if any(x[0] == gene and x[1] == cand for x in approved):
                continue    # a nearer host took it
            if cand not in loc or kept not in loc or cand not in cols or kept not in cols:
                why["no record"] += 1; continue
            sc, a, b, st = loc[cand]
            plus = st == "+"
            own = [e for ck, _ in row_of[(gene, cand)] for e in chains.get(f"{gene}#{ck}", ())]
            if any((e[2] > b if plus else e[3] < a) for e in own):
                why["own scaffold recovered"] += 1; continue
            k_at = loc[kept]
            best = 0
            for ck, typ in row_of[(gene, kept)]:
                ex = sorted(set(chains.get(f"{gene}#{ck}", ())), key=lambda e: e[2] if plus else -e[3])
                pos = next((i for i, e in enumerate(ex) if e[2] <= k_at[2] and e[3] >= k_at[1]), None)
                if pos is None:
                    continue
                # exons after the host's long exon: the kept exon, those past it, recovered ones between
                first = pos
                while first > 0 and ex[first - 1][3] - ex[first - 1][2] < LONG_EXON:
                    first -= 1
                best = max(best, len(ex) - first)
            if best < 2:
                why["host scaffold still one exon"] += 1; continue
            if max((fill_cov.get((gene, ck), 0.0) for ck, _ in row_of[(gene, kept)]), default=0.0) < floor:
                why["host under the coverage floor"] += 1; continue
            if not _phase_matched((*cols[cand], loc[cand]), (*cols[kept], k_at), genome):
                why["no phase-matched splice"] += 1; continue
            if plus:
                n = min([x[1] for x in long_ex[(sc, st)] if x[1] > b] + [b + OWN_WINDOW])
                win = genome.fetch(sc, b - 30, min(n, b + OWN_WINDOW)).upper()
            else:
                n = max([x[2] for x in long_ex[(sc, st)] if x[2] < a] + [a - OWN_WINDOW])
                win = genome.fetch(sc, max(1, n, a - OWN_WINDOW), a + 30).upper()[::-1].translate(_COMP)
            if re.search("N{%d}" % MIN_GAP_RUN, win):
                why["assembly gap after it"] += 1; continue
            start = min(cols[kept][0][0], cols[cand][0][-1]) - 8
            if start not in profs:
                profs[start] = _profile(refs, start)
            if own_scaffold_bits(win, profs[start]) >= OWN_BITS:
                why["own scaffold in the genome"] += 1; continue
            why["approved"] += 1
            approved.add((gene, cand, kept))
    return approved, why