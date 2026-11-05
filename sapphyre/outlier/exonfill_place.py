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
import os
import shutil
from collections import Counter, defaultdict
from multiprocessing import get_context

from sapphyre_tools import translate

from ..utils.codon_map_nt import align_nt_from_records
from ..utils.common import sequence_region
from ..utils.core import logv
from ..utils.checkpoint import pack_flat
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.split_calc import build_ref_columns, cluster_row_metrics, conserved_ref_columns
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
_CTX = {}  # write_layout's state, read by _place_gene in forked workers
_ROWS_CTX = {}  # write_rows' state, read by _write_gene_rows in forked workers
# write_rows' two per-taxon tables (format 2, 2026-11-05 trial); merge also reads the per-gene files of earlier runs
ROWS_TABLE, EXONS_TABLE = "rows.tsv", "exons.tsv"
ROWS_HEADER = ("# exonfill rows 2: W gene width widening(col:new,...) | R gene cluster_index aligned_aa aligned_nt protein cds\n")
EXONS_HEADER = "# gene cluster_index exon record start end strand first_residue last_residue split_in split_out fs\n"


def _min_aa(src):
    """Residues a recovered exon needs: a lead exon (exon 1 from splice signals) may be one codon."""
    return 1 if src == "lead" else MIN_AA


def _is_recovered_token(token):
    """A recovered exon's token (GAP_ or FLANK_)."""
    return token.startswith(_RECOVERED)


def _build_gene_metrics_ctx(aa_path):
    return _gene_metrics_ctx(parse_fasta(aa_path))


def _gene_metrics_ctx(records):
    """({tag: (residue columns, seq)}, conserved reference columns, median reference
    length) of a gene's (header, seq) records."""
    node_data, ref_seqs, ref_lens = {}, [], []
    for header, seq in records:
        if header.endswith("."):
            ref_lens.append(len(seq) - seq.count("-"))
            ref_seqs.append(seq)
            continue
        parts = header.split("|")
        node_data[parts[3] if len(parts) > 3 else header] = (
            {i for i, ch in enumerate(seq) if ch not in "-."}, seq)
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
        [node_data[tok][1] for tok in tokens], ref_coords, median_ref_len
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
    frame = {(f[0], int(f[1]) - 1): (int(f[9]), [int(x) for x in f[13].split(",")] if len(f) > 13 and f[13] else [])
             for f in _tsv(os.path.join(bf, "exonfill.exonscores.tsv"))}
    out = defaultdict(list)
    for gid, c in chains.items():
        if c["passive"] or gid not in chain_rows:
            continue
        n = len(c["ex"])
        for j, (a, b, src) in enumerate(c["ex"]):
            if src == "input":
                continue
            s, e = span.get((gid, j), (a, b))
            fr, nodes = frame.get((gid, j), (-1, []))
            if fr < 0 or c["sc"] not in seqs:
                continue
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


def _codon_key(st, s, e, off):
    """Genomic base `off` bases into a span read in coding direction."""
    return e - off if st == "-" else s + off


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
        end = k + max(0, n_nt - k) // 3 * 3
        for q in range(k, end, 3):
            codons.append(nt[q:q + 3])
            firsts.append(e - q if minus else s + q)
            exon_of.append(j)
            split.append(False)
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
    need_l, need_r = defaultdict(int), defaultdict(int)
    for pl in plans:
        for c in pl:
            if not isinstance(c, int):
                d = need_l if c[0] == "new" else need_r
                d[c[1]] = max(d[c[1]], c[2] + 1)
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


def _place_gene(fn):
    """One gene's rows (run in a forked worker): returns None when the gene's
    files are copied unchanged, else (file, rows placed, cluster metrics context
    of the rows written or None, final state of the gene's tokens)."""
    c = _CTX
    out, aa_dir, nt_dir, by_gene, token, add, row_toks = c["out"], c["aa_dir"], c["nt_dir"], c["by_gene"], c["token"], c["add"], c["row_toks"]
    trim, grow, absorbed, joined_into, loc, loc0, kept = c["trim"], c["grow"], c["absorbed"], c["joined_into"], c["loc"], c["loc0"], c["kept"]
    seqs, gene_cols, args = c["seqs"], c["gene_cols"], c["args"]
    gene_toks = []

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
    gene_toks += [h.split("|")[3] for h, _ in natives]
    # rows as {column: residue}; a column is an int or ("new", after, k), a
    # column added after an existing one
    plan, row_nt = {}, {}

    def mates(tok):
        out = set()
        for ck, toks in row_toks[gene]:
            if tok in toks or tok in add.get((gene, ck), ()):
                out |= set(toks) | add.get((gene, ck), set())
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
        out, j = {}, 0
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
            free = [c for c in range(lo + 1, hi) if c not in mset and all(c not in o for o in others)]
            m = j - i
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

    def anchors(t, into):
        """adds {genomic first base of each codon record t holds: its column} to into"""
        th, ts = by_tok[t]
        sc, os_, oe, st = loc0[t]
        span = seqs.get(sc, "")[os_ - 1:oe].upper()
        if st == "-":
            span = span.translate(_COMP)[::-1]
        q = span.find(ntd.get(th, "").replace("-", "").upper())
        if q >= 0:
            cols = [i for i, x in enumerate(ts) if x != "-"]
            if st == "-":
                for n_, c in enumerate(cols):
                    into.setdefault(oe - q - 3 * n_, c)
            else:
                for n_, c in enumerate(cols):
                    into.setdefault(os_ + q + 3 * n_, c)
        return into

    def record_codons(tok):
        """anchors of record tok and of the records joined into it"""
        into = {}
        for t in [tok] + sorted(x for x in absorbed if joined_into.get(x) == tok):
            anchors(t, into)
        return into

    # a grown span that holds none of its records' codons was read in another
    # frame: those records stay as they are
    off_frame = set()
    for tok in [t for t in by_tok if t in grow and t not in absorbed]:
        ns, ne, fr, _ = grow[tok]
        own = record_codons(tok)
        if own and not any(key_of(loc0[tok][3], ns, ne, fr + 3 * j) in own for j in range((ne - ns + 1 - fr) // 3)):
            off_frame.add(tok)
            absorbed -= {x for x in absorbed if joined_into.get(x) == tok}
    if off_frame:
        logv(f"exonfill: {gene}: {len(off_frame)} grown exons off their record's frame; records kept")
    # residues each row holds, by column, for the disagreement check
    held = {h.split("|")[3]: {i: c for i, c in enumerate(sq) if c != "-"}
            for h, sq in natives if h.split("|")[3] not in absorbed}

    # natives: unchanged, trimmed, or grown over their refined span
    for h, s in natives:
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
                plan[h] = lay(tok, res, nodes, fixed)
                held[tok] = {c: x for c, x in plan[h].items() if isinstance(c, int)}
                row_nt[h] = cod
                loc[tok] = (sc, g[0], g[1], st)
                trim[tok] = (0, 0, g[0], g[1])  # mark: GFF takes the new span
                continue
        a = s
        ntu = ntd.get(h, "").replace("-", "")
        t = trim.get(tok)
        rs = [i for i, c in enumerate(a) if c != "-"]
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
        plan[h] = {i: c for i, c in enumerate(a) if c != "-"}
        held[tok] = plan[h]
        row_nt[h] = ntu

    # recovered exons: every residue of the span, laid out the same way
    rec_rows = []
    for key, (kind, src, fr, (codons, nodes)) in sorted(keys.items(), key=lambda kv: kv[0][2]):
        tok = token[(gene, key)]
        gene_toks.append(tok)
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
                anchor, last = anchors(rec, {}), -1
                for j in range(len(res)):
                    c = anchor.get(key_of(key[1], key[2], key[3], fr + 3 * j))
                    if c is not None and c > last:
                        fixed[j] = last = c
        plan[h] = lay(tok, res, nodes, fixed)
        held[tok] = {c: x for c, x in plan[h].items() if isinstance(c, int)}
        row_nt[h] = codons
        kept[tok] = (kind, src, fr, codons)
        rec_rows.append(h)

    at, widen, nwidth = _widening(plan.values(), width)

    def render(pl):
        out = ["-"] * nwidth
        for c, x in pl.items():
            out[at(c)] = x
        return "".join(out)
    aligned = {h: widen(s) for h, s in refs}
    rows = [(h, render(plan[h])) for h, _ in natives if h in plan] + [(h, render(plan[h])) for h in rec_rows]
    nat_nt = {h: row_nt[h] for h, _ in natives if h in row_nt}
    cand_nt = {h: row_nt[h] for h in rec_rows}
    rec_rows = [(h, render(plan[h])) for h in rec_rows]

    def gkey(r):
        sc, s, e, _ = loc.get(r[0].split("|")[3], ("", 0, 0, ""))
        return (sc, s, e)
    rows.sort(key=gkey)
    aa_out = [(h, aligned[h]) for h, _ in refs] + rows
    nt_rec = [(h, nat_nt[h]) for h, _ in natives if h in nat_nt] + [(h, cand_nt[h]) for h, _ in rec_rows]
    # write_fasta adds .gz itself when compressing
    base_aa, base_nt = dst_aa.removesuffix(".gz"), dst_nt.removesuffix(".gz")
    if not align_nt_from_records(aa_out, nt_rec, base_nt, args.table, args.verbose, args.compress, gene=fn):
        logv(f"exonfill: NT threading failed for {gene}; kept resolve rows")
        shutil.copy(os.path.join(aa_dir, fn), dst_aa)
        shutil.copy(os.path.join(nt_dir, nt_fn), dst_nt)
        for h, _ in rec_rows:
            kept.pop(h.split("|")[3], None)
        absorbed -= {h.split("|")[3] for h, _ in natives}
        for h, _ in natives:
            if trim.pop(h.split("|")[3], None):
                loc[h.split("|")[3]] = loc0[h.split("|")[3]]
        return fn, 0, None, _state(gene_toks)
    write_fasta(base_aa, aa_out, args.compress)
    return fn, len(rec_rows), _gene_metrics_ctx(aa_out), _state(gene_toks)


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
    frame = {(f[0], int(f[1]) - 1): (int(f[9]), [int(x) for x in f[13].split(",")] if len(f) > 13 and f[13] else [])
             for f in _tsv(os.path.join(bf, "exonfill.exonscores.tsv"))}
    for f in _tsv(os.path.join(bf, "exonfill.refined.tsv")):
        if f[13] != "input":
            continue
        sc, st, s, e, ns, ne = f[1], f[2], int(f[4]), int(f[5]), int(f[6]), int(f[7])
        # the kept piece of a cut exon is its record, trimmed
        _, _, s, e = cut.get((sc, st, s, e), (sc, st, s, e))
        name = name_at.get((sc, st, s, e))
        if name is None:
            continue
        fr, nodes = frame.get((f[0], int(f[3])), (-1, []))
        if (ns < s or ne > e) and name not in grow and fr >= 0 and nodes:
            grow[name] = (ns, ne, fr, nodes)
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
        fr, nodes = frame.get((gid, j), (-1, []))
        if not names or fr < 0 or not nodes or (gid, j) not in refined:
            continue
        keeper, gone = names[0], set(names[1:])
        gene = chain_rows[gid][0]
        # every row holding a dropped record must hold the kept one
        if any(t in gone and keeper not in toks for ck, toks in row_toks[gene] for t in toks):
            continue
        if keeper in absorbed or gone & (absorbed | set(grow)):
            continue
        grow[keeper] = (*refined[(gid, j)], fr, nodes)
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
                seqs=seqs, gene_cols=gene_cols, args=args)
    fns = sorted(os.listdir(aa_dir))
    procs = max(1, int(getattr(args, "processes", 1) or 1))
    pool = get_context("fork").Pool(procs) if procs > 1 else None
    try:
        # genes in order; each one's tokens are its own, so its final state is copied back as is
        for r in (pool.imap(_place_gene, fns, chunksize=8) if pool else map(_place_gene, fns)):
            if r is None:
                continue
            fn, n, mctx, state = r
            for t, lv, tv, kv, ab in state:
                if lv is not None:
                    loc[t] = lv
                if tv is None:
                    trim.pop(t, None)
                else:
                    trim[t] = tv
                if kv is None:
                    kept.pop(t, None)
                else:
                    kept[t] = kv
                if ab:
                    absorbed.add(t)
                else:
                    absorbed.discard(t)
            if mctx is not None:
                written[fn.removesuffix(".gz")] = mctx
                placed += n
    finally:
        if pool:
            pool.close()
            pool.join()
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
        cols = {t: v[0] for t, v in ctx[f0][0].items()}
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
            toks = next(t for ck, t in row_toks[gene] if ck == f[1])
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
                kid_toks = list(next(t for ck, t in row_toks[gene] if ck == kid))
                g[1], g[7] = kid, _alt_label(kid_toks, got, kept, loc)
                fam.append((g, placed_toks(kid_toks, got), None))
            _mark_new_base(fam, parent)
        flush()
    # filling a row's gaps can give it exactly an alternative's records; one row then stands for both
    path = os.path.join(out, "exonfill_clusters.csv")
    lines = open(path).read().splitlines()
    rows, dropped = drop_duplicate_rows(lines[1:])
    if dropped:
        with open(path, "w") as o:
            o.write("\n".join(lines[:1] + rows) + "\n")
        logv(f"exonfill: {len(dropped)} rows identical to another row of their group after filling, dropped")
    return placed


def _same_aa(a, b):
    """the same residue in a row and a record (stops are X in recovered records)"""
    return a == b or {a, b} <= {"X", "*"}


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
    frame = {(f[0], int(f[1]) - 1): (int(f[9]), [int(x) for x in f[13].split(",")] if len(f) > 13 and f[13] else [])
             for f in _tsv(os.path.join(bf, "exonfill.exonscores.tsv"))}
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
    global _ROWS_CTX
    _ROWS_CTX = dict(out=out, rows_dir=rows_dir, seqs=seqs, args=args, gene_cols=gene_cols, chains=chains,
                     span=span, frame=frame, gid_of=gid_of, loc=loc, row_toks=row_toks)
    fns = [fn for fn in sorted(os.listdir(os.path.join(out, "aa"))) if fn.split(".aa.fa")[0] in row_toks]
    procs = max(1, int(getattr(args, "processes", 1) or 1))
    pool = get_context("fork").Pool(procs) if procs > 1 else None
    try:
        # genes in order, so the counts keep the serial order of their reasons
        with open(os.path.join(rows_dir, ROWS_TABLE), "w") as rt, open(os.path.join(rows_dir, EXONS_TABLE), "w") as et:
            rt.write(ROWS_HEADER)
            et.write(EXONS_HEADER)
            for g, made in (pool.imap(_write_gene_rows, fns, chunksize=8) if pool else map(_write_gene_rows, fns)):
                got.update(g)
                if made:
                    rt.write(made[0])
                    et.write(made[1])
    finally:
        if pool:
            pool.close()
            pool.join()
        _ROWS_CTX = {}
    pack_flat(rows_dir)
    return got


def _write_gene_rows(fn):
    """write_rows for one gene file (run in a forked worker); Counter of its rows by outcome."""
    c = _ROWS_CTX
    out, rows_dir, seqs, args, gene_cols = c["out"], c["rows_dir"], c["seqs"], c["args"], c["gene_cols"]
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
    taxon = next(iter(recs.values()))[0].split("|")[2]
    anchor = {}

    def anchors(t):
        """{genomic first base of each codon record t holds: (column, residue)}"""
        if t not in anchor:
            anchor[t] = {}
            h, s = recs[t]
            sc, a, b, st = loc[t]
            cols = [i for i, c in enumerate(s) if c != "-"]
            nts = nt.get(h, "")
            cod = "".join(nts[3 * c:3 * c + 3] for c in cols).upper()
            gs = seqs[sc][a - 1:b].upper() if sc in seqs else ""
            if st == "-":
                gs = gs.translate(_COMP)[::-1]
            q = gs.find(cod) if cod else -1
            if q >= 0:
                for n_, c in enumerate(cols):
                    anchor[t][_codon_key(st, a, b, q + 3 * n_)] = (c, s[c])
        return anchor[t]

    made = []  # (ck, keys, residues, codons, exon rows)
    for ck, toks in row_toks[gene]:
        gids = gid_of.get((gene, ck), [])
        if len(gids) != 1:
            got["no single chain"] += 1
            continue
        gid = gids[0]
        sc, st, _, idx = chains[gid]
        exons, tok_of = [], []
        for j in idx:
            if (gid, j) not in span or frame.get((gid, j), (-1,))[0] < 0:
                break
            s, e = span[(gid, j)]
            ov = [(min(e, loc[t][2]) - max(s, loc[t][1]), t) for t in toks
                  if t in loc and loc[t][0] == sc and loc[t][3] == st and loc[t][1] <= e and s <= loc[t][2]]
            if not ov:
                break
            exons.append((sc, st, s, e, frame[(gid, j)][0]))
            tok_of.append(max(ov)[1])
        if len(exons) != len(idx) or not exons or sc not in seqs:
            got["exon without a record"] += 1
            continue
        if set(tok_of) != set(toks) or any(t not in recs for t in toks):
            got["chain and row differ"] += 1
            continue
        prot, codons, firsts, exon_of, split, fs = _row_cds(exons, seqs, args.table)
        if not prot:
            got["no codons"] += 1
            continue
        of_exon = [[] for _ in exons]  # residues of each exon, in order
        for r, x in enumerate(exon_of):
            of_exon[x].append(r)
        nodes = [0] * len(prot)
        for j in range(len(exons)):
            own = [r for r in of_exon[j] if not split[r]]
            path = frame[(gid, idx[j])][1]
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
    if not made:
        return got, None
    need = _widening_need([k for _, k, _, _, _ in made])
    at, widen, nwidth = _widening_from(need, width)
    # the gene's MSA widened for its rows is not written: merge widens exonfill's aa/nt from the W line
    lines = [f"W\t{gene}\t{width}\t" + ",".join(f"{a}:{n}" for a, n in sorted(need.items())) + "\n"]
    for ck, keys, res, codons, _ in made:
        a, n_ = ["-"] * nwidth, ["---"] * nwidth
        for k, x, cod in zip(keys, res, codons):
            a[at(k)], n_[at(k)] = x, cod
        lines.append(f"R\t{gene}\t{ck}\t{''.join(a)}\t{''.join(n_)}\t{''.join(res)}\t{''.join(codons)}\n")
    ex_lines = ["\t".join(map(str, (gene, ck) + x)) + "\n" for ck, _, _, _, ex_rows in made for x in ex_rows]
    return got, ("".join(lines), "".join(ex_lines))
