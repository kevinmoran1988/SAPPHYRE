from collections import Counter, defaultdict
from multiprocessing import Pool
from operator import ne
from os import listdir, makedirs, path, unlink
import pickle
import re
import subprocess
from shutil import rmtree
from tempfile import NamedTemporaryFile


from .utils.common import famsa_align, get_orthoset, has_non_refrence_entry, run_root
from .utils.checkpoint import (
    ensure_available,
    flat_members,
    read_member,
    seal,
    seal_flat,
)
from isal import igzip as isal_gzip
from needletail import parse_fastx_string
import numpy as np
from xxhash import xxh3_64
from .utils.core import get_temp_dir, log_step, logerr, logv
from .utils.bhmm_cache import cache_dir, entry_paths, lookup
from .utils.parsers import parse_fasta, write_fasta
from .utils.codon_map_nt import align_nt as codon_map_align_nt
from sapphyre_tools import (
    find_index_pair,
    hmm_align,
    cull_columns,
    apply_gff_culls,
    delete_empty_columns_pairs as delete_empty_columns,
    is_low_complexity_nt,
)
try:
    from sapphyre_tools import shake_contigs
except ImportError:  # older sapphyre_tools: _build_contigs_python below
    shake_contigs = None


# ---------------------------------------------------------------------------
# Low-level alignment helpers
# ---------------------------------------------------------------------------

def _references_are_aligned(references):
    """Return True when all reference sequences share the same length."""
    if len(references) < 2:
        return True
    lengths = {len(seq) for _, seq in references}
    return len(lengths) == 1


def _run_bath(cmd, name):
    """Run a BATH command, surfacing stderr on failure."""
    proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        raise RuntimeError(f"{name} failed: {proc.stderr.decode(errors='replace').strip()}")


_P2_TAG = "__p2c__"


def _hmm_rebuild_align(pass1, candidates, tmpdir, gene=None, taxa=None):
    """Reconcile pass 2: bathbuild an HMM from the full pass-1 alignment (refs +
    candidates -> candidate diversity in the model), then bathalign the original
    candidates against it. BATH requires --mapali to be the exact build file
    (checksum), so it echoes the whole pass-1 back; the re-aligned candidates go
    in tagged, so we keep those + the mapali'd references and drop the echoed
    pass-1 candidate rows. Refs stay exactly as pass-1 placed them; only the
    candidates are re-aligned. Mirrors hmm_align's '.'->'-'/uppercase output."""
    if not candidates:
        return list(pass1)

    slug = "".join(c for c in f"{taxa or ''}{gene or ''}" if c.isalnum() or c in "_-.")
    hmm_name = "".join(c for c in (gene or "") if c.isalnum() or c in "_-.") or "hmm"

    def _tmp(kind, suffix):
        f = NamedTemporaryFile("w", suffix=suffix, prefix=f"{slug}_p2{kind}_", dir=tmpdir, delete=False)
        f.close()
        return f.name

    build_p, cand_p = _tmp("build", ".fa"), _tmp("cand", ".fa")
    hmm_p, res_p = _tmp("hmm", ".bhmm"), _tmp("res", ".afa")
    try:
        # bathbuild rejects '*'; mask it in the model, keep it in the candidates.
        write_fasta(build_p, [(h, s.replace("*", "X")) for h, s in pass1])
        write_fasta(cand_p, [(h + _P2_TAG, s) for h, s in candidates])

        # --informat afa is required: bathbuild will not guess aligned vs
        # unaligned FASTA.
        #
        # E-value calibration only populates the STATS lines, which bathalign
        # never reads; trimming the fits saves ~18% of the build for identical
        # output. 25 still fits the tails, 1 fails outright. This model is
        # per-call and discarded, so it never reaches bathsearch.
        _run_bath(
            ["bathbuild", "--informat", "afa", "-n", hmm_name, "--cpu", "1",
             "--EmN", "25", "--EvN", "25", "--EfN", "25", hmm_p, build_p],
            "bathbuild",
        )
        _run_bath(
            ["bathalign", "--mapali", build_p, "--outformat", "afa", "-o", res_p, hmm_p, cand_p],
            "bathalign",
        )

        out = []
        for h, s in parse_fasta(res_p):
            s = s.replace(".", "-").upper()
            if h.endswith(_P2_TAG):
                out.append((h[: -len(_P2_TAG)], s))  # re-aligned candidate
            elif h.endswith("."):
                out.append((h, s))                    # reference (mapali echo)
            # else: echoed pass-1 candidate row -> drop
        return out
    finally:
        for p in (build_p, cand_p, hmm_p, res_p):
            if path.exists(p):
                unlink(p)


def _bath_align_cased(refs, candidates, tmpdir, tag):
    """bathbuild a model from aligned refs and bathalign candidates to it with --mapali, keeping
    bathalign's case (upper: match state, lower: insert or flank). Returns {header: row}."""
    def _tmp(kind, suffix):
        f = NamedTemporaryFile("w", suffix=suffix, prefix=f"{tag}_{kind}_", dir=tmpdir, delete=False)
        f.close()
        return f.name

    build_p, cand_p = _tmp("bgbuild", ".fa"), _tmp("bgcand", ".fa")
    hmm_p, res_p = _tmp("bghmm", ".bhmm"), _tmp("bgres", ".afa")
    try:
        write_fasta(build_p, [(h, s.replace("*", "X").replace(".", "-").upper()) for h, s in refs])
        write_fasta(cand_p, candidates)
        _run_bath(["bathbuild", "--informat", "afa", "-n", tag or "hmm", "--cpu", "1",
                   "--EmN", "25", "--EvN", "25", "--EfN", "25", hmm_p, build_p], "bathbuild")
        _run_bath(["bathalign", "--mapali", build_p, "--outformat", "afa", "-o", res_p, hmm_p, cand_p],
                  "bathalign")
        return {h: s.replace(".", "-") for h, s in parse_fasta(res_p)}
    finally:
        for p in (build_p, cand_p, hmm_p, res_p):
            if path.exists(p):
                unlink(p)


def _bath_align_cached(template, model, candidates, tmpdir, tag):
    """_bath_align_cased against a cached model, with the template it was built from as --mapali."""
    def _tmp(kind, suffix):
        f = NamedTemporaryFile("w", suffix=suffix, prefix=f"{tag}_{kind}_", dir=tmpdir, delete=False)
        f.close()
        return f.name

    cand_p, res_p = _tmp("bgcand", ".fa"), _tmp("bgres", ".afa")
    try:
        write_fasta(cand_p, candidates)
        _run_bath(["bathalign", "--mapali", template, "--outformat", "afa", "-o", res_p, model, cand_p],
                  "bathalign")
        return {h: s.replace(".", "-") for h, s in parse_fasta(res_p)}
    finally:
        for p in (cand_p, res_p):
            if path.exists(p):
                unlink(p)


def _merged_column_map(rows, shared, merged_cols):
    """Per column of a profile alignment, the merged-alignment column its shared references put
    there (majority vote), or None. shared: profile ref name -> merged ref header; merged_cols:
    merged ref header -> column of each residue."""
    width = len(next(iter(rows.values()))) if rows else 0
    votes = [defaultdict(int) for _ in range(width)]
    for name, merged in shared.items():
        row, cols, k = rows.get(name), merged_cols[merged], -1
        if row is None:
            continue
        for c, ch in enumerate(row):
            if ch != "-":
                k += 1
                if k < len(cols):
                    votes[c][cols[k]] += 1
    return [max(v, key=v.get) if v else None for v in votes]


_UPPER = bytes(range(65, 91))
_UPPER_FLAGS = bytes(1 if 65 <= i <= 90 else 0 for i in range(256))
_LETTERS_AND_GAP = bytes(range(65, 91)) + bytes(range(97, 123)) + b"-"
_GAP = ord("-")


def _match_columns(rows, ref_names):
    """Columns of a --mapali alignment holding a match state: some reference is uppercase there."""
    width = len(next(iter(rows.values()))) if rows else 0
    flags = 0
    for n in ref_names:
        if n in rows:
            mask = rows[n][:width].encode().translate(_UPPER_FLAGS)
            flags |= int.from_bytes(mask.ljust(width, b"\0"), "big")
    return list(map(bool, flags.to_bytes(width, "big")))


def _residues_on_match(row, match):
    """Residues of a profile row in match columns. bathalign writes match-state residues uppercase
    and insert or flank residues lowercase, so this is the row's uppercase letters plus any
    non-letter residue (a stop) that sits in a match column."""
    b = row.encode()
    n = len(b) - len(b.translate(None, _UPPER))
    if b.translate(None, _LETTERS_AND_GAP):
        n += sum(1 for c, ch in enumerate(row) if match[c] and ch != "-" and not ch.isalpha())
    return n


def _placement_columns(colmap, match):
    """Merged column of each match column of a profile, -1 elsewhere (for _placement_arrays)."""
    return np.array([m if t and m is not None else -1 for m, t in zip(colmap, match)], dtype=np.int64)


def _placement_arrays(row, columns):
    """A candidate's profile-row residues (uppercase bytes) and the merged column each takes, -1 for
    none: residues in match columns take their mapped column while columns keep increasing."""
    b = np.frombuffer(row.upper().encode(), dtype=np.uint8)
    at = np.flatnonzero(b != _GAP)
    cols = columns[at]
    # A residue keeps its column when it beats every earlier one; one that doesn't never moved
    # the bar, so the bar is the running maximum of the earlier columns.
    earlier = np.empty_like(cols)
    if len(cols):
        earlier[0] = -1
        earlier[1:] = np.maximum.accumulate(cols)[:-1]
    return b[at], np.where(cols > earlier, cols, -1)


def _placements(row, colmap, match):
    """(residue, merged column or None) for each residue of a candidate's profile row: residues in
    match columns take their mapped column while columns keep increasing; the rest get None."""
    chars, cols = _placement_arrays(row, _placement_columns(colmap, match))
    return [(chr(c), m if m >= 0 else None) for c, m in zip(chars.tolist(), cols.tolist())]


def _place_in_merged(merged_refs, placed):
    """Merged reference rows plus each candidate's residues at their merged columns. Residues
    without a column go into insertion columns after the last placed column (before the first
    for leading ones), laid out as bathalign lays out its own inserts."""
    return _lay_out(merged_refs, [
        (h, np.frombuffer("".join(r for r, _ in res).encode(), dtype=np.uint8),
         np.array([-1 if m is None else m for _, m in res], dtype=np.int64))
        for h, res in placed
    ])


def _lay_out(merged_refs, placed):
    """_place_in_merged on (header, residue bytes, merged column or -1) arrays."""
    width = len(merged_refs[0][1])
    slot_width = defaultdict(int)
    layouts = []
    for header, chars, cols in placed:
        put, ins, last = {}, defaultdict(bytearray), -1
        for ch, m in zip(chars.tobytes(), cols.tolist()):
            if m < 0:
                ins[last].append(ch)
            else:
                put[m] = ch
                last = m
        for slot, block in ins.items():
            slot_width[slot] = max(slot_width[slot], len(block))
        layouts.append((header, put, ins))

    # Output position of every merged column and insertion slot, laid out once for all rows.
    pos, slot_start, at = [], {-1: 0}, slot_width.get(-1, 0)
    for j in range(width):
        pos.append(at)
        at += 1
        if slot_width.get(j, 0):
            slot_start[j] = at
            at += slot_width[j]
    cuts = [j for j in range(width) if slot_width.get(j, 0)]

    def ref_row(s):
        parts, prev = ["-" * slot_width.get(-1, 0)], 0
        for j in cuts:
            parts += (s[prev:j + 1], "-" * slot_width[j])
            prev = j + 1
        parts.append(s[prev:width])
        return "".join(parts)

    def candidate_row(put, ins):
        buf = bytearray(b"-" * at)
        for m, ch in put.items():
            if m < width:
                buf[pos[m]] = ch
        for slot, block in ins.items():
            if slot in slot_start:
                buf[slot_start[slot]:slot_start[slot] + len(block)] = block
        return buf.decode()

    out = [(h, ref_row(s)) for h, s in merged_refs]
    out += [(h, candidate_row(put, ins)) for h, put, ins in layouts]
    return out


SHAKE_SEED = 6  # residues of exact match that propose an overlap
SHAKE_MIN_OVERLAP = 12  # residues a read must share with a contig to join it (a shorter read: all of it)
SHAKE_MISMATCH_RATE = 0.15  # differences allowed over that overlap (at least 2): variants, errors, alleles
SHAKE_PARTNERS = 3  # links a read needs from the reads sharing the most seeds with it
SHAKE_SEED_SAMPLE = 20  # reads looked up per seed when finding partners
SHAKE_EDGE_MISMATCH_RATE = 0.05  # differences allowed on a read-to-read link (at least 2); tight so chains cannot drift
SHAKE_STRAY_RESIDUES = 3  # an end block this short carries no alignment signal of its own
SHAKE_STRAY_GAP = 10  # columns that must separate it from the rest of the contig to count as stray


def _pull_stray_ends(cols):
    """bathalign can put the last 1-3 residues of a contig far from the rest, in columns nothing
    supports. Move such an end block next to its neighbours, repeatedly, so chained strays collapse."""
    cols = list(cols)
    n = len(cols)
    if n <= 2 * SHAKE_STRAY_RESIDUES:
        return cols
    moved = True
    while moved:
        moved = False
        for k in range(1, SHAKE_STRAY_RESIDUES + 1):  # left end: block cols[:k]
            if cols[k] - cols[k - 1] - 1 > SHAKE_STRAY_GAP and all(cols[i + 1] - cols[i] == 1 for i in range(k - 1)):
                cols[:k] = range(cols[k] - k, cols[k])
                moved = True
                break
        for k in range(1, SHAKE_STRAY_RESIDUES + 1):  # right end: block cols[n-k:]
            if cols[n - k] - cols[n - k - 1] - 1 > SHAKE_STRAY_GAP and all(cols[i + 1] - cols[i] == 1 for i in range(n - k, n - 1)):
                cols[n - k:] = range(cols[n - k - 1] + 1, cols[n - k - 1] + 1 + k)
                moved = True
                break
    return cols


def _build_contigs(reads):
    """Shake reads into contigs: the Rust version when sapphyre_tools has it, else the Python one;
    both give the same contigs and placements."""
    if shake_contigs is None:
        return _build_contigs_python(reads)
    contigs, at = shake_contigs([u for _, u in reads], SHAKE_SEED, SHAKE_MIN_OVERLAP, SHAKE_MISMATCH_RATE,
                                SHAKE_EDGE_MISMATCH_RATE, SHAKE_PARTNERS, SHAKE_SEED_SAMPLE)
    return contigs, {rid: p for (rid, _), p in zip(reads, at)}


def _build_contigs_python(reads):
    """Shake reads of one sample into contigs by sequence overlap.

    Reads vouch for each other: each distinct read is linked to the few reads sharing the most
    seeds with it when they overlap by >= SHAKE_MIN_OVERLAP residues (or the shorter read's whole
    length) with <= max(2, SHAKE_EDGE_MISMATCH_RATE) differences. A union-find with offsets turns
    the links into contigs and read positions; a link that contradicts positions already set is
    dropped. Then a contig that overlaps a longer contig with <= max(2, SHAKE_MISMATCH_RATE)
    differences takes its coordinates (allele copies share one layout), until nothing moves.
    Returns (contig sequences, {read: (contig, offset)})."""
    S, MIN, RATE = SHAKE_SEED, SHAKE_MIN_OVERLAP, SHAKE_MISMATCH_RATE
    by_seq = defaultdict(list)
    for rid, u in reads:
        by_seq[u].append(rid)
    seqs_r = sorted(by_seq, key=len, reverse=True)
    n = len(seqs_r)
    seeds = defaultdict(list)
    for r, u in enumerate(seqs_r):
        for i in range(len(u) - S + 1):
            seeds[u[i:i + S]].append((r, i))

    parent = list(range(n))
    off = [0] * n  # position of a read's start relative to its parent's start

    def find(x):
        path = []
        while parent[x] != x:
            path.append(x)
            x = parent[x]
        acc = 0
        for y in reversed(path):  # compress: point every read on the path straight at the root
            acc += off[y]
            off[y] = acc
            parent[y] = x
        return x

    def position(x):
        root = find(x)
        return root, (off[x] if x != root else 0)

    def mismatches(u, v, d):
        lo, hi = max(0, -d), min(len(u), len(v) - d)
        return hi - lo, sum(map(ne, u[lo:hi], v[lo + d:hi + d]))

    for a, u in enumerate(seqs_r):
        hits = Counter()
        for i in range(0, len(u) - S + 1, 3):
            for b, j in seeds[u[i:i + S]][:SHAKE_SEED_SAMPLE]:  # longest reads first: the best vouchers
                if b != a:
                    hits[(b, j - i)] += 1
        links = 0
        for (b, d), _ in hits.most_common():
            if links >= SHAKE_PARTNERS:
                break
            v = seqs_r[b]
            olap, mm = mismatches(u, v, d)
            if olap < min(MIN, len(u), len(v)) or mm > max(2, int(SHAKE_EDGE_MISMATCH_RATE * olap)):
                continue
            ra, pa = position(a)
            rb, pb = position(b)
            # seed u[i] == v[i + d], so v starts d residues before u
            if ra == rb:
                links += pb == pa - d  # already vouched for at the same offset
                continue
            parent[rb] = ra
            off[rb] = pa - d - pb
            links += 1

    groups = defaultdict(list)
    for r in range(n):
        root, pos = position(r)
        groups[root].append((r, pos))
    contigs, place = [], {}
    for members in groups.values():
        lo = min(p for _, p in members)
        length = max(p - lo + len(seqs_r[r]) for r, p in members)
        counts = [Counter() for _ in range(length)]
        for r, p in members:
            w = len(by_seq[seqs_r[r]])
            for i, ch in enumerate(seqs_r[r]):
                counts[p - lo + i][ch] += w
        ci = len(contigs)
        contigs.append("".join(c.most_common(1)[0][0] for c in counts))
        for r, p in members:
            for rid in by_seq[seqs_r[r]]:
                place[rid] = (ci, p - lo)
    members = defaultdict(list)
    for rid, (ci, _) in place.items():
        members[ci].append(rid)

    def fit(u, cons, offs):
        best = None
        for d, _ in offs.most_common(3):
            lo, hi = max(0, -d), min(len(u), len(cons) - d)
            m = hi - lo
            if m < min(MIN, len(u)):
                continue
            mm = sum(map(ne, u[lo:hi], cons[lo + d:hi + d]))
            if mm <= max(2, int(RATE * m)) and (best is None or (mm, -m) < (best[1], -best[2])):
                best = (d, mm, m)
        return best

    # Contig level: smallest first, a contig that fits a longer root contig moves into its
    # coordinates. One shared seed index finds candidates; passes repeat until nothing moves.
    seqs = list(contigs)
    parent = list(range(len(seqs)))
    owner = defaultdict(set)
    seed_at = defaultdict(dict)  # seed -> {contig: positions}

    def cindex(b, add=True):
        t = seqs[b]
        for i in range(len(t) - S + 1):
            k = t[i:i + S]
            if add:
                seed_at[k].setdefault(b, []).append(i)
                owner[k].add(b)
            else:
                seed_at[k].pop(b, None)

    for b in range(len(seqs)):
        cindex(b)
    # a contig that found no fit is checked again only when it or a candidate has grown since
    stamp = 0
    grown = [0] * len(seqs)
    checked = [-1] * len(seqs)
    changed = True
    while changed:
        changed = False
        for a in sorted((i for i in range(len(seqs)) if parent[i] == i), key=lambda i: len(seqs[i])):
            if parent[a] != a:
                continue
            u = seqs[a]
            useeds = [u[i:i + S] for i in range(len(u) - S + 1)]
            cand = set().union(*(owner.get(k, ()) for k in useeds)) if useeds else set()
            if grown[a] <= checked[a] and all(grown[b] <= checked[a] for b in cand):
                continue
            checked[a] = stamp
            # offsets to every candidate from one pass over u's seeds
            offs, ok = {}, {}
            for i, k in enumerate(useeds):
                for b, js in seed_at.get(k, {}).items():
                    if b not in ok:
                        ok[b] = b != a and parent[b] == b and len(seqs[b]) >= len(u)
                    if ok[b]:
                        c = offs.get(b)
                        if c is None:
                            c = offs[b] = Counter()
                        for j in js:
                            c[j - i] += 1
            best = None
            for b in sorted(cand):  # equal fits: the lowest contig index wins
                if b == a or parent[b] != b or len(seqs[b]) < len(u):
                    continue
                got = fit(u, seqs[b], offs[b])
                if got and (best is None or (got[1], -got[2]) < (best[2], -best[3])):
                    best = (b, *got)
            if not best:
                continue
            stamp += 1
            b, d = best[0], best[1]
            left = max(0, -d)
            right = max(0, d + len(u) - len(seqs[b]))
            if left or right:
                cindex(b, False)
                seqs[b] = u[:left] + seqs[b] + (u[len(u) - right:] if right else "")
                cindex(b)
                grown[b] = stamp
                for r in members[b]:
                    place[r] = (b, place[r][1] + left)
                d += left
            for r in members[a]:
                place[r] = (b, place[r][1] + d)
            members[b].extend(members.pop(a))
            parent[a] = b
            cindex(a, False)
            changed = True
    keep = [i for i in range(len(seqs)) if parent[i] == i]
    new = {k: n for n, k in enumerate(keep)}
    return [seqs[i] for i in keep], {r: (new[cc], o) for r, (cc, o) in place.items()}


def _shake_reads(records, tmpdir, gene, taxa):
    """Give reads that share sequence the same columns: shake them into contigs (_build_contigs),
    place each contig once against the references with bathalign, and lay every read out in its
    contig's columns. A contig is long, so bathalign sees sequence on both sides of an indel that a
    read alone may end at. Residues are never added or removed; a read whose contig cannot be laid
    out keeps its own row."""
    refs = [(h, s) for h, s in records if h.endswith(".")]
    reads = [(h, s.replace("-", "")) for h, s in records if not h.endswith(".")]
    if not refs or len(reads) < 2:
        return records
    width = len(refs[0][1])
    keep = [i for i in range(width) if any(s[i] != "-" for _, s in refs)]
    refs_in = [(h, "".join(s[i] for i in keep)) for h, s in refs]
    contigs, place = _build_contigs(reads)
    aligned = dict(hmm_align([(f"__contig{i}", c) for i, c in enumerate(contigs)], refs_in, tmpdir,
                             f"{gene}_shake", taxa))
    if not all(h in aligned for h, _ in refs_in):
        return records
    ccols = {}
    for i, c in enumerate(contigs):
        row = aligned.get(f"__contig{i}")
        cols = [k for k, ch in enumerate(row) if ch != "-"] if row else []
        if len(cols) == len(c):
            ccols[i] = _pull_stray_ends(cols)
    new_width = len(aligned[refs_in[0][0]])
    out = [(h, aligned[h]) for h, _ in refs_in]
    for h, s in records:
        if h.endswith("."):
            continue
        u = s.replace("-", "")
        ci, o = place[h]
        if ci not in ccols:
            return records
        row = ["-"] * new_width
        for k, ch in zip(ccols[ci][o:o + len(u)], u):
            row[k] = ch
        out.append((h, "".join(row)))
    return out


def _scratch_slug(gene, taxa):
    """Taxa+gene with only filename-safe characters, for BATH scratch names."""
    return "".join(c for c in f"{taxa or ''}{gene or ''}" if c.isalnum() or c in "_-.")


def _in_top_order(aligned, top_rank):
    """Reference rows put back in top/ order, in the slots references held. The cached template is
    sorted by name (bhmm_cache) so libraries can share its model; later stages read reference order
    as the library's ranking."""
    refs = sorted((r for r in aligned if r[0] in top_rank), key=lambda r: top_rank[r[0]])
    if not refs:
        return aligned
    it = iter(refs)
    return [next(it) if r[0] in top_rank else r for r in aligned]


def _group_rows(recs, candidates, merged_headers, target_dict, tmpdir, tag, cached=None):
    """(reference headers, cased rows) of one reference file's own profile alignment of the
    candidates, or None when none of its references is in the merged set. cached is the file's
    (template, model) from the bhmm cache, which skips FAMSA and bathbuild."""
    if not any(target_dict.get(h) in merged_headers for h, _ in recs):
        return None
    if cached:
        template, model = cached
        return [h for h, _ in parse_fasta(template, True)], _bath_align_cached(template, model, candidates, tmpdir, tag)
    if not _references_are_aligned(recs):
        recs = famsa_align(recs, 1)
    return [h for h, _ in recs], _bath_align_cased(recs, candidates, tmpdir, tag)


def _best_group_combine(candidates, merged_refs, group_rows, target_dict):
    """Lay each candidate out in the merged reference columns from the group profile placing the
    most of its residues on match states; group_rows holds _group_rows' result per group, in order."""
    merged_cols = {h: [i for i, ch in enumerate(s) if ch not in "-."] for h, s in merged_refs}
    profiles = []
    for result in group_rows:
        if result is None:
            continue
        ref_headers, rows = result
        shared = {h: target_dict[h] for h in ref_headers if target_dict.get(h) in merged_cols}
        if not shared:
            continue
        match = _match_columns(rows, ref_headers)
        columns = _placement_columns(_merged_column_map(rows, shared, merged_cols), match)
        profiles.append((rows, columns, match))
    if not profiles:
        return None
    placed = []
    for header, _ in candidates:
        rows, columns, _ = max(profiles, key=lambda p: _residues_on_match(p[0].get(header, ""), p[2]))
        placed.append((header, *_placement_arrays(rows.get(header, ""), columns)))
    return _lay_out(merged_refs, placed)


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def align(path_to_candidates, path_to_references, realign=False, famsa_threads=1, gene_name=None, taxa=None):
    """Align candidate sequences against references using bathalign.

    If references are not already aligned (different lengths) or *realign* is
    True, they are first aligned with FAMSA.

    Args:
        path_to_candidates: Path to candidate sequences FASTA file.
        path_to_references: Path to reference sequences FASTA file.
        realign: Force realignment of references even if already aligned.
        famsa_threads: Number of threads for FAMSA reference alignment.
        gene_name: Optional gene identifier; forwarded to hmm_align so its
            scratch files don't collide across concurrent workers.
        taxa: Optional taxa identifier; combined with gene_name for the
            scratch tag so concurrent runs of the same gene across taxa
            don't collide.

    Returns:
        List of (header, sequence) tuples for all aligned sequences.
    """
    candidates = list(parse_fasta(path_to_candidates))
    references = list(parse_fasta(path_to_references, True))

    if realign or not _references_are_aligned(references):
        references = famsa_align(references, famsa_threads)

    references = delete_empty_columns(references)

    aligned = hmm_align(candidates, references, get_temp_dir(), gene_name, taxa)

    return aligned


# ---------------------------------------------------------------------------
# Internal helpers used by the Aligner class / main
# ---------------------------------------------------------------------------

_pool_aligner = None


def _is_coord_span(token: str) -> bool:
    """Return True when token matches genomic span format ``start-end``."""
    left, sep, right = token.partition("-")
    return bool(sep) and left.isdigit() and right.isdigit()


def _drop_gene_outputs(aa_path, temp_nt_path=None):
    """Remove a gene's AA alignment (plain or gzipped) and its temporary NT handoff."""
    for stale in (aa_path, aa_path + ".gz", temp_nt_path):
        if stale:
            try:
                unlink(stale)
            except OSError:
                pass


def _make_exon_header(header: str, exon_index: int) -> str:
    """Build a split-exon header by inserting ``_E{n}`` into the NODE field."""
    fields = header.split("|")
    if len(fields) >= 4:
        fields[3] = f"{fields[3]}_E{exon_index}"
    else:
        return f"{header}_E{exon_index}"
    return "|".join(fields)


def _candidate_header_fields(header: str) -> list[str]:
    """Return header fields with optional genomic coord/strand suffix removed."""
    fields = header.split("|")
    if len(fields) >= 6 and _is_coord_span(fields[-2]) and fields[-1] in {"+", "-"}:
        return fields[:-2]
    return fields


def _resolve_gz(p: str) -> str:
    """Return ``p`` or ``p + '.gz'`` if only the gzipped variant exists."""
    if not path.exists(p) and path.exists(p + ".gz"):
        return p + ".gz"
    return p


def _parse_frame(hdr_fields: list[str]) -> int:
    """Return the integer frame from a header field list, defaulting to 1."""
    if len(hdr_fields) > 4 and hdr_fields[4].lstrip("-").isdigit():
        return int(hdr_fields[4])
    return 1


def _exon_residue_mapping(exons, drops):
    """Build the kept-residue list and orig-index-to-exon-index map for one record."""
    all_res = {r for s, c in exons for r in range(s, s + c)}
    kept = sorted(all_res - drops)
    o2e = {}
    for ei, (s, c) in enumerate(exons):
        for r in range(s, s + c):
            if r not in drops:
                o2e[r] = ei
    return kept, o2e


def _sort_records_by_input_order(
    records: list[tuple[str, str]],
    input_order: dict[str, int],
) -> list[tuple[str, str]]:
    """Return records sorted by original input header order."""
    return [
        r for _, r in sorted(
            enumerate(records),
            key=lambda item: (input_order.get(item[1][0], float("inf")), item[0]),
        )
    ]


def _sort_candidates_by_start(records: list[tuple[str, str]]) -> list[tuple[str, str]]:
    """Return records with the candidate block ordered by aligned start.

    References (``header`` ending in ``.``) keep their leading position and
    relative order. Must be applied *after* cull_columns: the per-sequence
    culls move a candidate's first residue, so an order established on the
    pre-cull alignment no longer holds once the culls are applied.
    """
    references = [r for r in records if r[0].endswith(".")]
    candidates = [r for r in records if not r[0].endswith(".")]
    candidates.sort(key=lambda x: find_index_pair(x[1], "-")[0])
    return references + candidates


def _init_pool_worker(aligner_instance):
    global _pool_aligner
    _pool_aligner = aligner_instance


def _pool_align_gene(gene):
    try:
        return _pool_aligner.align(gene)
    except Exception:
        logerr(f"Error aligning {gene}")
        return False


def _pool_gene_part(job):
    """A grouped gene's merged-reference FAMSA ("merged", gene) or one group's profile alignment
    ("group", gene, k), pickled to scratch; returns (job, pickle path), or (job, False) on error."""
    kind, gene = job[0], job[1]
    try:
        if kind == "merged":
            out = _pool_aligner.merged_references(gene)
        else:
            out = _pool_aligner.align_group(gene, job[2])
        with NamedTemporaryFile("wb", dir=_pool_aligner.tmpdir, prefix=f"{kind}_", suffix=".pkl", delete=False) as fp:
            pickle.dump(out, fp)
        return job, fp.name
    except Exception:
        logerr(f"Error aligning {gene}")
        return job, False


def _pool_job(job):
    """An ordinary gene ("gene", gene) or a part of a grouped one; returns (job, result)."""
    if job[0] == "gene":
        return job, _pool_align_gene(job[1])
    return _pool_gene_part(job)


def _run_split_jobs(pool, genes, group_counts, aa_path):
    """Align genes on the pool with each grouped gene split into its merged-reference FAMSA and one
    job per reference file, heaviest first (reference files x candidate file size); a grouped gene
    is finished once all its parts are in. Returns each gene's align() result."""
    def weight(gene):
        return group_counts.get(gene, 1) * path.getsize(_resolve_gz(aa_path.format(gene)))

    jobs = []
    for gene in sorted(genes, key=weight, reverse=True):
        if gene in group_counts:
            jobs.append(("merged", gene))
            jobs += [("group", gene, k) for k in range(group_counts[gene])]
        else:
            jobs.append(("gene", gene))

    parts = {gene: [None] * (n + 1) for gene, n in group_counts.items()}  # merged, then group k
    left = {gene: n + 1 for gene, n in group_counts.items()}
    results, finishing = [], []
    for job, result in pool.imap_unordered(_pool_job, jobs):
        kind, gene = job[0], job[1]
        if kind == "gene":
            results.append(result)
            continue
        parts[gene][0 if kind == "merged" else job[2] + 1] = result
        left[gene] -= 1
        if left[gene]:
            continue
        if all(parts[gene]):
            finishing.append(pool.apply_async(_pool_finish_gene, (gene, parts[gene])))
        else:
            results.append(False)
            for p in parts[gene]:
                if p and path.exists(p):
                    unlink(p)
    return results + [f.get() for f in finishing]


def _pool_finish_gene(gene, part_paths):
    """align() for a grouped gene from its pickled merged references and group rows, removing them."""
    try:
        parts = []
        for p in part_paths:
            with open(p, "rb") as fp:
                parts.append(pickle.load(fp))
        return _pool_aligner.align(gene, parts[0], parts[1:])
    except Exception:
        logerr(f"Error aligning {gene}")
        return False
    finally:
        for p in part_paths:
            if path.exists(p):
                unlink(p)


# ---------------------------------------------------------------------------
# Aligner class — orchestrates per-gene alignment
# ---------------------------------------------------------------------------

class Aligner:
    def __init__(
        self,
        is_genome,
        gene_finding_mode,
        aa_path,
        nt_path,
        aa_result_path,
        nt_result_path,
        reference_input,
        available_processes,
        tmpdir,
        compress,
        verbose,
        debug,
        table,
        disable_column_cull,
        log_dir,
        realign=False,
        famsa_threads=1,
        taxa="",
        is_second_run=False,
        bhmm_folder=None,
        top_members=None,
        bhmm_members=None,
    ):
        self.aa_path = aa_path
        self.nt_path = nt_path
        self.aa_result_path = aa_result_path
        self.nt_result_path = nt_result_path
        self.gene_finding_mode = gene_finding_mode
        self.available_processes = available_processes
        self.reference_input = reference_input
        self.is_genome = is_genome
        self.compress = compress
        self.tmpdir = tmpdir
        self.verbose = verbose
        self.debug = debug
        self.table = table
        self.disable_column_cull = disable_column_cull
        self.log_dir = log_dir
        self.realign = realign
        self.famsa_threads = famsa_threads
        self.taxa = taxa
        self.is_second_run = is_second_run
        self.bhmm_folder = bhmm_folder
        self.top_members = top_members  # sealed top's files by name, None when loose
        self.bhmm_members = bhmm_members  # sealed bhmm's files by name, None when loose
        self._group_refs = None  # per-process index of iteration<N>_<gene>_group<k> reference files

    def _ref_exists(self, ref_path):
        """Whether a reference file is there, loose or inside a sealed top."""
        if self.top_members is None:
            return path.exists(ref_path)
        return path.basename(ref_path) in self.top_members

    def _resolve_ref(self, ref_path):
        """ref_path, or its .gz variant when only that exists."""
        if not self._ref_exists(ref_path) and self._ref_exists(ref_path + ".gz"):
            return ref_path + ".gz"
        return ref_path

    def _ref_records(self, ref_path):
        """Records of a reference file, read from disk or in place from a sealed top."""
        if self.top_members is None:
            return parse_fasta(ref_path, True)
        data = read_member(*self.top_members[path.basename(ref_path)])
        if ref_path.endswith(".gz"):
            data = isal_gzip.decompress(data)
        return ((record.id, record.seq) for record in parse_fastx_string(data.decode()))

    def _scratch_copy(self, name, data, scratch):
        """Write a cache file to scratch for bathalign, unpacking a gzipped template."""
        if name.endswith(".afa.gz"):
            data = isal_gzip.decompress(data)
            name = name.removesuffix(".gz")
        with NamedTemporaryFile(
            dir=self.tmpdir, prefix="bhmm_", suffix="_" + name, delete=False
        ) as fp:
            scratch.append(fp.name)
            fp.write(data)
        return fp.name

    def _cached_profile(self, gene, scratch):
        """A gene's cached (template, model) paths or None; a gzipped template or copies out of a
        sealed bhmm are added to scratch."""
        table = str(self.table or 1)
        if self.bhmm_members is None:
            cached = lookup(self.bhmm_folder, gene, table)
            if not cached or not cached[0].endswith(".gz"):
                return cached
            with open(cached[0], "rb") as fp:
                return self._scratch_copy(path.basename(cached[0]), fp.read(), scratch), cached[1]
        template, model = map(path.basename, entry_paths(self.bhmm_folder, gene, table))
        if template not in self.bhmm_members:
            template = template.removesuffix(".gz")
        if model not in self.bhmm_members:
            model = model.removesuffix(".gz")
        if template not in self.bhmm_members or model not in self.bhmm_members:
            return None
        # bathalign needs real files, so the pair goes to scratch for this gene.
        return tuple(
            self._scratch_copy(name, read_member(*self.bhmm_members[name]), scratch)
            for name in (template, model)
        )

    def _group_ref_paths(self, gene, ref_dir, suffix):
        """Sorted ``iteration<N>_<gene>_group<k><suffix>[.gz]`` paths in ``ref_dir``.

        The directory is listed once per process rather than globbed per gene.
        The pattern is anchored at both ends, so each name maps to one gene.
        """
        if self._group_refs is None:
            group_name_re = re.compile(
                rf"^iteration\d+_(.*)_group\d+{re.escape(suffix)}(?:\.gz)?$"
            )
            self._group_refs = defaultdict(list)
            names = listdir(ref_dir or ".") if self.top_members is None else self.top_members
            for name in sorted(names):
                m = group_name_re.match(name)
                if m:
                    self._group_refs[m.group(1)].append(path.join(ref_dir, name))
        return self._group_refs.get(gene, [])

    def output_sequences(
        self,
        aa_output_path,
        nt_source_path,
        nt_output_path,
        aligned_sequences,
        reinsertions,
        gene,
        original_headers,
        targets,
        candidate_input_order,
    ):
        output = []
        references = []
        for header, seq in aligned_sequences:
            if header.endswith("."):
                references.append((header, seq))
                continue

            if header in targets:
                header = targets[header]
                references.append((header, seq))
                continue

            if header in original_headers:
                header = original_headers[header]
            else:
                continue

            if header in reinsertions:
                for insertion_header in reinsertions[header]:
                    output.append((insertion_header, seq))
                    
                    
                    
            output.append((header, seq))

        if self.is_genome:
            output = _sort_records_by_input_order(output, candidate_input_order)

        result_path = aa_output_path.format(gene)
        nt_cull_map = {}
        gff_cull_map = {}
        column_cull_ran = not self.disable_column_cull

        # The NT FASTA is read up to three times (cull, low-complexity, codon
        # rewrite) and they all point at the same file - parse it once.
        nt_records_cache = None
        if self.is_genome:
            nt_src = _resolve_gz(nt_source_path.format(gene))
            if path.exists(nt_src):
                nt_records_cache = list(parse_fasta(nt_src))

        if column_cull_ran:
            pre_cull_candidates = {header for header, _ in output}

            cull_nt_seqs = None
            if nt_records_cache is not None:
                cull_nt_seqs = {
                    h: s for h, s in nt_records_cache if h in pre_cull_candidates
                }

            final_records, nt_cull_map, gff_cull_map, gff_intron_split_map, exon_split_map = cull_columns(
                references + output,
                nt_seqs=cull_nt_seqs,
                debug=self.debug,
                log_dir=self.log_dir,
            )
            post_cull_headers = {header for header, _ in final_records}
            kicked_headers = pre_cull_candidates - post_cull_headers
        else:
            final_records = references + output
            gff_intron_split_map = {}
            exon_split_map = {}
            kicked_headers = set()
            
        # No exon cut in the reconcile second run: drop the split maps at the
        # source so nothing downstream (AA/NT _E split, the line-482 rewrite, or
        # the GFF intron split) can fire.
        if self.is_second_run:
            exon_split_map = {}
            gff_intron_split_map = {}
        elif self.gene_finding_mode == "normal" and not self.is_genome:
            # Reads only, after the culls, so it only moves residues the culls kept.
            final_records = _shake_reads(final_records, self.tmpdir, gene, self.taxa or None)

        # Low-complexity nucleotide scan
        if self.is_genome and nt_records_cache is not None:
            candidate_headers = {
                header for header, _ in final_records if not header.endswith(".")
            }
            if candidate_headers:
                lc_kicked = set()
                for header, seq in nt_records_cache:
                    if header not in candidate_headers:
                        continue
                    if is_low_complexity_nt(seq):
                        lc_kicked.add(header)
                if lc_kicked:
                    logv(f"{gene}: removed {len(lc_kicked)} low-complexity sequence(s)", level=2)
                    final_records = [
                        (h, s) for h, s in final_records if h not in lc_kicked
                    ]
                    kicked_headers |= lc_kicked
                    if self.debug and self.log_dir:
                        log_path = path.join(
                            str(self.log_dir), "aligner_low_complexity.log"
                        )
                        try:
                            makedirs(str(self.log_dir), exist_ok=True)
                            with open(log_path, "a") as fp:
                                for header in sorted(lc_kicked):
                                    fp.write(f"{gene},{header}\n")
                        except OSError as e:
                            print(
                                f"Warning: failed to append low-complexity log "
                                f"for {gene}: {e}"
                            )

        # cull_columns drops residues per sequence -- a read whose stray
        # leading block is culled starts much further right than the pre-cull
        # sort assumed -- so reads are ordered by start here, on the final
        # sequences. Genome keeps its input order.
        if not self.is_genome:
            final_records = _sort_candidates_by_start(final_records)

        gff_culls = {}
        gff_intron_culls = {}
        temp_nt = None
        if has_non_refrence_entry(final_records):
            write_fasta(aa_output_path.format(gene), final_records, self.compress)

            nt_path = _resolve_gz(nt_source_path.format(gene))
            nt_out = nt_output_path.format(gene)
            nt_path_for_codon = nt_path
            kept_headers = {
                header for header, _ in final_records if not header.endswith(".")
            }
            adjusted_nt = None
            if column_cull_ran:
                # Source the NT records from the cache when we have it; fall
                # back to a fresh parse otherwise (non-genome paths skip the
                # cache entirely).
                nt_iter = (
                    iter(nt_records_cache)
                    if nt_records_cache is not None
                    else parse_fasta(nt_path)
                )
                adjusted_nt = []
                for header, seq in nt_iter:
                    if header not in kept_headers:
                        continue
                    drops = nt_cull_map.get(header)
                    if drops:
                        # One-pass codon trim: build a kept-codon list directly
                        # instead of allocating then popping by descending index.
                        drop_set = set(drops)
                        n_codons = (len(seq) + 2) // 3
                        seq = "".join(
                            seq[i * 3 : i * 3 + 3]
                            for i in range(n_codons)
                            if i not in drop_set
                        )
                    adjusted_nt.append((header, seq))

                # Split AA and NT entries for sequences with internal introns.
                # The _E1/_E2 exon cut must never run in the reconcile second
                # run, for any alignment path.
                if exon_split_map and not self.is_second_run:
                    min_exon_res = 10
                    orig_res_count = {h: len(s) - s.count("-") for h, s in output}
                    split_final = []
                    for header, aa_seq in final_records:
                        if header not in exon_split_map:
                            split_final.append((header, aa_seq))
                            continue
                        exons = exon_split_map[header]
                        drops = nt_cull_map.get(header, set())

                        kept_orig_indices, orig_to_exon = _exon_residue_mapping(
                            exons, drops
                        )

                        n_exons = len(exons)
                        exon_aa_chars = [[] for _ in range(n_exons)]
                        kept_idx = 0
                        for col, ch in enumerate(aa_seq):
                            if ch != "-":
                                if kept_idx < len(kept_orig_indices):
                                    orig_r = kept_orig_indices[kept_idx]
                                    ei = orig_to_exon.get(orig_r, 0)
                                    exon_aa_chars[ei].append((col, ch))
                                kept_idx += 1

                        frame_val = _parse_frame(header.split("|"))
                        emit_order = list(range(n_exons))
                        if frame_val < 0:
                            emit_order = emit_order[::-1]

                        for ei in range(n_exons):
                            if len(exon_aa_chars[ei]) < min_exon_res:
                                exon_aa_chars[ei] = []

                        non_empty_count = sum(1 for ei in range(n_exons) if exon_aa_chars[ei])
                        use_split_headers = non_empty_count > 1

                        if not use_split_headers:
                            gff_intron_split_map.pop(header, None)

                        # a dropped exon leaves the GFF too: rebuild the edge trim and intron gaps from the survivors
                        survivors = [ei for ei in range(n_exons) if exon_aa_chars[ei]]
                        if not survivors:
                            kicked_headers.add(header)
                        elif len(survivors) < n_exons and header in orig_res_count:
                            spans = []
                            for ei in survivors:
                                kept = [r for r in kept_orig_indices if orig_to_exon.get(r) == ei]
                                spans.append((kept[0], kept[-1]))
                            gff_cull_map[header] = (spans[0][0], orig_res_count[header] - spans[-1][1] - 1)
                            if use_split_headers:
                                gff_intron_split_map[header] = [
                                    (a[1] + 1, b[0] - a[1] - 1) for a, b in zip(spans, spans[1:])
                                ]

                        label = 0
                        for ei in emit_order:
                            if not exon_aa_chars[ei]:
                                continue
                            label += 1
                            cols_in_exon = {c for c, _ in exon_aa_chars[ei]}
                            exon_seq_chars = [
                                "-" if ch != "-" and col not in cols_in_exon else ch
                                for col, ch in enumerate(aa_seq)
                            ]
                            if use_split_headers:
                                exon_header = _make_exon_header(header, label)
                            else:
                                exon_header = header
                            split_final.append((exon_header, "".join(exon_seq_chars)))

                    final_records = split_final
                    if not self.is_genome:
                        final_records = _sort_candidates_by_start(final_records)

                    # Split adjusted NT the same way.
                    split_nt = []
                    for header, nt_seq in adjusted_nt:
                        orig_header = header
                        if orig_header not in exon_split_map:
                            split_nt.append((header, nt_seq))
                            continue
                        exons = exon_split_map[orig_header]
                        drops = nt_cull_map.get(orig_header, set())

                        kept_orig_indices, orig_to_exon = _exon_residue_mapping(
                            exons, drops
                        )

                        codons = [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]
                        n_exons = len(exons)
                        exon_codons = [[] for _ in range(n_exons)]
                        for ci, orig_r in enumerate(kept_orig_indices):
                            if ci < len(codons):
                                ei = orig_to_exon.get(orig_r, 0)
                                exon_codons[ei].append(codons[ci])

                        nt_frame_val = _parse_frame(orig_header.split("|"))
                        nt_emit_order = list(range(n_exons))
                        if nt_frame_val < 0:
                            nt_emit_order = nt_emit_order[::-1]

                        nt_non_empty = sum(1 for ei in range(n_exons) if len(exon_codons[ei]) >= min_exon_res)
                        for ei in range(n_exons):
                            if len(exon_codons[ei]) < min_exon_res:
                                exon_codons[ei] = []
                        nt_use_split = nt_non_empty > 1

                        nt_label = 0
                        for ei in nt_emit_order:
                            if not exon_codons[ei]:
                                continue
                            nt_label += 1
                            if nt_use_split:
                                exon_header = _make_exon_header(orig_header, nt_label)
                            else:
                                exon_header = orig_header
                            split_nt.append((exon_header, "".join(exon_codons[ei])))

                    adjusted_nt = split_nt

                with NamedTemporaryFile(dir=self.tmpdir, delete=False) as temp_nt:
                    nt_path_for_codon = temp_nt.name

                # Rewrite the AA output if splits were applied.
                if exon_split_map:
                    write_fasta(aa_output_path.format(gene), final_records, self.compress)
                    result_path = aa_output_path.format(gene)
            else:
                # Reuse the cached parse when available; fall back to a fresh
                # parse otherwise (non-genome paths skip the cache entirely).
                nt_iter = (
                    iter(nt_records_cache)
                    if nt_records_cache is not None
                    else parse_fasta(nt_path)
                )
                adjusted_nt = [
                    (header, seq)
                    for header, seq in nt_iter
                    if header in kept_headers
                ]
                with NamedTemporaryFile(dir=self.tmpdir, delete=False) as temp_nt:
                    nt_path_for_codon = temp_nt.name

            aa_candidate_headers = [
                header for header, _ in final_records if not header.endswith(".")
            ]
            adjusted_nt_by_header = {header: seq for header, seq in adjusted_nt}
            missing_nt_headers = [
                header
                for header in aa_candidate_headers
                if header not in adjusted_nt_by_header
            ]
            if missing_nt_headers:
                logv(f"ERROR CAUGHT in {gene}: {len(missing_nt_headers)} AA header(s) are missing from the NT handoff after filtering", level=0)
                _drop_gene_outputs(result_path, nt_path_for_codon if temp_nt is not None else None)
                return False, {}, {}

            adjusted_nt = [
                (header, adjusted_nt_by_header[header]) for header in aa_candidate_headers
            ]
            write_fasta(nt_path_for_codon, adjusted_nt, False)

            if not codon_map_align_nt(
                result_path,
                nt_path_for_codon,
                nt_out,
                self.table,
                self.verbose,
                self.compress,
            ):
                # an AA alignment with no NT would pass through every later stage half-made
                logv(f"ERROR CAUGHT in {gene}: codon mapping failed, gene dropped", level=0)
                _drop_gene_outputs(result_path, nt_path_for_codon if temp_nt is not None else None)
                return True, {}, {}

            if not self.is_genome:
                if temp_nt is not None:
                    try:
                        unlink(nt_path_for_codon)
                    except OSError:
                        pass
                return True, {}, {}

            seen_orig_headers = set()
            for header, _ in final_records:
                if header.endswith("."):
                    continue
                parts = _candidate_header_fields(header)
                if len(parts) < 5:
                    continue
                node_field = parts[3]
                orig_node_field = re.sub(r"_E\d+$", "", node_field)
                is_split = orig_node_field != node_field
                if is_split:
                    orig_header = header.replace(node_field, orig_node_field)
                    if orig_header in seen_orig_headers:
                        continue
                    seen_orig_headers.add(orig_header)
                else:
                    orig_header = header

                gene_name = parts[0]
                node_name = orig_node_field
                frame = parts[4]
                if not frame.lstrip("-").isdigit():
                    continue

                culls = gff_cull_map.get(orig_header)
                if culls:
                    gff_culls[(gene_name, node_name, frame)] = culls

                intron_splits = gff_intron_split_map.get(orig_header)
                if intron_splits:
                    gff_intron_culls[(gene_name, node_name, frame)] = intron_splits

            for header in kicked_headers:
                parts = _candidate_header_fields(header)
                if len(parts) < 5:
                    continue
                node_field = parts[3]
                gene_name = parts[0]
                node_name = node_field
                frame = parts[4]
                if not frame.lstrip("-").isdigit():
                    continue
                gff_culls[(gene_name, node_name, frame)] = None

        if temp_nt is not None:
            try:
                unlink(nt_path_for_codon)
            except OSError:
                pass

        return True, gff_culls, gff_intron_culls

    def _ref_paths(self, gene):
        """A gene's reference files: its primary one, then its iteration groups' in sorted order."""
        reference_gene_path = self._resolve_ref(self.reference_input.format(gene))
        ref_dir = path.dirname(self.reference_input)
        suffix = path.basename(self.reference_input).replace("{}", "")
        if not self._ref_exists(reference_gene_path):
            raise FileNotFoundError(
                f"No primary reference file for gene {gene!r} at "
                f"{reference_gene_path}"
            )
        ref_paths = [reference_gene_path]
        base_variants = {reference_gene_path, reference_gene_path + ".gz",
                         reference_gene_path.removesuffix(".gz")}
        for p in self._group_ref_paths(gene, ref_dir, suffix):
            if p not in base_variants:
                ref_paths.append(p)
        return ref_paths

    def ref_count(self, gene):
        """How many reference files a gene aligns against; 1 when its primary is missing (align reports it)."""
        try:
            return len(self._ref_paths(gene))
        except FileNotFoundError:
            return 1

    def merged_references(self, gene):
        """A grouped gene's merged reference set aligned with FAMSA, as align() aligns it."""
        references = self._gene_inputs(gene)[5]
        return famsa_align(references, self.famsa_threads)

    def align_group(self, gene, k):
        """_group_rows for a gene's k-th reference file (0 is its primary), from its cached model when there is one."""
        candidates, _, target_dict, _, _, references, group_alns, _, _ = self._gene_inputs(gene)
        key = path.basename(self._ref_paths(gene)[k]).removesuffix(".gz")
        key = key.removesuffix(path.basename(self.reference_input).replace("{}", ""))
        scratch = []
        try:
            return _group_rows(
                group_alns[k], candidates, {h for h, _ in references}, target_dict, self.tmpdir,
                f"{_scratch_slug(gene, self.taxa or None)}_g{k}", self._cached_profile(key, scratch),
            )
        finally:
            for scratch_path in scratch:
                unlink(scratch_path)

    def align(self, gene, merged_refs=None, group_rows=None):
        """Align a gene and write its outputs; a grouped gene's merged references and group rows
        can come in precomputed (from merged_references and align_group)."""
        (candidates, original_headers, target_dict, reinsertions, candidate_input_order,
         references, group_alns, subgroups_merged, force_realign) = self._gene_inputs(gene)

        # Iteration 1 reuses the model hmmsearch built from this same
        # top/<gene>.aln.fa, and takes its references from the template that
        # model was built from so --mapali's checksum still matches. A merged
        # or realigned reference set (iteration 2, --realign) has its own
        # columns, so it always builds its own model.
        cached_template = cached_model = None
        scratch = []
        try:
            cached = None if force_realign else self._cached_profile(gene, scratch)

            if merged_refs is not None:
                references = merged_refs
            elif cached:
                cached_template, cached_model = cached
                top_rank = {h.split(" ", 1)[0]: i for i, (h, _) in enumerate(references)}
                references = list(parse_fasta(cached_template, True))
            elif force_realign or not _references_are_aligned(references):
                # Align references with FAMSA if they aren't already aligned.
                references = famsa_align(references, self.famsa_threads)
            else:
                references = delete_empty_columns(references)

            # Merged iteration groups: one profile averaging divergent groups leaves much of a
            # candidate unaligned, so each candidate goes against its best group's own profile.
            aligned_sequences = None
            if subgroups_merged and self.gene_finding_mode == "multi":
                if group_rows is None:
                    group_rows = [self.align_group(gene, k) for k in range(len(group_alns))]
                aligned_sequences = _best_group_combine(candidates, references, group_rows, target_dict)
            # Pass 1: single-pass bathalign of candidates against the reference
            # profile -- the original reconcile alignment. Same tmpfs path so BATH
            # scratch doesn't hit a slow disk; gene+taxa avoids scratch collisions.
            if aligned_sequences is None:
                aligned_sequences = hmm_align(
                    candidates,
                    references,
                    self.tmpdir,
                    gene,
                    self.taxa or None,
                    cached_model,
                    cached_template,
                )
                if cached_template:
                    aligned_sequences = _in_top_order(aligned_sequences, top_rank)
        finally:
            for scratch_path in scratch:
                unlink(scratch_path)

        if self.is_second_run and self.gene_finding_mode == "multi":
            aligned_sequences = _hmm_rebuild_align(
                aligned_sequences, candidates, self.tmpdir, gene, self.taxa or None,
            )

        return self.output_sequences(
            self.aa_result_path,
            self.nt_path,
            self.nt_result_path,
            aligned_sequences,
            reinsertions,
            gene,
            original_headers,
            target_dict,
            candidate_input_order,
        )

    def _gene_inputs(self, gene):
        """A gene's deduplicated candidates and gathered references: (candidates, original_headers,
        target_dict, reinsertions, candidate_input_order, references, group_alns, subgroups_merged,
        force_realign). Deterministic, so every job for a gene sees the same candidate ids."""
        candidates = []
        this_aa_path = _resolve_gz(self.aa_path.format(gene))

        original_headers = {}
        target_dict = {}
        reinsertions = defaultdict(list)
        candidate_input_order = {}

        primary = {}
        sequence_index = 0
        input_index = 0
        for header, seq in parse_fasta(this_aa_path):
            if header.endswith("."):
                target_dict[_candidate_header_fields(header)[2]] = header
                continue

            input_index += 1
            candidate_input_order[header] = input_index
            seqhash = xxh3_64(seq.encode()).intdigest()
            if seqhash not in primary:
                primary[seqhash] = header
            else:
                reinsertions[primary[seqhash]].append(header)
                continue

            sequence_index += 1
            original_headers[str(sequence_index)] = header
            candidates.append((str(sequence_index), seq))

        references = []
        ref_paths = self._ref_paths(gene)
        subgroups_merged = len(ref_paths) > 1
        force_realign = self.realign or subgroups_merged

        MAX_MERGED_REFS_TOTAL = 300
        num_files = len(ref_paths) or 1
        merged_per_file_cap = (
            max(1, MAX_MERGED_REFS_TOTAL // num_files) if subgroups_merged else None
        )

        seen_headers = set()
        group_alns = []  # each reference file's own alignment, for best-group placement
        for ref_path in ref_paths:
            file_count = 0
            file_recs = []
            if subgroups_merged:
                group_alns.append(file_recs)
            for header, seq in self._ref_records(ref_path):
                header = header.split(" ", 1)[0]
                if subgroups_merged:
                    file_recs.append((header, seq))
                    if file_count >= merged_per_file_cap:
                        continue
                if header in seen_headers:
                    continue
                seen_headers.add(header)

                if force_realign:
                    seq = seq.replace("-", "")

                if not force_realign:
                    references.append((header, seq))
                    file_count += 1
                    continue

                if header not in target_dict:
                    if self.gene_finding_mode != "multi":
                        continue
                    base_name = header.replace(gene + "_", "")
                    new_header = f"{gene}|{base_name}|{header}|."
                    target_dict[header] = new_header

                references.append((target_dict[header], seq))
                file_count += 1

            if subgroups_merged and len(references) >= MAX_MERGED_REFS_TOTAL:
                break

        return (candidates, original_headers, target_dict, reinsertions, candidate_input_order,
                references, group_alns, subgroups_merged, force_realign)


# ---------------------------------------------------------------------------
# CLI main
# ---------------------------------------------------------------------------

def main(args, is_genome, is_second_run):
    input_folder = args.INPUT

    orthoset_input = args.orthoset_input
    chosen_orthoset = args.orthoset
    # Orthoset is only required for the first run. The reconcile second run
    # aligns the flat combined output and resolves references from its own
    # top/ folder, so only resolve the orthoset path when one was provided.
    orthoset_path = (
        get_orthoset(orthoset_input, chosen_orthoset, input_folder)
        if chosen_orthoset
        else None
    )
    # Reconcile (is_second_run=True) hands us a flat combined output as
    # input_folder -- aa/, nt/, align/ all live directly under it without
    # the per-orthoset / iteration<N> nesting that run_root would impose.
    # Use the input folder verbatim in that case; normal pipeline runs
    # still resolve via run_root for the genome iteration<N>/ layout.
    if is_second_run:
        orthoset_root = input_folder
    else:
        orthoset_root = run_root(input_folder, chosen_orthoset)
    base = path.basename(input_folder)

    logv(f"Processing: {base}", level=0)

    orthoset_ref_sources = [
        ("final", "{}.aln.fa"),
        ("cleaned", "{}.aln.fa"),
        ("trimmed", "{}.aln.fa"),
        ("aln", "{}.aln.fa"),
        ("raw", "{}.fa"),
    ]

    reference_input = None
    top_path = path.join(orthoset_root, "top")
    bhmm_path = cache_dir(orthoset_root)
    # Sealed top and bhmm are read in place from their tars, never unpacked.
    top_members = flat_members(top_path)
    bhmm_members = flat_members(bhmm_path)

    def _reseal():
        # Only does work for a folder that arrived loose.
        seal_flat(top_path)
        seal_flat(bhmm_path)

    if path.exists(top_path):
        reference_input = path.join(top_path, "{}.aln.fa")
    elif orthoset_path is not None:
        for source, template in orthoset_ref_sources:
            ref_path = path.join(orthoset_path, source)
            if path.exists(ref_path):
                reference_input = path.join(ref_path, template)
                break

    if reference_input is None:
        logerr(f"No reference alignment source found under {orthoset_root}/top or the orthoset. Please make sure Makeref and Reporter have run for this taxa.")
        _reseal()
        return False

    if is_second_run:
        input_seq_root = orthoset_root
    else:
        input_seq_root = path.join(orthoset_root, "reporter")
    ensure_available(input_seq_root)

    aa_path = path.join(input_seq_root, "aa", "{}.aa.fa")
    nt_path = path.join(input_seq_root, "nt", "{}.nt.fa")

    aa_input_dir = path.join(input_seq_root, "aa")
    nt_input_dir = path.join(input_seq_root, "nt")
    if not path.exists(aa_input_dir) or not path.exists(nt_input_dir):
        logerr(f"Reporter output (aa/nt) not found at {aa_input_dir}. Please make sure Reporter has run for this taxa.")
        _reseal()
        return False

    # Always realigned from scratch: kept outputs would hide changes upstream or in align itself.
    align_path = path.join(orthoset_root, "align")
    rmtree(align_path, ignore_errors=True)

    aa_result_path = path.join(orthoset_root, "align", "aa", "{}.aa.fa")
    nt_result_path = path.join(orthoset_root, "align", "nt", "{}.nt.fa")

    makedirs(path.join(orthoset_root, "align", "aa"), exist_ok=True)
    makedirs(path.join(orthoset_root, "align", "nt"), exist_ok=True)

    available_processes = args.processes
    realign = is_second_run or getattr(args, "realign", False)
    famsa_threads = getattr(args, "famsa_threads", 1)

    aligner = Aligner(
        is_genome=is_genome,
        gene_finding_mode=args.gene_finding_mode,
        aa_path=aa_path,
        nt_path=nt_path,
        aa_result_path=aa_result_path,
        nt_result_path=nt_result_path,
        reference_input=reference_input,
        available_processes=available_processes,
        tmpdir=get_temp_dir(),
        compress=args.compress,
        verbose=args.verbose,
        debug=args.debug,
        table=args.table,
        disable_column_cull=args.disable_column_cull,
        log_dir=orthoset_root,
        realign=realign,
        famsa_threads=famsa_threads,
        taxa=base,
        is_second_run=is_second_run,
        bhmm_folder=bhmm_path,
        top_members=top_members,
        bhmm_members=bhmm_members,
    )

    genes = [
        gene.split(".")[0]
        for gene in listdir(path.join(input_seq_root, "aa"))
        if gene.rsplit(".", 1)[-1] in {"fa", "gz", "fq", "fastq", "fasta"}
    ]
    if available_processes > 1:
        logv(f"Aligning on {available_processes} cores.", level=2)
        jobs_to_run = list(genes)

        # Iteration-group genes split into one job per reference file plus one for the merged
        # references' FAMSA, so a gene's groups align side by side rather than in turn.
        group_counts = {}
        if args.gene_finding_mode == "multi":
            for gene in jobs_to_run:
                n = aligner.ref_count(gene)
                if n > 1:
                    group_counts[gene] = n

        with Pool(
            processes=available_processes,
            initializer=_init_pool_worker,
            initargs=(aligner,),
        ) as pool:
            if not group_counts:
                chunk = max(
                    1, min(100, len(jobs_to_run) // max(1, available_processes * 4))
                )
                cluster_logs = list(
                    pool.imap_unordered(_pool_align_gene, jobs_to_run, chunksize=chunk)
                )
            else:
                cluster_logs = _run_split_jobs(pool, jobs_to_run, group_counts, aa_path)
    else:
        cluster_logs = []
        for gene in genes:
            cluster_logs.append(aligner.align(gene))

    gff_culls = {}
    gff_intron_culls = {}
    success = True
    for result in cluster_logs:
        if isinstance(result, tuple):
            ok, culls, intron_culls = result
            success = success and ok
            if culls:
                gff_culls.update(culls)
            if intron_culls:
                gff_intron_culls.update(intron_culls)
        else:
            success = success and bool(result)

    # flexcull's GFF describes the previous alignment's rows
    stale = path.join(orthoset_root, "coords", f"{args.orthoset}_flexcull_coords.gff")
    if path.exists(stale):
        unlink(stale)
    if gff_culls or gff_intron_culls:
        source_gff = path.join(orthoset_root, "coords", f"{args.orthoset}_coords.gff")
        output_gff = path.join(
            orthoset_root, "coords", f"{args.orthoset}_column_cull_coords.gff"
        )
        if path.exists(source_gff):
            _, contained_kicked = apply_gff_culls(
                source_gff, output_gff, gff_culls, gff_intron_culls
            )

            if contained_kicked:
                kicked_node_fields = {
                    f"{n}" for n in contained_kicked
                }
                for gene in genes:
                    for fasta_path in (
                        aa_result_path.format(gene),
                        nt_result_path.format(gene),
                    ):
                        gz_path = fasta_path + ".gz"
                        actual_path = (
                            gz_path if path.exists(gz_path) else fasta_path
                        )
                        if not path.exists(actual_path):
                            continue
                        records = list(parse_fasta(actual_path))
                        filtered = [
                            (h, s) for h, s in records
                            if h.split("|")[3] not in kicked_node_fields
                        ]
                        if len(filtered) < len(records):
                            write_fasta(actual_path, filtered, args.compress)

    if not is_second_run:
        seal(input_seq_root, args.archive_checkpoints)
    _reseal()

    log_step("Done!", elapsed=True)
    return success
