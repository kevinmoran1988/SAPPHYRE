"""Run exonfill (sapphyre_tools) on the resolve output: fill missing exons,
refine splice sites, drop recovered exons that fit no better reversed, call
pseudogene disablements.

Writes outlier/exonfill/work/: chains.tsv (the input), models.bhmm (--nostats,
from each gene's resolve references; removed once exonfill has run) and
exonfill.* (GFF3, refined exons, dropped exons, pseudogene calls, exon scores).
The stage's output (aa, nt, GFF, cluster CSV) goes one level up (exonfill_place).
"""
import bisect
import csv
import json
from collections import Counter, defaultdict
from isal import igzip as isal_gzip
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

from sapphyre_tools import exonfill_model_cols, exonfill_run

from ..utils.checkpoint import pack_flat
from ..utils.common import PseqStore, is_genome_by_flag, run_root
from ..utils.core import logv, logerr
from ..utils.prepare import PARENT_CHUNK_SIZE
from .exonfill_place import write_layout, write_rows
from .pseudogene_detect import _TRUNC_CHECK_TYPES, _TRUNC_MIN_RUN, _exonfill_own_stops
from .repeat_copy import detect_repeat_copies


class DbGenome:
    """Scaffold windows from the taxon's nt RocksDB (pseq chunks), with a chunk cache.

    Opened lazily per process: a RocksDB handle must not be inherited across fork.
    """

    def __init__(self, dataset_dir, cache_chunks=64):
        self._dir = dataset_dir
        self._cache_chunks = cache_chunks
        self._pid = None
        self._db = self._meta = self._store = None
        self._chunks = {}

    def _open(self):
        import wrap_rocks
        self._db = wrap_rocks.RocksDB(f"{self._dir}/sequences/nt", read_only=True)
        self._store = PseqStore(self._db)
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
            raw = self._store.chunk(sid, blk, upper=True)
            if raw is None:
                raise KeyError(f"{self._store.prefix}:{sid}:{blk} missing from the nt db")
            got = raw.decode("ascii")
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


def _read_msa(path):
    op = isal_gzip.open if path.endswith(".gz") else open
    recs = []
    for line in op(path, "rt"):
        line = line.rstrip()
        if line.startswith(">"):
            recs.append([line[1:], ""])
        elif recs:
            recs[-1][1] += line
    return recs


def _write_refs(genes, dest):
    """gene <tab> protein of each reference: exonfill picks a missing first or last exon by them."""
    with open(dest, "w") as f:
        for gene, rows in genes:
            for s in rows:
                p = s.replace("-", "").replace(".", "").rstrip("*").upper()
                if p:
                    f.write(f"{gene}\t{p}\n")


def _build_models(aa_dir, out_dir, dest, procs, refs_out=None):
    """--nostats models from each gene's reference rows, built in `procs` bathbuild
    batches (Stockholm, one alignment per gene) and written to dest in gene-file
    order; {gene: MSA column (MAP) of each match node}."""
    fns = sorted(os.listdir(aa_dir))
    with ThreadPoolExecutor(procs) as ex:
        refs = list(ex.map(lambda fn: [s for h, s in _read_msa(os.path.join(aa_dir, fn)) if h.endswith("|.")], fns))
    genes = [(fn.split(".aa.fa")[0], r) for fn, r in zip(fns, refs) if r]
    if refs_out:
        _write_refs(genes, refs_out)
    size = -(-len(genes) // procs) if genes else 1
    runs = []
    for b in range(0, len(genes), size):
        sto, hmm = os.path.join(out_dir, f"batch{b // size}.sto"), os.path.join(out_dir, f"batch{b // size}.bhmm")
        with open(sto, "w") as f:
            for gene, r in genes[b:b + size]:
                f.write(f"# STOCKHOLM 1.0\n#=GF ID {gene}\n")
                for i, s in enumerate(r):
                    f.write(f"r{i} {s.replace('*', 'X').replace('.', '-')}\n")
                f.write("//\n")
        runs.append((hmm, subprocess.Popen(["bathbuild", "--nostats", "--informat", "stockholm", "--cpu", "1", hmm, sto],
                                           stdout=subprocess.DEVNULL)))
    try:
        with open(dest, "wb") as o:
            for hmm, pr in runs:
                if pr.wait() != 0:
                    raise RuntimeError(f"bathbuild failed on {hmm}")
                with open(hmm, "rb") as f:
                    shutil.copyfileobj(f, o, 1 << 24)
    finally:
        # on a failure the later batches are still running: stop them
        for _, pr in runs:
            if pr.poll() is None:
                pr.kill()
                pr.wait()
    return exonfill_model_cols(dest, procs)


def _write_chains(resolve, aa_dir, cols, out):
    """One G row per resolve cluster and scaffold/strand, one E row per record; records in no cluster are passive.
    A record that is its span codon for codon gives its exon the frame: the span's coding-first base.
    Returns chains written, scaffolds and {chain: (gene, row)}."""
    gff = {}
    for gff_path in sorted(Path(resolve).glob("*_coords.gff"))[:1]:
        for line in open(gff_path):
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "exon":
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                gff[a["Name"].replace("%26%26", "&&")] = (f[0], int(f[3]), int(f[4]), f[6])
    clusters = {}
    cpath = os.path.join(resolve, "resolve_clusters.csv")
    for r in (csv.DictReader(open(cpath)) if os.path.exists(cpath) else []):
        nodes = [n.strip() for n in r["nodes_in_cluster"].split(";") if n.strip()]
        # an N-terminal row with exons of its own inside its start block (nested_imx) searches its own gaps
        clusters.setdefault(r["gene"].split(".aa.fa")[0], []).append(
            (r["cluster_index"], nodes, r.get("isoform_type", ""), bool((r.get("nested_imx") or "").strip())))
    files = {fn.split(".aa.fa")[0]: fn for fn in os.listdir(aa_dir)}
    n_chains = 0
    scaffolds = set()
    rows = {}  # chain id -> (gene, cluster_index)
    with open(out, "w") as o:
        o.write("# G gene model scaffold strand k_lo k_hi [flank_only|nested|passive|imx]\n# E gene start end k1 k2 [codon]\n")
        for gene, c in sorted(cols.items()):
            if gene not in files:
                continue
            starts, ends, span, size = [], [], {}, {}
            for h, s in _read_msa(os.path.join(aa_dir, files[gene])):
                n = len(s) - s.count("-") - s.count(".")
                if not n:
                    continue
                first, last = len(s) - len(s.lstrip("-.")), len(s.rstrip("-.")) - 1
                if h.endswith("."):
                    starts.append(first); ends.append(last)
                elif len(h.split("|")) > 3:
                    span[h.split("|")[3]] = (first, last)
                    size[h.split("|")[3]] = n
            if not starts:
                continue
            starts.sort(); ends.sort()
            klo = bisect.bisect_left(c, starts[len(starts) // 2]) + 1
            khi = bisect.bisect_left(c, ends[len(ends) // 2])

            def nodes_of(n):
                k1, k2 = bisect.bisect_left(c, span[n][0]) + 1, bisect.bisect_right(c, span[n][1])
                return (k1, k2) if k1 <= k2 else None

            def exon_row(gid, n):
                (k1, k2), (_, a, b, st) = nodes_of(n), gff[n]
                codon = f"\t{b if st == '-' else a}" if b - a + 1 == 3 * size[n] else ""
                return f"E\t{gid}\t{a}\t{b}\t{k1}\t{k2}{codon}\n"

            used = set()
            for ck, nodes, iso, nested in clusters.get(gene, []):
                groups = {}
                for n in nodes:
                    if n in gff and n in span and nodes_of(n):
                        groups.setdefault((gff[n][0], gff[n][3]), []).append(n)
                        used.add(n)
                for gi, ((sc, st), ns) in enumerate(sorted(groups.items())):
                    gid = f"{gene}#{ck}" + (f"@{gi}" if len(groups) > 1 else "")
                    flag = ("\tnested" if nested else "\tflank_only") if iso == "N-terminal" else "\timx" if iso == "IMX" else ""
                    o.write(f"G\t{gid}\t{gene}\t{sc}\t{st}\t{klo}\t{khi}{flag}\n")
                    rows[gid] = (gene, ck)
                    for n in ns:
                        o.write(exon_row(gid, n))
                    n_chains += 1
                    scaffolds.add(sc)
            for n in sorted(span):
                if n in used or n not in gff or not nodes_of(n):
                    continue
                sc, _, _, st = gff[n]
                o.write(f"G\t{gene}#r{n}\t{gene}\t{sc}\t{st}\t{klo}\t{khi}\tpassive\n" + exon_row(f"{gene}#r{n}", n))
                n_chains += 1
                scaffolds.add(sc)
    return n_chains, scaffolds, rows


# exonfill's end search runs 1 + FLANK_ROUNDS rounds, each up to FLANK past the chain's current end exon;
# fetch all of it, plus margin
FLANK, FLANK_ROUNDS = 15000, 3
REACH = FLANK * (FLANK_ROUNDS + 1) + 1000
LEARN_REACH = 200  # around a chain only read for its splice sites
# share of the replaced exon's bits an alternative-search exon needs (exonfill default 0.15)
ALT_SCORE_RATIO = 0.3


class _Scaffold:
    """Fetched pieces of one scaffold, sliced in scaffold coordinates (0-based);
    anything outside them is fetched on demand."""

    def __init__(self, genome, name, length, segs):
        self.genome, self.name, self.length, self.segs = genome, name, length, segs

    def __len__(self):
        return self.length

    def __getitem__(self, sl):
        a, b = max(0, sl.start or 0), min(self.length, self.length if sl.stop is None else sl.stop)
        if b <= a:
            return ""
        for start, piece in self.segs:
            if start - 1 <= a and b <= start - 1 + len(piece):
                return piece[a - start + 1:b - start + 1]
        return self.genome.fetch(self.name, a + 1, b)


def _exonfill_env_opts():
    """Extra exonfill options from SAPPHYRE_EXONFILL_OPTS, a JSON object of sapphyre_tools exonfill option names and numbers
    (for example {"frame_rescue": 1, "rescue_hmm": 1}); none when unset. Unknown names stop exonfill with an error."""
    return {k: float(v) for k, v in json.loads(os.environ.get("SAPPHYRE_EXONFILL_OPTS", "{}")).items()}


def _fetch_regions(genome, chains):
    """Each chain's whole span (introns included) +-REACH, merged per scaffold:
    {scaffold: _Scaffold}."""
    ext, where, learn = {}, {}, set()
    for line in open(chains):
        f = line.rstrip("\n").split("\t")
        if f[0] == "G":
            where[f[1]] = f[3]
            if "learn" in f[7:]:
                learn.add(f[1])
        elif f[0] == "E":
            a, b = sorted((int(f[2]), int(f[3])))
            lo, hi = ext.get(f[1], (a, b))
            ext[f[1]] = (min(lo, a), max(hi, b))
    spans = {}
    for cid, (a, b) in ext.items():
        reach = LEARN_REACH if cid in learn else REACH
        spans.setdefault(where[cid], []).append((a - reach, b + reach))
    out = {}
    for sc, iv in spans.items():
        length = genome.length(sc)
        merged = []
        for a, b in sorted(iv):
            a, b = max(1, a), min(length, b)
            if merged and a <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[sc] = _Scaffold(genome, sc, length, [(a, genome.fetch(sc, a, b)) for a, b in merged])
    return out


def _moved_rows(bf, rows, resolve):
    """Rows exonfill rebased onto a recovered tail leave their host cluster: the
    tail's owner takes the gene's next cluster index, the rows rebased onto it
    follow as its N-terminal rows. rows is updated. Returns {(gene, old index):
    (new index, isoform type, pass2 group, group primary)}."""
    owner_of = {}
    for line in open(os.path.join(bf, "exonfill.chains.tsv")):
        f = line.rstrip("\n").split("\t")
        tag = next((x for x in f[7:] if x.startswith("rebased=")), None) if f[0] == "G" else None
        if tag and f[1] in rows and tag[len("rebased="):] in rows:
            owner_of[f[1]] = tag[len("rebased="):]
    if not owner_of:
        return {}
    order, top = {}, defaultdict(int)
    for n, r in enumerate(csv.DictReader(open(os.path.join(resolve, "resolve_clusters.csv")))):
        gene = r["gene"].split(".aa.fa")[0]
        order[(gene, r["cluster_index"])] = n
        head = r["cluster_index"].split("_")[0]
        if head.isdigit():
            top[gene] = max(top[gene], int(head))
    fams = defaultdict(set)  # (gene, owner's index) -> indices of the rows on its tail
    for gene, ck in rows.values():  # rows exonfill itself made count too
        head = ck.split("_")[0]
        if head.isdigit():
            top[gene] = max(top[gene], int(head))
    for cid, own in owner_of.items():
        gene, ck = rows[cid]
        fams[(gene, rows[own][1])].add(ck)
    moved = {}
    for (gene, own), members in sorted(fams.items(), key=lambda kv: order.get(kv[0], 0)):
        top[gene] += 1
        rest = sorted(members - {own}, key=lambda ck: order.get((gene, ck), 0))
        moved[(gene, own)] = (str(top[gene]), "BASE" if rest else "", "", "")
        for k, ck in enumerate(rest, 1):
            moved[(gene, ck)] = (f"{top[gene]}_{k}", "N-terminal", str(k - 1), "1")
    for cid, key in list(rows.items()):
        if key in moved:
            rows[cid] = (key[0], moved[key][0])
    return moved


def _alt_rows(bf, rows, resolve, moved=None):
    """Cluster rows for exonfill's alternative isoform chains. Each gets the next
    free index under its parent's root row (parent 1 or 1_2 with rows 1_1..1_30
    gives 1_31; never 1_2_1) and is added to rows. Returns {(gene, new index):
    (parent index, scaffold, strand, start, end of the exon it replaces)}."""
    used = defaultdict(set)
    cpath = os.path.join(resolve, "resolve_clusters.csv")
    for r in (csv.DictReader(open(cpath)) if os.path.exists(cpath) else []):
        used[r["gene"].split(".aa.fa")[0]].add(r["cluster_index"])
    for (gene, _), v in (moved or {}).items():
        used[gene].add(v[0])
    alts = {}
    for line in open(os.path.join(bf, "exonfill.chains.tsv")):
        f = line.rstrip("\n").split("\t")
        tag = next((x for x in f[7:] if x.startswith("alt_of=")), None) if f[0] == "G" else None
        if not tag:
            continue
        parent, span = tag[len("alt_of="):].rsplit(":", 1)
        if parent not in rows:
            continue
        gene, ck = rows[parent]
        root = ck.split("_", 1)[0]
        k = 1
        while f"{root}_{k}" in used[gene]:
            k += 1
        new = f"{root}_{k}"
        used[gene].add(new)
        rows[f[1]] = (gene, new)
        xs, xe = map(int, span.split("-"))
        alts[(gene, new)] = (ck, f[3], f[4], xs, xe)
    return alts


def _tagged_chains(bf, seqs, resolve, threads):
    """Chains merge's repeat and truncated checks would tag, read early from the chains and exon scores."""
    chains, where = defaultdict(list), {}
    for line in open(os.path.join(bf, "exonfill.chains.tsv")):
        f = line.rstrip("\n").split("\t")
        if f[0] == "G":
            where[f[1]] = (f[3], f[4])
        elif f[0] == "E" and len(f) > 6 and f[6] == "input":
            chains[f[1]].append((int(f[2]), int(f[3])))
    fams = defaultdict(list)
    for gid in chains:
        if "#" in gid:
            gene, ck = gid.split("#", 1)
            fams[(gene, ck.split("_")[0])].append((gid, ck))

    def seq_of(node):
        sc, _, a, b = node
        return seqs[sc][a - 1:b].upper() if sc in seqs else None

    rows = [(gid, g, ck, [(*where[gid], a, b) for a, b in chains[gid]]) for (g, _), v in fams.items() for gid, ck in v]
    tagged = set(detect_repeat_copies(rows, seq_of, threads))
    cov = defaultdict(set)
    for line in open(os.path.join(bf, "exonfill.exonscores.tsv")):
        f = line.rstrip("\n").split("\t")
        if len(f) > 13 and not f[0].startswith("#") and f[13]:
            cov[f[0]].update(int(x) for x in f[13].split(",") if x != "0")
    # the last run's file: this run's is written after this pass
    Path(bf, "exonfill.alt_rows.tsv").unlink(missing_ok=True)
    own_stop = _exonfill_own_stops(bf)
    meta = {}
    for r in csv.DictReader(open(os.path.join(resolve, "resolve_clusters.csv"))):
        meta[(r["gene"].split(".")[0], r["cluster_index"])] = (r["isoform_type"].strip(), (r["pass2_group"] or "").strip(), float(r["cluster_coverage"]))
    groups = defaultdict(list)
    for (g, base), v in fams.items():
        for gid, ck in v:
            if (g, ck) in meta:
                groups[(g, base, meta[(g, ck)][1])].append((gid, g, ck))
    for v in groups.values():
        yard = max(v, key=lambda r: (meta[(r[1], r[2])][2], len(cov[r[0]])))
        for gid, g, ck in v:
            kind = meta[(g, ck)][0]
            if gid == yard[0] or kind not in _TRUNC_CHECK_TYPES:
                continue
            cols = cov[yard[0]] - cov[gid]
            if kind == "C-terminal" and (g, ck) in own_stop and cov[gid]:
                cols = {c for c in cols if c <= max(cov[gid])}
            cols = sorted(cols)
            run = best = 1 if cols else 0
            for a, b in zip(cols, cols[1:]):
                run = run + 1 if b == a + 1 else 1
                best = max(best, run)
            if best >= _TRUNC_MIN_RUN:
                tagged.add(gid)
    return tagged


def _share_acceptors(bf, skip=frozenset()):
    """Rows holding one input exon take the commonest in-frame acceptor among rows not in skip; returns (groups, rows moved)."""
    ref_p, sc_p = os.path.join(bf, "exonfill.refined.tsv"), os.path.join(bf, "exonfill.exonscores.tsv")
    ref = [l.rstrip("\n").split("\t") for l in open(ref_p)]
    scores = [l.rstrip("\n").split("\t") for l in open(sc_p)]
    at = {(f[0], int(f[1]) - 1): f for f in scores if not f[0].startswith("#") and len(f) > 13}
    groups = defaultdict(list)
    for f in ref:
        if len(f) > 13 and f[13] == "input" and "#" in f[0]:
            gene, ck = f[0].split("#", 1)
            plus = f[2] == "+"
            groups[(gene, ck.split("_")[0], f[1], f[2], f[4], f[5], f[7] if plus else f[6])].append(f)
    n_groups = n_rows = 0
    for key, rows in groups.items():
        plus = key[3] == "+"
        acc = lambda f: int(f[6] if plus else f[7])
        votes = Counter(acc(f) for f in rows)
        if len(votes) < 2 or any((a - b) % 3 for a in votes for b in votes):
            continue
        votes = Counter(acc(f) for f in rows if f[0] not in skip) or votes
        inp = int(key[4] if plus else key[5])
        target = min(votes, key=lambda a: (-votes[a], abs(a - inp)))
        model = next(f for f in rows if acc(f) == target)
        m_score = at.get((model[0], int(model[3])))
        n_groups += 1
        for f in rows:
            shift = (acc(f) - target) if plus else (target - acc(f))  # nt the row must gain at its 5' end
            s = at.get((f[0], int(f[3])))
            if not shift or s is None or m_score is None or not s[13] or not m_score[13]:
                continue
            nodes = s[13].split(",")
            n = abs(shift) // 3
            nodes = m_score[13].split(",")[:n] + nodes if shift > 0 else nodes[n:]
            s[13] = ",".join(nodes)
            s[10] = str(len(nodes))
            f[6 if plus else 7] = str(target)
            n_rows += 1
    with open(ref_p, "w") as fp:
        fp.writelines("\t".join(f) + "\n" for f in ref)
    with open(sc_p, "w") as fp:
        fp.writelines("\t".join(f) + "\n" for f in scores)
    return n_groups, n_rows


def _add_learn_chains(resolve, aa_dir, cols, chains):
    """Adds the rows of another resolve folder that chains lacks, marked learn: exonfill reads the genome's splice sites
    from them and leaves them alone."""
    have = {line.split("\t")[1] for line in open(chains) if line.startswith("G\t")}
    every = chains + ".all"
    _write_chains(resolve, aa_dir, cols, every)
    with open(chains, "a") as o:
        for line in open(every):
            f = line.rstrip("\n").split("\t")
            if f[0] not in ("G", "E") or f[1] in have:
                continue
            if f[0] == "G":
                if f[7:] == ["passive"]:
                    have.add(f[1])
                    continue
                line = "\t".join(f + ["learn"]) + "\n"
            o.write(line)
    os.remove(every)


def do_folder(folder, args, sub_dir, root=None, learn_from=None):
    """root: the run folder to read outlier/<sub_dir> from and write outlier/exonfill to (None: the taxon's own).
    learn_from: a resolve folder whose rows the genome's splice sites are learned from as well."""
    if not is_genome_by_flag(folder):
        logv(f"Skipping {folder}: not a genome assembly.")
        return True
    root = root or run_root(folder, args.orthoset)
    resolve = os.path.join(root, "outlier", sub_dir)
    aa_dir = os.path.join(resolve, "aa")
    out = os.path.join(root, "outlier", "exonfill", "work")
    # every file here is rewritten each run: nothing (loose or in a sealed tar) is kept from the last one
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(os.path.join(out, "models"))
    t0 = perf_counter()

    try:
        cols = _build_models(os.path.join(learn_from, "aa") if learn_from else aa_dir, os.path.join(out, "models"), os.path.join(out, "models.bhmm"), max(1, args.processes),
                             refs_out=os.path.join(out, "chains.tsv.refs"))
    except RuntimeError as e:
        logerr(f"exonfill failed: {e}")
        return False

    chains = os.path.join(out, "chains.tsv")
    genome = DbGenome(folder)
    n_chains, scaffolds, rows = _write_chains(resolve, aa_dir, cols, chains)
    if learn_from:
        _add_learn_chains(learn_from, os.path.join(learn_from, "aa"), cols, chains)

    # only the chains' neighbourhoods are read, not whole scaffolds
    seqs = _fetch_regions(genome, chains)
    mb = sum(len(p) for v in seqs.values() for _, p in v.segs) / 1e6
    logv(f"exonfill: {len(cols)} models, {n_chains} chains, {len(scaffolds)} scaffolds, {mb:.1f} Mb fetched ({perf_counter() - t0:.1f}s)")

    t1 = perf_counter()
    try:
        exonfill_run(os.path.join(out, "models.bhmm"), chains, {sc: (v.length, v.segs) for sc, v in seqs.items()},
                     os.path.join(out, "exonfill"), {"cpu": float(max(1, args.processes)), "table": float(args.table),
                                                     "flank": float(FLANK), "flank_rounds": float(FLANK_ROUNDS),
                                                     "alt_score_ratio": ALT_SCORE_RATIO,
                                                     **_exonfill_env_opts()})
    except RuntimeError as e:
        logerr(f"exonfill failed: {e}")
        return False
    finally:
        # rebuilt every run, so not kept
        shutil.rmtree(os.path.join(out, "models"), ignore_errors=True)
        os.remove(os.path.join(out, "models.bhmm"))
        os.remove(chains + ".refs")
    logv(f"exonfill: done ({perf_counter() - t1:.1f}s)")
    t_s = perf_counter()
    skip = _tagged_chains(out, seqs, resolve, max(1, args.processes))
    logv("exonfill: shared acceptors in %d groups, %d rows moved" % _share_acceptors(out, skip)
         + f" ({len(skip)} tagged rows without a vote, {perf_counter() - t_s:.1f}s)")
    t2 = perf_counter()
    named = dict(rows)
    moved = _moved_rows(out, rows, resolve)
    alts = _alt_rows(out, rows, resolve, moved)
    n = write_layout(root, args.orthoset, resolve, out, seqs, rows, args, cols, alts, moved)
    # chain -> its row where the chain's name does not give it, for merge's pseudogene calls; written after write_layout,
    # whose clean-up can drop a row or hand a dropped base row's index to another (rows is updated in place)
    with open(os.path.join(out, "exonfill.alt_rows.tsv"), "w") as fp:
        for cid, (gene, ck) in rows.items():
            if "~m" in cid or named.get(cid) != (gene, ck):
                fp.write(f"{cid}\t{ck}\n")
    logv(f"exonfill: {n} recovered exons placed in outlier/exonfill ({perf_counter() - t2:.1f}s)")
    t3 = perf_counter()
    got = write_rows(os.path.join(root, "outlier", "exonfill"), out, seqs, rows, args, cols)
    left = ", ".join(f"{v} {k}" for k, v in sorted(got.items()) if k != "written")
    logv(f"exonfill: {got['written']} rows written as their own isoforms" + (f"; left to merge: {left}" if left else "")
         + f" ({perf_counter() - t3:.1f}s)")
    # merge's pseudogene calls read these files in place (checkpoint.FlatFolder)
    pack_flat(out)
    return True


def main(args, sub_dir):
    return do_folder(args.INPUT, args, sub_dir)
