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
from collections import Counter, defaultdict
import gzip
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

from sapphyre_tools import exonfill_model_cols, exonfill_run

from ..utils.common import is_genome_by_flag, run_root
from ..utils.core import logv, logerr
from ..utils.prepare import PARENT_CHUNK_SIZE
from .exonfill_place import write_layout, write_rows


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

    def total_length(self):
        if self._pid != os.getpid():
            self._open()
        return sum(length for _, length in self._meta.values())

    def fetch(self, contig, a, b):
        sid, length = self._scaffold(contig)
        start, end = a - 1, min(b - 1, length - 1)
        first, last = start // PARENT_CHUNK_SIZE, end // PARENT_CHUNK_SIZE
        buf = "".join(self._chunk(sid, blk) for blk in range(first, last + 1))
        off = start - first * PARENT_CHUNK_SIZE
        return buf[off:off + (end - start + 1)]


def _read_msa(path):
    op = gzip.open if path.endswith(".gz") else open
    recs = []
    for line in op(path, "rt"):
        line = line.rstrip()
        if line.startswith(">"):
            recs.append([line[1:], ""])
        elif recs:
            recs[-1][1] += line
    return recs


def _build_models(aa_dir, out_dir, dest, procs):
    """--nostats models from each gene's reference rows, built in `procs` bathbuild
    batches (Stockholm, one alignment per gene) and written to dest in gene-file
    order; {gene: MSA column (MAP) of each match node}."""
    fns = sorted(os.listdir(aa_dir))
    with ThreadPoolExecutor(procs) as ex:
        refs = list(ex.map(lambda fn: [s for h, s in _read_msa(os.path.join(aa_dir, fn)) if h.endswith("|.")], fns))
    genes = [(fn.split(".aa.fa")[0], r) for fn, r in zip(fns, refs) if r]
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
    with open(dest, "wb") as o:
        for hmm, pr in runs:
            if pr.wait() != 0:
                raise RuntimeError(f"bathbuild failed on {hmm}")
            with open(hmm, "rb") as f:
                shutil.copyfileobj(f, o, 1 << 24)
    return exonfill_model_cols(dest, procs)


# A row is split where two of its exons lie further apart than this gene's hits
# explain: a gap of SPLIT_MIN_GAP nt or more in which SPLIT_CHANCE or more hits
# on the far exon's model nodes would lie by chance (hits on those nodes, same
# strand, whole genome, times gap over genome length).
SPLIT_MIN_GAP = 1000
SPLIT_CHANCE = 0.05


def _write_chains(resolve, aa_dir, cols, out, genome_len=0):
    """One G row per resolve cluster and scaffold/strand, one E row per record; records in no cluster are passive.
    A record that is its span codon for codon gives its exon the frame: the span's coding-first base.
    A row is split at the gaps chance explains (SPLIT_CHANCE): its largest part stays, a part of two
    records or more becomes a row of its own, a single record goes back to no cluster. An alternative
    row whose own exons fall outside the part that stays is no row at all.
    Returns chains written, scaffolds, {chain: (gene, row)} and
    {(gene, row): (records gone, [(new row, records)], row dropped)}."""
    gff = {}
    for gff_path in sorted(Path(resolve).glob("*_coords.gff"))[:1]:
        for line in open(gff_path):
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "exon":
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                gff[a["Name"].replace("%26%26", "&&")] = (f[0], int(f[3]), int(f[4]), f[6])
    clusters = {}
    for r in csv.DictReader(open(os.path.join(resolve, "resolve_clusters.csv"))):
        nodes = [n.strip() for n in r["nodes_in_cluster"].split(";") if n.strip()]
        clusters.setdefault(r["gene"].split(".aa.fa")[0], []).append((r["cluster_index"], nodes, r.get("isoform_type", "")))
    files = {fn.split(".aa.fa")[0]: fn for fn in os.listdir(aa_dir)}
    n_chains = 0
    scaffolds = set()
    rows = {}  # chain id -> (gene, cluster_index)
    splits = {}
    with open(out, "w") as o:
        o.write("# G gene model scaffold strand k_lo k_hi [flank_only|passive|imx]\n# E gene start end k1 k2 [codon]\n")
        for gene, c in sorted(cols.items()):
            if gene not in files:
                continue
            starts, ends, span, size = [], [], {}, {}
            for h, s in _read_msa(os.path.join(aa_dir, files[gene])):
                idx = [i for i, x in enumerate(s) if x not in "-."]
                if not idx:
                    continue
                if h.endswith("."):
                    starts.append(idx[0]); ends.append(idx[-1])
                elif len(h.split("|")) > 3:
                    span[h.split("|")[3]] = (idx[0], idx[-1])
                    size[h.split("|")[3]] = len(idx)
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

            strand_hits = defaultdict(list)
            for n in span:
                if n in gff and nodes_of(n):
                    strand_hits[gff[n][3]].append(nodes_of(n))

            def chance(n, gap):
                """hits expected within gap nt on n's model nodes"""
                k1, k2 = nodes_of(n)
                hits = sum(1 for a, b in strand_hits[gff[n][3]]
                           if min(b, k2) - max(a, k1) + 1 >= 0.5 * min(k2 - k1 + 1, b - a + 1))
                return hits * gap / genome_len

            def parts(ns):
                """ns in genomic order, cut at the gaps chance explains"""
                ns = sorted(ns, key=lambda n: gff[n][1])
                out_, reach = [[ns[0]]], gff[ns[0]][2]
                for i in range(1, len(ns)):
                    gap = gff[ns[i]][1] - reach - 1
                    far = ns[i - 1] if i <= len(ns) - i else ns[i]  # the side with fewer records
                    if gap >= SPLIT_MIN_GAP and chance(far, gap) >= SPLIT_CHANCE:
                        out_.append([])
                    out_[-1].append(ns[i])
                    reach = max(reach, gff[ns[i]][2])
                return out_

            def write_chain(gid, ck, sc, st, ns, flag=""):
                nonlocal n_chains
                o.write(f"G\t{gid}\t{gene}\t{sc}\t{st}\t{klo}\t{khi}{flag}\n")
                rows[gid] = (gene, ck)
                for n in ns:
                    o.write(exon_row(gid, n))
                used.update(ns)
                n_chains += 1
                scaffolds.add(sc)

            used = set()
            heads = Counter(ck.split("_")[0] for ck, _, _ in clusters.get(gene, []))
            top = max((int(h) for h in heads if h.isdigit()), default=0)
            made = {}  # records of a part split off -> its row
            base_of = {}  # family -> records of its base row
            for ck, nodes, iso in clusters.get(gene, []):
                if "_" not in ck:
                    base_of[ck] = set(nodes)
            for ck, nodes, iso in clusters.get(gene, []):
                groups = {}
                for n in nodes:
                    if n in gff and n in span and nodes_of(n):
                        groups.setdefault((gff[n][0], gff[n][3]), []).append(n)
                alt = "_" in ck and heads[ck.split("_")[0]] > 1  # an alternative row of a family
                own = set(nodes) - base_of.get(ck.split("_")[0], set()) if alt else set()
                cuts = {k: parts(ns) if genome_len and len(ns) > 1 else [ns] for k, ns in groups.items()}
                keeps = {k: max(ps, key=lambda p: sum(size[n] for n in p)) for k, ps in cuts.items()}
                if any(n in own for k, ps in cuts.items() for p in ps if p is not keeps[k] for n in p):
                    splits[(gene, ck)] = (set(nodes), [], True)
                    continue
                for gi, ((sc, st), ns) in enumerate(sorted(groups.items())):
                    ps, keep = cuts[(sc, st)], keeps[(sc, st)]
                    gid = f"{gene}#{ck}" + (f"@{gi}" if len(groups) > 1 else "")
                    flag = "\tflank_only" if iso == "N-terminal" else "\timx" if iso == "IMX" else ""
                    write_chain(gid, ck, sc, st, [n for n in ns if n in keep], flag)
                    for p in ps:
                        if p is keep:
                            continue
                        gone, new, _ = splits.setdefault((gene, ck), (set(), [], False))
                        gone.update(p)
                        if not alt and len(p) > 1 and tuple(p) not in made:
                            top += 1
                            made[tuple(p)] = str(top)
                            new.append((str(top), p))
                            write_chain(f"{gene}#{top}", str(top), sc, st, p)
            for n in sorted(span):
                if n in used or n not in gff or not nodes_of(n):
                    continue
                sc, _, _, st = gff[n]
                o.write(f"G\t{gene}#r{n}\t{gene}\t{sc}\t{st}\t{klo}\t{khi}\tpassive\n" + exon_row(f"{gene}#r{n}", n))
                n_chains += 1
                scaffolds.add(sc)
    return n_chains, scaffolds, rows, splits


# reach needed around a chain: the engine's flank window (15 kb) plus margin
REACH = 16000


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


def _fetch_regions(genome, chains):
    """Each chain's whole span (introns included) +-REACH, merged per scaffold:
    {scaffold: _Scaffold}."""
    ext, where = {}, {}
    for line in open(chains):
        f = line.rstrip("\n").split("\t")
        if f[0] == "G":
            where[f[1]] = f[3]
        elif f[0] == "E":
            a, b = sorted((int(f[2]), int(f[3])))
            lo, hi = ext.get(f[1], (a, b))
            ext[f[1]] = (min(lo, a), max(hi, b))
    spans = {}
    for cid, (a, b) in ext.items():
        spans.setdefault(where[cid], []).append((a - REACH, b + REACH))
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
    for r in csv.DictReader(open(os.path.join(resolve, "resolve_clusters.csv"))):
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


def do_folder(folder, args, sub_dir):
    if not is_genome_by_flag(folder):
        logv(f"Skipping {folder}: not a genome assembly.")
        return True
    root = run_root(folder, args.orthoset)
    resolve = os.path.join(root, "outlier", sub_dir)
    aa_dir = os.path.join(resolve, "aa")
    out = os.path.join(root, "outlier", "exonfill", "work")
    os.makedirs(os.path.join(out, "models"), exist_ok=True)
    t0 = perf_counter()

    cols = _build_models(aa_dir, os.path.join(out, "models"), os.path.join(out, "models.bhmm"), max(1, args.processes))

    chains = os.path.join(out, "chains.tsv")
    genome = DbGenome(folder)
    n_chains, scaffolds, rows, splits = _write_chains(resolve, aa_dir, cols, chains, genome.total_length())
    if splits:
        logv(f"exonfill: {len(splits)} rows split where their exons lie too far apart for this gene's hit density; "
             f"{sum(len(new) for _, new, _ in splits.values())} new rows, "
             f"{sum(drop for _, _, drop in splits.values())} alternative rows dropped")

    # only the chains' neighbourhoods are read, not whole scaffolds
    seqs = _fetch_regions(genome, chains)
    mb = sum(len(p) for v in seqs.values() for _, p in v.segs) / 1e6
    logv(f"exonfill: {len(cols)} models, {n_chains} chains, {len(scaffolds)} scaffolds, {mb:.1f} Mb fetched ({perf_counter() - t0:.1f}s)")

    t1 = perf_counter()
    try:
        exonfill_run(os.path.join(out, "models.bhmm"), chains, {sc: (v.length, v.segs) for sc, v in seqs.items()},
                     os.path.join(out, "exonfill"), {"cpu": float(max(1, args.processes)), "table": float(args.table)})
    except RuntimeError as e:
        logerr(f"exonfill failed: {e}")
        return False
    finally:
        # rebuilt every run, so not kept
        shutil.rmtree(os.path.join(out, "models"), ignore_errors=True)
        os.remove(os.path.join(out, "models.bhmm"))
    logv(f"exonfill: done ({perf_counter() - t1:.1f}s)")
    t2 = perf_counter()
    named = dict(rows)
    moved = _moved_rows(out, rows, resolve)
    alts = _alt_rows(out, rows, resolve, moved)
    # chain -> its row where the chain's name does not give it, for merge's pseudogene calls
    with open(os.path.join(out, "exonfill.alt_rows.tsv"), "w") as fp:
        for cid, (gene, ck) in rows.items():
            if "~m" in cid or named.get(cid) != (gene, ck):
                fp.write(f"{cid}\t{ck}\n")
    n = write_layout(root, args.orthoset, resolve, out, seqs, rows, args, cols, alts, moved, splits)
    logv(f"exonfill: {n} recovered exons placed in outlier/exonfill ({perf_counter() - t2:.1f}s)")
    t3 = perf_counter()
    got = write_rows(os.path.join(root, "outlier", "exonfill"), out, seqs, rows, args, cols)
    left = ", ".join(f"{v} {k}" for k, v in sorted(got.items()) if k != "written")
    logv(f"exonfill: {got['written']} rows written as their own isoforms" + (f"; left to merge: {left}" if left else "")
         + f" ({perf_counter() - t3:.1f}s)")
    return True


def main(args, sub_dir):
    return do_folder(args.INPUT, args, sub_dir)
