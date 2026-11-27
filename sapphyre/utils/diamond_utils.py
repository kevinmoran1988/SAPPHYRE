from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict, deque
from decimal import Decimal
from itertools import combinations, zip_longest
import math
import gzip
import hashlib
from io import BytesIO
from os import chmod, fstat, listdir, makedirs, path, remove, replace as os_replace, sendfile, sep, stat
import shutil
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import get_context
from tempfile import NamedTemporaryFile, TemporaryDirectory
from threading import BoundedSemaphore

import polars as pl
from msgspec import Struct
from sapphyre_tools import bio_revcomp, NtBatchScanner
from wrap_rocks import RocksDB
from numpy import (
    append,
    arange,
    argsort,
    array,
    bincount,
    concatenate,
    cumsum,
    flatnonzero,
    full,
    int32,
    int64,
    isin,
    ones,
    searchsorted,
    unique,
    zeros,
)
from isal import igzip as isal_gzip

from .bhmm_cache import clear_search_caches
from .checkpoint import ensure_flat_available, seal_flat
from .common import (
    famsa_align,
    get_overlap_amount,
    log_worker_errors,
    NTBATCH_ABSENT_KEY,
    PARENT_CHUNK_SIZE,
    PseqStore,
    run_root,
    run_tool,
    top_dir,
)
from .core import get_temp_dir, logerr, logv
from .parsers import parse_fasta, parse_fasta_headers, write_fasta
from .ref_order import coherent_order, cut_order


# ---------------------------------------------------------------------------
# Shared constants + structs (diamond genome + reads paths)
# ---------------------------------------------------------------------------

# Due to the thread bottleneck of chunking a ceiling is set on the threads post reporter
THREAD_CAP = 32
# Modes whose over-cap genes are searched as several reference groups.
GROUPED_MODES = frozenset({"multi", "exonfinder"})
DIAMOND_EXTENSIONS = [".tsv.gz", ".tsv.tar.gz", ".tsv"]


class Hit(Struct, frozen=True):
    node: int
    target: str
    frame: int
    evalue: float
    score: float
    qstart: int
    qend: int
    gene: str
    uid: str | int
    ref: str


class ReporterHit(Struct):
    node: int
    frame: int
    evalue: float
    qstart: int
    qend: int
    gene: str
    query: str
    score: float | None
    uid: str | int
    seq: str | None


class InternalArgs(Struct, frozen=True):
    gene: str
    this_hits: list[Hit]
    debug: bool


class InternalReturn(Struct, frozen=True):
    gene: str
    kick_count: int
    log: list[str]
    this_kicks: set


class ConvertArgs(Struct, frozen=True):
    hits: list[Hit]
    gene: str
    evalue: float
    gfm: str


class ConvertReturn(Struct, frozen=True):
    gene: str
    hits: list[ReporterHit]


def get_valid_variants(
    df, gfm, target_to_taxon, present_genes, target_has_hit=None,
):
    """Return valid variants.

    Args:
    ----
        df (Any): Value for df.
        gfm (Any): Value for gfm.
        target_to_taxon (Any): Value for target to taxon.
        present_genes (Any): Value for present genes.
        target_has_hit (set | None): Distinct targets in *df*; computed here
            when None.
    Returns:
    -------
        Any: Computed result for get valid variants.
    """
    if target_has_hit is None:
        target_has_hit = set(df["target"].unique())
    gene_targets = defaultdict(list)
    valid_variants = defaultdict(list)

    genes_to_check_variants = set()
    gene_to_taxons = defaultdict(set)

    # Collect genes and their associated taxa/targets
    for target, (gene, taxon, _) in target_to_taxon.items():
        if taxon not in gene_to_taxons[gene]:
            gene_to_taxons[gene].add(taxon)
        else:
            if gfm == "normal":
                genes_to_check_variants.add(gene)  # Gene needs variant checking
        gene_targets[gene].append((taxon, target))

    # Ensure that all genes, including those without variants, are labeled as valid
    for gene in present_genes:
        if gene not in genes_to_check_variants:
            # If the gene does not need variant checking, all its targets are valid
            valid_variants[gene] = [target for _, target in gene_targets[gene]]

    # Re-enable variant processing for genes that need variant checking.
    # Cumulative effect of the original per-taxon rebuild: an entry
    # (t, tgt) is dropped iff t is a multi-target taxon and tgt is not
    # in target_has_hit.  Express that directly as one filter pass.
    for gene in genes_to_check_variants:
        targets_for_gene = gene_targets[gene]
        taxon_counts = Counter(t for t, _ in targets_for_gene)
        multi_taxons = {t for t, c in taxon_counts.items() if c > 1}

        gene_targets[gene] = [
            (t, tgt)
            for (t, tgt) in targets_for_gene
            if t not in multi_taxons or tgt in target_has_hit
        ]

        valid_variants[gene] = [target for _, target in gene_targets[gene]]

    # Return the valid variants and present genes
    return valid_variants


@log_worker_errors
def top_reference_realign(
    exclusive_refs,
    compress,
    ortho_path,
    suffix,
    most_common_taxon,
    target_to_taxon,
    valid_variants,
    top_path,
    gene,
    top_ref_arg_min,
    top_ref_arg_max,
    top_ref_arg_limit,
    method,
    ref_order=None,
    grouped=False,
    cache_dir=None,
):
    """Select top references for a gene, realign them, and write output.

    With ``grouped`` a gene with more hit references than ``top_ref_arg_max`` is
    split into groups (``_grouped_top_references``), cut from ``ref_order``.

    Args:
    ----
        exclusive_refs (Any): Value for exclusive refs.
        compress (Any): Whether to gzip-compress output files.
        ortho_path (Any): Path to ortho.
        suffix (Any): Value for suffix.
        most_common_taxon (Any): Value for most common taxon.
        target_to_taxon (Any): Value for target to taxon.
        valid_variants (Any): Value for valid variants.
        top_path (Any): Path to top.
        gene (Any): Gene identifier.
        top_ref_arg_min (Any): Value for top ref arg min.
        top_ref_arg_max (Any): Value for top ref arg max.
        top_ref_arg_limit (Any): Value for top ref arg limit.
        method (Any): Value for method.
        ref_order (list | None): The gene's stored reference order, if any.
        grouped (bool): Split an over-cap gene into reference groups.
        cache_dir (str | None): Shared top alignment cache, if any.
    Returns:
    -------
        tuple: (gene, chosen taxa, {group gene: headers} or None).
    """
    out = []
    gene_path = path.join(ortho_path, gene + suffix)
    if not path.exists(gene_path):
        gene_path = gene_path + ".gz"

    if not path.exists(gene_path):
        print("ERROR: Could not find gene path for", gene)
        return gene, [], None

    try:
        source = list(parse_fasta(gene_path, True))
    except Exception:
        logerr(f"Warning: Failed to parse fasta for {gene}")
        return gene, [], None
    top_chosen = []
    ref_to_seq = defaultdict(list)
    out_path = path.join(top_path, gene + ".aln.fa")
    valid_variants_set = set(valid_variants)
    target_to_taxon_get = target_to_taxon.get

    for header, seq in source:
        header = header.split(" ", 1)[0]
        if header in exclusive_refs:
            continue
        key = f"{gene}|{header}"
        taxon = target_to_taxon_get(header) or target_to_taxon_get(key)
        if key not in valid_variants_set and header not in valid_variants_set:
            continue
        if not taxon:
            continue

        ref_to_seq[taxon].append((header, seq.replace("-", "")))

    this_ref_seqs = sorted(
        ref_to_seq.items(), key=lambda x: most_common_taxon.get(x[0], 0), reverse=True
    )

    if grouped and 0 < top_ref_arg_max < sum(len(s) for _, s in this_ref_seqs):
        return _grouped_top_references(
            this_ref_seqs, ref_order, top_ref_arg_max, top_path, gene, compress, method, cache_dir,
        )

    current_count = 0
    for taxon, this_seqs in this_ref_seqs:
        for header, seq in this_seqs:
            top_chosen.append(taxon)
            out.append((header, seq))
        current_count += 1

        if 0 < top_ref_arg_max <= current_count:
            break

    if len(out) < top_ref_arg_min:
        out = []
        top_chosen = []
        for header, seq in source:
            header = header.split(" ", 1)[0]
            # Exclusive refs never enter an alignment, fallback included.
            if header in exclusive_refs:
                continue
            key = f"{gene}|{header}"
            taxon = target_to_taxon_get(header) or target_to_taxon_get(key)
            if not taxon:
                continue
            top_chosen.append(taxon)
            out.append((header, seq.replace("-", "")))

            if len(out) >= top_ref_arg_limit:
                if path.exists(out_path):
                    remove(out_path)
                return gene, [], None

    if len(out) == 0:
        return gene, top_chosen, None

    _write_top_alignment(out_path, out, compress, method, gene, cache_dir)
    return gene, top_chosen, None


def _grouped_top_references(ref_to_seq, ref_order, cap, top_path, gene, compress, method, cache_dir=None):
    """Cut a gene's hit references into groups of at most ``cap`` similar references.

    Each group gets its own top file ``iteration1_<gene>_group<k>`` (``<gene>_group<k>``
    when the gene is itself an iterate group); the base top
    file takes up to ``cap`` references round-robin across groups (the aligner's
    primary file and iterate's anchors). Returns (gene, every hit taxon, groups).
    """
    seq_of, taxon_of = {}, {}
    for taxon, seqs in ref_to_seq:
        for header, seq in seqs:
            seq_of[header] = seq
            taxon_of[header] = taxon
    if ref_order is None:
        logv(f"{gene}: no stored reference order (makeref --ref-order-only); ordering {len(seq_of)} references here")
        ref_order = coherent_order(seq_of)
    # An iterate group gene (iteration<N>_<gene>_group<k>) is already prefixed; a
    # second prefix would stop the reporter normalizing it back to <gene>.
    prefix = "" if gene.startswith("iteration") else "iteration1_"
    groups = {}
    for k, members in enumerate(cut_order(ref_order, seq_of, cap)):
        name = f"{prefix}{gene}_group{k}"
        groups[name] = members
        _write_top_alignment(
            path.join(top_path, name + ".aln.fa"), [(h, seq_of[h]) for h in members], compress, method, name,
            cache_dir,
        )
    base = [h for row in zip_longest(*groups.values()) for h in row if h is not None][:cap]
    _write_top_alignment(
        path.join(top_path, gene + ".aln.fa"), [(h, seq_of[h]) for h in base], compress, method, gene, cache_dir,
    )
    return gene, list(taxon_of.values()), groups


def _top_cache_path(cache_dir, method, out):
    """Cache file for an alignment of ``out``: keyed on method and the sorted (header, sequence) pairs."""
    digest = hashlib.sha1(method.encode())
    for header, seq in sorted(out):
        digest.update(f">{header}\n{seq}\n".encode())
    digest = digest.hexdigest()
    return path.join(cache_dir, digest[:2], digest + ".fa")


def _write_top_alignment(out_path, out, compress, method, gene, cache_dir=None):
    """Align ``out`` and write it, unless the file already holds the same headers.

    With ``cache_dir`` an alignment of the same references is read from the cache, rows in ``out`` order.
    """
    header_set = set(header for header, _ in out)

    if len(out) == 1:
        write_fasta(out_path, out, compress)
        return

    if path.exists(out_path):
        if header_set == set(parse_fasta_headers(out_path)):
            if compress:
                write_fasta(out_path, out, compress)
            return
    else:
        compressed_path = out_path + ".gz"
        if path.exists(compressed_path):
            if header_set == set(parse_fasta_headers(compressed_path)):
                return

    cache_path = None
    if cache_dir:
        cache_path = _top_cache_path(cache_dir, method, out)
        if path.exists(cache_path):
            cached = dict(parse_fasta(cache_path, True))
            write_fasta(out_path, [(header, cached[header]) for header, _ in out], compress)
            return

    if method == "famsa":
        recs = famsa_align(out)
    else:
        with (
            NamedTemporaryFile(dir=get_temp_dir(), prefix=f"{gene}_") as tmp_prealign,
            NamedTemporaryFile(dir=get_temp_dir(), prefix=f"{gene}_") as tmp_result,
        ):
            tmp_prealign.write("\n".join([f">{i}\n{j}" for i, j in out]).encode())
            tmp_prealign.flush()

            align_cmd = ""
            if method == "clustal":
                align_cmd = f"clustalo -i '{tmp_prealign.name}' -o '{tmp_result.name}' --threads=1 --force"
            elif method == "mafft":
                align_cmd = f"mafft --thread 2 --quiet --anysymbol '{tmp_prealign.name}' > '{tmp_result.name}'"

            if align_cmd:
                run_tool(align_cmd, shell=True)

            recs = list(parse_fasta(tmp_result.name, True))

    write_fasta(out_path, recs, compress)
    if cache_path:
        makedirs(path.dirname(cache_path), exist_ok=True)
        with NamedTemporaryFile(dir=path.dirname(cache_path), suffix=".tmp", delete=False) as fp:
            fp.writelines(f">{h}\n{s}\n".encode() for h, s in recs)
        os_replace(fp.name, cache_path)


@log_worker_errors
def internal_filter(this_args: InternalArgs) -> tuple[set, list, int]:
    """Filters out overlapping hits who map to the same gene.

    Args:
    ----
        this_args (InternalArgs): The arguments for the internal filter.

    Returns:
    -------
        tuple[set, list, int]:
            A tuple containing the set of kicked hit headers,
            the log of kicked hits, and the number of hits kicked.
    """
    log = []
    kick_count = 0
    this_kicks = set()

    internal_percent = 0.3

    for header_hits in this_args.this_hits:
        # Strongest first, so of two overlapping hits the weaker (hit_b) is kicked;
        # genome hits arrive in frame-visit order, not by score.
        header_hits = sorted(header_hits, key=lambda h: -h.score)
        for hit_a, hit_b in combinations(header_hits, 2):
            if hit_a.uid in this_kicks or hit_b.uid in this_kicks:
                continue

            # Calculate overlap percent over the internal overlap's length
            overlap_amount = get_overlap_amount(
                hit_a.qstart,
                hit_a.qend,
                hit_b.qstart,
                hit_b.qend,
            )
            internal_start = min(hit_a.qstart, hit_b.qstart)
            internal_end = max(hit_a.qend, hit_b.qend)
            internal_length = internal_end - internal_start
            if internal_length == 0:
                continue
            percent = overlap_amount / internal_length

            # If bp overlap and the percent of overlap is greater than or equal to the internal percent arg
            if overlap_amount > 0 and percent >= internal_percent:
                # Iterate the kicks counter and set the kick attribute to True
                kick_count += 1

                # Add the hit to the kicked set
                this_kicks.add(hit_b.uid)

                if this_args.debug:
                    log.append(
                        "".join(
                            [
                                f"{this_args.gene}, {hit_b.node}, {round(hit_b.score, 2)}, {hit_b.qstart}, ",
                                f"{hit_b.qend} Internal kicked out by {this_args.gene}, {hit_a.node}, ",
                                f"{round(hit_a.score, 2)}, {hit_a.qstart}, {hit_a.qend}, {round(percent, 3)}",
                            ],
                        )
                    )

    return InternalReturn(this_args.gene, kick_count, log, this_kicks)


class NodeWindow:
    """Lazy +/-window membership check over a list of integer node ids.

    The pre-internal-filter loop in ``genomic/diamond.py`` previously
    expanded each hit's node id into a ``[node - D, node + D]`` integer
    range and dumped every value into a single set, then passed that set
    to ``get_head_to_seq`` for header membership checks.  At ``H`` hits
    and window ``D`` the materialised set held up to ``H * (2D + 1)``
    ints (e.g. 100k hits * 20001 = ~2B); allocation and resizing
    dominated post-filter time on big genome runs.

    NodeWindow keeps the H raw hit node ids sorted and resolves
    membership with ``bisect_left`` in O(log H) per query.  Memory
    drops from O(H * D) to O(H); per-query cost stays sub-microsecond.
    Membership semantics match the eager expansion exactly: a header
    is "present" iff some stored node lies within ``window`` of it.

    ``reads/diamond.py`` is untouched -- its ``nodes_present`` is a
    literal ``set`` of hit nodes with no window expansion, and that
    already serves ``get_head_to_seq`` directly via ``in``.
    """

    __slots__ = ("_nodes", "_window", "_scaffold")

    def __init__(self, nodes, window, scaffold=None):
        self._nodes = sorted(nodes)
        self._window = window
        # node id -> scaffold; with it a window never reaches another scaffold
        self._scaffold = scaffold

    def __contains__(self, header):
        nodes = self._nodes
        if not nodes:
            return False
        window = self._window
        if self._scaffold is not None:
            sc = self._scaffold(header)
            near = nodes[bisect_left(nodes, header - window):bisect_right(nodes, header + window)]
            return any(self._scaffold(n) == sc for n in near)
        idx = bisect_left(nodes, header)
        if idx < len(nodes) and nodes[idx] - header <= window:
            return True
        if idx > 0 and header - nodes[idx - 1] <= window:
            return True
        return False

    def span(self, hit, lo, hi):
        """Node ids within the window of a hit node, clipped to [lo, hi] and to its scaffold."""
        a, b = max(lo, hit - self._window), min(hi, hit + self._window)
        if self._scaffold is not None:
            # node ids are numbered scaffold by scaffold, so the hit's scaffold is one run
            sc = self._scaffold(hit)
            while a < hit and self._scaffold(a) != sc:
                a += 1
            while b > hit and self._scaffold(b) != sc:
                b -= 1
        return range(a, b + 1)


def coords_scaffold(coords):
    """node id -> scaffold name, from an original_coords map."""
    def scaffold(node):
        meta = coords.get(str(node))
        return None if meta is None else meta[0]
    return scaffold


def f64_le_threshold(d):
    """Largest float ``t`` with ``(a <= t) == (a <= d)`` for every float ``a``.

    Column filters need a float threshold, but casting the Decimal is not
    safe on its own: ``float(Decimal('1e-5')) > Decimal('1e-5')``, so the
    nearest double would wrongly KEEP a row the Decimal comparison rejects.
    Step down one ULP when the nearest double overshoots, giving a plain float
    that reproduces ``col <= d`` bit-for-bit.
    """
    t = float(d)
    return math.nextafter(t, -math.inf) if Decimal(t) > d else t


# --------------------------------------------------------------------------
# Window reconstruction (genome DBs prepared without ntbatch)
#
# A chomped window is exactly ``scaffold[start : start + child_len + 1]`` where
# (scaffold, start, ..., child_len) = original_coords[node].  Rebuild it from
# the ``pseq`` chunks instead of storing a second copy.  Loaders stream one
# scaffold at a time to keep peak memory flat (never the whole genome).
# --------------------------------------------------------------------------
# Single-slot cache of the decoded coords + scaffold meta for the nt DB that
# is currently being reconstructed. Keyed by object IDENTITY (``is``), NOT by
# id(): CPython reuses an object's id() once it is freed, so an id()-keyed cache
# handed a later taxa a *previous* genome's (oc, meta) in long-lived auto runs
# (open nt_db -> cache -> close/GC -> next nt_db lands on the freed id). That
# stale meta gives a wrong sid/nchunks -> a pseq chunk that doesn't exist ->
# get_bytes returns None -> "expected a bytes-like object, NoneType found" mid
# reconstruction. Holding the db object in the slot also keeps its id from being
# reused while it is the active db; any different db object recomputes.
_recon_meta_slot = {"db": None, "st": None}


def ntbatch_absent(nt_db):
    """True when this (genome) nt DB stores no ntbatch and windows must be rebuilt."""
    return nt_db.get(NTBATCH_ABSENT_KEY) == "True"


def _recon_meta(nt_db):
    if _recon_meta_slot["db"] is nt_db:
        return _recon_meta_slot["st"]
    from .packed_coords import decode_coords

    oc = decode_coords(
        nt_db.get_bytes("getall:original_coords"),
        dict[str, tuple[str, int, int, int, int]],
        "original_coords",
    )
    # One row per scaffold: name, sid, nchunks.
    schema = {"name": pl.String, "sid": pl.Int64, "_": pl.Int64, "len": pl.Int64}
    raw = nt_db.get_bytes("scaffold_index")
    index = (
        pl.read_csv(
            BytesIO(raw),
            separator="\t",
            has_header=False,
            quote_char=None,
            schema=schema,
            # Prepare can name a scaffold "" (header "> x", ">|x", ">"); keep it, not null.
            empty_string_is_null=False,
        )
        if raw
        else pl.DataFrame(schema=schema)
    )
    meta = index.unique("name", keep="last", maintain_order=True).select(
        "name", "sid", nchunks=(pl.col("len") + PARENT_CHUNK_SIZE - 1) // PARENT_CHUNK_SIZE
    )
    st = (oc, meta)
    _recon_meta_slot["db"] = nt_db
    _recon_meta_slot["st"] = st
    return st


def _meta_lookup(meta, names):
    """``{name: (sid, nchunks)}`` for ``names``."""
    sub = meta.filter(pl.col("name").is_in(list(names)))
    return dict(zip(sub["name"].to_list(), zip(sub["sid"].to_list(), sub["nchunks"].to_list())))


# Task size in bytes; each scaffold's pseq Get counts as _RECON_GET_COST.
_RECON_GET_COST = 32 << 10
_RECON_TASK_COST = 16 << 20
# Rebuild speedup flattens past 16 workers.
_RECON_MAX_WORKERS = 16
# Parts queued per worker before waiting on the oldest; bounds files on disk.
_RECON_WAVE_PER_WORKER = 4
# Each worker's own nt DB handle (can't cross the fork).
_RECON_STATE = {}


def _window_columns(oc, meta):
    """Node-ordered ``(node, sid, nchunks, start, clen)`` columns for every window."""
    from .packed_coords import PackedCoords

    if isinstance(oc, PackedCoords) and oc._scaf_tbl is not None:
        tbl = pl.DataFrame({"name": oc._scaf_tbl}).join(
            meta, on="name", how="left", maintain_order="left"
        )
        scaf = oc._scaf_idx
        sids = tbl["sid"].fill_null(-1).to_numpy()[scaf]
        missing = flatnonzero(sids < 0)
        if len(missing):
            raise KeyError(oc._scaf_tbl[int(scaf[missing[0]])])
        nchunks = tbl["nchunks"].fill_null(0).to_numpy()[scaf]
        return oc._node_ids, sids, nchunks, oc._cols[0], oc._cols[3]
    lookup = _meta_lookup(meta, {v[0] for v in oc.values()})
    rows = [
        (int(node), *lookup[scaffold], start, clen)
        for node, (scaffold, start, _end, _plen, clen) in oc.items()
    ]
    cols = array(rows, int64).reshape(-1, 5)
    return tuple(cols[:, i] for i in range(5))


def _render_windows(nt_db, cols, out):
    """Write a slice of windows as FASTA, reading only the chunks they touch."""
    nodes, sids, nchunks, starts, clens = cols
    store = PseqStore(nt_db)
    n = len(nodes)
    bounds = [0, *(flatnonzero(sids[1:] != sids[:-1]) + 1).tolist(), n]
    nodes = nodes.tolist()
    sids = sids.tolist()
    nchunks = nchunks.tolist()
    starts = starts.tolist()
    clens = clens.tolist()
    lines = []
    for a, b in zip(bounds, bounds[1:]):
        first = min(starts[a:b]) // PARENT_CHUNK_SIZE
        last = min(
            max(s + c for s, c in zip(starts[a:b], clens[a:b])) // PARENT_CHUNK_SIZE,
            nchunks[a] - 1,
        )
        sid = sids[a]
        seq = store.span(sid, first, last)
        base = first * PARENT_CHUNK_SIZE
        for k in range(a, b):
            s = starts[k] - base
            lines.append(b">%d\n%b\n" % (nodes[k], seq[s : s + clens[k] + 1]))
    out.write(b"".join(lines))


def _render_windows_task(task):
    """Render one task in a pool worker into its part file."""
    nt_db_path, cols, part = task
    state = _RECON_STATE
    if state.get("path") != nt_db_path:
        if state.get("db") is not None:
            state["db"].close()
        state["db"] = RocksDB(nt_db_path, read_only=True)
        state["path"] = nt_db_path
    with open(part, "wb") as f:
        _render_windows(state["db"], cols, f)
    return part


def _append_file(src_path, dst_fd):
    """Append ``src_path`` to ``dst_fd`` in the kernel, then delete it."""
    with open(src_path, "rb") as src:
        size = fstat(src.fileno()).st_size
        sent = 0
        while sent < size:
            sent += sendfile(dst_fd, src.fileno(), sent, size - sent)
    remove(src_path)


def write_reconstructed_windows(nt_db, nt_db_path, out, pool=None, workers=1):
    """Write every window to ``out`` as FASTA in node order, rendered in ``pool``."""
    workers = min(workers, _RECON_MAX_WORKERS)
    oc, meta = _recon_meta(nt_db)
    cols = _window_columns(oc, meta)
    n = len(cols[0])
    if not n:
        return
    sids = cols[1]
    run_start = ones(n, bool)
    run_start[1:] = sids[1:] != sids[:-1]
    cost = cumsum(cols[4] + 1 + _RECON_GET_COST * run_start)
    n_tasks = max(workers, -(-int(cost[-1]) // _RECON_TASK_COST))
    cuts = searchsorted(cost, cost[-1] * arange(1, n_tasks) // n_tasks, side="right")
    bounds = unique(concatenate(([0], cuts, [n]))).tolist()
    slices = list(zip(bounds, bounds[1:]))

    if pool is None or workers <= 1:
        for a, b in slices:
            _render_windows(nt_db, tuple(c[a:b] for c in cols), out)
        return

    out.flush()
    wave = workers * _RECON_WAVE_PER_WORKER
    # At most ``workers`` tasks run at once, however large the pool is.
    running = BoundedSemaphore(workers)
    release = lambda _: running.release()
    queued = deque()
    with TemporaryDirectory(dir=get_temp_dir(), ignore_cleanup_errors=True) as part_dir:
        for i, (a, b) in enumerate(slices):
            running.acquire()
            task = (nt_db_path, tuple(c[a:b] for c in cols), path.join(part_dir, str(i)))
            queued.append(pool.apply_async(
                _render_windows_task, (task,), callback=release, error_callback=release
            ))
            while queued and (queued[0].ready() or len(queued) >= wave):
                _append_file(queued.popleft().get(), out.fileno())
        for result in queued:
            _append_file(result.get(), out.fileno())


def _load_touched_chunks(store, sid, items, nchunks):
    """Fetch only the ``pseq`` chunks that ``items`` windows overlap.

    ``items`` is ``[(node, start, clen), ...]``; returns ``{block: bytes}``.
    """
    blocks = set()
    for _, start, clen in items:
        first = start // PARENT_CHUNK_SIZE
        last = min((start + clen) // PARENT_CHUNK_SIZE, nchunks - 1)
        blocks.update(range(first, last + 1))
    return {b: store.chunk(sid, b) for b in sorted(blocks)}


def reconstruct_seqs(nt_db, needed):
    """Return ``{node:int -> window:bytes}`` for the ``needed`` node ids.

    Groups the requested nodes by scaffold and reads only the chunks their
    windows touch, so memory and IO are the returned windows -- not the
    scaffolds they sit on, and not the whole genome.
    """
    oc, meta = _recon_meta(nt_db)
    by_scaffold = defaultdict(list)
    for n in needed:
        v = oc.get(str(n))
        if v:
            by_scaffold[v[0]].append((n, v[1], v[4]))
    out = {}
    lookup = _meta_lookup(meta, by_scaffold)
    store = PseqStore(nt_db)
    for scaffold, items in by_scaffold.items():
        sid, nchunks = lookup[scaffold]
        chunks = _load_touched_chunks(store, sid, items, nchunks)
        for n, start, clen in items:
            first = start // PARENT_CHUNK_SIZE
            last = min((start + clen) // PARENT_CHUNK_SIZE, nchunks - 1)
            offset = start - first * PARENT_CHUNK_SIZE
            if first == last:
                seq = chunks[first]
            else:
                seq = b"".join(chunks[b] for b in range(first, last + 1))
            out[n] = seq[offset : offset + clen + 1]
    return out


def get_hit_seqs_and_headers(nt_db, recipe, nodes_present, hit_nodes):
    """One pass over the nt batches for the genomic Diamond stage.

    Returns ``(head_to_seq, present_headers)``:
      * ``present_headers`` -- every header within the window (``nodes_present``).
        ``getall:filtered_headers`` must stay equal to this set because the
        reporter re-reads those exact headers' sequences from the same store.
      * ``head_to_seq`` -- sequence bytes for ONLY the hit nodes (``hit_nodes``),
        whose sole consumer is ``_extract_hit_sequence(head_to_seq[hit.node])``.

    Splitting the two avoids materialising sequence bytes for the up-to-2D window
    neighbours of every hit (previously stored via ``get_head_to_seq`` and then
    freed unread -- ~95% of the allocated sequence bytes on a large genome).
    """
    if ntbatch_absent(nt_db):
        oc, _ = _recon_meta(nt_db)
        # present_headers = every valid node within +/-window of a hit -- the
        # NodeWindow's membership set, expanded from its raw hit nodes.
        try:
            lo, hi = oc._min, oc._min + oc._n - 1
        except AttributeError:
            keys = [int(k) for k in oc.keys()]
            lo, hi = min(keys), max(keys)
        present = set()
        for h in nodes_present._nodes:
            present.update(nodes_present.span(h, lo, hi))
        present_headers = sorted(present)
        head_to_seq = reconstruct_seqs(
            nt_db, [n for n in hit_nodes if n in nodes_present]
        )
        return head_to_seq, present_headers

    head_to_seq = {}
    present_headers = []
    for i in recipe:
        lines = nt_db.get_bytes(f"ntbatch:{i}")

        start = 0
        while start < len(lines):
            end = lines.find(b"\n", start)
            if end == -1:
                break

            header = int(lines[start + 1 : end])  # Skipping the '>'

            start = end + 1  # Move to the sequence line

            end = lines.find(b"\n", start)
            if end == -1:
                break

            if header in nodes_present:
                present_headers.append(header)
                if header in hit_nodes:
                    head_to_seq[header] = lines[start:end]

            start = end + 1  # Move to the next header

    return head_to_seq, present_headers


# Set before the read pool is forked so workers inherit them instead of
# pickling a million-entry node set to every one of them.
_SCAN_DB_PATH = None
_SCAN_SCANNER = None
_SCAN_STATE = {}


def _scan_batches(batch_ids):
    """Read and scan a slice of the recipe. Runs in a forked read worker."""
    state = _SCAN_STATE
    if not state:
        # A RocksDB handle cannot cross the fork, so each worker opens its own.
        state["db"] = RocksDB(_SCAN_DB_PATH, read_only=True)
    db = state["db"]

    out = {}
    for i in batch_ids:
        _SCAN_SCANNER.scan_into(db.get_bytes(f"ntbatch:{i}"), out)
    return out


def get_head_to_seq(nt_db, recipe, nodes_present, nt_db_path=None, threads=1):
    """Get a dictionary of headers to sequences.

    Args:
    ----
        nt_db (RocksDB): The NT rocksdb database.
        recipe (list[str]): A list of each batch index.
        nodes_present (set[int]): Nodes to keep.
        nt_db_path (str | None): Path to *nt_db*. Required to read in parallel,
            since a RocksDB handle cannot cross a process boundary.
        threads (int): Read workers. 1 reads serially in this process.
    Returns:
    -------
        dict[str, str]: A dictionary of headers to sequences.
    """
    if ntbatch_absent(nt_db):
        return reconstruct_seqs(nt_db, nodes_present)

    # Every record has to be walked to find the ~1% with hits, so the scan runs
    # in Rust; it writes straight into head_to_seq. Reading the blobs is ~4x the
    # cost of scanning them and wrap_rocks holds the GIL, so the batches go to
    # processes when there are enough to be worth the fork.
    if threads > 1 and nt_db_path is not None and len(recipe) > 1:
        global _SCAN_DB_PATH, _SCAN_SCANNER
        _SCAN_DB_PATH = nt_db_path
        # Built once before the fork and inherited. Each worker rebuilding it
        # from the node set cost more CPU than the scan itself.
        _SCAN_SCANNER = NtBatchScanner(list(nodes_present))
        workers = min(threads, len(recipe))
        stride = math.ceil(len(recipe) / workers)
        chunks = [recipe[i:i + stride] for i in range(0, len(recipe), stride)]
        try:
            head_to_seq = {}
            with get_context("fork").Pool(workers) as pool:
                for partial in pool.imap_unordered(_scan_batches, chunks):
                    head_to_seq.update(partial)
            return head_to_seq
        finally:
            _SCAN_DB_PATH = None
            _SCAN_SCANNER = None

    head_to_seq = {}
    scanner = NtBatchScanner(list(nodes_present))
    for i in recipe:
        scanner.scan_into(nt_db.get_bytes(f"ntbatch:{i}"), head_to_seq)

    return head_to_seq


def empty_file(db, nt_db, input_folder, move_dir):
    """Flush empty-run databases and optionally move the input folder.

    Args:
    ----
        db (Any): Value for db.
        nt_db (Any): Value for nt db.
        input_folder (Any): Directory containing input.
        move_dir (Any): Directory containing move.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    if db is not None:
        db.put("getall:presentgenes", "")
        db.close()  # flushes then releases the handle
    # nt_db is opened read_only by callers; nothing to flush.
    if nt_db is not None:
        nt_db.close()

    if move_dir:
        to = path.normpath(input_folder).split(sep)
        if len(to) < 3:
            to.insert(1, move_dir)
        else:
            to.insert(2, move_dir)

        to = sep.join(to)
        try:
            shutil.move(input_folder, to)
        except OSError:
            logerr(f"Warning: Failed to move {input_folder} to {to}")

    return True


# Columns Diamond is asked for, in emit order. Legacy caches also carry
# sstart/send (+ scovhsp); both are dropped at read time, so a stale file
# parses to the same frame a fresh one does.
DIAMOND_COLUMNS = [
    "header",
    "target",
    "frame",
    "evalue",
    "score",
    "qstart",
    "qend",
]
LEGACY_EXTRA_COLUMNS = ["sstart", "send", "coverage"]

_POLARS_TYPES = {
    "header": pl.UInt32,
    "frame": pl.Int8,
    "evalue": pl.Float64,
    "score": pl.Float32,
    # Query coordinates: genome windows are 1494nt and reads nearly always fit
    # 16 bits, which halves two of the widest columns. parse_csv falls back to
    # Int32 for a file that does not fit.
    "qstart": pl.UInt16,
    "qend": pl.UInt16,
    "sstart": pl.UInt32,
    "send": pl.UInt32,
    "coverage": pl.Float32,
}


def diamond_column_count(out_path: str) -> int:
    """Return the number of tab-separated fields in the file's first line."""
    opener = isal_gzip.open if out_path.endswith(".gz") else open
    with opener(out_path, "rt") as f:
        first = f.readline()
    return first.count("\t") + 1 if first else 0


def _column_names(field_count: int) -> list[str] | None:
    """Map a file's field count onto its column names, newest layout first."""
    if field_count == len(DIAMOND_COLUMNS):
        return list(DIAMOND_COLUMNS)
    # Legacy: 9 adds sstart/send, 10 adds scovhsp on top.
    if field_count == 9:
        return DIAMOND_COLUMNS + LEGACY_EXTRA_COLUMNS[:2]
    if field_count == 10:
        return DIAMOND_COLUMNS + LEGACY_EXTRA_COLUMNS
    return None


def _scan_diamond_tsv(out_path, names, schema):
    """Read the Diamond columns of ``out_path`` with the given dtypes."""
    # A fresh category mapping per file: the global one would keep every
    # target from every taxon of an auto run.
    schema = {**schema, "target": pl.Categorical(pl.Categories.random())}
    # scan_csv streams the gzip; read_csv decompresses the whole file into
    # memory first (18GB against 6GB at 1.5e8 rows). Selecting before collect
    # skips the legacy columns while parsing.
    return pl.scan_csv(
        out_path,
        separator="\t",
        has_header=False,
        new_columns=names,
        schema_overrides=schema,
    ).select(DIAMOND_COLUMNS).collect()


def parse_csv(out_path: str) -> pl.DataFrame:
    """Parse a Diamond TSV into the hits frame.

    Args:
    ----
        out_path (str): Path to output file.
    Returns:
    -------
        pl.DataFrame: Hits frame with exactly ``DIAMOND_COLUMNS``, or None when
        the file has no usable columns.
    """
    field_count = diamond_column_count(out_path)
    if field_count <= 1:
        return None

    names = _column_names(field_count)
    if names is None:
        return None

    schema = {k: v for k, v in _POLARS_TYPES.items() if k in names}
    try:
        try:
            frame = _scan_diamond_tsv(out_path, names, schema)
        except pl.exceptions.ComputeError as e:
            # A query longer than 65535nt overflows the UInt16 coordinates.
            if "as dtype `u16`" not in str(e):
                raise
            logv("Query coordinates exceed 16 bits; parsing them as Int32.")
            schema.update(qstart=pl.Int32, qend=pl.Int32)
            frame = _scan_diamond_tsv(out_path, names, schema)
    except OSError as e:
        # A truncated gzip. The caller regenerates on EOFError, which is what
        # Python's gzip module raises for a truncated stream.
        raise EOFError(str(e)) from e

    # The streaming scan leaves thousands of chunks per column. Only these
    # three are pulled into numpy over the whole frame; the rest stay in polars
    # expressions, which read chunked columns directly. Polars releases the GIL
    # while copying, so threads rechunk them in parallel.
    with ThreadPoolExecutor(3) as pool:
        columns = list(pool.map(
            lambda name: frame.get_column(name).rechunk(), ("header", "target", "score"),
        ))
    return frame.with_columns(columns)


def target_codes(df):
    """Physical category codes of ``df["target"]`` as a numpy array."""
    return df["target"].to_physical().to_numpy()


def target_categories(df):
    """Every category of ``df["target"]`` as a Series, in code order."""
    return df["target"].dtype.categories.to_series()


def ref_taxa_index(df, target_to_taxon):
    """Resolve every target category once: its reference taxon, and presence.

    ref_taxa is a function of target alone, so it is never stored per row:
    consumers gather taxon codes for just the rows they touch.

    Returns ``(taxon_index, target_has_hit, present_genes, missing)``:
      * ``taxon_index`` is ``(category_to_taxon, taxa)``; ``category_to_taxon``
        is int32 with a trailing -1, so target code -1 gathers taxon -1 (NaN);
      * ``target_has_hit`` and ``present_genes`` cover targets with a hit;
      * ``missing`` is a hit target absent from the orthoset, or None.
    """
    categories = target_categories(df).to_list()
    # Marking codes replaces a hash scan of the whole target column.
    seen = zeros(len(categories), dtype=bool)
    seen[target_codes(df)] = True

    per_category = []
    target_has_hit, present_genes, missing = set(), set(), None
    for target, hit in zip(categories, seen.tolist()):
        entry = target_to_taxon.get(target)
        # "" marks a target with no taxon; it never becomes a taxon.
        per_category.append("" if entry is None else entry[1])
        if hit:
            target_has_hit.add(target)
            if entry is not None:
                present_genes.add(entry[0])
            elif missing is None:
                missing = target

    taxa, inverse = unique(per_category, return_inverse=True)
    known = taxa != ""

    remap = full(len(taxa), -1, dtype=int32)
    remap[known] = arange(int(known.sum()), dtype=int32)
    category_to_taxon = append(remap[inverse].astype(int32), int32(-1))
    return (category_to_taxon, list(taxa[known])), target_has_hit, present_genes, missing


def unknown_target_error(target):
    """The error for a Diamond hit on a target the orthoset does not have."""
    return RuntimeError(
        f"Diamond hit references unknown target {target!r}. "
        "This usually means the cached Diamond output at 'diamond/<sensitivity>.tsv[.gz]' "
        "is stale relative to the current orthoset. Delete the cached file and rerun, "
        "or regenerate the orthoset with Makeref --diamond."
    )


def gene_index(df, target_to_taxon):
    """Per-target-category gene code, built like ``ref_taxa_index``'s taxon code.

    Trailing -1 so target code -1 gathers gene -1; targets the orthoset doesn't
    know map to -1 as well.
    """
    categories = target_categories(df).to_list()
    per_category = []
    for target in categories:
        entry = target_to_taxon.get(target)
        per_category.append("" if entry is None else entry[0])

    genes, inverse = unique(per_category, return_inverse=True)
    known = genes != ""
    remap = full(len(genes), -1, dtype=int32)
    remap[known] = arange(int(known.sum()), dtype=int32)
    return append(remap[inverse].astype(int32), int32(-1))


def count_genes_per_taxon(df, taxon_index, category_to_gene, rows=None):
    """Distinct genes per reference taxon, over ``rows`` (boolean mask) or all.

    One contribution per (gene, taxon), variants included, because the key is
    the taxon rather than its sequences. Counting query headers instead lets a
    single promiscuous reference contribute one per genomic chunk it lands on:
    an ant reference hitting 870 chunks of one gene took the top slot of every
    gene in a caddisfly run, and it was that gene's worst reference in 69%.

    Same shape as count_headers_per_taxon: ordered by count descending, ties in
    taxon order, zero-count taxa included.
    """
    category_to_taxon, taxa = taxon_index
    codes = target_codes(df)
    if rows is not None:
        codes = codes[rows]

    if not taxa:
        return []
    n_taxa = len(taxa)
    # One int64 key per (gene, taxon), deduped by sorting as above.
    key = pl.col("key")
    distinct = (
        pl.DataFrame({"gene": category_to_gene[codes], "taxon": category_to_taxon[codes]})
        .lazy()
        .filter((pl.col("taxon") >= 0) & (pl.col("gene") >= 0))
        .select(key=pl.col("gene").cast(pl.Int64) * n_taxa + pl.col("taxon"))
        .sort("key")
        .filter((key != key.shift()).fill_null(True))
        .select(key % n_taxa)
        .collect()
    )
    counts = bincount(distinct["key"].to_numpy(), minlength=n_taxa)
    return [(str(taxa[i]), counts[i]) for i in argsort(-counts, kind="stable")]


def count_headers_per_taxon(df, taxon_index, rows=None):
    """Distinct headers per reference taxon, over ``rows`` (boolean mask) or all.

    Deduplication runs in polars.
    Ordered by count descending, ties in taxon order, zero-count taxa
    included: the diamond_top_ref.csv order.
    """
    category_to_taxon, taxa = taxon_index
    codes = target_codes(df)
    header = df["header"].to_numpy()
    if rows is not None:
        codes = codes[rows]
        header = header[rows]

    if not taxa:
        return []
    n_taxa = len(taxa)
    # One int64 key per (header, taxon). Sorting and keeping the first of each
    # run of equal keys dedups without a hash table. Only the per-taxon counts
    # are used.
    key = pl.col("key")
    distinct = (
        pl.DataFrame({"header": header, "taxon": category_to_taxon[codes]})
        .lazy()
        .filter(pl.col("taxon") >= 0)
        .select(key=pl.col("header").cast(pl.Int64) * n_taxa + pl.col("taxon"))
        .sort("key")
        .filter((key != key.shift()).fill_null(True))
        .select(key % n_taxa)
        .collect()
    )
    counts = bincount(distinct["key"].to_numpy(), minlength=n_taxa)
    return [(str(taxa[i]), counts[i]) for i in argsort(-counts, kind="stable")]


def top_ref_row_mask(df, taxon_index, top_refs):
    """Boolean row mask: the hit's reference taxon is in ``top_refs``.

    Resolved per category first, so the rows need one bool gather rather than
    a string ``isin`` over the whole frame.
    """
    category_to_taxon, taxa = taxon_index
    # Trailing False catches taxon code -1 (target with no taxon).
    taxon_is_top = array([t in top_refs for t in taxa] + [False], dtype=bool)
    category_is_top = taxon_is_top[category_to_taxon]
    return category_is_top[target_codes(df)]


def select_hits(df, target_to_taxon, gene_taxons, *, genome, debug):
    """Apply the per-header hit filters to every header at once.

    For each run of rows sharing a header:
      * pool: keep targets whose summed score is >= 90% of the best target's;
      * multi: where hits span several genes, kick each candidate that overlaps
        the top hit by >= 30% with a >= 1.1x score gap, and drop every hit
        sharing a kicked uid;
      * emit: reads keep the first survivor per frame; genome runs the multi
        step per frame and keeps the first survivor per gene, or only the top
        hit when the frame has one gene.

    A row only counts when its taxon is a top ref (``gene_taxons``) for its
    target's own gene.

    The Python loop this replaces fixed the tie orders, which are kept: a
    header's hits are visited by first appearance of their target and then
    row, and genome frames in the order that visit first meets them; each sort
    is stable descending by score over that visit order.

    Returns ``(output, multi_kicks, log_lines)``; ``output`` maps gene to hits
    in emission order.
    """
    output = defaultdict(list)
    if df["target"].null_count():
        # Not reachable from a Diamond TSV (every row carries a target).
        raise ValueError("target column contains nulls")
    codes = target_codes(df)
    if codes.size == 0:
        return output, 0, []

    # target, gene, ref and top-ref validity depend only on the target, so they
    # are resolved once per category actually present (filtering rows does not
    # prune categories).
    categories = target_categories(df)
    size = categories.len()
    cat_target, cat_gene, cat_ref = [None] * size, [None] * size, [None] * size
    valid = zeros(size, dtype=bool)
    gene_id = full(size, -1, dtype=int32)
    target_id = full(size, -1, dtype=int32)
    gene_ids, target_ids, unknown = {}, {}, []
    # Codes are bounded integers: mark them, rather than unique()'s sort.
    seen = zeros(size, dtype=bool)
    seen[codes] = True
    present = flatnonzero(seen)
    for code, key in zip(present.tolist(), categories.gather(present).to_list()):
        entry = target_to_taxon.get(key)
        if entry is None:
            unknown.append(code)
            continue
        gene, ref = entry[0], entry[1]
        target = key.split("|", 1)[1] if "|" in key else key
        cat_target[code], cat_gene[code], cat_ref[code] = target, gene, ref
        valid[code] = ref in gene_taxons.get(gene, ())
        gene_id[code] = gene_ids.setdefault(gene, len(gene_ids))
        target_id[code] = target_ids.setdefault(target, len(target_ids))

    if unknown:
        # The Diamond mains raise this from ref_taxa_index's ``missing`` first.
        first = int(flatnonzero(isin(codes, unknown))[0])
        raise unknown_target_error(categories[int(codes[first])])

    group = ["run", "frame"] if genome else ["run"]
    reverse = pl.col("frame") < 0
    ranked = (
        df.select(
            "header", "frame", "evalue", "qstart", "qend",
            score32=pl.col("score"),
            code=pl.col("target").to_physical(),
        )
        .with_columns(
            pl.Series("keep", valid[codes]),
            pl.Series("gene", gene_id[codes]),
            pl.Series("target", target_id[codes]),
        )
        .lazy()
        .filter(pl.col("keep"))
        .with_columns(
            row=pl.int_range(pl.len(), dtype=pl.Int64),
            # Header rows are contiguous; a run is one header's block.
            run=(pl.col("header") != pl.col("header").shift()).fill_null(True).cum_sum(),
            # Float64 like the loop's Python sums; float32 scores of similar
            # magnitude add exactly in float64, so summation order is moot.
            score=pl.col("score32").cast(pl.Float64),
            qs=pl.when(reverse).then(pl.col("qend")).otherwise(pl.col("qstart")).cast(pl.Int64),
            qe=pl.when(reverse).then(pl.col("qstart")).otherwise(pl.col("qend")).cast(pl.Int64),
        )
        .with_columns(
            pool=pl.col("score").sum().over("run", "target"),
            visit=pl.col("row").min().over("run", "target") * pl.len() + pl.col("row"),
        )
        .filter(pl.col("pool") >= pl.col("pool").max().over("run") * 0.9)
    )
    if genome:
        ranked = ranked.with_columns(first_visit=pl.col("visit").min().over(group)).sort(
            ["run", "first_visit", "score", "visit"], descending=[False, False, True, False]
        )
    else:
        ranked = ranked.sort(["run", "score", "visit"], descending=[False, True, False])

    first = lambda c: pl.col(c).first().over(group)
    master_score = first("score")
    ranked = (
        ranked.with_columns(
            pos=pl.int_range(pl.len()).over(group),
            genes=pl.col("gene").n_unique().over(group),
        )
        .with_columns(
            kick=(pl.col("genes") > 1)
            & (pl.col("pos") > 0)
            & (pl.col("gene") != first("gene"))
            & ((first("qe") - first("qs")) != 0)
            & (
                (pl.min_horizontal(first("qe"), pl.col("qe")) - pl.max_horizontal(first("qs"), pl.col("qs")))
                .clip(lower_bound=0)
                / (first("qe") - first("qs"))
                >= 0.3
            )
            & (
                pl.when((master_score == 0) | (pl.col("score") == 0))
                .then(0.0)
                .otherwise(
                    pl.max_horizontal(master_score, pl.col("score"))
                    / pl.min_horizontal(master_score, pl.col("score"))
                )
                >= 1.1
            )
        )
        .collect()
    )
    multi_kicks = int(ranked["kick"].sum())

    # Kicks match on the uid string, so a kick also drops other hits that share
    # the uid. Only groups with a kick need uids; they are few, so this runs in
    # Python and mirrors the loop's string sets directly.
    names = list(target_ids)
    genes = list(gene_ids)
    skipped, log_lines = [], []
    kicked_groups = ranked.filter(pl.col("kick").any().over(group))
    if kicked_groups.height:
        cols = kicked_groups.select(
            "row", "run", "frame", "header", "target", "gene", "code", "qs", "qe", "kick", "score32"
        )
        rows_l, run_l, frame_l, node_l, tid_l, gid_l, code_l, qs_l, qe_l, kick_l, score_l = (
            cols[c].to_list() for c in cols.columns
        )
        start = 0
        total = len(rows_l)
        while start < total:
            end = start + 1
            key = (run_l[start], frame_l[start]) if genome else run_l[start]
            while end < total and ((run_l[end], frame_l[end]) if genome else run_l[end]) == key:
                end += 1
            members = range(start, end)
            uids = [f"{node_l[i]}{names[tid_l[i]]}{qs_l[i]}" for i in members]
            kicked = {uids[i - start] for i in members if kick_l[i]}
            dropped = [uids[i - start] in kicked for i in members]
            skipped.extend(rows_l[i] for i in members if dropped[i - start])

            if debug and not genome:
                m = start
                for i in members:
                    if kick_l[i] and frame_l[i] != frame_l[m]:
                        log_lines.append(",".join(str(f) for f in (
                            genes[gid_l[i]], node_l[i], frame_l[i], cat_ref[code_l[i]], score_l[i], qs_l[i], qe_l[i],
                            "Kicked out by",
                            genes[gid_l[m]], node_l[m], frame_l[m], cat_ref[code_l[m]], score_l[m], qs_l[m], qe_l[m],
                        )))
            elif debug:
                kept = {}
                for i in members:
                    if not dropped[i - start] and gid_l[i] not in kept:
                        kept[gid_l[i]] = i
                for i in members:
                    if not dropped[i - start]:
                        continue
                    winner = None
                    for g, k in kept.items():
                        if g != gid_l[i] and (winner is None or score_l[k] > score_l[winner]):
                            winner = k
                    line = f"{genes[gid_l[i]]}, {node_l[i]}, {score_l[i]}, {qs_l[i]}, {qe_l[i]}"
                    if winner is not None:
                        w = winner
                        line += (f" Multi kicked out by {genes[gid_l[w]]}, {node_l[w]}, "
                                 f"{score_l[w]}, {qs_l[w]}, {qe_l[w]}")
                    else:
                        line += " Multi kicked"
                    log_lines.append(line)
            start = end

    live = ranked.filter(~pl.col("row").is_in(skipped)) if skipped else ranked
    if genome:
        emitted = live.filter(
            pl.when(pl.col("genes") > 1)
            .then(pl.struct("run", "frame", "gene").is_first_distinct())
            .otherwise(pl.col("pos") == 0)
        )
    else:
        emitted = live.filter(pl.struct("run", "frame").is_first_distinct())

    # Group by gene before building, keeping emission order inside each gene
    # and genes in order of first emission: one comprehension, then a slice
    # per gene instead of a dict append per hit.
    # The position must be global: int_range inside over() counts per group.
    emitted = (
        emitted.with_columns(position=pl.int_range(pl.len()))
        .with_columns(first=pl.col("position").min().over("gene"))
        .sort("first", maintain_order=True)
    )
    hits = [
        Hit(node, (t := cat_target[c]), fr, ev, sc, qs, qe, cat_gene[c], f"{node}{t}{qs}", cat_ref[c])
        for node, c, fr, ev, sc, qs, qe in zip(
            *(emitted[col].to_list() for col in ("header", "code", "frame", "evalue", "score32", "qs", "qe"))
        )
    ]
    start = 0
    for code, count in zip(*(
        emitted.group_by("first", maintain_order=True)
        .agg(pl.col("code").first(), count=pl.len())
        .select("code", "count")
        .get_columns()
    )):
        count = int(count)
        output[cat_gene[int(code)]] = hits[start:start + count]
        start += count
    return output, multi_kicks, log_lines


def _run_diamond(
    diamond_db_path: str,
    input_file_name: str,
    out_path: str,
    sensitivity: str,
    precise_diamond_threshold: Decimal,
    top_amount: int,
    num_threads: int,
    gfm: str,
    verbose: int,
    table: int = 1,
    min_orf: int = 30,
) -> str:
    """Run diamond blastx and return the (possibly .gz) output path."""
    quiet_flag = ["--quiet"] if verbose == 0 else []

    if sensitivity in {"more", "very", "mid", "ultra"}:
        sensitivity += "-sensitive"

    top_args = [] if gfm != "normal" else ["--top", str(top_amount)]

    cmd = [
        "diamond", "blastx",
        "-d", diamond_db_path,
        "-q", input_file_name,
        "-o", out_path,
        "-c", "1",
        f"--{sensitivity}",
        "--masking", "0",
        "-e", str(precise_diamond_threshold),
        "--compress", "1",
        "--outfmt", "6",
        "qseqid", "sseqid", "qframe", "evalue", "bitscore", "qstart", "qend",
        *quiet_flag,
        *top_args,
        "--min-orf", str(min_orf),
        "--max-hsps", "0",
        "--query-gencode", str(table),
        "-p", str(num_threads),
    ]

    run_tool(cmd, "Diamond")

    # Diamond --compress may append .gz
    if not path.exists(out_path) and path.exists(out_path + ".gz"):
        out_path += ".gz"

    return out_path


def _extract_hit_sequence(
    hit: ReporterHit,
    head_to_seq: dict,
    map_full_sequence: bool,
) -> str:
    """Extract and orient the NT sequence for a single hit."""
    raw = head_to_seq[hit.node]

    if map_full_sequence:
        seq = raw.decode()
        if hit.frame < 0:
            seq = bio_revcomp(seq)
        seq = seq[abs(hit.frame) - 1:]
        remainder = len(seq) % 3
        if remainder:
            seq = seq[:-remainder]
        return seq

    seq = raw[hit.qstart - 1: hit.qend].decode()
    if hit.frame < 0:
        seq = bio_revcomp(seq)
    return seq


# Decompressed text pulled through per pass when rewriting a cache in place.
_REWRITE_CHUNK = 64 << 20


def rewrite_legacy_diamond_tsv(out_path: str, verbose: int = 0) -> bool:
    """Strip the unused trailing columns from a cached Diamond TSV, in place.

    Older runs emitted sstart/send (+ scovhsp), which nothing downstream reads,
    so a cached file spends ~17% of its bytes on columns the parse discards.
    Streams rather than loading the file, and swaps the result in atomically so
    an interrupted rewrite leaves the original cache untouched.

    Returns True when a rewrite happened.
    """
    field_count = diamond_column_count(out_path)
    keep = len(DIAMOND_COLUMNS)
    if field_count <= keep or _column_names(field_count) is None:
        return False

    drop = field_count - keep
    is_gz = out_path.endswith(".gz")
    read_open = isal_gzip.open if is_gz else open
    before = stat(out_path).st_size
    mode = stat(out_path).st_mode & 0o777
    logv(
        f"Trimming {drop} unused column(s) from cached Diamond output "
        f"({before / 1e9:.1f} GB). One-time migration.",
        level=0,
    )

    tmp_path = None
    try:
        with NamedTemporaryFile(
            dir=path.dirname(out_path) or ".",
            prefix=path.basename(out_path) + ".trim",
            delete=False,
        ) as tmp:
            tmp_path = tmp.name

        # isal reads ~5x faster, but only compresses to level 3 -- which would
        # leave the trimmed file BIGGER than the one it replaces. Write stdlib.
        write_open = (
            (lambda f, m: gzip.open(f, m, compresslevel=6)) if is_gz else open
        )
        with read_open(out_path, "rt") as src, write_open(tmp_path, "wt") as dst:
            carry = ""
            while True:
                block = src.read(_REWRITE_CHUNK)
                if not block:
                    break
                block = carry + block
                # Hold back a partial trailing line for the next pass.
                cut = block.rfind("\n")
                if cut == -1:
                    carry = block
                    continue
                carry = block[cut + 1:]
                dst.write(
                    "\n".join(
                        line.rsplit("\t", drop)[0] for line in block[:cut].split("\n")
                    )
                )
                dst.write("\n")
            if carry.strip():
                dst.write(carry.rsplit("\t", drop)[0] + "\n")

        after = stat(tmp_path).st_size
        chmod(tmp_path, mode)
        os_replace(tmp_path, out_path)
        tmp_path = None
    except BaseException:
        if tmp_path and path.exists(tmp_path):
            remove(tmp_path)
        raise

    logv(
        f"Trimmed cached Diamond output: {before / 1e9:.1f} GB -> "
        f"{after / 1e9:.1f} GB ({100 * (1 - after / before):.0f}% smaller).",
        level=0,
    )
    return True


def _try_load_existing_results(out_path: str, verbose: int) -> pl.DataFrame | None:
    """Try to load a pre-existing Diamond TSV; return None on failure."""
    if not path.exists(out_path) or stat(out_path).st_size == 0:
        return None
    try:
        return parse_csv(out_path)
    except EOFError as e:
        logv("Failed to read CSV due to EOFError. Diamond will now regenerate.", level=0)
        if verbose > 1:
            print(e)
        return None


def _run_internal_filters(output, pool, debug):
    """Run the per-gene internal-overlap filter, mutating ``output`` in place.

    Returns ``(internal_kicks, node_list, log_lines)``.  ``node_list`` is the
    raw list of every hit node id; callers wrap it (genome in ``NodeWindow``,
    reads in a ``set``).
    """
    requires_internal = defaultdict(dict)
    internal_order = []
    node_list = []
    for gene, hits in output.items():
        counter = Counter(h.node for h in hits).most_common()
        node_list.extend(h.node for h in hits)

        multi_nodes = {node for node, count in counter if count > 1}
        if not multi_nodes:
            continue
        total_multi = sum(c for _, c in counter if c > 1)
        for hit in hits:
            if hit.node in multi_nodes:
                requires_internal[gene].setdefault(hit.node, []).append(hit)
        internal_order.append((gene, total_multi))

    internal_order.sort(key=lambda x: x[1], reverse=True)

    internal_args = [
        InternalArgs(gene, list(requires_internal[gene].values()), debug)
        for gene, _ in internal_order
    ]
    if pool is not None:
        internal_results = pool.map(internal_filter, internal_args)
    else:
        internal_results = [internal_filter(a) for a in internal_args]

    internal_kicks = 0
    log_lines = []
    for result in internal_results:
        internal_kicks += result.kick_count
        if debug:
            log_lines.extend(result.log)
        output[result.gene] = [
            h for h in output[result.gene] if h.uid not in result.this_kicks
        ]

    return internal_kicks, node_list, log_lines


def _do_top_reference(
    args,
    orthoset_path,
    input_path,
    present_genes,
    target_to_taxon,
    exclusive_refs,
    most_common,
    valid_variants,
    pool,
    base_genes=(),
    ref_orders=None,
):
    """Select + realign top references per gene.

    Returns ``(top_ref_picked, quick_top_ref, ref_groups)``.  ``exclusive_refs`` is the set
    of reference headers to exclude (genome passes a real set; reads passes an
    empty set).  Persisting ``getall:valid_refs`` is left to the caller.
    ``base_genes`` have no hit; each gets a top file of all its references and
    stays out of the returned picks.  Under multi/exonfinder an over-cap present
    gene is split into groups cut from ``ref_orders``; ``ref_groups`` maps it to
    ``{group gene: reference headers}``.
    """
    orthoset_raw_path = path.join(orthoset_path, "raw")
    top_path = top_dir(input_path, args.orthoset)

    if args.regen_top and path.exists(top_path):
        shutil.rmtree(top_path)
    makedirs(top_path, exist_ok=True)
    ensure_flat_available(top_path)

    # Build per-gene target-to-taxa lookup
    gene_target_to_taxa = defaultdict(dict)
    for target, (gene, taxa, _) in target_to_taxon.items():
        clean_target = target.split("|", 1)[1] if "|" in target else target
        gene_target_to_taxa[gene][clean_target] = taxa

    # Find best available orthoset alignment path
    ortho_path = orthoset_raw_path
    suffix = ".fa"
    for candidate in [
        path.join(orthoset_path, d)
        for d in ("final", "cleaned", "trimmed", "aln")
    ]:
        if path.exists(candidate):
            ortho_path = candidate
            suffix = ".aln.fa"
            break

    base_genes = [gene for gene in base_genes if gene in gene_target_to_taxa]
    top_genes = [(gene, valid_variants[gene]) for gene in present_genes]
    top_genes += [(gene, list(gene_target_to_taxa[gene])) for gene in base_genes]

    most_common_lookup = dict(most_common)
    ref_orders = ref_orders or {}
    grouped = args.gene_finding_mode in GROUPED_MODES
    present = set(present_genes)
    cache_dir = getattr(args, "top_ref_cache", None)
    if cache_dir:
        makedirs(cache_dir, exist_ok=True)
    arguments = [
        (
            exclusive_refs,
            args.compress,
            ortho_path,
            suffix,
            most_common_lookup,
            gene_target_to_taxa[gene],
            variants,
            top_path,
            gene,
            args.top_ref_min,
            args.top_ref_max,
            args.top_ref_limit,
            args.align_method,
            ref_orders.get(gene),
            grouped and gene in present,
            cache_dir,
        )
        for gene, variants in top_genes
    ]

    # Clean stale files
    kept = {gene for gene, _ in top_genes}
    for item in listdir(top_path):
        if item.split(".", 1)[0] not in kept and ".aln.fa" in item:
            remove(path.join(top_path, item))

    if pool is not None:
        top_ref_result = pool.starmap(top_reference_realign, arguments)
    else:
        top_ref_result = [top_reference_realign(*a) for a in arguments]

    top_ref_picked = {gene: chosen for gene, chosen, _ in top_ref_result[: len(present_genes)]}
    ref_groups = {gene: groups for gene, _, groups in top_ref_result[: len(present_genes)] if groups}
    quick_top_ref = set()
    for gene in present_genes:
        quick_top_ref.update(top_ref_picked[gene])

    seal_flat(top_path)
    clear_search_caches(run_root(input_path, args.orthoset))
    return top_ref_picked, quick_top_ref, ref_groups
