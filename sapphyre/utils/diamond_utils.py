from bisect import bisect_left
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
import math
import gzip
from os import chmod, listdir, makedirs, path, remove, replace as os_replace, sep, stat
import shutil
from multiprocessing import get_context
from tempfile import NamedTemporaryFile

import pyarrow as pa
from pyarrow import csv as pa_csv
from msgspec import Struct
from pandas import Categorical, DataFrame
from sapphyre_tools import bio_revcomp, NtBatchScanner
from wrap_rocks import RocksDB
from numpy import (
    append,
    arange,
    array,
    concatenate,
    empty,
    flatnonzero,
    full,
    int32,
    int64,
    unique,
)
from isal import igzip as isal_gzip

from .checkpoint import clear_flat_seal
from .common import (
    famsa_align,
    get_overlap_amount,
    get_score_difference,
    log_worker_errors,
    NTBATCH_ABSENT_KEY,
    PARENT_CHUNK_SIZE,
    run_tool,
    top_dir,
)
from .core import get_temp_dir, logerr, logv
from .parsers import parse_fasta, parse_fasta_headers, write_fasta


# ---------------------------------------------------------------------------
# Shared constants + structs (diamond genome + reads paths)
# ---------------------------------------------------------------------------

# Due to the thread bottleneck of chunking a ceiling is set on the threads post reporter
THREAD_CAP = 32
# Minimum amount of hits to delegate to a process
MINIMUM_CHUNKSIZE = 5000
MAP_MODES = frozenset({"map", "mapmulti"})
DIAMOND_EXTENSIONS = [".tsv.gz", ".tsv.tar.gz", ".tsv"]


class ProcessingArgs(Struct, frozen=True):
    i: int
    grouped_data: DataFrame
    target_to_taxon: dict[str, tuple[str, str, int]]
    gene_taxons: dict[str, set[str]]
    debug: bool
    # Built once by the caller and inherited by forked workers; a chunk's
    # categories are the whole frame's, so rebuilding it per chunk repeats
    # every target once per chunk.
    category_maps: tuple | None = None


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


class MultiArgs(Struct, frozen=True):
    hits: list[Hit]
    debug: bool


class MultiReturn(Struct, frozen=True):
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
    gfm,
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
):
    """Select top references for a gene, realign them, and write output.

    Args:
    ----
        exclusive_refs (Any): Value for exclusive refs.
        compress (Any): Whether to gzip-compress output files.
        gfm (Any): Value for gfm.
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
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    out = []
    gene_path = path.join(ortho_path, gene + suffix)
    if not path.exists(gene_path):
        gene_path = gene_path + ".gz"

    if not path.exists(gene_path):
        print("ERROR: Could not find gene path for", gene)
        return gene, []

    try:
        source = list(parse_fasta(gene_path, True))
    except Exception:
        logerr(f"Warning: Failed to parse fasta for {gene}")
        return gene, []
    top_chosen = []
    ref_to_seq = defaultdict(list)
    special_logic_for = {
        "normal",
        "exonfinder",
        "prokka",
        "multi",
        "mapmulti",
        "mapreads",
    }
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

    current_count = 0
    for taxon, this_seqs in this_ref_seqs:
        for header, seq in this_seqs:
            top_chosen.append(taxon)
            out.append((header, seq))
        current_count += 1

        if current_count == top_ref_arg_max:
            break

    if gfm in special_logic_for and len(out) < top_ref_arg_min:
        out = []
        top_chosen = []
        for header, seq in source:
            header = header.split(" ", 1)[0]
            key = f"{gene}|{header}"
            taxon = target_to_taxon_get(header) or target_to_taxon_get(key)
            if not taxon:
                continue
            top_chosen.append(taxon)
            out.append((header, seq.replace("-", "")))

            if len(out) >= top_ref_arg_limit:
                if path.exists(out_path):
                    remove(out_path)
                return gene, []

    if len(out) == 0:
        return gene, top_chosen

    header_set = set(header for header, _ in out)

    if len(out) == 1:
        write_fasta(out_path, out, compress)
        return gene, top_chosen

    if path.exists(out_path):
        if header_set == set(parse_fasta_headers(out_path)):
            if compress:
                write_fasta(out_path, out, compress)
            return gene, top_chosen
    else:
        compressed_path = out_path + ".gz"
        if path.exists(compressed_path):
            if header_set == set(parse_fasta_headers(compressed_path)):
                return gene, top_chosen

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

    return gene, top_chosen


def multi_filter(this_args: MultiArgs) -> tuple[list, int, list]:
    """Filter out hits that imprecisely map to multiple genes.

    Args:
    ----
        this_args (MultiArgs): The arguments for the multi_filter function.

    Returns:
    -------
        tuple[list, int, list]: A tuple containing a list of filtered hits, the number of hits filtered, and a list of debug rows.
    """
    # Global variables for the multi_filter function.
    MULTI_PERCENTAGE_OF_OVERLAP = 0.3
    MULTI_SCORE_DIFFERENCE = 1.1

    log = []

    # Assign the highest scoring hit as the 'master'
    master = this_args.hits[0]

    # Assign all the lower scoring hits as 'candidates'
    candidates = this_args.hits[1:]
    kicks = set()
    passes = len(this_args.hits)

    for i, candidate in enumerate(candidates, 1):
        # Skip if the candidate has been kicked already or if master and candidate are internal hits:
        if not candidate or master.gene == candidate.gene:
            continue

        # Get the distance between the master and candidate
        distance = master.qend - master.qstart
        if distance == 0:
            continue

        # Get the amount and percentage overlap between the master and candidate
        amount_of_overlap = get_overlap_amount(
            master.qstart,
            master.qend,
            candidate.qstart,
            candidate.qend,
        )
        percentage_of_overlap = amount_of_overlap / distance
        # If the overlap is greater than 30% and the score difference is greater than 5%
        if percentage_of_overlap >= MULTI_PERCENTAGE_OF_OVERLAP:
            score_difference = get_score_difference(master.score, candidate.score)
            if score_difference >= MULTI_SCORE_DIFFERENCE:
                # Kick the candidate
                passes -= 1
                kicks.add(candidate.uid)
                if this_args.debug:
                    if candidate.frame != master.frame:
                        log.append(
                            (
                                candidate.gene,
                                candidate.node,
                                candidate.frame,
                                candidate.ref,
                                candidate.score,
                                candidate.qstart,
                                candidate.qend,
                                "Kicked out by",
                                master.gene,
                                master.node,
                                master.frame,
                                master.ref,
                                master.score,
                                master.qstart,
                                master.qend,
                            ),
                        )
    return MultiReturn(len(this_args.hits) - passes, log, kicks)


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

    __slots__ = ("_nodes", "_window")

    def __init__(self, nodes, window):
        self._nodes = sorted(nodes)
        self._window = window

    def __contains__(self, header):
        nodes = self._nodes
        if not nodes:
            return False
        window = self._window
        idx = bisect_left(nodes, header)
        if idx < len(nodes) and nodes[idx] - header <= window:
            return True
        if idx > 0 and header - nodes[idx - 1] <= window:
            return True
        return False


def f64_le_threshold(d):
    """Largest float ``t`` with ``(a <= t) == (a <= d)`` for every float ``a``.

    A pandas ``float64`` column compared against a ``Decimal`` scalar is
    evaluated element-by-element in object dtype (~1000x slower than a
    float-vs-float vectorised compare).  Casting the Decimal to float is not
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
    meta = {}
    for row in nt_db.get("scaffold_index").splitlines():
        p = row.split("\t")
        if len(p) == 4:
            length = int(p[3])
            meta[p[0]] = (int(p[1]), -(-length // PARENT_CHUNK_SIZE))
    st = (oc, meta)
    _recon_meta_slot["db"] = nt_db
    _recon_meta_slot["st"] = st
    return st


def _load_scaffold(nt_db, sid, nchunks):
    return b"".join(nt_db.get_bytes(f"pseq:{sid}:{b}") for b in range(nchunks))


def iter_reconstructed_windows(nt_db):
    """Yield ``(node:int, window:bytes)`` for every window in node order.

    Node order equals the old ntbatch write order (prepare chomps scaffolds
    sequentially), so consecutive nodes share a scaffold and only one scaffold
    is held in memory at a time.
    """
    oc, meta = _recon_meta(nt_db)
    cur = None
    seq = None
    for node in oc:
        scaffold, start, _end, _plen, clen = oc[node]
        if scaffold != cur:
            sid, nchunks = meta[scaffold]
            seq = _load_scaffold(nt_db, sid, nchunks)
            cur = scaffold
        yield int(node), seq[start : start + clen + 1]


def _load_touched_chunks(nt_db, sid, items, nchunks):
    """Fetch only the ``pseq`` chunks that ``items`` windows overlap.

    ``items`` is ``[(node, start, clen), ...]``; returns ``{block: bytes}``.
    """
    blocks = set()
    for _, start, clen in items:
        first = start // PARENT_CHUNK_SIZE
        last = min((start + clen) // PARENT_CHUNK_SIZE, nchunks - 1)
        blocks.update(range(first, last + 1))
    return {b: nt_db.get_bytes(f"pseq:{sid}:{b}") for b in sorted(blocks)}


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
    for scaffold, items in by_scaffold.items():
        sid, nchunks = meta[scaffold]
        chunks = _load_touched_chunks(nt_db, sid, items, nchunks)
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
        window = nodes_present._window
        present = set()
        for h in nodes_present._nodes:
            present.update(range(max(lo, h - window), min(hi, h + window) + 1))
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

_ARROW_TYPES = {
    "header": pa.uint32(),
    # Dictionary straight out of the reader: a few thousand distinct targets
    # over ~1e9 rows, and to_pandas gives a Categorical without ever
    # materialising a string per row.
    "target": pa.dictionary(pa.int32(), pa.string()),
    "frame": pa.int8(),
    "evalue": pa.float64(),
    "score": pa.float32(),
    "qstart": pa.int32(),
    "qend": pa.int32(),
    "sstart": pa.uint32(),
    "send": pa.uint32(),
    "coverage": pa.float32(),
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


def parse_csv(out_path: str) -> DataFrame:
    """Parse a Diamond TSV into the hits frame.

    Args:
    ----
        out_path (str): Path to output file.
    Returns:
    -------
        DataFrame: Hits frame with exactly ``DIAMOND_COLUMNS``, or None when the
        file has no usable columns.
    """
    field_count = diamond_column_count(out_path)
    if field_count <= 1:
        return None

    names = _column_names(field_count)
    if names is None:
        return None

    table = pa_csv.read_csv(
        out_path,
        read_options=pa_csv.ReadOptions(column_names=names),
        parse_options=pa_csv.ParseOptions(delimiter="\t"),
        convert_options=pa_csv.ConvertOptions(
            column_types={k: v for k, v in _ARROW_TYPES.items() if k in names},
            # Legacy columns are never read downstream, so skip them here
            # rather than paying ~17% of the file in memory to drop later.
            include_columns=DIAMOND_COLUMNS,
        ),
    )

    # self_destruct frees each Arrow column as it is converted instead of
    # holding the table and the frame at once; split_blocks keeps pandas from
    # consolidating them straight back into one allocation. Costs ~17% of peak
    # at 1e8 rows. The table must not be touched afterwards.
    return table.to_pandas(self_destruct=True, split_blocks=True)


def ref_taxa_index(df, target_to_taxon):
    """Map each target CATEGORY to a reference-taxon code.

    ref_taxa is a function of target alone, so it is never stored per row:
    consumers gather taxon codes for just the rows they touch.  At 9e8 rows a
    materialised column cost a ~3.5GB int32 gather plus the column itself.

    Returns ``(category_to_taxon, taxa)``.  ``category_to_taxon`` is int32 with
    a trailing -1, so target code -1 gathers taxon -1 (NaN).
    """
    categories = df["target"].cat.categories
    # "" marks a target with no taxon; it never becomes a taxon.
    per_category = [
        target_to_taxon[t][1] if t in target_to_taxon else ""
        for t in categories
    ]
    taxa, inverse = unique(per_category, return_inverse=True)
    known = taxa != ""

    remap = full(len(taxa), -1, dtype=int32)
    remap[known] = arange(int(known.sum()), dtype=int32)
    category_to_taxon = append(remap[inverse].astype(int32), int32(-1))
    return category_to_taxon, list(taxa[known])


def ref_taxa_of(df, taxon_index, rows=None):
    """ref_taxa as a Categorical for ``rows`` of ``df`` (a boolean mask, or all).

    Categories are always the full ``taxa`` list, so value_counts orders ties
    exactly as it did on the materialised column.
    """
    category_to_taxon, taxa = taxon_index
    codes = df["target"].cat.codes.to_numpy()
    if rows is not None:
        codes = codes[rows]
    return Categorical.from_codes(category_to_taxon[codes], categories=taxa)


def top_ref_row_mask(df, taxon_index, top_refs):
    """Boolean row mask: the hit's reference taxon is in ``top_refs``.

    Resolved per category first, so the rows need one bool gather rather than
    a string ``isin`` over the whole frame.
    """
    category_to_taxon, taxa = taxon_index
    # Trailing False catches taxon code -1 (target with no taxon).
    taxon_is_top = array([t in top_refs for t in taxa] + [False], dtype=bool)
    category_is_top = taxon_is_top[category_to_taxon]
    return category_is_top[df["target"].cat.codes.to_numpy()]


def build_target_category_maps(df, target_to_taxon, gene_taxons):
    """Resolve the hot loop's per-target facts once per CATEGORY.

    ``target``, ``gene``, ``ref`` and the ``gene_taxons`` membership test are
    functions of the target alone, but the loop evaluated them per ROW -- with
    ~5e5 targets over ~1e8 rows that repeats identical work ~300x, and the
    membership test scans a list each time.

    Returns four lists indexed by the frame's target codes.  ``genes[c] is
    None`` marks a target missing from the orthoset; callers raise against the
    offending row so the error still names a header.
    """
    categories = df["target"].cat.categories
    size = len(categories)
    targets = [None] * size
    genes = [None] * size
    refs = [None] * size
    valid = [False] * size

    # Filtering rows does not prune categories, so the frame still carries
    # every target in the orthoset (2.4e6 for endopterygota) while the rows
    # reference far fewer. Resolve only the codes actually present.
    for code in unique(df["target"].cat.codes.to_numpy()).tolist():
        key = categories[code]
        entry = target_to_taxon.get(key)
        if entry is None:
            continue
        gene, ref = entry[0], entry[1]
        targets[code] = key.split("|", 1)[1] if "|" in key else key
        genes[code] = gene
        refs[code] = ref
        # Membership is per gene/ref, so the list scan happens once per target.
        valid[code] = ref in gene_taxons.get(gene, ())
    return targets, genes, refs, valid


def drop_unmatchable_rows(df, category_maps):
    """Drop rows whose target can never yield a hit for its own gene.

    The top-ref filter keeps a row when its taxon is a top ref of ANY gene;
    process_lines then skips it unless the taxon is a top ref of the target's
    gene. Dropping those here keeps them out of the workers and the result
    pickling. Rows whose target is missing from the orthoset are kept so
    process_lines still raises on them.
    """
    _, cat_gene, _, cat_valid = category_maps
    # Trailing True keeps a null target code so hit_columns still rejects it.
    keep = array(
        [valid or gene is None for valid, gene in zip(cat_valid, cat_gene)] + [True],
        dtype=bool,
    )
    rows = keep[df["target"].cat.codes.to_numpy()]
    return df if rows.all() else df[rows]


def hit_columns(df):
    """Column arrays for the hot loop, target as CODES not strings.

    ``df["target"].to_numpy()`` would materialise one Python string per row;
    the codes index the maps from ``build_target_category_maps`` instead.
    """
    codes = df["target"].cat.codes.to_numpy()
    if codes.size and codes.min() < 0:
        # Would silently index the maps from the end. Not reachable from a
        # Diamond TSV (every row carries a target), so fail loudly if it is.
        raise ValueError("target column contains nulls")
    return (
        df["header"].to_numpy(),
        codes,
        df["frame"].to_numpy(),
        df["evalue"].to_numpy(),
        df["score"].to_numpy(),
        df["qstart"].to_numpy(),
        df["qend"].to_numpy(),
    )


def header_run_bounds(df):
    """Return ``(starts, ends)`` positional bounds of each header run.

    Diamond emits a query's HSPs together, so header rows are contiguous.
    ``ends`` is inclusive: run ``i`` is ``df.iloc[starts[i]:ends[i] + 1]``.
    """
    hdr = df["header"].to_numpy()
    if len(hdr) == 0:
        return empty(0, dtype=int64), empty(0, dtype=int64)

    changes = flatnonzero(hdr[1:] != hdr[:-1]) + 1
    starts = concatenate((array([0], dtype=int64), changes))
    ends = concatenate((changes - 1, array([len(hdr) - 1], dtype=int64)))
    return starts, ends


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
        f"--{sensitivity}",
        "--masking", "0",
        "-e", str(precise_diamond_threshold),
        "--compress", "1",
        "--outfmt", "6",
        "qseqid", "sseqid", "qframe", "evalue", "bitscore", "qstart", "qend",
        *quiet_flag,
        *top_args,
        "--min-orf", "15",
        "--max-hsps", "0",
        "-p", str(num_threads),
    ]

    run_tool(cmd, "Diamond")

    # Diamond --compress 1 may append .gz
    if not path.exists(out_path) and path.exists(out_path + ".gz"):
        out_path += ".gz"

    return out_path


def _extract_hit_sequence(
    hit: ReporterHit,
    head_to_seq: dict,
    map_full_sequence: bool,
    gfm: str,
) -> str:
    """Extract and orient the NT sequence for a single hit."""
    raw = head_to_seq[hit.node]

    if map_full_sequence or gfm == "mapreads":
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


def _try_load_existing_results(out_path: str, verbose: int) -> DataFrame | None:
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
):
    """Select + realign top references per gene.

    Returns ``(top_ref_picked, quick_top_ref)``.  ``exclusive_refs`` is the set
    of reference headers to exclude (genome passes a real set; reads passes an
    empty set).  Persisting ``getall:valid_refs`` is left to the caller.
    """
    orthoset_raw_path = path.join(orthoset_path, "raw")
    top_path = top_dir(input_path, args.orthoset)

    if args.regen_top and path.exists(top_path):
        shutil.rmtree(top_path)
    makedirs(top_path, exist_ok=True)
    clear_flat_seal(top_path)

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

    most_common_lookup = dict(most_common)
    arguments = [
        (
            exclusive_refs,
            args.compress,
            args.gene_finding_mode,
            ortho_path,
            suffix,
            most_common_lookup,
            gene_target_to_taxa[gene],
            valid_variants[gene],
            top_path,
            gene,
            args.top_ref_min,
            args.top_ref_max,
            args.top_ref_limit,
            args.align_method,
        )
        for gene in present_genes
    ]

    # Clean stale files
    for item in listdir(top_path):
        if item.split(".", 1)[0] not in present_genes and ".aln.fa" in item:
            remove(path.join(top_path, item))

    if pool is not None:
        top_ref_result = pool.starmap(top_reference_realign, arguments)
    else:
        top_ref_result = [top_reference_realign(*a) for a in arguments]

    top_ref_picked = dict(top_ref_result)
    quick_top_ref = set()
    for gene in present_genes:
        quick_top_ref.update(top_ref_picked[gene])

    return top_ref_picked, quick_top_ref
