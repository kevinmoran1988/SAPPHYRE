from argparse import Namespace
import bisect
from collections import Counter, defaultdict
import heapq
from itertools import product
from multiprocessing import get_context
import os
from os import listdir, makedirs, path
import re
from shutil import rmtree
import zlib

from msgspec import field
from ..utils.common import (
    decode_db,
    has_non_refrence_entry,
    hits_db_path,
    log_worker_errors,
    run_root,
    sequences_db_path,
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_CHUNKED,
    PARENT_SEQ_FORMAT_PACKED,
    PseqStore,
)
from ..utils.checkpoint import clear_seal, ensure_available, flat_members, read_member, seal_flat
from ..utils.bhmm_cache import cache_dir
from ..utils.packed_coords import decode_coords
from sapphyre_tools import bio_revcomp, get_overlap
from ..utils.directional_cluster import determine_direction, node_to_ids
from .. import rocky
from ..utils.hmmsearch_utils import HmmHit
from ..utils.core import log_step, logv, logerr, reset_lap
from ..utils.reporter_utils import *
from ..utils.parsers import write_fasta
from openpyxl.utils.cell import (
    get_column_letter,
)  # Borrow the get col letter function from excel


HEADER_TEMPLATE = "{}|{}|{}|{}|{}|{}"

# Score one hit in a no-evidence run must reach before the whole run is spared
# the relabel. Per run, not per hit: scoring varies with exon length, so asking
# per hit fragments one gene into kept and flipped exons.
NO_EVIDENCE_BLOCK_SCORE = 50.0


# Extend hit with new functions
class Hit(HmmHit):  # , frozen=True):
    """Reporter hit with merge/annotation fields added on top of HmmHit.

    Attributes:
    ----
        header (str): Output header string.
        coords (list[tuple[int, int]]): Exon coordinate tuples.
        base_header (str): Original header prior to merging.
        aa_sequence (str): Translated amino-acid sequence.
        children (list): Merged node ids.
        raw_children (list): Merged raw node ids.
    """

    header: str = None
    coords: list[tuple[int, int]] = None
    base_header: str = None
    aa_sequence: str = None
    children: list = field(default_factory=list)
    raw_children: list = field(default_factory=list)


def get_merge_header(hit):
    """Build a merged node header from a hit and its children.

    Args:
    ----
        hit (Hit): Hit with potential children to merge.
    Returns:
        str: Merged header node string.
    """
    # Children sharing a base id are one window described by several families'
    # profiles, not separate segments; name each window once.
    nodes = []
    seen_base = set()
    for node in [hit.node] + list(hit.children):
        base = str(node).split("_")[0]
        if base in seen_base:
            continue
        seen_base.add(base)
        nodes.append(node)
    nodes = dedupe_preserve_order(nodes)
    nodes.sort(key=lambda x: x if type(x) is int else int(x.split("_")[0]))
    return "&&".join(map(str, nodes))


def _csv_format_field(v) -> str:
    """Format a single CSV field, quoting only when necessary.

    Matches csv.writer defaults: None becomes empty string, commas/quotes/
    newlines trigger double-quote wrapping with internal quotes doubled.
    Faster than csv.writer for million-row dumps because it skips the
    dialect state machine.
    """
    if v is None:
        return ""
    s = v if isinstance(v, str) else str(v)
    # Fast path: clean string, no escaping needed.
    if "," not in s and '"' not in s and "\n" not in s and "\r" not in s:
        return s
    return '"' + s.replace('"', '""') + '"'


def _csv_format_row(values) -> str:
    """Build a single CSV row string (no trailing newline)."""
    return ",".join(_csv_format_field(v) for v in values)


def dump_hits_tsv(hits, out_fp):
    """Write a compact CSV dump of hits for debugging.

    Args:
    ----
        hits (list[Hit]): Hits to dump.
        out_fp (str): Output file path.
    Returns:
        None
    """
    header = "node,gene,frame,score,evalue,parent,strand,chomp_start,chomp_end,qstart,qend,query"
    rows = [header]
    for h in hits:
        if h is None:
            continue
        rows.append(_csv_format_row((
            h.node,
            h.gene,
            h.frame,
            h.score,
            h.evalue,
            h.parent,
            h.strand,
            h.chomp_start,
            h.chomp_end,
            getattr(h, "qstart", None),
            getattr(h, "qend", None),
            getattr(h, "query", None),
        )))
    with open(out_fp, "w", newline="") as f:
        f.write("\r\n".join(rows))
        f.write("\r\n")


def dump_recluster_tsv(
    hits: list[Hit],
    out_fp: str,
    cluster_meta_by_id: dict[int, dict] | None = None,
) -> None:
    """Write a CSV dump of hits with recluster metadata.

    Args:
    ----
        hits (list[Hit]): Hits to dump.
        out_fp (str): Output file path.
        cluster_meta_by_id (dict[int, dict] | None): Optional cluster metadata.
    Returns:
        None
    """
    cluster_meta_by_id = cluster_meta_by_id or {}
    header = (
        "node,raw_node,parent,strand,frame,chomp_start,chomp_end,"
        "qstart,qend,hmm_start,hmm_end,score,evalue,query,gene,"
        "normalized_gene,cluster_id,cluster_uid,cluster_winning_norm,"
        "cluster_winning_gene"
    )
    sorted_hits = sorted(
        (h for h in hits if h is not None),
        key=lambda h: (
            str(h.parent),
            h.chomp_start if h.chomp_start is not None else float("inf"),
            node_sort_key(h.node),
        ),
    )
    rows = [header]
    _empty_meta: dict = {}
    for h in sorted_hits:
        meta = cluster_meta_by_id.get(id(h), _empty_meta)
        rows.append(_csv_format_row((
            h.node,
            getattr(h, "raw_node", None),
            h.parent,
            h.strand,
            h.frame,
            h.chomp_start,
            h.chomp_end,
            getattr(h, "qstart", None),
            getattr(h, "qend", None),
            getattr(h, "hmm_start", None),
            getattr(h, "hmm_end", None),
            h.score,
            h.evalue,
            getattr(h, "query", None),
            h.gene,
            normalize_gene_name(h.gene),
            meta.get("cluster_id"),
            meta.get("cluster_uid"),
            meta.get("winning_norm"),
            meta.get("winning_gene"),
        )))
    with open(out_fp, "w", newline="") as f:
        f.write("\r\n".join(rows))
        f.write("\r\n")


def dump_cluster_decisions_tsv(
    decision_rows: list[dict],
    out_fp: str,
) -> None:
    """Write per-iteration cluster_correct_hits decisions as TSV."""
    fields = [
        "action", "split_reason",
        "cluster_index", "cluster_size_before",
        "node", "chomp_start", "chomp_end",
        "gene", "normalized_gene", "hmm_start", "score",
        "current_direction", "last_cluster_from", "last_cluster_to",
        "overlap_with_last", "gap_to_last", "node_distance", "direction_result",
    ]
    lines = ["\t".join(fields)]
    for row in decision_rows:
        lines.append("\t".join(
            "" if row.get(k) is None else str(row.get(k)) for k in fields
        ))
    with open(out_fp, "w", newline="") as f:
        f.write("\n".join(lines))
        f.write("\n")


def dump_flank_debug_tsv(rows: list[dict], out_fp: str) -> None:
    """Write per-cluster flanking-consensus override decisions as TSV."""
    fields = [
        "cluster_index", "parent", "pos", "top", "frac", "count",
        "cands", "pool_size", "votes", "dom", "outcome",
    ]
    lines = ["\t".join(fields)]
    for row in rows:
        lines.append("\t".join(
            "" if row.get(k) is None else str(row.get(k)) for k in fields
        ))
    with open(out_fp, "w", newline="") as f:
        f.write("\n".join(lines))
        f.write("\n")


def dump_cluster_summary_tsv(
    summary_rows: list[dict],
    out_fp: str,
) -> None:
    """Write one row per output cluster: bird's-eye view."""
    fields = [
        "cluster_id", "parent", "strand",
        "chomp_start", "chomp_end", "n_hits",
        "winner_norm", "winner_score", "winner_support",
        "families_present",
    ]
    lines = ["\t".join(fields)]
    for row in summary_rows:
        lines.append("\t".join(
            "" if row.get(k) is None else str(row.get(k)) for k in fields
        ))
    with open(out_fp, "w", newline="") as f:
        f.write("\n".join(lines))
        f.write("\n")


def merge_hits(
    hits: list[Hit],
    parent_lens: dict[str, int],
    taxa_id: str,
    minimum_bp_overlap=1,
) -> tuple[list[Hit], list[str]]:
    """Iteratively merge overlapping hits on the same parent/strand.

    Args:
    ----
        hits (list[Hit]): Candidate hits to merge.
        parent_lens (dict[str, int]): Per-scaffold bp lengths; used to
            re-canonicalize hit.frame inline whenever a merge widens the
            hit's chomp coords.
        taxa_id (str): Taxon id; used to rebuild hit.header inline whenever
            a merge changes coords/query/children.
        minimum_bp_overlap (int): Minimum overlap for a merge.
    Returns:
        tuple[list[Hit], list[str]]: Merged hits and merge log.
    """
    # Iteratively merge overlapping hits on the same parent/strand.
    if not hits:
        return [], []

    groups = defaultdict(lambda: defaultdict(list))
    for i, hit in enumerate(hits):
        groups[hit.parent][hit.strand].append(i)

    groups_sorted = defaultdict(dict)
    for parent, strands in groups.items():
        for strand, indices in strands.items():
            groups_sorted[parent][strand] = sorted(
                indices,
                key=lambda x: (
                    hits[x].raw_node,
                    hits[x].chomp_start if strand == "+" else -hits[x].chomp_start,
                    get_primary_node_int(hits[x]),
                    str(hits[x].node),
                ),
            )

    merge_occured = True
    max_recursion = 15
    while merge_occured and max_recursion:
        max_recursion -= 1
        merge_occured = False
        for parent in sorted(groups_sorted.keys(), key=lambda v: str(v)):
            strands = groups_sorted[parent]
            for strand in sorted(strands.keys(), key=lambda v: str(v)):
                indices = strands[strand]

                # Position of each index in the sorted list. Pairs are
                # processed in (pos_i, pos_j) order with pos_i < pos_j to
                # preserve combinations(indices, 2) ordering semantics.
                position_of = {idx: pos for pos, idx in enumerate(indices)}

                # Bucket indices by raw_node so each i only looks at
                # candidates whose raw_node is within +/-1 of any of A's
                # [raw_node]+raw_children (the merge gate requires this).
                by_raw_node: dict[int, list[int]] = defaultdict(list)
                for idx in indices:
                    h = hits[idx]
                    if h is None:
                        continue
                    by_raw_node[h.raw_node].append(idx)

                for pos_i, i in enumerate(indices):
                    hit_a = hits[i]
                    if hit_a is None:
                        continue

                    # Pull candidates from buckets adjacent to any of A's
                    # raw nodes; enforce pos_j > pos_i and process in
                    # ascending pos_j order to match combinations() output.
                    a_raw_nodes = [hit_a.raw_node] + hit_a.raw_children
                    cand_set: set[int] = set()
                    for a_rn in a_raw_nodes:
                        for delta in (-1, 0, 1):
                            bucket = by_raw_node.get(a_rn + delta)
                            if bucket:
                                cand_set.update(bucket)
                    cand_set.discard(i)

                    candidates = sorted(
                        (j for j in cand_set if position_of.get(j, -1) > pos_i),
                        key=lambda j: position_of[j],
                    )

                    for j in candidates:
                        hit_b = hits[j]
                        if hit_b is None:
                            continue
                        if hit_a is None:
                            break

                        if (
                            get_overlap(
                                hit_a.chomp_start,
                                hit_a.chomp_end,
                                hit_b.chomp_start,
                                hit_b.chomp_end,
                                minimum_bp_overlap,
                            )
                            is None
                        ):
                            continue

                        # Re-verify adjacency against current raw_children
                        # (A may have grown since the bucket pre-filter).
                        if not any(
                            abs(b - a) <= 1
                            for a, b in product(
                                [hit_a.raw_node] + hit_a.raw_children,
                                [hit_b.raw_node] + hit_b.raw_children,
                            )
                        ):
                            continue

                        if abs(hit_a.chomp_start - hit_b.chomp_start) % 3 != 0:
                            continue  # different frame same seq

                        if hit_a.strand == "-":
                            gaps_a_start = max(hit_b.chomp_end - hit_a.chomp_end, 0)
                            gaps_b_start = max(hit_a.chomp_end - hit_b.chomp_end, 0)
                        else:
                            gaps_a_start = max(hit_a.chomp_start - hit_b.chomp_start, 0)
                            gaps_b_start = max(hit_b.chomp_start - hit_a.chomp_start, 0)

                        # Slice-based merge equivalent to "take A unless
                        # gap, else B" per char. Relies on hit_a.seq
                        # containing no '-' (true for raw chomp seqs).
                        a_len = len(hit_a.seq)
                        b_len = len(hit_b.seq)
                        alignment_length = max(gaps_a_start + a_len, gaps_b_start + b_len)
                        b_align_seq = "-" * gaps_b_start + hit_b.seq
                        if len(b_align_seq) < alignment_length:
                            b_align_seq += "-" * (alignment_length - len(b_align_seq))
                        a_end_in_align = gaps_a_start + a_len
                        merged_seq = (
                            b_align_seq[:gaps_a_start]
                            + hit_a.seq
                            + b_align_seq[a_end_in_align:]
                        )

                        # Keep the better (lower non-zero) evalue and its query.
                        if hit_a.evalue == 0 or (
                            hit_b.evalue != 0 and hit_b.evalue < hit_a.evalue
                        ):
                            hit_a.evalue = hit_b.evalue
                            hit_a.query = hit_b.query
                        hit_a.score = max(hit_a.score, hit_b.score)

                        # A rescued hit has no HMM envelope. When one merges
                        # with an enveloped hit, the enveloped hit's node and
                        # envelope survive, so the locus keeps its identity.
                        if (getattr(hit_a, "hmm_start", None) is None
                                and getattr(hit_b, "hmm_start", None) is not None):
                            prev_node, prev_raw = hit_a.node, hit_a.raw_node
                            hit_a.node, hit_a.raw_node = hit_b.node, hit_b.raw_node
                            hit_a.hmm_start = hit_b.hmm_start
                            hit_a.hmm_end = hit_b.hmm_end
                            hit_a.children.append(prev_node)
                            hit_a.raw_children.append(prev_raw)
                        else:
                            hit_a.children.append(hit_b.node)
                            hit_a.raw_children.append(hit_b.raw_node)

                        hit_a.children.extend(hit_b.children)
                        hit_a.raw_children.extend(hit_b.raw_children)

                        hit_a.seq = merged_seq

                        # Update coords to span the merged region.
                        hit_a.chomp_start = min(hit_a.chomp_start, hit_b.chomp_start)
                        hit_a.chomp_end = max(hit_a.chomp_end, hit_b.chomp_end)
                        _compute_hit_frame(hit_a, parent_lens)
                        # hit_a.header is rebuilt once after the merge loop (S7);
                        # nothing reads it mid-loop, so rebuilding the full
                        # header on every merge step was O(k^2 log k) wasted work.

                        hits[j] = None
                        merge_occured = True
                        # Drop j from its bucket so later i's in this pass
                        # don't see it as a candidate.
                        b_bucket = by_raw_node.get(hit_b.raw_node)
                        if b_bucket is not None:
                            try:
                                b_bucket.remove(j)
                            except ValueError:
                                pass

                # Drop None'd entries so the next outer pass is cheaper.
                groups_sorted[parent][strand] = [
                    idx for idx in indices if hits[idx] is not None
                ]

    hits = [i for i in hits if i is not None]
    # S7: rebuild the merged header once per surviving hit, now that each has its
    # final children/coords. _build_hit_header no-ops when the header is unchanged
    # (never-merged hits keep the header they were first given).
    for hit in hits:
        if hit.children:
            _build_hit_header(hit, taxa_id)
    log = ["Merges for: " + hits[0].gene] + [
        get_merge_header(hit) for hit in hits if hit.children
    ]

    return hits, log


_GFF_NAME_RE = re.compile(r"Name=([^; ]+)")
_GFF_PARENT_RE = re.compile(r"Parent=([^;]+)")
_GFF_NOTE_RE = re.compile(r"Note=([^;]+)")
_NUMERIC_SUFFIX_RE = re.compile(r"_\d+$")


def get_hit_length(hit: Hit) -> int:
    """Return the best-available hit length in bp.

    Args:
    ----
        hit (Hit): Hit to measure.
    Returns:
        int: Length in bp.
    """
    if hit.qstart is not None and hit.qend is not None:
        return hit.qend - hit.qstart
    if hit.chomp_start is not None and hit.chomp_end is not None:
        return hit.chomp_end - hit.chomp_start
    return len(hit.seq or "")


def get_hit_evalue(hit: Hit) -> float:
    """Return the hit e-value, defaulting to infinity when missing.

    Args:
    ----
        hit (Hit): Hit to read.
    Returns:
        float: E-value or infinity if missing.
    """
    return hit.evalue if hit.evalue is not None else float("inf")


def hit_quality_tiebreak_key(hit: Hit) -> tuple[float, float, int, int, str]:
    """Quality key with stable tiebreaks by node ordering.

    Args:
    ----
        hit (Hit): Hit to evaluate.
    Returns:
        tuple[float, float, int, int, str]: Comparable quality key.
    """
    return (
        hit.score,
        -get_hit_evalue(hit),
        get_hit_length(hit),
        get_primary_node_int(hit),
        str(hit.node),
    )


def hit_stable_sort_key(hit: Hit) -> tuple[int, int, float, float, int, int, str]:
    """Stable sort key for genomic ordering with quality fallbacks.

    Args:
    ----
        hit (Hit): Hit to sort.
    Returns:
        tuple[int, int, float, float, int, int, str]: Sort key.
    """
    chomp_start = hit.chomp_start if hit.chomp_start is not None else -1
    chomp_end = hit.chomp_end if hit.chomp_end is not None else -1
    return (
        chomp_start,
        chomp_end,
        -hit.score,
        get_hit_evalue(hit),
        -get_hit_length(hit),
        get_primary_node_int(hit),
        str(hit.node),
    )


def pick_most_common_value(values: list[str]) -> str:
    """Return the most common value with deterministic ties.

    Args:
    ----
        values (list[str]): Values to inspect.
    Returns:
        str: Most common value, or empty string when missing.
    """
    if not values:
        return ""
    counts = Counter(values)
    return max(counts.items(), key=lambda item: (item[1], item[0]))[0]


def node_sort_key(node) -> tuple[int, str]:
    """Sort nodes by numeric prefix, with string fallback.

    Args:
    ----
        node (str | int): Node id.
    Returns:
        tuple[int, str]: Sort key.
    """
    if isinstance(node, int):
        return (node, "")
    try:
        return (int(str(node).split("_")[0]), str(node))
    except (ValueError, TypeError):
        return (0, str(node))


def should_emit_gene(gene: str, whitelist: set[str], blacklist: set[str]) -> bool:
    """Return True if a gene passes whitelist/blacklist rules.

    Args:
    ----
        gene (str): Gene name.
        whitelist (set[str]): Allowed genes.
        blacklist (set[str]): Disallowed genes.
    Returns:
        bool: Whether to emit this gene.
    """
    if whitelist:
        return gene in whitelist
    if blacklist:
        return gene not in blacklist
    return True


def is_blacklisted(gene: str, whitelist: set[str], blacklist: set[str]) -> bool:
    """True if the blacklist drops this gene (a whitelist, when given, takes precedence as in should_emit_gene).

    A blacklisted gene is left out of the coords GFF as well as the output, so its hits are not walls for
    clustering. Repeat-derived references (an Alu-derived exon in WDR27, a transposase in TIGD1) hit thousands
    of repeat copies inside other genes' introns, and each such hit would cut those genes apart.
    """
    return not whitelist and gene in blacklist


def get_primary_node_int(hit: Hit) -> int:
    """Extract a numeric node id from a hit.

    Args:
    ----
        hit (Hit): Hit to inspect.
    Returns:
        int: Numeric node id, or 0 if unavailable.
    """
    if hit.raw_node is not None:
        return hit.raw_node
    if isinstance(hit.node, int):
        return hit.node
    node_str = str(hit.node)
    node_str = node_str.split("&&")[0]
    node_str = node_str.split("_")[0]
    try:
        return int(node_str)
    except (ValueError, TypeError):
        return 0


def global_genomic_position_sort_key(hit: Hit):
    """Sort hits by parent and raw chomp_start in ascending genomic order."""
    return (
        str(hit.parent),
        hit.chomp_start if hit.chomp_start is not None else float("inf"),
    )


def log_count_change(
    log: list[str],
    gene: str,
    stage: str,
    before: int,
    after: int,
) -> None:
    """Append a count-change entry to the log.

    Args:
    ----
        log (list[str]): Output log list.
        gene (str): Gene name or grouping label.
        stage (str): Stage label.
        before (int): Count before change.
        after (int): Count after change.
    Returns:
        None
    """
    if before == after:
        return
    removed = before - after
    note = f" ({removed} removed)" if removed else ""
    log.append(f"{gene}: {stage}: {before} -> {after}{note}")


def _format_change_log(entries: list[str]) -> str:
    """Format the raw change log entries into a human-readable report.

    Groups entries by pipeline stage with section headers and
    summarizes removals per section.

    Args:
    ----
        entries (list[str]): Raw log entries.
    Returns:
        str: Formatted report string.
    """
    # Define stage keywords in pipeline order and their display names.
    # More specific patterns must come before less specific ones.
    stages = [
        ("min_bp initial", "Minimum BP Filter (Initial)"),
        ("detect_repeat_nucleotides", "Repeat Nucleotide Trimming"),
        ("min_bp after repeats", "Minimum BP Filter (Post-Repeat)"),
        ("make_hits_unique", "Per-Gene Node Deduplication"),
        ("merge_hits after recluster", "Hit Merging (Post-Recluster)"),
        ("merge_hits", "Hit Merging (Initial)"),
        ("make_nodes_globally_unique", "Global Node Deduplication"),
        ("cluster_correct_hits", "Recluster Gene Reassignment"),
        ("collapse duplicate nodes", "Collapse Duplicate Nodes"),
        ("multi overlap filter", "Multi-Gene Overlap Filter"),
        ("stop_join", "Stop-Codon Split Join"),
        ("GFF overlap", "GFF Overlap Filter"),
        ("gff overlap filter removed", "GFF Overlap Filter"),
        ("gff removal", "GFF Removal from Output"),
    ]

    sections = []
    current_section = None
    current_lines = []

    def flush_section():
        if current_section and current_lines:
            sections.append(f"--- {current_section} ---")
            sections.extend(current_lines)
            sections.append("")

    for entry in entries:
        matched_stage = None
        for keyword, display in stages:
            if keyword in entry:
                matched_stage = display
                break
        if matched_stage is None:
            matched_stage = "Other"

        if matched_stage != current_section:
            flush_section()
            current_section = matched_stage
            current_lines = []

        current_lines.append(entry)

    flush_section()

    return "\n".join(sections)


def _load_parent_lens(nt_db) -> dict[str, int]:
    """Build a {scaffold_name: bp_length} map from the NT RocksDB."""
    if nt_db is None:
        return {}
    raw = nt_db.get("scaffold_index")
    if not raw:
        return {}
    out: dict[str, int] = {}
    for row in raw.splitlines():
        parts = row.split("\t")
        if len(parts) != 4:
            continue
        try:
            out[parts[0]] = int(parts[3])
        except ValueError:
            continue
    return out


class SparseParentSeq:
    """A lazily-materialized, ``str``-like view over one uppercased scaffold.

    Presents just enough of ``str`` for ``join_stop_split_hits`` /
    ``_calibrate_offset`` -- ``len()`` and ``[start:stop]`` slicing -- while
    fetching only the fixed-size chunks a requested window actually touches
    (cached per scaffold, uppercased as read). Nothing whole-genome is ever
    decompressed or decoded. Chunks are stored in original case (softmask
    preserved); slices come back uppercased, matching the legacy loader.

    Fails loud (``KeyError``) if a covering chunk is missing -- a store bug
    surfaces as an exception, never as a silently-dropped fusion.
    """

    __slots__ = ("_store", "_sid", "_len", "_cs", "_cache")

    def __init__(self, store: PseqStore, sid: int, length: int, chunk_size: int):
        self._store = store
        self._sid = sid
        self._len = length
        self._cs = chunk_size
        self._cache: dict[int, bytes] = {}

    def __len__(self) -> int:
        return self._len

    def _load_chunks(self, first: int, last: int) -> None:
        # Per-key get_bytes, deliberately not a batched MultiGet: benchmarked
        # slower (it copies every key in and builds every result at once,
        # while per-key borrows and streams).
        for b in range(first, last + 1):
            if b in self._cache:
                continue
            val = self._store.chunk(self._sid, b, upper=True)
            if val is None:
                raise KeyError(f"{self._store.prefix}:{self._sid}:{b} missing from nt_db")
            self._cache[b] = val

    def __getitem__(self, item) -> str:
        if not isinstance(item, slice):
            raise TypeError("SparseParentSeq supports slicing only")
        start, stop, step = item.indices(self._len)
        if step != 1:
            raise ValueError("SparseParentSeq does not support strided slices")
        if stop <= start:
            return ""
        first = start // self._cs
        last = (stop - 1) // self._cs
        self._load_chunks(first, last)
        parts: list[bytes] = []
        for b in range(first, last + 1):
            chunk = self._cache[b]
            base = b * self._cs
            lo = max(start, base) - base
            hi = min(stop, base + len(chunk)) - base
            parts.append(chunk[lo:hi])
        return b"".join(parts).decode("ascii")


def _load_parent_seqs(nt_db, needed: set[str]):
    """Return ``{scaffold_name: sequence-view}`` for the needed scaffolds.

    Dispatches on the DB's stored sequence format:

    * ``chunk-v1`` / ``chunk-v2`` (text / 2-bit chunks): lazy
      ``SparseParentSeq`` views that fetch only the hit-region chunks the fuser
      touches -- no whole-scaffold decode.
    * legacy (older prepared DBs, no format flag): slices scaffolds out of the
      ``parentbatch:N`` blobs and returns full uppercased ``str`` values.

    Both are drop-in for ``join_stop_split_hits`` (``len()`` + ``[a:b]``).
    """
    if nt_db is None or not needed:
        return {}
    fmt = nt_db.get(PARENT_SEQ_FORMAT_KEY)
    if fmt in (PARENT_SEQ_FORMAT_CHUNKED, PARENT_SEQ_FORMAT_PACKED):
        return _load_parent_seqs_chunked(nt_db, needed)
    if fmt is None:
        # Pre-chunk prepared DB (no format flag): read the parentbatch blobs.
        return _load_parent_seqs_legacy(nt_db, needed)
    # A newer format this build doesn't understand -- fail loud rather than
    # silently returning {} and skipping every stop-split fusion.
    raise ValueError(
        f"nt_db has unknown parent sequence format {fmt!r}; "
        f"this build understands {PARENT_SEQ_FORMAT_CHUNKED!r}, "
        f"{PARENT_SEQ_FORMAT_PACKED!r} or legacy."
    )


def _load_parent_seqs_chunked(nt_db, needed: set[str]) -> dict:
    """Build lazy per-scaffold views from the chunked store."""
    raw = nt_db.get("scaffold_index")
    if not raw:
        return {}
    store = PseqStore(nt_db)
    out: dict = {}
    for row in raw.splitlines():
        parts = row.split("\t")
        if len(parts) != 4:
            continue
        name = parts[0]
        if name not in needed:
            continue
        try:
            sid = int(parts[1])
            length = int(parts[3])
        except ValueError:
            continue
        out[name] = SparseParentSeq(store, sid, length, PARENT_CHUNK_SIZE)
    return out


def _load_parent_seqs_legacy(nt_db, needed: set[str]) -> dict[str, str]:
    """Legacy loader for pre-chunk DBs: slice scaffolds out of parentbatch:N.

    ``get_bytes`` keeps each (multi-scaffold, up to chromosome-scale) batch blob
    as raw bytes instead of UTF-8-decoding the whole thing; only the needed
    scaffold slices are ASCII-decoded and uppercased below.
    """
    raw = nt_db.get("scaffold_index")
    if not raw:
        return {}

    # name -> (batch, offset, length); group needed scaffolds by batch.
    by_batch: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for row in raw.splitlines():
        parts = row.split("\t")
        if len(parts) != 4:
            continue
        name = parts[0]
        if name not in needed:
            continue
        try:
            batch, offset, length = parts[1], int(parts[2]), int(parts[3])
        except ValueError:
            continue
        by_batch[batch].append((name, offset, length))

    out: dict[str, str] = {}
    for batch, entries in by_batch.items():
        blob = nt_db.get_bytes(f"parentbatch:{batch}")
        if not blob:
            continue
        for name, offset, length in entries:
            seq = blob[offset : offset + length]
            if len(seq) == length:
                out[name] = seq.decode("ascii").upper()
    return out


def _compute_hit_frame(hit: Hit, parent_lens: dict[str, int]) -> None:
    """Canonicalize hit.frame from the hit's parent coordinates (sign preserved)."""
    # Codon-grid offset of the protein's 5' end from the parent's 5' end.
    if hit.frame > 0:
        sign = 1
        offset = hit.chomp_start - 1
    else:
        sign = -1
        if hit.parent not in parent_lens:
            logerr(f"Scaffold '{hit.parent}' missing from scaffold_index. Please make sure Prepare ran for this genome.")
        offset = parent_lens[hit.parent] - hit.chomp_end
    hit.frame = sign * ((offset % 3) + 1)


def _build_hit_header(hit: Hit, taxa_id: str) -> None:
    """Rebuild hit.header from the hit's current state, skipping if unchanged."""
    new_header = HEADER_TEMPLATE.format(
        hit.gene, hit.query, taxa_id, get_merge_header(hit), hit.frame, 1
    )
    if hit.header != new_header:
        hit.header = new_header


def merge_gene_subgroups(gene_to_hits: dict, taxa_id: str) -> tuple[dict, dict]:
    """Every gene's iteration/group subgroups under its normalized name, one MSA per gene."""
    norm_to_raw_genes = defaultdict(set)
    for raw_gene in gene_to_hits:
        norm_to_raw_genes[normalize_gene_name(raw_gene)].add(raw_gene)
    merged = defaultdict(list)
    for norm, raw_genes in norm_to_raw_genes.items():
        for raw_gene in raw_genes:
            for hit in gene_to_hits[raw_gene]:
                if hit.gene != norm:
                    hit.gene = norm
                    _build_hit_header(hit, taxa_id)
                merged[norm].append(hit)
    return merged, norm_to_raw_genes


def update_hit_frame_and_header(
    hits: list[Hit],
    taxa_id: str,
    parent_lens: dict[str, int],
) -> None:
    """Initial canonicalize: compute hit.frame and hit.header for every hit.

    Called once per gene before any mutators run. After this pass, every
    mutator is responsible for keeping frame/header in sync with its
    own changes (see merge_hits, detect_repeat_nucleotides, etc.).
    """
    for hit in hits:
        if hit.chomp_start is None:
            continue
        _compute_hit_frame(hit, parent_lens)
        _build_hit_header(hit, taxa_id)


def filter_multi_overlaps(
    hits: list[Hit],
    minimum_bp_overlap: int = 1,
    debug_log: list[str] | None = None,
    _gene_brute_force_limit: int = 20,
) -> list[Hit]:
    """Filter overlaps across genes on the same parent/strand/base node.

    For each group of hits sharing the same parent, strand, and base
    node, find the combination of genes whose hits yield the highest
    total score without any cross-gene genomic overlaps.  Hits belonging
    to unselected genes are dropped; all hits of selected genes are kept.

    The conflict graph is built by a sweep-line over hits sorted by
    chomp_start (active set on a min-heap keyed on chomp_end). The graph
    is then decomposed into connected components and MWIS is solved per
    component (exact bitmask enumeration when small enough, greedy
    fallback otherwise).

    Args:
    ----
        hits (list[Hit]): Candidate hits to filter.
        minimum_bp_overlap (int): Minimum overlap for comparison.
        debug_log (list[str] | None): Optional debug log sink.
        _gene_brute_force_limit (int): Max component size for exact
            enumeration; above this threshold a greedy fallback is used.
    Returns:
        list[Hit]: Filtered hits.
    """
    # ---- group by parent / strand / base-node ----
    grouped = defaultdict(list)
    passthrough = []
    for hit in hits:
        if hit is None:
            continue
        if hit.chomp_start is None or hit.chomp_end is None:
            passthrough.append(hit)
            continue
        base_node = normalize_node_key(str(hit.node))
        grouped[(hit.parent, hit.strand, base_node)].append(hit)

    survivors = []
    for group_hits in grouped.values():
        # Collect per-gene hit lists and total scores.
        by_gene: dict[str, list] = defaultdict(list)
        for hit in group_hits:
            by_gene[hit.gene].append(hit)

        genes = sorted(by_gene.keys())
        n_genes = len(genes)

        # Trivial: one gene or zero -- keep everything.
        if n_genes <= 1:
            survivors.extend(group_hits)
            continue

        gene_scores = {g: sum(h.score for h in by_gene[g]) for g in genes}
        gene_to_idx = {g: i for i, g in enumerate(genes)}

        # Sweep-line conflict detection: sort hits by start, maintain a
        # min-heap of active hits keyed on chomp_end. For each new hit,
        # evict expired entries then test only against active hits.
        # Replaces the O(n_genes^2) cartesian-product gene-pair scan.
        sorted_hits = sorted(
            group_hits,
            key=lambda h: (h.chomp_start, h.chomp_end),
        )

        conflict_pairs: set[tuple[int, int]] = set()
        active: list[tuple[int, int, object]] = []  # (chomp_end, counter, hit)
        _heap_counter = 0
        for hit in sorted_hits:
            while active and active[0][0] <= hit.chomp_start:
                heapq.heappop(active)
            hit_gene_idx = gene_to_idx[hit.gene]
            for end, _ctr, other in active:
                if other.gene == hit.gene:
                    continue
                if get_overlap(
                    hit.chomp_start, hit.chomp_end,
                    other.chomp_start, other.chomp_end,
                    minimum_bp_overlap,
                ) is None:
                    continue
                other_gene_idx = gene_to_idx[other.gene]
                lo, hi = (hit_gene_idx, other_gene_idx) if hit_gene_idx < other_gene_idx else (other_gene_idx, hit_gene_idx)
                conflict_pairs.add((lo, hi))
            heapq.heappush(active, (hit.chomp_end, _heap_counter, hit))
            _heap_counter += 1

        # No conflicts at all -- keep everything.
        if not conflict_pairs:
            survivors.extend(group_hits)
            continue

        # Build adjacency sets for fast conflict lookup.
        adj: dict[int, set[int]] = defaultdict(set)
        for i, j in conflict_pairs:
            adj[i].add(j)
            adj[j].add(i)

        # Decompose conflict graph into connected components and solve
        # MWIS per component. Independent components compose additively;
        # solving each is exponential only in component size.
        unvisited = set(range(n_genes))
        components: list[list[int]] = []
        while unvisited:
            seed = next(iter(unvisited))
            unvisited.remove(seed)
            comp = [seed]
            stack = [seed]
            while stack:
                u = stack.pop()
                for v in adj[u]:
                    if v in unvisited:
                        unvisited.remove(v)
                        comp.append(v)
                        stack.append(v)
            components.append(comp)

        selected_gene_indices: set[int] = set()
        for comp in components:
            csize = len(comp)
            if csize == 1:
                # No conflicts within this component, take it.
                selected_gene_indices.add(comp[0])
                continue

            if csize <= _gene_brute_force_limit:
                # Local index space: 0..csize-1 maps to comp[i].
                # Build per-local-index adjacency bitmask for fast
                # feasibility check inside the mask loop.
                comp_idx_of = {gi: li for li, gi in enumerate(comp)}
                comp_adj: list[int] = [0] * csize
                for li, gi in enumerate(comp):
                    bm = 0
                    for nb in adj[gi]:
                        if nb in comp_idx_of:
                            bm |= 1 << comp_idx_of[nb]
                    comp_adj[li] = bm
                comp_scores = [gene_scores[genes[gi]] for gi in comp]

                best_score = -1.0
                best_mask = 0
                for mask in range(1, 1 << csize):
                    # Feasibility: no two selected indices are adjacent.
                    feasible = True
                    m = mask
                    while m:
                        lsb = m & -m
                        li = lsb.bit_length() - 1
                        if comp_adj[li] & mask:
                            feasible = False
                            break
                        m ^= lsb
                    if not feasible:
                        continue
                    total = 0.0
                    m = mask
                    while m:
                        lsb = m & -m
                        li = lsb.bit_length() - 1
                        total += comp_scores[li]
                        m ^= lsb
                    if total > best_score:
                        best_score = total
                        best_mask = mask
                for li in range(csize):
                    if best_mask & (1 << li):
                        selected_gene_indices.add(comp[li])
            else:
                # Greedy fallback within this component only.
                comp_order = sorted(comp, key=lambda i: -gene_scores[genes[i]])
                local_selected: set[int] = set()
                for i in comp_order:
                    if not (adj[i] & local_selected):
                        local_selected.add(i)
                selected_gene_indices.update(local_selected)

        selected_genes = {genes[i] for i in selected_gene_indices}

        for hit in group_hits:
            if hit.gene in selected_genes:
                survivors.append(hit)
            elif debug_log is not None:
                best_sel = max(selected_genes, key=lambda g: gene_scores[g])
                debug_log.append(
                    f"multi_overlap_drop\t"
                    f"drop={hit.node}|{hit.gene}|{hit.parent}|"
                    f"{hit.chomp_start}-{hit.chomp_end}|{hit.score}|{hit.evalue}\t"
                    f"selected_gene={best_sel}|score={gene_scores[best_sel]:.1f}"
                )

    survivors.extend(passthrough)
    return survivors


# Model positions a locus may reach back before it counts as a new gene copy.
_GENE_START_DROP = 100


def _continues(su, sv):
    """True when spans ``sv`` continue ``su`` in some profile both hit; profiles never compare."""
    return any(sv[g][0] >= su[g][1] - _GENE_START_DROP for g in su.keys() & sv.keys())


def _gene_starts(order, pos_of, spans_of):
    """Midpoints before each locus (in model order) that doesn't continue the last one with model positions."""
    starts = []
    last = None
    for u, v in zip(order, order[1:]):
        last = u if spans_of.get(u) else last
        if not spans_of.get(v):
            continue
        if last is None or not _continues(spans_of[last], spans_of[v]):
            starts.append((pos_of[u] + pos_of[v]) // 2)
    return starts


def _locus_table(cluster, per_hit=False):
    """Loci of a cluster (primary nodes overlapping by over half the shorter): locus per id(hit),
    first start, per-profile model span and per-family best score.

    per_hit: start from single hits rather than genome chunks, so two hits of one chunk that do not
    overlap stay apart (a chunk can hold the end of one copy and the start of the next)."""
    by_node: dict[int, list[Hit]] = defaultdict(list)
    for h in cluster:
        if h.chomp_start is not None and h.chomp_end is not None:
            by_node[id(h) if per_hit else get_primary_node_int(h)].append(h)
    extent = {
        node: (min(h.chomp_start for h in hs), max(h.chomp_end for h in hs))
        for node, hs in by_node.items()
    }
    locus_of: dict[int, int] = {}
    pos_of: dict[int, int] = {}
    spans_of: dict[int, dict[str, tuple[int, int]]] = defaultdict(dict)
    fam_of: dict[int, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    locus, span = -1, None
    for node in sorted(extent, key=lambda n: extent[n]):
        lo, hi = extent[node]
        if span is not None and min(hi, span[1]) - lo > 0.5 * min(hi - lo, span[1] - span[0]):
            span = (span[0], max(span[1], hi))
        else:
            locus, span = locus + 1, (lo, hi)
            pos_of[locus] = lo
        for h in by_node[node]:
            locus_of[id(h)] = locus
            norm = normalize_gene_name(h.gene)
            fam_of[locus][norm] = max(fam_of[locus][norm], h.score)
            if getattr(h, "hmm_start", None) is None or getattr(h, "hmm_end", None) is None:
                continue
            a, b = spans_of[locus].get(h.gene, (h.hmm_start, h.hmm_end))
            spans_of[locus][h.gene] = (min(a, h.hmm_start), max(b, h.hmm_end))
    return locus_of, pos_of, spans_of, fam_of


def _profile_breaks(seq, length, end_frac, start_frac):
    """(index, copy's last index, is_backtrack) where one profile's walk starts a new copy."""
    coords = [h.hmm_start for h in seq]
    ends_model = [bool(length) and h.hmm_end >= end_frac * length for h in seq]
    n = len(seq)
    # An isolated upward spike in an established walk doesn't move it; a model end is no spike.
    is_spike = [False] * n
    for i in range(1, n - 1):
        if ends_model[i]:
            continue
        up_prev, up_next = coords[i] - coords[i - 1], coords[i] - coords[i + 1]
        if up_prev > _GENE_START_DROP and up_next > _GENE_START_DROP:
            is_spike[i] = abs(coords[i + 1] - coords[i - 1]) < min(up_prev, up_next)
    breaks = []
    running_max = None
    reach = None
    walk_size = 0
    end_at = None
    for i, (hs, he) in enumerate(zip(coords, (h.hmm_end for h in seq))):
        spike = is_spike[i] and walk_size >= 3
        backtrack = running_max is not None and running_max - hs > _GENE_START_DROP
        restart = end_at is not None and hs <= start_frac * length
        if running_max is not None and (backtrack or restart):
            breaks.append((i, i - 1 if backtrack else end_at, backtrack))
            running_max, reach = (None, None) if spike else (hs, he)
            walk_size = 0 if spike else 1
            end_at = i if ends_model[i] else None
            continue
        # Only a hit past the ground the walk covered moves it (not an alternative or partial repeat).
        if not spike and (reach is None or hs >= reach - _GENE_START_DROP):
            running_max = hs if running_max is None else max(running_max, hs)
            walk_size += 1
        reach = he if reach is None else max(reach, he)
        if ends_model[i]:
            end_at = i
    return breaks


def split_clusters_on_copy_ends(
    clusters: list[list[Hit]],
    model_len: dict[str, int],
    end_frac: float = 0.9,
    start_frac: float = 0.15,
    tie_frac: float = 0.05,
    vote_frac: float = 0.30,
    trace_sink: list[dict] | None = None,
) -> list[list[Hit]]:
    """Cut a cluster between gene copies wherever any profile's own walk sees one.

    A copy ends at a profile's backtrack, its restart after reaching its model end, or a
    clear call reaching its model end; cuts land on gene starts, never inside a gene.

    Args:
    ----
        clusters (list[list[Hit]]): Proximity clusters.
        model_len (dict[str, int]): Model length per profile; one without cuts at backtracks only.
        end_frac (float): Fraction of its model a hit must reach to end a copy.
        start_frac (float): Fraction of its model a hit may start within to restart after an end.
        tie_frac (float): Margin by which a family must lead a locus to end a copy there.
        vote_frac (float): Fraction of the cluster's best score under which a locus is background.
        trace_sink (list[dict] | None): Optional per-cut decision log.
    Returns:
        list[list[Hit]]: Clusters cut into gene copies.
    """
    out: list[list[Hit]] = []
    for cluster in clusters:
        locus_of, pos_of, spans_of, fam_of = _locus_table(cluster, per_hit=True)
        reverse = bool(cluster) and cluster[0].strand == "-"
        order = sorted(pos_of, key=pos_of.get, reverse=reverse)
        if len(order) < 2:
            out.append(cluster)
            continue
        index = {locus: k for k, locus in enumerate(order)}
        top = {locus: max(score.values()) for locus, score in fam_of.items()}
        floor = vote_frac * max(top.values())

        def _calls(locus: int, norm: str, clear: bool) -> bool:
            # the locus's top family; clear: ahead of every other by tie_frac
            mine = fam_of[locus].get(norm, 0.0)
            other = max((v for k, v in fam_of[locus].items() if k != norm), default=0.0)
            return other < (1 - tie_frac) * mine if clear else mine >= other

        def _first_gene_start(a: int, b: int) -> int | None:
            # cut index after the first locus of a..b-1 that the next locus doesn't continue
            last = a
            for j in range(a, b):
                v = order[j + 1]
                if not spans_of.get(v):
                    continue
                if not _continues(spans_of[order[last]], spans_of[v]):
                    return j
                last = j + 1
            return None

        def _last_gene_start(a: int, b: int) -> int | None:
            # cut index before the first locus of b's copy, scanning back no further than a
            nxt = b
            for j in range(b - 1, a - 1, -1):
                u = order[j]
                if not spans_of.get(u):
                    continue
                if not _continues(spans_of[u], spans_of[order[nxt]]):
                    return j
                nxt = j
            return None

        by_profile: dict[str, list[Hit]] = defaultdict(list)
        for hit in cluster:
            if id(hit) in locus_of and getattr(hit, "hmm_start", None) is not None \
                    and getattr(hit, "hmm_end", None) is not None:
                by_profile[hit.gene].append(hit)
        cut_after: set[int] = set()
        for gene, seq in by_profile.items():
            norm = normalize_gene_name(gene)
            length = model_len.get(gene, 0)
            seq.sort(key=lambda h: -h.chomp_start if reverse else h.chomp_start)
            events = []
            for i, e, backtrack in _profile_breaks(seq, length, end_frac, start_frac):
                a, b = index[locus_of[id(seq[e])]], index[locus_of[id(seq[i])]]
                # a backtrack needs the top family on a side that isn't background; a restart a
                # clear lead on either, as one-exon models end on every variable exon of an array
                if a < b and (
                    any(_calls(order[k], norm, False) and top[order[k]] >= floor for k in (a, b))
                    if backtrack else (_calls(order[a], norm, True) or _calls(order[b], norm, True))
                ):
                    # the copy ending at a and the one starting at b each keep the exons continuing them
                    cut = _first_gene_start(a, b)
                    events.append((b - 1 if cut is None else cut, seq[i]))
                    cut = _last_gene_start(a, b)
                    if cut is not None:
                        events.append((cut, seq[i]))
            # A clear call reaching its model end ends a copy though nothing of its profile follows.
            for h in seq:
                if length and h.hmm_end >= end_frac * length:
                    a = index[locus_of[id(h)]]
                    if _calls(order[a], norm, True):
                        cut = _first_gene_start(a, len(order) - 1)
                        if cut is not None:
                            events.append((cut, h))
            for cut, h in events:
                cut_after.add(cut)
                if trace_sink is not None:
                    trace_sink.append({
                        "action": "walk_split", "split_reason": "copy_end",
                        "node": h.node, "chomp_start": h.chomp_start,
                        "chomp_end": h.chomp_end, "gene": gene,
                        "normalized_gene": norm, "hmm_start": h.hmm_start,
                        "score": h.score,
                    })
        if not cut_after:
            out.append(cluster)
            continue

        def _spanned(k: int, step: int) -> int | None:
            k += step
            while 0 <= k < len(order) and not spans_of.get(order[k]):
                k += step
            return k if 0 <= k < len(order) else None

        def _belongs(k: int, step: int) -> bool:
            # a locus without model positions goes with the copy on `step`'s side holding its family
            own = max(fam_of[order[k]], key=fam_of[order[k]].get)
            near, far = _spanned(k, step), _spanned(k, -step)
            return near is not None and own in fam_of[order[near]] and (
                far is None or own not in fam_of[order[far]])

        shifted: set[int] = set()
        for k in cut_after:
            j = k
            while j >= 0 and not spans_of.get(order[j]) and _belongs(j, 1):
                j -= 1
            if j == k:
                while j + 1 < len(order) - 1 and not spans_of.get(order[j + 1]) and _belongs(j + 1, -1):
                    j += 1
            if 0 <= j < len(order) - 1:
                shifted.add(j)
        cut_after = shifted
        segment_of: dict[int, int] = {}
        seg = 0
        for k, locus in enumerate(order):
            segment_of[locus] = seg
            if k in cut_after:
                seg += 1
        parts: list[list[Hit]] = [[] for _ in range(seg + 1)]
        for hit in cluster:
            parts[segment_of.get(locus_of.get(id(hit)), 0)].append(hit)
        out.extend(part for part in parts if part)
    return out


def split_clusters_on_family_runs(
    clusters: list[list[Hit]],
    smooth_k: int = 3,
    vote_frac: float = 0.30,
) -> list[list[Hit]]:
    """Cut a cluster where the family its own loci call changes along the scaffold.

    Proximity clustering joins co-linear exons, but in a tandem paralog array
    the copies are co-linear too, so one cluster can span several genes and the
    single cluster-wide bitscore vote then names all of them after the loudest.

    Each locus votes once for the family it scores highest. The vote is
    score-blind, so a strong exon carries no more weight than its neighbours;
    votes are median-smoothed over the nearest ``smooth_k`` on each side. A
    locus scoring under ``vote_frac`` of the cluster's best is background: it
    neither votes nor opens a run. Each change of call is cut at the first gene
    start after the upstream run, so the exons that follow it in model order
    (e.g. constant exons that don't vote) stay with it, or else at the gene start
    nearest the change; no gene is split between two runs.

    Args:
    ----
        clusters (list[list[Hit]]): Clusters after copy splitting.
        smooth_k (int): Voters polled on each side when smoothing a locus's call.
        vote_frac (float): Fraction of the cluster's best score a locus must
            reach to vote.
    Returns:
        list[list[Hit]]: Clusters, with over-merged ones cut into family runs.
    """
    out: list[list[Hit]] = []
    for cluster in clusters:
        if len(cluster) < 2:
            out.append(cluster)
            continue
        locus_of, pos_of, spans_of, fam_of = _locus_table(cluster)
        if len(pos_of) < 2:
            out.append(cluster)
            continue
        call_of = {locus: max(score, key=score.get) for locus, score in fam_of.items()}
        top_of = {locus: fam_of[locus][call] for locus, call in call_of.items()}
        floor = vote_frac * max(top_of.values())
        voters = sorted(
            (p, n) for n, p in pos_of.items() if top_of[n] >= floor
        )
        if len(voters) < 2:
            out.append(cluster)
            continue
        smoothed = []
        for i, (_pos, node) in enumerate(voters):
            lo = max(0, i - smooth_k)
            hi = min(len(voters), i + smooth_k + 1)
            votes = Counter(call_of[m] for _p, m in voters[lo:hi])
            top, count = votes.most_common(1)[0]
            # A tie leaves the locus its own call rather than the first counted.
            smoothed.append(call_of[node] if votes[call_of[node]] == count else top)
        reverse = cluster[0].strand == "-"
        order = sorted(pos_of, key=pos_of.get, reverse=reverse)
        starts = _gene_starts(order, pos_of, spans_of)
        changes = [i for i in range(len(voters) - 1) if smoothed[i] != smoothed[i + 1]]
        snapped = set()
        for n, i in enumerate(changes):
            lo, hi = voters[i][0], voters[i + 1][0]
            near = [x for x in starts if lo < x < hi]
            if near:
                snapped.add(max(near) if reverse else min(near))
                continue
            # smoothing moved the change inside a gene: nearest start short of the next changes
            left = voters[changes[n - 1] + 1][0] if n else float("-inf")
            right = voters[changes[n + 1]][0] if n + 1 < len(changes) else float("inf")
            near = [x for x in starts if left < x < right]
            if near:
                snapped.add(min(near, key=lambda x: abs(x - (lo + hi) // 2)))
        cuts = sorted(snapped)
        if not cuts:
            out.append(cluster)
            continue
        parts: list[list[Hit]] = [[] for _ in range(len(cuts) + 1)]
        for hit in cluster:
            pos = pos_of.get(locus_of.get(id(hit)))
            index = bisect.bisect_right(cuts, pos) if pos is not None else 0
            parts[index].append(hit)
        out.extend(part for part in parts if part)
    return out


def flanking_consensus_overrides(
    clusters: list[list[Hit]],
    near_tie_frac: float = 0.05,
    flank_k: int = 6,
    tie_frac: float = 0.03,
    max_bp: int = 250_000,
    min_votes: int = 2,
    debug_sink: list[dict] | None = None,
) -> dict[int, str]:
    """Reassign a thin near-tie lone exon to its neighbours' subtype.

    In a tandem paralog array (e.g. clustered protocadherins) one exon can
    match several references within noise, so a lone exon whose top barely
    beats the runner-up is unreliable. When such a cluster has under two
    supporting nodes, poll the clean calls among the nearest flank_k exons
    within max_bp on the same parent/strand. Only calls naming one of its
    near-tie candidates count (unrelated neighbouring genes abstain); if at
    least min_votes do and one candidate holds a strict majority of them,
    adopt it. A multi-node cluster is anchored unless its win is a *true* tie
    (within ``tie_frac``) where the winning label is arbitrary -- it too then
    defers to the flanking consensus. Clean-margin exons never move.

    Args:
    ----
        clusters (list[list[Hit]]): Clusters after splitting.
        near_tie_frac (float): Top-vs-runner-up margin, as a fraction of the
            top score, below which a cluster is a near-tie.
        flank_k (int): Number of nearest clean clusters polled for consensus.
        tie_frac (float): Margin below which a multi-node cluster's win counts
            as a true tie (arbitrary label), so it too defers to the flank.
        max_bp (int): Farthest a clean cluster may sit and still vote.
        min_votes (int): Votes for near-tie candidates needed before their
            majority call can override.
    Returns:
        dict[int, str]: cluster index -> overriding winning_norm.
    """
    prelim: list[dict | None] = []
    for cluster in clusters:
        if not cluster:
            prelim.append(None)
            continue
        score_by_norm: dict[str, float] = defaultdict(float)
        best: dict[tuple, Hit] = {}
        best_tb: dict[tuple, tuple] = {}
        locus_of = _locus_table(cluster)[0]
        for hit in cluster:
            norm = normalize_gene_name(hit.gene)
            k = (norm, hit.frame, locus_of[id(hit)])
            tb = hit_quality_tiebreak_key(hit)
            if k not in best or tb > best_tb[k]:
                best[k] = hit
                best_tb[k] = tb
        for (norm, _f, _locus), h in best.items():
            score_by_norm[norm] += h.score
        ordered = sorted(score_by_norm.items(), key=lambda x: -x[1])
        top_norm, top_score = ordered[0]
        runner = ordered[1][1] if len(ordered) > 1 else 0.0
        frac = (top_score - runner) / top_score if top_score else 1.0
        cands = {nm for nm, sc in score_by_norm.items()
                 if top_score and (top_score - sc) / top_score < near_tie_frac}
        count = sum(1 for (nm, _f, _locus) in best if nm == top_norm)
        starts = [h.chomp_start for h in cluster if h.chomp_start is not None]
        prelim.append({
            "parent": cluster[0].parent, "strand": cluster[0].strand,
            "top": top_norm, "frac": frac, "cands": cands, "count": count,
            "pos": min(starts) if starts else None,
        })

    # Clean-margin clusters anchor the consensus, indexed by parent/strand.
    clean_by_ps: dict[tuple, list[tuple[int, int]]] = defaultdict(list)
    for idx, info in enumerate(prelim):
        if info and info["pos"] is not None and info["frac"] >= near_tie_frac:
            clean_by_ps[(info["parent"], info["strand"])].append((info["pos"], idx))

    overrides: dict[int, str] = {}
    for idx, info in enumerate(prelim):
        if not info or info["pos"] is None:
            continue
        rec = None
        if debug_sink is not None:
            rec = {
                "cluster_index": idx, "parent": info["parent"],
                "pos": info["pos"], "top": info["top"],
                "frac": round(info["frac"], 4), "count": info["count"],
                "cands": "|".join(sorted(info["cands"])),
                "pool_size": 0, "votes": "", "dom": "", "outcome": "",
            }
            debug_sink.append(rec)
        if info["frac"] >= near_tie_frac:
            if rec is not None:
                rec["outcome"] = "anchor:clean_margin"
            continue
        # A lone exon defers across the whole near-tie band; a multi-node cluster
        # defers only when its win is a true tie (max() is arbitrary there), so a
        # decisive multi-node call still anchors the consensus.
        if info["count"] >= 2 and info["frac"] > tie_frac:
            if rec is not None:
                rec["outcome"] = "anchor:multinode_edge"
            continue
        pool = clean_by_ps.get((info["parent"], info["strand"]))
        if not pool:
            if rec is not None:
                rec["outcome"] = "no_override:no_flank_pool"
            continue
        nearest = heapq.nsmallest(
            flank_k, (pi for pi in pool if abs(pi[0] - info["pos"]) <= max_bp),
            key=lambda pi: abs(pi[0] - info["pos"]),
        )
        if not nearest:
            if rec is not None:
                rec["pool_size"] = len(pool)
                rec["outcome"] = "no_override:no_flank_in_reach"
            continue
        votes = Counter(prelim[i]["top"] for _p, i in nearest)
        # Only calls the exon could take count; a plurality or a tie among them is no consensus.
        cand_votes = Counter({g: v for g, v in votes.items() if g in info["cands"]})
        n_cand = sum(cand_votes.values())
        dom, n_dom = cand_votes.most_common(1)[0] if cand_votes else ("", 0)
        if rec is not None:
            rec["pool_size"] = len(pool)
            rec["votes"] = ";".join(f"{k}:{v}" for k, v in votes.most_common())
            rec["dom"] = dom
        if n_cand < min_votes or n_dom * 2 <= n_cand:
            if rec is not None:
                rec["outcome"] = "no_override:no_majority"
            continue
        if dom != info["top"]:
            overrides[idx] = dom
            if rec is not None:
                rec["outcome"] = f"OVERRIDE->{dom}"
        elif rec is not None:
            rec["outcome"] = "no_override:dom==top"
    return overrides


def cluster_correct_hits(
    hits: list[Hit],
    taxa_id: str,
    cluster_max_distance: int = 100,
    cluster_gap_bp: int | None = None,
    change_log: list[str] | None = None,
    cluster_meta_by_id: dict[int, dict] | None = None,
    decision_trace_sink: list[dict] | None = None,
    cluster_summary_sink: list[dict] | None = None,
    flanking_near_tie_frac: float = 0.05,
    flanking_consensus_k: int = 6,
    flanking_tie_frac: float = 0.03,
    flanking_max_bp: int = 250_000,
    flanking_min_votes: int = 2,
    flank_debug_sink: list[dict] | None = None,
    family_run_smooth_k: int = 3,
    family_run_vote_frac: float = 0.30,
    model_len_by_gene: dict[str, int] | None = None,
    copy_end_frac: float = 0.9,
    copy_start_frac: float = 0.15,
    copy_tie_frac: float = 0.05,
) -> list[Hit]:
    """Cluster hits by proximity and reconcile gene labels within clusters.

    Args:
    ----
        hits (list[Hit]): Hits to recluster.
        taxa_id (str): Taxon id; used to rebuild hit.header inline whenever
            a hit is relabeled with a new gene/query.
        cluster_max_distance (int): Max node distance for clusters.
        cluster_gap_bp (int | None): Max bp gap to allow in clusters.
        change_log (list[str] | None): Optional change log sink.
        cluster_meta_by_id (dict[int, dict] | None): Optional cluster metadata output.
        decision_trace_sink (list[dict] | None): Optional per-split decision log.
        cluster_summary_sink (list[dict] | None): Optional per-output-cluster summary.
        flanking_near_tie_frac (float): Top-vs-runner-up margin below which a
            lone cluster defers to its flanking-exon consensus.
        flanking_consensus_k (int): Nearest clean clusters polled for that
            consensus.
        flanking_tie_frac (float): Tighter margin below which a multi-node
            cluster's win is a true tie and also defers to the flank.
        flanking_max_bp (int): Farthest a clean cluster may sit and still vote.
        flanking_min_votes (int): Votes for near-tie candidates needed before
            their majority call can override.
        family_run_smooth_k (int): Voters polled on each side when smoothing a
            node's own family call before cutting a cluster into runs.
        family_run_vote_frac (float): Fraction of a cluster's best score a node
            must reach to vote on where those cuts fall.
        model_len_by_gene (dict[str, int] | None): Model length per profile; a
            profile without one cuts copies at backtracks only.
        copy_end_frac (float): Fraction of its model a hit must reach to end a copy.
        copy_start_frac (float): Fraction of its model a hit may start within to
            open the next copy after one ended.
        copy_tie_frac (float): Margin by which a family must lead a locus for a
            hit reaching its model end there to end a copy.
    Returns:
        list[Hit]: Updated hits.
    """
    # Cluster hits by proximity and direction, then reconcile gene labels within clusters.
    if not hits:
        return hits

    hits = sorted(hits, key=hit_stable_sort_key)

    # Cache primary node id once per hit to avoid repeated string parsing
    # at multiple call sites in this function.
    primary_node_cache: dict[int, int] = {
        id(h): get_primary_node_int(h) for h in hits
    }
    _pn = lambda h: primary_node_cache[id(h)]

    # Cache get_raw_nodes results per hit. With heavily-merged hits this
    # list can be large (>1k entries) and is consulted at multiple call
    # sites below. Use the same id(hit) keying as primary_node_cache.
    raw_nodes_cache: dict[int, list[int]] = {
        id(h): get_raw_nodes(h) for h in hits
    }
    _rn = lambda h: raw_nodes_cache[id(h)]

    hits_by_node = defaultdict(list)
    for hit in hits:
        hits_by_node[_pn(hit)].append(hit)

    # Collapse to per-node best hits before clustering. Each collapsed-out hit
    # follows its representative's cluster; coordless hits follow by raw node.
    target_clusters = []
    followers: dict[int, list[Hit]] = defaultdict(list)
    coordless_by_node: dict[int, list[Hit]] = defaultdict(list)
    for node_hits in hits_by_node.values():
        best_hits = {}
        best_tiebreak: dict[tuple, tuple] = {}
        for hit in node_hits:
            if hit.chomp_start is None or hit.chomp_end is None:
                for node in _rn(hit):
                    coordless_by_node[node].append(hit)
                continue
            key = (hit.frame, hit.gene)
            prev = best_hits.get(key)
            hit_tb = hit_quality_tiebreak_key(hit)
            if prev is None or hit_tb > best_tiebreak[key]:
                best_hits[key] = hit
                best_tiebreak[key] = hit_tb
        for hit in node_hits:
            if hit.chomp_start is None or hit.chomp_end is None:
                continue
            rep = best_hits[(hit.frame, hit.gene)]
            if rep is not hit:
                followers[id(rep)].append(hit)
        target_clusters.extend(best_hits.values())

    # Bucket chomp_start to a coarse window so hits at the same locus group
    # together and the strongest anchors the cluster decision, while spatially
    # distinct loci on the same node stay separated in their natural genomic
    # order. Small chomp_start differences within a bucket are alignment slop.
    chomp_bucket_bp = 50
    target_clusters.sort(
        key=lambda hit: (
            hit.parent,
            hit.strand,
            (hit.chomp_start // chomp_bucket_bp if hit.strand == "+"
             else -(hit.chomp_start // chomp_bucket_bp)),
            -hit.score,
            hit.chomp_start if hit.strand == "+" else -hit.chomp_start,
            get_hit_evalue(hit),
        )
    )

    clusters = []
    current_cluster = None
    last_cluster_from = None
    last_cluster_to = None
    current_direction = None
    current_parent = None
    current_strand = None

    gap_limit = cluster_max_distance
    if cluster_gap_bp is not None:
        gap_limit = max(cluster_max_distance, cluster_gap_bp)

    def _get_hmm_start(h: Hit) -> int | None:
        """Return the HMM start coordinate, or None if absent."""
        return getattr(h, "hmm_start", None)

    def _start_new_cluster(hit, sign, node_id=None):
        """Return fresh cluster state for a new cluster starting at hit."""
        return (
            [hit],                                          # current_cluster
            hit.chomp_start,                                # last_cluster_from
            hit.chomp_end,                                  # last_cluster_to
            "reverse" if sign == -1 else "forward",         # current_direction
            hit.parent,                                     # current_parent
            hit.strand,                                     # current_strand
            [node_id if node_id is not None else _pn(hit)], # cluster_nodes
        )

    def _trace(hit, action, split_reason, **kwargs):
        # Only splits and walk_splits land in the trace. Extends are skipped.
        if decision_trace_sink is None:
            return
        if action == "extend":
            return
        row = {
            "action": action,
            "split_reason": split_reason,
            "cluster_index": kwargs.get("cluster_index"),
            "cluster_size_before": kwargs.get("cluster_size"),
            "node": hit.node,
            "chomp_start": hit.chomp_start,
            "chomp_end": hit.chomp_end,
            "gene": hit.gene,
            "normalized_gene": normalize_gene_name(hit.gene),
            "hmm_start": _get_hmm_start(hit),
            "score": hit.score,
            "current_direction": kwargs.get("current_direction"),
            "last_cluster_from": kwargs.get("last_cluster_from"),
            "last_cluster_to": kwargs.get("last_cluster_to"),
            "gap_to_last": kwargs.get("gap_to_last"),
            "overlap_with_last": kwargs.get("overlap_with_last"),
            "node_distance": kwargs.get("node_distance"),
            "direction_result": kwargs.get("direction_result"),
        }
        decision_trace_sink.append(row)

    for hit in target_clusters:
        sign = hit.frame // abs(hit.frame)

        if current_cluster is None:
            (current_cluster, last_cluster_from, last_cluster_to,
             current_direction, current_parent, current_strand,
             cluster_nodes) = _start_new_cluster(hit, sign)
            continue

        # Break cluster on parent/strand change.
        if hit.parent != current_parent or hit.strand != current_strand:
            _trace(
                hit, "new_cluster", "parent_strand_change",
                cluster_index=len(clusters) + 1, cluster_size=len(current_cluster),
                current_direction=current_direction,
                last_cluster_from=last_cluster_from, last_cluster_to=last_cluster_to,
            )
            clusters.append(current_cluster)
            (current_cluster, last_cluster_from, last_cluster_to,
             current_direction, current_parent, current_strand,
             cluster_nodes) = _start_new_cluster(hit, sign)
            continue

        if current_cluster[0].frame // abs(current_cluster[0].frame) != sign:
            direction = None
        else:
            direction = determine_direction(
                hit.chomp_start,
                hit.chomp_end,
                last_cluster_from,
                last_cluster_to,
                current_direction,
            )

        overlap = get_overlap(
            hit.chomp_start,
            hit.chomp_end,
            last_cluster_from,
            last_cluster_to,
            1,
        )
        # Direction-aware gap so reverse strand doesn't create negative "gaps".
        if current_direction == "reverse":
            gap = last_cluster_from - hit.chomp_end
        else:
            gap = hit.chomp_start - last_cluster_to
        node_id = _pn(hit)
        # Bisect-based nearest-neighbor lookup. cluster_nodes is kept
        # sorted so we only check the two flanking entries instead of
        # scanning all members (was O(N^2) on long clusters).
        if cluster_nodes:
            pos = bisect.bisect_left(cluster_nodes, node_id)
            cands = []
            if pos > 0:
                cands.append(cluster_nodes[pos - 1])
            if pos < len(cluster_nodes):
                cands.append(cluster_nodes[pos])
            node_distance = min(abs(node_id - n) for n in cands)
        else:
            node_distance = 0

        coord_ok = (
            overlap is not None
            or gap <= gap_limit
            or node_distance <= cluster_max_distance
        )
        # Overlapping hits bypass the direction check: tiny chomp_start jitter
        # within the same footprint isn't a real direction reversal, just
        # alignment slop between sibling hits at one locus.
        direction_ok = direction is not None or overlap is not None
        if coord_ok and direction_ok:
            current_cluster.append(hit)
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            # Overlap-bypass extends preserve prior direction.
            if direction is not None:
                current_direction = direction
            bisect.insort(cluster_nodes, node_id)
        else:
            if not direction_ok and not coord_ok:
                reason = "direction_none_and_coord_fail"
            elif not direction_ok:
                reason = "direction_none"
            else:
                reason = "coord_predicates_fail"
            _trace(
                hit, "new_cluster", reason,
                cluster_index=len(clusters) + 1, cluster_size=len(current_cluster),
                current_direction=current_direction,
                last_cluster_from=last_cluster_from, last_cluster_to=last_cluster_to,
                overlap_with_last=overlap, gap_to_last=gap,
                node_distance=node_distance, direction_result=direction,
            )
            clusters.append(current_cluster)
            (current_cluster, last_cluster_from, last_cluster_to,
             current_direction, current_parent, current_strand,
             cluster_nodes) = _start_new_cluster(hit, sign, node_id)

    if current_cluster:
        clusters.append(current_cluster)

    # Cut between gene copies wherever any profile's own walk sees one, whichever family wins.
    split_clusters = split_clusters_on_copy_ends(
        [c for c in clusters if c],
        model_len_by_gene or {},
        end_frac=copy_end_frac,
        start_frac=copy_start_frac,
        tie_frac=copy_tie_frac,
        vote_frac=family_run_vote_frac,
        trace_sink=decision_trace_sink,
    )

    # A cluster can span several copies of a tandem array; cut it where its own
    # loci stop agreeing on a family, so each gene gets its own vote.
    clusters = split_clusters_on_family_runs(
        split_clusters,
        smooth_k=family_run_smooth_k,
        vote_frac=family_run_vote_frac,
    )

    # Flanking-consensus overrides for thin near-tie lone exons (computed on
    # provisional winners before any relabel).
    flank_override = flanking_consensus_overrides(
        clusters,
        near_tie_frac=flanking_near_tie_frac,
        flank_k=flanking_consensus_k,
        tie_frac=flanking_tie_frac,
        max_bp=flanking_max_bp,
        min_votes=flanking_min_votes,
        debug_sink=flank_debug_sink,
    )

    raw_node_meta = {} if cluster_meta_by_id is not None else None
    decisions: list[tuple] = []
    for cluster_id, cluster in enumerate(clusters, 1):
        if not cluster:
            continue
        score_by_norm = defaultdict(float)
        score_by_gene = defaultdict(float)
        # A locus (overlapping nodes) scores once per family and frame.
        best_by_norm_frame_locus: dict[tuple[str, int, int], Hit] = {}
        best_tiebreak_by_key: dict[tuple, tuple] = {}
        locus_of = _locus_table(cluster)[0]
        for hit in cluster:
            norm = normalize_gene_name(hit.gene)
            score_by_gene[hit.gene] += hit.score
            key = (norm, hit.frame, locus_of[id(hit)])
            prev = best_by_norm_frame_locus.get(key)
            hit_tb = hit_quality_tiebreak_key(hit)
            if prev is None or hit_tb > best_tiebreak_by_key[key]:
                best_by_norm_frame_locus[key] = hit
                best_tiebreak_by_key[key] = hit_tb

        for (norm, _frame, _locus), best_hit in best_by_norm_frame_locus.items():
            score_by_norm[norm] += best_hit.score

        winning_norm = max(score_by_norm, key=score_by_norm.get)
        winning_count = sum(
            1
            for (norm, _frame, _locus) in best_by_norm_frame_locus
            if norm == winning_norm
        )

        # Adopt the flanking-exon consensus instead of the cluster's own noisy
        # top when the override computation selected one. It already applied the
        # near-tie / true-tie / flank-consensus gates, so don't re-gate on count
        # here -- that discarded multi-node ties like an embedded paralog block.
        forced_override = False
        _ov = flank_override.get(cluster_id - 1)
        if _ov is not None and _ov in score_by_norm and _ov != winning_norm:
            winning_norm = _ov
            winning_count = sum(
                1
                for (norm, _frame, _locus) in best_by_norm_frame_locus
                if norm == winning_norm
            )
            forced_override = True

        candidates = [
            gene for gene in score_by_gene if normalize_gene_name(gene) == winning_norm
        ]
        winning_gene = max(candidates, key=lambda gene: (score_by_gene[gene], gene))

        winning_queries = [hit.query for hit in cluster if hit.gene == winning_gene]
        if winning_queries:
            winning_query = pick_most_common_value(winning_queries)
        else:
            winning_query = pick_most_common_value(
                [
                    hit.query
                    for hit in cluster
                    if normalize_gene_name(hit.gene) == winning_norm
                ]
            )

        if cluster_summary_sink is not None:
            starts = [h.chomp_start for h in cluster if h.chomp_start is not None]
            ends = [h.chomp_end for h in cluster if h.chomp_end is not None]
            cluster_summary_sink.append({
                "cluster_id": cluster_id,
                "parent": cluster[0].parent,
                "strand": cluster[0].strand,
                "chomp_start": min(starts) if starts else None,
                "chomp_end": max(ends) if ends else None,
                "n_hits": len(cluster),
                "winner_norm": winning_norm,
                "winner_score": round(score_by_norm[winning_norm], 1),
                "winner_support": winning_count,
                "families_present": ",".join(sorted(score_by_norm.keys())),
            })

        if cluster_meta_by_id is not None:
            cluster_uid = f"{cluster_id}|{cluster[0].parent}|{cluster[0].strand}"
            # Build the meta dict once and alias it across hits and raw
            # nodes; the dict is read-only after this loop so sharing the
            # reference is safe.
            meta_dict = {
                "cluster_id": cluster_id,
                "cluster_uid": cluster_uid,
                "winning_norm": winning_norm,
                "winning_gene": winning_gene,
            }
            for hit in cluster:
                cluster_meta_by_id[id(hit)] = meta_dict
                for node in _rn(hit):
                    raw_node_meta[(hit.parent, hit.strand, node)] = meta_dict

        if winning_count < 2 and not forced_override:
            continue

        # A hit whose winning family has NO hit overlapping its genomic
        # footprint is being rewritten to a gene with no support at that locus.
        # Walk the cluster's exons in genomic order, cut runs of such exons
        # wherever the winner does have a hit, and spare a whole run once any
        # member of it clears NO_EVIDENCE_BLOCK_SCORE.
        # Judged per exon, not per primary node: one raw node can hold several
        # exons, and hits collapsed into a member count as evidence too.
        blocked_hits: dict[int, tuple | None] = {}
        blocked_nodes: dict[int, tuple | None] = {}
        _ev = [
            h
            for m in cluster
            for h in (m, *followers.get(id(m), ()))
            if h.chomp_start is not None and h.chomp_end is not None
        ]
        _spans = [(h.chomp_start, h.chomp_end, normalize_gene_name(h.gene)) for h in _ev]
        _ev_by_node: dict[int, list] = defaultdict(list)
        for _h in _ev:
            _ev_by_node[_pn(_h)].append(_h)
        # An exon is a run of overlapping footprints on one primary node.
        _exons: list[tuple[int, list]] = []
        for _node, _hits in _ev_by_node.items():
            _hits.sort(key=lambda x: x.chomp_start)
            _group, _end = [_hits[0]], _hits[0].chomp_end
            for _h in _hits[1:]:
                if _h.chomp_start < _end:
                    _group.append(_h)
                    _end = max(_end, _h.chomp_end)
                else:
                    _exons.append((_node, _group))
                    _group, _end = [_h], _h.chomp_end
            _exons.append((_node, _group))
        _exons.sort(key=lambda ex: ex[1][0].chomp_start)

        def _close_run(run):
            # Spared as a unit, then re-voted as a unit. Taking each exon's own
            # best call would oscillate between sibling families -- a weak exon's
            # maximum is noise, not a second gene -- so hold a fresh vote over
            # the run's own hits, same shape as the cluster vote, and settle the
            # exons that winner covers on it.
            if not run or not any(
                b.score >= NO_EVIDENCE_BLOCK_SCORE for _i, b in run
            ):
                return
            best_by_gene: dict[str, dict] = defaultdict(dict)
            for i, _b in run:
                for h in _exons[i][1]:
                    norm = normalize_gene_name(h.gene)
                    if h.score > best_by_gene[norm].get(i, (-1.0, None, None))[0]:
                        best_by_gene[norm][i] = (h.score, h.gene, h.query)
            totals = {
                g: sum(v[0] for v in per.values())
                for g, per in best_by_gene.items()
            }
            run_norm = max(totals, key=lambda g: (totals[g], g))
            rep_hit = max(best_by_gene[run_norm].values(), key=lambda v: v[0])
            for i, b in run:
                # Exons the run winner doesn't cover keep their own labels.
                covered = any(
                    g == run_norm and not (e <= b.chomp_start or s >= b.chomp_end)
                    for s, e, g in _spans
                )
                for h in _exons[i][1]:
                    blocked_hits[id(h)] = (rep_hit[1], rep_hit[2]) if covered else None

        _run: list = []
        for _i, (_node, _hits) in enumerate(_exons):
            _best = max(_hits, key=lambda x: x.score)
            _ts, _te = _best.chomp_start, _best.chomp_end
            if any(
                g == winning_norm and not (e <= _ts or s >= _te)
                for s, e, g in _spans
            ):
                _close_run(_run)
                _run = []
            else:
                _run.append((_i, _best))
        _close_run(_run)

        # Coordless hits take their node's decision only when all its exons agree.
        _unset = object()
        _node_calls: dict[int, set] = defaultdict(set)
        for _node, _hits in _exons:
            _node_calls[_node].add(blocked_hits.get(id(_hits[0]), _unset))
        for _node, _calls in _node_calls.items():
            if len(_calls) > 1:
                blocked_nodes[_node] = None
            elif (_call := next(iter(_calls))) is not _unset:
                blocked_nodes[_node] = _call

        decisions.append(
            (cluster, winning_gene, winning_query, winning_norm, blocked_hits, blocked_nodes)
        )

    # Relabel only after every cluster has voted, so no vote sees another
    # cluster's relabels.
    for (
        cluster, winning_gene, winning_query, winning_norm, blocked_hits, blocked_nodes,
    ) in decisions:

        def apply_winner(target_hit: Hit) -> None:
            """Relabel target_hit to the cluster's winning gene if appropriate."""
            pn = _pn(target_hit)
            coordless = target_hit.chomp_start is None or target_hit.chomp_end is None
            if id(target_hit) in blocked_hits or (coordless and pn in blocked_nodes):
                _blocked = (
                    blocked_nodes[pn] if coordless else blocked_hits[id(target_hit)]
                )
                if _blocked is None:
                    return
                _own_gene, _own_query = _blocked
                if target_hit.gene != _own_gene:
                    _prev = target_hit.gene
                    target_hit.gene = _own_gene
                    target_hit.query = _own_query
                    _build_hit_header(target_hit, taxa_id)
                    if change_log is not None:
                        change_log.append(
                            f"cluster_correct_hits: {target_hit.node} "
                            f"{_prev}->{_own_gene} instead of {winning_gene} -- no "
                            f"{winning_norm} hit over its footprint (no-evidence run)"
                        )
                return

            if target_hit.gene != winning_gene:
                old_gene = target_hit.gene
                old_query = target_hit.query
                target_hit.gene = winning_gene
                target_hit.query = winning_query
                _build_hit_header(target_hit, taxa_id)
                if change_log is not None:
                    change_log.append(
                        f"cluster_correct_hits: {target_hit.node} {old_gene}->{winning_gene} ({old_query}->{winning_query})"
                    )

        # Apply the winner to the cluster, the hits collapsed into its members,
        # and coordless hits on its raw nodes and strand; never to another
        # cluster's members.
        applied: set[int] = set()
        for hit in cluster:
            targets = [hit, *followers.get(id(hit), ())]
            for node in _rn(hit):
                targets.extend(
                    s for s in coordless_by_node.get(node, ())
                    if s.parent in (None, hit.parent) and s.strand in (None, hit.strand)
                )
            for target in targets:
                if id(target) not in applied:
                    apply_winner(target)
                    applied.add(id(target))

    if cluster_meta_by_id is not None and raw_node_meta:
        for hit in hits:
            if id(hit) in cluster_meta_by_id:
                continue
            for node in _rn(hit):
                meta = raw_node_meta.get((hit.parent, hit.strand, node))
                if meta:
                    cluster_meta_by_id[id(hit)] = meta
                    break

    return hits


def make_hits_unique(hits, taxa_id):
    """Make node headers unique within a gene by suffixing duplicates.

    Args:
    ----
        hits (list[Hit]): Hits to update.
        taxa_id (str): Taxon id for headers.
    Returns:
        list[Hit]: Updated hits.
    """
    base_header_template = "{}_{}"
    header_mapped_x_times = Counter()
    hits_by_base = defaultdict(list)

    hits.sort(key=hit_stable_sort_key)
    for hit in hits:
        base_header = str(hit.node)
        hits_by_base[base_header].append(hit)

    for base_header in sorted(hits_by_base.keys(), key=node_sort_key):
        base_hits = hits_by_base[base_header]
        base_hits.sort(
            key=lambda hit: hit.chomp_start if hit.chomp_start is not None else 0
        )
        for idx, hit in enumerate(base_hits):
            if idx > 0:
                current_count = header_mapped_x_times[base_header]
                header_mapped_x_times[base_header] = current_count + 1
                hit.node = base_header_template.format(base_header, current_count)
            else:
                header_mapped_x_times[base_header] = 1
            _build_hit_header(hit, taxa_id)

    return [i for i in hits if i is not None]


def normalize_node_key(node: str) -> str:
    """Normalize a node id by removing numeric suffixes when not merged.

    Args:
    ----
        node (str): Node identifier.
    Returns:
        str: Normalized node id.
    """
    if "&&" in node:
        return node
    return _NUMERIC_SUFFIX_RE.sub("", node)


def emitted_node_ids(gff_lines: list[str]) -> dict[str, str]:
    """Final ids of the nodes named on ``gff_lines``, numbered by position.

    The first node of a base id carries it bare, the next ``<base>_1``, then
    ``<base>_2``: the suffix counts the exons written for that base, by rising
    genomic position on either strand. The ids the hits carry so far are only
    unique; hits merged or filtered since left gaps in them. Returns
    {id: final id} for the ids that change.
    """
    start = {}
    for line in gff_lines:
        name = _GFF_NAME_RE.search(line)
        fields = line.split("\t")
        if not name or len(fields) < 9:
            continue
        at = int(fields[3])
        for sub in name.group(1).split("&&"):
            start[sub] = min(at, start.get(sub, at))
    count = Counter()
    final = {}
    for sub in sorted(start, key=start.get):
        base = sub.split("_")[0]
        final[sub] = f"{base}_{count[base]}" if count[base] else base
        count[base] += 1
    return {sub: new for sub, new in final.items() if sub != new}


def rename_node(node: str, ids: dict[str, str]) -> str:
    """``node`` with each of its ids replaced by its final id."""
    return "&&".join(ids.get(sub, sub) for sub in node.split("&&"))


def dedupe_preserve_order(items: list) -> list:
    """Return a list of unique items while preserving first-seen order.

    Args:
    ----
        items (list): Items to deduplicate.
    Returns:
        list: Unique items in original order.
    """
    seen = set()
    out = []
    for item in items:
        if item in seen:
            continue
        seen.add(item)
        out.append(item)
    return out


def collapse_duplicate_nodes(
    hits: list[Hit],
    taxa_id: str,
    change_log: list[str] | None = None,
    stage: str = "dedupe",
) -> list[Hit]:
    """Collapse exact-duplicate hits, keeping the best-scoring instance.

    Args:
    ----
        hits (list[Hit]): Hits to collapse.
        taxa_id (str): Taxon id; used to rebuild hit.header inline whenever
            children are merged into the kept hit (changes get_merge_header).
        change_log (list[str] | None): Optional change log sink.
        stage (str): Stage label for logging.
    Returns:
        list[Hit]: Collapsed hits.
    """
    grouped = defaultdict(list)
    for hit in hits:
        key = (
            hit.parent,
            hit.strand,
            hit.gene,
            hit.node,
            hit.frame,
            hit.chomp_start,
            hit.chomp_end,
        )
        grouped[key].append(hit)

    if all(len(group) == 1 for group in grouped.values()):
        return hits

    collapsed = []

    def grouped_sort_key(key):
        """Return a deterministic sort key for grouped hit tuples."""
        return (
            str(key[0]),
            str(key[1]),
            str(key[2]),
            str(key[3]),
            key[4],
            key[5] if key[5] is not None else -1,
            key[6] if key[6] is not None else -1,
        )

    for key in sorted(grouped.keys(), key=grouped_sort_key):
        group = grouped[key]
        if len(group) == 1:
            collapsed.append(group[0])
            continue
        best = max(group, key=hit_quality_tiebreak_key)
        best.children = dedupe_preserve_order(
            [child for hit in group for child in (hit.children or [])]
        )
        best.raw_children = dedupe_preserve_order(
            [child for hit in group for child in (hit.raw_children or [])]
        )
        _build_hit_header(best, taxa_id)
        collapsed.append(best)
        if change_log is not None:
            change_log.append(
                f"{stage}: collapse_duplicate_nodes {key} {len(group)}->1"
            )

    collapsed.sort(key=hit_stable_sort_key)
    return collapsed


def make_nodes_globally_unique(hits: list[Hit], taxa_id: str) -> None:
    """Ensure node names are unique across all genes by suffixing clashes.

    Args:
    ----
        hits (list[Hit]): Hits to update in place.
        taxa_id (str): Taxon id; used to rebuild hit.header inline whenever
            a clash rename changes hit.node.
    Returns:
        None
    """
    used: set = set()
    next_index = Counter()

    def _claim(id_str: str) -> str:
        """Return a globally-unique id for ``id_str``.

        The first hit to carry a given sub-node id (in genomic order) keeps it;
        any later hit carrying the same id -- as its node *or* as a merged
        child -- gets a fresh ``<base>_<n>`` suffix. That is what makes every
        sub-exon id appear in at most one node name.
        """
        base = normalize_node_key(id_str)
        if id_str not in used:
            used.add(id_str)
            # `id_str` is either `base` unchanged (no trailing numeric suffix,
            # or a merged `&&` name) or exactly `base + "_" + <digits>`. In the
            # latter case those digits are `id_str[len(base) + 1:]`, the exact
            # substring the old `re.match(rf"^{re.escape(base)}_(\d+)$", ...)`
            # captured -- reproduced without compiling a fresh pattern per call.
            seed = int(id_str[len(base) + 1:]) + 1 if base != id_str else 1
            next_index[base] = max(next_index[base], seed)
            return id_str
        idx = max(next_index[base], 1)
        while f"{base}_{idx}" in used:
            idx += 1
        new_id = f"{base}_{idx}"
        used.add(new_id)
        next_index[base] = idx + 1
        return new_id

    # Deduplicate the entire sub-node id space -- standalone nodes AND the
    # children merged into `&&`-joined names -- in one deterministic genomic
    # pass. `make_hits_unique` only guarantees uniqueness *within* a gene;
    # recluster then reassigns hits between genes, so the same `<node>_<n>` id
    # can arrive from two different genomic segments and land in two node names
    # (node/child or child/child). Anything downstream that keys by sub-node --
    # gap-window bounds, directional-cluster tiling, flank base-id fallback --
    # then conflates the two loci.
    for hit in sorted(hits, key=global_genomic_position_sort_key):
        changed = False
        new_node = _claim(str(hit.node))
        if new_node != str(hit.node):
            hit.node = new_node
            changed = True
        new_children = []
        for child in hit.children:
            new_child = _claim(str(child))
            if new_child != str(child):
                changed = True
                new_children.append(new_child)
            else:
                new_children.append(child)
        if changed:
            hit.children = new_children
            _build_hit_header(hit, taxa_id)


def detect_repeat_nucleotides(
    hits: list[Hit],
    debug,
    verbose,
    parent_lens: dict[str, int],
    taxa_id: str,
) -> list[Hit]:
    """Trim repeated nucleotide runs at sequence ends.

    Args:
    ----
        hits (list[Hit]): Hits to trim.
        debug (bool): Whether to capture debug output.
        verbose (int): Verbosity level.
        parent_lens (dict[str, int]): Per-scaffold bp lengths; used to
            re-canonicalize hit.frame inline whenever trimming shifts coords.
        taxa_id (str): Taxon id; used to rebuild hit.header inline whenever
            trimming shifts coords (which also bumps the frame).
    Returns:
        tuple[list[Hit], list[str]]: Updated hits and debug log.
    """
    repeats_removed = []
    for hit in hits:
        if hit.chomp_start is None:
            raise ValueError(
                f"Coordinates for hit {hit.node} in gene {hit.gene!r} are not found. "
                "Please make sure hmmsearch ran successfully."
            )
        if debug:
            before = hit.seq
            before_coords = (hit.chomp_start, hit.chomp_end)
        change_mades_left = 0
        changes_made_right = 0

        l_trimmed = False
        r_trimmed = False

        # Scan for repeated motifs from large to small.
        for size, min_repeated_bp in [(4, 12), (3, 12), (2, 9), (1, 9)]:
            if not l_trimmed:
                for offset in [0, 3]:
                    possible = hit.seq[offset : size + offset]
                    repeat_bp = size
                    for i in range(size + offset, len(hit.seq) - 1, size):
                        if hit.seq[i : i + size] == possible:
                            repeat_bp += size
                        else:
                            break

                    if repeat_bp >= min_repeated_bp:
                        repeat_bp = repeat_bp - (repeat_bp % 3)
                        bp_to_remove = repeat_bp + offset
                        hit.seq = hit.seq[bp_to_remove:]
                        hit.aa_sequence = hit.aa_sequence[bp_to_remove // 3 :]
                        if (
                            hit.frame < 0
                        ):  # Todo fix coords in splice or do this prior to coord flip to stop this jank
                            hit.chomp_end -= bp_to_remove
                        else:
                            hit.chomp_start += bp_to_remove
                        change_mades_left += bp_to_remove
                        l_trimmed = True
                        break

            if not r_trimmed:
                for offset in [0, 3]:
                    # End trimming search.
                    if offset == 0:
                        possible = hit.seq[-size:]
                    else:
                        possible = hit.seq[-(size + offset) : -(offset)]

                    repeat_bp = size
                    for i in range(len(hit.seq) - (2 * size) - offset, -1, -size):
                        if hit.seq[i : i + size] == possible:
                            repeat_bp += size
                        else:
                            break

                    if repeat_bp >= min_repeated_bp:
                        repeat_bp = repeat_bp - (repeat_bp % 3)
                        bp_to_remove = repeat_bp + offset
                        hit.seq = hit.seq[:-bp_to_remove]
                        hit.aa_sequence = hit.aa_sequence[: -(bp_to_remove // 3)]
                        if (
                            hit.frame < 0
                        ):  # Todo fix coords in splice or do this prior to coord flip to stop this jank
                            hit.chomp_start += bp_to_remove
                        else:
                            hit.chomp_end -= bp_to_remove
                        changes_made_right += bp_to_remove
                        r_trimmed = True
                        break

        if change_mades_left or changes_made_right:
            # Coords shifted; canonicalize frame and refresh header right
            # here so downstream code sees consistent state.
            _compute_hit_frame(hit, parent_lens)
            _build_hit_header(hit, taxa_id)

        if debug and (changes_made_right or change_mades_left):
            gaps_left = "-" * change_mades_left
            gaps_right = "-" * changes_made_right
            repeats_removed.append(
                f"{hit.header} ({before_coords[0]}, {before_coords[1]}) \n{before}\nAfter ({hit.chomp_start}, {hit.chomp_end})\n{gaps_left}{hit.seq}{gaps_right}\n"
            )

    return hits, repeats_removed


STOP_JOIN_MAX_GAP = 30  # max bp separation between stop-split fragments to join
# A stop-split join is blocked when the two fragments cover the same HMM
# model columns -- mutually-exclusive alternative exons (e.g. Dscam MXE),
# not one feature split by an internal stop. The test is the *fraction* of
# the shorter fragment's HMM span that overlaps: MXE alternatives cover most
# of it (~75-100%), while a true split's seam overlaps only a few percent.
STOP_JOIN_HMM_OVERLAP_FRAC = 0.50


def _hmm_overlap_frac(a: tuple, b: tuple):
    """Fraction of the shorter HMM range covered by overlap with the other.

    Returns 0.0 for a gap/abut, and None when either range is unknown.
    """
    if not a or not b or None in a or None in b:
        return None
    ov = min(a[1], b[1]) - max(a[0], b[0])
    if ov <= 0:
        return 0.0
    shorter = min(a[1] - a[0], b[1] - b[0])
    return ov / shorter if shorter > 0 else 1.0


def _calibrate_offset(parent_seq: str, hit: Hit, strand: str, search: int = 0):
    """Find the delta where the parent slice at hit coords reproduces hit.seq.

    Forward hits store their forward genomic substring; reverse hits store
    its reverse-complement. BATH bakes a small coordinate fudge into reverse
    hits, so the parent slice at the stored coords is shifted by a bp or two.
    Rather than hardcode that shift, search a tiny window for the delta that
    makes parent_seq[cs-1+delta : ce+delta] reproduce the hit's own bases.
    Returns the delta, or None if no shift reproduces them exactly (e.g. an
    overlap-spliced merge whose seq no longer maps to a single parent slice).
    """
    cs, ce = hit.chomp_start, hit.chomp_end
    if cs is None or ce is None:
        return None
    target = hit.seq if strand == "+" else bio_revcomp(hit.seq)
    if len(target) != ce - cs + 1:
        return None
    # Slice once over every candidate shift and compare inside it: each
    # parent_seq slice is a chunk walk plus a decode.
    n = len(parent_seq)
    win_lo = max(0, cs - 1 - search)
    window = parent_seq[win_lo:min(n, ce + search)]
    for delta in range(-search, search + 1):
        lo = cs - 1 + delta
        hi = ce + delta
        if lo < 0 or hi > n:
            continue
        if window[lo - win_lo:hi - win_lo] == target:
            return delta
    return None


def _stop_join_group_key(hit: Hit) -> tuple:
    """Grouping key for stop-split fusion: ``(gene, parent, strand, frame)``.

    Shared by ``join_stop_split_hits`` and the reporter's parent-load planner
    so the set of parents loaded can never drift from the set the fuser
    actually slices. A group with fewer than two coordinate-bearing members is
    never fused (see ``join_stop_split_hits``), so its parent sequence never
    needs loading.
    """
    return (hit.gene, hit.parent, hit.strand, hit.frame)


def join_stop_split_hits(
    hits: list[Hit],
    parent_seqs: dict[str, str],
    parent_lens: dict[str, int],
    taxa_id: str,
    table: int,
    max_gap: int = STOP_JOIN_MAX_GAP,
    change_log: list[str] | None = None,
) -> list[Hit]:
    """Fuse same-gene, same-frame fragments separated by a small genomic gap.

    bathsearch establishes hit boundaries at stop codons, leaving adjacent
    same-frame fragments that are really one feature split by an internal
    stop. For each group sharing (parent, strand, frame), adjacent fragments
    whose genomic separation is < max_gap are fused into one hit whose
    sequence spans the gap with the true intervening scaffold bases, so the
    internal stop survives as a '*' on translation. Joins chain transitively
    (a 3-way split collapses in one pass). A pair is only fused when both
    flanks calibrate against the parent sequence at a common offset and the
    assembled span actually contains both flanks; otherwise the fragments are
    left untouched.
    """
    if not hits:
        return hits

    groups: dict[tuple, list[Hit]] = defaultdict(list)
    untouched: list[Hit] = []
    for hit in hits:
        if hit.chomp_start is None or hit.chomp_end is None:
            untouched.append(hit)
            continue
        groups[_stop_join_group_key(hit)].append(hit)

    survivors: list[Hit] = []
    dirty: set[int] = set()

    for (_gene, parent, strand, _frame), group in groups.items():
        parent_seq = parent_seqs.get(parent)
        if parent_seq is None or len(group) == 1:
            survivors.extend(group)
            continue

        group.sort(key=lambda h: (h.chomp_start, h.chomp_end))
        current = group[0]
        cur_delta = _calibrate_offset(parent_seq, current, strand)
        cur_hmm = (current.hmm_start, current.hmm_end)

        for nxt in group[1:]:
            gap = nxt.chomp_start - current.chomp_end - 1
            nxt_delta = _calibrate_offset(parent_seq, nxt, strand)
            nxt_hmm = (nxt.hmm_start, nxt.hmm_end)
            if not (
                0 <= gap < max_gap
                and cur_delta is not None
                and nxt_delta is not None
                and cur_delta == nxt_delta
            ):
                survivors.append(current)
                current, cur_delta, cur_hmm = nxt, nxt_delta, nxt_hmm
                continue

            # Assemble the merged forward span from the parent, then orient
            # it for the strand. lo/hi use the calibrated offsets so the
            # span lines up with the fragments' true bases.
            span = parent_seq[current.chomp_start - 1 + cur_delta : nxt.chomp_end + nxt_delta]
            merged_seq = span if strand == "+" else bio_revcomp(span)

            if strand == "+":
                flanks_ok = merged_seq.startswith(current.seq) and merged_seq.endswith(nxt.seq)
            else:
                flanks_ok = merged_seq.startswith(nxt.seq) and merged_seq.endswith(current.seq)
            if not flanks_ok:
                survivors.append(current)
                current, cur_delta, cur_hmm = nxt, nxt_delta, nxt_hmm
                continue

            # MXE guard: if the fragments cover most of the same HMM model
            # columns they are mutually-exclusive alternative exons (e.g.
            # Dscam), not one feature split by a stop. Don't fuse. A small
            # seam overlap is fine; only a large fraction blocks. Checked
            # against the accumulated span so a 3-way chain can't sneak an
            # MXE in.
            hmm_frac = _hmm_overlap_frac(cur_hmm, nxt_hmm)
            if hmm_frac is not None and hmm_frac > STOP_JOIN_HMM_OVERLAP_FRAC:
                if change_log is not None:
                    change_log.append(
                        f"{current.gene}: stop_join SKIP hmm-overlap={hmm_frac:.2f} "
                        f"{current.node}+{nxt.node} "
                        f"(hmm {cur_hmm[0]}-{cur_hmm[1]} vs {nxt_hmm[0]}-{nxt_hmm[1]})"
                    )
                survivors.append(current)
                current, cur_delta, cur_hmm = nxt, nxt_delta, nxt_hmm
                continue

            if change_log is not None:
                change_log.append(
                    f"{current.gene}: stop_join {current.node}+{nxt.node} gap={gap}bp "
                    f"({current.chomp_start}-{current.chomp_end} + {nxt.chomp_start}-{nxt.chomp_end})"
                )

            # Fuse nxt into current. Keep the better (lower non-zero) evalue
            # and its query, mirroring merge_hits.
            if current.evalue == 0 or (
                nxt.evalue is not None and nxt.evalue != 0 and nxt.evalue < current.evalue
            ):
                current.evalue = nxt.evalue
                current.query = nxt.query
            current.score = max(current.score, nxt.score)
            current.children.append(nxt.node)
            current.raw_children.append(nxt.raw_node)
            current.children.extend(nxt.children)
            current.raw_children.extend(nxt.raw_children)
            current.seq = merged_seq
            current.chomp_start = min(current.chomp_start, nxt.chomp_start)
            current.chomp_end = max(current.chomp_end, nxt.chomp_end)
            # Grow the accumulated HMM span so the next fragment is tested
            # against the whole merged feature, not just the first fragment.
            if None not in nxt_hmm:
                if None in cur_hmm:
                    cur_hmm = nxt_hmm
                else:
                    cur_hmm = (min(cur_hmm[0], nxt_hmm[0]),
                               max(cur_hmm[1], nxt_hmm[1]))
            _compute_hit_frame(current, parent_lens)
            _build_hit_header(current, taxa_id)
            dirty.add(id(current))
            # cur_delta is unchanged (== nxt_delta) and current.seq still
            # equals the oriented parent span, so the next calibration holds.

        survivors.append(current)

    survivors.extend(untouched)

    # Refresh translation and the single spanning coord tuple only for hits
    # that actually grew.
    for hit in survivors:
        if id(hit) in dirty:
            hit.aa_sequence = translate_cdna(hit.seq, table)
            hit.coords = [(hit.chomp_start, hit.chomp_end)]

    return survivors


# Set before the prepare pool is forked so workers inherit the jobs rather
# than round-tripping every gene's hits through a manager process.
_PREP_JOBS = None
_PREP_REPORTER = None


def _prepare_job(index):
    """Prepare one gene's hits. Runs in a forked reporter worker."""
    return _PREP_REPORTER.prepare_gene_hits(*_PREP_JOBS[index])


class Reporter:
    """Prepare and clean per-gene hits for final output."""

    def __init__(
        self,
        taxa_id,
        verbose,
        minimum_bp,
        debug,
        table,
        parent_lens,
        skip_merge=False,
    ):
        """Initialize a Reporter instance.

        Args:
        ----
            taxa_id (str): Taxon identifier for headers.
            verbose (int): Verbosity level.
            minimum_bp (int): Minimum non-gap bases required per hit.
            debug (int): Debug level.
            table (int): Translation table number.
            parent_lens (dict[str, int]): Per-scaffold bp lengths.
            skip_merge (bool): If True, skip the per-gene merge_hits stage.
        """
        self.taxa_id = taxa_id
        self.verbose = verbose
        self.minimum_bp = minimum_bp
        self.debug = debug
        self.table = table
        self.skip_merge = skip_merge
        self.parent_lens = parent_lens


    @log_worker_errors
    def prepare_gene_hits(self, gene, list_of_hits):
        """Decode, filter, merge, and translate hits for a single gene.

        Args:
        ----
            gene (str): Gene name.
            list_of_hits (bytes): Encoded hit list from RocksDB.
        Returns:
            tuple: (gene, before_merge_count, hits, merge_log, repeats_removed, change_log)
        """
        reset_lap()
        logv(f"Preparing hits for: {gene}", level=2)
        change_log = []

        # Unpack the hits
        this_hits = decode_db(list_of_hits, list[Hit], f"gethmmhits:{gene}", "Hmmsearch")
        if this_hits is None:
            raise ValueError(f"Corrupt hit data for gene {gene!r}")

        for hit in this_hits:
            hit.seq = hit.seq.upper()

        table = self.table

        translate_sequences(this_hits, table)

        before = len(this_hits)
        this_hits = check_minimum_bp(this_hits, self.minimum_bp)
        log_count_change(change_log, gene, "min_bp initial", before, len(this_hits))

        # Canonicalize frames and build headers up-front; every mutator
        # below is responsible for keeping them in sync inline from here on.
        update_hit_frame_and_header(this_hits, self.taxa_id, self.parent_lens)

        before_lengths = {id(hit): len(hit.seq) for hit in this_hits}
        repeats_removed = []
        this_hits, repeats_removed = detect_repeat_nucleotides(
            this_hits, self.debug, self.verbose, self.parent_lens, self.taxa_id,
        )
        changed_hits = 0
        bp_trimmed = 0
        for hit in this_hits:
            prev_len = before_lengths.get(id(hit))
            if prev_len is None:
                continue
            if len(hit.seq) < prev_len:
                changed_hits += 1
                bp_trimmed += prev_len - len(hit.seq)
        if changed_hits:
            change_log.append(
                f"{gene}: detect_repeat_nucleotides trimmed {changed_hits} hits ({bp_trimmed} bp)"
            )

        before = len(this_hits)
        this_hits = check_minimum_bp(this_hits, self.minimum_bp)
        log_count_change(
            change_log, gene, "min_bp after repeats", before, len(this_hits)
        )

        # Ensure per-gene node uniqueness prior to merging.
        # Runs after all filtering so that removed hits do not leave
        # orphaned suffix gaps (e.g. bare "129561" consumed by a hit
        # that is later filtered, leaving only "129561_1" and "129561_2").
        before_nodes = {id(hit): hit.node for hit in this_hits}
        this_hits = make_hits_unique(this_hits, self.taxa_id)
        renamed = sum(1 for hit in this_hits if before_nodes.get(id(hit)) != hit.node)
        if renamed:
            change_log.append(f"{gene}: make_hits_unique renamed {renamed} nodes")
        before_merge_count = len(this_hits)

        before = len(this_hits)
        if self.skip_merge:
            merge_log = []
        else:
            this_hits, merge_log = merge_hits(
                this_hits, self.parent_lens, self.taxa_id,
            )
            log_count_change(change_log, gene, "merge_hits", before, len(this_hits))

        # Refresh translation after merges and trims.
        translate_sequences(this_hits, table)

        for hit in this_hits:
            hit.coords = [(hit.chomp_start, hit.chomp_end)]

        log_step(f"{gene}", f"Had {len(this_hits)} sequences after initial merge", lap=True, level=2)

        return (
            gene,
            before_merge_count,
            this_hits,
            merge_log,
            repeats_removed,
            change_log,
        )


def get_raw_nodes(hit: Hit) -> list[int]:
    """Return all raw node ids associated with a hit (including children)."""
    primary = get_primary_node_int(hit)
    nodes = [primary] if primary != 0 else []
    nodes.extend(hit.raw_children or [])
    return nodes


def load_model_lengths(orthoset_root: str, genes, table) -> dict[str, int]:
    """LENG of each gene's cached bhmm profile, sealed or loose; genes without one are left out.

    A profile of an older cache version counts too: its layout differs, not its length."""
    folder = cache_dir(orthoset_root)
    if not path.isdir(folder):
        return {}
    members = flat_members(folder)
    newest: dict[str, tuple[int, str]] = {}
    for name in listdir(folder) if members is None else members:
        match = re.fullmatch(r"(.+)\.v(\d+)\.bhmm(?:\.gz)?", name)
        if match:
            newest[match[1]] = max(newest.get(match[1], (0, "")), (int(match[2]), name))
    lengths = {}
    for gene in genes:
        _, name = newest.get(f"{gene}.ct{table or 1}", (0, None))
        if name is None:
            continue
        if members is not None:
            data = read_member(*members[name])[:8192]
        else:
            with open(path.join(folder, name), "rb") as fp:
                data = fp.read(8192)
        if data[:2] == b"\x1f\x8b":
            data = zlib.decompressobj(wbits=31).decompress(data)
        match = re.search(rb"^LENG\s+(\d+)", data, re.M)
        if match:
            lengths[gene] = int(match.group(1))
    return lengths


def main(args: Namespace):
    """Run the reporter entry point.

    Args:
    ----
        args (Namespace): Parsed command-line arguments.
    Returns:
        bool: True if the taxa was processed successfully, False otherwise.
    """

    taxa_path = args.INPUT
    taxa_id = clean_taxa(path.basename(taxa_path))

    orthoset_root = run_root(taxa_path, args.orthoset)

    _seq_db = sequences_db_path(taxa_path)
    _hits_db = hits_db_path(taxa_path, args.orthoset)
    if not path.exists(_seq_db):
        logerr(f"Sequence database not found at {_seq_db}. Please make sure Prepare has run for this taxa.")
        return False
    if not path.exists(_hits_db):
        logerr(f"Hits database not found at {_hits_db}. Please make sure Diamond and Hmmsearch have run for this taxa.")
        return False

    rocky.create_pointer(
        "rocks_nt_db",
        _seq_db,
        read_only=True,
    )

    rocky.create_pointer(
        "rocks_hits_db",
        _hits_db,
        read_only=True,
    )

    logv(f"Processing: {taxa_id}", level=0)

    num_threads = args.processes

    if getattr(args, "keep_all_mappings", False):
        logv("--keep-all-mappings only applies to reads, so it has no effect on this genome.", level=0)

    # Load gene filters (if provided).
    list_of_wanted_genes = read_gene_set(args.whitelist)
    blacklist = read_gene_set(args.blacklist)

    reporter_root = path.join(orthoset_root, "reporter")
    aa_out_path = path.join(reporter_root, "aa")
    nt_out_path = path.join(reporter_root, "nt")

    if args.keep_output:
        ensure_available(reporter_root)
    else:
        clear_seal(reporter_root)

    if not args.keep_output:
        if path.exists(aa_out_path):
            rmtree(aa_out_path)
        if path.exists(nt_out_path):
            rmtree(nt_out_path)

    makedirs(aa_out_path, exist_ok=True)
    makedirs(nt_out_path, exist_ok=True)

    log_step("Initialized databases.", "Grabbing reciprocal Hmmer hits.", lap=True, elapsed=True)

    top_refs = get_toprefs(rocky.get_rock("rocks_hits_db"), args.verbose)
    if top_refs is None:
        rocky.close_pointer("rocks_nt_db")
        rocky.close_pointer("rocks_hits_db")
        return False

    transcripts_mapped_to = get_hmmresults(
        rocky.get_rock("rocks_hits_db"),
        list_of_wanted_genes,
        blacklist,
        args.verbose,
    )
    if transcripts_mapped_to:
        transcripts_mapped_to.sort(key=lambda item: item[0])

    log_step("Got hits.", "Grabbing reference data.", lap=True, elapsed=True)

    target_taxon = get_gene_variants(rocky.get_rock("rocks_hits_db"), args.verbose)
    if target_taxon is None:
        rocky.close_pointer("rocks_nt_db")
        rocky.close_pointer("rocks_hits_db")
        return False

    parent_lens = _load_parent_lens(rocky.get_rock("rocks_nt_db"))

    coords_path = path.join(orthoset_root, "coords")
    if path.exists(coords_path):
        rmtree(coords_path)

    makedirs(coords_path, exist_ok=True)

    log_dir = path.join(orthoset_root, "logs")
    makedirs(log_dir, exist_ok=True)

    log_step("Got reference data.", "Writing sequences.", lap=True, elapsed=True)

    arguments = []

    reporter = Reporter(
        taxa_id,
        args.verbose,
        args.min_bp,
        args.debug,
        args.table,
        parent_lens,
        skip_merge=args.skip_merge,
    )

    # Per-gene hit preparation. One job list either way; the pool forks after
    # it exists so workers inherit it and the dispatch carries only an index.
    # The manager queue this replaces pushed every gene's hits in and every
    # prepared result back out through a broker process.
    for gene, transcript_hits in transcripts_mapped_to:
        if transcript_hits:
            arguments.append((gene, transcript_hits))

    if num_threads > 1:
        global _PREP_JOBS, _PREP_REPORTER
        _PREP_JOBS = arguments
        _PREP_REPORTER = reporter
        try:
            with get_context("fork").Pool(num_threads) as pool:
                prepared = list(
                    pool.imap(_prepare_job, range(len(arguments)), chunksize=1)
                )
        finally:
            _PREP_JOBS = None
            _PREP_REPORTER = None
    else:
        prepared = [reporter.prepare_gene_hits(*i) for i in arguments]

    prepared.sort(key=lambda item: item[0])

    log_step("Done preparing hits.", "Reclustering hits.", lap=True, elapsed=True)

    gene_to_hits = defaultdict(list)
    global_change_log = []
    for (
        gene,
        before_merge_count,
        hits,
        _merge_log,
        _repeats_removed,
        change_log,
    ) in prepared:
        if not hits:
            continue
        gene_to_hits[gene].extend(hits)
        global_change_log.extend(change_log)

    all_hits = []
    for gene in sorted(gene_to_hits.keys()):
        all_hits.extend(gene_to_hits[gene])

    if not args.skip_recluster:
        # Recluster and merge to resolve overlapping/duplicate hits.
        if args.debug:
            dump_recluster_tsv(all_hits, path.join(log_dir, "recluster_pre.csv"))

        cluster_meta_by_id = {} if args.debug else None
        decision_trace_sink = [] if args.debug >= 2 else None
        cluster_summary_sink = [] if args.debug >= 2 else None
        flank_debug_sink = [] if args.debug else None
        hit_genes = {h.gene for h in all_hits}
        model_lengths = load_model_lengths(orthoset_root, hit_genes, args.table)
        if len(model_lengths) < len(hit_genes):
            print(
                f"WARNING: no cached profile for {len(hit_genes) - len(model_lengths)} of {len(hit_genes)} genes; "
                "without its length, a gene's tandem copies are separated less reliably. Rerun from hmmsearch to rebuild them."
            )
        all_hits = cluster_correct_hits(
            all_hits,
            taxa_id,
            cluster_gap_bp=1500,
            model_len_by_gene=model_lengths,
            change_log=global_change_log,
            cluster_meta_by_id=cluster_meta_by_id,
            decision_trace_sink=decision_trace_sink,
            cluster_summary_sink=cluster_summary_sink,
            flank_debug_sink=flank_debug_sink,
        )

        if args.debug:
            dump_recluster_tsv(
                all_hits,
                path.join(log_dir, "recluster_post.csv"),
                cluster_meta_by_id=cluster_meta_by_id,
            )
            dump_flank_debug_tsv(
                flank_debug_sink,
                path.join(log_dir, "recluster_flank_debug.tsv"),
            )
        if args.debug >= 2:
            dump_cluster_decisions_tsv(
                decision_trace_sink,
                path.join(log_dir, "cluster_decisions.tsv"),
            )
            dump_cluster_summary_tsv(
                cluster_summary_sink,
                path.join(log_dir, "cluster_summary.tsv"),
            )

        log_step("Recluster gene reassignment done.", "Per-gene merge.", lap=True, elapsed=True)

        gene_to_hits = defaultdict(list)
        for hit in all_hits:
            gene_to_hits[hit.gene].append(hit)

        for gene in sorted(gene_to_hits.keys()):
            hits = gene_to_hits[gene]
            before = len(hits)
            hits = collapse_duplicate_nodes(
                hits, taxa_id, change_log=global_change_log, stage="recluster",
            )
            log_count_change(
                global_change_log, gene, "collapse duplicate nodes", before, len(hits)
            )
            if not args.skip_merge:
                before = len(hits)
                hits, _ = merge_hits(hits, parent_lens, taxa_id)
                log_count_change(
                    global_change_log, gene, "merge_hits after recluster", before, len(hits)
                )
            translate_sequences(hits, args.table)
            for hit in hits:
                hit.coords = [(hit.chomp_start, hit.chomp_end)]
            gene_to_hits[gene] = hits

        all_hits = []
        for gene in sorted(gene_to_hits.keys()):
            all_hits.extend(gene_to_hits[gene])

        log_step("Per-gene merge done.", "Filtering multi-gene overlaps.", lap=True, elapsed=True)
    # Filter multi-gene overlaps on the same parent/strand/node.
    # Bulk per-hit dumps and the in-filter trace gate behind verbose debug;
    # they double the log size with detail rarely needed for casual runs.
    if args.debug >= 2:
        dump_hits_tsv(all_hits, path.join(log_dir, "hits_pre_multi_overlap.csv"))
    if not args.disable_multi_overlap_filter:
        before = len(all_hits)
        multi_overlap_log = [] if args.debug >= 2 else None
        all_hits = filter_multi_overlaps(all_hits, debug_log=multi_overlap_log)
        log_count_change(
            global_change_log, "ALL", "multi overlap filter", before, len(all_hits)
        )
        if multi_overlap_log:
            log_path = path.join(log_dir, "multi_overlap.log")
            with open(log_path, "w") as fp:
                fp.write("\n".join(multi_overlap_log))
    if args.debug >= 2:
        dump_hits_tsv(all_hits, path.join(log_dir, "hits_post_multi_overlap.csv"))

    log_step("Multi-gene overlap filter done.", "Joining stop-split hits.", lap=True, elapsed=True)

    # Fuse same-gene, same-frame fragments split apart by bathsearch's
    # stop-codon boundaries, bridging gaps < STOP_JOIN_MAX_GAP with the true
    # intervening scaffold bases. Runs once gene labels are final (post
    # recluster/multi-overlap) and before node renaming/GFF construction so a
    # fused hit becomes one spanning exon and one aa/nt record.
    # Only parents with a >=2-hit (gene,parent,strand,frame) group can be fused
    # by join_stop_split_hits; singleton groups and None-coord hits short-
    # circuit there without ever slicing parent_seqs. Load exactly those parents
    # so we don't decompress scaffolds the fuser will never touch. Uses the same
    # key as the fuser (_stop_join_group_key) so the two can't drift.
    _join_group_counts: dict[tuple, int] = defaultdict(int)
    for h in all_hits:
        if h.chomp_start is None or h.chomp_end is None or h.parent is None:
            continue
        _join_group_counts[_stop_join_group_key(h)] += 1
    needed_parents = {key[1] for key, count in _join_group_counts.items() if count >= 2}
    parent_seqs = _load_parent_seqs(rocky.get_rock("rocks_nt_db"), needed_parents)
    if parent_seqs:
        before = len(all_hits)
        all_hits = join_stop_split_hits(
            all_hits,
            parent_seqs,
            parent_lens,
            taxa_id,
            args.table,
            change_log=global_change_log,
        )
        log_count_change(
            global_change_log, "ALL", "stop_join", before, len(all_hits)
        )

    log_step("Stop-split join done.", "Finalizing nodes and headers.", lap=True, elapsed=True)

    before_nodes = {id(hit): hit.node for hit in all_hits}
    make_nodes_globally_unique(all_hits, taxa_id)
    renamed = sum(1 for hit in all_hits if before_nodes.get(id(hit)) != hit.node)
    if renamed:
        global_change_log.append(
            f"ALL: make_nodes_globally_unique renamed {renamed} nodes"
        )
    all_hits.sort(key=global_genomic_position_sort_key)

    gene_to_hits = defaultdict(list)
    for hit in all_hits:
        gene_to_hits[hit.gene].append(hit)

    gene_to_hits, norm_to_raw_genes = merge_gene_subgroups(gene_to_hits, taxa_id)

    for hits in gene_to_hits.values():
        hits.sort(key=global_genomic_position_sort_key)

    log_step("Reclustering done.", "Writing coord data.", lap=True, elapsed=True)

    final_count = 0
    parent_gff_output = defaultdict(list)
    end_bp = {}
    gff_output = ["##gff-version 3"]
    original_coords = {}
    input_tags = {}
    n_data = {}
    gff_score_by_key = {}
    _nt_db = rocky.get_rock("rocks_nt_db")
    raw_data = _nt_db.get_bytes("getall:original_coords")
    raw_n_data = _nt_db.get_bytes("getall:n_coords")
    raw_tags = _nt_db.get_bytes("getall:input_tags")

    if raw_data:
        original_coords = decode_coords(
            raw_data, dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )
    if raw_tags:
        input_tags = decode_db(
            raw_tags, dict[str, tuple[bool, bool, bool]],
            "getall:input_tags", "Prepare",
        ) or {}
    if raw_n_data:
        n_data = decode_coords(
            raw_n_data, dict[str, tuple[int, int]],
            "getall:n_coords",
        )

    aa_output = defaultdict(list)
    nt_output = defaultdict(list)
    MAX_REFS_GLOBAL = 300
    for gene, hits in gene_to_hits.items():
        if not hits:
            continue

        # Collect core sequences and reference data from all subgroups
        # that were merged into this (possibly normalized) gene name.
        raw_genes = sorted(norm_to_raw_genes.get(gene, {gene}))
        core_sequences = None
        merged_target_taxon = set()
        merged_top_refs = []
        per_group_cap = max(1, MAX_REFS_GLOBAL // len(raw_genes))
        orthoset_rock = rocky.get_rock("rocks_orthoset_db")
        # Diamond's reference groups (<gene>_group<k>) have no core sequences of
        # their own; the gene they were cut from, or the base gene, stands in.
        candidates = list(dict.fromkeys(
            raw_genes + [re.sub(r"_group\d+$", "", g) for g in raw_genes] + [gene]
        ))
        core_genes = [g for g in candidates if orthoset_rock.get_bytes(f"getcore:{g}") is not None]
        for core_gene in core_genes or raw_genes:
            core_sequences = get_core_sequences(core_gene, orthoset_rock, args.verbose)
            if core_sequences:
                break
        for raw_gene in raw_genes:
            merged_target_taxon.update(target_taxon.get(raw_gene, []))
            raw_refs = top_refs.get(raw_gene, [])
            merged_top_refs.extend(raw_refs[:per_group_cap])

        if core_sequences is None:
            raise ValueError(f"Missing or corrupt reference sequences for gene {gene!r}")

        gff_merge_result = []
        gene_nodes = []
        for hit in hits:
            mh = get_merge_header(hit)
            gff_merge_result.append((hit.parent, mh, hit.coords, hit.strand, hit.frame))
            gene_nodes.extend(get_raw_nodes(hit))
            key = (hit.gene, mh, str(hit.frame))
            gff_score_by_key[key] = max(gff_score_by_key.get(key, float("-inf")), hit.score)

        aa_core_sequences = []
        aa_out = []
        nt_out = []
        if should_emit_gene(gene, list_of_wanted_genes, blacklist):
            aa_out, nt_out = print_unmerged_sequences(hits)
            if aa_out:
                aa_core_sequences = print_core_sequences(
                    gene,
                    core_sequences,
                    merged_target_taxon,
                    merged_top_refs,
                )

        if original_coords and not is_blacklisted(gene, list_of_wanted_genes, blacklist):
            for node in gene_nodes:
                tup = original_coords.get(str(node), None)
                if tup:
                    parent, chomp_start, chomp_end, input_len, chomp_len = tup
                    if parent not in end_bp:
                        end_bp[parent] = input_len

            for parent, node, coords, strand, frame in gff_merge_result:
                nlen = 0
                for nid in node_to_ids(node):
                    n_start, n_end = n_data.get(str(nid), (0, 0))
                    nlen = max(nlen, n_end - n_start)
                tags = input_tags.get(parent, [None, None, None])
                note = [str(frame)]
                if any(tags):
                    if tags[0]:
                        note.append("Chromosome")
                    if tags[1]:
                        note.append("Mitochondrial")
                    if tags[2]:
                        note.append("Plasmid")
                note_str = ",".join(note)
                # column 6: the record's best hit score (clustering reads it for walls)
                sc = gff_score_by_key.get((gene, node, str(frame)))
                score_col = f"{sc:.1f}" if sc is not None and sc != float("-inf") else "."

                if len(coords) > 1:
                    for i, (act_start, act_end) in enumerate(coords, 1):
                        let = get_column_letter(i)
                        parent_gff_output[parent].append(
                            (
                                act_start,
                                act_end,
                                f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t{score_col}\t{strand}\t.\tName={node} Exon {let};Parent={gene};Note={note_str};LargsetNlen={nlen};",
                            )
                        )
                else:
                    act_start, act_end = coords[0]
                    parent_gff_output[parent].append(
                        (
                            act_start,
                            act_end,
                            f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t{score_col}\t{strand}\t.\tName={node};Parent={gene};Note={note_str};LargsetNlen={nlen};",
                        )
                    )

        final_count += len(aa_out)
        aa_output[gene] = aa_core_sequences + aa_out
        nt_output[gene] = nt_out

    removed_gff_tuples = set()  # To store (gene, node, frame)

    def extract_gff_info(line):
        """Parses Name (node), Parent (gene), and Note (frame) from GFF attributes.

        Args:
        ----
            line (Any): Value for line.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        name = _GFF_NAME_RE.search(line)  # regex ignores " Exon A" if present
        parent = _GFF_PARENT_RE.search(line)
        note = _GFF_NOTE_RE.search(line)

        node_val = name.group(1) if name else "Unknown"
        gene_val = parent.group(1) if parent else "Unknown"
        # Frame is the first part of the Note string
        frame_val = note.group(1).split(",")[0] if note else "0"

        return (gene_val, node_val, frame_val)

    _gff_fail_path = path.join(log_dir, "reporter_gff_fails.gff") if args.debug >= 2 else os.devnull
    with open(_gff_fail_path, "w") as log_fp:
        for parent, rows in parent_gff_output.items():
            if parent in end_bp:
                end = end_bp[parent]
                gff_output.append(f"##sequence-region {parent} 1 {end}")

            rows.sort(key=lambda x: (x[0]))

            filtered_rows = []
            if rows:
                if args.disable_gff_overlap_filter:
                    filtered_rows = [row[2] for row in rows]
                else:
                    curr_start, curr_end, curr_line = rows[0]

                    for i in range(1, len(rows)):
                        next_start, next_end, next_line = rows[i]

                        # Check for overlap
                        overlap_len = min(curr_end, next_end) - max(
                            curr_start, next_start
                        )
                        min_len = min(curr_end - curr_start, next_end - next_start)
                        overlap_ratio = (overlap_len / min_len) if min_len > 0 else 0
                        if next_start < curr_end and overlap_ratio >= 0.40:
                            # Keep the higher score (tie-break on length).
                            curr_info = extract_gff_info(curr_line)
                            next_info = extract_gff_info(next_line)

                            curr_score = gff_score_by_key.get(curr_info, float("-inf"))
                            next_score = gff_score_by_key.get(next_info, float("-inf"))
                            if (next_score, next_end - next_start) > (
                                curr_score,
                                curr_end - curr_start,
                            ):
                                log_fp.write(
                                    curr_line
                                    + f"\tKickedBy={extract_gff_info(next_line)}\n"
                                )
                                removed_gff_tuples.add(extract_gff_info(curr_line))
                                global_change_log.append(
                                    f"  GFF overlap: kicked {curr_info[0]} node={curr_info[1]} frame={curr_info[2]} score={curr_score}"
                                    f" ({curr_start}-{curr_end})"
                                    f" -- beaten by node={next_info[1]} frame={next_info[2]} score={next_score}"
                                    f" ({next_start}-{next_end})"
                                    f" overlap={overlap_ratio:.0%}"
                                )
                                curr_start, curr_end, curr_line = (
                                    next_start,
                                    next_end,
                                    next_line,
                                )
                            else:
                                log_fp.write(
                                    next_line
                                    + f"\tKickedBy={extract_gff_info(curr_line)}\n"
                                )
                                removed_gff_tuples.add(extract_gff_info(next_line))
                                global_change_log.append(
                                    f"  GFF overlap: kicked {next_info[0]} node={next_info[1]} frame={next_info[2]} score={next_score}"
                                    f" ({next_start}-{next_end})"
                                    f" -- beaten by node={curr_info[1]} frame={curr_info[2]} score={curr_score}"
                                    f" ({curr_start}-{curr_end})"
                                    f" overlap={overlap_ratio:.0%}"
                                )
                        else:
                            filtered_rows.append(curr_line)
                            curr_start, curr_end, curr_line = (
                                next_start,
                                next_end,
                                next_line,
                            )

                    filtered_rows.append(curr_line)

            gff_output.extend(filtered_rows)

    if removed_gff_tuples:
        global_change_log.append(
            f"ALL: gff overlap filter removed {len(removed_gff_tuples)} entries total"
        )

    # nothing is dropped past this point: node suffixes are rebased to count
    # the exons written
    final_ids = emitted_node_ids(gff_output)
    if final_ids:
        gff_output = [
            _GFF_NAME_RE.sub(lambda m: "Name=" + rename_node(m.group(1), final_ids), line, count=1)
            for line in gff_output
        ]
        global_change_log.append(f"ALL: rebased {len(final_ids)} node suffixes")

    def final_header(header):
        parts = header.split("|")
        parts[3] = rename_node(parts[3], final_ids)
        return "|".join(parts)

    for gene in aa_output:
        aa_output_path = path.join(aa_out_path, gene + ".aa.fa")

        filtered_aa_out = []
        for header, seq in aa_output[gene]:
            if not header.endswith("."):

                parts = header.split("|")
                hit_gene = parts[0]
                node = parts[3]
                frame = parts[4]

                if (hit_gene, node, frame) in removed_gff_tuples:
                    continue
                header = final_header(header)

            filtered_aa_out.append((header, seq))

        log_count_change(
            global_change_log,
            gene,
            "gff removal (aa)",
            len(aa_output[gene]),
            len(filtered_aa_out),
        )

        if has_non_refrence_entry(filtered_aa_out):
            write_fasta(aa_output_path, filtered_aa_out, args.compress)

            filtered_nt_out = []
            for header, seq in nt_output[gene]:
                parts = header.split("|")
                hit_gene = parts[0]
                node = parts[3]
                frame = parts[4]

                if (hit_gene, node, frame) in removed_gff_tuples:
                    continue

                filtered_nt_out.append((final_header(header), seq))

            log_count_change(
                global_change_log,
                gene,
                "gff removal (nt)",
                len(nt_output[gene]),
                len(filtered_nt_out),
            )

            nt_output_path = path.join(nt_out_path, gene + ".nt.fa")
            write_fasta(nt_output_path, filtered_nt_out, args.compress)

    # Debug logs. reporter.log is the main change log (always when debug).
    if args.debug:
        log_text = _format_change_log(global_change_log) if global_change_log else "No changes recorded."
        with open(path.join(log_dir, "reporter.log"), "w") as fp:
            fp.write(log_text)

    if gff_output:
        with open(path.join(coords_path, args.orthoset + "_coords.gff"), "w") as fp:
            fp.write("\n".join(gff_output))

    log_step("Done!", f"Found {final_count} sequences.", lap=True, elapsed=True)

    rocky.close_pointer("rocks_nt_db")
    rocky.close_pointer("rocks_hits_db")

    seal_flat(path.join(orthoset_root, "hmmsearch"))

    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Reporter"
    raise Exception(
        msg,
    )
