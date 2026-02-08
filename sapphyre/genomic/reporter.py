from argparse import Namespace
import bisect
from collections import Counter, defaultdict, namedtuple
from decimal import Decimal
from itertools import combinations, groupby, product
from multiprocessing import Manager
from multiprocessing.pool import Pool
from operator import itemgetter
from os import makedirs, path, system
import re
from shutil import rmtree
import subprocess
import csv
from tempfile import NamedTemporaryFile

from msgspec import json
from ..utils.common import has_non_refrence_entry
from wrap_rocks import RocksDB
from xxhash import xxh3_64
from sapphyre_tools import (
    find_index_pair,
    get_overlap
)
from ..utils.directional_cluster import determine_direction, node_to_ids
from .. import rocky
from ..utils.hmmsearch_utils import HmmHit
from ..utils.diamond_utils import ReporterHit
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import get_temp_dir, printv
from ..utils.reporter_utils import *
from ..utils.parsers import parse_fasta, write_fasta
from Bio.Seq import Seq
from parasail import blosum62, sw_trace_scan_profile_16, profile_create_16
from openpyxl.utils.cell import get_column_letter # Borrow the get col letter function from excel

# Extend hit with new functions
class Hit(HmmHit):#, frozen=True):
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
    children: list = []
    raw_children: list = []

class MapHit(ReporterHit):
    """Reporter hit wrapper for map/mapreads modes.

    Attributes:
    ----
        header (str): Output header string.
        base_header (str): Original header prior to merging.
        aa_sequence (str): Translated amino-acid sequence.
    """
    header: str = None
    base_header: str = None
    aa_sequence: str = None

def get_merge_header(hit):
    """Build a merged node header from a hit and its children.

    Args:
    ----
        hit (Hit): Hit with potential children to merge.
    Returns:
        str: Merged header node string.
    """
    nodes = [hit.node] + hit.children
    nodes = dedupe_preserve_order(nodes)
    nodes.sort(key= lambda x: x if type(x) is int else int(x.split("_")[0]))
    return "&&".join(map(str, nodes))

def dump_hits_tsv(hits, out_fp):
    """Write a compact TSV dump of hits for debugging.

    Args:
    ----
        hits (list[Hit]): Hits to dump.
        out_fp (str): Output file path.
    Returns:
        None
    """
    with open(out_fp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["node","gene","frame","score","evalue","parent","strand","chomp_start","chomp_end","qstart","qend","query"])
        for h in hits:
            if h is None:
                continue
            w.writerow([
                h.node, h.gene, h.frame, h.score, h.evalue,
                h.parent, h.strand, h.chomp_start, h.chomp_end,
                getattr(h, "qstart", None), getattr(h, "qend", None),
                getattr(h, "query", None),
            ])

def dump_recluster_tsv(
    hits: list[Hit],
    out_fp: str,
    cluster_meta_by_id: dict[int, dict] | None = None,
) -> None:
    """Write a TSV dump of hits with recluster metadata.

    Args:
    ----
        hits (list[Hit]): Hits to dump.
        out_fp (str): Output file path.
        cluster_meta_by_id (dict[int, dict] | None): Optional cluster metadata.
    Returns:
        None
    """
    cluster_meta_by_id = cluster_meta_by_id or {}
    with open(out_fp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "node","raw_node","parent","strand","frame",
            "chomp_start","chomp_end","qstart","qend",
            "hmm_start","hmm_end",
            "score","evalue","query","gene","normalized_gene",
            "cluster_id","cluster_uid","cluster_winning_norm","cluster_winning_gene",
        ])
        sorted_hits = sorted(
            (h for h in hits if h is not None),
            key=lambda h: (
                str(h.parent),
                h.chomp_start if h.chomp_start is not None else float("inf"),
                node_sort_key(h.node),
            ),
        )
        for h in sorted_hits:
            meta = cluster_meta_by_id.get(id(h), {})
            w.writerow([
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
            ])


def get_hmmresults(
    rocks_hits_db: RocksDB,
    list_of_wanted_genes: list,
    blacklist: set,
    verbose,
    is_map_or_mapreads,
) -> dict[str, list[Hit]]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
        list_of_wanted_genes (set): Set of genes to filter by
        blacklist (set): Set of genes to exclude
        verbose (int): Verbosity level
        is_map_or_mapreads (bool): Whether the hits are from map or mapreads mode
    Returns:
        dict[str, list[Hit]]: Dictionary of gene to corresponding hits
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        printv("ERROR: No genes found in hits database", verbose, 0)
        printv("Please make sure Hmmsearch completed successfully", verbose, 0)
        return None
    genes_to_process = present_genes.split(",")

    if list_of_wanted_genes:
        genes_to_process = [gene for gene in genes_to_process if gene in list_of_wanted_genes]
    if blacklist:
        genes_to_process = [gene for gene in genes_to_process if gene not in blacklist]

    gene_based_results = []
    for gene in genes_to_process:
        if is_map_or_mapreads:
            gene_result = rocks_hits_db.get_bytes(f"gethits:{gene}")
        else:
            gene_result = rocks_hits_db.get_bytes(f"gethmmhits:{gene}")
        if not gene_result:
            printv(
                f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue",
                0,
            )
            continue
        gene_based_results.append((gene, gene_result))

    return gene_based_results


def merge_hits(hits: list[Hit], minimum_bp_overlap = 1) -> tuple[list[Hit], list[str]]:
    """Iteratively merge overlapping hits on the same parent/strand.

    Args:
    ----
        hits (list[Hit]): Candidate hits to merge.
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

                for i, j in combinations(indices, 2):
                    hit_a = hits[i]
                    hit_b = hits[j]
                    if hit_a is None or hit_b is None:
                        continue

                    if get_overlap(hit_a.chomp_start, hit_a.chomp_end, hit_b.chomp_start, hit_b.chomp_end, minimum_bp_overlap) is None:
                        continue

                    if not any(abs(b - a) <= 1 for a, b in product([hit_a.raw_node] + hit_a.raw_children, [hit_b.raw_node] + hit_b.raw_children)):
                        continue

                    if abs(hit_a.chomp_start - hit_b.chomp_start) % 3 != 0:
                        continue # different frame same seq

                    if hit_a.strand == "-":
                        gaps_a_start = max(hit_b.chomp_end - hit_a.chomp_end, 0)
                        gaps_b_start = max(hit_a.chomp_end - hit_b.chomp_end, 0)
                    else:
                        gaps_a_start = max(hit_a.chomp_start - hit_b.chomp_start, 0)
                        gaps_b_start = max(hit_b.chomp_start - hit_a.chomp_start, 0)

                    # Build a simple overlap-aware merge by padding gaps.
                    a_align_seq = ("-" * gaps_a_start) + hit_a.seq
                    b_align_seq = "-" * gaps_b_start + hit_b.seq

                    alignment_length = max(len(b_align_seq),len(a_align_seq))
                    a_align_seq += "-" * (alignment_length - len(a_align_seq))
                    b_align_seq += "-" * (alignment_length - len(b_align_seq))


                    merged_seq = "".join([a_align_seq[i] if a_align_seq[i] != "-" else b_align_seq[i] for i in range(len(a_align_seq))])

                    # if hit_a.raw_node == hit_b.raw_node: TODO Investigate this as
                    #     log.append("WARNING: {} and {} same base node merge".format(hit_a.node, hit_b.node))

                    if hit_a.evalue != 0 and hit_b.evalue != 0:
                        hit_a.evalue = min(hit_a.evalue, hit_b.evalue)
                        hit_a.query = min((hit_a.query, hit_a.evalue), (hit_b.query, hit_b.evalue), key = lambda x: x[1])[0]
                    elif hit_a.evalue == 0:
                        hit_a.evalue = hit_b.evalue
                        hit_a.query = hit_b.query
                    hit_a.score = max(hit_a.score, hit_b.score)

                    hit_a.children.append(hit_b.node)
                    hit_a.raw_children.append(hit_b.raw_node)

                    hit_a.children.extend(hit_b.children)
                    hit_a.raw_children.extend(hit_b.raw_children)

                    hit_a.seq = merged_seq

                    # Update coords to span the merged region.
                    hit_a.chomp_start = min(hit_a.chomp_start, hit_b.chomp_start)
                    hit_a.chomp_end = max(hit_a.chomp_end, hit_b.chomp_end)

                    hits[j] = None
                    merge_occured = True
                    indices.remove(j)
                groups_sorted[parent][strand] = indices

    hits = [i for i in hits if i is not None]
    log = ["Merges for: "+hits[0].gene] + [get_merge_header(hit) for hit in hits if hit.children]

    return hits, log


def normalize_gene_name(gene: str) -> str:
    """Normalize a gene name by stripping iteration and group suffixes.

    Args:
    ----
        gene (str): Raw gene name.
    Returns:
        str: Normalized gene name.
    """
    gene = re.sub(r"^iteration\d+_", "", gene)
    return re.sub(r"(_group\d+)+$", "", gene)


def get_iteration_index(gene: str) -> int | None:
    """Return the iteration index for iteration-prefixed gene names.

    Args:
    ----
        gene (str): Gene name with optional iteration prefix.
    Returns:
        int | None: Parsed iteration index.
    """
    match = re.match(r"^iteration(\d+)_", gene or "")
    if not match:
        return None
    try:
        return int(match.group(1))
    except Exception:
        return None


def pick_canonical_gene_name(genes: set[str], normalized: str) -> str:
    """Pick the canonical gene name from a set, preferring non-iteration names.

    Args:
    ----
        genes (set[str]): Candidate gene names.
        normalized (str): Preferred normalized name if present.
    Returns:
        str: Canonical gene name.
    """
    if normalized in genes:
        return normalized

    def sort_key(gene: str) -> tuple[int, int, str]:
        iteration = get_iteration_index(gene)
        # Prefer non-iteration names, then lowest iteration, then lexicographic.
        return (0 if iteration is None else 1, iteration if iteration is not None else 0, gene)

    return sorted(genes, key=sort_key)[0]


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


def hit_quality_key(hit: Hit) -> tuple[float, float, int]:
    """Sort key for hit quality (score, evalue, length).

    Args:
    ----
        hit (Hit): Hit to evaluate.
    Returns:
        tuple[float, float, int]: Comparable quality key.
    """
    return (hit.score, -get_hit_evalue(hit), get_hit_length(hit))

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
    except Exception:
        return (0, str(node))


def read_gene_set(file_path: str | None) -> set[str]:
    """Load a newline-delimited gene set file.

    Args:
    ----
        file_path (str | None): File path to load.
    Returns:
        set[str]: Parsed gene names.
    """
    if not file_path:
        return set()
    with open(file_path) as fp:
        return {line for line in fp.read().splitlines() if line}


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
    except Exception:
        return 0


def log_count_change(log: list[str], gene: str, stage: str, before: int, after: int, extra: str | None = None) -> None:
    """Append a count-change entry to the log.

    Args:
    ----
        log (list[str]): Output log list.
        gene (str): Gene name or grouping label.
        stage (str): Stage label.
        before (int): Count before change.
        after (int): Count after change.
        extra (str | None): Optional trailing info.
    Returns:
        None
    """
    if before == after and not extra:
        return
    removed = before - after
    note = f" ({removed} removed)" if removed else ""
    trailer = f" {extra}" if extra else ""
    log.append(f"{gene}: {stage}: {before} -> {after}{note}{trailer}")


def update_hit_frame_and_header(hits: list[Hit], header_template: str, taxa_id: str) -> None:
    """Update frame values and header strings based on chomped start.

    Args:
    ----
        hits (list[Hit]): Hits to update.
        header_template (str): Header format string.
        taxa_id (str): Taxon id for headers.
    Returns:
        None
    """
    for hit in hits:
        if hit.chomp_start is None:
            continue
        if hit.frame > 0:
            hit.frame = ((hit.chomp_start - 1) % 3) + 1
        else:
            hit.frame = -3 + ((hit.chomp_start - 1) % 3)
        hit.header = header_template.format(hit.gene, hit.query, taxa_id, get_merge_header(hit), hit.frame, 1)


def filter_multi_overlaps(
    hits: list[Hit],
    minimum_bp_overlap: int = 1,
    debug_log: list[str] | None = None,
) -> list[Hit]:
    """Filter overlaps across genes on the same parent/strand/base node.

    Args:
    ----
        hits (list[Hit]): Candidate hits to filter.
        minimum_bp_overlap (int): Minimum overlap for comparison.
        debug_log (list[str] | None): Optional debug log sink.
    Returns:
        list[Hit]: Filtered hits.
    """
    # For a given parent/strand/node, keep only the best hit among overlapping genes.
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
        group_hits.sort(key=hit_stable_sort_key)
        kicked = set()
        for i in range(len(group_hits) - 1):
            if i in kicked:
                continue
            hit_a = group_hits[i]
            for j in range(i + 1, len(group_hits)):
                if j in kicked:
                    continue
                hit_b = group_hits[j]
                if hit_a.gene == hit_b.gene:
                    continue
                overlap = get_overlap(
                    hit_a.chomp_start,
                    hit_a.chomp_end,
                    hit_b.chomp_start,
                    hit_b.chomp_end,
                    minimum_bp_overlap,
                )
                if overlap is None:
                    if hit_b.chomp_start > hit_a.chomp_end:
                        break
                    continue
                overlap_bp = max(overlap[1] - overlap[0], 0)
                score_diff = abs((hit_a.score or 0) - (hit_b.score or 0))
                best = max((hit_a, hit_b), key=hit_quality_tiebreak_key)
                if best is hit_a:
                    kicked.add(j)
                    if debug_log is not None:
                        debug_log.append(
                            f"multi_overlap_kick\toverlap_bp={overlap_bp}\tscore_diff={score_diff}\t"
                            f"keep={hit_a.node}|{hit_a.gene}|{hit_a.parent}|{hit_a.chomp_start}-{hit_a.chomp_end}|{hit_a.score}|{hit_a.evalue}\t"
                            f"drop={hit_b.node}|{hit_b.gene}|{hit_b.parent}|{hit_b.chomp_start}-{hit_b.chomp_end}|{hit_b.score}|{hit_b.evalue}"
                        )
                else:
                    kicked.add(i)
                    hit_a = hit_b
                    if debug_log is not None:
                        debug_log.append(
                            f"multi_overlap_kick\toverlap_bp={overlap_bp}\tscore_diff={score_diff}\t"
                            f"keep={hit_b.node}|{hit_b.gene}|{hit_b.parent}|{hit_b.chomp_start}-{hit_b.chomp_end}|{hit_b.score}|{hit_b.evalue}\t"
                            f"drop={hit_a.node}|{hit_a.gene}|{hit_a.parent}|{hit_a.chomp_start}-{hit_a.chomp_end}|{hit_a.score}|{hit_a.evalue}"
                        )
        survivors.extend([hit for i, hit in enumerate(group_hits) if i not in kicked])
    survivors.extend(passthrough)
    return survivors


def cluster_correct_hits(
    hits: list[Hit],
    cluster_max_distance: int = 100,
    cluster_gap_bp: int | None = None,
    change_log: list[str] | None = None,
    cluster_meta_by_id: dict[int, dict] | None = None,
) -> list[Hit]:
    """Cluster hits by proximity and reconcile gene labels within clusters.

    Args:
    ----
        hits (list[Hit]): Hits to recluster.
        cluster_max_distance (int): Max node distance for clusters.
        cluster_gap_bp (int | None): Max bp gap to allow in clusters.
        change_log (list[str] | None): Optional change log sink.
        cluster_meta_by_id (dict[int, dict] | None): Optional cluster metadata output.
    Returns:
        list[Hit]: Updated hits.
    """
    # Cluster hits by proximity and direction, then reconcile gene labels within clusters.
    if not hits:
        return hits

    hits = sorted(hits, key=hit_stable_sort_key)

    hit_to_genes = defaultdict(set)
    for hit in hits:
        hit_to_genes[f"{hit.node}|{hit.parent}"].add(normalize_gene_name(hit.gene))

    hits_by_node = defaultdict(list)
    raw_node_to_hits = defaultdict(list)
    wall_positions = defaultdict(lambda: {"+": [], "-": []})
    for hit in hits:
        hits_by_node[get_primary_node_int(hit)].append(hit)
        for node in get_raw_nodes(hit):
            raw_node_to_hits[node].append(hit)
        if hit.chomp_start is not None:
            wall_positions[hit.parent][hit.strand].append(hit.chomp_start)

    for parent in wall_positions:
        for strand in wall_positions[parent]:
            wall_positions[parent][strand].sort()

    # Collapse to per-node best hits before clustering.
    target_clusters = []
    for node_hits in hits_by_node.values():
        best_hits = {}
        for hit in node_hits:
            if hit.chomp_start is None or hit.chomp_end is None:
                continue
            key = (hit.frame, hit.gene)
            prev = best_hits.get(key)
            if prev is None or hit_quality_tiebreak_key(hit) > hit_quality_tiebreak_key(prev):
                best_hits[key] = hit
        target_clusters.extend(best_hits.values())

    target_clusters.sort(
        key=lambda hit: (
            hit.parent,
            hit.strand,
            hit.chomp_start if hit.strand == "+" else -hit.chomp_start,
            get_primary_node_int(hit),
            -hit.score,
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

    def _has_wall_between(walls, left, right) -> bool:
        if not walls:
            return False
        if left is None or right is None:
            return False
        if left >= right:
            left, right = right, left
        i = bisect.bisect_right(walls, left)
        return i < len(walls) and walls[i] < right

    gap_limit = cluster_max_distance
    if cluster_gap_bp is not None:
        gap_limit = max(cluster_max_distance, cluster_gap_bp)

    def _get_hmm_start(h: Hit) -> int | None:
        return getattr(h, "hmm_start", None)

    def _is_hmm_backtrack(
        new_hmm_start: int | None,
        cluster_hmm_max: int | None,
        threshold: int = 100,
    ) -> bool:
        """Detect if new_hmm_start represents a backtrack indicating a new gene copy.
        
        As we iterate through hits, HMM coordinates should generally INCREASE
        as we move through a gene from one end to the other.
        
        A "backtrack" occurs when HMM coords drop significantly below where we've
        progressed to (the cluster max), indicating we've jumped to a new gene 
        copy starting fresh from its beginning.
        
        Example: If we've progressed to hmm_start=300, and suddenly see hmm_start=10,
        that's a drop of 290, well above the threshold, indicating a new gene copy.
        
        NOTE: This should only be called when the new hit does NOT overlap with 
        the current cluster's genomic coordinates, to avoid false positives from
        multiple query hits to the same genomic region.
        """
        if new_hmm_start is None or cluster_hmm_max is None:
            return False
        
        # A significant drop from where we've progressed indicates a new gene copy.
        # If we've reached hmm position X and suddenly see something much lower,
        # we've likely jumped to a new gene's starting region.
        if cluster_hmm_max - new_hmm_start > threshold:
            return True
        return False

    # Track the genomic extent of the cluster for HMM backtrack detection.
    # Per-model dict avoids mixing coordinate systems across different HMM
    # models (fixes false splits when e.g. Novel vs Bitter coords are compared).
    # Global max provides a fallback for models never seen in the cluster
    # (catches distant orphan hits from unrelated gene families).
    cluster_hmm_max_by_gene = {}
    cluster_hmm_max_global = None
    cluster_genomic_min = None
    cluster_genomic_max = None

    def _reset_cluster_hmm(hmm_start, gene):
        """Return fresh (per_gene_dict, global_max) for a new cluster."""
        by_gene = {}
        if hmm_start is not None:
            by_gene[normalize_gene_name(gene)] = hmm_start
        return by_gene, hmm_start

    for hit in target_clusters:
        sign = hit.frame // abs(hit.frame)
        hit_hmm_start = _get_hmm_start(hit)
        
        if current_cluster is None:
            current_cluster = [hit]
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = "reverse" if sign == -1 else "forward"
            current_parent = hit.parent
            current_strand = hit.strand
            cluster_nodes = {get_primary_node_int(hit)}
            cluster_hmm_max_by_gene, cluster_hmm_max_global = _reset_cluster_hmm(hit_hmm_start, hit.gene)
            cluster_genomic_min = hit.chomp_start
            cluster_genomic_max = hit.chomp_end
            continue

        if hit.parent != current_parent or hit.strand != current_strand:
            clusters.append(current_cluster)
            current_cluster = [hit]
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = "reverse" if sign == -1 else "forward"
            current_parent = hit.parent
            current_strand = hit.strand
            cluster_nodes = {get_primary_node_int(hit)}
            cluster_hmm_max_by_gene, cluster_hmm_max_global = _reset_cluster_hmm(hit_hmm_start, hit.gene)
            cluster_genomic_min = hit.chomp_start
            cluster_genomic_max = hit.chomp_end
            continue

        opposite = "-" if current_strand == "+" else "+"
        walls = wall_positions.get(current_parent, {}).get(opposite, [])
        # Avoid crossing intervening opposite-strand walls.
        if _has_wall_between(walls, last_cluster_from, hit.chomp_start):
            clusters.append(current_cluster)
            current_cluster = [hit]
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = "reverse" if sign == -1 else "forward"
            cluster_nodes = {get_primary_node_int(hit)}
            cluster_hmm_max_by_gene, cluster_hmm_max_global = _reset_cluster_hmm(hit_hmm_start, hit.gene)
            cluster_genomic_min = hit.chomp_start
            cluster_genomic_max = hit.chomp_end
            continue
        
        # Check for HMM coordinate backtracking indicating a new gene copy.
        # Only check when the hit does NOT overlap with the cluster's genomic extent,
        # to avoid false positives from multiple query hits to the same genomic region.
        hit_overlaps_cluster = (
            cluster_genomic_min is not None and 
            cluster_genomic_max is not None and
            hit.chomp_start <= cluster_genomic_max and 
            hit.chomp_end >= cluster_genomic_min
        )
        # Use per-model comparison when the model has been seen in the cluster;
        # fall back to the global HMM max for models never seen (orphan hits
        # from unrelated gene families that should not be absorbed).
        hit_norm = normalize_gene_name(hit.gene)
        model_hmm_max = cluster_hmm_max_by_gene.get(hit_norm)
        backtrack_ref = model_hmm_max if model_hmm_max is not None else cluster_hmm_max_global
        if not hit_overlaps_cluster and _is_hmm_backtrack(hit_hmm_start, backtrack_ref):
            clusters.append(current_cluster)
            current_cluster = [hit]
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = "reverse" if sign == -1 else "forward"
            cluster_nodes = {get_primary_node_int(hit)}
            cluster_hmm_max_by_gene, cluster_hmm_max_global = _reset_cluster_hmm(hit_hmm_start, hit.gene)
            cluster_genomic_min = hit.chomp_start
            cluster_genomic_max = hit.chomp_end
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
        node_id = get_primary_node_int(hit)
        node_distance = min(abs(node_id - n) for n in cluster_nodes) if cluster_nodes else 0

        if ((overlap is not None or gap <= gap_limit or node_distance <= cluster_max_distance) and direction is not None):
            current_cluster.append(hit)
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = direction
            cluster_nodes.add(node_id)
            # Update HMM coordinate bounds for the cluster
            if hit_hmm_start is not None:
                norm = normalize_gene_name(hit.gene)
                cluster_hmm_max_by_gene[norm] = max(
                    cluster_hmm_max_by_gene.get(norm, hit_hmm_start),
                    hit_hmm_start,
                )
                if cluster_hmm_max_global is None:
                    cluster_hmm_max_global = hit_hmm_start
                else:
                    cluster_hmm_max_global = max(cluster_hmm_max_global, hit_hmm_start)
            # Update genomic extent for HMM backtrack detection
            if cluster_genomic_min is None:
                cluster_genomic_min = hit.chomp_start
            else:
                cluster_genomic_min = min(cluster_genomic_min, hit.chomp_start)
            if cluster_genomic_max is None:
                cluster_genomic_max = hit.chomp_end
            else:
                cluster_genomic_max = max(cluster_genomic_max, hit.chomp_end)
        else:
            clusters.append(current_cluster)
            current_cluster = [hit]
            last_cluster_from = hit.chomp_start
            last_cluster_to = hit.chomp_end
            current_direction = "reverse" if sign == -1 else "forward"
            current_parent = hit.parent
            current_strand = hit.strand
            cluster_nodes = {node_id}
            cluster_hmm_max_by_gene, cluster_hmm_max_global = _reset_cluster_hmm(hit_hmm_start, hit.gene)
            cluster_genomic_min = hit.chomp_start
            cluster_genomic_max = hit.chomp_end

    if current_cluster:
        clusters.append(current_cluster)

    keep_threshold = Decimal("0.1") ** Decimal(10)
    raw_node_meta = {} if cluster_meta_by_id is not None else None
    for cluster_id, cluster in enumerate(clusters, 1):
        if not cluster:
            continue
        score_by_norm = defaultdict(float)
        score_by_gene = defaultdict(float)
        best_by_norm_frame_node: dict[tuple[str, int, int], Hit] = {}
        for hit in cluster:
            norm = normalize_gene_name(hit.gene)
            score_by_gene[hit.gene] += hit.score
            key = (norm, hit.frame, get_primary_node_int(hit))
            prev = best_by_norm_frame_node.get(key)
            if prev is None or hit_quality_tiebreak_key(hit) > hit_quality_tiebreak_key(prev):
                best_by_norm_frame_node[key] = hit

        for (norm, _frame, _node), best_hit in best_by_norm_frame_node.items():
            score_by_norm[norm] += best_hit.score

        winning_norm = max(score_by_norm, key=score_by_norm.get)
        winning_count = sum(
            1 for (norm, _frame, _node) in best_by_norm_frame_node if norm == winning_norm
        )

        candidates = [gene for gene in score_by_gene if normalize_gene_name(gene) == winning_norm]
        winning_gene = max(candidates, key=lambda gene: (score_by_gene[gene], gene))

        winning_queries = [hit.query for hit in cluster if hit.gene == winning_gene]
        if winning_queries:
            winning_query = pick_most_common_value(winning_queries)
        else:
            winning_query = pick_most_common_value(
                [hit.query for hit in cluster if normalize_gene_name(hit.gene) == winning_norm]
            )

        if cluster_meta_by_id is not None:
            cluster_uid = f"{cluster_id}|{cluster[0].parent}|{cluster[0].strand}"
            for hit in cluster:
                cluster_meta_by_id[id(hit)] = {
                    "cluster_id": cluster_id,
                    "cluster_uid": cluster_uid,
                    "winning_norm": winning_norm,
                    "winning_gene": winning_gene,
                }
                for node in get_raw_nodes(hit):
                    raw_node_meta[(hit.parent, hit.strand, node)] = {
                        "cluster_id": cluster_id,
                        "cluster_uid": cluster_uid,
                        "winning_norm": winning_norm,
                        "winning_gene": winning_gene,
                    }

        if winning_count < 2:
            continue

        def apply_winner(target_hit: Hit) -> None:
            if target_hit.evalue is not None and target_hit.evalue <= keep_threshold:
                if (
                    winning_norm not in hit_to_genes[f"{target_hit.node}|{target_hit.parent}"]
                    and normalize_gene_name(target_hit.gene) != winning_norm
                ):
                    return
            if target_hit.gene != winning_gene:
                old_gene = target_hit.gene
                old_query = target_hit.query
                target_hit.gene = winning_gene
                target_hit.query = winning_query
                if change_log is not None:
                    change_log.append(
                        f"cluster_correct_hits: {target_hit.node} {old_gene}->{winning_gene} ({old_query}->{winning_query})"
                    )

        for hit in cluster:
            apply_winner(hit)
            for node in get_raw_nodes(hit):
                for sibling in raw_node_to_hits.get(node, []):
                    if sibling is hit:
                        continue
                    apply_winner(sibling)

    if cluster_meta_by_id is not None and raw_node_meta:
        for hit in hits:
            if id(hit) in cluster_meta_by_id:
                continue
            for node in get_raw_nodes(hit):
                meta = raw_node_meta.get((hit.parent, hit.strand, node))
                if meta:
                    cluster_meta_by_id[id(hit)] = meta
                    break

    return hits


def make_hits_unique(hits, header_template, taxa_id):
    """Make node headers unique within a gene by suffixing duplicates.

    Args:
    ----
        hits (list[Hit]): Hits to update.
        header_template (str): Header format string.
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
        base_hits.sort(key=lambda hit: hit.chomp_start if hit.chomp_start is not None else 0)
        for idx, hit in enumerate(base_hits):
            hit.header = header_template.format(hit.gene, hit.query, taxa_id, hit.node, hit.frame, 1)
            if idx == 0:
                header_mapped_x_times[base_header] = 1
                continue
            current_count = header_mapped_x_times[base_header]
            header_mapped_x_times[base_header] += 1
            modified_header = base_header_template.format(base_header, current_count)
            hit.node = modified_header
            hit.header = header_template.format(hit.gene, hit.query, taxa_id, hit.node, hit.frame, 1)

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
    return re.sub(r"_\d+$", "", node)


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
    change_log: list[str] | None = None,
    stage: str = "dedupe",
) -> list[Hit]:
    """Collapse exact-duplicate hits, keeping the best-scoring instance.

    Args:
    ----
        hits (list[Hit]): Hits to collapse.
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
        collapsed.append(best)
        if change_log is not None:
            change_log.append(f"{stage}: collapse_duplicate_nodes {key} {len(group)}->1")

    collapsed.sort(key=hit_stable_sort_key)
    return collapsed


def make_nodes_globally_unique(hits: list[Hit]) -> None:
    """Ensure node names are unique across all genes by suffixing clashes.

    Args:
    ----
        hits (list[Hit]): Hits to update in place.
    Returns:
        None
    """
    seen = set()
    next_index = Counter()
    hits.sort(key=lambda hit: (hit.parent, hit.strand, hit.chomp_start, get_primary_node_int(hit)))
    for hit in hits:
        node_str = str(hit.node)
        base_node = normalize_node_key(node_str)
        if node_str not in seen:
            seen.add(node_str)
            match = re.match(rf"^{re.escape(base_node)}_(\d+)$", node_str)
            if match:
                next_index[base_node] = max(next_index[base_node], int(match.group(1)) + 1)
            else:
                next_index[base_node] = max(next_index[base_node], 1)
            continue

        idx = max(next_index[base_node], 1)
        while True:
            candidate = f"{base_node}_{idx}"
            idx += 1
            if candidate not in seen:
                hit.node = candidate
                seen.add(candidate)
                next_index[base_node] = idx
                break


def pairwise_sequences(hits, debug_fp, ref_seqs, min_gaps=10):
    """Detect internal introns by aligning hits to reference sequences.

    Args:
    ----
        hits (list[Hit]): Hits to inspect.
        debug_fp (IO | None): Debug file handle for alignments.
        ref_seqs (list[tuple[str, str, str]]): Reference sequences.
        min_gaps (int): Minimum gap length to consider.
    Returns:
        tuple[list[str], dict]: Intron removal log and intron coordinates.
    """
    ref_dict = {taxa: seq for taxa, _, seq in ref_seqs}
    internal_introns_removed = []
    intron_coordinates = defaultdict(list)

    # aligner = pyfamsa.Aligner(threads=1)
    hits_to_check = [hit for hit in hits if "*" in hit.aa_sequence]
    for hit in hits_to_check:

        ref_seq = ref_dict[hit.query]
        # this_aa = hit.aa_sequence
        # profile = profile_create_16(this_aa, blosum62)
        # result = sw_trace_scan_profile_16(
        #     profile,
        #     ref_seq,
        #     2,
        #     1,
        # )
        # if not hasattr(result, "traceback"):
        #     continue #alignment failed, to investigate
        # this_aa, ref_seq = result.traceback.query, result.traceback.ref
        to_remove_final = set()
        # Run two aligners to increase confidence in gap patterns.
        for alignment_method in ["clustalo", "mafft"]:
            with NamedTemporaryFile("w", dir=get_temp_dir()) as in_file,  NamedTemporaryFile("w", dir=get_temp_dir()) as out_file:
                in_file.write(f">hit\n{hit.aa_sequence}\n>query\n{ref_seq}\n")
                in_file.flush()

                if alignment_method == "clustalo":
                    cmd = ["clustalo", "-i", in_file.name, "-o", out_file.name, "--thread=1", "--force"]
                    subprocess.run(cmd, stdout=subprocess.DEVNULL)
                else:
                    system(
                        f"mafft --localpair --quiet --thread 1 --anysymbol '{in_file.name}' > '{out_file.name}'"
                    )

                aligned_seqs = dict(parse_fasta(out_file.name, True))

            ref_seq = aligned_seqs["query"]
            this_aa = aligned_seqs["hit"]

            if debug_fp:
                debug_fp.write(f">{alignment_method}: {hit.header}\n{this_aa}\n>{hit.query}\n{ref_seq}\n\n")

            ref_start, ref_end = find_index_pair(ref_seq, "-")
            internal_ref_gaps = [i for i in range(ref_start, ref_end) if ref_seq[i] == "-"]

            # Group consecutive gap runs to detect candidate introns.
            to_remove = {}

            groups = [(id, list(map(int,map(itemgetter(1),g)))) for id, g in groupby(enumerate(internal_ref_gaps),lambda x:x[0]-x[1])]
            merge_occured = True
            while merge_occured:

                merge_occured = False
                for i in range(len(groups)-1):
                    if groups[i] is None or groups[i+1] is None:
                        continue

                    key_a, group_a = groups[i]
                    group_b = groups[i+1][1]
                    if min(group_b) - max(group_a) > 10:
                        continue

                    groups[i] = (key_a, list(range(min(group_a), max(group_b))))
                    groups[i+1] = None
                    merge_occured = True
                    break

                groups = [i for i in groups if i is not None]
            for k, group in groups:
                if len(group) >= min_gaps:
                    for i in group:
                        to_remove[i] = k

            current_non_aligned = 0
            to_remove_unaligned = defaultdict(list)
            for i, let in enumerate(this_aa):
                if let != "-":
                    current_non_aligned += 1

                if i in to_remove:
                    group = to_remove[i]
                    to_remove_unaligned[group].append(current_non_aligned)

            for group in to_remove_unaligned.values():

                # Search for splice-like GT/AG boundaries near the gap.
                left_stops = []
                right_stops = []
                for i in range(0, max(group) + 1):
                    if hit.aa_sequence[i] == "*":
                        left_stops.append(i * 3)

                for i in range(min(group) - 1, len(hit.aa_sequence)):
                    if hit.aa_sequence[i] == "*":
                        right_stops.append(i * 3)

                middle_of_gap = group[len(group) // 2] * 3
                left_most_codon = [i for i in left_stops if max(i, middle_of_gap) - min(i, middle_of_gap) <= 30 + len(group)] # Within 30 bp of middle

                start_left_scan = left_most_codon[0] if left_most_codon else max(group) * 3

                right_most_codon = [i for i in right_stops if max(i, middle_of_gap) - min(i, middle_of_gap) <= 30 + len(group)] # Within 30 bp of middle

                start_right_scan = right_most_codon[-1] if right_most_codon else min(group) * 3

                gt_coords = []
                ag_coords = []
                for i in range(0, start_left_scan):
                    if hit.seq[i:i+2] == "GT":
                        gt_coords.append(i)

                for i in range(start_right_scan, len(hit.seq) - 2):
                    if hit.seq[i:i+2] == "AG":
                        ag_coords.append(i + 2)

                gt_coords.reverse()

                intron = ""
                for gt_coord, ag_coord in product(gt_coords, ag_coords):
                    intron = hit.seq[gt_coord:ag_coord]
                    if gt_coord >= ag_coord:
                        continue

                    if (ag_coord - gt_coord) % 3 != 0:
                        continue

                    if ag_coord - gt_coord < 30:
                        continue

                    this_to_remove = set(range(gt_coord, ag_coord))
                    if this_to_remove.intersection(to_remove_final):
                        continue

                    phase = (gt_coord) % 3
                    internal_introns_removed.append(f"{hit.header}\n{hit.seq}\nPhase {phase} ({intron})")
                    to_remove_final.update(this_to_remove)
                    break

            nt_seq = "".join([let for i, let in enumerate(hit.seq) if i not in to_remove_final])

            triplets = {nt_seq[i:i+3] for i in range(0, len(nt_seq), 3)}
            if not "TAG" in triplets and not "TAA" in triplets  and not "TGA" in triplets:
                break

        consecutive_groups = [
            list(map(int, map(itemgetter(1), g)))
            for _, g in groupby(enumerate(sorted(to_remove_final)), lambda x: x[0] - x[1])
        ]
        exons = []
        if not consecutive_groups:
            exons = [(hit.chomp_start, hit.chomp_end)]
        else:
            if hit.frame < 0:
                seq_len = hit.chomp_end - hit.chomp_start
                consecutive_groups.reverse()
                for i in range(len(consecutive_groups)):
                    if i == 0:
                        exons.append((hit.chomp_start, hit.chomp_start + (seq_len - consecutive_groups[i][-1]) - 1))
                    else:
                        exons.append((hit.chomp_start + (len(hit.seq) - consecutive_groups[i-1][0]), hit.chomp_start + (len(hit.seq) - consecutive_groups[i][-1]) - 2))
                exons.append((hit.chomp_start + (len(hit.seq) - consecutive_groups[-1][0]), hit.chomp_end))
            else:

                for i in range(len(consecutive_groups)):
                    if i == 0:
                        exons.append((hit.chomp_start, hit.chomp_start + consecutive_groups[i][0] - 1))
                    else:
                        exons.append((hit.chomp_start + consecutive_groups[i-1][-1] + 1, hit.chomp_start + consecutive_groups[i][0] - 1))
                exons.append((hit.chomp_start + consecutive_groups[-1][-1] + 1, hit.chomp_end))

        hit.coords = exons

        to_remove_parent = set()
        for i in to_remove_final:
            to_remove_parent.add(i + hit.chomp_start)

        if to_remove_final:
            intron_coordinates[hit.header] = (hit.chomp_start - 1, hit.chomp_end, to_remove_final)

        hit.seq = nt_seq

    return internal_introns_removed, intron_coordinates


def detect_repeat_nucleotides(hits: list[Hit], debug, verbose) -> list[Hit]:
    """Trim repeated nucleotide runs at sequence ends.

    Args:
    ----
        hits (list[Hit]): Hits to trim.
        debug (bool): Whether to capture debug output.
        verbose (int): Verbosity level.
    Returns:
        tuple[list[Hit], list[str]]: Updated hits and debug log.
    """
    repeats_removed = []
    for hit in hits:
        if hit.chomp_start is None:
            printv(f"ERROR: Coordinates for {hit.header} are not found", verbose, 0)
            printv(f"Please make sure hmmsearch ran successfully.", verbose, 0)
            exit(1)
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
                    possible = hit.seq[offset:size + offset]
                    repeat_bp = size
                    for i in range(size + offset, len(hit.seq) - 1, size):
                        if hit.seq[i:i+size] == possible:
                            repeat_bp += size
                        else:
                            break

                    if repeat_bp >= min_repeated_bp:
                        repeat_bp = repeat_bp - (repeat_bp % 3)
                        bp_to_remove = repeat_bp + offset
                        hit.seq = hit.seq[bp_to_remove:]
                        hit.aa_sequence = hit.aa_sequence[bp_to_remove//3:]
                        if hit.frame < 0: # Todo fix coords in splice or do this prior to coord flip to stop this jank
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
                        possible = hit.seq[-(size+offset):-(offset)]

                    repeat_bp = size
                    for i in range(len(hit.seq) - (2 * size) - offset, -1, -size):
                        if hit.seq[i:i+size] == possible:
                            repeat_bp += size
                        else:
                            break

                    if repeat_bp >= min_repeated_bp:
                        repeat_bp = repeat_bp - (repeat_bp % 3)
                        bp_to_remove = repeat_bp + offset
                        hit.seq = hit.seq[:-bp_to_remove]
                        hit.aa_sequence = hit.aa_sequence[:-bp_to_remove//3]
                        if hit.frame < 0: # Todo fix coords in splice or do this prior to coord flip to stop this jank
                            hit.chomp_start += bp_to_remove
                        else:
                            hit.chomp_end -= bp_to_remove
                        changes_made_right += bp_to_remove
                        r_trimmed = True
                        break

        if debug and (changes_made_right or change_mades_left):
            gaps_left = "-" * change_mades_left
            gaps_right = "-" * changes_made_right
            repeats_removed.append(f"{hit.header} ({before_coords[0]}, {before_coords[1]}) \n{before}\nAfter ({hit.chomp_start}, {hit.chomp_end})\n{gaps_left}{hit.seq}{gaps_right}\n")

    return hits, repeats_removed

class Reporter:
    """Prepare and clean per-gene hits for final output."""
    def __init__(
        self,
        aa_out_path,
        debug_path,
        taxa_id,
        nt_out_path,
        verbose,
        compress,
        minimum_bp,
        debug,
        table,
        gene_finding_mode,
        map_modes,
        list_of_wanted_genes,
        blacklist,
        disable_internal_overlap_filter=False,
    ):
        self.aa_out_path = aa_out_path
        self.debug_path = debug_path
        self.taxa_id = taxa_id
        self.nt_out_path = nt_out_path
        self.verbose = verbose
        self.compress = compress
        self.minimum_bp = minimum_bp
        self.debug = debug
        self.table = table
        self.gene_finding_mode = gene_finding_mode
        self.map_modes = map_modes

        self.list_of_wanted_genes = list_of_wanted_genes
        self.blacklist = blacklist
        self.disable_internal_overlap_filter = disable_internal_overlap_filter

        self.jobs_queue = None
        self.results_queue = None

    def prepare_hits_threads(self, index):
        """Queue worker to process per-gene hit batches.

        Args:
        ----
            index (int): Worker index for logging/tracking.
        Returns:
            int: Worker index on completion.
        """
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            gene, list_of_hits = queue_entry
            self.results_queue.put(self.prepare_gene_hits(gene, list_of_hits))
        return index

    def prepare_gene_hits(self, gene, list_of_hits):
        """Decode, filter, merge, and translate hits for a single gene.

        Args:
        ----
            gene (str): Gene name.
            list_of_hits (bytes): Encoded hit list from RocksDB.
        Returns:
            tuple: (gene, before_merge_count, hits, merge_log, repeats_removed, change_log)
        """
        t_gene_start = TimeKeeper(KeeperMode.DIRECT)
        printv(f"Preparing hits for: {gene}", self.verbose, 2)
        change_log = []

        # Unpack the hits
        if self.gene_finding_mode in {"mapreads","mapmulti"}:
            this_hits = json.decode(list_of_hits, type=list[MapHit])
        else:
            this_hits = json.decode(list_of_hits, type=list[Hit])

        for hit in this_hits:
            hit.seq = hit.seq.upper()

        header_template = "{}|{}|{}|NODE_{}|{}|{}"

        table = self.table

        translate_sequences(this_hits, table)

        before = len(this_hits)
        this_hits = check_minimum_bp(this_hits, self.minimum_bp)
        log_count_change(change_log, gene, "min_bp initial", before, len(this_hits))

        # Ensure per-gene node uniqueness prior to merging.
        before_nodes = {id(hit): hit.node for hit in this_hits}
        this_hits = make_hits_unique(this_hits, header_template, self.taxa_id)
        renamed = sum(1 for hit in this_hits if before_nodes.get(id(hit)) != hit.node)
        if renamed:
            change_log.append(f"{gene}: make_hits_unique renamed {renamed} nodes")
        before_merge_count = len(this_hits)

        before_lengths = {id(hit): len(hit.seq) for hit in this_hits}
        repeats_removed = []
        this_hits, repeats_removed = detect_repeat_nucleotides(this_hits, self.debug, self.verbose)
        changed_hits = 0
        bp_trimmed = 0
        for hit in this_hits:
            prev_len = before_lengths.get(id(hit))
            if prev_len is None:
                continue
            if len(hit.seq) < prev_len:
                changed_hits += 1
                bp_trimmed += (prev_len - len(hit.seq))
        if changed_hits:
            change_log.append(
                f"{gene}: detect_repeat_nucleotides trimmed {changed_hits} hits ({bp_trimmed} bp)"
            )

        before = len(this_hits)
        this_hits = check_minimum_bp(this_hits, self.minimum_bp)
        log_count_change(change_log, gene, "min_bp after repeats", before, len(this_hits))

        before = len(this_hits)
        this_hits, merge_log = merge_hits(this_hits)
        log_count_change(change_log, gene, "merge_hits", before, len(this_hits))

        update_hit_frame_and_header(this_hits, header_template, self.taxa_id)

        # Refresh translation after merges and trims.
        translate_sequences(this_hits, table)

        for hit in this_hits:
            hit.coords = [(hit.chomp_start, hit.chomp_end)]

        printv(
            f"{gene} took {t_gene_start.differential():.2f}s. Had {len(this_hits)} sequences after initial merge",
            self.verbose,
            2,
        )

        return (
            gene,
            before_merge_count,
            this_hits,
            merge_log,
            repeats_removed,
            change_log,
        )


def get_raw_nodes(hit: Hit) -> list[int]:
    """Return all raw node ids associated with a hit (including children).

    Args:
    ----
        hit (Hit): Hit to inspect.
    Returns:
        list[int]: Raw node ids including children.
    """
    nodes = []
    if hit.raw_node is not None:
        nodes.append(hit.raw_node)
    elif isinstance(hit.node, int):
        nodes.append(hit.node)
    else:
        try:
            nodes.append(int(str(hit.node).split("_")[0]))
        except Exception:
            pass
    for child in hit.raw_children or []:
        nodes.append(child)
    return nodes


def main(args: Namespace):
    print(args)
    """Main function for processing a given taxa.

    Args:
    ----
        args (Namespace): Reporter arguments
    Returns:
        bool: True if the taxa was processed successfully, False otherwise
    """

    taxa_path = args.INPUT
    taxa_id = clean_taxa(path.basename(taxa_path))


    rocks_db_path = path.join(taxa_path, "rocksdb")
    rocky.create_pointer(
        "rocks_nt_db",
        path.join(rocks_db_path, "sequences", "nt"),
    )

    rocky.create_pointer("rocks_hits_db", path.join(rocks_db_path, "hits"), read_only=True)

    printv(f"Processing: {taxa_id}", args.verbose, 0)
    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    num_threads = args.processes

    map_modes = {"map", "mapmulti"}

    # Load gene filters (if provided).
    list_of_wanted_genes = read_gene_set(args.whitelist)
    blacklist = read_gene_set(args.blacklist)

    aa_out = "aa"
    nt_out = "nt"

    aa_out_path = path.join(taxa_path, aa_out)
    nt_out_path = path.join(taxa_path, nt_out)

    if not args.keep_output:
        if path.exists(aa_out_path):
            rmtree(aa_out_path)
        if path.exists(nt_out_path):
            rmtree(nt_out_path)

    makedirs(aa_out_path, exist_ok=True)
    makedirs(nt_out_path, exist_ok=True)

    printv(
        f"Initialized databases. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Grabbing reciprocal Hmmer hits.",
        args.verbose,
    )

    top_refs = get_toprefs(rocky.get_rock("rocks_nt_db"), args.verbose)

    transcripts_mapped_to = get_hmmresults(
        rocky.get_rock("rocks_hits_db"),
        list_of_wanted_genes,
        blacklist,
        args.verbose,
        args.gene_finding_mode in map_modes or args.gene_finding_mode == "mapreads"
    )
    if transcripts_mapped_to:
        transcripts_mapped_to.sort(key=lambda item: item[0])

    printv(
        f"Got hits. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Grabbing reference data.",
        args.verbose,
    )

    target_taxon = get_gene_variants(rocky.get_rock("rocks_hits_db"), args.verbose)

    coords_path = path.join(taxa_path, "coords")
    if path.exists(coords_path):
        rmtree(coords_path)

    makedirs(coords_path, exist_ok=True)

    debug_path = path.join(taxa_path, "internal_debug")
    if path.exists(debug_path):
        rmtree(debug_path)
    if args.debug:
        makedirs(debug_path, exist_ok=True)

    printv(
        f"Got reference data. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Writing sequences.",
        args.verbose,
    )

    arguments = []

    reporter = Reporter(
        aa_out_path,
        debug_path,
        taxa_id,
        nt_out_path,
        args.verbose,
        args.compress,
        args.minimum_bp,
        args.debug,
        args.table,
        args.gene_finding_mode,
        map_modes,
        list_of_wanted_genes,
        blacklist,
        args.disable_internal_overlap_filter,
    )

    manager = None
    if num_threads > 1:
        manager = Manager()
        job_queue = manager.Queue()
        results_queue = manager.Queue()
        expected_jobs = 0

    # Queue per-gene hit preparation for single or multi-process runs.
    for gene, transcript_hits in transcripts_mapped_to:
        if transcript_hits:
            if manager is None:
                arguments.append(
                    (
                        gene,
                        transcript_hits,
                    ),
                )
            else:
                job_queue.put(
                    (
                        gene,
                        transcript_hits,
                    ),
                )
                expected_jobs += 1

    if num_threads > 1:
        reporter.jobs_queue = job_queue
        reporter.results_queue = results_queue

        for _ in range(num_threads + 1):
            job_queue.put(None)

        with Pool(num_threads) as pool:
            pool.map(reporter.prepare_hits_threads, list(range(num_threads)), chunksize=1)

        prepared = [results_queue.get() for _ in range(expected_jobs)]
    else:
        prepared = [reporter.prepare_gene_hits(*i) for i in arguments]

    prepared.sort(key=lambda item: item[0])

    printv(
        f"Done preparing hits. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Reclustering hits.",
        args.verbose,
    )

    gene_to_hits = defaultdict(list)
    global_merge_log = []
    global_repeats_log = []
    global_change_log = []
    for gene, before_merge_count, hits, merge_log, repeats_removed, change_log in prepared:
        if not hits:
            continue
        gene_to_hits[gene].extend(hits)
        global_merge_log.extend(merge_log)
        global_repeats_log.extend(repeats_removed)
        global_change_log.extend(change_log)

    all_hits = []
    for gene in sorted(gene_to_hits.keys()):
        all_hits.extend(gene_to_hits[gene])

    header_template = "{}|{}|{}|NODE_{}|{}|{}"
    if not args.skip_recluster:
        # Recluster and merge to resolve overlapping/duplicate hits.
        if args.debug:
            dump_recluster_tsv(all_hits, path.join(coords_path, "recluster_pre.tsv"))

        cluster_meta_by_id = {} if args.debug else None
        all_hits = cluster_correct_hits(
            all_hits,
            cluster_gap_bp=1500,
            change_log=global_change_log,
            cluster_meta_by_id=cluster_meta_by_id,
        )

        if args.debug:
            dump_recluster_tsv(
                all_hits,
                path.join(coords_path, "recluster_post.tsv"),
                cluster_meta_by_id=cluster_meta_by_id,
            )


        gene_to_hits = defaultdict(list)
        for hit in all_hits:
            gene_to_hits[hit.gene].append(hit)

        for gene in sorted(gene_to_hits.keys()):
            hits = gene_to_hits[gene]
            before = len(hits)
            hits = collapse_duplicate_nodes(hits, change_log=global_change_log, stage="recluster")
            log_count_change(global_change_log, gene, "collapse duplicate nodes", before, len(hits))
            before = len(hits)
            hits, merge_log = merge_hits(hits)
            log_count_change(global_change_log, gene, "merge_hits after recluster", before, len(hits))
            update_hit_frame_and_header(hits, header_template, taxa_id)
            translate_sequences(hits, args.table)
            for hit in hits:
                hit.coords = [(hit.chomp_start, hit.chomp_end)]
            gene_to_hits[gene] = hits
            global_merge_log.extend(merge_log)

        all_hits = []
        for gene in sorted(gene_to_hits.keys()):
            all_hits.extend(gene_to_hits[gene])
    # Filter multi-gene overlaps on the same parent/strand/node.
    if args.debug:
        dump_hits_tsv(all_hits, path.join(coords_path, "hits_pre_multi_overlap.tsv"))
    if not args.disable_multi_overlap_filter:
        before = len(all_hits)
        multi_overlap_log = [] if args.debug else None
        all_hits = filter_multi_overlaps(all_hits, debug_log=multi_overlap_log)
        log_count_change(global_change_log, "ALL", "multi overlap filter", before, len(all_hits))
        if multi_overlap_log:
            log_path = path.join(coords_path, "multi_overlap.log")
            with open(log_path, "w") as fp:
                fp.write("\n".join(multi_overlap_log))
    if args.debug:
        dump_hits_tsv(all_hits, path.join(coords_path, "hits_post_multi_overlap.tsv"))

    before_nodes = {id(hit): hit.node for hit in all_hits}
    make_nodes_globally_unique(all_hits)
    renamed = sum(1 for hit in all_hits if before_nodes.get(id(hit)) != hit.node)
    if renamed:
        global_change_log.append(f"ALL: make_nodes_globally_unique renamed {renamed} nodes")

    gene_to_hits = defaultdict(list)
    for hit in all_hits:
        gene_to_hits[hit.gene].append(hit)

    for hits in gene_to_hits.values():
        update_hit_frame_and_header(hits, header_template, taxa_id)

    printv(
        f"Reclustering done. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Writing coord data.",
        args.verbose,
    )

    final_count = 0
    removed_total = 0
    intron_removal_log = []
    this_gene_based_intron_removals = {}
    global_out = []
    parent_gff_output = defaultdict(list)
    end_bp = {}
    gff_output = ["##gff-version\t3"]
    original_coords = {}
    original_parents = []
    input_tags = {}
    n_data = {}
    gff_score_by_key = {}
    raw_data = rocky.get_rock("rocks_nt_db").get("getall:original_coords")
    raw_n_data = rocky.get_rock("rocks_nt_db").get("getall:n_coords")
    raw_tags = rocky.get_rock("rocks_nt_db").get("getall:input_tags")

    if raw_data:
        original_coords = json.decode(raw_data, type = dict[str, tuple[str, int, int, int, int]])
    if raw_tags:
        input_tags = json.decode(raw_tags, type = dict[str, tuple[bool, bool, bool]])
    if raw_n_data:
        n_data = json.decode(raw_n_data, type = dict[str, tuple[int, int]])

    aa_output = defaultdict(list)
    nt_output = defaultdict(list)
    for gene, hits in gene_to_hits.items():
        if not hits:
            continue

        this_gene_based_intron_removals[gene] = {}

        core_sequences = get_core_sequences(
            gene,
            rocky.get_rock("rocks_orthoset_db"),
            args.verbose,
        )

        gff_merge_result = [(hit.parent, get_merge_header(hit), hit.coords, hit.strand, hit.frame) for hit in hits]
        gene_nodes = []
        for hit in hits:
            gene_nodes.extend(get_raw_nodes(hit))
            key = (hit.gene, get_merge_header(hit), str(hit.frame))
            if key not in gff_score_by_key:
                gff_score_by_key[key] = hit.score
            else:
                gff_score_by_key[key] = max(gff_score_by_key[key], hit.score)

        aa_core_sequences = []
        aa_out = []
        nt_out = []
        if should_emit_gene(gene, list_of_wanted_genes, blacklist):
            aa_out, nt_out = print_unmerged_sequences(hits)
            if aa_out:
                aa_core_sequences = print_core_sequences(
                    gene,
                    core_sequences,
                    set(target_taxon.get(gene, [])),
                    top_refs.get(gene, []),
                )

        out_data = defaultdict(list)
        if original_coords:
            for node in gene_nodes:
                tup = original_coords.get(str(node), None)
                if tup:
                    parent, chomp_start, chomp_end, input_len, chomp_len = tup
                    original_parents.append(f"{gene},{node},{parent}")
                    if parent not in end_bp:
                        end_bp[parent] = input_len
                    out_data[parent].append((node, chomp_start, chomp_end))

            for parent, node, coords, strand, frame in gff_merge_result:
                nlen = 0
                for nid in node_to_ids(node):
                    n_start, n_end = n_data.get(str(nid), (0,0))
                    nlen = max(nlen, n_end - n_start)
                tags = input_tags.get(parent, [None, None, None])
                note = [str(frame)]
                if any(tags):
                    if tags[0]: note.append("Chromosome")
                    if tags[1]: note.append("Mitochondrial")
                    if tags[2]: note.append("Plasmid")
                note_str = ",".join(note)

                if len(coords) > 1:
                    for i, (act_start, act_end) in enumerate(coords, 1):
                        let = get_column_letter(i)
                        parent_gff_output[parent].append((act_start, act_end, f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t.\t{strand}\t.\tName={node} Exon {let};Parent={gene};Note={note_str};LargsetNlen={nlen};"))
                else:
                    act_start, act_end = coords[0]
                    parent_gff_output[parent].append((act_start, act_end, f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t.\t{strand}\t.\tName={node};Parent={gene};Note={note_str};LargsetNlen={nlen};"))

            if out_data:
                global_out.append(f"### {gene} ###")
                for og, data in out_data.items():
                    data.sort(key = lambda x: (x[1]))
                    global_out.append(f">{og}\n")
                    for node, start, end in data:
                        global_out.append(f"{node}\t{start}-{end}\n")

        final_count += len(aa_out)
        aa_output[gene] = aa_core_sequences + aa_out
        nt_output[gene] = nt_out

    # Final writing and filtering logic
    if coords_path:
        with open(path.join(coords_path,"Diamond_merges.txt"), "w") as fp:
            fp.write("\n".join(global_merge_log))

    removed_gff_tuples = set() # To store (gene, node, frame)

    def extract_gff_info(line):
        """Parses Name (node), Parent (gene), and Note (frame) from GFF attributes."""
        name = re.search(r"Name=([^; ]+)", line) # regex ignores " Exon A" if present
        parent = re.search(r"Parent=([^;]+)", line)
        note = re.search(r"Note=([^;]+)", line)
        
        node_val = name.group(1) if name else "Unknown"
        gene_val = parent.group(1) if parent else "Unknown"
        # Frame is the first part of the Note string
        frame_val = note.group(1).split(',')[0] if note else "0"
        
        return (gene_val, node_val, frame_val)

    with open(path.join(taxa_path, "reporter_gff_fails.gff"), "w") as log_fp:
        for parent, rows in parent_gff_output.items():
            if parent in end_bp:
                end = end_bp[parent]
                gff_output.append(f"##sequence-region\t{parent}\t{1}\t{end}")
            
            rows.sort(key = lambda x: (x[0]))
            
            filtered_rows = []
            if rows:
                if args.disable_gff_overlap_filter:
                    filtered_rows = [row[2] for row in rows]
                else:
                    curr_start, curr_end, curr_line = rows[0]
                    
                    for i in range(1, len(rows)):
                        next_start, next_end, next_line = rows[i]
                        
                        # Check for overlap
                        overlap_len = min(curr_end, next_end) - max(curr_start, next_start)
                        min_len = min(curr_end - curr_start, next_end - next_start)
                        overlap_ratio = (overlap_len / min_len) if min_len > 0 else 0
                        if next_start < curr_end and overlap_ratio >= 0.33:
                            # Keep the higher score (tie-break on length).
                            curr_info = extract_gff_info(curr_line)
                            next_info = extract_gff_info(next_line)
                            curr_score = gff_score_by_key.get(curr_info, float("-inf"))
                            next_score = gff_score_by_key.get(next_info, float("-inf"))
                            if (next_score, next_end - next_start) > (curr_score, curr_end - curr_start):
                                log_fp.write(curr_line + f"\tKickedBy={extract_gff_info(next_line)}\n")
                                removed_gff_tuples.add(extract_gff_info(curr_line))
                                curr_start, curr_end, curr_line = next_start, next_end, next_line
                            else:
                                log_fp.write(next_line + f"\tKickedBy={extract_gff_info(curr_line)}\n")
                                removed_gff_tuples.add(extract_gff_info(next_line))
                        else:
                            filtered_rows.append(curr_line)
                            curr_start, curr_end, curr_line = next_start, next_end, next_line
                    
                    filtered_rows.append(curr_line)

            gff_output.extend(filtered_rows)

    if removed_gff_tuples:
        global_change_log.append(
            f"ALL: gff overlap filter removed {len(removed_gff_tuples)} entries (see reporter_gff_fails.gff)"
        )

    for gene in aa_output:
        aa_output_path = path.join(aa_out_path, gene+".aa.fa")
        
        filtered_aa_out = []
        for header, seq in aa_output[gene]:
            if not header.endswith("."):
                
                parts = header.split('|')
                gene = parts[0]
                node = parts[3].lstrip("NODE_")
                frame = parts[4]
                

                if (gene, node, frame) in removed_gff_tuples:
                    continue
            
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
                parts = header.split('|')
                gene = parts[0]
                node = parts[3].lstrip("NODE_")
                frame = parts[4]

                if (gene, node, frame) in removed_gff_tuples:
                    continue

                filtered_nt_out.append((header, seq))

            log_count_change(
                global_change_log,
                gene,
                "gff removal (nt)",
                len(nt_output[gene]),
                len(filtered_nt_out),
            )

            nt_output_path = path.join(nt_out_path, gene+".nt.fa")
            write_fasta(nt_output_path, filtered_nt_out, args.compress)

    # Debug logs
    if args.debug:
        with open(path.join(taxa_path,"Intron_removal.txt"), "w") as fp:
            fp.write("\n".join(intron_removal_log))
        with open(path.join(taxa_path,"Repeats_removed.txt"), "w") as fp:
            fp.write("\n".join(global_repeats_log))

    if global_change_log:
        with open(path.join(taxa_path, "Reporter_changes.txt"), "w") as fp:
            fp.write("\n".join(global_change_log))
    else:
        with open(path.join(taxa_path, "Reporter_changes.txt"), "w") as fp:
            fp.write("No changes recorded.")

    if gff_output:
        with open(path.join(coords_path, args.orthoset+"_coords.gff"), "w") as fp:
            fp.write("\n".join(gff_output))

    if args.debug and global_out:
        with open(path.join(taxa_path, "coords.txt"), "w") as fp:
            fp.write("\n".join(global_out))
            
    if args.gene_finding_mode in map_modes:
        with open(path.join(taxa_path, "original_parents.txt"), "w") as fp:
            fp.write("\n".join(original_parents))

    # Persistence
    key = "getall:intron_removals"
    data = json.encode(this_gene_based_intron_removals)
    rocky.get_rock("rocks_nt_db").put_bytes(key, data)
    rocky.get_rock("rocks_nt_db").flush()
    
    printv(
        f"Done! Took {time_keeper.differential():.2f}s overall. Found {final_count} sequences. Coords took {time_keeper.lap():.2f}s. Removed {removed_total} introns.",
        args.verbose,
    )

    rocky.close_pointer("rocks_nt_db")
    rocky.close_pointer("rocks_hits_db")

    return True

if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Reporter"
    raise Exception(
        msg,
    )