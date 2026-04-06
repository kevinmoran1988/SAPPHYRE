"""Motif -- recover missing exons from protein alignments via profile-scan PSSM.

For each gene alignment, identifies candidate sequences with gaps relative to the
reference consensus.  For each gap, retrieves the underlying genomic nucleotide
sequence, builds a position-specific scoring matrix (PSSM) from the reference
amino-acid consensus at the gap columns, slides the PSSM across the translated
genomic region in all three reading frames to detect candidate exons as contiguous
high-scoring column runs, then chains the best candidates across frames using a
coverage-weighted dynamic programming approach.

Features:
  - Uses cluster CSV to bound search regions between flanking exons
  - Recovers single or multiple missing exons without a priori count decisions
  - Handles cross-frame intron phase variation naturally
  - Approximate boundaries refined downstream by splice site analysis
"""

import re
import traceback
from collections import Counter, defaultdict
from glob import glob
from math import ceil, floor
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
from shutil import rmtree
from statistics import median
from tempfile import NamedTemporaryFile
from typing import Dict, List, Optional, Tuple, Set

from msgspec import Struct
from msgspec.json import decode as json_decode
from sapphyre_tools import (
    find_index_pair,
    get_overlap,
    bio_revcomp,
    translate,
)
from wrap_rocks import RocksDB

from .utils.common import is_genome_by_flag, trim_to_codon
from .utils.core import printv, get_temp_dir
from .utils.directional_cluster import node_to_ids
from .utils.parsers import parse_fasta, write_fasta
from .utils.timekeeper import KeeperMode, TimeKeeper


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

MAX_PSSM_SCORE = 100           # cap per-column PSSM score
STOP_PENALTY = 5               # score penalty per stop codon in candidate
REF_COVERAGE_THRESH = 0.7      # min fraction of best-ref coverage for internal gaps
LEFTRIGHT_REF_COVERAGE = 0.8   # min fraction of best-ref coverage for edge gaps
MINIMUM_GAP_BP = 15            # ignore gaps smaller than this (nt)
MAX_INTERNAL_GAP_BP = 15_000   # upper bound for internal gap detection (nt)
REF_GAP_THRESH = 0.7           # fraction of refs gapped to call a column a ref-gap
MIN_CONSEC_CHAR = 5            # require at least this many consecutive non-gap columns
MINIMUM_AA = 10                # minimum amino-acid length for an acceptable exon
REQUIRED_END_DATA_COLS = 0.75  # coverage fraction to trim sparse edge columns
CONTIG_OVERLAP = 250           # nt overlap between adjacent contigs in the assembly
MAX_SCAN_NT = 15_000           # hard cap on genomic scan distance (unbounded search only)
SCORE_THRESHOLD_RATIO = 0.50   # min fraction of PSSM max score an exon must achieve

# Profile scan parameters
MIN_INTRON_NT = 18             # minimum separation between exons (nt in genomic seq)
PSSM_OVERLAP_TOLERANCE = 8    # max allowed PSSM column overlap between chained exons
MIN_COL_SCORE = 5              # per-column noise floor for run detection
MAX_COL_DROP = 3               # consecutive below-floor columns tolerated in a run
LOG_REJECT_RATIO = 0.30        # log rejected candidates scoring above this fraction


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

class NODE(Struct):
    """A candidate exon aligned into the MSA.

    Attributes:
        header:       Full FASTA header (pipe-delimited fields).
        frame:        Reading frame (+1..+3 or -1..-3).
        sequence:     Gapped amino-acid alignment string.
        nt_sequence:  Gapped nucleotide alignment string (set after construction).
        start:        First non-gap alignment column (inclusive).
        end:          Last non-gap alignment column (exclusive).
    """
    header: str
    frame: int
    sequence: str
    nt_sequence: Optional[str] = None
    start: int = 0
    end: int = 0


class ClusterData(Struct):
    """Parsed cluster information for bounded search."""
    gene_clusters: Dict[str, Dict[str, List[str]]]  # {gene: {cluster_idx_str: [node_tokens]}}

    def get_cluster_nodes(self, gene: str, cluster_idx: str) -> List[str]:
        """Get ordered node tokens for a specific gene cluster."""
        return self.gene_clusters.get(gene, {}).get(cluster_idx, [])

    def find_flanking_node(self, gene: str, cluster_idx: str, current_node: str, direction: str) -> Optional[str]:
        """Find the adjacent node in genomic order within a cluster."""
        cluster_nodes = self.get_cluster_nodes(gene, cluster_idx)
        try:
            idx = cluster_nodes.index(current_node)
            if direction == "left" and idx > 0:
                return cluster_nodes[idx - 1]
            elif direction == "right" and idx < len(cluster_nodes) - 1:
                return cluster_nodes[idx + 1]
        except ValueError:
            pass  # Node not found in cluster
        return None

    def get_cluster_sets(self, gene: str) -> List[Tuple[Set[str], str]]:
        """Build cluster_sets from CSV data for a gene.

        Returns:
            List of (node_field_set, cluster_key) tuples. Each node_field_set
            contains NODE_-prefixed strings matching _parse_node_field output.
        """
        gene_data = self.gene_clusters.get(gene, {})
        result = []
        for cluster_key, node_tokens in gene_data.items():
            node_fields = set()
            for token in node_tokens:
                node_fields.add(f"NODE_{token}")
            result.append((node_fields, cluster_key))
        return result


# ---------------------------------------------------------------------------
# Header / node-ID helpers
# ---------------------------------------------------------------------------

def _parse_node_field(header: str) -> str:
    """Extract the raw NODE field (e.g. 'NODE_53638_1&&53639') from a header."""
    return header.split("|")[3]


def _node_ids_from_field(node_field: str) -> List[str]:
    """Split a NODE field into individual node-ID tokens.

    >>> _node_ids_from_field('NODE_53638_1&&53639')
    ['53638_1', '53639']
    """
    return node_field.replace("NODE_", "").split("&&")


def _int_first_id(token: str) -> int:
    """Return the integer prefix from a node-ID token.

    Handles bare IDs ('53638' -> 53638) and suffixed IDs ('53638_1' -> 53638).
    """
    return int(token.split("_")[0])


def _sort_key_node_id(header_seq_pair) -> int:
    """Sort key for (header, seq) pairs: first integer node-ID."""
    first_token = _node_ids_from_field(_parse_node_field(header_seq_pair[0]))[0]
    return _int_first_id(first_token)


# ---------------------------------------------------------------------------
# Cluster CSV parsing
# ---------------------------------------------------------------------------

def parse_cluster_csv(cluster_csv_path: str) -> ClusterData:
    """Parse resolve_clusters.csv into ClusterData structure.

    Args:
        cluster_csv_path: Path to resolve_clusters.csv file

    Returns:
        ClusterData with nested gene -> cluster_index -> ordered node tokens
    """
    gene_clusters = defaultdict(dict)

    if not path.exists(cluster_csv_path):
        # Return empty cluster data if file doesn't exist (fallback to unbounded search)
        return ClusterData(gene_clusters={})

    try:
        with open(cluster_csv_path, 'r') as f:
            lines = f.readlines()

        for line in lines[1:]:  # Skip header
            line = line.strip()
            if not line:
                continue

            fields = line.split(',')
            if len(fields) < 7:
                continue

            gene = fields[0]
            cluster_idx = fields[1]
            nodes_field = fields[6]

            # Parse "2146715&&2146716; 2146720" -> ["2146715&&2146716", "2146720"]
            node_tokens = [token.strip() for token in nodes_field.split(';')]
            gene_clusters[gene][cluster_idx] = node_tokens

    except (OSError, ValueError, IndexError) as e:
        printv(f"Warning: Could not parse cluster CSV {cluster_csv_path}: {e}", 1)
        return ClusterData(gene_clusters={})

    return ClusterData(gene_clusters=dict(gene_clusters))


# ---------------------------------------------------------------------------
# Gap insertion
# ---------------------------------------------------------------------------

def insert_gaps(
    input_string: str,
    positions: List[int],
    offset: int,
    ids_to_coords: Dict | None,
    is_nt: bool = False,
) -> str:
    """Insert gap characters into an alignment string at specified positions.

    For amino-acid strings a single '-' is inserted per position.  For nucleotide
    strings a '---' triplet is inserted so that the reading frame is preserved.

    When *ids_to_coords* is provided it is updated **in place** so that coordinate
    ranges that fall at or after the insertion point are shifted accordingly.

    Args:
        input_string: The alignment string to modify.
        positions:    Sorted list of column indices (relative to *offset*) at which
                      to insert gaps.  Each successive insert shifts later columns,
                      so the positions are applied left-to-right with cumulative
                      offset handled by caller.
        offset:       Column offset added to each position before insertion.
        ids_to_coords: Optional {node_id: (start, end)} dict updated in place.
        is_nt:        If True, insert triplet gaps ('---') instead of single gaps.

    Returns:
        The modified alignment string with gaps inserted.
    """
    if is_nt:
        triplets = [input_string[i:i + 3] for i in range(0, len(input_string), 3)]
        for shift, coord in enumerate(positions):
            triplets.insert(offset + coord + shift, "---")
        result = "".join(triplets)
    else:
        chars = list(input_string)
        for shift, coord in enumerate(positions):
            chars.insert(offset + coord + shift, "-")
        result = "".join(chars)

    if ids_to_coords is not None:
        for pos in positions:
            abs_pos = offset + pos
            for node_id in ids_to_coords:
                start, end = ids_to_coords[node_id]
                if start > abs_pos:
                    ids_to_coords[node_id] = (start + 1, end + 1)
                elif start <= abs_pos <= end:
                    ids_to_coords[node_id] = (start, end + 1)

    return result


# ---------------------------------------------------------------------------
# Genomic sequence assembly
# ---------------------------------------------------------------------------

def scan_sequence(
    starting_id: int,
    scan_left: bool,
    frame: int,
    head_to_seq: Dict[int, str],
) -> Tuple[Dict[int, Tuple[int, int]], str]:
    """Walk contigs from *starting_id* to build a contiguous genomic region.

    Adjacent contigs overlap by CONTIG_OVERLAP nt.  Walking continues in the
    chosen direction until the overlap check fails or MAX_SCAN_NT is reached.

    Args:
        starting_id: Integer contig ID to begin from.
        scan_left:   True to extend leftward (decreasing IDs), False for rightward.
        frame:       Reading frame; if negative the assembled sequence is
                     reverse-complemented before return.
        head_to_seq: {contig_id: nucleotide_sequence} lookup.

    Returns:
        (ids_to_coords, assembled_sequence) where ids_to_coords maps each contig
        ID to its (start, end) byte range within the assembled sequence.
    """
    if starting_id not in head_to_seq:
        return {}, ""

    ids = [starting_id]
    assembled = head_to_seq[starting_id]

    i = 0
    while True:
        if starting_id + i not in head_to_seq:
            break

        if scan_left:
            i -= 1
            next_id = starting_id + i
            if next_id not in head_to_seq:
                break
            next_seq = head_to_seq[next_id]
            if next_seq[-CONTIG_OVERLAP:] != assembled[:CONTIG_OVERLAP]:
                break
            assembled = next_seq[:-CONTIG_OVERLAP] + assembled
        else:
            i += 1
            next_id = starting_id + i
            if next_id not in head_to_seq:
                break
            next_seq = head_to_seq[next_id]
            if next_seq[:CONTIG_OVERLAP] != assembled[-CONTIG_OVERLAP:]:
                break
            assembled += next_seq[CONTIG_OVERLAP:]

        ids.append(next_id)
        if len(assembled) >= MAX_SCAN_NT:
            break

    if scan_left:
        ids = ids[::-1]

    # Recompute coordinates from scratch in left-to-right order.
    ids_to_coords = {}
    offset = 0
    for nid in ids:
        seq_len = len(head_to_seq[nid])
        ids_to_coords[nid] = (offset, offset + seq_len)
        offset += seq_len - CONTIG_OVERLAP
    # Fix last entry: its end is the full assembled length.
    last_id = ids[-1]
    ids_to_coords[last_id] = (ids_to_coords[last_id][0], len(assembled))

    if frame < 0:
        seq_len = len(assembled)
        assembled = bio_revcomp(assembled)
        ids_to_coords = {
            nid: (seq_len - e, seq_len - s)
            for nid, (s, e) in ids_to_coords.items()
        }

    return ids_to_coords, assembled


def generate_sequence(
    ids: List[int],
    frame: int,
    head_to_seq: Dict[int, str],
) -> Tuple[Dict[int, Tuple[int, int]], str]:
    """Assemble a genomic region from an explicit ordered list of contig IDs.

    Adjacent contigs are assumed to share a CONTIG_OVERLAP-nt overlap.

    Args:
        ids:         Ordered contig IDs covering the region of interest.
        frame:       Reading frame; negative triggers reverse-complement.
        head_to_seq: {contig_id: nucleotide_sequence} lookup.

    Returns:
        (ids_to_coords, assembled_sequence).
    """
    # Filter to IDs actually present in the lookup
    valid_ids = [i for i in ids if i in head_to_seq]
    if not valid_ids:
        return {}, ""

    ids_to_coords = {}
    assembled = head_to_seq[valid_ids[0]]
    ids_to_coords[valid_ids[0]] = (0, len(assembled))

    for child in valid_ids[1:]:
        start = len(assembled) - CONTIG_OVERLAP
        assembled += head_to_seq[child][CONTIG_OVERLAP:]
        ids_to_coords[child] = (start, len(assembled))

    if frame < 0:
        seq_len = len(assembled)
        assembled = bio_revcomp(assembled)
        ids_to_coords = {
            nid: (seq_len - e, seq_len - s)
            for nid, (s, e) in ids_to_coords.items()
        }

    return ids_to_coords, assembled


# ---------------------------------------------------------------------------
# Reference consensus helpers
# ---------------------------------------------------------------------------

def count_ref_gaps(
    gap_start: int,
    gap_end: int,
    ref_consensus: Dict[int, List[str]],
    ref_gap_thresh: float,
) -> Tuple[Set[int], List[int], int]:
    """Identify columns within the gap range that are predominantly gaps in the references.

    A column is flagged as a "ref gap" when the fraction of reference sequences that
    are gapped at that column meets or exceeds *ref_gap_thresh*.

    Args:
        gap_start:      First alignment column of the gap (inclusive).
        gap_end:        Last alignment column of the gap (exclusive).
        ref_consensus:  {column: [char_per_ref, ...]} built from reference sequences.
        ref_gap_thresh: Fraction threshold to declare a column gapped.

    Returns:
        (ref_gaps, insert_at, longest_consecutive) where:
          - ref_gaps: set of absolute column indices that are reference-gapped.
          - insert_at: list of gap-relative indices for gap re-insertion.
          - longest_consecutive: length of the longest run of non-gap columns.
    """
    ref_gaps: Set[int] = set()
    insert_at: List[int] = []
    longest_consecutive = 0
    current_run = 0

    for relative_i, col in enumerate(range(gap_start, gap_end)):
        col_chars = ref_consensus[col]
        gap_frac = col_chars.count("-") / len(col_chars)
        if gap_frac >= ref_gap_thresh:
            ref_gaps.add(col)
            insert_at.append(relative_i)
            longest_consecutive = max(longest_consecutive, current_run)
            current_run = 0
        else:
            current_run += 1

    longest_consecutive = max(longest_consecutive, current_run)
    return ref_gaps, insert_at, longest_consecutive


def filter_ref_consensus(
    log_output: List[str],
    ref_count: int,
    ref_consensus: Dict[int, List[str]],
    ref_gaps: Set[int],
    gap_start: int,
    gap_end: int,
    coverage_thresh: float,
    data_cols_required: Tuple[float | None, float | None],
) -> Tuple[Dict[int, List[str]], List[str], Set[int]]:
    """Build a filtered consensus from reference sequences over the gap region.

    Trims sparse columns from the left and right edges, removes gapped columns,
    then keeps only reference sequences whose coverage is at least
    *coverage_thresh* times the best reference coverage in the region.

    Args:
        log_output:        Mutable list accumulating log messages.
        ref_count:         Total number of reference sequences.
        ref_consensus:     {column: [char_per_ref, ...]} for all refs.
        ref_gaps:          Set of columns already identified as ref-gapped.
        gap_start:         First gap column (inclusive).
        gap_end:           Last gap column (exclusive).
        coverage_thresh:   Fraction of best-ref coverage a ref must reach to be kept.
        data_cols_required: (left_threshold, right_threshold) for edge trimming.
                           None means no trimming on that side.

    Returns:
        (filtered_consensus, ref_seqs_strings, trimmed_cols):
          - filtered_consensus: {col: [kept_chars]} for scoring (empty dict on failure).
          - ref_seqs_strings:   String representations of kept reference sub-sequences.
          - trimmed_cols:       Set of columns trimmed from edges.
    """
    left_thresh, right_thresh = data_cols_required

    log_output.append("Reference seqs:")
    trimmed_cols: Set[int] = set()

    def _col_data_fraction(col: int) -> float:
        chars = ref_consensus[col]
        return 1 - ((chars.count("-") + chars.count(" ")) / ref_count)

    # Trim sparse columns from the left edge.
    if left_thresh is not None:
        for col in range(gap_start, gap_end):
            if _col_data_fraction(col) < left_thresh:
                trimmed_cols.add(col)
            else:
                break

    # Trim sparse columns from the right edge.
    if right_thresh is not None:
        for col in range(gap_end - 1, gap_start - 1, -1):
            if _col_data_fraction(col) < right_thresh:
                trimmed_cols.add(col)
            else:
                break

    usable_cols = (gap_end - gap_start) - len(trimmed_cols) - len(ref_gaps)
    if usable_cols <= 0:
        log_output.append("All columns trimmed in references. Raw seqs:")
        for y in range(ref_count):
            log_output.append(
                "".join(ref_consensus[x][y] for x in range(gap_start, gap_end))
            )
        log_output.append("")
        return {}, [], trimmed_cols

    # Build per-reference sub-sequences (excluding gapped and trimmed columns).
    ref_seqs = []
    for y in range(ref_count):
        sub_seq = "".join(
            ref_consensus[x][y]
            for x in range(gap_start, gap_end)
            if x not in ref_gaps and x not in trimmed_cols
        )
        coverage = 1 - ((sub_seq.count("-") + sub_seq.count(" ")) / len(sub_seq))
        ref_seqs.append((sub_seq, coverage))

    best_coverage = max(cov for _, cov in ref_seqs)
    target_coverage = coverage_thresh * best_coverage
    ref_indices = [i for i, (_, cov) in enumerate(ref_seqs) if cov >= target_coverage]
    ref_seq_strings = [seq for seq, cov in ref_seqs if cov >= target_coverage]

    # Build per-column consensus using only the kept references, excluding gap chars.
    filtered_consensus: Dict[int, List[str]] = {}
    for col in range(gap_start, gap_end):
        if col in ref_gaps or col in trimmed_cols:
            continue
        filtered_consensus[col] = [
            ref_consensus[col][y]
            for y in ref_indices
            if ref_consensus[col][y] not in (" ", "-")
        ]

    return filtered_consensus, ref_seq_strings, trimmed_cols



# ---------------------------------------------------------------------------
# PSSM building
# ---------------------------------------------------------------------------

def build_pssm(
    consensus: Dict[int, List[str]],
    ref_cols: List[int],
    max_score: int,
) -> Tuple[Dict[int, Dict[str, int]], int]:
    """Pre-compute per-column AA count dicts and theoretical max score.

    Returns:
        (pssm, highest_possible_score) where pssm is {col: {aa: capped_count}}.
    """
    pssm: Dict[int, Dict[str, int]] = {}
    highest_possible_score = 0
    for col in ref_cols:
        counts: Dict[str, int] = {}
        for aa in consensus[col]:
            counts[aa] = counts.get(aa, 0) + 1
        capped = {aa: min(c, max_score) for aa, c in counts.items()}
        pssm[col] = capped
        if capped:
            highest_possible_score += max(capped.values())
    return pssm, highest_possible_score


# ---------------------------------------------------------------------------
# Phase 1: Profile scan -- candidate exon detection per frame
# ---------------------------------------------------------------------------

def _scan_frame(
    protein: str,
    pssm: Dict[int, Dict[str, int]],
    ref_cols: List[int],
    col_maxes: List[int],
    col_maxes_prefix: List[int],
    frame_idx: int,
    stop_penalty: int,
    log_output: List[str],
) -> List[Tuple[int, int, int, int, int, float, str]]:
    """Scan one reading frame to find candidate exons via sliding PSSM.

    Slides the full PSSM across the translated protein. At each offset,
    scores every column and identifies contiguous runs of well-scoring
    columns. Each run is a candidate exon.

    Returns:
        List of candidate exon tuples (pssm_start, pssm_end,
        genome_nt_start, genome_nt_end, frame_idx, score, aa_seq).
    """
    n_cols = len(ref_cols)
    n_prot = len(protein)
    if n_prot < MINIMUM_AA or n_cols < MINIMUM_AA:
        return []

    max_offset = n_prot - n_cols
    if max_offset < 0:
        return []

    floor_score = (sum(col_maxes) / n_cols) * MINIMUM_AA * SCORE_THRESHOLD_RATIO
    candidates = []

    # Pre-index pssm dicts into a list parallel to ref_cols for fast inner-loop access
    pssm_list = [pssm[col] for col in ref_cols]

    for p in range(max_offset + 1):
        # Single pass: compute per-column scores and total simultaneously
        col_scores = []
        total = 0
        for ci in range(n_cols):
            aa = protein[p + ci]
            s = pssm_list[ci].get(aa, 0)
            if aa == "*":
                s -= stop_penalty
            col_scores.append(s)
            total += s
        if total < floor_score:
            continue

        # Find contiguous runs of columns scoring above noise floor,
        # tolerating up to MAX_COL_DROP consecutive low-scoring columns.
        run_start = None
        consec_zeros = 0
        last_good = -1

        for ci in range(n_cols):
            if col_scores[ci] >= MIN_COL_SCORE:
                if run_start is None:
                    run_start = ci
                consec_zeros = 0
                last_good = ci
            else:
                if run_start is not None:
                    consec_zeros += 1
                    if consec_zeros > MAX_COL_DROP:
                        _try_emit(
                            candidates, col_scores, col_maxes_prefix,
                            run_start, last_good + 1, p,
                            protein, frame_idx, log_output,
                        )
                        run_start = None
                        consec_zeros = 0
                        last_good = -1

        if run_start is not None and last_good >= run_start:
            _try_emit(
                candidates, col_scores, col_maxes_prefix,
                run_start, last_good + 1, p,
                protein, frame_idx, log_output,
            )

    return candidates


def _try_emit(
    candidates: List,
    col_scores: List[int],
    col_maxes_prefix: List[int],
    col_start: int,
    col_end: int,
    prot_offset: int,
    protein: str,
    frame_idx: int,
    log_output: List[str],
) -> None:
    """Score a column run using pre-computed col_scores; append if it passes."""
    length = col_end - col_start
    if length < MINIMUM_AA:
        return

    score = sum(col_scores[col_start:col_end])
    exon_max = col_maxes_prefix[col_end] - col_maxes_prefix[col_start]
    threshold = round(exon_max * SCORE_THRESHOLD_RATIO)
    score_frac = score / exon_max if exon_max > 0 else 0

    aa_start = prot_offset + col_start
    aa_end = prot_offset + col_end

    if score >= threshold:
        aa_seq = protein[aa_start:aa_end]
        g_start = aa_start * 3 + frame_idx
        g_end = aa_end * 3 + frame_idx
        candidates.append((
            col_start, col_end, g_start, g_end,
            frame_idx, score, aa_seq,
        ))
    elif score_frac >= LOG_REJECT_RATIO:
        aa_seq = protein[aa_start:aa_end]
        g_start = aa_start * 3 + frame_idx
        log_output.append(
            f"  Rejected candidate: pssm={col_start}-{col_end} "
            f"({length} AA) frame={frame_idx} "
            f"score={score:.0f}/{exon_max} ({score_frac:.1%}) "
            f"thr={threshold} genome_nt={g_start} "
            f"AA={aa_seq[:30]}{'...' if length > 30 else ''}"
        )


# ---------------------------------------------------------------------------
# Phase 2: Selection -- chain candidate exons across frames
# ---------------------------------------------------------------------------

def _select_best_combination(
    candidates: List[Tuple[int, int, int, int, int, float, str]],
    col_maxes_prefix: List[int],
    min_intron_nt: int,
    log_output: List[str],
) -> List[Tuple[int, int, int, int, int, float, str]]:
    """Find the combination of candidates maximising total score.

    Constraints:
      - Minor PSSM column overlap allowed (up to PSSM_OVERLAP_TOLERANCE cols).
        Exact boundaries are refined downstream by splice site analysis.
      - Genomic colinearity: later PSSM columns map to later genome positions.
      - Minimum intron gap between candidates from different genomic locations.

    Small chaining DP over the filtered candidate set.
    """
    if not candidates:
        return []

    # Sort by PSSM start, then genome start
    sorted_cands = sorted(candidates, key=lambda c: (c[0], c[2]))

    n = len(sorted_cands)

    # Coverage-weighted scoring: raw_score * (exon_length / total_pssm_cols).
    # This rewards candidates that explain a large fraction of the PSSM,
    # preventing many short junk candidates from outscoring fewer real exons.
    n_total_cols = max(c[1] for c in sorted_cands)  # approximate total PSSM width
    cand_wscores = []
    for c in sorted_cands:
        length = c[1] - c[0]
        cand_wscores.append(c[5] * (length / n_total_cols))

    dp_score = list(cand_wscores)
    dp_prev = [-1] * n

    for j in range(1, n):
        cj = sorted_cands[j]
        for i in range(j):
            ci = sorted_cands[i]
            # Allow minor PSSM overlap (boundary fuzz)
            pssm_overlap = ci[1] - cj[0]
            if pssm_overlap > PSSM_OVERLAP_TOLERANCE:
                continue
            # Genomic colinearity
            if cj[2] <= ci[3]:
                continue
            # Min intron gap
            genomic_gap = cj[2] - ci[3]
            if 0 < genomic_gap < min_intron_nt:
                continue

            candidate_score = dp_score[i] + cand_wscores[j]
            if candidate_score > dp_score[j]:
                dp_score[j] = candidate_score
                dp_prev[j] = i

    # Traceback
    best_end = max(range(n), key=lambda i: dp_score[i])
    chain = []
    idx = best_end
    while idx >= 0:
        chain.append(sorted_cands[idx])
        idx = dp_prev[idx]
    chain.reverse()

    # Log candidates that didn't make the chain but scored well
    chain_set = set(id(c) for c in chain)
    for c in sorted_cands:
        if id(c) in chain_set:
            continue
        p_s, p_e, g_s, g_e, fr, sc, aa = c
        exon_max = col_maxes_prefix[p_e] - col_maxes_prefix[p_s]
        frac = sc / exon_max if exon_max > 0 else 0
        if frac >= LOG_REJECT_RATIO:
            log_output.append(
                f"  Unchained candidate: pssm={p_s}-{p_e} ({p_e - p_s} AA) "
                f"frame={fr} score={sc:.0f}/{exon_max} ({frac:.1%}) "
                f"genome_nt={g_s}-{g_e} "
                f"AA={aa[:30]}{'...' if len(aa) > 30 else ''}"
            )

    return chain


# ---------------------------------------------------------------------------
# Unified gap solver
# ---------------------------------------------------------------------------

def solve_gap(
    splice_region: str,
    consensus: Dict[int, List[str]],
    ref_cols: List[int],
    ref_gaps: Set[int],
    insert_at: List[int],
    gap_start: int,
    gap_end: int,
    table: int,
    log_output: List[str],
) -> List[Tuple[int, int, int, int, int, float, str]]:
    """Unified gap solver: profile scan with post-hoc chaining.

    Phase 1 (per frame): Slide the PSSM across the translated protein.
    At each offset, decompose into contiguous high-scoring column runs.
    Each run is a candidate exon.  Filter by per-exon score threshold.

    Phase 2 (across frames): Chain the surviving candidates to find the
    combination that maximises total score subject to relaxed PSSM overlap
    tolerance, genomic colinearity, and minimum intron constraints.

    Returns:
        List of exon tuples (pssm_start, pssm_end, genome_nt_start,
        genome_nt_end, frame_idx, score, aa_seq).
    """
    if not consensus or not ref_cols:
        return []

    pssm, highest_possible = build_pssm(consensus, ref_cols, MAX_PSSM_SCORE)
    if highest_possible <= 0:
        return []

    col_maxes = [
        max(pssm[col].values()) if pssm[col] else 0
        for col in ref_cols
    ]

    # Prefix-sum array for O(1) range-sum queries on col_maxes
    col_maxes_prefix = [0] * (len(col_maxes) + 1)
    for _i, _v in enumerate(col_maxes):
        col_maxes_prefix[_i + 1] = col_maxes_prefix[_i] + _v

    log_output.append(
        f"PSSM: {len(ref_cols)} cols, max_possible={highest_possible}, "
        f"gap_cols={gap_start}-{gap_end}, ref_gaps={len(ref_gaps)}"
    )

    # Phase 1: scan each frame
    all_candidates = []
    for frame_idx in range(3):
        trimmed_nt = trim_to_codon(splice_region[frame_idx:])
        protein = translate(trimmed_nt, table)

        frame_cands = _scan_frame(
            protein, pssm, ref_cols, col_maxes, col_maxes_prefix,
            frame_idx, STOP_PENALTY, log_output,
        )
        if frame_cands:
            log_output.append(f"  Frame {frame_idx}: {len(frame_cands)} candidates")
        all_candidates.extend(frame_cands)

    log_output.append(
        f"Phase 1 complete: {len(all_candidates)} candidates, "
        f"search region={len(splice_region)} nt"
    )

    if not all_candidates:
        log_output.append("No candidates passed threshold")
        return []

    # Phase 2: select best combination
    selected = _select_best_combination(
        all_candidates, col_maxes_prefix, MIN_INTRON_NT, log_output,
    )

    log_output.append(f"Phase 2 complete: {len(selected)} exon(s) selected")
    for exon in selected:
        p_s, p_e, g_s, g_e, fr, sc, aa = exon
        exon_max = col_maxes_prefix[p_e] - col_maxes_prefix[p_s]
        frac = sc / exon_max if exon_max > 0 else 0
        nt_seq = splice_region[g_s:g_e] if g_e <= len(splice_region) else ""
        log_output.append(
            f"  Exon: pssm={p_s}-{p_e} ({len(aa)} AA) frame={fr} "
            f"score={sc:.0f}/{exon_max} ({frac:.1%}) "
            f"genome_nt={g_s}-{g_e} "
            f"AA={aa[:40]}{'...' if len(aa) > 40 else ''} "
            f"NT={nt_seq[:60]}{'...' if len(nt_seq) > 60 else ''}"
        )

    return selected


# ---------------------------------------------------------------------------
# Result assembly (builds MSA rows from exon hits)
# ---------------------------------------------------------------------------

def build_alignment_row(
    exon: Tuple[int, int, int, int, int, float, str],
    qstart_offset: int,
    source_node: NODE,
    insert_at: List[int],
    gap_start: int,
    template_node: NODE,
    genomic_seq: str,
    ids_to_coords: Dict[int, Tuple[int, int]],
    id_count: Counter,
    id_check: Set[str],
    log_output: List[str],
) -> Tuple[str | None, str | None, str | None]:
    """Construct an MSA alignment row from a single exon hit.

    Args:
        exon:           (pssm_start, pssm_end, genome_nt_start, genome_nt_end,
                        frame_idx, score, aa_seq).
        qstart_offset:  NT offset mapping exon genome coords to the full genomic seq.
        source_node:    NODE supplying header fields.
        insert_at:      Ref-gap positions to re-insert.
        gap_start:      First alignment column of the overall gap.
        template_node:  NODE defining MSA width.
        genomic_seq:    Nucleotide sequence the exon was found in.
        ids_to_coords:  {contig_id: (start, end)} for the scanned region.
        id_count:       Mutable counter for node ID suffix tracking.
        id_check:       Mutable set of used node IDs.
        log_output:     Mutable log list.

    Returns:
        (new_header, new_aa_sequence, new_nt_sequence) or (None, None, None).
    """
    p_start, p_end, g_start, g_end, frame_idx, score, aa_seq = exon

    if len(aa_seq) < MINIMUM_AA:
        log_output.append(f"Exon too short: {len(aa_seq)}/{MINIMUM_AA}")
        return None, None, None

    # Compute the alignment column for this exon, accounting for ref-gap columns
    gaps_before = sum(1 for g in insert_at if g < p_start)
    exon_align_start = gap_start + p_start + gaps_before

    frame_label = frame_idx + 1
    if source_node.frame < 0:
        frame_label = -frame_label

    # Find which contigs the exon falls within
    abs_start = g_start + qstart_offset
    abs_end = g_end + qstart_offset
    ids_in_range = [
        int(nid)
        for nid, (rng_start, rng_end) in ids_to_coords.items()
        if abs_start < rng_end and abs_end > rng_start
    ]

    # Build unique suffixed node IDs
    header_fields = source_node.header.split("|")
    final_ids: List[str] = []
    for nid in ids_in_range:
        count = id_count[nid]
        new_node = str(nid) if count == 0 else f"{nid}_{count}"
        while new_node in id_check:
            count += 1
            new_node = f"{nid}_{count}"
        id_count[nid] = count + 1
        id_check.add(new_node)
        final_ids.append(new_node)

    if not final_ids:
        log_output.append("Could not map exon to any contig ID")
        return None, None, None

    this_id = "&&".join(final_ids)
    header_fields[3] = f"NODE_{this_id}"
    header_fields[4] = str(frame_label)
    header_fields[5] = "1"
    new_header = "|".join(header_fields)

    # Insert ref-gap characters within this exon's PSSM range
    exon_insert_at = [g - p_start for g in insert_at if p_start <= g < p_end]

    gapped_aa = insert_gaps(aa_seq, exon_insert_at, 0, None)
    new_aa = ("-" * exon_align_start) + gapped_aa
    new_aa += "-" * (len(template_node.sequence) - len(new_aa))

    exon_nt = genomic_seq[g_start:g_end]
    gapped_nt = insert_gaps(exon_nt, exon_insert_at, 0, None, is_nt=True)
    new_nt = ("-" * (exon_align_start * 3)) + gapped_nt
    new_nt += "-" * (len(template_node.nt_sequence) - len(new_nt))

    return new_header, new_aa, new_nt


# ---------------------------------------------------------------------------
# Bounded search helpers
# ---------------------------------------------------------------------------

def get_bounded_region(
    node_a: NODE,
    node_b: NODE,
    head_to_seq: Dict[int, str],
    cluster_nodes: List[str],
) -> Tuple[Optional[int], str]:
    """Extract the genomic region bounded by two flanking exons.

    Args:
        node_a: The left-flanking node
        node_b: The right-flanking node
        head_to_seq: Contig ID to sequence lookup
        cluster_nodes: Ordered nodes in cluster (for validation)

    Returns:
        (region_start_offset, bounded_genomic_sequence)
    """
    # Get contig IDs for both nodes
    node_a_ids = [_int_first_id(token) for token in _node_ids_from_field(_parse_node_field(node_a.header))]
    node_b_ids = [_int_first_id(token) for token in _node_ids_from_field(_parse_node_field(node_b.header))]

    all_ids = sorted(set(node_a_ids + node_b_ids))
    genomic_range = list(range(min(all_ids), max(all_ids) + 1))

    # Generate the sequence covering both nodes
    ids_to_coords, genomic_sequence = generate_sequence(
        genomic_range, node_a.frame, head_to_seq
    )

    # Find the exons and extract the region between them
    node_a_nt = node_a.nt_sequence[node_a.start * 3:node_a.end * 3].replace("-", "")
    node_b_nt = node_b.nt_sequence[node_b.start * 3:node_b.end * 3].replace("-", "")

    node_a_pos = genomic_sequence.find(node_a_nt)
    node_b_pos = genomic_sequence.find(node_b_nt)

    if node_a_pos == -1 or node_b_pos == -1:
        return None, ""

    # Order so left_pos is the earlier exon
    if node_a_pos < node_b_pos:
        region_start = node_a_pos + len(node_a_nt)
        region_end = node_b_pos
    else:
        region_start = node_b_pos + len(node_b_nt)
        region_end = node_a_pos

    return region_start, genomic_sequence[region_start:region_end]


# ---------------------------------------------------------------------------
# Gap scanners
# ---------------------------------------------------------------------------

def _prepare_gap_consensus(
    gap_start: int,
    gap_end: int,
    ref_consensus: Dict[int, List[str]],
    ref_count: int,
    coverage_thresh: float,
    data_cols_required: Tuple[float | None, float | None],
    log_output: List[str],
) -> Tuple[Dict[int, List[str]], List[int], Set[int], List[int]] | None:
    """Common PSSM preparation for any gap type.

    Returns:
        (consensus, ref_cols, ref_gaps, insert_at) or None if gap is unsuitable.
    """
    ref_gaps, insert_at, longest_consecutive = count_ref_gaps(
        gap_start, gap_end, ref_consensus, REF_GAP_THRESH
    )
    if longest_consecutive < MIN_CONSEC_CHAR:
        log_output.append("Not enough consecutive non-gap columns")
        return None

    this_consensus, ref_seqs, edge_trim_cols = filter_ref_consensus(
        log_output, ref_count, ref_consensus, ref_gaps,
        gap_start, gap_end, coverage_thresh, data_cols_required,
    )
    if not this_consensus:
        return None

    log_output.append("\n".join(ref_seqs))
    log_output.append("")

    skip_cols = edge_trim_cols | ref_gaps
    ref_cols = [col for col in range(gap_start, gap_end) if col not in skip_cols]

    return this_consensus, ref_cols, ref_gaps, insert_at


def _find_exon_on_genome(
    node: NODE,
    genomic_seq: str,
    log_output: List[str],
) -> int | None:
    """Locate the node's degapped NT exon within the assembled genomic sequence.

    Returns the start index, or None if not found.
    """
    exon_nt = node.nt_sequence[node.start * 3:node.end * 3].replace("-", "")
    pos = genomic_seq.find(exon_nt)
    if pos == -1:
        log_output.append("Could not find exon on genome\n")
        return None
    return pos


def scan_last_node(
    gap_start: int,
    gap_end: int,
    last_node: NODE,
    id_check: Set[str],
    log_output: List[str],
    ref_consensus: Dict[int, List[str]],
    head_to_seq: Dict[int, str],
    ref_count: int,
    id_count: Counter,
    new_aa: List,
    new_nt: List,
    table: int,
    cluster_data: Optional[ClusterData] = None,
    gene: str = "",
    cluster_idx: int = 0,
) -> None:
    """Scan rightward from the last exon to recover a right-trailing gap.

    Uses bounded search when cluster data is available.
    """
    amount = (gap_end - gap_start) * 3
    log_output.append(
        f"Right trailing gap of {last_node.header} with size {abs(amount)}"
    )

    if amount < MINIMUM_GAP_BP:
        log_output.append("Gap too small\n")
        return

    # Get flanking bound if available
    bound_node_id = None
    if cluster_data and gene:
        last_node_field = _parse_node_field(last_node.header)
        right_bound = cluster_data.find_flanking_node(gene, cluster_idx, last_node_field, "right")
        if right_bound:
            bound_node_id = _int_first_id(_node_ids_from_field(right_bound)[0])
            log_output.append(f"Found right bound: {right_bound} (ID: {bound_node_id})")

    # Identify the rightmost contig ID and scan rightward
    node_tokens = _node_ids_from_field(_parse_node_field(last_node.header))
    last_id = _int_first_id(node_tokens[-1])
    ids_to_coords, seq = scan_sequence(last_id, False, last_node.frame, head_to_seq)

    exon_start = _find_exon_on_genome(last_node, seq, log_output)
    if exon_start is None:
        return

    exon_nt = last_node.nt_sequence[last_node.start * 3:last_node.end * 3].replace("-", "")
    exon_end = exon_start + len(exon_nt)

    # Bound the scan region if we have a flanking node
    scan_region = seq[exon_end:]
    if bound_node_id and bound_node_id in head_to_seq:
        # Find the bound exon and limit search
        bound_seq = head_to_seq[bound_node_id]
        bound_pos = seq.find(bound_seq)
        if bound_pos > exon_end:
            scan_region = seq[exon_end:bound_pos]
            log_output.append(f"Bounded search region: {len(scan_region)} nt (vs unbounded: {len(seq) - exon_end} nt)")

    prepared = _prepare_gap_consensus(
        gap_start, gap_end, ref_consensus, ref_count,
        LEFTRIGHT_REF_COVERAGE, (None, REQUIRED_END_DATA_COLS), log_output,
    )
    if prepared is None:
        return

    this_consensus, ref_cols, ref_gaps, insert_at = prepared

    exon_hits = solve_gap(
        scan_region, this_consensus, ref_cols, ref_gaps, insert_at,
        gap_start, gap_end, table, log_output,
    )

    for exon in exon_hits:
        result = build_alignment_row(
            exon, exon_end, last_node, insert_at,
            gap_start, last_node, scan_region,
            ids_to_coords, id_count, id_check, log_output,
        )
        if result[0]:
            new_aa.append((result[0], result[1]))
            new_nt.append((result[0], result[2]))
            log_output.append(f"Inserted sequence: {result[0]}\n")

    log_output.append("")


def scan_first_node(
    gap_start: int,
    gap_end: int,
    first_node: NODE,
    id_check: Set[str],
    log_output: List[str],
    ref_consensus: Dict[int, List[str]],
    head_to_seq: Dict[int, str],
    ref_count: int,
    id_count: Counter,
    new_aa: List,
    new_nt: List,
    table: int,
    cluster_data: Optional[ClusterData] = None,
    gene: str = "",
    cluster_idx: int = 0,
) -> None:
    """Scan leftward from the first exon to recover a left-leading gap.

    Uses bounded search when cluster data is available.
    """
    amount = (gap_end - gap_start) * 3
    log_output.append(
        f"Left leading gap of {first_node.header} with size {abs(amount)}"
    )
    if amount < MINIMUM_GAP_BP:
        log_output.append("Gap too small\n")
        return

    # Get flanking bound if available
    bound_node_id = None
    if cluster_data and gene:
        first_node_field = _parse_node_field(first_node.header)
        left_bound = cluster_data.find_flanking_node(gene, cluster_idx, first_node_field, "left")
        if left_bound:
            bound_node_id = _int_first_id(_node_ids_from_field(left_bound)[0])
            log_output.append(f"Found left bound: {left_bound} (ID: {bound_node_id})")

    node_tokens = _node_ids_from_field(_parse_node_field(first_node.header))
    first_id = _int_first_id(node_tokens[0])
    ids_to_coords, seq = scan_sequence(first_id, True, first_node.frame, head_to_seq)

    exon_start = _find_exon_on_genome(first_node, seq, log_output)
    if exon_start is None:
        return

    # Bound the scan region if we have a flanking node
    scan_region = seq[:exon_start]
    if bound_node_id and bound_node_id in head_to_seq:
        # Find the bound exon and limit search
        bound_seq = head_to_seq[bound_node_id]
        bound_pos = seq.find(bound_seq)
        if bound_pos != -1 and bound_pos < exon_start:
            bound_end = bound_pos + len(bound_seq)
            scan_region = seq[bound_end:exon_start]
            log_output.append(f"Bounded search region: {len(scan_region)} nt (vs unbounded: {exon_start} nt)")

    prepared = _prepare_gap_consensus(
        gap_start, gap_end, ref_consensus, ref_count,
        LEFTRIGHT_REF_COVERAGE, (REQUIRED_END_DATA_COLS, None), log_output,
    )
    if prepared is None:
        return

    this_consensus, ref_cols, ref_gaps, insert_at = prepared

    exon_hits = solve_gap(
        scan_region, this_consensus, ref_cols, ref_gaps, insert_at,
        gap_start, gap_end, table, log_output,
    )

    for exon in exon_hits:
        result = build_alignment_row(
            exon, 0, first_node, insert_at,
            gap_start, first_node, scan_region,
            ids_to_coords, id_count, id_check, log_output,
        )
        if result[0]:
            new_aa.append((result[0], result[1]))
            new_nt.append((result[0], result[2]))
            log_output.append(f"Inserted sequence: {result[0]}\n")

    log_output.append("")


# ---------------------------------------------------------------------------
# Main gap-filling orchestrator
# ---------------------------------------------------------------------------

def reverse_pwm_splice(
    aa_nodes: List[NODE],
    cluster_sets: List[Tuple[Set[str], str]],
    ref_consensus: Dict[int, List[str]],
    head_to_seq: Dict[int, str],
    log_output: List[str],
    ref_count: int,
    ref_median_start: int,
    ref_median_end: int,
    table: int,
    cluster_data: Optional[ClusterData] = None,
    gene: str = "",
) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str]]]:
    """Reverse-PSSM gap filling with bounded search and multi-exon recovery.

    Args:
        aa_nodes:         All candidate NODE objects for this gene.
        cluster_sets:     List of (node_field_set, cluster_key) tuples from
                          the cluster CSV.
        ref_consensus:    Per-column reference consensus.
        head_to_seq:      Contig-ID to nucleotide-sequence lookup.
        log_output:       Mutable log list.
        ref_count:        Number of reference sequences.
        ref_median_start: Median start column across references.
        ref_median_end:   Median end column across references.
        table:            NCBI genetic code table number.
        cluster_data:     Optional parsed cluster CSV data for bounded search.
        gene:             Gene name for cluster lookup.

    Returns:
        (new_nt, new_aa) lists of (header, sequence) tuples for recovered exons.
    """
    new_aa: List[Tuple[str, str]] = []
    new_nt: List[Tuple[str, str]] = []
    id_count: Counter = Counter()
    id_check: Set[str] = set()

    # Pre-populate id_check / id_count from existing nodes.
    for node in aa_nodes:
        node_field = _parse_node_field(node.header)
        for token in _node_ids_from_field(node_field):
            id_check.add(token)
        for nid in node_to_ids(node_field):
            id_count[nid] += 1

    for cluster_set, cluster_key in cluster_sets:
        # Select nodes belonging to this cluster.
        aa_subset = [
            node for node in aa_nodes
            if _parse_node_field(node.header) in cluster_set
        ]
        if not aa_subset:
            continue

        # Sort by alignment position; negative-frame genes are reversed.
        is_negative = aa_subset[0].frame < 0
        aa_subset.sort(key=lambda x: x.start, reverse=is_negative)

        first_node = aa_subset[-1] if is_negative else aa_subset[0]
        last_node = aa_subset[0] if is_negative else aa_subset[-1]

        # Get cluster node ordering for bounds
        cluster_nodes = []
        if cluster_data and gene:
            cluster_nodes = cluster_data.get_cluster_nodes(gene, cluster_key)

        # --- Left-leading gap --- (disabled: only bounded two-exon regions for now)
        # scan_first_node(
        #     ref_median_start, first_node.start,
        #     first_node, id_check, log_output, ref_consensus,
        #     head_to_seq, ref_count, id_count, new_aa, new_nt, table,
        #     cluster_data, gene, cluster_idx,
        # )

        # --- Right-trailing gap --- (disabled: only bounded two-exon regions for now)
        # scan_last_node(
        #     last_node.end, ref_median_end,
        #     last_node, id_check, log_output, ref_consensus,
        #     head_to_seq, ref_count, id_count, new_aa, new_nt, table,
        #     cluster_data, gene, cluster_idx,
        # )

        # --- Internal gaps between consecutive exons ---
        for i in range(1, len(aa_subset)):
            node_a = aa_subset[i - 1]
            node_b = aa_subset[i]

            overlap = get_overlap(
                node_a.start * 3, node_a.end * 3,
                node_b.start * 3, node_b.end * 3,
                -MAX_INTERNAL_GAP_BP,
            )
            if not overlap:
                continue

            amount = overlap[1] - overlap[0]
            if amount >= 0:
                continue  # Overlapping, no gap.
            if abs(amount) < MINIMUM_GAP_BP:
                continue

            gap_start = overlap[1] // 3
            gap_end = overlap[0] // 3

            log_output.append(
                f"Gap between {node_a.header} and {node_b.header} of size {abs(amount)} nt"
            )

            prepared = _prepare_gap_consensus(
                gap_start, gap_end, ref_consensus, ref_count,
                REF_COVERAGE_THRESH, (None, None), log_output,
            )
            if prepared is None:
                continue

            this_consensus, ref_cols, ref_gaps, insert_at = prepared

            # Get bounded genomic region
            region_start_offset, bounded_region = get_bounded_region(
                node_a, node_b, head_to_seq, cluster_nodes
            )

            if not bounded_region:
                log_output.append("Could not establish bounded region, skipping gap")
                continue

            log_output.append(f"Bounded region: {len(bounded_region)} nt")

            # Solve gap with profile scan
            exon_hits = solve_gap(
                bounded_region, this_consensus, ref_cols, ref_gaps, insert_at,
                gap_start, gap_end, table, log_output,
            )

            for exon in exon_hits:
                result = build_alignment_row(
                    exon, region_start_offset, node_a, insert_at,
                    gap_start, node_b, bounded_region,
                    {}, id_count, id_check, log_output,
                )
                if result[0]:
                    new_aa.append((result[0], result[1]))
                    new_nt.append((result[0], result[2]))
                    log_output.append(f"Inserted sequence: {result[0]}\n")

    return new_nt, new_aa


# ---------------------------------------------------------------------------
# Per-gene / per-batch / per-folder orchestration
# ---------------------------------------------------------------------------

def do_gene(
    gene: str,
    input_aa: str,
    input_nt: str,
    head_to_seq: Dict[int, str],
    out_aa_path: str,
    out_nt_path: str,
    compress: bool,
    table: int,
    cluster_data: Optional[ClusterData] = None,
) -> Tuple[List[str], List[str], List[str]]:
    """Process a single gene with bounded search and multi-exon recovery.

    Returns:
        (log_lines, cluster_csv_lines, new_node_headers).
    """
    aa_nodes: List[NODE] = []
    ref_consensus: Dict[int, List[str]] = defaultdict(list)
    ref_starts: List[int] = []
    ref_ends: List[int] = []

    raw_aa = []
    raw_nt = []
    ref_count = 0

    try:
        for header, seq in parse_fasta(path.join(input_aa, gene)):
            raw_aa.append((header, seq))
            if header.endswith("."):
                ref_count += 1
                start, end = find_index_pair(seq, "-")
                ref_starts.append(start)
                ref_ends.append(end)
                for i, bp in enumerate(seq):
                    if start <= i <= end:
                        ref_consensus[i].append(bp)
                    else:
                        ref_consensus[i].append("-")
                continue

            try:
                frame = int(header.split("|")[4])
            except (ValueError, IndexError):
                print(f"Warning: Cannot parse frame from header in {gene}: {header}. Skipping sequence.")
                continue
            start, end = find_index_pair(seq, "-")
            aa_nodes.append(NODE(header=header, frame=frame, sequence=seq, start=start, end=end))
    except (ValueError, OSError) as e:
        print(f"Error parsing FASTA for gene {gene}: {e}\n{traceback.format_exc()}")
        return None

    if not aa_nodes or not ref_starts:
        return [], [], []

    ref_median_start = floor(median(ref_starts))
    ref_median_end = ceil(median(ref_ends))

    nt_sequences = {}
    try:
        for header, seq in parse_fasta(path.join(input_nt, gene.replace(".aa.", ".nt."))):
            nt_sequences[header] = seq
            raw_nt.append((header, seq))
    except (ValueError, OSError) as e:
        print(f"Error parsing FASTA for gene {gene}: {e}\n{traceback.format_exc()}")
        return None

    for node in aa_nodes:
        node.nt_sequence = nt_sequences[node.header]

    log_output: List[str] = []

    # Build cluster sets from the pre-computed cluster CSV data.
    cluster_sets: List[Tuple[Set[str], str]] = []
    if cluster_data:
        cluster_sets = cluster_data.get_cluster_sets(gene)

    if not cluster_sets:
        # No CSV data for this gene; treat all nodes as a single cluster.
        all_fields = {_parse_node_field(node.header) for node in aa_nodes}
        cluster_sets = [(all_fields, "0")]


    new_nt, new_aa = reverse_pwm_splice(
        aa_nodes, cluster_sets, ref_consensus, head_to_seq,
        log_output, ref_count, ref_median_start, ref_median_end, table,
        cluster_data, gene,
    )

    # Collect headers of newly recovered sequences
    new_headers = [h for h, _ in new_aa]

    # Merge original and newly recovered sequences.
    aa_seqs = raw_aa + new_aa
    aa_references = [(h, s) for h, s in aa_seqs if h.endswith(".")]
    aa_candidates = [(h, s) for h, s in aa_seqs if not h.endswith(".")]
    aa_candidates.sort(key=_sort_key_node_id)

    aa_header_order = [h for h, _ in aa_candidates]
    all_nt = dict(raw_nt + new_nt)
    nt_seqs = [(header, all_nt[header]) for header in aa_header_order]

    write_fasta(path.join(out_aa_path, gene), aa_references + aa_candidates, compress)
    write_fasta(
        path.join(out_nt_path, gene.replace(".aa.", ".nt.")), nt_seqs, compress
    )

    return log_output, [], new_headers


def do_genes(
    genes: List[str],
    input_aa: str,
    input_nt: str,
    seq_source: str,
    out_aa_path: str,
    out_nt_path: str,
    verbosity: int,
    compress: bool,
    table: int,
    cluster_data: Optional[ClusterData] = None,
) -> List[Tuple[List[str], List[str], List[str]]]:
    """Process a batch of genes.

    Reads the serialised contig sequences from *seq_source* (a FASTA temp file)
    then iterates over each gene.

    Returns:
        List of (log_lines, cluster_csv_lines, new_headers) per gene.
    """
    batch_result = []
    head_to_seq = {}
    for head, seq in parse_fasta(seq_source):
        try:
            head_to_seq[int(head)] = seq
        except (ValueError, TypeError):
            print(f"Warning: Non-integer FASTA header '{head}' in {seq_source}. Skipping.")
            continue
    for gene in genes:
        printv(gene, verbosity, 2)
        result = do_gene(
            gene, input_aa, input_nt, head_to_seq,
            out_aa_path, out_nt_path, compress, table,
            cluster_data,
        )
        batch_result.append(result)
    return batch_result


def get_head_to_seq(nt_db: RocksDB) -> Dict[int, str]:
    """Load all contig nucleotide sequences from the RocksDB database.

    Args:
        nt_db: An open RocksDB handle for the NT sequence store.

    Returns:
        {contig_integer_id: nucleotide_sequence_string}.
    """
    recipe = nt_db.get("getall:batches")
    if not recipe:
        return {}

    batch_keys = recipe.split(",")
    head_to_seq: Dict[int, str] = {}
    for batch_key in batch_keys:
        lines = nt_db.get_bytes(f"ntbatch:{batch_key}").decode().splitlines()
        for i in range(0, len(lines) - 1, 2):
            if not lines[i]:
                continue
            contig_id = int(lines[i][1:])  # Strip leading '>'
            head_to_seq[contig_id] = lines[i + 1]

    return head_to_seq


def _get_original_coords(nt_db: RocksDB) -> Dict[str, Tuple[str, int, int, int, int]]:
    """Load original genomic coordinates from RocksDB.

    Returns:
        {contig_id_str: (parent_scaffold, chomp_start, chomp_end, input_len, chomp_len)}.
    """
    raw_data = nt_db.get("getall:original_coords")
    if not raw_data:
        return {}
    return json_decode(raw_data, type=dict[str, tuple[str, int, int, int, int]])


def _build_gff_entries(
    new_headers: List[str],
    original_coords: Dict[str, Tuple[str, int, int, int, int]],
    gene: str,
) -> List[str]:
    """Build GFF lines for newly recovered exon headers.

    Args:
        new_headers:      List of new FASTA headers produced by motif.
        original_coords:  {contig_id_str: (parent, chomp_start, chomp_end, input_len, chomp_len)}.
        gene:             Gene filename (used as Parent in GFF).

    Returns:
        List of GFF3 lines for the new exons.
    """
    gff_lines = []
    # Strip extension from gene name for GFF Parent field
    gene_name = gene.split(".")[0] if "." in gene else gene

    for header in new_headers:
        fields = header.split("|")
        node_field = fields[3]  # e.g. NODE_12345_1
        frame_str = fields[4]
        frame = int(frame_str)
        strand = "-" if frame < 0 else "+"
        node_name = node_field.replace("NODE_", "")

        # Get the first contig ID to look up scaffold coords
        first_token = _node_ids_from_field(node_field)[0]
        base_id = str(_int_first_id(first_token))

        coords = original_coords.get(base_id)
        if coords is None:
            continue

        parent_scaffold, chomp_start, chomp_end, input_len, chomp_len = coords

        gff_lines.append(
            f"{parent_scaffold}\tSapphyre\texon\t{chomp_start}\t{chomp_end}\t.\t{strand}\t."
            f"\tName={node_name};Parent={gene_name};Note={abs(frame)},motif_recovered;"
        )

    return gff_lines


def do_folder(folder: str, args, sub_dir: str) -> bool:
    """Run the motif pipeline on a single genome assembly folder.

    Args:
        folder:  Path to the assembly folder.
        args:    Parsed command-line arguments.
        sub_dir: Upstream outlier subfolder to read from (e.g. "resolve").

    Returns:
        True on success.
    """
    tk = TimeKeeper(KeeperMode.DIRECT)
    rocksdb_path = path.join(folder, "rocksdb", "sequences", "nt")
    nt_db = RocksDB(rocksdb_path, read_only=True)

    is_genome = is_genome_by_flag(folder)
    if not is_genome and not args.force:
        return True

    printv(f"Processing: {folder}", args.verbose)

    head_to_seq = get_head_to_seq(nt_db)

    # Read from upstream outlier subfolder (e.g. outlier/resolve or outlier/clusters)
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    input_aa_path = str(input_folder / "aa")
    input_nt_path = str(input_folder / "nt")

    # Output to outlier/excise
    output_folder = path.join(folder, "outlier", "excise")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    head_to_seq_source = NamedTemporaryFile(dir=get_temp_dir(), prefix="seqs_", delete=False)
    seq_source_path = head_to_seq_source.name
    head_to_seq_source.close()
    write_fasta(seq_source_path, head_to_seq.items())

    # Auto-discover resolve_clusters.csv from upstream
    cluster_data = None
    cluster_csv_path = str(input_folder / "resolve_clusters.csv")
    if path.exists(cluster_csv_path):
        cluster_data = parse_cluster_csv(cluster_csv_path)
        if cluster_data.gene_clusters:
            printv(f"Loaded cluster data for {len(cluster_data.gene_clusters)} genes", args.verbose)
        else:
            printv("No cluster data loaded - using unbounded search", args.verbose)
    else:
        printv("No cluster CSV found - using unbounded search", args.verbose)

    # Filter for FASTA files
    genes = [
        i for i in listdir(input_aa_path)
        if i.endswith(".fa") or ".fa." in i
    ]
    per_batch = ceil(len(genes) / max(args.processes, 1))
    arguments = [
        (
            genes[i:i + per_batch],
            input_aa_path, input_nt_path,
            seq_source_path,
            out_aa_path, out_nt_path,
            args.verbose, args.compress,
            args.table,
            cluster_data,
        )
        for i in range(0, len(genes), per_batch)
    ]

    all_results = []
    if args.processes <= 1:
        for arg in arguments:
            all_results.extend(do_genes(*arg))
    else:
        with Pool(args.processes) as pool:
            batches = pool.starmap(do_genes, arguments)
        for batch in batches:
            all_results.extend(batch)

    final_log: List[str] = []
    all_new_headers: Dict[str, List[str]] = {}  # gene -> [headers]
    for gene_idx, (gene_log, _, gene_new_headers) in enumerate(all_results):
        if gene_log:
            final_log.extend(gene_log)
        if gene_new_headers:
            # Recover the gene name from the batched arguments
            gene_name = genes[gene_idx] if gene_idx < len(genes) else ""
            all_new_headers[gene_name] = gene_new_headers

    if args.debug:
        motif_log_dir = path.join(folder, "logs")
        makedirs(motif_log_dir, exist_ok=True)
        with open(path.join(motif_log_dir, "motif.log"), "w") as f:
            f.write("\n".join(final_log))

    # Copy the upstream cluster CSV through for downstream compatibility
    resolve_csv_out = path.join(output_folder, "resolve_clusters.csv")
    if cluster_csv_path and path.exists(cluster_csv_path):
        from shutil import copy2
        copy2(cluster_csv_path, resolve_csv_out)

    # --- GFF pass-through and augmentation ---
    # Find the upstream resolve GFF
    resolve_gff_path = None
    for search_dir in [input_folder, Path(folder, "outlier", "resolve")]:
        if search_dir.exists():
            matches = sorted(search_dir.glob("*_coords.gff"))
            if matches:
                resolve_gff_path = str(matches[0])
                break

    if resolve_gff_path and path.exists(resolve_gff_path):
        # Load original coords for mapping new exons to scaffold positions
        original_coords = _get_original_coords(nt_db)

        gff_lines = []
        with open(resolve_gff_path) as fp:
            for line in fp:
                gff_lines.append(line.rstrip("\n"))

        # Add GFF entries for newly recovered exons
        for gene_name, headers in all_new_headers.items():
            new_entries = _build_gff_entries(headers, original_coords, gene_name)
            gff_lines.extend(new_entries)

        if gff_lines:
            # Derive output GFF name from orthoset
            orthoset = getattr(args, "orthoset", "")
            if orthoset:
                out_gff_name = f"{orthoset}_splice_coords.gff"
            else:
                # Fall back to input GFF name pattern
                out_gff_name = path.basename(resolve_gff_path).replace("_resolve_", "_splice_")
            out_gff_path = path.join(output_folder, out_gff_name)
            with open(out_gff_path, "w") as fp:
                fp.write("\n".join(gff_lines))
            printv(f"Wrote GFF with {sum(len(h) for h in all_new_headers.values())} new entries", args.verbose)

    try:
        from os import remove
        remove(seq_source_path)
    except OSError:
        pass

    printv(f"Done! Took {tk.differential():.2f}s", args.verbose)
    return True


def main(args, sub_dir: str = "resolve") -> bool:
    """Entry point for the motif module.

    Args:
        args:    Parsed command-line arguments with an INPUT attribute that is
                 either a single folder path (str) or a list of folder paths.
        sub_dir: Upstream outlier subfolder to read from (default: "resolve").

    Returns:
        True if all folders processed successfully.
    """
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    return do_folder(args.INPUT, args, sub_dir)


if __name__ == "__main__":
    raise RuntimeError(
        "Cannot be called directly, please use the module:\nsapphyre excise"
    )
