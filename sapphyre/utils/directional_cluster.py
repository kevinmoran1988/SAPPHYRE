"""Pass 1 of the alt-splice pipeline.

Each candidate is classified on (extends, overlaps) vs the cluster
frontier and routed:
  A (extends, low overlap)   - clean extension
  B (overlaps, no extension) - cassette / paralog / speedbump
  C (extends, overlaps)      - extension with seam + paralog check
  D (neither)                - virtual-module / speedbump / break

A single-step rewind un-accepts the most recent record before
committing a Path D break, in case the break-trigger fits the prior
frontier.  Rewound records are dropped, not stashed.
"""

import os
from collections import defaultdict
from dataclasses import dataclass, field
from functools import cached_property
import bisect
from typing import Dict, List, Optional, Set, Tuple

from sapphyre_tools import get_overlap


# ---- Debug logging for clustering -----------------------------------------
# Per-process in-memory buffer; drained by take_cluster_debug_log so
# concurrent workers don't interleave.
_log_buffer = []
_log_enabled = False


def _dbg(msg, *args):
    if _log_enabled:
        if args:
            msg = msg % args
        _log_buffer.append(msg)


def enable_cluster_debug():
    """Enable in-memory cluster debug logging (drained by take_cluster_debug_log)."""
    global _log_enabled
    _log_enabled = True


def disable_cluster_debug():
    """Disable cluster debug logging and drop any buffered messages."""
    global _log_enabled
    _log_enabled = False
    _log_buffer.clear()


def take_cluster_debug_log():
    """Return the buffered cluster debug lines and clear the buffer."""
    lines = list(_log_buffer)
    _log_buffer.clear()
    return lines


# ---- Constants -----------------------------------------------------------
_MIN_CASSETTE_OVERLAP = 0.80
_MIN_INTRON_BP = 15
_SUB_GENE_FRACTION = 0.40
_FRAGMENT_SUBSET_THRESHOLD = 0.80
_PAIRWISE_FRAGMENT_GUARD = 0.20    # paralog-check member-overlap floor
_MIN_LOOKAHEAD_EXTENSION = 10      # MSA cols past frontier to count as extension
_SERIAL_NEW_FRACTION = 0.30        # paralog-skip needs >=30% new content past member
_MIN_PAIR_SPAN_OVERLAP = 0.40      # span overlap / larger floor
_MIN_TRIMMED_DATA_COLS = 10        # trimmed data cols per side post-intersection
_CONTAINMENT_EDGE_TOL = 5          # tolerance for "touches container edge"
_CASSETTE_PSEUDOGENE_RATIO = 0.75  # below this * group max -> pseudogenic


# ---- Core data types -----------------------------------------------------

class ClusterRec:
    def __init__(self, header, node, seq, start, end,
                 genomic_start, parent, seq_data_coords, strand) -> None:
        self.header = header
        self.node = node
        self.seq = seq
        self.start = start
        self.end = end
        self.seq_data_coords = seq_data_coords
        self.strand = strand
        self.genomic_start = genomic_start
        self.parent = parent

    @cached_property
    def ids(self):
        return node_to_ids(self.node)

    @cached_property
    def min_data_col(self):
        return min(self.seq_data_coords) if self.seq_data_coords else None

    @cached_property
    def max_data_col(self):
        return max(self.seq_data_coords) if self.seq_data_coords else None

    def get_first_id(self):
        return min(self.ids)


@dataclass
class ClusterMember:
    """Accepted record. role = 'extending' (Path A/C) or 'cassette' (Path B)."""
    rec: ClusterRec
    role: str
    cassette_group: Optional[int] = None


@dataclass
class IsoformRow:
    """One CSV row. Base row: isoform_suffix=None. MXE/N-/C-term: int suffix."""
    gene: str
    cluster_index: int
    isoform_suffix: Optional[int]
    count: int
    coverage: float
    ambiguous_positions: int
    ambiguous_fraction: float
    nodes: list  # sorted bare node names ("12345" without "NODE_" prefix)
    pseudo_tag: str = ""
    label: str = ""

    def index_string(self) -> str:
        if self.isoform_suffix is None:
            return str(self.cluster_index)
        return f"{self.cluster_index}_{self.isoform_suffix}"

    def to_csv(self) -> str:
        node_str = "; ".join(self.nodes)
        return (f"{self.gene},{self.index_string()},{self.count},"
                f"{self.coverage},{self.ambiguous_positions},"
                f"{self.ambiguous_fraction},{node_str},"
                f"{self.pseudo_tag},{self.label}")


@dataclass
class ClusterResult:
    """Finalized cluster: members (post-eviction), cassette groups, isoform rows."""
    members: list
    id_range: tuple
    coverage: float
    cassette_groups: list = field(default_factory=list)
    isoform_rows: list = field(default_factory=list)

    @property
    def node_set(self) -> set:
        """Set of full ``NODE_...`` names for accepted members."""
        return {m.rec.node for m in self.members}


# ---- Helpers -------------------------------------------------------------

def determine_direction(
    start, end, current_start, current_end, current_direction, force_overlap=0.55
):
    """Infer traversal direction from overlap and start positions."""
    overlap_amount = 0
    this_overlap = get_overlap(start, end, current_start, current_end, 1)
    if this_overlap is not None:
        overlap_amount = this_overlap[1] - this_overlap[0]

    overlap_percent = overlap_amount / max(end - start, current_end - current_start)

    if overlap_percent > force_overlap:
        return current_direction

    if abs(start - current_start) < 3:
        return current_direction

    this_direction = "forward" if start >= current_start else "reverse"
    if (
        current_direction == "bi"
        or this_direction == "bi"
        or this_direction == current_direction
    ):
        return this_direction
    return None


def quick_rec(header, frame, seq, start, end, genomic_start=None, parent=None):
    """Build a ClusterRec from header and sequence coordinates."""
    node = header.split("|")[3]
    data_cols = {i for i, let in enumerate(seq[start:end], start) if let != "-"}
    strand = None if frame is None else "-" if frame < 0 else "+"
    return ClusterRec(
        header, node, seq, start, end, genomic_start, parent, data_cols, strand
    )


def node_to_components(node):
    """Split a NODE token into its component ID strings."""
    node = node.removeprefix("NODE_")
    return node.split("&&")


def node_to_ids(node):
    """Extract integer node IDs from a NODE token."""
    return [int(x.split("_")[0]) for x in node_to_components(node)]


def get_min_distance(a, b) -> int:
    """Return the minimum absolute distance between any element of a and any element of b."""
    min_distance = float("inf")
    for a_obj in a:
        for b_obj in b:
            distance = abs(a_obj - b_obj)
            if distance == 0:
                return 0
            if distance < min_distance:
                min_distance = distance
    return min_distance


def _bare(node_or_header) -> str:
    """Return bare node name (no ``NODE_`` prefix) from a node id or header."""
    if "|" in node_or_header:
        node_or_header = node_or_header.split("|")[3]
    return node_or_header.removeprefix("NODE_")


# ---- Cassette detection --------------------------------------------------

def _is_cassette_pair(rec_a, rec_b, median_ref_length=None,
                      cluster_members=None,
                      in_established_group=False):
    """Cassette-pair geometry. in_established_group relaxes size gates."""
    if rec_a.genomic_start is None or rec_b.genomic_start is None:
        return False
    if rec_a.parent != rec_b.parent or rec_a.strand != rec_b.strand:
        return False
    if abs(rec_a.genomic_start - rec_b.genomic_start) < _MIN_INTRON_BP:
        return False

    len_a = len(rec_a.seq_data_coords)
    len_b = len(rec_b.seq_data_coords)
    if len_a == 0 or len_b == 0:
        return False

    sub_gene_cap = (
        median_ref_length * _SUB_GENE_FRACTION
        if median_ref_length is not None else None
    )
    if sub_gene_cap is not None and (len_a >= sub_gene_cap or len_b >= sub_gene_cap):
        return False

    # Containment without an edge touch in either direction = pseudogenic
    # buried fragment, not an alt-cassette. Defer to Path B.
    if not in_established_group:
        if (rec_a.seq_data_coords <= rec_b.seq_data_coords
                and not _edge_touches(rec_a, rec_b)):
            return False
        if (rec_b.seq_data_coords <= rec_a.seq_data_coords
                and not _edge_touches(rec_b, rec_a)):
            return False

    msa_lo = max(rec_a.start, rec_b.start)
    msa_hi = min(rec_a.end, rec_b.end)
    if msa_hi <= msa_lo:
        return False
    if not in_established_group:
        larger_span = max(rec_a.end - rec_a.start, rec_b.end - rec_b.start)
        if larger_span > 0 and (msa_hi - msa_lo) / larger_span < _MIN_PAIR_SPAN_OVERLAP:
            return False

    a_in = {c for c in rec_a.seq_data_coords if msa_lo <= c < msa_hi}
    b_in = {c for c in rec_b.seq_data_coords if msa_lo <= c < msa_hi}
    if len(a_in) < _MIN_TRIMMED_DATA_COLS or len(b_in) < _MIN_TRIMMED_DATA_COLS:
        return False

    smaller_in = min(len(a_in), len(b_in))
    if not in_established_group:
        if smaller_in / max(len(a_in), len(b_in)) < 0.50:
            return False
    if len(a_in & b_in) / smaller_in < _MIN_CASSETTE_OVERLAP:
        return False

    pair_min = min(rec_a.min_data_col, rec_b.min_data_col)
    if not (bool(cluster_members) and any(
            m is not rec_a and m is not rec_b
            and m.seq_data_coords
            and min(m.seq_data_coords) < pair_min
            for m in cluster_members)):
        return False

    full_ratio = min(len_a, len_b) / max(len_a, len_b)
    if full_ratio < 0.50:
        _dbg("    => RESCUED cassette pair %s vs %s "
             "(size_ratio %.2f -> %.2f)",
             _bare(rec_a.node), _bare(rec_b.node),
             full_ratio, smaller_in / max(len(a_in), len(b_in)))
    return True


def _is_cassette_of_any(rec, cluster_members, median_ref_length=None,
                         in_established_group=False):
    """Return True if rec is a cassette of any member in cluster_members."""
    return any(
        _is_cassette_pair(rec, m, median_ref_length, cluster_members,
                          in_established_group=in_established_group)
        for m in cluster_members
    )


def _cassette_partners(rec, cluster_members, median_ref_length=None,
                        in_established_group=False):
    """Return the subset of cluster_members that cassette-pair with rec."""
    return [
        m for m in cluster_members
        if _is_cassette_pair(rec, m, median_ref_length, cluster_members,
                             in_established_group=in_established_group)
    ]


def _col_extent(recs):
    """Return (min_col, max_col) over recs that have data, else (None, None)."""
    lo = hi = None
    for rec in recs:
        if not rec.seq_data_coords:
            continue
        if lo is None or rec.min_data_col < lo:
            lo = rec.min_data_col
        if hi is None or rec.max_data_col > hi:
            hi = rec.max_data_col
    return lo, hi


def _classify_cassette_groups(cassette_groups, shared_recs):
    """Split groups into terminal (N/C-term) and internal.
    Returns (terminal[(group,label)], internal[groups])."""
    if not shared_recs:
        return [], list(cassette_groups)

    shared_min, shared_max = _col_extent(shared_recs)
    if shared_min is None:
        return [], list(cassette_groups)

    terminal = []
    internal = []
    for grp in cassette_groups:
        grp_min, grp_max = _col_extent(grp)
        if grp_min is None:
            internal.append(grp)
            continue

        is_n_terminal = grp_min <= shared_min
        is_c_terminal = grp_max >= shared_max
        if is_n_terminal or is_c_terminal:
            label = "N-terminal" if is_n_terminal else "C-terminal"
            terminal.append((grp, label))
        else:
            internal.append(grp)

    return terminal, internal


# ---- Speedbump detection -------------------------------------------------

def _is_mxe_speedbump(rec, current_cluster, cluster_coords, median_ref_length,
                      current_direction):
    """True if rec is a small pseudogenic MXE remnant to step over: sub-gene,
    no new cols, fails direction check vs every member, has a same-strand
    genomic neighbor, and smaller than median of overlapping members."""
    if rec.genomic_start is None:
        return False

    len_r = len(rec.seq_data_coords)
    if len_r == 0:
        return True

    if median_ref_length is not None and len_r >= median_ref_length * _SUB_GENE_FRACTION:
        return False

    new_cols = rec.seq_data_coords - cluster_coords
    if len(new_cols) > max(3, len_r * 0.10):
        return False

    for member in current_cluster:
        d = determine_direction(
            rec.start, rec.end,
            member.start, member.end,
            current_direction,
        )
        if d is not None:
            return False

    overlapping_sizes = []
    has_genomic_neighbor = False
    for member in current_cluster:
        ov = len(rec.seq_data_coords & member.seq_data_coords)
        if ov == 0:
            continue
        overlapping_sizes.append(len(member.seq_data_coords))
        if (member.genomic_start is not None
                and member.parent == rec.parent
                and member.strand == rec.strand
                and abs(member.genomic_start - rec.genomic_start) >= _MIN_INTRON_BP):
            has_genomic_neighbor = True

    if not has_genomic_neighbor or not overlapping_sizes:
        return False

    overlapping_sizes.sort()
    median_neighbor = overlapping_sizes[len(overlapping_sizes) // 2]
    if len_r >= median_neighbor * 0.75:
        return False

    return True


# ---- Wall enforcement ----------------------------------------------------

def _has_wall_between(wall_positions, left, right) -> bool:
    """Return True if any wall position exists strictly between left and right."""
    if not wall_positions:
        return False
    if left >= right:
        left, right = right, left
    i = bisect.bisect_right(wall_positions, left)
    return i < len(wall_positions) and wall_positions[i] < right


# ---- Virtual-module detection (Path A promotion) ------------------------

def _is_virtual_module_partner(rec, cluster_members):
    """True if rec genomically overlaps any member (same parent/strand).
    Promotes split-alignment hits into Path A despite MSA-space distance."""
    if rec.genomic_start is None:
        return False
    rec_span = len(rec.seq_data_coords) * 3
    if rec.strand == "+":
        rec_lo, rec_hi = rec.genomic_start, rec.genomic_start + rec_span
    elif rec.strand == "-":
        rec_lo, rec_hi = rec.genomic_start - rec_span, rec.genomic_start
    else:
        return False

    for m in cluster_members:
        if m.genomic_start is None:
            continue
        if m.parent != rec.parent or m.strand != rec.strand:
            continue
        m_span = len(m.seq_data_coords) * 3
        if m.strand == "+":
            m_lo, m_hi = m.genomic_start, m.genomic_start + m_span
        else:
            m_lo, m_hi = m.genomic_start - m_span, m.genomic_start
        if rec_lo < m_hi and m_lo < rec_hi:
            return True
    return False


# ---- Frontier monotonicity (cassette short-circuit guard) --------------

def _at_frontier_position(rec, frontier_rec):
    """rec's MSA range fits inside frontier's (gpos -> MSA monotonicity)."""
    return rec.start >= frontier_rec.start and rec.end <= frontier_rec.end


def _chain_step_ok(peek, prev):
    """Same-gene forward step: MSA-forward, or cassette-overlap >= 50%."""
    if peek.end > prev.end:
        return True
    overlap_start = max(peek.start, prev.start)
    overlap_end = min(peek.end, prev.end)
    if overlap_end <= overlap_start:
        return False
    overlap = overlap_end - overlap_start
    smaller = min(peek.end - peek.start, prev.end - prev.start)
    if smaller <= 0:
        return False
    return overlap / smaller >= 0.50


def _lookahead_extends_walk(rec, idx, strand_ids, frontier_rec,
                             max_id_distance):
    """Walk forward from rec; True if some peek extends past frontier.
    ID-distant peeks are skipped as interleavers, not chain terminators."""
    rec_id = rec.get_first_id()
    frontier_end = frontier_rec.end
    rec_id_set = {rec_id}
    prev = rec
    for j in range(idx + 1, len(strand_ids)):
        peek = strand_ids[j]
        if peek.parent != rec.parent or peek.strand != rec.strand:
            break
        if get_min_distance(rec_id_set, peek.ids) > max_id_distance:
            continue  # interleaver from another locus; step over it
        if not _chain_step_ok(peek, prev):
            break
        if peek.end - frontier_end >= _MIN_LOOKAHEAD_EXTENSION:
            return True
        prev = peek
    return False


def _chain_completes_to_frontier_end(rec, idx, strand_ids, frontier_rec,
                                      max_id_distance,
                                      max_internal_gap=_MIN_LOOKAHEAD_EXTENSION,
                                      end_tol=_CONTAINMENT_EDGE_TOL):
    """Terminal-alt cassette case: True if the forward chain tiles
    contiguously (no large MSA gap) AND reaches the frontier's end.
    Rejects discontinuous runs and short outside partial copies."""
    frontier_end = frontier_rec.end
    rec_id_set = {rec.get_first_id()}
    if rec.end >= frontier_end - end_tol:
        return True
    prev = rec
    for j in range(idx + 1, len(strand_ids)):
        peek = strand_ids[j]
        if peek.parent != rec.parent or peek.strand != rec.strand:
            break
        if get_min_distance(rec_id_set, peek.ids) > max_id_distance:
            continue  # interleaver from another locus; step over it
        if not _chain_step_ok(peek, prev):
            break
        if peek.start - prev.end > max_internal_gap:
            return False  # chain has a hole; not a clean re-tile
        if peek.end >= frontier_end - end_tol:
            return True
        prev = peek
    return False


# ---- Two-axis classification --------------------------------------------

def classify_candidate(
    rec, cluster_members, cluster_coords, frontier_rec, current_direction,
    max_gap, max_candidate_overlap, min_new_fraction, min_new_coverage,
    median_ref_length,
):
    """Returns (extends, overlaps, direction, metrics). extends requires
    direction + past-frontier new content (interior gap-fill doesn't
    count). VM rescue promotes genomic-overlap partners to Path A."""
    overlap_cols = rec.seq_data_coords & cluster_coords
    overlap_vs_cand = len(overlap_cols) / max(1, len(rec.seq_data_coords))
    overlap_vs_cluster = len(overlap_cols) / max(1, len(cluster_coords))
    candidate_overlap = max(overlap_vs_cand, overlap_vs_cluster)
    overlaps = candidate_overlap >= max_candidate_overlap

    cluster_overlap = get_overlap(
        rec.start, rec.end, frontier_rec.start, frontier_rec.end, -(max_gap) + 1,
    )
    direction = None
    if rec.start == frontier_rec.start and rec.end == frontier_rec.end:
        direction = current_direction
    elif cluster_overlap:
        direction = determine_direction(
            rec.start, rec.end, frontier_rec.start, frontier_rec.end,
            current_direction,
        )

    # New content = cols past the cluster's frontier in the direction.
    if direction == "forward" and cluster_coords:
        frontier_col = max(cluster_coords)
        new_cols = {c for c in rec.seq_data_coords if c > frontier_col}
    elif direction == "reverse" and cluster_coords:
        frontier_col = min(cluster_coords)
        new_cols = {c for c in rec.seq_data_coords if c < frontier_col}
    else:
        new_cols = set()
    new_fraction = len(new_cols) / max(1, len(rec.seq_data_coords))
    new_coverage = (
        len(new_cols) / median_ref_length if median_ref_length else 0.0
    )
    has_new_content = (
        new_fraction >= min_new_fraction or new_coverage >= min_new_coverage
    )

    extends = (direction is not None) and has_new_content

    virtual_module_promoted = False
    if not extends and not overlaps:
        # VM rescue: no MSA overlap, so use full non-overlap as signal.
        vm_new = rec.seq_data_coords - cluster_coords
        vm_new_frac = len(vm_new) / max(1, len(rec.seq_data_coords))
        vm_new_cov = (
            len(vm_new) / median_ref_length if median_ref_length else 0.0
        )
        vm_has_new = (
            vm_new_frac >= min_new_fraction or vm_new_cov >= min_new_coverage
        )
        if vm_has_new and _is_virtual_module_partner(rec, cluster_members):
            direction = current_direction
            extends = True
            virtual_module_promoted = True

    metrics = {}
    if _log_enabled:
        metrics = {
            "overlap_cols": len(overlap_cols),
            "overlap_vs_cand": overlap_vs_cand,
            "overlap_vs_cluster": overlap_vs_cluster,
            "candidate_overlap": candidate_overlap,
            "new_fraction": new_fraction,
            "new_coverage": new_coverage,
            "has_new_content": has_new_content,
            "virtual_module": virtual_module_promoted,
        }
    return extends, overlaps, direction, metrics


# ---- Path C gates --------------------------------------------------------

def _is_contained_fragment(rec, frontier_rec, fragment_ratio):
    """True if rec is a small data-subset of frontier (Path C first gate)."""
    if not (rec.start >= frontier_rec.start and rec.end <= frontier_rec.end):
        return False
    cand_len = len(rec.seq_data_coords)
    curr_len = len(frontier_rec.seq_data_coords)
    if curr_len == 0:
        return False
    if not rec.seq_data_coords.issubset(frontier_rec.seq_data_coords):
        return False
    return (cand_len / curr_len) < fragment_ratio


def _data_block_summary(rec):
    """Returns (count, min, max, max_gap, gap_left, gap_right) for diagnostics."""
    cols = sorted(rec.seq_data_coords)
    if not cols:
        return (0, None, None, 0, None, None)
    if len(cols) == 1:
        return (1, cols[0], cols[0], 0, None, None)
    max_gap = 0
    gap_left = None
    gap_right = None
    prev = cols[0]
    for c in cols[1:]:
        d = c - prev
        if d > max_gap:
            max_gap = d
            gap_left = prev
            gap_right = c
        prev = c
    return (len(cols), cols[0], cols[-1], max_gap, gap_left, gap_right)


def _container_overhang(contained_rec, container_rec):
    """Return (left, right): container data cols outside contained's extent.
    Data-col space, so internal-gap stretches in joined X&&Y records collapse."""
    if not contained_rec.seq_data_coords:
        return (0, 0)
    cmin = contained_rec.min_data_col
    cmax = contained_rec.max_data_col
    left = 0
    right = 0
    for c in container_rec.seq_data_coords:
        if c < cmin:
            left += 1
        elif c > cmax:
            right += 1
    return (left, right)


def _edge_touches(contained_rec, container_rec):
    """True if either-side overhang is within _CONTAINMENT_EDGE_TOL data cols."""
    left, right = _container_overhang(contained_rec, container_rec)
    return left <= _CONTAINMENT_EDGE_TOL or right <= _CONTAINMENT_EDGE_TOL


def _reverse_contained_union_size(rec, members_meta):
    """Union of data cols across members that rec reverse-contains."""
    rec_cols = rec.seq_data_coords
    if not rec_cols:
        return 0
    union = set()
    for m in members_meta:
        m_rec = m.rec
        if m_rec is rec or not m_rec.seq_data_coords:
            continue
        if (m_rec.start >= rec.start and m_rec.end <= rec.end
                and m_rec.seq_data_coords.issubset(rec_cols)):
            union |= m_rec.seq_data_coords
    return len(union)


def _find_containment(rec, members_meta):
    """Return (member_rec, "forward"|"reverse", smaller/larger) or None.
    Prefers an edge-touching container (Dscam-array case)."""
    rec_cols = rec.seq_data_coords
    rec_len = len(rec_cols)
    if rec_len == 0:
        return None
    fallback = None
    for m in members_meta:
        m_rec = m.rec
        m_cols = m_rec.seq_data_coords
        m_len = len(m_cols)
        if m_len == 0:
            continue
        if (rec.start >= m_rec.start and rec.end <= m_rec.end
                and rec_cols.issubset(m_cols)):
            match = (m_rec, "forward", rec_len / m_len)
            if _edge_touches(rec, m_rec):
                return match
            if fallback is None:
                fallback = match
            continue
        if (m_rec.start >= rec.start and m_rec.end <= rec.end
                and m_cols.issubset(rec_cols)):
            match = (m_rec, "reverse", m_len / rec_len)
            if _edge_touches(m_rec, rec):
                return match
            if fallback is None:
                fallback = match
    return fallback


def _cassette_rep_window(member, members_meta):
    """Rep window [start, end) for member's cassette group, else None."""
    gid = member.cassette_group
    if gid is None:
        return None
    siblings = [m.rec for m in members_meta if m.cassette_group == gid]
    if len(siblings) < 2:
        return None
    is_minus = any(r.strand == "-" for r in siblings)
    rep = sorted(
        siblings,
        key=lambda r: r.genomic_start if r.genomic_start is not None else 0,
        reverse=is_minus,
    )[0]
    return rep.start, rep.end


def _paralog_check(rec, m_rec, m_coords, len_r, max_candidate_overlap):
    """Paralog check vs one member. Skipped only when rec is a serial
    next exon (forward-extends past m with substantial new content)."""
    overlap = rec.seq_data_coords & m_coords
    if (m_rec.max_data_col is not None and rec.max_data_col is not None
            and rec.max_data_col >= m_rec.max_data_col + _MIN_LOOKAHEAD_EXTENSION):
        new_past = len_r - len(overlap)
        if new_past >= len_r * _SERIAL_NEW_FRACTION:
            return False
    if not overlap:
        return False
    ov_vs_rec = len(overlap) / max(1, len_r)
    if ov_vs_rec < _PAIRWISE_FRAGMENT_GUARD:
        return False
    ov_vs_member = len(overlap) / max(1, len(m_coords))
    return min(ov_vs_rec, ov_vs_member) >= max_candidate_overlap


def _has_paralog_overlap(rec, members_meta, max_candidate_overlap):
    """rec mutually overlaps any member as a paralog; cassette members windowed."""
    len_r = len(rec.seq_data_coords)
    rescued_by_window = None
    for member in members_meta:
        m_rec = member.rec
        full_coords = m_rec.seq_data_coords
        window = _cassette_rep_window(member, members_meta)
        if window is None:
            if _paralog_check(rec, m_rec, full_coords, len_r, max_candidate_overlap):
                return True
            continue
        lo, hi = window
        windowed_coords = {c for c in full_coords if lo <= c < hi}
        if not windowed_coords:
            continue
        windowed_fires = _paralog_check(
            rec, m_rec, windowed_coords, len_r, max_candidate_overlap)
        if windowed_fires:
            return True
        if rescued_by_window is None and _paralog_check(
                rec, m_rec, full_coords, len_r, max_candidate_overlap):
            rescued_by_window = (m_rec, len(full_coords), len(windowed_coords),
                                 lo, hi)
    if rescued_by_window is not None:
        m_rec, full_len, win_len, _lo, _hi = rescued_by_window
        _dbg("    => RESCUED paralog vs %s (%d -> %d cols)",
             _bare(m_rec.node), full_len, win_len)
    return False


# ---- Cassette group bookkeeping during the loop ------------------------

def _assign_cassette_group(new_member, partner_members, members_meta):
    """Assign or merge a cassette group ID for new_member + partners. Returns the ID."""
    partner_ids = {id(m.rec): m for m in members_meta}
    partner_metas = [partner_ids[id(p)] for p in partner_members
                     if id(p) in partner_ids]

    existing = {m.cassette_group for m in partner_metas
                if m.cassette_group is not None}

    if not existing:
        used = {m.cassette_group for m in members_meta
                if m.cassette_group is not None}
        new_id = 0
        while new_id in used:
            new_id += 1
        for m in partner_metas:
            m.cassette_group = new_id
        new_member.cassette_group = new_id
        return new_id

    target = min(existing)
    for m in members_meta:
        if m.cassette_group is not None and m.cassette_group in existing:
            m.cassette_group = target
    for m in partner_metas:
        if m.cassette_group is None:
            m.cassette_group = target
    new_member.cassette_group = target
    return target


def _build_cassette_groups(members_meta):
    """Group members by cassette_group ID, sorted in reading order.
    Singletons dropped."""
    by_group = defaultdict(list)
    for m in members_meta:
        if m.cassette_group is None:
            continue
        by_group[m.cassette_group].append(m.rec)

    groups = []
    for gid in sorted(by_group):
        recs = by_group[gid]
        if len(recs) < 2:
            continue
        is_minus = any(r.strand == "-" for r in recs)
        recs_sorted = sorted(
            recs,
            key=lambda r: r.genomic_start if r.genomic_start is not None else 0,
            reverse=is_minus,
        )
        groups.append(recs_sorted)
    return groups


def _coalesce_split_fragments(grp):
    """Coalesce intron-split fragments into variant-units.
    Consecutive sorted members with mutually-disjoint data cols are tiling
    pieces of one variant (cassettes share their slot columns; disjoint
    pieces with no intervening variant are intron-split fragments)."""
    n = len(grp)
    if n < 2:
        return [[r] for r in grp]

    parent = list(range(n))
    comp = {i: [i] for i in range(n)}  # root -> member indices

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            comp[rb].extend(comp.pop(ra))

    for i in range(n - 1):
        a = grp[i]
        b = grp[i + 1]
        if not a.seq_data_coords or not b.seq_data_coords:
            continue
        if a.parent != b.parent or a.strand != b.strand:
            continue
        if len(a.seq_data_coords & b.seq_data_coords) > _CONTAINMENT_EDGE_TOL:
            continue
        # b must be disjoint from every member already chained with a.
        if any(len(grp[k].seq_data_coords & b.seq_data_coords) > _CONTAINMENT_EDGE_TOL
               for k in comp[find(i)]):
            continue
        union(i, i + 1)

    units_by_root = defaultdict(list)
    for i in range(n):
        units_by_root[find(i)].append(grp[i])
    # Order units by earliest position they contain (preserves reading order).
    order = sorted(units_by_root.keys(),
                   key=lambda r: min(grp.index(m) for m in units_by_root[r]))
    return [units_by_root[r] for r in order]


def _detect_paralog_lanes(expand_groups):
    """Return paralog lanes if cassette groups form linked transcript paths.
    Requires equal unit counts per group and mutually gpos-disjoint lanes
    (paired by gpos sort index across groups). Returns lanes sorted by min
    gpos (earliest = base), or None if linkage preconditions fail."""
    if not expand_groups:
        return None
    sizes = [len(grp_units) for grp_units, _ in expand_groups]
    if len(set(sizes)) > 1 or sizes[0] < 2:
        return None
    n_lanes = sizes[0]

    def _unit_gpos_min(unit):
        gs = [r.genomic_start for r in unit if r.genomic_start is not None]
        return min(gs) if gs else 0

    def _unit_gpos_max(unit):
        gs = [r.genomic_start for r in unit if r.genomic_start is not None]
        return max(gs) if gs else 0

    sorted_groups = [
        sorted(grp_units, key=_unit_gpos_min)
        for grp_units, _ in expand_groups
    ]

    lanes = [
        [sorted_groups[g][i] for g in range(len(expand_groups))]
        for i in range(n_lanes)
    ]

    lane_ranges = []
    for lane in lanes:
        gs_min = min(_unit_gpos_min(u) for u in lane)
        gs_max = max(_unit_gpos_max(u) for u in lane)
        lane_ranges.append((gs_min, gs_max))

    order = sorted(range(n_lanes), key=lambda i: lane_ranges[i][0])
    for k in range(len(order) - 1):
        i = order[k]
        j = order[k + 1]
        if lane_ranges[i][1] >= lane_ranges[j][0]:
            return None  # overlapping -> alt-splice mode

    return [lanes[i] for i in order]


def _flag_cassette_pseudogenes(cassette_groups):
    """Bare names of cassette members < ratio * group max (post-coalesce)."""
    flagged = set()
    for grp in cassette_groups:
        if len(grp) < 2:
            continue
        units = _coalesce_split_fragments(grp)
        unit_sizes = [
            sum(len(r.seq_data_coords) for r in u) for u in units
        ]
        max_size = max(unit_sizes)
        if max_size == 0:
            continue
        threshold = max_size * _CASSETTE_PSEUDOGENE_RATIO
        for unit, total in zip(units, unit_sizes):
            if total < threshold:
                flagged.update(_bare(r.node) for r in unit)
    return flagged


# ---- Subset-fragment eviction (post-loop) -------------------------------

def _evict_subset_fragments(members_meta, median_ref_length):
    """Drop sub-gene members whose data cols are largely subsets of larger
    same-strand members at distinct loci. Cassette-group siblings protected."""
    n = len(members_meta)
    if n < 2:
        return members_meta

    order = sorted(range(n), key=lambda k: len(members_meta[k].rec.seq_data_coords))
    sorted_meta = [members_meta[k] for k in order]

    buckets: Dict[Tuple, List[int]] = defaultdict(list)
    for idx, mem in enumerate(sorted_meta):
        rec = mem.rec
        if rec.parent is None or rec.genomic_start is None:
            continue
        buckets[(rec.parent, rec.strand)].append(idx)

    evict_sorted_idx: Set[int] = set()
    for idx_list in buckets.values():
        for pos_a, idx_a in enumerate(idx_list):
            if idx_a in evict_sorted_idx:
                continue
            mem_a = sorted_meta[idx_a]
            rec_a = mem_a.rec
            len_a = len(rec_a.seq_data_coords)
            if len_a == 0:
                continue
            if median_ref_length is not None and len_a >= median_ref_length * _SUB_GENE_FRACTION:
                continue
            for idx_b in idx_list[pos_a + 1:]:
                if idx_b in evict_sorted_idx:
                    continue
                mem_b = sorted_meta[idx_b]
                rec_b = mem_b.rec
                len_b = len(rec_b.seq_data_coords)
                if len_b <= len_a:
                    continue
                if abs(rec_a.genomic_start - rec_b.genomic_start) < _MIN_INTRON_BP:
                    continue
                if (mem_a.cassette_group is not None
                        and mem_b.cassette_group == mem_a.cassette_group):
                    _dbg("  SKIP eviction of %s vs %s -- same cassette group",
                         _bare(rec_a.node), _bare(rec_b.node))
                    continue
                shared = len(rec_a.seq_data_coords & rec_b.seq_data_coords)
                if shared / len_a >= _FRAGMENT_SUBSET_THRESHOLD:
                    evict_sorted_idx.add(idx_a)
                    _dbg("  EVICT subset fragment %s (%d cols, gstart=%s)"
                         " -- %.0f%% contained in %s (%d cols, gstart=%s)",
                         _bare(rec_a.node), len_a, rec_a.genomic_start,
                         (shared / len_a) * 100,
                         _bare(rec_b.node), len_b, rec_b.genomic_start)
                    break

    if not evict_sorted_idx:
        return members_meta
    evict_orig = {order[i] for i in evict_sorted_idx}
    return [m for i, m in enumerate(members_meta) if i not in evict_orig]


# ---- CSV emission --------------------------------------------------------

def _filter_monotonic_shared(focal_recs, shared_recs, strand):
    """Drop shared recs whose gpos breaks genomic<->MSA monotonicity
    against the isoform's focal (cassette) members. A constitutive member
    that is genomically out of order for a given variant's cassette choice
    belongs to a different isoform (its own copy is recovered downstream)."""
    usable_focal = [
        r for r in focal_recs
        if r.genomic_start is not None and r.seq_data_coords
    ]
    kept = []
    for s in shared_recs:
        if s.genomic_start is None or not s.seq_data_coords:
            kept.append(s)
            continue
        ok = True
        for f in usable_focal:
            if s.max_data_col < f.min_data_col:
                s_first = True
            elif f.max_data_col < s.min_data_col:
                s_first = False
            else:
                continue
            if strand == "-":
                gpos_ok = (s.genomic_start > f.genomic_start) == s_first
            else:
                gpos_ok = (s.genomic_start < f.genomic_start) == s_first
            if not gpos_ok:
                ok = False
                break
        if ok:
            kept.append(s)
    return kept


def _build_isoform_rows(gene, cluster_index, members_meta, cassette_groups,
                         cluster_coverage, ambiguous_positions,
                         ambiguous_fraction, cassette_pseudogenes=None):
    """Build IsoformRows for a cluster.
    Base row = shared + each group's base rep (earliest non-pseudogenic).
    Per non-base variant: shared + other groups' base reps + that variant.
    Identical iso_nodes sets dedupe via `emitted`."""
    all_node_names = sorted({_bare(m.rec.node) for m in members_meta})
    cassette_pseudogenes = cassette_pseudogenes or set()

    if not cassette_groups:
        base_tag = "" if cassette_pseudogenes & set(all_node_names) else ""
        return [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(members_meta),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=all_node_names,
            pseudo_tag=base_tag,
            label="",
        )]

    # < 2 non-pseudogenic survivors -> no MXE; survivor goes constitutive.
    expanded_groups = []
    dissolved_groups = []
    for grp in cassette_groups:
        valid_count = sum(
            1 for r in grp if _bare(r.node) not in cassette_pseudogenes
        )
        if valid_count >= 2:
            expanded_groups.append(grp)
        else:
            dissolved_groups.append(grp)

    expanded_cassette_names = {
        _bare(rec.node) for grp in expanded_groups for rec in grp
    }
    dissolved_pseudo_names = {
        _bare(rec.node)
        for grp in dissolved_groups for rec in grp
        if _bare(rec.node) in cassette_pseudogenes
    }
    excluded_from_shared = expanded_cassette_names | dissolved_pseudo_names

    shared_names = [
        n for n in all_node_names if n not in excluded_from_shared
    ]
    shared_recs = [
        m.rec for m in members_meta
        if _bare(m.rec.node) not in excluded_from_shared
    ]

    _strand = members_meta[0].rec.strand if members_meta else "+"
    _rec_by_name = {_bare(m.rec.node): m.rec for m in members_meta}

    def _shared_for(focal_names):
        """Shared names kept for an isoform with the given focal members,
        dropping any that break genomic monotonicity against them."""
        focal_recs = [_rec_by_name[n] for n in focal_names
                      if n in _rec_by_name]
        kept = _filter_monotonic_shared(focal_recs, shared_recs, _strand)
        return {_bare(r.node) for r in kept}

    terminal_groups, internal_groups = _classify_cassette_groups(
        expanded_groups, shared_recs,
    )

    # (variant_units, label): each unit is one biological variant
    # (single-rec MXE, or multi-rec coalesced split fragments).
    expand_groups = []
    for grp, label in terminal_groups:
        expand_groups.append((_coalesce_split_fragments(grp), label))
    for grp in internal_groups:
        expand_groups.append((_coalesce_split_fragments(grp), "MXE"))

    def _unit_names(unit):
        return [_bare(r.node) for r in unit]

    def _unit_is_pseudogenic(unit):
        # All-or-nothing: split fragments are flagged as a pool.
        return all(_bare(r.node) in cassette_pseudogenes for r in unit)

    # Paralog lanes: gpos-disjoint variant pairings -> pick all positions
    # from one paralog. Else per-variant (alt-splice) emission.
    lanes = _detect_paralog_lanes(expand_groups)

    if lanes is not None:
        base_units = list(lanes[0])
    else:
        # Per-variant mode: base = earliest non-pseudogenic, fallback to first.
        base_units = []
        for grp_units, _label in expand_groups:
            rep = None
            for u in grp_units:
                if not _unit_is_pseudogenic(u):
                    rep = u
                    break
            if rep is None and grp_units:
                rep = grp_units[0]
            base_units.append(rep)
    base_unit_names = []
    for u in base_units:
        if u is not None:
            base_unit_names.extend(_unit_names(u))

    rows = []
    iso_counter = 0
    emitted = set()

    # Emit base row first so suffix=None always maps to the canonical combo.
    if expand_groups and base_units and base_units[0] is not None:
        iso_nodes = sorted(
            _shared_for(base_unit_names) | set(base_unit_names))
        row_key = tuple(iso_nodes)
        emitted.add(row_key)
        row_tag = "" if _unit_is_pseudogenic(base_units[0]) else ""
        rows.append(IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(iso_nodes),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=iso_nodes,
            pseudo_tag=row_tag,
            label=expand_groups[0][1],
        ))
        iso_counter = 1
    elif dissolved_groups and shared_names:
        # Dissolved-only: every group collapsed to a single survivor. Emit
        # shared_names as constitutive base row (survivors in, pseudos out).
        iso_nodes = sorted(shared_names)
        emitted.add(tuple(iso_nodes))
        rows.append(IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(iso_nodes),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=iso_nodes,
            pseudo_tag="",
            label="",
        ))
        iso_counter = 1

    # Non-base rows: lane mode substitutes all of a lane's units at once;
    # per-variant mode substitutes one position at a time.
    if lanes is not None:
        for lane in lanes[1:]:
            focal_names = []
            for u in lane:
                focal_names.extend(_unit_names(u))
            iso_nodes = sorted(_shared_for(focal_names) | set(focal_names))
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            row_tag = "" if all(
                _unit_is_pseudogenic(u) for u in lane
            ) else ""
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag=row_tag,
                label=expand_groups[0][1] if expand_groups else "",
            ))
            iso_counter += 1
        expand_groups_for_substitution = []
    else:
        expand_groups_for_substitution = expand_groups

    for gi, (grp_units, label) in enumerate(expand_groups_for_substitution):
        if base_units[gi] is None:
            continue
        other_unit_names = []
        for j in range(len(expand_groups_for_substitution)):
            if j == gi or base_units[j] is None:
                continue
            other_unit_names.extend(_unit_names(base_units[j]))
        for unit in grp_units:
            if unit is base_units[gi]:
                continue  # already emitted as base
            focal_names = _unit_names(unit)
            combined_focal = set(other_unit_names) | set(focal_names)
            iso_nodes = sorted(
                _shared_for(combined_focal) | combined_focal
            )
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            row_tag = "" if _unit_is_pseudogenic(unit) else ""
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag=row_tag,
                label=label,
            ))
            iso_counter += 1

    # Fragment-row default focals = base unit names (flat).
    default_focal_names = base_unit_names

    for grp in dissolved_groups:
        # Pseudogenic substitutes for the survivor in the fragment row; drop
        # the survivor from shared so the row doesn't carry both.
        survivor_names = {
            _bare(r.node) for r in grp
            if _bare(r.node) not in cassette_pseudogenes
        }
        for rec in grp:
            if _bare(rec.node) not in cassette_pseudogenes:
                continue
            iso_node_set = set(shared_names) - survivor_names
            iso_node_set.update(default_focal_names)
            iso_node_set.add(_bare(rec.node))
            iso_nodes = sorted(iso_node_set)
            row_key = tuple(iso_nodes)
            if row_key in emitted:
                continue
            emitted.add(row_key)
            rows.append(IsoformRow(
                gene=gene,
                cluster_index=cluster_index,
                isoform_suffix=None if iso_counter == 0 else iso_counter,
                count=len(iso_nodes),
                coverage=cluster_coverage,
                ambiguous_positions=ambiguous_positions,
                ambiguous_fraction=ambiguous_fraction,
                nodes=iso_nodes,
                pseudo_tag="",
                label="",
            ))
            iso_counter += 1

    if not rows:
        return [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(all_node_names),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=all_node_names,
            pseudo_tag="",
            label="",
        )]

    # Base row is the anchor others diff against; label BASE only when
    # alternatives exist (lone row stays constitutive).
    if len(rows) > 1:
        for row in rows:
            if row.isoform_suffix is None:
                row.label = "BASE"
                break

    return rows


def _compute_ambiguity(members_meta, cluster_data_cols):
    """Return (ambiguous_positions, ambiguous_fraction) for cluster_data_cols."""
    total = len(cluster_data_cols)
    if total == 0:
        return 0, 0.0
    ambig = 0
    for col in cluster_data_cols:
        residues = set()
        support = 0
        for m in members_meta:
            seq = m.rec.seq
            if col < len(seq):
                aa = seq[col]
                if aa != "-":
                    residues.add(aa)
                    support += 1
        if support >= 2 and len(residues) > 1:
            ambig += 1
    return ambig, ambig / total


def finalize_cluster(
    cluster_index, members_meta, current_indices, ref_coords,
    cluster_results, kicks, req_seq_coverage, median_ref_length, gene,
):
    """Evict fragments, score, emit rows. Returns next cluster_index."""
    all_node_names = sorted({_bare(m.rec.node) for m in members_meta})
    _dbg("finalize_cluster(index=%d, members=%d): %s",
         cluster_index, len(members_meta), "; ".join(all_node_names))

    if len(members_meta) >= 2:
        _dbg("  finalize_cluster entry: %d members (append order): %s",
             len(members_meta),
             "; ".join(
                 "%s[MSA %d-%d, %d cols, gstart=%s]" % (
                     _bare(m.rec.node),
                     m.rec.start, m.rec.end, len(m.rec.seq_data_coords),
                     m.rec.genomic_start,
                 )
                 for m in members_meta
             ))

        members_meta = _evict_subset_fragments(members_meta, median_ref_length)

        if len(members_meta) < 2:
            if not members_meta:
                return cluster_index
            return finalize_cluster(
                cluster_index, members_meta,
                {i for m in members_meta for i in m.rec.ids},
                ref_coords, cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )

        # Re-derive from survivors; loop's cluster_coords may include evicted.
        cluster_data_cols = set()
        for m in members_meta:
            cluster_data_cols.update(m.rec.seq_data_coords)

        ambiguous_positions, ambiguous_fraction = _compute_ambiguity(
            members_meta, cluster_data_cols,
        )

        cluster_coverage = (
            len(cluster_data_cols.intersection(ref_coords)) / median_ref_length
        )
        id_min = min(current_indices)
        id_max = max(current_indices)

        cassette_groups = _build_cassette_groups(members_meta)

        cassette_pseudogenes = _flag_cassette_pseudogenes(cassette_groups)
        if cassette_pseudogenes:
            _dbg("  cassette pseudogenes (< %.2f * group max): %s",
                 _CASSETTE_PSEUDOGENE_RATIO,
                 "; ".join(sorted(cassette_pseudogenes)))

        if cassette_groups:
            _dbg("  cassette groups: %d", len(cassette_groups))
            for gi, grp in enumerate(cassette_groups):
                _dbg("    group %d: %s", gi,
                     "; ".join(_bare(r.node) for r in grp))

        # Full NODE_ names so consumers can match ClusterResult.node_set.
        cassette_group_names = [
            [r.node for r in grp] for grp in cassette_groups
        ]
        isoform_rows = _build_isoform_rows(
            gene, cluster_index, members_meta, cassette_groups,
            cluster_coverage, ambiguous_positions, ambiguous_fraction,
            cassette_pseudogenes=cassette_pseudogenes,
        )

        cluster_results.append(ClusterResult(
            members=members_meta,
            id_range=(id_min, id_max),
            coverage=cluster_coverage,
            cassette_groups=cassette_group_names,
            isoform_rows=isoform_rows,
        ))
        return cluster_index + 1

    # Singleton.
    only = members_meta[0]
    only_rec = only.rec
    only_name = _bare(only_rec.node)
    cluster_coverage = (
        len(only_rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
    )
    if cluster_coverage > req_seq_coverage:
        _dbg("  singleton %s: coverage=%.4f > %.2f -> KEEP",
             only_name, cluster_coverage, req_seq_coverage)
        id_min = min(current_indices)
        id_max = max(current_indices)
        isoform_rows = [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=1,
            coverage=cluster_coverage,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=[only_name],
        )]
        cluster_results.append(ClusterResult(
            members=members_meta,
            id_range=(id_min, id_max),
            coverage=cluster_coverage,
            cassette_groups=[],
            isoform_rows=isoform_rows,
        ))
        return cluster_index + 1

    _dbg("  singleton %s: coverage=%.4f <= %.2f -> KICKED",
         only_name, cluster_coverage, req_seq_coverage)
    kicks.add(only_rec.node)
    return cluster_index


# ---- Main per-strand pass ------------------------------------------------

def cluster_ids(
    gene,
    ids,
    max_id_distance,
    max_gap,
    ref_coords,
    median_ref_length,
    output_csv=False,
    req_seq_coverage=0.5,
    forced_pairs=None,
    max_candidate_overlap=0.40,
    min_new_fraction=0.20,
    min_new_coverage=0.03,
    fragment_ratio=0.90,
    wall_positions=None,
):
    """Cluster ids by directional + overlap rules.
    Returns (cluster_results, kicks, csv_data | None)."""
    forced_pairs = forced_pairs or {}

    cluster_results = []
    kicks = set()
    cluster_index = 0

    # Sort in protein reading order: + ascending gpos, - descending gpos.
    positive_ids = sorted(
        [x for x in ids if x.strand == "+"],
        key=lambda x: (x.parent or "",
                       x.genomic_start if x.genomic_start is not None else x.start),
    )
    negative_ids = sorted(
        [x for x in ids if x.strand == "-"],
        key=lambda x: (x.parent or "",
                       -(x.genomic_start if x.genomic_start is not None else x.start)),
    )

    # Single-step rewind only; chaining disabled on purpose.
    _REWIND_MAX_DEPTH = 1

    for strand_ids in (negative_ids, positive_ids):
        members_meta = None       # list[ClusterMember] or None
        current_indices = None    # set[int]
        current_direction = None
        cluster_coords = None     # set[int]
        last_rec = None           # the iteration frontier
        # Pre-accept state snapshots so _try_rewind can restore cleanly.
        accept_snapshots = []

        def start(rec):
            nonlocal members_meta, current_indices, current_direction
            nonlocal cluster_coords, last_rec
            members_meta = [ClusterMember(rec, "extending")]
            current_indices = set(rec.ids)
            # Both strands iterate in protein-reading order (see sort
            # comment above), so the cluster builds in MSA-cols-ascending
            # direction regardless of strand.
            current_direction = "forward"
            cluster_coords = set(rec.seq_data_coords)
            last_rec = rec
            accept_snapshots.clear()

        def accept(rec, role, direction):
            nonlocal current_direction, last_rec
            new_member = ClusterMember(rec, role)
            # Snapshot pre-accept state for rewind (both roles move the frontier).
            accept_snapshots.append({
                "rec": rec,
                "role": role,
                "direction": direction,
                "prev_last_rec": last_rec,
                "prev_direction": current_direction,
                "added_ids": set(rec.ids) - current_indices,
                "added_coords": set(rec.seq_data_coords) - cluster_coords,
                "members_count": len(members_meta),
            })
            members_meta.append(new_member)
            current_indices.update(rec.ids)
            cluster_coords.update(rec.seq_data_coords)
            # Cassette annotation only on cassette-role accepts; Path A/C
            # extensions would otherwise pick up spurious seam groupings.
            if role == "cassette":
                cluster_members = [m.rec for m in members_meta[:-1]]
                in_established_group = any(
                    m.cassette_group is not None
                    and m.rec.seq_data_coords & rec.seq_data_coords
                    for m in members_meta[:-1]
                )
                partners = _cassette_partners(
                    rec, cluster_members, median_ref_length,
                    in_established_group=in_established_group,
                )
                if partners:
                    _assign_cassette_group(new_member, partners, members_meta)
                    _dbg("    cassette annotation for %s with partners %s "
                         "-> group %s",
                         _bare(rec.node),
                         "; ".join(_bare(p.node) for p in partners),
                         new_member.cassette_group)
            if direction is not None and direction != "bi":
                current_direction = direction
            last_rec = rec

        def break_and_seed(rec):
            nonlocal cluster_index
            cluster_index = finalize_cluster(
                cluster_index, members_meta, current_indices, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )
            start(rec)
            _dbg("  START new cluster with seed %s (MSA %d-%d, "
                 "gstart=%s, direction=%s)",
                 _bare(rec.node), rec.start, rec.end, rec.genomic_start,
                 current_direction)

        def _undo_last_accept():
            """Pop the most recent snapshot and restore state.
            Returns the un-accepted rec, or None if at seed."""
            nonlocal current_direction, last_rec
            if not accept_snapshots:
                return None
            snap = accept_snapshots.pop()
            members_meta[:] = members_meta[: snap["members_count"]]
            current_indices.difference_update(snap["added_ids"])
            cluster_coords.difference_update(snap["added_coords"])
            last_rec = snap["prev_last_rec"]
            current_direction = snap["prev_direction"]
            return snap["rec"]

        def _try_rewind(rec):
            """Un-accept recent records until `rec` classifies cleanly.
            Returns ((extends,overlaps,direction), rolled) on commit,
            else (None, []) after restoring all rolled accepts."""
            # Only commit when rec precedes the dropped record in reading
            # order -- rewind exists for out-of-order candidates the frontier
            # jumped past, not for downstream ones.
            def _precedes_in_reading_order(rolled_rec):
                if (rec.genomic_start is None
                        or rolled_rec.genomic_start is None):
                    return True
                if rec.strand == "-":
                    return rec.genomic_start >= rolled_rec.genomic_start
                return rec.genomic_start <= rolled_rec.genomic_start

            rolled = []
            for _ in range(_REWIND_MAX_DEPTH):
                undone = _undo_last_accept()
                if undone is None:
                    break
                rolled.append(undone)
                cluster_members_now = [m.rec for m in members_meta]
                r_extends, r_overlaps, r_direction, _m = classify_candidate(
                    rec, cluster_members_now, cluster_coords, last_rec,
                    current_direction, max_gap,
                    max_candidate_overlap, min_new_fraction,
                    min_new_coverage, median_ref_length,
                )
                # Only commit on clean PATH A AND reading-order precedence.
                if (r_extends and not r_overlaps
                        and _precedes_in_reading_order(undone)):
                    return (r_extends, r_overlaps, r_direction), rolled
            # No commit -- restore rolled accepts in original order.
            for r in reversed(rolled):
                accept(r, role="extending",
                       direction=current_direction or "forward")
            return None, []

        for idx, rec in enumerate(strand_ids):
            rec_name = _bare(rec.node)
            if members_meta is None:
                _dbg("[%s] START cluster with %s (MSA %d-%d, %d cols, gstart=%s)",
                     gene, rec_name, rec.start, rec.end,
                     len(rec.seq_data_coords), rec.genomic_start)
                start(rec)
                continue

            current_rec = last_rec
            curr_name = _bare(current_rec.node)

            _dbg("[%s] candidate %s (MSA %d-%d, %d cols, gstart=%s, strand=%s) "
                 "vs cluster(%d members, %d coords, last=%s MSA %d-%d gstart=%s)",
                 gene, rec_name, rec.start, rec.end, len(rec.seq_data_coords),
                 rec.genomic_start, rec.strand,
                 len(members_meta), len(cluster_coords),
                 curr_name, current_rec.start, current_rec.end,
                 current_rec.genomic_start)

            # ---- Wall enforcement (hard break) ----
            if (
                wall_positions
                and current_rec.genomic_start is not None
                and rec.genomic_start is not None
                and _has_wall_between(
                    wall_positions[rec.parent][rec.strand],
                    current_rec.genomic_start, rec.genomic_start,
                )
            ):
                _dbg("  -> WALL between %s and %s -> BREAK", curr_name, rec_name)
                break_and_seed(rec)
                continue

            # ---- Forced pair override ----
            forced_pair_match = (
                current_rec.header in forced_pairs
                and rec.header == forced_pairs[current_rec.header]
            ) or (
                rec.header in forced_pairs
                and current_rec.header == forced_pairs[rec.header]
            )
            if forced_pair_match:
                _dbg("  -> ACCEPT forced pair %s into cluster", rec_name)
                accept(rec, role="extending", direction=current_direction)
                continue

            # ---- Strand and ID-distance gates (heuristic prerequisites) ----
            if rec.strand != current_rec.strand:
                _dbg("  -> SKIP heuristic: strand mismatch (cand=%s vs last=%s)",
                     rec.strand, current_rec.strand)
                # Treat as a break (no compatible direction).
                break_and_seed(rec)
                continue

            cluster_distance = get_min_distance(current_indices, rec.ids)
            if cluster_distance > max_id_distance:
                _dbg("  -> SKIP heuristic: cluster_distance=%d > max_id_distance=%d",
                     cluster_distance, max_id_distance)
                break_and_seed(rec)
                continue

            # ---- Classify ----
            cluster_members = [m.rec for m in members_meta]
            extends, overlaps, direction, metrics = classify_candidate(
                rec, cluster_members, cluster_coords, current_rec,
                current_direction, max_gap, max_candidate_overlap,
                min_new_fraction, min_new_coverage, median_ref_length,
            )
            if _log_enabled:
                _dbg("  classify: extends=%s, overlaps=%s, direction=%s, "
                     "ov_cols=%d, ov_vs_cand=%.3f, ov_vs_clust=%.3f, "
                     "cand_ov=%.3f, new_frac=%.3f, new_cov=%.3f, "
                     "has_new=%s, vm_promoted=%s",
                     extends, overlaps, direction,
                     metrics["overlap_cols"], metrics["overlap_vs_cand"],
                     metrics["overlap_vs_cluster"], metrics["candidate_overlap"],
                     metrics["new_fraction"], metrics["new_coverage"],
                     metrics["has_new_content"], metrics["virtual_module"])

            # ---- Cassette short-circuit ----
            # Gate = direction or at_frontier; lookahead is the fallback.
            at_frontier = _at_frontier_position(rec, current_rec)
            gate_passed = direction is not None or at_frontier
            in_established_group = any(
                m.cassette_group is not None
                and m.rec.seq_data_coords & rec.seq_data_coords
                for m in members_meta
            )
            # `extends=True` candidates are forward extensions (Path C),
            # not cassettes: cassette geometry alone isn't enough.
            cassette_geom = (
                overlaps and not extends
                and _is_cassette_of_any(
                    rec, cluster_members, median_ref_length,
                    in_established_group=in_established_group)
            )
            if cassette_geom and gate_passed:
                _dbg("  => CASSETTE accept %s (direction=%s, at_frontier=%s)",
                     rec_name, direction, at_frontier)
                accept(rec, role="cassette", direction=current_direction)
                continue
            if cassette_geom and _lookahead_extends_walk(
                    rec, idx, strand_ids, current_rec, max_id_distance):
                _dbg("  => CASSETTE accept %s "
                     "(lookahead-extends-walk past frontier.end=%d)",
                     rec_name, current_rec.end)
                accept(rec, role="cassette", direction=current_direction)
                continue
            if cassette_geom and _chain_completes_to_frontier_end(
                    rec, idx, strand_ids, current_rec, max_id_distance):
                # Terminal alt-cassette: chain ends AT the frontier, not past.
                _dbg("  => CASSETTE accept %s "
                     "(chain completes to frontier.end=%d)",
                     rec_name, current_rec.end)
                accept(rec, role="cassette", direction=current_direction)
                continue

            # ---- Route ----
            if extends and not overlaps:
                # Path A: clean extension.
                _dbg("  => PATH A accept %s", rec_name)
                accept(rec, role="extending", direction=direction)
                continue

            if extends and overlaps:
                # Path C: extending with seam overlap.
                if _is_contained_fragment(rec, current_rec, fragment_ratio):
                    _dbg("  -> PATH C drop: fragment containment "
                         "(ratio=%.3f < %.3f)",
                         len(rec.seq_data_coords) / max(1, len(current_rec.seq_data_coords)),
                         fragment_ratio)
                    continue
                if _has_paralog_overlap(rec, members_meta, max_candidate_overlap):
                    _dbg("  => PATH C reject %s as paralog", rec_name)
                    if _is_mxe_speedbump(
                            rec, cluster_members, cluster_coords,
                            median_ref_length, current_direction):
                        _dbg("  => SPEEDBUMP %s (Path C paralog) -- skip",
                             rec_name)
                        continue
                    break_and_seed(rec)
                    continue
                _dbg("  => PATH C accept %s (extending, seam overlap)", rec_name)
                accept(rec, role="extending", direction=direction)
                continue

            if not extends and overlaps:
                # Path B: containment cassette (edge-touch + upstream).
                # Frontier-monotonicity gate prevents spurious matches
                # against an early member when rec is behind a far frontier;
                # lookahead-extends covers interior alts, completes-to-end
                # covers terminal alts.
                pathb_gate = (
                    direction is not None
                    or _at_frontier_position(rec, current_rec)
                    or _lookahead_extends_walk(
                        rec, idx, strand_ids, current_rec, max_id_distance)
                    or _chain_completes_to_frontier_end(
                        rec, idx, strand_ids, current_rec, max_id_distance)
                )
                ctn = _find_containment(rec, members_meta) if pathb_gate else None
                if not pathb_gate:
                    _dbg("  -> PATH B containment skipped: %s fails "
                         "frontier-monotonicity and forward chain does not "
                         "extend past frontier MSA %d-%d",
                         rec_name, current_rec.start, current_rec.end)
                if ctn is not None and median_ref_length is not None:
                    _container_rec = ctn[0]
                    _sub_gene_cap = median_ref_length * _SUB_GENE_FRACTION
                    if (len(rec.seq_data_coords) >= _sub_gene_cap
                            or len(_container_rec.seq_data_coords)
                            >= _sub_gene_cap):
                        _dbg("  -> PATH B containment skipped: full-gene-sized "
                             "%s vs %s (rec=%d, container=%d, cap=%d)",
                             rec_name, _bare(_container_rec.node),
                             len(rec.seq_data_coords),
                             len(_container_rec.seq_data_coords),
                             int(_sub_gene_cap))
                        ctn = None
                if ctn is not None:
                    container_rec, ctn_dir, ratio = ctn
                    if ctn_dir == "forward":
                        contained_ref, container_ref = rec, container_rec
                    else:
                        contained_ref, container_ref = container_rec, rec
                    # Data-col overhang: internal X&&Y gaps don't count.
                    overhang_left, overhang_right = _container_overhang(
                        contained_ref, container_ref)
                    touches_edge = (
                        overhang_left <= _CONTAINMENT_EDGE_TOL
                        or overhang_right <= _CONTAINMENT_EDGE_TOL
                    )
                    if not touches_edge:
                        if _log_enabled:
                            _dbg("  -> PATH B drop: internal containment "
                                 "%s in %s (ratio=%.3f, no edge contact)",
                                 rec_name, _bare(container_rec.node), ratio)
                            contained_dbg = _data_block_summary(contained_ref)
                            container_dbg = _data_block_summary(container_ref)
                            _dbg("    contained=%s span=%d-%d data=%d "
                                 "extent=%s-%s max_internal_gap=%d at %s-%s",
                                 _bare(contained_ref.node),
                                 contained_ref.start, contained_ref.end,
                                 contained_dbg[0], contained_dbg[1],
                                 contained_dbg[2], contained_dbg[3],
                                 contained_dbg[4], contained_dbg[5])
                            _dbg("    container=%s span=%d-%d data=%d "
                                 "extent=%s-%s max_internal_gap=%d at %s-%s",
                                 _bare(container_ref.node),
                                 container_ref.start, container_ref.end,
                                 container_dbg[0], container_dbg[1],
                                 container_dbg[2], container_dbg[3],
                                 container_dbg[4], container_dbg[5])
                            _dbg("    overhang (data cols): left=%d right=%d "
                                 "(tol=%d)",
                                 overhang_left, overhang_right,
                                 _CONTAINMENT_EDGE_TOL)
                        # Stray-fragment lookahead: if next extends cluster,
                        # rec is a stray -- speedbump rather than break.
                        next_rec = (
                            strand_ids[idx + 1]
                            if idx + 1 < len(strand_ids) else None
                        )
                        if (next_rec is not None
                                and next_rec.parent == current_rec.parent):
                            next_extends_cluster, _, _, _ = classify_candidate(
                                next_rec, cluster_members, cluster_coords,
                                current_rec, current_direction, max_gap,
                                max_candidate_overlap, min_new_fraction,
                                min_new_coverage, median_ref_length,
                            )
                            if next_extends_cluster:
                                _dbg("  => SPEEDBUMP %s (Path B, "
                                     "no-edge-contact stray: next %s "
                                     "extends cluster)",
                                     rec_name, _bare(next_rec.node))
                                continue
                        # Fall through to break_and_seed.
                    else:
                        # Require a member whose data ends strictly before
                        # rec's -- real N-term scaffolding, not just a lower
                        # min that could come from an overlapping paralog.
                        rec_min = rec.min_data_col
                        has_upstream = any(
                            m.rec is not container_rec
                            and m.rec.seq_data_coords
                            and m.rec.max_data_col < rec_min
                            for m in members_meta
                        )
                        effective_ratio = ratio
                        # Untested union-ratio rescue for reverse direction;
                        # held back for a separate patch.
                        # if ctn_dir == "reverse":
                        #     union_size = _reverse_contained_union_size(
                        #         rec, members_meta)
                        #     rec_len = len(rec.seq_data_coords)
                        #     if rec_len > 0:
                        #         union_ratio = union_size / rec_len
                        #         if union_ratio > effective_ratio:
                        #             effective_ratio = union_ratio
                        if effective_ratio < 0.50 and not in_established_group:
                            _dbg("  => PATH B reject %s vs %s -- size "
                                 "mismatch (ratio=%.3f < 0.50)",
                                 rec_name, _bare(container_rec.node),
                                 effective_ratio)
                            # Fall through to break_and_seed.
                        elif has_upstream:
                            _dbg("  => PATH B cassette accept %s vs %s "
                                 "(%s containment, ratio=%.3f, edge-touching)",
                                 rec_name, _bare(container_rec.node),
                                 ctn_dir, ratio)
                            accept(rec, role="cassette",
                                   direction=current_direction)
                            new_member = members_meta[-1]
                            if new_member.cassette_group is None:
                                _assign_cassette_group(
                                    new_member, [container_rec], members_meta)
                                _dbg("    cassette annotation for %s with "
                                     "partners %s -> group %s",
                                     _bare(rec.node),
                                     _bare(container_rec.node),
                                     new_member.cassette_group)
                            continue
                if direction is None:
                    _dbg("  => PATH B reject %s -- direction-incompatible "
                         "with frontier (monotonicity)", rec_name)
                else:
                    _dbg("  => PATH B reject %s -- not a cassette", rec_name)
                break_and_seed(rec)
                continue

            # Path D: neither extends nor overlaps.
            if _is_mxe_speedbump(
                    rec, cluster_members, cluster_coords,
                    median_ref_length, current_direction):
                _dbg("  => SPEEDBUMP %s (Path D) -- skip", rec_name)
                continue

            # Lookahead-1 stray detection: if next extends cluster but not
            # rec-as-singleton, rec is a stray -- speedbump rather than break.
            # Same-parent gated (classify_candidate is MSA-only).
            next_rec = (
                strand_ids[idx + 1]
                if idx + 1 < len(strand_ids) else None
            )
            if (next_rec is not None
                    and next_rec.parent == current_rec.parent):
                next_extends_cluster, _, _, _ = classify_candidate(
                    next_rec, cluster_members, cluster_coords, current_rec,
                    current_direction, max_gap, max_candidate_overlap,
                    min_new_fraction, min_new_coverage, median_ref_length,
                )
                next_extends_rec, _, _, _ = classify_candidate(
                    next_rec, [rec], rec.seq_data_coords, rec,
                    "forward", max_gap, max_candidate_overlap,
                    min_new_fraction, min_new_coverage, median_ref_length,
                )
                if next_extends_cluster and not next_extends_rec:
                    _dbg("  => SPEEDBUMP %s (Path D, stray-fragment "
                         "lookahead: next %s extends cluster but not rec)",
                         rec_name, _bare(next_rec.node))
                    continue

            # ---- Rewind attempt ----
            # Before breaking, try un-accepting recent records in case rec
            # was out-of-order behind a noise candidate that jumped ahead.
            rewind_result, rolled = _try_rewind(rec)
            if rewind_result is not None:
                r_extends, r_overlaps, r_direction = rewind_result
                _dbg("  => REWIND %s: dropped %s, accept as PATH A "
                     "(direction=%s)",
                     rec_name,
                     "; ".join(_bare(r.node) for r in rolled),
                     r_direction)
                accept(rec, role="extending", direction=r_direction)
                continue

            _dbg("  => PATH D break on %s", rec_name)
            break_and_seed(rec)

        if members_meta is not None:
            cluster_index = finalize_cluster(
                cluster_index, members_meta, current_indices, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )

    if output_csv:
        csv_data = []
        for cr in cluster_results:
            for row in cr.isoform_rows:
                csv_data.append(row.to_csv())
        return cluster_results, kicks, csv_data
    return cluster_results, kicks, None


# ---- Wall-position helpers ----------------------------------------------

def compute_wall_positions(cluster_recs, node_to_gff_data):
    """Wall positions = gpos of other genes' nodes on the same contig/strand
    (hard breaks). Returns defaultdict({parent: {strand: sorted_positions}})."""
    joining_nodes_by_strand = {"+": set(), "-": set()}
    for rec in cluster_recs:
        bare = rec.node.replace("NODE_", "")
        if rec.strand in ("+", "-"):
            joining_nodes_by_strand[rec.strand].add(bare)

    wall_positions = defaultdict(lambda: {"+": [], "-": []})
    for node, (parent, start, gff_strand) in node_to_gff_data.items():
        if gff_strand == "+" and node not in joining_nodes_by_strand["+"]:
            wall_positions[parent]["+"].append(start)
        elif gff_strand == "-" and node not in joining_nodes_by_strand["-"]:
            wall_positions[parent]["-"].append(start)

    for parent in wall_positions:
        wall_positions[parent]["+"].sort()
        wall_positions[parent]["-"].sort()

    return wall_positions


# ---- Public per-gene entry ----------------------------------------------

def cluster_gene(gene, candidates, node_to_gff_data, ref_coords,
                 median_ref_len, alignment_len, max_id_distance=200,
                 output_csv=False):
    """Build ClusterRecs, compute walls, run cluster_ids. Returns the same tuple."""
    from sapphyre_tools import find_index_pair

    ids = []
    for header, frame, seq in candidates:
        node_name = header.split("|")[3].replace("NODE_", "")
        start, end = find_index_pair(seq, "-")
        parent, genomic_start, _gff_strand = node_to_gff_data[node_name]
        ids.append(quick_rec(header, frame, seq, start, end,
                             genomic_start, parent))

    if not ids:
        return [], set(), ([] if output_csv else None)

    wall_positions = compute_wall_positions(ids, node_to_gff_data)
    max_gap_size = round(alignment_len * 0.3)

    return cluster_ids(
        gene, ids, max_id_distance, max_gap_size,
        ref_coords, median_ref_len,
        output_csv=output_csv, wall_positions=wall_positions,
    )


# ---- Optional Pass 2 swap -----------------------------------------------
# SAPPHYRE_ALT_SPLICE_CLUSTER=1 rebinds cluster_ids to the two-pass entry.
# Pass 1 stays accessible as _cluster_ids_pass1.

_cluster_ids_pass1 = cluster_ids

if os.getenv("SAPPHYRE_ALT_SPLICE_CLUSTER") == "1":
    from . import alt_splice_cluster as _alt_splice_cluster

    cluster_ids = _alt_splice_cluster.cluster_ids
