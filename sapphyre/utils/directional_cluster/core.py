"""Foundational layers + geometric predicates for directional clustering.

Groups the low-level, dependency-free building blocks the rest of the
package sits on:

  * Constants          - tuning thresholds
  * Debug logging      - in-memory flag + buffer (process-global)
  * Helpers            - direction / node-id / distance primitives
  * Core data types    - ClusterRec, ClusterMember, IsoformRow, ClusterResult
  * Containment gates  - overhang / paralog-overlap geometry (Path C)
  * Frontier geometry  - monotonicity, chain-walk lookahead, virtual module
  * Pseudogene         - pseudogenic IMX-fragment detection
  * Walls              - wall enforcement + wall-position computation

See ``directional_cluster`` for the pipeline overview.
"""

import bisect
from collections import defaultdict
from dataclasses import dataclass, field
from functools import cached_property
from typing import Optional

from sapphyre_tools import get_overlap

from ..split_calc import residue_runs


# ==========================================================================
# Constants
# ==========================================================================

_MIN_MODULE_OVERLAP = 0.80
_RETAINED_MAX_CODONS = 80  # codons a retained intron may read past its donor (read_through's own cap is 40)
_RETAINED_MIN_INTRON = 50  # nt between a retained intron's donor and acceptor (no real intron is shorter)
_RETAINED_P = 0.05  # one-sided rank test: a retained intron's read-through scores below the next exon
# Established-slot join: shared cols must be >= this fraction of the smaller
# member's total data cols, so a consecutive different exon can't edge-graze in.
_MIN_ESTABLISHED_SPAN_COOCC = 0.50
_MIN_INTRON_BP = 15
_SUB_GENE_FRACTION = 0.40
_FRAGMENT_SUBSET_THRESHOLD = 0.80
_PAIRWISE_FRAGMENT_GUARD = 0.20  # member-overlap floor for paralog check
_FRONTIER_RECOVER_CAP = 0.80  # above this, frontier overlap is a copy not a seam
# A frontier shorter than this fraction of the gene is a short MXE
# alternative, not a full-length copy; the recover-cap escape is suppressed.
_RECOVER_MIN_FRONTIER_FRACTION = 0.10
_MIN_LOOKAHEAD_EXTENSION = 10   # residues past frontier required to count as
                                # a real column-walk extension (filters out
                                # alignment-edge slop where another gene's
                                # last exon crosses frontier.end by 1-2 cols)
_MIN_PAIR_SPAN_OVERLAP = 0.40   # overlap / larger_span floor (rejects small fragment of big record)
_MIN_TRIMMED_DATA_COLS = 10     # min trimmed data cols per side post-intersection
_CONTAINMENT_EDGE_TOL = 5       # cols of tolerance for "touches container edge"
_MODULE_PSEUDOGENE_RATIO = 0.75  # module member < this * slot max -> flag as fragment pseudogene
_MODULE_OUTLIER_GAP = 1.2  # largest unit >= this * next -> size slot max on shared cols only (drop a retained-intron tail)
_INTERIOR_FLANK_COLS = 20  # evicted flanked by >= this on both sides sits in the container's interior (distinct exon, not an echo) -> don't evict
_REP_MAX_FOREIGN_OVERHANG = 40  # a rep candidate with > this many columns in flanking (foreign) territory overhangs its band -> disqualify from the rep
_SPANNED_MIN_FRAC = 0.80  # a member between a slot pair with >= this of its columns inside the longer one's span -> on the shorter one's side of the slot
_REP_MIN_LEN_GAIN = 10          # min non-constitutive col gain for a longer
                                # variant to override the reading-order rep


# ==========================================================================
# Debug logging
# ==========================================================================

_log_buffer = []
_log_enabled = False


def _dbg(msg, *args):
    if _log_enabled:
        if args:
            msg = msg % args
        _log_buffer.append(msg)


def enable_cluster_debug():
    """Enable in-memory cluster debug logging for this process.

    Messages are buffered in memory and drained by the caller once
    concurrent work has joined.
    """
    global _log_enabled
    _log_enabled = True


def take_cluster_debug_log():
    """Return the buffered cluster debug lines and clear the buffer."""
    lines = list(_log_buffer)
    _log_buffer.clear()
    return lines

def debug_enabled():
    """Live read of the debug flag for expensive-log guards in sibling
    modules (a plain ``from .core import _log_enabled`` would freeze the
    value at import time)."""
    return _log_enabled


# ==========================================================================
# Helpers
# ==========================================================================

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
    if current_direction == "bi" or this_direction == current_direction:
        return this_direction
    return None

def node_to_components(node):
    """Split a NODE token into its component ID strings."""
    node = node.removeprefix("NODE_")
    return node.split("&&")


def node_to_ids(node):
    """Extract integer node IDs from a NODE token."""
    return [int(x.split("_")[0]) for x in node_to_components(node)]


# Below this many pairs the sort costs more than the pairwise scan it saves.
_MIN_DISTANCE_PAIR_CUTOFF = 64


def get_min_distance(a, b) -> int:
    """Return the minimum absolute distance between any element of a and any element of b."""
    if not a or not b:
        return float("inf")
    if len(a) * len(b) <= _MIN_DISTANCE_PAIR_CUTOFF:
        min_distance = float("inf")
        for a_obj in a:
            for b_obj in b:
                distance = abs(a_obj - b_obj)
                if distance == 0:
                    return 0
                if distance < min_distance:
                    min_distance = distance
        return min_distance

    # Sorted merge: the pairwise scan is quadratic, and a cluster carrying
    # thousands of node ids meets a candidate for every host it is tested
    # against.
    xs = sorted(a)
    ys = sorted(b)
    i = j = 0
    min_distance = float("inf")
    while i < len(xs) and j < len(ys):
        distance = xs[i] - ys[j]
        if distance == 0:
            return 0
        if distance < 0:
            if -distance < min_distance:
                min_distance = -distance
            i += 1
        else:
            if distance < min_distance:
                min_distance = distance
            j += 1
    return min_distance


def _bare(node_or_header) -> str:
    """Return bare node name (no ``NODE_`` prefix) from a node id or header."""
    if "|" in node_or_header:
        node_or_header = node_or_header.split("|")[3]
    return node_or_header.removeprefix("NODE_")


# ==========================================================================
# Core data types
# ==========================================================================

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
        """Return parsed integer node IDs for this record."""
        return node_to_ids(self.node)

    @cached_property
    def min_data_col(self):
        """Smallest data column index, or None if no data cols."""
        return min(self.seq_data_coords) if self.seq_data_coords else None

    @cached_property
    def max_data_col(self):
        """Largest data column index, or None if no data cols."""
        return max(self.seq_data_coords) if self.seq_data_coords else None

    @cached_property
    def sorted_cols(self):
        """Data columns in order."""
        return sorted(self.seq_data_coords)

    def get_first_id(self):
        """Return the smallest integer node ID."""
        return min(self.ids)


@dataclass
class ClusterMember:
    """A record accepted into a cluster, tagged by role and module slot.

    role: "extending" (Path A or C) or "module" (Path B).
    module_slot: int ID shared with module partners, or None.
    """
    rec: ClusterRec
    role: str
    module_slot: Optional[int] = None


@dataclass
class IsoformRow:
    """One CSV row describing a cluster (or one of its isoform variants).

    Base row uses ``isoform_suffix=None``; expanded IMX / N-/C-terminal
    isoforms use sequential integer suffixes. ``label`` carries the
    isoform type ("" / "IMX" / "N-terminal" / "C-terminal").
    """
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
    # Pass-2 fold group: blank for a cluster's own rows; a small per-cluster
    # index (0, 1, ...) grouping isoforms folded in from the same source copy,
    # so a merged cluster's additions stand out and copies are distinguishable.
    pass2_group: Optional[int] = None
    # True on the one row that is a Pass-2 fold-copy's own primary (the anchor
    # row that was the consumed cluster's base) -- so a folded copy has an
    # identifiable primary the way the host cluster's BASE row does. Blank for
    # host-native rows and for a copy's non-primary variants.
    group_primary: bool = False
    # Transient: the original Pass-1 cluster a folded isoform came from. Used
    # only to assign pass2_group; never serialized.
    source_cluster: object = field(default=None, compare=False, repr=False)
    # The alternative start the row begins on (its first own record) and its own records that other rows of that start
    # vary (isoform_shape.shape): an alternative first exon can carry mutually exclusive exons of its own.
    start_block: str = ""
    nested_imx: str = ""

    def index_string(self) -> str:
        if self.isoform_suffix is None:
            return str(self.cluster_index)
        return f"{self.cluster_index}_{self.isoform_suffix}"

    def to_csv(self) -> str:
        node_str = "; ".join(self.nodes)
        group = "" if self.pass2_group is None else str(self.pass2_group)
        primary = "1" if self.group_primary else ""
        cov = "0" if round(self.coverage, 4) == 0 else f"{self.coverage:.4f}"
        amb = "0" if round(self.ambiguous_fraction, 4) == 0 else f"{self.ambiguous_fraction:.4f}"
        return (f"{self.gene},{self.index_string()},{self.count},"
                f"{cov},{amb},{node_str},"
                f"{self.pseudo_tag},{self.label},{group},{primary},{self.start_block},{self.nested_imx}")


@dataclass
class ClusterResult:
    """A finalized cluster.

    ``members`` are the ClusterMember objects (after subset-fragment
    eviction).  ``module_slots`` lists each slot as bare node names
    in reading order.  ``isoform_rows`` are the emitted CSV rows.
    """
    members: list
    coverage: float
    module_slots: list = field(default_factory=list)
    # node -> columns that are intron, read through between two halves of one module; resolve cuts them
    read_through: dict = field(default_factory=dict)
    isoform_rows: list = field(default_factory=list)

    @property
    def node_set(self) -> set:
        """Set of full ``NODE_...`` names for accepted members."""
        return {m.rec.node for m in self.members}

def quick_rec(header, frame, seq, start, end, genomic_start=None, parent=None):
    """Build a ClusterRec from header and sequence coordinates."""
    node = header.split("|")[3]
    data_cols = set()
    for a, b in residue_runs(seq):
        data_cols.update(range(a, b))
    strand = None if frame is None else "-" if frame < 0 else "+"
    return ClusterRec(
        header, node, seq, start, end, genomic_start, parent, data_cols, strand
    )


# ==========================================================================
# Containment / overhang / paralog geometry (Path C gates)
# ==========================================================================

def _is_contained_fragment(rec, frontier_rec, fragment_ratio):
    """True if rec is a small column-subset of the frontier with no new cols.

    First gate inside Path C: a candidate that passes the direction
    check via high MSA overlap but contributes no new columns and is
    significantly smaller than the frontier is a fragment, not an extension.
    """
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
    """Internal-gap layout of a record's data cols.

    Returns ``(count, min_col, max_col, largest_internal_gap, gap_left,
    gap_right)``. The largest-gap fields surface the sub-exon split
    structure of joined ``X&&Y`` records for path-B-drop diagnostics.
    """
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
    """Count container data cols outside contained's extent.

    Returns ``(left, right)`` -- container data cols below
    ``contained.min_data_col`` and above ``contained.max_data_col``. Counts
    in data-col space (gap-stretch cols inside the container don't show up
    because they aren't in ``seq_data_coords`` to begin with), so a joined
    ``X&&Y`` record whose two sub-exons are separated by a long internal
    gap reads as data-adjacent on the data side that the gap touches.
    """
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
    """True if container's data overhang touches at least one edge.

    Either side overhang within ``_CONTAINMENT_EDGE_TOL`` data cols counts
    as a shared splice site.
    """
    left, right = _container_overhang(contained_rec, container_rec)
    return left <= _CONTAINMENT_EDGE_TOL or right <= _CONTAINMENT_EDGE_TOL


def _find_containment(rec, members_meta):
    """Return (member_rec, direction, ratio) for a containing/contained match.

    direction = "forward" (rec data ⊆ member data) or "reverse" (member ⊆ rec).
    ratio = smaller_data_count / larger_data_count.
    exact = True for a strict column subset; False for a near-identical copy
    (symmetric col diff <= _CONTAINMENT_EDGE_TOL). A near match is a tandem
    duplicate only if its forward chain extends the cluster, so the caller
    must gate exact=False matches on a lookahead before accepting.
    Prefers an edge-touching container if any exists (Dscam-array case
    where multiple module siblings could each contain the candidate;
    the one whose MSA edge aligns is the right partner).  Falls back to
    the first match otherwise.  None if no member has a containment
    relationship with rec.
    """
    rec_cols = rec.seq_data_coords
    rec_len = len(rec_cols)
    if rec_len == 0:
        return None
    fallback = None   # exact match without an aligned edge
    near = None       # edge-touching near-identical copy; last resort only
    for m in members_meta:
        m_rec = m.rec
        m_cols = m_rec.seq_data_coords
        m_len = len(m_cols)
        if m_len == 0:
            continue
        # Forward containment: rec's data cols are a (near-)subset of m's.
        # Tolerate a few cols spilling past the container edge -- assembly
        # noise (a sub-exon fragment overhanging the real exon by a column or
        # two) shouldn't read as a distinct record and break the walk.
        # exact=False when it spills, so the caller still gates it downstream.
        rec_overhang = len(rec_cols - m_cols)
        if rec_len <= m_len and rec_overhang <= _CONTAINMENT_EDGE_TOL:
            match = (m_rec, "forward", rec_len / m_len, rec_overhang == 0)
            if _edge_touches(rec, m_rec):
                return match
            if fallback is None:
                fallback = match
            continue
        if (m_rec.start >= rec.start and m_rec.end <= rec.end
                and m_cols.issubset(rec_cols)):
            match = (m_rec, "reverse", m_len / rec_len, True)
            if _edge_touches(m_rec, rec):
                return match
            if fallback is None:
                fallback = match
            continue
        # Near-identical copy (tandem duplicate): symmetric col diff within
        # tolerance. Recorded only if edge-touching and never returned over
        # an exact match. exact=False -- caller gates it on a chain extension.
        if near is None and len(rec_cols ^ m_cols) <= _CONTAINMENT_EDGE_TOL:
            if rec_len <= m_len:
                if _edge_touches(rec, m_rec):
                    near = (m_rec, "forward", rec_len / m_len, False)
            elif _edge_touches(m_rec, rec):
                near = (m_rec, "reverse", m_len / rec_len, False)
    if fallback is not None:
        return fallback
    return near


def _tiling_fragment_partner(rec, next_rec, members_meta, candidate_overlap,
                             has_new_content, min_overlap):
    """Slot member ``rec`` should join if it is the 5' half of an intron-split
    module alternative completed by ``next_rec``; otherwise None.

    Module detection matches a whole alternative to a slot member by column
    subset, so an intron-split half matches nothing and would break the gene at
    a "not a module" reject (its 3' completion is a separate record not yet
    walked). ``rec`` qualifies when it re-covers cluster columns without adding
    new content (it lies inside the gene's covered span), it overlaps an
    established module slot (it belongs to that array), and it TILES with
    ``next_rec``: mutually column-disjoint with both MSA edges advancing
    5'->3'.  That is the same relation ``_coalesce_split_fragments`` uses to
    join intron-split pieces, evaluated one record ahead during the walk.
    Returns the slot member ``rec`` overlaps most (to inherit its slot)."""
    if (next_rec is None or has_new_content
            or candidate_overlap < min_overlap
            or not rec.seq_data_coords or not next_rec.seq_data_coords
            or rec.parent != next_rec.parent or rec.strand != next_rec.strand
            or rec.min_data_col is None or next_rec.min_data_col is None):
        return None
    # Tile geometry: mutually column-disjoint (an intron sits between the
    # pieces) with both MSA edges advancing (rec is the 5' piece).
    if (len(rec.seq_data_coords & next_rec.seq_data_coords) > _CONTAINMENT_EDGE_TOL
            or not (rec.min_data_col < next_rec.min_data_col
                    and rec.max_data_col < next_rec.max_data_col)):
        return None
    # Belongs to an established array slot: pick the slotted member it overlaps
    # most, so the fragment inherits that slot (and coalesce can later pool it
    # with its 3' completion).
    best, best_ov = None, 0
    for m in members_meta:
        if m.module_slot is None or not m.rec.seq_data_coords:
            continue
        ov = len(m.rec.seq_data_coords & rec.seq_data_coords)
        if ov > best_ov:
            best_ov, best = ov, m.rec
    return best if best_ov > 0 else None


def _module_rep_window(member, members_meta):
    """Rep window [start, end) for member's module slot, else None."""
    gid = member.module_slot
    if gid is None:
        return None
    siblings = [m.rec for m in members_meta if m.module_slot == gid]
    if len(siblings) < 2:
        return None
    is_minus = any(r.strand == "-" for r in siblings)
    rep = sorted(
        siblings,
        key=lambda r: r.genomic_start if r.genomic_start is not None else 0,
        reverse=is_minus,
    )[0]
    return rep.start, rep.end


def _paralog_check(rec, m_coords, len_r, max_candidate_overlap):
    """Single paralog check vs one member's coords. True = paralog fires."""
    overlap = rec.seq_data_coords & m_coords
    if not overlap:
        return False
    ov_vs_rec = len(overlap) / max(1, len_r)
    if ov_vs_rec < _PAIRWISE_FRAGMENT_GUARD:
        return False
    ov_vs_member = len(overlap) / max(1, len(m_coords))
    return min(ov_vs_rec, ov_vs_member) >= max_candidate_overlap


def _has_paralog_overlap(rec, members_meta, max_candidate_overlap,
                         exclude_rec=None, median_ref_length=None):
    """rec mutually overlaps any member as a paralog; module members windowed."""
    len_r = len(rec.seq_data_coords)
    rescued_by_window = None
    # A seed-only cluster has no walk behind it, so heavy overlap with the seed
    # is paralog evidence, not a frontier seam. Tandem copies separate here.
    if len(members_meta) < 2:
        exclude_rec = None
    # Slot siblings of the frontier are known alternatives of each other, so
    # overlapping one is MXE geometry, not a second copy. Skip like frontier.
    seam_slot = None
    if exclude_rec is not None:
        seam_slot = next(
            (m.module_slot for m in members_meta
             if m.rec is exclude_rec and m.module_slot is not None), None)
    window_cache = {}
    for member in members_meta:
        m_rec = member.rec
        # Frontier seam is not paralog evidence; a real copy re-covers
        # members the cluster already walked past. But a candidate that
        # re-covers most of the frontier itself is a second full-length
        # copy, not a seam, so keep the frontier in the scan there.
        if m_rec is exclude_rec or (seam_slot is not None
                                    and member.module_slot == seam_slot):
            fov = len(rec.seq_data_coords & m_rec.seq_data_coords)
            # The recover-cap escape catches a second full-length copy that
            # re-covers the frontier. A sub-gene frontier (a short MXE
            # alternative) cannot be that: its fov fraction inflates simply
            # because it is short, so keep excluding it as a seam.
            short_frontier = (median_ref_length is not None
                              and len(m_rec.seq_data_coords)
                              < median_ref_length * _RECOVER_MIN_FRONTIER_FRACTION)
            if (short_frontier
                    or fov / max(1, len(m_rec.seq_data_coords))
                    < _FRONTIER_RECOVER_CAP):
                continue
        full_coords = m_rec.seq_data_coords
        gid = member.module_slot
        if gid in window_cache:
            window = window_cache[gid]
        else:
            window = _module_rep_window(member, members_meta)
            window_cache[gid] = window
        if window is None:
            if _paralog_check(rec, full_coords, len_r, max_candidate_overlap):
                return True
            continue
        lo, hi = window
        windowed_coords = {c for c in full_coords if lo <= c < hi}
        if not windowed_coords:
            continue
        windowed_fires = _paralog_check(
            rec, windowed_coords, len_r, max_candidate_overlap)
        if windowed_fires:
            return True
        if rescued_by_window is None and _paralog_check(
                rec, full_coords, len_r, max_candidate_overlap):
            rescued_by_window = (m_rec, len(full_coords), len(windowed_coords),
                                 lo, hi)
    if rescued_by_window is not None:
        m_rec, full_len, win_len, _lo, _hi = rescued_by_window
        _dbg("    => RESCUED paralog vs %s (%d -> %d cols)",
             _bare(m_rec.node), full_len, win_len)
    return False


# ==========================================================================
# Frontier monotonicity & virtual-module geometry
# ==========================================================================

def _is_virtual_module_partner(rec, cluster_members):
    """Return True if rec genomically overlaps any member at same parent/strand.

    Promotes split-alignment hits with complementary protein-model
    coordinates into Path A even when they're too far apart in MSA
    space for the standard direction check. One coding region split
    across two alignments is one cluster, not two.
    """
    if rec.genomic_start is None or rec.strand not in ("+", "-"):
        return False
    # genomic_start is GFF column 4, the low coordinate on both strands
    rec_lo = rec.genomic_start
    rec_hi = rec_lo + len(rec.seq_data_coords) * 3

    for m in cluster_members:
        if m.genomic_start is None:
            continue
        if m.parent != rec.parent or m.strand != rec.strand:
            continue
        m_lo = m.genomic_start
        m_hi = m_lo + len(m.seq_data_coords) * 3
        if rec_lo < m_hi and m_lo < rec_hi:
            return True
    return False

def _at_frontier_position(rec, frontier_rec):
    """rec's MSA range fits inside frontier's (gpos -> MSA monotonicity)."""
    return rec.start >= frontier_rec.start and rec.end <= frontier_rec.end


def _chain_step_ok(peek, prev):
    """Same-gene forward step: MSA-forward, or module-overlap >= 50%."""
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


def _nothing_past_frontier(rec, idx, strand_ids, cluster_coords, max_id_distance):
    """rec reaches the cluster's last columns and no later record in its ID neighbourhood (same scaffold
    and strand) has columns past them: rec sits in the gene's last exon slot, where no forward chain
    can exist to confirm it. Same neighbourhood rule as _lookahead_extends_walk."""
    if not cluster_coords or rec.max_data_col is None:
        return False
    last = max(cluster_coords)
    if rec.max_data_col < last - _CONTAINMENT_EDGE_TOL:
        return False
    edge = max(last, rec.max_data_col)
    rec_id_set = {rec.get_first_id()}
    for j in range(idx + 1, len(strand_ids)):
        peek = strand_ids[j]
        if peek.parent != rec.parent or peek.strand != rec.strand:
            break
        if get_min_distance(rec_id_set, peek.ids) > max_id_distance:
            continue
        if peek.max_data_col is not None and peek.max_data_col > edge + _CONTAINMENT_EDGE_TOL:
            return False
    return True


class ResidueScale:
    """Distance along the protein: the conserved reference columns between two alignment columns. Alignments
    are several times wider than the protein, and by a different factor in each family, so a gap in columns
    means nothing by itself."""

    def __init__(self, ref_coords):
        self.cols = sorted(ref_coords)

    def gap(self, left, right):
        """Conserved positions strictly between columns left and right; minus the shared ones when they cross."""
        return bisect.bisect_left(self.cols, right) - bisect.bisect_right(self.cols, left)

    def __len__(self):
        return len(self.cols)


def _lookahead_extends_walk(rec, idx, strand_ids, frontier_rec,
                             max_id_distance):
    """Chain walk forward from rec; True if some peek extends past frontier.

    Records outside rec's ID neighborhood are genomic interleavers from
    other loci; they are SKIPPED, not treated as the end of the chain.
    The walk only advances ``prev`` and applies the chain-step check
    within the ID neighborhood, so it can't jump a real gene boundary
    to a coincidental far extension.
    """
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
            # A backward/internal record that still fits inside the frontier's
            # MSA span is redundant thicket (retained-intron fragment): step
            # over it without advancing prev, so a dropped bridge can't sever
            # the chain. A record reaching outside the frontier that fails the
            # step is a fresh forward region -- a re-covering copy -- so the
            # chain genuinely ends there.
            if _at_frontier_position(peek, frontier_rec):
                continue
            break
        if sum(c >= frontier_end for c in peek.seq_data_coords) >= _MIN_LOOKAHEAD_EXTENSION:
            return True
        prev = peek
    return False


# ==========================================================================
# Pseudogenic-fragment detection
# ==========================================================================

def _is_pseudogenic_fragment(rec, current_cluster, cluster_coords, median_ref_length,
                      current_direction):
    """Return True if rec is a small pseudogenic IMX remnant to step over.

    Sub-gene sized, contributes (almost) no new MSA columns, fails
    direction check vs every member, sits at distinct gpos on same
    contig/strand as a member, and is smaller than the median size of
    cluster members it overlaps in MSA space.
    """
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


# ==========================================================================
# Wall enforcement & wall-position computation
# ==========================================================================

def _has_wall_between(wall_positions, left, right) -> bool:
    """Return True if any wall position exists strictly between left and right."""
    if not wall_positions:
        return False
    if left >= right:
        left, right = right, left
    i = bisect.bisect_right(wall_positions, left)
    return i < len(wall_positions) and wall_positions[i] < right

# node -> (gene, best hit score or None), from the GFF; set once per run by the
# caller (see set_wall_info). Without it every record outside cluster_recs is a wall.
_WALL_INFO = {}
MIN_WALL_SCORE = 20.0
# A wall does not break the walk for the gene's next exon: a clean, in-direction
# extension starting within this many MSA columns of the cluster's edge. Walls
# are mostly repeat/ERV-derived hits of other families in the host's introns,
# or genes nested in an intron (DHRSX/ZBED1).
_WALL_BRIDGE_MAX_GAP_COLS = 10
# ... and it may re-cover at most this many of the cluster's columns: family MSAs are wide and sparse, and an
# overlapping hit past a wall is often the neighbouring tandem copy.
_WALL_BRIDGE_MAX_OVERLAP_COLS = 5


def set_wall_info(info):
    """Publish node -> (gene, score) for wall filtering (before forking workers)."""
    global _WALL_INFO
    _WALL_INFO = info or {}


def compute_wall_positions(cluster_recs, node_to_gff_data, gene=None):
    """Compute wall positions from GFF data, excluding nodes in cluster_recs.

    Walls are gpos of nodes from *other* genes on the same contig/strand;
    they act as hard breaks in ``cluster_ids``. With wall info published, a
    record of *gene* itself (one an earlier stage dropped) is not a wall, nor
    is another gene's hit scoring under MIN_WALL_SCORE. Returns
    ``defaultdict({parent: {strand: sorted_list_of_positions}})``.
    """
    base = gene.split(".")[0] if gene else None
    table, positions, own = _wall_table(node_to_gff_data)
    # a gene's own records and its joining records on their own strand are not walls
    skip = {"+": set(own.get(base, ())), "-": set(own.get(base, ()))}
    for rec in cluster_recs:
        if rec.strand in ("+", "-"):
            skip[rec.strand].add(rec.node.replace("NODE_", ""))
    touched = set()
    for strand, nodes in skip.items():
        for node in nodes:
            gff = node_to_gff_data.get(node)
            if gff is not None and gff[2] == strand:
                touched.add(gff[0])

    # untouched contigs share the run's lists; callers only read them
    wall_positions = defaultdict(lambda: {"+": [], "-": []})
    for parent, by_strand in positions.items():
        if parent not in touched:
            wall_positions[parent] = by_strand
            continue
        kept = {s: [start for start, node in table[parent][s] if node not in skip[s]] for s in ("+", "-")}
        if kept["+"] or kept["-"]:
            wall_positions[parent] = kept
    return wall_positions


# (node map, wall info, map size, {parent: {strand: [(start, node)]}}, {parent: {strand: [start]}}, {gene: nodes})
_WALL_TABLE = None


def _wall_table(node_to_gff_data):
    """The run's walls, built once per node map: sorted (start, node) per contig and strand, positions
    alone, and each gene's own nodes. Hits under MIN_WALL_SCORE are never walls."""
    global _WALL_TABLE
    if (_WALL_TABLE is None or _WALL_TABLE[0] is not node_to_gff_data or _WALL_TABLE[1] is not _WALL_INFO
            or _WALL_TABLE[2] != len(node_to_gff_data)):
        table = defaultdict(lambda: {"+": [], "-": []})
        own = defaultdict(set)
        for node, (parent, start, gff_strand) in node_to_gff_data.items():
            info = _WALL_INFO.get(node)
            if info is not None:
                own[info[0]].add(node)
                if info[1] is not None and info[1] < MIN_WALL_SCORE:
                    continue
            if gff_strand in ("+", "-"):
                table[parent][gff_strand].append((start, node))
        for by_strand in table.values():
            for lst in by_strand.values():
                lst.sort()
        positions = {p: {s: [start for start, _ in v[s]] for s in ("+", "-")} for p, v in table.items()}
        _WALL_TABLE = (node_to_gff_data, _WALL_INFO, len(node_to_gff_data), dict(table), positions, dict(own))
    return _WALL_TABLE[3:]
