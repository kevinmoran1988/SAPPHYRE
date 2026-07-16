"""REWIND VARIANT of directional clustering for split-alignment hits.

Experimental variant for testing.  Snapshot the cluster state at each
accept.  Before committing a PATH D break, tentatively un-accept the
most recent record and re-classify the break-trigger against the
prior frontier.  If the break-trigger now fits cleanly, commit the
un-accept (drop the rewound record) and continue with the new
classification.  If it still breaks, redo the original accept and
proceed with the break normally.

Single-step only -- try undoing the most recent accept and see if
the break-trigger now fits.  No iterative backtracking; if a single
step doesn't rescue the break, the break commits as normal.

Rewound records are dropped, not stashed.  They were already shown
to be the wrong accept (they caused the next record to break), so
they don't get re-considered for the current cluster or any later
cluster.

Pass 1 of the alt-splice pipeline. Each candidate is classified along
two axes against the cluster being built:

  - extends: directional adjacency to the frontier with meaningful new
    MSA content
  - overlaps: aggregate overlap with cluster content >= threshold

The four (extends, overlaps) combinations route to:

  Path A (extends, low overlap)   - clean extension; accept
  Path B (overlaps, no extension) - module / paralog / pseudogenic fragment
  Path C (extends, overlaps)      - extension with seam; fragment-guard
                                    + pairwise paralog check
  Path D (neither)                - virtual-module partner / pseudogenic fragment
                                    / break

Output: ``ClusterResult`` objects whose ``ClusterMember`` entries carry
the role they entered with ("extending" / "module") and a
``module_slot`` ID populated during the main loop.
"""

import os
from collections import defaultdict
from dataclasses import dataclass, field
from functools import cached_property
import bisect
from typing import Dict, List, Optional, Set, Tuple

from sapphyre_tools import get_overlap
from .split_calc import calculate_split


# ---- Debug logging for clustering -----------------------------------------
# Messages are buffered in memory per-process so concurrent workers don't
# interleave their output in a shared file.  Callers drain the buffer with
# ``take_cluster_debug_log`` at a natural boundary and emit the lines
# grouped per gene.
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


# ---- Constants -----------------------------------------------------------
_MIN_MODULE_OVERLAP = 0.80
_MIN_INTRON_BP = 15
_SUB_GENE_FRACTION = 0.40
_FRAGMENT_SUBSET_THRESHOLD = 0.80
_PAIRWISE_FRAGMENT_GUARD = 0.20  # member-overlap floor for paralog check
_FRONTIER_RECOVER_CAP = 0.80  # above this, frontier overlap is a copy not a seam
_MIN_LOOKAHEAD_EXTENSION = 10   # MSA cols past frontier required to count as
                                # a real column-walk extension (filters out
                                # alignment-edge slop where another gene's
                                # last exon crosses frontier.end by 1-2 cols)
_MIN_PAIR_SPAN_OVERLAP = 0.40   # overlap / larger_span floor (rejects small fragment of big record)
_MIN_TRIMMED_DATA_COLS = 10     # min trimmed data cols per side post-intersection
_CONTAINMENT_EDGE_TOL = 5       # cols of tolerance for "touches container edge"
_MODULE_PSEUDOGENE_RATIO = 0.75  # module member < this * slot max -> flag as fragment pseudogene
_REP_MIN_LEN_GAIN = 10          # min non-constitutive col gain for a longer
                                # variant to override the reading-order rep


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
    """A finalized cluster.

    ``members`` are the ClusterMember objects (after subset-fragment
    eviction).  ``module_slots`` lists each slot as bare node names
    in reading order.  ``isoform_rows`` are the emitted CSV rows.
    """
    members: list
    id_range: tuple
    coverage: float
    module_slots: list = field(default_factory=list)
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


# ---- Module detection --------------------------------------------------

def _effective_edges(rec, cluster_members, ref_columns, exclude=None):
    """Edges of rec after resolve would trim its overlap with adjacent
    constitutive exons. A shared splice edge is often masked by an
    unresolved overlap with the upstream exon; trimming against the
    tightest non-co-alternative neighbour via the resolve split reveals
    it. Co-alternatives (heavy mutual overlap) are excluded so slot
    siblings never trim each other. Returns (eff_start, eff_end)."""
    rs, re = rec.start, rec.end
    rcoords = rec.seq_data_coords
    if not rcoords or ref_columns is None:
        return rs, re

    def _coalt(m):
        ov = len(m.seq_data_coords & rcoords)
        sm = min(len(m.seq_data_coords), len(rcoords))
        return sm > 0 and ov / sm >= _MIN_MODULE_OVERLAP

    cands = [m for m in cluster_members
             if m is not rec and m is not exclude
             and m.seq_data_coords and not _coalt(m)]
    # tightest upstream predecessor (ends nearest rec.start)
    ups = [m for m in cands if m.start < rs and m.end > rs]
    eff_s = rs
    if ups:
        u = min(ups, key=lambda m: m.end)
        eff_s = calculate_split(u.seq, rec.seq, max(u.start, rs),
                                min(u.end, re), ref_columns)
    # tightest downstream successor (starts nearest rec.end)
    dns = [m for m in cands if m.end > re and m.start < re]
    eff_e = re
    if dns:
        d = max(dns, key=lambda m: m.start)
        eff_e = calculate_split(rec.seq, d.seq, max(rs, d.start),
                                min(re, d.end), ref_columns)
    return eff_s, eff_e


def _monotone_with_cluster(cand, partner, cluster_members, module_rec_ids=None):
    """cand's gpos must stay monotone (genomic<->MSA) against the
    constitutive members lying entirely before/after it in MSA. Module
    members are excluded: cassette alternatives in a tandem array are
    genomically ordered independently of MSA, so comparing against them
    is invalid. A fragment from a separate genomic copy still fails here,
    because it is out of order against the constitutive backbone."""
    if (not cluster_members or cand.genomic_start is None
            or not cand.seq_data_coords):
        return True
    module_rec_ids = module_rec_ids or frozenset()
    minus = cand.strand == "-"
    for m in cluster_members:
        if (m is cand or m is partner or m.genomic_start is None
                or not m.seq_data_coords or id(m) in module_rec_ids):
            continue
        if cand.max_data_col < m.min_data_col:
            cand_first = True
        elif m.max_data_col < cand.min_data_col:
            cand_first = False
        else:
            continue
        gt = cand.genomic_start > m.genomic_start
        if (gt == cand_first) != minus:
            return False
    return True


def _is_module_pair(rec_a, rec_b, median_ref_length=None,
                      cluster_members=None,
                      in_established_slot=False, ref_columns=None,
                      module_rec_ids=None):
    """Module-pair geometry plus upstream cluster member context.

    ``in_established_slot`` relaxes size-driven gates when the
    candidate would join a module slot that already exists.
    """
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

    # An alternative must sit at the slot's genomic locality: monotone
    # (genomic<->MSA) with the constitutive members. A fragment from a
    # separate copy aligns onto the columns but is genomically out of order.
    if (not _monotone_with_cluster(rec_a, rec_b, cluster_members, module_rec_ids)
            or not _monotone_with_cluster(rec_b, rec_a, cluster_members, module_rec_ids)):
        return False

    # Forward containment (rec_a's data ⊆ rec_b's data) is admitted
    # only when the candidate edge-touches the container at one MSA
    # boundary -- truncated-alignment module signature.  No edge
    # contact defers to Path B containment branch.
    if not in_established_slot:
        if (rec_a.seq_data_coords <= rec_b.seq_data_coords
                and not _edge_touches(rec_a, rec_b)):
            return False

    msa_lo = max(rec_a.start, rec_b.start)
    msa_hi = min(rec_a.end, rec_b.end)
    if msa_hi <= msa_lo:
        return False
    shares_edge = (
        abs(rec_a.start - rec_b.start) <= _CONTAINMENT_EDGE_TOL
        or abs(rec_a.end - rec_b.end) <= _CONTAINMENT_EDGE_TOL
    )
    if not shares_edge and ref_columns is not None and cluster_members:
        # Raw edges miss a shared acceptor masked by an unresolved
        # overlap with the upstream exon; re-test on resolve-effective
        # edges. The >=0.80 data-overlap gate below still applies.
        ea_s, ea_e = _effective_edges(rec_a, cluster_members, ref_columns,
                                      exclude=rec_b)
        eb_s, eb_e = _effective_edges(rec_b, cluster_members, ref_columns,
                                      exclude=rec_a)
        shares_edge = (
            abs(ea_s - eb_s) <= _CONTAINMENT_EDGE_TOL
            or abs(ea_e - eb_e) <= _CONTAINMENT_EDGE_TOL
        )
    if not in_established_slot:
        larger_span = max(rec_a.end - rec_a.start, rec_b.end - rec_b.start)
        if larger_span > 0 and (msa_hi - msa_lo) / larger_span < _MIN_PAIR_SPAN_OVERLAP:
            return False
        if not shares_edge:
            return False

    a_in = {c for c in rec_a.seq_data_coords if msa_lo <= c < msa_hi}
    b_in = {c for c in rec_b.seq_data_coords if msa_lo <= c < msa_hi}
    if len(a_in) < _MIN_TRIMMED_DATA_COLS or len(b_in) < _MIN_TRIMMED_DATA_COLS:
        return False

    smaller_in = min(len(a_in), len(b_in))
    if not in_established_slot:
        if smaller_in / max(len(a_in), len(b_in)) < 0.50:
            return False
    if len(a_in & b_in) / smaller_in < _MIN_MODULE_OVERLAP:
        return False

    if in_established_slot and not shares_edge:
        if len(a_in & b_in) / len(rec_a.seq_data_coords) < _MIN_MODULE_OVERLAP:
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
        _dbg("    => RESCUED module pair %s vs %s "
             "(size_ratio %.2f -> %.2f)",
             _bare(rec_a.node), _bare(rec_b.node),
             full_ratio, smaller_in / max(len(a_in), len(b_in)))
    return True


def _is_module_of_any(rec, cluster_members, median_ref_length=None,
                         established_recs=None, ref_columns=None):
    """Return True if rec is a module of any member in cluster_members."""
    # Relax gates only vs members already in a slot (per-partner).
    established_recs = established_recs or frozenset()
    return any(
        _is_module_pair(rec, m, median_ref_length, cluster_members,
                          in_established_slot=id(m) in established_recs,
                          ref_columns=ref_columns,
                          module_rec_ids=established_recs)
        for m in cluster_members
    )


def _module_partners(rec, cluster_members, median_ref_length=None,
                        established_recs=None, ref_columns=None):
    """Return the subset of cluster_members that module-pair with rec."""
    # Relax gates only vs members already in a slot (per-partner).
    established_recs = established_recs or frozenset()
    return [
        m for m in cluster_members
        if _is_module_pair(rec, m, median_ref_length, cluster_members,
                             in_established_slot=id(m) in established_recs,
                             ref_columns=ref_columns,
                             module_rec_ids=established_recs)
    ]


def _log_decisive_rescue(rec, cluster_members, median_ref_length,
                         established_recs, ref_columns):
    """Log EFFECTIVE-EDGE-RESCUE once, only when rec is a module because
    of the effective-edge rescue: a module with ref_columns but not
    without. A record already sharing a raw edge with some slot member
    is not decisive and is not logged."""
    if ref_columns is None:
        return
    established_recs = established_recs or frozenset()
    # Not decisive if rec already module-pairs with someone on raw edges.
    if _is_module_of_any(rec, cluster_members, median_ref_length,
                         established_recs=established_recs, ref_columns=None):
        return
    for m in cluster_members:
        est = id(m) in established_recs
        if not _is_module_pair(rec, m, median_ref_length, cluster_members,
                               in_established_slot=est, ref_columns=ref_columns):
            continue
        if _is_module_pair(rec, m, median_ref_length, cluster_members,
                           in_established_slot=est, ref_columns=None):
            continue  # this partner matched on raw edges, not the rescue
        ea_s, ea_e = _effective_edges(rec, cluster_members, ref_columns, exclude=m)
        eb_s, eb_e = _effective_edges(m, cluster_members, ref_columns, exclude=rec)
        _dbg("    EFFECTIVE-EDGE-RESCUE %s vs %s "
             "(raw [%d,%d]/[%d,%d] -> eff [%d,%d]/[%d,%d])",
             _bare(rec.node), _bare(m.node),
             rec.start, rec.end, m.start, m.end,
             ea_s, ea_e, eb_s, eb_e)
        return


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


def _classify_module_slots(module_slots, shared_recs):
    """Classify module slots as terminal (N/C) or internal.

    Terminal if no constitutive (shared) exon has data columns beyond
    the slot's MSA range (N-terminal: nothing before slot's earliest
    col; C-terminal: nothing after its latest). Returns
    ``(terminal_slots [(slot, label)], internal_slots [slots])``.
    """
    if not shared_recs:
        return [], list(module_slots)

    shared_min, shared_max = _col_extent(shared_recs)
    if shared_min is None:
        return [], list(module_slots)

    terminal = []
    internal = []
    for slot in module_slots:
        slot_min, slot_max = _col_extent(slot)
        if slot_min is None:
            internal.append(slot)
            continue

        is_n_terminal = slot_min <= shared_min
        is_c_terminal = slot_max >= shared_max
        if is_n_terminal or is_c_terminal:
            label = "N-terminal" if is_n_terminal else "C-terminal"
            terminal.append((slot, label))
        else:
            internal.append(slot)

    return terminal, internal


# ---- Pseudogenic fragment detection -------------------------------------------------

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
    """Return True if rec genomically overlaps any member at same parent/strand.

    Promotes split-alignment hits with complementary protein-model
    coordinates into Path A even when they're too far apart in MSA
    space for the standard direction check. One coding region split
    across two alignments is one cluster, not two.
    """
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


# ---- Frontier monotonicity (module short-circuit guard) --------------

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
            break
        if peek.end - frontier_end >= _MIN_LOOKAHEAD_EXTENSION:
            return True
        prev = peek
    return False


# ---- Two-axis classification --------------------------------------------

def classify_candidate(
    rec, cluster_members, cluster_coords, frontier_rec, current_direction,
    max_gap, max_candidate_overlap, min_new_fraction, min_new_coverage,
    median_ref_length,
):
    """Compute (extends, overlaps, direction, metrics) for a candidate.

    extends: directional adjacency to ``frontier_rec`` AND meaningful
      new MSA content (modules report False here).
    overlaps: max(cand-side, cluster-side) ratio >= ``max_candidate_overlap``.
    direction: inferred against frontier (None if no adjacency).
    Virtual-module promotion: genomic overlap with a member promotes to Path A.
    """
    overlap_cols = rec.seq_data_coords & cluster_coords
    overlap_vs_cand = len(overlap_cols) / max(1, len(rec.seq_data_coords))
    overlap_vs_cluster = len(overlap_cols) / max(1, len(cluster_coords))
    candidate_overlap = max(overlap_vs_cand, overlap_vs_cluster)
    overlaps = candidate_overlap >= max_candidate_overlap

    new_cols = rec.seq_data_coords - cluster_coords
    new_fraction = len(new_cols) / max(1, len(rec.seq_data_coords))
    new_coverage = (
        len(new_cols) / median_ref_length if median_ref_length else 0.0
    )
    has_new_content = (
        new_fraction >= min_new_fraction or new_coverage >= min_new_coverage
    )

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

    extends = (direction is not None) and has_new_content

    virtual_module_promoted = False
    if not extends and not overlaps and has_new_content:
        if _is_virtual_module_partner(rec, cluster_members):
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


def _reverse_contained_union_size(rec, members_meta):
    """Total unique data cols across all cluster members the candidate
    reverse-contains.  See main directional_cluster.py for details.
    """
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
    """Return (member_rec, direction, ratio) for a containing/contained match.

    direction = "forward" (rec data ⊆ member data) or "reverse" (member ⊆ rec).
    ratio = smaller_data_count / larger_data_count.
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
    fallback = None
    for m in members_meta:
        m_rec = m.rec
        m_cols = m_rec.seq_data_coords
        m_len = len(m_cols)
        if m_len == 0:
            continue
        if (rec.start >= m_rec.start and rec.end <= m_rec.end
                and rec_cols.issubset(m_cols)):
            # Edge-touching counted in data-col space so an internal-gap
            # stretch in the container (e.g. joined `X&&Y` records) doesn't
            # inflate the apparent edge gap.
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
                         exclude_rec=None):
    """rec mutually overlaps any member as a paralog; module members windowed."""
    len_r = len(rec.seq_data_coords)
    rescued_by_window = None
    # A seed-only cluster has no walk behind it, so heavy overlap with the seed
    # is paralog evidence, not a frontier seam. Tandem copies separate here.
    if len(members_meta) < 2:
        exclude_rec = None
    for member in members_meta:
        m_rec = member.rec
        # Frontier seam is not paralog evidence; a real copy re-covers
        # members the cluster already walked past. But a candidate that
        # re-covers most of the frontier itself is a second full-length
        # copy, not a seam, so keep the frontier in the scan there.
        if m_rec is exclude_rec:
            fov = len(rec.seq_data_coords & m_rec.seq_data_coords)
            if fov / max(1, len(m_rec.seq_data_coords)) < _FRONTIER_RECOVER_CAP:
                continue
        full_coords = m_rec.seq_data_coords
        window = _module_rep_window(member, members_meta)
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


# ---- Module slot bookkeeping during the loop ------------------------

def _assign_module_slot(new_member, partner_members, members_meta):
    """Assign or merge a module slot ID for new_member and its partners.

    ``members_meta`` is the list of ClusterMember objects parallel to
    the cluster's accepted records; partners are looked up by identity
    of their underlying ``rec``. Returns the assigned slot ID.
    """
    partner_ids = {id(m.rec): m for m in members_meta}
    partner_metas = [partner_ids[id(p)] for p in partner_members
                     if id(p) in partner_ids]

    existing = {m.module_slot for m in partner_metas
                if m.module_slot is not None}

    if not existing:
        used = {m.module_slot for m in members_meta
                if m.module_slot is not None}
        new_id = 0
        while new_id in used:
            new_id += 1
        for m in partner_metas:
            m.module_slot = new_id
        new_member.module_slot = new_id
        return new_id

    target = min(existing)
    for m in members_meta:
        if m.module_slot is not None and m.module_slot in existing:
            m.module_slot = target
    for m in partner_metas:
        if m.module_slot is None:
            m.module_slot = target
    new_member.module_slot = target
    return target


def _build_module_slots(members_meta):
    """Slot members_meta entries by ``module_slot`` ID.

    Returns a list of lists of ClusterRec objects, each sorted by
    genomic_start in reading order (ascending plus, descending minus).
    Singleton slots (no surviving partner) are dropped.
    """
    by_slot = defaultdict(list)
    for m in members_meta:
        if m.module_slot is None:
            continue
        by_slot[m.module_slot].append(m.rec)

    slots = []
    for gid in sorted(by_slot):
        recs = by_slot[gid]
        if len(recs) < 2:
            continue
        is_minus = any(r.strand == "-" for r in recs)
        recs_sorted = sorted(
            recs,
            key=lambda r: r.genomic_start if r.genomic_start is not None else 0,
            reverse=is_minus,
        )
        slots.append(recs_sorted)
    return slots


def _coalesce_split_fragments(slot):
    """Coalesce intron-split fragments within a module slot.

    Returns a list of variant-units, where each unit is a list of recs
    that together form one biological variant.

    A module slot is sorted by genomic_start in the gene's reading
    order (ascending on plus strand, descending on minus).  Two members
    at consecutive sorted positions are tiling fragments of one
    ancestral exon when their data sets are disjoint: module-pair
    geometry requires competing alt-modules to share their splice-
    slot columns, so disjoint data within a slot rules out the
    competing-variant interpretation -- the pieces don't share columns
    because the intron sits between them, and they're genomically
    adjacent because no other variant comes between two pieces of one
    ancestral exon.

    Union-find on the consecutive-and-disjoint relation chains 3+
    fragments (an exon split by two introns produces three adjacent
    pieces).  Tiling fragments must be MUTUALLY disjoint, so a fragment
    only joins a unit when it is disjoint from every member already in
    it -- adjacent disjointness alone would chain a competing alternative
    (which overlaps a non-adjacent unit member) into a tiling unit.
    """
    n = len(slot)
    if n < 2:
        return [[r] for r in slot]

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
        a = slot[i]
        b = slot[i + 1]
        if not a.seq_data_coords or not b.seq_data_coords:
            continue
        if a.parent != b.parent or a.strand != b.strand:
            continue
        if len(a.seq_data_coords & b.seq_data_coords) > _CONTAINMENT_EDGE_TOL:
            continue
        # b must be disjoint from every member already chained with a.
        if any(len(slot[k].seq_data_coords & b.seq_data_coords) > _CONTAINMENT_EDGE_TOL
               for k in comp[find(i)]):
            continue
        union(i, i + 1)

    units_by_root = defaultdict(list)
    for i in range(n):
        units_by_root[find(i)].append(slot[i])
    # Order each unit's members by their sorted-slot position; order
    # units by the earliest position they contain (preserves the
    # original gpos-sorted reading order of the slot).
    order = sorted(units_by_root.keys(),
                   key=lambda r: min(slot.index(m) for m in units_by_root[r]))
    return [units_by_root[r] for r in order]


def _unit_gpos_span(unit):
    """(min, max) genomic_start over a variant unit's records."""
    gs = [r.genomic_start for r in unit if r.genomic_start is not None]
    return (min(gs), max(gs)) if gs else (0, 0)


def _slot_msa_key(slot_units):
    """Mean first-data-column of a slot's units, for 5'->3' ordering."""
    cols = [min(r.seq_data_coords) for u in slot_units for r in u
            if r.seq_data_coords]
    return sum(cols) / len(cols) if cols else 0


def _monotone_partners(focal_gi, focal_unit, expand_slots, base_units):
    """Pick one unit per other slot so the isoform is a monotone gpos path.

    A transcript splices 5'->3': as MSA columns advance, gpos must advance.
    Holding the other slots at their base rep can therefore emit an
    impossible isoform when a segmental duplication puts a second copy of a
    module downstream of the base copy of a later module. Keep each
    base rep when it is already compatible (so a gene with gpos-disjoint,
    MSA-ordered slots is untouched) and otherwise re-pick the nearest
    compatible unit.
    """
    n = len(expand_slots)
    order = sorted(range(n), key=lambda g: _slot_msa_key(expand_slots[g][0]))
    pos = order.index(focal_gi)
    chosen = {focal_gi: focal_unit}

    prev_hi = _unit_gpos_span(focal_unit)[1]
    for g in order[pos + 1:]:
        base = base_units[g]
        if base is not None and _unit_gpos_span(base)[0] > prev_hi:
            pick = base
        else:
            later = [u for u in expand_slots[g][0]
                     if _unit_gpos_span(u)[0] > prev_hi]
            pick = (min(later, key=lambda u: _unit_gpos_span(u)[0])
                    if later else base)
        chosen[g] = pick
        if pick is not None:
            prev_hi = max(prev_hi, _unit_gpos_span(pick)[1])

    next_lo = _unit_gpos_span(focal_unit)[0]
    for g in reversed(order[:pos]):
        base = base_units[g]
        if base is not None and _unit_gpos_span(base)[1] < next_lo:
            pick = base
        else:
            earlier = [u for u in expand_slots[g][0]
                       if _unit_gpos_span(u)[1] < next_lo]
            pick = (max(earlier, key=lambda u: _unit_gpos_span(u)[1])
                    if earlier else base)
        chosen[g] = pick
        if pick is not None:
            next_lo = min(next_lo, _unit_gpos_span(pick)[0])

    return chosen


def _detect_paralog_lanes(expand_slots, _legacy=False):
    """Return paralog lanes if module slots form linked transcript paths.

    Two module slots are "linked" when each chromosomal paralog
    contributes one variant to each slot.  An isoform must then pick
    every module-position variant from a single paralog -- you can't
    mix paralog 3's variant at slot 0 with paralog 4's at slot 1
    (the spliceosome can't jump chromosomal copies mid-transcript).

    Lane detection:
    - All slots must have the same number of variant-units.
    - Sort each slot's units by min gpos and pair by sort index across
      slots (i-th unit of every slot forms lane i).
    - Each lane's gpos range = (min gpos, max gpos) over its members.
    - Lanes must be MUTUALLY DISJOINT in gpos.  Disjoint ranges =
      separate chromosomal copies; overlapping ranges = alt-splice
      within one paralog (no linkage).

    Returns lanes sorted by ascending min gpos (earliest first = base
    lane) -- or ``None`` if the linkage preconditions don't hold,
    leaving the caller in per-variant emission mode.
    """
    if not expand_slots:
        return None
    # Lanes link variants *across* slots; a single slot is plain
    # alt-splice, not lanes. ``_legacy`` skips the guard to reproduce the
    # old pick for change logging.
    if not _legacy and len(expand_slots) < 2:
        return None
    sizes = [len(slot_units) for slot_units, _ in expand_slots]
    if len(set(sizes)) > 1 or sizes[0] < 2:
        return None
    n_lanes = sizes[0]

    def _unit_gpos_min(unit):
        gs = [r.genomic_start for r in unit if r.genomic_start is not None]
        return min(gs) if gs else 0

    def _unit_gpos_max(unit):
        gs = [r.genomic_start for r in unit if r.genomic_start is not None]
        return max(gs) if gs else 0

    sorted_slots = [
        sorted(slot_units, key=_unit_gpos_min)
        for slot_units, _ in expand_slots
    ]

    lanes = [
        [sorted_slots[g][i] for g in range(len(expand_slots))]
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


def _flag_module_pseudogenes(module_slots):
    """Bare names of module members < ratio * slot max seq_data_coords.

    Intron-split fragments of one variant (detected by
    ``_coalesce_split_fragments``) are pooled before the comparison, so
    a small fragment whose union with its sibling clears the threshold
    isn't flagged as pseudogenic for being individually small.
    """
    flagged = set()
    for slot in module_slots:
        if len(slot) < 2:
            continue
        units = _coalesce_split_fragments(slot)
        unit_sizes = [
            sum(len(r.seq_data_coords) for r in u) for u in units
        ]
        max_size = max(unit_sizes)
        if max_size == 0:
            continue
        threshold = max_size * _MODULE_PSEUDOGENE_RATIO
        for unit, total in zip(units, unit_sizes):
            if total < threshold:
                flagged.update(_bare(r.node) for r in unit)
    return flagged


# ---- Subset-fragment eviction (post-loop) -------------------------------

def _evict_subset_fragments(members_meta, median_ref_length):
    """Drop members whose columns are subsets of larger members at distinct loci.

    Pseudogenic echoes (e.g., from local duplications) can enter as the
    seed before a larger module arrives; the pairwise gate's fragment
    guard protects them from rejection, so they need post-hoc removal.
    Members in the same module slot are protected.

    Sorted+bucketed sweep replaces the previous K^2 over the full list:
    eviction is one-way (smaller-than-larger), so sorting by ascending
    column count and starting the inner loop at i+1 halves visits, and
    pre-bucketing by (parent, strand) skips cross-bucket pairs entirely.
    """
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
                if (mem_a.module_slot is not None
                        and mem_b.module_slot == mem_a.module_slot):
                    _dbg("  SKIP eviction of %s vs %s -- same module slot",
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
    against the isoform's focal (module) members. A constitutive member
    that is genomically out of order for a given variant's module choice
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


def _build_isoform_rows(gene, cluster_index, members_meta, module_slots,
                         cluster_coverage, ambiguous_positions,
                         ambiguous_fraction, module_pseudogenes=None):
    """Build (IsoformRow list, rep-node set) for one cluster.

    No module slots: emit one base row with every member.  Otherwise
    pick a base representative per module slot (the legacy reading-order
    pick unless another variant is longer by >= _REP_MIN_LEN_GAIN non-
    constitutive columns), then emit:
      - one base row (suffix=None) = shared + every slot's base rep,
      - one row per non-base variant = shared + base reps of all OTHER
        slots + that variant.
    Each non-base row substitutes exactly ONE position relative to the
    base; placeholders don't jitter slot-by-slot based on the focal's
    gpos.  Identical iso_nodes sets dedupe via ``emitted``.

    The returned rep-node set is the chosen rep per slot; the caller
    leads each module slot with it so the genome_resolve trim window
    matches the CSV representative.
    """
    all_node_names = sorted({_bare(m.rec.node) for m in members_meta})
    module_pseudogenes = module_pseudogenes or set()

    if not module_slots:
        # No module slots -> no trim reps to sync.
        return [IsoformRow(
            gene=gene,
            cluster_index=cluster_index,
            isoform_suffix=None,
            count=len(members_meta),
            coverage=cluster_coverage,
            ambiguous_positions=ambiguous_positions,
            ambiguous_fraction=ambiguous_fraction,
            nodes=all_node_names,
            pseudo_tag="",
            label="",
        )], set()

    # Single-survivor slots (< 2 non-pseudogenic members) don't expand to
    # IMX: only one valid alternative, no real mutually-exclusive pair. The
    # valid survivor becomes constitutive; the pseudogenic gets a tagged
    # row of its own (label="" so isoform_type is blank, not IMX).
    expanded_slots = []
    dissolved_slots = []
    for slot in module_slots:
        valid_count = sum(
            1 for r in slot if _bare(r.node) not in module_pseudogenes
        )
        if valid_count >= 2:
            expanded_slots.append(slot)
        else:
            dissolved_slots.append(slot)

    expanded_module_names = {
        _bare(rec.node) for slot in expanded_slots for rec in slot
    }
    dissolved_pseudo_names = {
        _bare(rec.node)
        for slot in dissolved_slots for rec in slot
        if _bare(rec.node) in module_pseudogenes
    }
    excluded_from_shared = expanded_module_names | dissolved_pseudo_names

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

    terminal_slots, internal_slots = _classify_module_slots(
        expanded_slots, shared_recs,
    )

    # Each entry: (variant_units, label).  A variant-unit is one or more
    # recs that together form one biological variant.  Mutually-exclusive
    # alt-modules are single-rec units; intron-split fragments of one
    # ancestral exon coalesce into a multi-rec unit so the module is
    # treated as one variant for placeholder/row purposes.
    expand_slots = []
    for slot, label in terminal_slots:
        expand_slots.append((_coalesce_split_fragments(slot), label))
    for slot in internal_slots:
        expand_slots.append((_coalesce_split_fragments(slot), "IMX"))

    def _unit_names(unit):
        return [_bare(r.node) for r in unit]

    def _unit_is_pseudogenic(unit):
        # A unit is fully pseudogenic only if every rec in it is flagged
        # (pooled-size flagging means split fragments stand or fall as
        # one).  We check 'all' for symmetry with that pooling.
        return all(_bare(r.node) in module_pseudogenes for r in unit)

    # Paralog-lane detection: if every module slot has the same
    # number of variant-units and the units pair up across slots into
    # gpos-disjoint lanes, the cluster contains multiple chromosomal
    # paralogs and isoforms must pick all positions from one lane.
    # Otherwise fall through to per-variant emission (alt-splice mode).
    _shared_cols = set()
    for _r in shared_recs:
        _shared_cols.update(_r.seq_data_coords)

    def _unit_aligned_len(unit):
        # Columns outside the constitutive backbone = the variant's
        # genuine (post-trim) slot extent, so a copy bleeding into a
        # constitutive exon scores only its non-overlapping part.
        cols = set()
        for r in unit:
            cols.update(r.seq_data_coords)
        return len(cols - _shared_cols)

    def _legacy_base_units(detected_lanes):
        """Old per-slot pick: first lane if lanes, else earliest non-
        pseudogenic in reading order. One entry per slot."""
        if detected_lanes is not None:
            return list(detected_lanes[0])
        bu = []
        for slot_units, _label in expand_slots:
            if not slot_units:
                bu.append(None)
                continue
            valid = [u for u in slot_units if not _unit_is_pseudogenic(u)]
            pool = valid if valid else slot_units
            bu.append(pool[0])
        return bu

    # Keep the old pick unless another variant is longer by >=
    # _REP_MIN_LEN_GAIN, so the full-length exon displaces a short copy
    # but near-equal variants don't swap. Genuine lanes are left intact.
    lanes = _detect_paralog_lanes(expand_slots)
    legacy_lanes = _detect_paralog_lanes(expand_slots, _legacy=True)
    legacy_base = _legacy_base_units(legacy_lanes)

    if lanes is not None:
        base_units = list(lanes[0])
    else:
        base_units = []
        for g, (slot_units, _label) in enumerate(expand_slots):
            anchor = legacy_base[g] if g < len(legacy_base) else None
            if not slot_units:
                base_units.append(anchor)
                continue
            valid = [u for u in slot_units if not _unit_is_pseudogenic(u)]
            pool = valid if valid else slot_units
            base_anchor = anchor if anchor is not None else pool[0]
            cand = max(pool, key=_unit_aligned_len)
            if (_unit_aligned_len(cand) - _unit_aligned_len(base_anchor)
                    >= _REP_MIN_LEN_GAIN):
                base_units.append(cand)
            else:
                base_units.append(base_anchor)

    # Rep node per slot (longest non-constitutive rec of the chosen unit;
    # dissolved slots -> their survivor). Drives the genome_resolve trim
    # window, kept in sync with the CSV base pick above.
    def _rec_extent(r):
        return len(set(r.seq_data_coords) - _shared_cols)
    slot_reps = set()
    for u in base_units:
        if u:
            slot_reps.add(max(u, key=_rec_extent).node)
    for slot in dissolved_slots:
        survivors = [r for r in slot
                     if _bare(r.node) not in module_pseudogenes]
        if survivors:
            slot_reps.add(max(survivors, key=_rec_extent).node)

    # Grep "REP-CHANGE" for affected taxa to reprocess (anchor guarantees
    # new == legacy except where a longer exon won).
    if _log_enabled:
        new_names = {n for u in base_units if u for n in _unit_names(u)}
        old_names = {n for u in legacy_base if u for n in _unit_names(u)}
        if new_names != old_names:
            def _units_len(units):
                cols = set()
                for u in units:
                    if u:
                        for r in u:
                            cols.update(r.seq_data_coords)
                return len(cols)
            old_len = _units_len(legacy_base)
            new_len = _units_len(base_units)
            _dbg(
                "REP-CHANGE gene=%s cluster=%s old=%s (len=%d) "
                "new=%s (len=%d) delta=%+d",
                gene, cluster_index,
                ";".join(sorted(old_names)) or "(none)", old_len,
                ";".join(sorted(new_names)) or "(none)", new_len,
                new_len - old_len,
            )

    base_unit_names = []
    for u in base_units:
        if u is not None:
            base_unit_names.extend(_unit_names(u))

    rows = []
    iso_counter = 0
    emitted = set()

    # Emit base row first: focal = base_units[0], placeholders = base_units[1..].
    # This guarantees suffix=None goes to the canonical "earliest
    # non-pseudogenic of each slot" combination regardless of where
    # pseudogenic variants happen to fall in iteration order.
    if expand_slots and base_units and base_units[0] is not None:
        iso_nodes = sorted(
            _shared_for(base_unit_names) | set(base_unit_names))
        row_key = tuple(iso_nodes)
        emitted.add(row_key)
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
            label=expand_slots[0][1],
        ))
        iso_counter = 1
    elif dissolved_slots and shared_names:
        # Dissolved-only: every slot collapsed to a single survivor. Emit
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

    # Non-base rows.
    #
    # Paralog-lane mode: one row per non-base lane.  Each lane row
    # substitutes ALL of the lane's units simultaneously -- you can't
    # mix paralog variants across positions.
    #
    # Per-variant mode: one row per non-base variant per slot, each
    # row substituting one position relative to the base.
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
                label=expand_slots[0][1] if expand_slots else "",
            ))
            iso_counter += 1
        expand_slots_for_substitution = []
    else:
        expand_slots_for_substitution = expand_slots

    for gi, (slot_units, label) in enumerate(expand_slots_for_substitution):
        if base_units[gi] is None:
            continue
        for unit in slot_units:
            if unit is base_units[gi]:
                continue  # already emitted as base
            # Partners re-picked per focal so the row stays a monotone gpos
            # path; identical to the old fixed base reps unless a duplication
            # makes them incompatible.
            partners = _monotone_partners(
                gi, unit, expand_slots_for_substitution, base_units)
            other_unit_names = []
            for j in range(len(expand_slots_for_substitution)):
                if j == gi or partners.get(j) is None:
                    continue
                other_unit_names.extend(_unit_names(partners[j]))
            focal_names = _unit_names(unit)
            combined_focal = set(other_unit_names) | set(focal_names)
            iso_nodes = sorted(
                _shared_for(combined_focal) | combined_focal
            )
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
                label=label,
            ))
            iso_counter += 1

    # Fragment-row default focals = base unit names (flat).
    default_focal_names = base_unit_names

    for slot in dissolved_slots:
        # Tag the fragment by where its slot sits, using the same
        # classifier the expanded slots use (internal -> IMX). The
        # pseudogenic nature is carried by the pseudogenic column, not by
        # blanking the type -- an emitted isoform must always have a tag.
        _terminal, _ = _classify_module_slots([slot], shared_recs)
        slot_label = _terminal[0][1] if _terminal else "IMX"

        # Survivor names are members of this dissolved slot that aren't
        # flagged pseudogenic; the pseudogenic in this slot SUBSTITUTES
        # for the survivor in the fragment row, so we exclude the
        # survivor (which is in shared_names by default-focal logic) from
        # the row's nodes -- otherwise the row would have both.
        survivor_names = {
            _bare(r.node) for r in slot
            if _bare(r.node) not in module_pseudogenes
        }
        for rec in slot:
            if _bare(rec.node) not in module_pseudogenes:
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
                label=slot_label,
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
        )], slot_reps

    # Base row (suffix=None) is the anchor others diff against, not an
    # alternative; label it BASE rather than letting it inherit a slot
    # type. Only when alternatives exist -- a lone row stays constitutive.
    if len(rows) > 1:
        for row in rows:
            if row.isoform_suffix is None:
                row.label = "BASE"
                break

    return rows, slot_reps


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
    """Finalize the current cluster: evict fragments, score, emit rows.

    ``members_meta`` is the ClusterMember list accumulated by the main
    loop, with module annotations populated. Returns next cluster_index.
    """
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

        # Re-derive coords from the surviving members; the loop's
        # incremental ``cluster_coords`` may include columns from
        # evicted records.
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

        module_slots = _build_module_slots(members_meta)

        module_pseudogenes = _flag_module_pseudogenes(module_slots)
        if module_pseudogenes:
            _dbg("  module pseudogenes (< %.2f * slot max): %s",
                 _MODULE_PSEUDOGENE_RATIO,
                 "; ".join(sorted(module_pseudogenes)))

        if module_slots:
            _dbg("  module slots: %d", len(module_slots))
            for gi, slot in enumerate(module_slots):
                _dbg("    slot %d: %s", gi,
                     "; ".join(_bare(r.node) for r in slot))

        isoform_rows, slot_reps = _build_isoform_rows(
            gene, cluster_index, members_meta, module_slots,
            cluster_coverage, ambiguous_positions, ambiguous_fraction,
            module_pseudogenes=module_pseudogenes,
        )
        # Module slots carry full ``NODE_...`` names so consumers can
        # match against ``ClusterResult.node_set`` directly.  Bare names
        # are used only in IsoformRow CSV serialization. Lead each slot
        # with its chosen rep so the genome_resolve trim window matches the
        # CSV representative.
        module_slot_names = []
        for slot in module_slots:
            names = [r.node for r in slot]
            lead = next((n for n in names if n in slot_reps), None)
            if lead is not None and names and names[0] != lead:
                names = [lead] + [n for n in names if n != lead]
            module_slot_names.append(names)

        cluster_results.append(ClusterResult(
            members=members_meta,
            id_range=(id_min, id_max),
            coverage=cluster_coverage,
            module_slots=module_slot_names,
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
            module_slots=[],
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
    ref_columns=None,
):
    """Cluster ids by directional + overlap rules using classify-then-route.

    Returns ``(cluster_results, kicks, csv_data)``. ``csv_data`` is a
    list of CSV row strings if ``output_csv`` is True, else None.
    """
    forced_pairs = forced_pairs or {}

    cluster_results = []
    kicks = set()
    cluster_index = 0

    # Sort each strand for protein-reading order (N->C), with
    # current_direction == "forward" in both cases. Plus = ascending
    # gpos; minus = descending gpos (gpos vs protein direction
    # inverted). Cluster builds N->C in MSA cols on both strands.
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

    # Rewind: single-step only.  Try un-accepting the most recent
    # accept; if the break-trigger fits, commit, otherwise restore.
    # Chaining (deeper rewinds) is disabled on purpose.
    _REWIND_MAX_DEPTH = 1

    for strand_ids in (negative_ids, positive_ids):
        members_meta = None       # list[ClusterMember] or None
        current_indices = None    # set[int]
        current_direction = None
        cluster_coords = None     # set[int]
        last_rec = None           # the iteration frontier
        # Stack of snapshots (one per "extending" accept).  Each entry
        # captures the state prior to that accept so it can be restored
        # by ``_try_rewind`` without re-running upstream classification.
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
            # Snapshot pre-accept state so a later rewind can undo this
            # accept cleanly.  We snapshot every "extending" accept;
            # module accepts (role=='module') still snapshot since
            # they also move the frontier.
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
            # Module annotation only fires for module-role accepts
            # (module short-circuit, Path B containment).  PATH A / C
            # are clean / seam-overlap extensions by routing definition,
            # so post-hoc module geometry on those accepts produces
            # spurious groupings (the in-slot intersection passes for
            # seam-overlapping siblings even when the candidate's data
            # mostly extends past the partner's range).
            if role == "module":
                cluster_members = [m.rec for m in members_meta[:-1]]
                # Relax gates only vs actual slot members; a bare overlapping
                # neighbor (e.g. the constitutive exon abutting the block) must
                # still face the strict edge/span test.
                established_recs = {
                    id(m.rec) for m in members_meta[:-1]
                    if m.module_slot is not None
                }
                partners = _module_partners(
                    rec, cluster_members, median_ref_length,
                    established_recs=established_recs,
                    ref_columns=ref_columns,
                )
                if partners:
                    _assign_module_slot(new_member, partners, members_meta)
                    _dbg("    module annotation for %s with partners %s "
                         "-> slot %s",
                         _bare(rec.node),
                         "; ".join(_bare(p.node) for p in partners),
                         new_member.module_slot)
            if direction is not None and direction != "bi":
                current_direction = direction
            # Path A/C members are "extending"; only Path B sets role="module".
            # Either way, the iteration frontier moves forward.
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
            """Pop the most recent accept's snapshot and restore state.

            Returns the rec that was un-accepted, or None if the stack
            is empty (i.e., nothing to rewind to -- the cluster is at
            its seed).
            """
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
            """Tentatively un-accept recent records until `rec` classifies
            without breaking, or we exhaust the rewind budget.

            On success, returns the (extends, overlaps, direction)
            metrics for `rec` against the rewound frontier and the list
            of recs that were rolled off.  On failure, restores every
            rolled-off accept and returns (None, []).
            """
            # True if `rec` sorts at-or-before `rolled` in reading order
            # (plus: ascending gpos, minus: descending). The rewind only
            # exists for out-of-order candidates the frontier jumped past;
            # a candidate downstream of the dropped rec is not that case.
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
                # Only commit the rewind if `rec` now passes as a clean
                # PATH A extension (no overlap, has direction, has
                # new content) AND it actually precedes the dropped rec
                # in reading order. Other routings (Path B/C module)
                # require more state; conservative -- if rec doesn't
                # fit as PATH A, don't commit.
                if (r_extends and not r_overlaps
                        and _precedes_in_reading_order(undone)):
                    return (r_extends, r_overlaps, r_direction), rolled
            # No commit -- re-accept every rolled record in original
            # order to restore the cluster's pre-rewind state.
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

            # ---- Module short-circuit ----
            # Frontier-monotonicity gate: direction inferred OR contained
            # in frontier. When the gate fails, lookahead distinguishes
            # alt-splice continuation from paralog start.
            at_frontier = _at_frontier_position(rec, current_rec)
            gate_passed = direction is not None or at_frontier
            in_established_slot = any(
                m.module_slot is not None
                and m.rec.seq_data_coords & rec.seq_data_coords
                for m in members_meta
            )
            # Scalar flag above still gates the Path B size check below; the
            # module geometry itself relaxes only vs actual slot members.
            established_recs = {
                id(m.rec) for m in members_meta
                if m.module_slot is not None
            }
            module_geom = (
                overlaps
                and _is_module_of_any(
                    rec, cluster_members, median_ref_length,
                    established_recs=established_recs,
                    ref_columns=ref_columns)
            )
            if module_geom and gate_passed:
                _dbg("  => MODULE accept %s (direction=%s, at_frontier=%s)",
                     rec_name, direction, at_frontier)
                _log_decisive_rescue(rec, cluster_members, median_ref_length,
                                     established_recs, ref_columns)
                accept(rec, role="module", direction=current_direction)
                continue
            if module_geom and _lookahead_extends_walk(
                    rec, idx, strand_ids, current_rec, max_id_distance):
                _dbg("  => MODULE accept %s "
                     "(lookahead-extends-walk past frontier.end=%d)",
                     rec_name, current_rec.end)
                _log_decisive_rescue(rec, cluster_members, median_ref_length,
                                     established_recs, ref_columns)
                accept(rec, role="module", direction=current_direction)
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
                if _has_paralog_overlap(rec, members_meta,
                                        max_candidate_overlap,
                                        exclude_rec=current_rec):
                    _dbg("  => PATH C reject %s as paralog", rec_name)
                    if _is_pseudogenic_fragment(
                            rec, cluster_members, cluster_coords,
                            median_ref_length, current_direction):
                        _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path C paralog) -- skip",
                             rec_name)
                        continue
                    break_and_seed(rec)
                    continue
                _dbg("  => PATH C accept %s (extending, seam overlap)", rec_name)
                accept(rec, role="extending", direction=direction)
                continue

            if not extends and overlaps:
                # Path B: modules already accepted above. Containment
                # check with positional aspect: a contained record must
                # touch one of the container's MSA edges (real alt-module
                # has a shared splice site) AND clear the size threshold.
                # Internal-only or low-ratio = drop; edge-touching with
                # upstream-evidence = module.
                #
                # Frontier-monotonicity gate applies here too. Containment
                # matches against ANY member, so a record nested behind a
                # far-ahead frontier (direction=None, not in the frontier's
                # MSA span) finds an early member as a spurious container.
                # The forward chain decides: a real interior alt-path
                # rejoins and extends the cluster past the frontier
                # (lookahead True); a contained second copy re-walks
                # already-covered columns and never extends (lookahead
                # False -> fall to break/seed).
                pathb_gate = (
                    direction is not None
                    or _at_frontier_position(rec, current_rec)
                    or _lookahead_extends_walk(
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
                    # Edge-touching counted in data-col space: the
                    # container's data cols outside the contained record's
                    # extent.  Internal-gap stretches inside the container
                    # (joined `X&&Y` records) collapse because gap cols
                    # aren't in seq_data_coords -- so a sub-exon that ends
                    # at the contained's edge reads as adjacent in data
                    # space even when raw col indices differ wildly.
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
                        if ctn_dir == "forward":
                            # rec's data cols are a subset of a member's and it
                            # shares no splice edge: redundant fragment, drop it.
                            # Breaking here strands the cluster and kills any
                            # module array that follows.
                            continue
                        # Reverse containment (rec holds a member): fall through
                        # to the shared stray lookahead below.
                    else:
                        # Upstream-context check: require a cluster member
                        # whose data ends strictly before the candidate's
                        # data begins -- a member that sits entirely
                        # before the candidate in MSA, providing real
                        # N-term anchoring.  The older "min < pair_min"
                        # form fired on any member with a lower min, even
                        # one that overlapped the candidate's region;
                        # that admitted second-gene starts (paralog 3's
                        # N-term joining paralog 1's cluster) as fake
                        # modules of the cluster's own N-term records.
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
                        if effective_ratio < 0.50 and not in_established_slot:
                            _dbg("  => PATH B reject %s vs %s -- size "
                                 "mismatch (ratio=%.3f < 0.50)",
                                 rec_name, _bare(container_rec.node),
                                 effective_ratio)
                            # Fall through to break_and_seed.
                        elif has_upstream:
                            _dbg("  => PATH B module accept %s vs %s "
                                 "(%s containment, ratio=%.3f, edge-touching)",
                                 rec_name, _bare(container_rec.node),
                                 ctn_dir, ratio)
                            accept(rec, role="module",
                                   direction=current_direction)
                            new_member = members_meta[-1]
                            if new_member.module_slot is None:
                                _assign_module_slot(
                                    new_member, [container_rec], members_meta)
                                _dbg("    module annotation for %s with "
                                     "partners %s -> slot %s",
                                     _bare(rec.node),
                                     _bare(container_rec.node),
                                     new_member.module_slot)
                            continue
                # Stray lookahead for every Path B exit: an overhanging rec
                # yields no containment, so ctn-gating made this unreachable.
                # Sub-gene sized only: a full paralogous copy re-covers every
                # column, so has_new goes false and it lands here looking like a
                # stray. Skipping it would delete a whole gene.
                sub_gene = (
                    median_ref_length is None
                    or len(rec.seq_data_coords)
                    < median_ref_length * _SUB_GENE_FRACTION
                )
                next_rec = (
                    strand_ids[idx + 1]
                    if idx + 1 < len(strand_ids) else None
                )
                if (sub_gene and next_rec is not None
                        and next_rec.parent == current_rec.parent):
                    next_extends_cluster, _, _, _ = classify_candidate(
                        next_rec, cluster_members, cluster_coords,
                        current_rec, current_direction, max_gap,
                        max_candidate_overlap, min_new_fraction,
                        min_new_coverage, median_ref_length,
                    )
                    if next_extends_cluster:
                        _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path B stray: next %s "
                             "extends cluster)",
                             rec_name, _bare(next_rec.node))
                        continue
                if direction is None:
                    _dbg("  => PATH B reject %s -- direction-incompatible "
                         "with frontier (monotonicity)", rec_name)
                else:
                    _dbg("  => PATH B reject %s -- not a module", rec_name)
                break_and_seed(rec)
                continue

            # Path D: neither extends nor overlaps.
            if _is_pseudogenic_fragment(
                    rec, cluster_members, cluster_coords,
                    median_ref_length, current_direction):
                _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path D) -- skip", rec_name)
                continue

            # Lookahead-1 stray-fragment detection. Before Path D
            # breaks, peek at the next same-strand same-parent record.
            # If next would Path-A/C extend the *current cluster* but
            # NOT extend rec (treated as singleton), rec is a stray
            # between the cluster and its continuation -- pseudogenic fragment it.
            # Same-parent gating is required because classify_candidate
            # is purely MSA-based.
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
                    _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path D, stray-fragment "
                         "lookahead: next %s extends cluster but not rec)",
                         rec_name, _bare(next_rec.node))
                    continue

            # ---- Rewind attempt ----
            # Before committing the break, try un-accepting one or more
            # recent records to see if `rec` was just out-of-order in
            # gpos space (e.g. a small/noise candidate that jumped the
            # frontier forward past where `rec` should have landed).
            # Successful rewind: drop the rolled records, accept rec.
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
    """Compute wall positions from GFF data, excluding nodes in cluster_recs.

    Walls are gpos of nodes from *other* genes on the same contig/strand;
    they act as hard breaks in ``cluster_ids``. Returns
    ``defaultdict({parent: {strand: sorted_list_of_positions}})``.
    """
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
                 output_csv=False, ref_columns=None):
    """Build ClusterRecs, compute walls, and run cluster_ids for one gene.

    Returns the same ``(cluster_results, kicks, csv_data)`` tuple as
    ``cluster_ids``.  ``cluster_results`` is a list of ``ClusterResult``
    objects.
    """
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
    max_gap_size = round(alignment_len * 0.5)

    return cluster_ids(
        gene, ids, max_id_distance, max_gap_size,
        ref_coords, median_ref_len,
        output_csv=output_csv, wall_positions=wall_positions,
        ref_columns=ref_columns,
    )


# ---- Optional Pass 2 swap -----------------------------------------------
# Public ``cluster_ids`` defaults to Pass 1. When SAPPHYRE_ALT_SPLICE_CLUSTER=1,
# it rebinds to alt_splice_cluster.cluster_ids (two-pass entry point).
# Pass 1 stays accessible as ``_cluster_ids_pass1`` for direct callers.

_cluster_ids_pass1 = cluster_ids

if os.getenv("SAPPHYRE_ALT_SPLICE_CLUSTER") == "1":
    from . import alt_splice_cluster as _alt_splice_cluster

    cluster_ids = _alt_splice_cluster.cluster_ids
