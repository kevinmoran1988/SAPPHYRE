"""Module/paralog detection, candidate classification, and slot bookkeeping.

  * Module-pair detection + module-slot classification
  * Two-axis (extends / overlaps) candidate classification
  * Module-slot bookkeeping (assign / coalesce / lane detection)
"""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict

from scipy.stats import mannwhitneyu, wilcoxon

from ..blosum62 import ncbi_blosum62
from ..split_calc import calculate_split
from ..read_through import read_through
from sapphyre_tools import get_overlap

from .core import (
    _dbg, debug_enabled, _bare, determine_direction,
    _edge_touches, _is_virtual_module_partner,
    _MIN_MODULE_OVERLAP, _MIN_ESTABLISHED_SPAN_COOCC, _MIN_INTRON_BP,
    _SUB_GENE_FRACTION,
    _CONTAINMENT_EDGE_TOL, _MIN_PAIR_SPAN_OVERLAP, _MIN_TRIMMED_DATA_COLS,
    _MODULE_PSEUDOGENE_RATIO, _MODULE_OUTLIER_GAP, _RETAINED_MAX_CODONS, _RETAINED_MIN_INTRON, _RETAINED_P,
)

_B62 = ncbi_blosum62()


def _ref_scores(seq, cols, ref_columns):
    """Per column of cols where seq has a residue: its mean BLOSUM62 score against the references' residues there."""
    out = []
    for c in cols:
        ch, refs = seq[c], ref_columns.get(c)
        if ch not in _B62 or not refs:
            continue
        n = sum(k for x, k in refs.items() if x in _B62)
        if n:
            out.append(sum(k * _B62[ch][x] for x, k in refs.items() if x in _B62) / n)
    return out


# ==========================================================================
# Module-pair detection & module-slot classification
# ==========================================================================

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


class _GenomicOrder:
    """Genomic<->MSA order against the constitutive members of a cluster.

    A record's gpos must stay monotone with the constitutive members lying entirely
    before/after it in MSA. Module members are excluded: cassette alternatives in a
    tandem array are genomically ordered independently of MSA, so comparing against
    them is invalid. A fragment from a separate genomic copy still fails here, because
    it is out of order against the constitutive backbone.

    The members are sorted once per direction, with the two most extreme genomic starts
    up to each position (two, so that a pair's partner can be left out)."""

    __slots__ = ("_members", "_module_ids", "_after", "_before")

    def __init__(self, cluster_members, module_rec_ids=None):
        self._members = cluster_members or ()
        self._module_ids = module_rec_ids or frozenset()
        self._after = self._before = None

    def _build(self):
        recs = [m for m in self._members
                if m.genomic_start is not None and m.seq_data_coords and id(m) not in self._module_ids]
        self._before = _extremes((m.max_data_col, m) for m in recs)
        self._after = _extremes((-m.min_data_col, m) for m in recs)

    def holds(self, cand, partner):
        """True if cand is in order with every constitutive member but partner."""
        if not self._members or cand.genomic_start is None or not cand.seq_data_coords:
            return True
        if self._before is None:
            self._build()
        g = cand.genomic_start
        minus = cand.strand == "-"
        # members ending before cand lie below it on the genome (above it on the minus strand), members after it the other way
        low, high = _extreme_starts(self._before, cand.min_data_col, partner)
        if low is not None and (low < g if minus else high >= g):
            return False
        low, high = _extreme_starts(self._after, -cand.max_data_col, partner)
        return low is None or not (high >= g if minus else low < g)


def _extremes(keyed):
    """Sorted keys, and per position the two lowest and two highest (genomic start, record) up to it."""
    keys, table = [], []
    low, high = (), ()
    for key, m in sorted(keyed, key=lambda x: x[0]):
        entry = (m.genomic_start, m)
        low = tuple(sorted((*low, entry), key=lambda x: x[0])[:2])
        high = tuple(sorted((*high, entry), key=lambda x: -x[0])[:2])
        keys.append(key)
        table.append((low, high))
    return keys, table


def _extreme_starts(extremes, key, partner):
    """(lowest, highest) genomic start of the members with a smaller key, partner left out; (None, None) if there are none."""
    keys, table = extremes
    n = bisect_left(keys, key)
    if not n:
        return None, None
    low, high = table[n - 1]
    low = low[0] if low[0][1] is not partner else low[1] if len(low) > 1 else None
    if low is None:
        return None, None
    high = high[0] if high[0][1] is not partner else high[1]
    return low[0], high[0]


def _retained_intron(container, rec, members=(), slot_of=None, ref_columns=None):
    """True if container overlaps rec only by reading through its intron: an in-phase donor in container before rec's
    columns and an acceptor at rec's start (or the mirror, container entering rec's columns before its acceptor), with
    the read-through covering their shared columns. The pair must be genomically in that order with no member of
    members between them, other than the container's co-alternatives (slot_of: id(record) -> module slot); two
    alternatives of one slot never qualify, and over the read-through columns rec must match the references
    significantly better than the container (an intron reads as noise; a copy or paralog reads as well as rec).
    Rec is then the next exon."""
    from .. import alt_splice_cluster as asc
    if asc._READ_THROUGH is None:
        return False
    ctx, genome = asc._READ_THROUGH
    if container.node not in ctx or rec.node not in ctx:
        return False
    shared = container.seq_data_coords & rec.seq_data_coords
    if not shared:
        return False
    # the container's own exon lies where most of its private columns are (a read-through can spill past rec)
    own = container.seq_data_coords - rec.seq_data_coords
    first, last = min(shared), max(shared)
    before = sum(c < first for c in own) > sum(c > last for c in own)
    a, b = (container, rec) if before else (rec, container)
    if a.genomic_start is None or b.genomic_start is None:
        return False
    sgn = -1 if a.strand == "-" else 1
    if sgn * (b.genomic_start - a.genomic_start) <= 0:
        return False  # a splice runs downstream only
    slot_of = slot_of or {}
    own = slot_of.get(id(container))
    if own is not None and slot_of.get(id(rec)) == own:
        return False  # co-alternatives
    lo, hi = sorted((a.genomic_start, b.genomic_start))
    if any(m is not a and m is not b and m.genomic_start is not None and m.parent == a.parent
           and m.strand == a.strand and lo < m.genomic_start < hi
           and (own is None or slot_of.get(id(m)) != own) for m in members):
        return False  # a retained intron reads into the next exon, not past one
    rt = read_through(ctx[a.node], ctx[b.node], genome, max_tail=_RETAINED_MAX_CODONS, max_head=_RETAINED_MAX_CODONS,
                      spill=True, min_intron=_RETAINED_MIN_INTRON)
    if rt is None:
        return False
    cut = rt[0] if before else rt[1]
    if len(shared & cut) < _MIN_MODULE_OVERLAP * len(shared) or ref_columns is None:
        return False
    span = range(min(cut), max(cut) + 1)
    sc, sr = _ref_scores(container.seq, span, ref_columns), _ref_scores(rec.seq, span, ref_columns)
    if len(sc) < 5 or len(sr) < 5 or mannwhitneyu(sc, sr, alternative="less").pvalue >= _RETAINED_P:
        return False
    _dbg("    => RETAINED INTRON %s %s %s (%d of %d shared cols are read-through)", _bare(container.node),
         "before" if before else "after", _bare(rec.node), len(shared & cut), len(shared))
    return True


_READ_THROUGH_FIT = 0.50  # two halves of one module: the shared residues given up match the references less well than this
_TILED_FRACTION = 0.50   # other members covering more than this of a partner's private columns tile it


def _partner_tiled(small, big, members, rec_a, rec_b):
    """True if members other than the pair cover more than _TILED_FRACTION of big's columns that small lacks: members of
    big's scaffold/strand with at least half their columns inside big's MSA span."""
    priv = big.seq_data_coords - small.seq_data_coords
    if not priv:
        return False
    held = set()
    for m in members:
        if m is rec_a or m is rec_b or not m.seq_data_coords or m.parent != big.parent or m.strand != big.strand:
            continue
        cols = m.sorted_cols
        if bisect_right(cols, big.end) - bisect_left(cols, big.start) >= 0.5 * len(cols):
            held |= m.seq_data_coords & priv
            if len(held) > _TILED_FRACTION * len(priv):
                return True
    return False


def _is_module_pair(rec_a, rec_b, median_ref_length=None,
                      cluster_members=None,
                      in_established_slot=False, ref_columns=None,
                      module_rec_ids=None, order=None):
    """Module-pair geometry plus upstream cluster member context.

    ``in_established_slot`` relaxes size-driven gates when the
    candidate would join a module slot that already exists. ``order`` is
    the members' _GenomicOrder, shared by the pairs of one record.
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

    msa_lo = max(rec_a.start, rec_b.start)
    msa_hi = min(rec_a.end, rec_b.end)
    if msa_hi <= msa_lo:
        return False

    # An alternative must sit at the slot's genomic locality: monotone
    # (genomic<->MSA) with the constitutive members. A fragment from a
    # separate copy aligns onto the columns but is genomically out of order.
    order = order or _GenomicOrder(cluster_members, module_rec_ids)
    if not (order.holds(rec_a, rec_b) and order.holds(rec_b, rec_a)):
        return False

    # Forward containment (rec_a's data ⊆ rec_b's data) is admitted
    # only when the candidate edge-touches the container at one MSA
    # boundary -- truncated-alignment module signature.  No edge
    # contact defers to Path B containment branch.
    if not in_established_slot:
        if (rec_a.seq_data_coords <= rec_b.seq_data_coords
                and not _edge_touches(rec_a, rec_b)):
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
    # a truncated partner: the shorter record shares the other's START edge (the slot's acceptor column, as an
    # alternative last exon ending at its own stop) and lies inside its span, so the span and size ratios (which reject a
    # small piece of a big record) do not apply. A piece sharing only the END edge starts inside its partner: it is a
    # truncated copy or the last exon of a multi-exon block (Drosophila straw), and is not exempt. Neither is a piece
    # whose partner's other columns are held by other members (the partner reads through them, or a block of them
    # tiles it: Pogonognathellus Dscam1 27777).
    truncated = False
    if shares_edge:
        small, big = (rec_a, rec_b) if len_a <= len_b else (rec_b, rec_a)
        truncated = (len(small.seq_data_coords) >= _MIN_TRIMMED_DATA_COLS
                     and abs(small.start - big.start) <= _CONTAINMENT_EDGE_TOL
                     and small.end <= big.end + _CONTAINMENT_EDGE_TOL
                     and not _partner_tiled(small, big, cluster_members or (), rec_a, rec_b))
    if not in_established_slot:
        larger_span = max(rec_a.end - rec_a.start, rec_b.end - rec_b.start)
        if (larger_span > 0 and (msa_hi - msa_lo) / larger_span < _MIN_PAIR_SPAN_OVERLAP
                and not truncated):
            return False
        if not shares_edge:
            return False

    a_in = {c for c in rec_a.seq_data_coords if msa_lo <= c < msa_hi}
    b_in = {c for c in rec_b.seq_data_coords if msa_lo <= c < msa_hi}
    if len(a_in) < _MIN_TRIMMED_DATA_COLS or len(b_in) < _MIN_TRIMMED_DATA_COLS:
        return False

    smaller_in = min(len(a_in), len(b_in))
    if not in_established_slot:
        if smaller_in / max(len(a_in), len(b_in)) < 0.50 and not truncated:
            return False
    if len(a_in & b_in) / smaller_in < _MIN_MODULE_OVERLAP:
        return False

    if in_established_slot:
        # Shared cols must be a real fraction of the smaller member's full
        # span, not an edge graze, else a consecutive different exon fuses in.
        smaller_total = min(len(rec_a.seq_data_coords), len(rec_b.seq_data_coords))
        if smaller_total and len(a_in & b_in) / smaller_total < _MIN_ESTABLISHED_SPAN_COOCC:
            return False

    if in_established_slot and not shares_edge:
        if len(a_in & b_in) / len(rec_a.seq_data_coords) < _MIN_MODULE_OVERLAP:
            return False

    pair_min = min(rec_a.min_data_col, rec_b.min_data_col)
    if not (bool(cluster_members) and any(
            m is not rec_a and m is not rec_b
            and m.seq_data_coords
            and m.min_data_col < pair_min
            for m in cluster_members)):
        return False

    full_ratio = min(len_a, len_b) / max(len_a, len_b)
    if _retained_intron(*((rec_a, rec_b) if len_a > len_b else (rec_b, rec_a)), cluster_members or (), None, ref_columns):
        return False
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
    order = _GenomicOrder(cluster_members, established_recs)
    return any(
        _is_module_pair(rec, m, median_ref_length, cluster_members,
                          in_established_slot=id(m) in established_recs,
                          ref_columns=ref_columns,
                          module_rec_ids=established_recs, order=order)
        for m in cluster_members
    )


def _module_partners(rec, cluster_members, median_ref_length=None,
                        established_recs=None, ref_columns=None):
    """Return the subset of cluster_members that module-pair with rec."""
    # Relax gates only vs members already in a slot (per-partner).
    established_recs = established_recs or frozenset()
    order = _GenomicOrder(cluster_members, established_recs)
    return [
        m for m in cluster_members
        if _is_module_pair(rec, m, median_ref_length, cluster_members,
                             in_established_slot=id(m) in established_recs,
                             ref_columns=ref_columns,
                             module_rec_ids=established_recs, order=order)
    ]


def _log_decisive_rescue(rec, cluster_members, median_ref_length,
                         established_recs, ref_columns):
    """Log EFFECTIVE-EDGE-RESCUE once, only when rec is a module because
    of the effective-edge rescue: a module with ref_columns but not
    without. A record already sharing a raw edge with some slot member
    is not decisive and is not logged."""
    if ref_columns is None or not debug_enabled():
        return
    established_recs = established_recs or frozenset()
    # Not decisive if rec already module-pairs with someone on raw edges.
    if _is_module_of_any(rec, cluster_members, median_ref_length,
                         established_recs=established_recs, ref_columns=None):
        return
    order = _GenomicOrder(cluster_members)
    for m in cluster_members:
        est = id(m) in established_recs
        if not _is_module_pair(rec, m, median_ref_length, cluster_members,
                               in_established_slot=est, ref_columns=ref_columns, order=order):
            continue
        if _is_module_pair(rec, m, median_ref_length, cluster_members,
                           in_established_slot=est, ref_columns=None, order=order):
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


# ==========================================================================
# Two-axis (extends / overlaps) candidate classification
# ==========================================================================

def _genomic_reach(recs, parent):
    """The largest step between the records' exons on parent, at least 10 kb."""
    gpos = sorted(r.genomic_start for r in recs if r.genomic_start is not None and r.parent == parent)
    return max([10000] + [b - a for a, b in zip(gpos, gpos[1:])])


def classify_candidate(
    rec, cluster_members, cluster_coords, frontier_rec, current_direction,
    max_gap, max_candidate_overlap, min_new_fraction, min_new_coverage,
    median_ref_length, genome_gap=False, scale=None,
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

    left, right = ((frontier_rec, rec) if rec.start >= frontier_rec.start else (rec, frontier_rec))
    cluster_overlap = right.start < left.end or scale.gap(left.end - 1, right.start) < max_gap
    direction = None
    if rec.start == frontier_rec.start and rec.end == frontier_rec.end:
        direction = current_direction
    elif cluster_overlap:
        direction = determine_direction(
            rec.start, rec.end, frontier_rec.start, frontier_rec.end,
            current_direction,
        )
    # past the alignment gap cap, a forward join is the next exon when the genome puts it downstream within reach
    if (genome_gap and direction is None and rec.start >= frontier_rec.end
            and current_direction in (None, "forward")
            and rec.genomic_start is not None and frontier_rec.genomic_start is not None
            and rec.parent == frontier_rec.parent and rec.strand == frontier_rec.strand):
        step = rec.genomic_start - frontier_rec.genomic_start
        if rec.strand == "-":
            step = -step
        if 0 < step <= _genomic_reach(cluster_members, rec.parent):
            direction = "forward"

    extends = (direction is not None) and has_new_content

    virtual_module_promoted = False
    if not extends and not overlaps and has_new_content:
        if _is_virtual_module_partner(rec, cluster_members):
            direction = current_direction
            extends = True
            virtual_module_promoted = True

    # has_new_content and candidate_overlap gate cluster routing, so they
    # are always present; the rest of the dict is debug-only.
    metrics = {"has_new_content": has_new_content,
               "candidate_overlap": candidate_overlap}
    if debug_enabled():
        metrics.update({
            "overlap_cols": len(overlap_cols),
            "overlap_vs_cand": overlap_vs_cand,
            "overlap_vs_cluster": overlap_vs_cluster,
            "new_fraction": new_fraction,
            "new_coverage": new_coverage,
            "virtual_module": virtual_module_promoted,
        })
    return extends, overlaps, direction, metrics


# ==========================================================================
# Module-slot bookkeeping
# ==========================================================================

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


def _tiling_pair(a, b):
    """True if a, b tile one exon: each keeps more unique columns than they
    share. Competing alternatives are near-identical (overlap dominates)."""
    ov = len(a.seq_data_coords & b.seq_data_coords)
    return min(len(a.seq_data_coords) - ov, len(b.seq_data_coords) - ov) > ov


def _read_through_tile(a, b, ref_columns):
    """(columns of a, columns of b) to cut when a and b, neighbours in one module slot with a first, are two halves of one
    module that overlap only because a hit read on into the intron between them; None when they are alternatives.
    Together they hold more columns alone than they share. No room: b lacks the beginning of a module, and the genome between a and b is shorter than what it lacks, so b
    cannot be a module of its own. Noise: at the best hand-off column, the shared residues the halves give up match the
    references less than _READ_THROUGH_FIT times as well as those they keep (intron against exon), significantly so;
    two alternatives both read well there."""
    from .. import alt_splice_cluster as asc
    if asc._READ_THROUGH is None or not ref_columns:
        return None
    ctx = asc._READ_THROUGH[0]
    if a.node not in ctx or b.node not in ctx:
        return None
    ac, bc = a.seq_data_coords, b.seq_data_coords
    lacks, adds = sum(c < b.min_data_col for c in ac), sum(c > a.max_data_col for c in bc)
    if lacks < _MIN_TRIMMED_DATA_COLS or adds <= _CONTAINMENT_EDGE_TOL or lacks + adds <= len(ac & bc):
        return None
    (_, a_lo, a_hi, strand), (_, b_lo, b_hi, _) = ctx[a.node][2], ctx[b.node][2]
    between = (b_lo - a_hi if strand == "+" else a_lo - b_hi) - 1
    if not 0 <= between < 3 * lacks:
        return None
    shared = [(c, x[0], y[0]) for c in sorted(ac & bc)
              if (x := _ref_scores(a.seq, (c,), ref_columns)) and (y := _ref_scores(b.seq, (c,), ref_columns))]
    if len(shared) < 5:
        return None
    # a keeps the shared columns before the k-th, b the others
    k = max(range(len(shared) + 1), key=lambda k: sum(x for _, x, _ in shared[:k]) + sum(y for _, _, y in shared[k:]))
    kept = [x for _, x, _ in shared[:k]] + [y for _, _, y in shared[k:]]
    given = [y for _, _, y in shared[:k]] + [x for _, x, _ in shared[k:]]
    noise = (sum(given) < _READ_THROUGH_FIT * sum(kept)
             and wilcoxon(kept, given, alternative="greater").pvalue < _RETAINED_P)
    _dbg("  READ-THROUGH TILE %s: %s + %s, %d nt between, %d nt missing, %d shared, kept %.2f given up %.2f",
         "joined" if noise else "refused", _bare(a.node), _bare(b.node), between, 3 * lacks, len(shared),
         sum(kept) / len(shared), sum(given) / len(shared))
    if not noise:
        return None
    seam = shared[k][0] if k < len(shared) else b.max_data_col + 1
    return {c for c in ac if c >= seam}, {c for c in bc if c < seam}


def _coalesce_split_fragments(slot, ref_columns=None, trims=None):
    """Coalesce intron-split fragments within a module slot.

    Returns a list of variant-units, where each unit is a list of recs
    that together form one biological variant.

    A module slot is sorted by genomic_start in the gene's reading
    order (ascending on plus strand, descending on minus).  Two members
    at consecutive sorted positions are tiling fragments of one
    ancestral exon when each keeps more unique columns than they share
    (``_tiling_pair``): competing alt-modules are near-identical (overlap
    dominates), while tiles mostly cover different columns with at most a
    small aligner-smeared boundary overlap where the intron sits.

    Union-find on the consecutive-tiling relation chains 3+ fragments
    (an exon split by two introns produces three adjacent pieces).  A
    fragment only joins a unit when it tiles every member already in it,
    so a competing alternative (which overlaps a non-adjacent unit member
    beyond the tile bound) is not chained in.

    A pair that fails the tile bound only because a hit read on into the
    intron between them (``_read_through_tile``) still joins; the columns
    read through go to ``trims`` (node -> columns) for resolve to cut.
    """
    n = len(slot)
    if n < 2:
        return [[r] for r in slot]

    parent = list(range(n))
    comp = {i: [i] for i in range(n)}  # root -> member indices
    cut = {}  # member index -> columns that are read-through

    def tiles(i, j, cut):
        if i not in cut and j not in cut:
            return _tiling_pair(slot[i], slot[j])
        x, y = slot[i].seq_data_coords - cut.get(i, set()), slot[j].seq_data_coords - cut.get(j, set())
        ov = len(x & y)
        return min(len(x) - ov, len(y) - ov) > ov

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
        now = cut
        if not tiles(i, i + 1, cut):
            rt = _read_through_tile(a, b, ref_columns)
            if rt is None:
                continue
            now = {**cut, i: cut.get(i, set()) | rt[0], i + 1: set(rt[1])}
            if not tiles(i, i + 1, now):
                continue
        # tiles read 5'->3': reading-later piece must be strictly downstream
        # in MSA (both ends advance), else gpos-forward/MSA-backward, not a tile.
        if not (a.min_data_col < b.min_data_col
                and a.max_data_col < b.max_data_col):
            continue
        # b must tile (not compete with) every member already chained with a.
        if any(not tiles(k, i + 1, now) for k in comp[find(i)]):
            continue
        if now is not cut:
            cut = now
            _dbg("  READ-THROUGH TILE cut: %s %d cols, %s %d cols", _bare(a.node), len(rt[0]), _bare(b.node), len(rt[1]))
        union(i, i + 1)

    if trims is not None:
        for i, cols in cut.items():
            if cols:
                trims.setdefault(slot[i].node, set()).update(cols)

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


def _monotone_partners(focal_gi, focal_unit, expand_slots, base_units, strand="+"):
    """Pick one unit per other slot for a per-variant isoform.

    Multi-copy paralog clusters are handled upstream by lane detection, so
    per-variant emission only sees single-copy tandem alt-splice: hold each
    other slot at its base rep when that rep is monotone-compatible with the
    focal (the common case), otherwise re-pick the nearest compatible unit.
    """
    def span(unit):
        # reading-order span: '-' transcripts run toward lower coordinates
        lo, hi = _unit_gpos_span(unit)
        return (-hi, -lo) if strand == "-" else (lo, hi)

    n = len(expand_slots)
    order = sorted(range(n), key=lambda g: _slot_msa_key(expand_slots[g][0]))
    pos = order.index(focal_gi)
    chosen = {focal_gi: focal_unit}

    prev_hi = span(focal_unit)[1]
    for g in order[pos + 1:]:
        base = base_units[g]
        if base is not None and span(base)[0] > prev_hi:
            pick = base
        else:
            later = [u for u in expand_slots[g][0]
                     if span(u)[0] > prev_hi]
            pick = (min(later, key=lambda u: span(u)[0])
                    if later else base)
        chosen[g] = pick
        if pick is not None:
            prev_hi = max(prev_hi, span(pick)[1])

    next_lo = span(focal_unit)[0]
    for g in reversed(order[:pos]):
        base = base_units[g]
        if base is not None and span(base)[1] < next_lo:
            pick = base
        else:
            earlier = [u for u in expand_slots[g][0]
                       if span(u)[1] < next_lo]
            pick = (max(earlier, key=lambda u: span(u)[1])
                    if earlier else base)
        chosen[g] = pick
        if pick is not None:
            next_lo = min(next_lo, span(pick)[0])

    return chosen


def _ordered_base(expand_slots, base_units, strand):
    """The base row's units, picked slot by slot, when they run along the genome as along the protein; else the
    path through one of them (its partners as for an alternative row) with the fewest breaks, then the most columns."""
    order = sorted((g for g in range(len(expand_slots)) if base_units[g]), key=lambda g: _slot_msa_key(expand_slots[g][0]))

    def breaks(units):
        spans = [_unit_gpos_span(units[g]) for g in order]
        if strand == "-":
            spans = [(-hi, -lo) for lo, hi in spans]
        return sum(b[0] <= a[1] for a, b in zip(spans, spans[1:]))

    best = (breaks(base_units), 0)
    if not best[0]:
        return base_units
    out = base_units
    for g in order:
        path = _monotone_partners(g, base_units[g], expand_slots, base_units, strand)
        units = [path.get(j, base_units[j]) for j in range(len(base_units))]
        key = (breaks(units), -len(set().union(*(r.seq_data_coords for u in units if u for r in u))))
        if key < best:
            best, out = key, units
    return out


def _lanes_by_anchor(slots, anchor, anchor_units):
    """Assign every slot's units to the lane of the nearest anchor unit
    (by min gpos). None if a slot lands twice in one lane."""
    n_lanes = len(anchor_units)
    lanes = [[None] * len(slots) for _ in range(n_lanes)]
    anchor_g = []
    for li, u in enumerate(anchor_units):
        lanes[li][anchor] = u
        anchor_g.append(_unit_gpos_span(u)[0])
    for si, su in enumerate(slots):
        if si == anchor:
            continue
        for u in su:
            g = _unit_gpos_span(u)[0]
            li = min(range(n_lanes), key=lambda l: abs(g - anchor_g[l]))
            if lanes[li][si] is not None:
                return None
            lanes[li][si] = u
    return lanes


def _lanes_by_chain(slots, anchor, anchor_units):
    """Assign units lane by lane walking outward from the anchor slot in
    reading (MSA) order: each unit joins the lane whose unit in the
    nearest already-placed slot lies closest in gpos (a lane that skips a
    slot keeps its last position). None if a slot lands twice in one lane."""
    n_lanes = len(anchor_units)
    lanes = [[None] * len(slots) for _ in range(n_lanes)]
    for li, u in enumerate(anchor_units):
        lanes[li][anchor] = u
    order = sorted(range(len(slots)), key=lambda g: _slot_msa_key(slots[g]))
    pos = order.index(anchor)
    for walk in (order[pos + 1:], list(reversed(order[:pos]))):
        ref = [_unit_gpos_span(u)[0] for u in anchor_units]
        for si in walk:
            for u in slots[si]:
                g = _unit_gpos_span(u)[0]
                li = min(range(n_lanes), key=lambda l: abs(g - ref[l]))
                if lanes[li][si] is not None:
                    return None
                lanes[li][si] = u
            for li in range(n_lanes):
                if lanes[li][si] is not None:
                    ref[li] = _unit_gpos_span(lanes[li][si])[0]
    return lanes


def _detect_paralog_lanes(expand_slots, _legacy=False):
    """Return paralog lanes if module slots form linked transcript paths.

    Two module slots are "linked" when each chromosomal paralog
    contributes one variant to each slot.  An isoform must then pick
    every module-position variant from a single paralog -- you can't
    mix paralog 3's variant at slot 0 with paralog 4's at slot 1
    (the spliceosome can't jump chromosomal copies mid-transcript).

    Lane detection (unequal/incomplete lanes allowed):
    - Anchor on the slot with the most variants (present in every copy).
    - Assign every other slot's unit to the nearest anchor lane (by min
      gpos). A copy may skip a slot -> incomplete lane. If that doubles a
      slot, retry walking outward from the anchor in reading order, each
      unit joining the lane nearest in the previous slot (a whole-gene
      tandem copy longer than the gap to the next copy).
    - Reject if a slot lands twice in one lane (doubled position) or the
      lane gpos ranges are not mutually disjoint: both mean tandem
      alt-splice within one copy, not linked paralogs.

    Returns lanes with the most-complete copy first (the base lane), the
    rest by ascending gpos -- or ``None`` if the preconditions don't hold,
    leaving the caller in per-variant emission mode.

    ``_legacy`` keeps the old equal-size / index-pairing pick, used only to
    log rep changes.
    """
    if not expand_slots:
        return None
    # Lanes link variants *across* slots; a single slot is plain
    # alt-splice, not lanes. ``_legacy`` skips the guard to reproduce the
    # old pick for change logging.
    if not _legacy and len(expand_slots) < 2:
        return None

    slots = [slot_units for slot_units, _label in expand_slots]

    # Lanes are slot-aligned: lane[g] is slot g's unit for that copy, or
    # None if the copy skips slot g. lanes[0] doubles as base_units.
    n_slots = len(slots)
    if _legacy:
        sizes = [len(su) for su in slots]
        if len(set(sizes)) > 1 or sizes[0] < 2:
            return None
        n_lanes = sizes[0]
        sorted_slots = [sorted(su, key=lambda u: _unit_gpos_span(u)[0])
                        for su in slots]
        lanes = [[sorted_slots[g][i] for g in range(n_slots)]
                 for i in range(n_lanes)]
    else:
        anchor = max(range(n_slots), key=lambda i: len(slots[i]))
        anchor_units = sorted(slots[anchor],
                              key=lambda u: _unit_gpos_span(u)[0])
        n_lanes = len(anchor_units)
        if n_lanes < 2:
            return None
        lanes = _lanes_by_anchor(slots, anchor, anchor_units)
        if lanes is None:
            # Copies longer than the gap between them (a whole-gene tandem
            # copy) put a copy's far exons nearer the other copy's anchor
            # exon; follow each copy exon to exon in reading order instead.
            lanes = _lanes_by_chain(slots, anchor, anchor_units)
        if lanes is None:
            return None  # slot doubled in one lane -> not linked

    def _lane_range(lane):
        spans = [_unit_gpos_span(u) for u in lane if u is not None]
        return (min(s[0] for s in spans), max(s[1] for s in spans))

    lane_ranges = [_lane_range(lane) for lane in lanes]
    gpos_order = sorted(range(n_lanes), key=lambda i: lane_ranges[i][0])
    for k in range(n_lanes - 1):
        i, j = gpos_order[k], gpos_order[k + 1]
        if lane_ranges[i][1] >= lane_ranges[j][0]:
            return None  # overlapping -> alt-splice within one copy

    # Base lane = most complete copy (ties -> earliest); rest by gpos.
    base_i = max(range(n_lanes),
                 key=lambda i: (sum(u is not None for u in lanes[i]),
                                -lane_ranges[i][0]))
    return [lanes[base_i]] + [lanes[i] for i in gpos_order if i != base_i]


def _flag_module_pseudogenes(module_slots, ref_columns=None):
    """Bare names of module members < ratio * slot max seq_data_coords.

    Intron-split fragments of one variant (detected by
    ``_coalesce_split_fragments``) are pooled before the comparison, so
    a small fragment whose union with its sibling clears the threshold
    isn't flagged as pseudogenic for being individually small.

    When the largest unit is a detached outlier (>= ``_MODULE_OUTLIER_GAP``
    times the next), it's a retained intron rather than the true exon
    length; sizing then counts only columns shared by >=2 slot members so
    its private columns can't inflate the slot max and mis-flag the genuine
    exons. Staying within the slot (vs subtracting other slots) keeps
    paralog columns, which co-locate across slots, from being dropped.
    """
    flagged = set()
    for slot in module_slots:
        if len(slot) < 2:
            continue
        units = _coalesce_split_fragments(slot, ref_columns)
        unit_sizes = [
            sum(len(r.seq_data_coords) for r in u) for u in units
        ]
        top = sorted(unit_sizes, reverse=True)
        if len(top) > 1 and top[1] and top[0] / top[1] >= _MODULE_OUTLIER_GAP:
            col_count = Counter(c for r in slot for c in r.seq_data_coords)
            band = {c for c, k in col_count.items() if k >= 2}
            if band:
                unit_sizes = [
                    sum(len(r.seq_data_coords & band) for r in u) for u in units
                ]
        max_size = max(unit_sizes)
        if max_size == 0:
            continue
        threshold = max_size * _MODULE_PSEUDOGENE_RATIO
        for unit, total in zip(units, unit_sizes):
            if total < threshold:
                flagged.update(_bare(r.node) for r in unit)
    return flagged
