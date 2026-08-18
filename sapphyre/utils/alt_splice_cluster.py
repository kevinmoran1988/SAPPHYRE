"""Two-pass alt-splice clustering.

Pass 1 (``directional_cluster._cluster_ids_pass1``) returns
``ClusterResult`` objects with members tagged by role
("extending" / "module") and module-slot annotations populated
during the loop.

Pass 2 reads the roles directly:

  - The module is the largest "extending" member if its column count
    reaches ``large_thresh``, else nothing.
  - Anchor exons are the remaining "extending" members whose overlap
    against the largest is below 0.70.
  - Module members ("role=='module'") are excluded from
    module/anchor exon consideration; they are alternatives, not tiling.

Genomically-overlapping complementary-MSA hits are recognised in Pass 1
(virtual-module promotion in ``classify_candidate``), so this module no
longer carries a virtual-module rescue.

CSV emission operates on ``IsoformRow`` objects throughout.  The string
surgery for renumbering and re-parenting in earlier versions of this
file has been replaced by typed-record operations.
"""

from __future__ import annotations

import os
from collections import defaultdict, namedtuple

from .directional_cluster import (
    ClusterRec,
    ClusterMember,
    ClusterResult,
    IsoformRow,
    determine_direction,
    get_min_distance,
    _bare,
    _cluster_ids_pass1,
    _has_wall_between,
)


_alt_splice_debug = False
_alt_splice_log_dir = None
_alt_splice_stage = ""

# Per-cluster info computed once and reused by host/candidate logic.
# ``strand_coords`` maps strand -> union of member data columns on that
# strand, precomputed so the host N-anchor filter doesn't rebuild it
# per candidate.
ClusterInfo = namedtuple(
    "ClusterInfo",
    "members ids largest anchor_exons is_module strand_coords coverage")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _seed_iso_counts(isoforms):
    """Max ``isoform_suffix`` seen per cluster_index, for collision-free
    Pass 2 isoform numbering."""
    counts = {}
    for iso in isoforms:
        if iso.isoform_suffix is None:
            continue
        base = iso.cluster_index
        if iso.isoform_suffix > counts.get(base, 0):
            counts[base] = iso.isoform_suffix
    return counts


def _make_synthetic_rec(members, largest):
    """Collapse *members* into one synthetic ClusterRec with union coords
    and the anchor exon-side gpos (min on minus strand, max on plus)."""
    union_coords = set().union(*(m.seq_data_coords for m in members))
    strand = largest.strand
    gpos_members = [m for m in members if m.genomic_start is not None]
    if gpos_members:
        pick = min if strand == "-" else max
        genomic_start = pick(m.genomic_start for m in gpos_members)
    else:
        genomic_start = largest.genomic_start

    start = min(union_coords) if union_coords else 0
    end = (max(union_coords) + 1) if union_coords else 0

    return ClusterRec(
        largest.header, largest.node, largest.seq, start, end,
        genomic_start, largest.parent, union_coords, strand,
    )


def enable_alt_splice_debug(log_dir=None, stage=""):
    """Enable alt-splice debug logging. Called when args.debug is set."""
    global _alt_splice_debug, _alt_splice_log_dir, _alt_splice_stage
    _alt_splice_debug = True
    _alt_splice_log_dir = log_dir
    _alt_splice_stage = stage


def _open_log(gene):
    if not _alt_splice_debug:
        return None
    if _alt_splice_log_dir:
        log_subdir = os.path.join(_alt_splice_log_dir, "alt_splice")
        os.makedirs(log_subdir, exist_ok=True)
        stem = gene.split(".")[0]
        prefix = f"{_alt_splice_stage}_" if _alt_splice_stage else ""
        return open(os.path.join(log_subdir, f"{prefix}{stem}.log"), "w")
    return None


_dbg_fh = None


def _log(fmt, *args):
    """Write a debug line to the alt-splice log, if open.

    Format-string + args (lazy ``%`` formatting): the substitution is
    skipped when the log isn't enabled, so callers can keep call sites
    cheap on the off path.
    """
    if _dbg_fh is not None:
        _dbg_fh.write((fmt % args if args else fmt) + "\n")


# ---------------------------------------------------------------------------
# Pass 2 helpers
# ---------------------------------------------------------------------------

def _check_monotonicity(cand_rec, anchor_mems, module_strand):
    """Return anchor_mems with gpos/MSA monotonicity consistent with strand."""
    if not anchor_mems or cand_rec.genomic_start is None:
        return list(anchor_mems)
    if not cand_rec.seq_data_coords:
        return list(anchor_mems)

    m_median = cand_rec.median_data_col
    sign = -1 if module_strand == "-" else 1

    kept = []
    for s in anchor_mems:
        if s.genomic_start is None or not s.seq_data_coords:
            kept.append(s)
            continue

        gpos_delta = s.genomic_start - cand_rec.genomic_start
        if gpos_delta == 0:
            d = determine_direction(
                s.start, s.end,
                cand_rec.start, cand_rec.end,
                "reverse" if module_strand == "-" else "forward",
            )
            if d is not None:
                kept.append(s)
            continue

        col_delta = s.median_data_col - m_median
        if (sign * gpos_delta) * col_delta < 0:
            continue

        kept.append(s)

    return kept


def _no_wall(s, cand_gpos, cand_parent, strand_walls):
    """Return True if no wall intervenes between candidate and anchor exon."""
    if s.genomic_start is None or s.parent != cand_parent:
        return True
    return not _has_wall_between(strand_walls, cand_gpos, s.genomic_start)


# Splice-junction slop tolerated when deciding whether a anchor exon is an
# acceptor exon (columns the candidate lacks) rather than a re-coverer. The
# aligner smears a few residues past the splice boundary, and that smear scales
# with anchor size, so the tolerance is the larger of an absolute floor and a
# fraction of the anchor's columns. A genuine complete copy re-covers ~all of
# the anchor, far above the fraction, so it is still excluded.
_ANCHOR_SEAM_TOL = 5
_ANCHOR_SEAM_FRAC = 0.30


def _seam_tol(anchor):
    """Max anchor/candidate column overlap still treated as junction slop."""
    return max(_ANCHOR_SEAM_TOL, int(_ANCHOR_SEAM_FRAC * len(anchor.seq_data_coords)))


def _frontier_ids(frontier, di, strand, info):
    """Growing same-strand node-ID frontier for host ``di``.

    Seeded lazily from the host's constitutive same-strand member ids; _pass2
    unions in each module as it folds, so the frontier tracks the outermost
    accepted member of a tandem array rather than the fixed cluster core.
    Node-ID distance is strand-symmetric, so the key carries the strand: a
    reverse-strand walk keeps its own frontier and can't bridge a forward one."""
    key = (di, strand)
    ids = frontier.get(key)
    if ids is None:
        ids = {i for r in info[di].members
               if r.strand == strand for i in r.ids}
        frontier[key] = ids
    return ids


def _find_best_host(cand_rec, cand_ids, cand_cov, module_strand,
                     hosts, info, ref_coords, median_ref_length,
                     max_id_distance, cand_parents, wall_positions=None,
                     is_kicked=False, cand_cluster_idx=None,
                     cand_multiexon=False, apply_mono_gate=True,
                     frontier=None):
    """Find the closest same-strand host for a candidate. Returns
    (best_host, best_anchor_nodes, best_anchor_members, best_cov) or
    (None, None, None, 0.0). is_kicked restricts to nearest eligible
    host only. cand_cluster_idx is the candidate's own cluster index
    (excluded from the contiguity guard). cand_multiexon enables the
    C-terminal alternative path (multi-exon modules only)."""
    best_dist = float("inf")
    best_host = None
    best_anchor_nodes = None
    best_anchor_members = None
    best_cov = 0.0
    best_c_anchored = False
    nearest_eligible_dist = float("inf") if is_kicked else None

    cand_coords = cand_rec.seq_data_coords
    cand_gpos = cand_rec.genomic_start
    # Body-size threshold for the contiguity guard (matches _pass2).
    large_thresh = median_ref_length * 0.40
    # Contiguity-guard acceptor id-sets depend only on info (constant across
    # the host loop), so build them once instead of per (host, cluster) pass.
    acceptor_ids = [({id(s) for s in _ci.anchor_exons} if _ci is not None
                     else None) for _ci in info]

    for di in hosts:
        ci = info[di]

        if not any(s.strand == module_strand for s in ci.anchor_exons):
            continue

        dist = get_min_distance(cand_ids, ci.ids)
        if dist > max_id_distance:
            # A complete-gene host is the shared tail of a tandem
            # alternative array. Intervening siblings inflate the node-ID
            # gap, so the cutoff hides it from the far members. Parent,
            # strand, direction, monotonicity and the contiguity guard
            # still bound it.
            if not (ci.is_module and ci.anchor_exons and not _is_body_array(
                    ci, median_ref_length, large_thresh)):
                continue
            # ...but only when a contiguous chain of already-accepted
            # same-strand modules actually bridges the gap. The frontier is
            # this host's core ids plus every module folded in so far;
            # candidates are walked nearest-first, so a real array advances it
            # one step at a time while a lone far fragment with an empty gap to
            # the host stays beyond it and is rejected.
            if frontier is not None:
                fdist = get_min_distance(
                    cand_ids, _frontier_ids(frontier, di, module_strand, info))
                if fdist > max_id_distance:
                    _log("    host[%d] SKIP frontier gap "
                         "(base_dist=%d, frontier_dist=%d > %d)",
                         di, dist, fdist, max_id_distance)
                    continue

        if not (cand_parents & {m.parent for m in ci.members}):
            continue

        # MSA-overlap (same-locus) is tested against the full span;
        # N-anchoring is tested against the anchor exon exons the candidate
        # would take (below), so a body member overlapping the candidate
        # can't widen the span and mask it as an internal alt.
        c_anchored = False
        host_strand_coords = ci.strand_coords.get(module_strand, set())
        if host_strand_coords and cand_coords:
            d_lo = min(host_strand_coords)
            d_hi = max(host_strand_coords)
            cand_lo_v = min(cand_coords)
            cand_hi = max(cand_coords)
            msa_gap = max(d_lo - cand_hi, cand_lo_v - d_hi, 0)
            if msa_gap > 0:
                _log("    host[%d] SKIP MSA-disjoint "
                     "(cand MSA %d-%d, host MSA %d-%d, gap=%d)",
                     di, cand_lo_v, cand_hi, d_lo, d_hi, msa_gap)
                continue
            # Internal-bracketing monotonicity: if host exons flank the candidate's
            # MSA band on both sides, its gpos must lie between their gpos -- catching
            # a paralogous fragment sitting elsewhere (terminal candidates exempt).
            if apply_mono_gate and cand_gpos is not None:
                n_flank_g = c_flank_g = None
                n_best = c_best = None
                for s in ci.anchor_exons:
                    if (s.strand != module_strand
                            or s.genomic_start is None
                            or not s.seq_data_coords):
                        continue
                    if s.max_data_col < cand_lo_v:        # strictly N-side
                        if n_best is None or s.max_data_col > n_best:
                            n_best = s.max_data_col
                            n_flank_g = s.genomic_start
                    elif s.min_data_col > cand_hi:        # strictly C-side
                        if c_best is None or s.min_data_col < c_best:
                            c_best = s.min_data_col
                            c_flank_g = s.genomic_start
                if n_flank_g is not None and c_flank_g is not None:
                    lo_g = min(n_flank_g, c_flank_g)
                    hi_g = max(n_flank_g, c_flank_g)
                    if not (lo_g < cand_gpos < hi_g):
                        _log("    host[%d] SKIP internal monotonicity "
                             "(cand gpos %d outside flank bracket %d-%d, "
                             "MSA %d-%d)",
                             di, cand_gpos, lo_g, hi_g, cand_lo_v, cand_hi)
                        continue
            # Anchoring span = anchor_exons the cand would take (<50%
            # overlap, monotonicity-consistent). Monotonicity drops a
            # genomically out-of-order exon so it can't widen the span.
            # Fall back to full span if none (dropped downstream anyway).
            anchor_exons = [
                s for s in ci.anchor_exons
                if s.strand == module_strand
                and len(s.seq_data_coords & cand_coords)
                    / max(1, len(s.seq_data_coords)) < 0.50
            ]
            anchor_exons = _check_monotonicity(
                cand_rec, anchor_exons, module_strand)
            anchor_coords = set().union(
                *(s.seq_data_coords for s in anchor_exons)
            ) if anchor_exons else host_strand_coords
            a_lo = min(anchor_coords)
            a_hi = max(anchor_coords)
            a_span = a_hi - a_lo
            if a_span > 0:
                n_ok = (cand_lo_v - a_lo) <= 0.05 * a_span
                # C-terminal alternative: a multi-exon module replacing the host's
                # C-terminal exons -- reaches the full C-terminus, appends past >=2
                # non-overlapping N-terminal anchors, downstream of them (checked below).
                d_span = d_hi - d_lo
                c_ok = (cand_multiexon and len(anchor_exons) >= 2
                        and d_span > 0
                        and cand_lo_v >= a_hi
                        and (d_hi - cand_hi) <= 0.05 * d_span)
                if not (n_ok or c_ok):
                    _log("    host[%d] SKIP not anchored "
                         "(cand %d-%d, anchor_exons %d-%d)",
                         di, cand_lo_v, cand_hi, a_lo, a_hi)
                    continue
                c_anchored = c_ok and not n_ok
        if nearest_eligible_dist is not None and dist < nearest_eligible_dist:
            nearest_eligible_dist = dist

        if ci.is_module:
            ov = len(cand_coords & ci.largest.seq_data_coords)
            denom = min(len(cand_coords), len(ci.largest.seq_data_coords))
            if ov / max(1, denom) < 0.50:
                _log("    host[%d] SKIP module_overlap=%.3f < 0.50",
                     di, ov / max(1, denom))
                continue

        same_strand = [s for s in ci.anchor_exons if s.strand == module_strand]
        # An acceptor supplies columns the candidate lacks. A anchor exon that
        # re-covers the candidate's own territory is not an acceptor even if it
        # juts past the terminus; only junction slop (_seam_tol) is tolerated.
        anchor_mems = [
            s for s in same_strand
            if len(s.seq_data_coords & cand_coords) <= _seam_tol(s)
        ]
        if not anchor_mems:
            # Log each anchor's actual column overlap vs its slop threshold so a
            # too-strict seam (small overlap = aligner junction smear) is
            # distinguishable from a genuine complete-copy overlap (large).
            detail = "; ".join(
                "%s ov=%d thr=%d span=%d-%d" % (
                    s.node,
                    len(s.seq_data_coords & cand_coords),
                    _seam_tol(s),
                    min(s.seq_data_coords) if s.seq_data_coords else -1,
                    max(s.seq_data_coords) if s.seq_data_coords else -1,
                )
                for s in same_strand
            ) or "no same-strand anchor"
            _log("    host[%d] SKIP no acceptor exons "
                 "(cand cols %d-%d; anchors: %s)",
                 di, min(cand_coords), max(cand_coords), detail)
            continue

        # Paralog: most anchor_exons get filtered, only a tail/head escapes.
        if len(anchor_mems) / len(ci.anchor_exons) < 0.20:
            _log("    host[%d] SKIP paralog signature "
                 "(only %d/%d anchor_exons non-overlapping)",
                 di, len(anchor_mems), len(ci.anchor_exons))
            continue

        if wall_positions and cand_gpos is not None:
            strand_walls = wall_positions.get(
                cand_rec.parent, {}).get(module_strand, [])
            if strand_walls:
                anchor_mems = [
                    s for s in anchor_mems
                    if _no_wall(s, cand_gpos, cand_rec.parent,
                                strand_walls)]
                if not anchor_mems:
                    _log("    host[%d] SKIP wall enforcement", di)
                    continue

        pre_mono = len(anchor_mems)
        anchor_mems = _check_monotonicity(cand_rec, anchor_mems, module_strand)
        if not anchor_mems:
            _log("    host[%d] SKIP monotonicity (%d -> 0)", di, pre_mono)
            continue

        cand_min_col = min(cand_coords)
        cand_max_col = max(cand_coords)
        progr_failed = False
        for s in anchor_mems:
            if not s.seq_data_coords or s.genomic_start is None:
                continue
            if module_strand == "-":
                downstream = s.genomic_start < cand_gpos
            else:
                downstream = s.genomic_start > cand_gpos
            # Short-circuit on cached extents: most anchor_exons either fall
            # fully inside or fully outside the candidate's column window,
            # so a min/max compare answers without iterating.
            s_min = s.min_data_col
            s_max = s.max_data_col
            s_total = len(s.seq_data_coords)
            if downstream:
                if s_min > cand_max_col:
                    violating = 0
                elif s_max <= cand_max_col:
                    violating = s_total
                else:
                    violating = sum(1 for c in s.seq_data_coords
                                    if c <= cand_max_col)
            else:
                if s_max < cand_min_col:
                    violating = 0
                elif s_min >= cand_min_col:
                    violating = s_total
                else:
                    violating = sum(1 for c in s.seq_data_coords
                                    if c >= cand_min_col)
            if violating / s_total >= 0.50:
                _log("    host[%d] SKIP anchor exon %s failed progression "
                     "(%.1f%% violating)",
                     di, s.node,
                     100 * violating / s_total)
                progr_failed = True
                break
        if progr_failed:
            continue

        anchor_coords = set().union(*(s.seq_data_coords for s in anchor_mems))

        if cand_gpos is not None:
            anchor_gpos = [s.genomic_start for s in anchor_mems
                          if s.genomic_start is not None]
            if anchor_gpos:
                avg_anchor_gpos = sum(anchor_gpos) / len(anchor_gpos)
                # N-anchored: anchor_exons lie C-terminal of cand (minus =>
                # lower gpos). C-anchored: anchor_exons lie N-terminal, so the
                # expected gpos side flips.
                if not c_anchored:
                    bad = (avg_anchor_gpos > cand_gpos if module_strand == "-"
                           else avg_anchor_gpos < cand_gpos)
                else:
                    bad = (avg_anchor_gpos < cand_gpos if module_strand == "-"
                           else avg_anchor_gpos > cand_gpos)
                if bad:
                    _log("    host[%d] SKIP genomic direction "
                         "(%s strand, c_anchored=%s, avg_anchor=%.0f, "
                         "cand=%.0f)",
                         di, module_strand, c_anchored, avg_anchor_gpos,
                         cand_gpos)
                    continue

        ms_ov = len(cand_coords & anchor_coords)
        if ms_ov / max(1, min(len(cand_coords), len(anchor_coords))) >= 0.50:
            _log("    host[%d] SKIP module/anchor exon overlap=%.3f >= 0.50",
                 di, ms_ov / max(1, min(len(cand_coords), len(anchor_coords))))
            continue

        combined_cov = (
            len((cand_coords | anchor_coords) & ref_coords)
            / median_ref_length)
        if combined_cov <= cand_cov:
            _log("    host[%d] SKIP no coverage improvement "
                 "(combined=%.3f <= cand=%.3f)", di, combined_cov, cand_cov)
            continue
        # Merged coverage must be >= 70% of the host's original.
        if combined_cov < ci.coverage * 0.70:
            _log("    host[%d] SKIP substitute weaker than host "
                 "(combined=%.3f < host=%.3f * 0.70)",
                 di, combined_cov, ci.coverage)
            continue

        # Contiguity guard: reject if the candidate spans a whole gene copy to reach
        # the host (monotonicity checks order, not contiguity). Blocker = another
        # cluster's body-sized member in the gpos gap overlapping the host body >=50%.
        if cand_gpos is not None and anchor_coords:
            anchor_gpos_vals = [s.genomic_start for s in anchor_mems
                               if s.genomic_start is not None]
            if anchor_gpos_vals:
                g_lo = min(cand_gpos, *anchor_gpos_vals)
                g_hi = max(cand_gpos, *anchor_gpos_vals)
                crossed = None
                for cj, cjinfo in enumerate(info):
                    if cj == di or cj == cand_cluster_idx or cjinfo is None:
                        continue
                    # Acceptor exons of another host are blockers regardless of
                    # size: reaching past a nearer tail to a farther one is what
                    # the ID cutoff used to prevent.
                    cj_acceptors = acceptor_ids[cj]
                    for r in cjinfo.members:
                        if (r.genomic_start is None
                                or r.parent != cand_rec.parent
                                or r.strand != module_strand):
                            continue
                        if not (g_lo < r.genomic_start < g_hi):
                            continue
                        if (len(r.seq_data_coords) < large_thresh
                                and id(r) not in cj_acceptors):
                            continue
                        ov = len(r.seq_data_coords & anchor_coords)
                        denom = max(1, min(len(r.seq_data_coords),
                                           len(anchor_coords)))
                        if ov / denom >= 0.50:
                            crossed = (cj, r.node, r.genomic_start)
                            break
                    if crossed is not None:
                        break
                if crossed is not None:
                    _log("    host[%d] SKIP crosses intervening complete "
                         "module cluster[%d] body %s (gpos %d in gap %d-%d)",
                         di, crossed[0], crossed[1], crossed[2], g_lo, g_hi)
                    continue

        _log("    host[%d] ACCEPT dist=%d cov=%.3f %s anchor_exons=%s",
             di, dist, combined_cov,
             "C-anchored" if c_anchored else "N-anchored",
             "; ".join(s.node for s in anchor_mems))

        if dist < best_dist:
            best_dist = dist
            best_host = di
            best_anchor_nodes = {s.node for s in anchor_mems}
            best_anchor_members = anchor_mems
            best_cov = combined_cov
            best_c_anchored = c_anchored

    if (nearest_eligible_dist is not None
            and best_host is not None
            and best_dist > nearest_eligible_dist):
        return None, None, None, 0.0, False

    return (best_host, best_anchor_nodes, best_anchor_members, best_cov,
            best_c_anchored)


# ---------------------------------------------------------------------------
# Pass 2 - cluster info & candidate construction (role-filter only)
# ---------------------------------------------------------------------------

# Minimum MSA-col gap between a "anchor exon" and the body for the anchor exon
# to count as a real constitutive (N-/C-term) exon rather than a body-
# fragment that's just a split-alignment continuation of the body.  Below
# this threshold the anchor exon's MSA range is effectively continuous with
# the body's range -- the cluster is structurally one block alignment
# split into multiple records, not body + distinct constitutive exons.
_MIN_ANCHOR_MSA_GAP = 15

# A body-sized, MSA-adjacent fragment reads as a split-alignment continuation
# UNLESS adding it makes the cluster span the full reference (reaches within
# this fraction of the span of both reference termini). Then the fragment is
# the terminal exon that completes a gene copy -- keep it an anchor so the copy
# is a host others can attach to, instead of hiding it (which strands modules
# that would reach past it to a farther copy). See _build_cluster_info.
_COMPLETE_TERMINAL_FRAC = 0.10


def _msa_range_gap(rec_a, rec_b):
    """Return the MSA-col gap between two records' span ranges.

    Returns the integer gap (0 if abutting) when the spans are
    disjoint.  Returns None when the spans overlap -- the records
    aren't a clean adjacent split, they share MSA territory.

    Body-fragment detection only fires for span-disjoint pairs with
    a small gap; span-overlapping members are real anchor_exons (their
    alignments cover overlapping MSA, even if data_cols are mostly
    distinct).
    """
    if rec_a.end <= rec_b.start:
        return rec_b.start - rec_a.end
    if rec_b.end <= rec_a.start:
        return rec_a.start - rec_b.end
    return None


def _build_cluster_info(cluster_results, large_thresh, ref_coords=frozenset()):
    """Project each ClusterResult onto a ClusterInfo. Module = largest
    extending member with cols >= large_thresh. Anchor exons = other
    extending members with <70% overlap with largest, excluding
    body-fragment continuations (MSA-adjacent body-class pieces) -- unless a
    continuation completes the gene (spans both reference termini), in which
    case it is the terminal exon of a complete copy and stays an anchor."""
    # Reference span termini, for the completes-the-gene exemption below.
    ref_lo = min(ref_coords) if ref_coords else None
    ref_hi = max(ref_coords) if ref_coords else None
    term_tol = ((ref_hi - ref_lo) * _COMPLETE_TERMINAL_FRAC
                if ref_lo is not None else 0)
    info = []
    for cr in cluster_results:
        extending = [m for m in cr.members if m.role == "extending"]
        if not extending:
            info.append(None)
            continue

        recs = [m.rec for m in extending]
        all_ids = set()
        strand_coords = {}
        for r in recs:
            all_ids.update(r.ids)
            if r.strand is not None:
                strand_coords.setdefault(r.strand, set()).update(
                    r.seq_data_coords)

        largest = max(recs, key=lambda r: len(r.seq_data_coords))
        is_module = len(largest.seq_data_coords) >= large_thresh

        anchor_exons = []
        body_fragments = []
        if len(recs) > 1:
            for r in recs:
                if r is largest and is_module:
                    continue
                if r is largest:
                    anchor_exons.append(r)
                    continue
                ov = len(r.seq_data_coords & largest.seq_data_coords)
                if ov / max(1, len(r.seq_data_coords)) >= 0.70:
                    continue
                if is_module:
                    gap = _msa_range_gap(r, largest)
                    # Body-class sized + MSA-adjacent = body-fragment.
                    is_close = gap is not None and gap < _MIN_ANCHOR_MSA_GAP
                    is_body_sized = (len(r.seq_data_coords)
                                     >= len(largest.seq_data_coords) * 0.25)
                    if is_close and is_body_sized:
                        # ...but if body+fragment spans both reference termini,
                        # the fragment is the terminal exon that completes this
                        # copy -- expose it as an anchor so the copy is a host.
                        union = largest.seq_data_coords | r.seq_data_coords
                        completes = (ref_lo is not None
                                     and min(union) <= ref_lo + term_tol
                                     and max(union) >= ref_hi - term_tol)
                        if completes:
                            anchor_exons.append(r)
                        else:
                            body_fragments.append(r)
                        continue
                    # Anchor exons must end past the body's end.
                    if r.end <= largest.end:
                        body_fragments.append(r)
                        continue
                anchor_exons.append(r)

            if not is_module and not anchor_exons:
                anchor_exons = list(recs)

        ci_idx = len(info)
        member_names = "; ".join(sorted(r.node for r in recs))
        anchor_names = "; ".join(sorted(s.node for s in anchor_exons))
        frag_names = "; ".join(sorted(f.node for f in body_fragments))
        _log("cluster[%d] members=%d (%s) is_module=%s "
                "anchor_exons=%d (%s) body_fragments=%d (%s)",
                ci_idx, len(recs), member_names, is_module,
                len(anchor_exons), anchor_names or "none",
                len(body_fragments), frag_names or "none")

        info.append(ClusterInfo(recs, all_ids,
                                largest, anchor_exons, is_module,
                                strand_coords, cr.coverage))
    return info


def _is_body_array(ci, median_ref_length, large_thresh):
    """``is_module`` + >=2 members + largest < 0.55*median_ref + every
    member >= large_thresh*0.50."""
    if not ci.is_module or len(ci.members) < 2:
        return False
    if len(ci.largest.seq_data_coords) >= median_ref_length * 0.55:
        return False
    body_floor = large_thresh * 0.50
    return all(len(r.seq_data_coords) >= body_floor for r in ci.members)


def _build_candidate(source, ci, rec, ids, cov, parents,
                     exclude_host, original_nodes=None,
                     is_tiling=False):
    """Build a candidate dict with a consistent key set."""
    cand = {
        "source": source,
        "cluster_idx": ci,
        "rec": rec,
        "ids": ids,
        "cov": cov,
        "parents": parents,
        "exclude_host": exclude_host,
    }
    if original_nodes is not None:
        cand["original_nodes"] = original_nodes
    if is_tiling:
        cand["is_tiling"] = True
    return cand


def _build_candidates(cluster_results, info, p1_kicks, node_to_rec,
                      ref_coords, median_ref_length, large_thresh):
    """Build the unified candidate list from Pass 1 results and kicks."""
    candidates = []

    for ci, cr in enumerate(cluster_results):
        if info[ci] is None:
            continue
        c = info[ci]
        parents = {m.parent for m in c.members}

        if c.is_module and not c.anchor_exons:
            if len(c.members) > 1:
                # Module piece + body-fragment continuations; synthesize.
                synth = _make_synthetic_rec(c.members, c.largest)
                candidates.append(_build_candidate(
                    "cluster", ci, synth, c.ids, cr.coverage,
                    parents, ci,
                    original_nodes={m.node for m in c.members}))
                _log("  CANDIDATE cluster[%d] tiled module (%s) "
                     "synth=%d cols, cov=%.3f",
                     ci, "; ".join(m.node for m in c.members),
                     len(synth.seq_data_coords), cr.coverage)
            else:
                candidates.append(_build_candidate(
                    "cluster", ci, c.largest,
                    set(c.largest.ids), cr.coverage, parents, ci))
                _log("  CANDIDATE cluster[%d] module %s (%d cols) cov=%.3f",
                     ci, c.largest.node,
                     len(c.largest.seq_data_coords), cr.coverage)

        elif _is_body_array(c, median_ref_length, large_thresh):
            # Body-array: module+anchor_exons shape but incomplete coverage.
            synth = _make_synthetic_rec(c.members, c.largest)
            candidates.append(_build_candidate(
                "cluster", ci, synth, c.ids, cr.coverage,
                parents, ci,
                original_nodes={m.node for m in c.members}))
            _log("  CANDIDATE cluster[%d] body-array (%s) "
                 "synth=%d cols, cov=%.3f",
                 ci, "; ".join(m.node for m in c.members),
                 len(synth.seq_data_coords), cr.coverage)

        elif not c.is_module and len(c.members) > 1:
            # Tiling: union of sub-module members.
            synth = _make_synthetic_rec(c.members, c.largest)
            candidates.append(_build_candidate(
                "cluster", ci, synth, c.ids, cr.coverage,
                parents, ci,
                original_nodes={m.node for m in c.members},
                is_tiling=True))
            _log("  CANDIDATE cluster[%d] tiling (%s) "
                 "synth=%d cols, cov=%.3f",
                 ci, "; ".join(m.node for m in c.members),
                 len(synth.seq_data_coords), cr.coverage)

        else:
            if c.is_module and c.anchor_exons:
                _log("  SKIP cluster[%d] module+anchor_exons (complete gene)", ci)
            elif not c.is_module and len(c.members) == 1:
                _log("  SKIP cluster[%d] singleton sub-module (%s, %d cols)",
                     ci, c.largest.node,
                     len(c.largest.seq_data_coords))

    # Kicked singletons; sorted for deterministic order.
    for kicked_node in sorted(p1_kicks):
        rec = node_to_rec.get(kicked_node)
        if rec is None:
            continue
        cov = len(rec.seq_data_coords & ref_coords) / median_ref_length
        candidates.append(_build_candidate(
            "kicked", None, rec, set(rec.ids), cov, {rec.parent}, None))
        _log("  CANDIDATE kicked %s (%d cols) cov=%.3f",
             kicked_node, len(rec.seq_data_coords), cov)

    _log("  total candidates: %d", len(candidates))
    return candidates


# ---------------------------------------------------------------------------
# Pass 2 - main loop
# ---------------------------------------------------------------------------

def _pass2(cluster_results, p1_kicks, node_to_rec, ref_coords,
           median_ref_length, max_id_distance, gene,
           wall_positions=None):
    """Find alt-splice modules and pair them with host anchor_exons.
    Returns (alt_results, alt_isoforms, merged_indices, merged_to_host,
    merged_anchor_exons)."""
    large_thresh = median_ref_length * 0.40
    _log("[%s] large_thresh=%.1f (median_ref=%.1f)", gene, large_thresh,
         median_ref_length)

    alt_results = []
    alt_isoforms = []
    merged_indices = set()
    merged_to_host = {}
    merged_anchor_exons = {}

    info = _build_cluster_info(cluster_results, large_thresh, ref_coords)

    # Host eligibility: has anchor_exons AND (>=3 members OR cov >= 0.50).
    hosts = [ci for ci in range(len(cluster_results))
              if info[ci] is not None
              and info[ci].anchor_exons
              and (len(info[ci].members) >= 3
                   or cluster_results[ci].coverage >= 0.50)]

    _log("[%s] PASS2 hosts=%d", gene, len(hosts))

    candidates = _build_candidates(
        cluster_results, info, p1_kicks, node_to_rec,
        ref_coords, median_ref_length, large_thresh)

    # Frontier walk for tandem arrays: a per-(host, strand) node-ID set,
    # seeded from each host core and extended as modules fold in. Walking
    # candidates nearest-host-first lets the frontier build outward one step
    # at a time, so a far array member bridges through its accepted neighbors
    # while a lone far fragment (empty gap to the host) stays rejected. Same-
    # parent hosts only: node IDs are scaffold-ordered, so a coincidental
    # cross-scaffold id gap must not reorder the walk.
    frontier = {}

    def _nearest_host_dist(cand):
        parents = cand["parents"]
        best = float("inf")
        for di in hosts:
            ci = info[di]
            if not (parents & {m.parent for m in ci.members}):
                continue
            d = get_min_distance(cand["ids"], ci.ids)
            if d < best:
                best = d
        return best

    candidates.sort(key=_nearest_host_dist)

    # Seed iso counters from Pass 1 so Pass 2 suffixes don't collide.
    host_iso_count = _seed_iso_counts(
        iso for cr in cluster_results for iso in cr.isoform_rows)

    for cand in candidates:
        rec = cand["rec"]
        cand_label = rec.node
        if "original_nodes" in cand:
            cand_label = "+".join(sorted(cand["original_nodes"]))
        _log("  EVAL %s (source=%s, cluster=%s, strand=%s, "
             "cols=%d, cov=%.3f, gpos=%s)",
             cand_label, cand["source"], cand.get("cluster_idx"),
             rec.strand, len(rec.seq_data_coords), cand["cov"],
             rec.genomic_start)

        eligible_hosts = [di for di in hosts
                           if di != cand["exclude_host"]]

        # Tiling cands restrict to nearest body host (cov >= 0.50) to
        # avoid sibling-lock with tandem modules.
        if cand.get("is_tiling"):
            cand_ids_set = cand["ids"]
            cand_strand = rec.strand
            cand_parents = cand["parents"]
            cand_idx_local = cand["cluster_idx"]
            nearest_ci = None
            nearest_dist = float("inf")
            for ci_other in range(len(cluster_results)):
                if ci_other == cand_idx_local:
                    continue
                if ci_other in merged_indices:
                    continue
                c_other = info[ci_other]
                if c_other is None:
                    continue
                if cluster_results[ci_other].coverage < 0.50:
                    continue
                if not (cand_parents & {m.parent for m in c_other.members}):
                    continue
                if not any(m.strand == cand_strand for m in c_other.members):
                    continue
                d = get_min_distance(cand_ids_set, c_other.ids)
                if d < nearest_dist:
                    nearest_dist = d
                    nearest_ci = ci_other
            if nearest_ci is not None and nearest_ci in eligible_hosts:
                eligible_hosts = [nearest_ci]
                _log("    tiling: nearest_ci=%d is host, restricting",
                     nearest_ci)
            else:
                _log("    tiling: nearest_ci=%s not a host -> SKIP",
                     nearest_ci)
                continue

        _log("    eligible_hosts=%d", len(eligible_hosts))
        (best_host, best_anchor_nodes, best_anchor_members, best_cov,
         best_c_anchored) = (
            _find_best_host(
                rec, cand["ids"], cand["cov"], rec.strand,
                eligible_hosts, info, ref_coords, median_ref_length,
                max_id_distance, cand["parents"],
                wall_positions=wall_positions,
                is_kicked=(cand["source"] == "kicked"),
                cand_cluster_idx=cand.get("cluster_idx"),
                cand_multiexon=len(cand.get("original_nodes") or ()) >= 2,
                frontier=frontier,
            )
        )

        # Audit: re-run without the internal-monotonicity gate and flag
        # when it alone changed the outcome (the only reason this candidate
        # is kicked / re-homed). Grep "MONO-KICK" for taxa to reprocess.
        if _dbg_fh is not None:
            nogate_host = _find_best_host(
                rec, cand["ids"], cand["cov"], rec.strand,
                eligible_hosts, info, ref_coords, median_ref_length,
                max_id_distance, cand["parents"],
                wall_positions=wall_positions,
                is_kicked=(cand["source"] == "kicked"),
                cand_cluster_idx=cand.get("cluster_idx"),
                cand_multiexon=len(cand.get("original_nodes") or ()) >= 2,
                apply_mono_gate=False,
                frontier=frontier,
            )[0]
            if nogate_host != best_host:
                if best_host is None:
                    _log("    MONO-KICK %s -- gate alone kicks it "
                         "(would attach to host[%s])", rec.node, nogate_host)
                else:
                    _log("    MONO-KICK %s -- gate re-homes it "
                         "(host[%s] -> host[%s])",
                         rec.node, nogate_host, best_host)

        if best_host is None:
            _log("    -> NO DONOR FOUND")
            continue

        # Extend the host's frontier so the next (farther) array member can
        # bridge through the module we just accepted. Every acceptance counts,
        # including near ones taken via the plain ID gate -- they are the rungs
        # a far member climbs out on.
        _frontier_ids(frontier, best_host, rec.strand, info).update(cand["ids"])

        cand_nodes = cand.get("original_nodes", {rec.node})
        new_nodes = cand_nodes | best_anchor_nodes
        new_ids = set()
        cand_members = []
        for n in cand_nodes:
            nr = node_to_rec.get(n)
            if nr is not None:
                new_ids.update(nr.ids)
                cand_members.append(ClusterMember(nr, "extending"))
        for s in best_anchor_members:
            new_ids.update(s.ids)
            cand_members.append(ClusterMember(s, "extending"))

        iso_num = host_iso_count.get(best_host, 0) + 1
        host_iso_count[best_host] = iso_num

        sorted_node_names = sorted(_bare(n) for n in new_nodes)
        iso_row = IsoformRow(
            gene=gene,
            cluster_index=best_host,
            isoform_suffix=iso_num,
            count=len(cand_nodes) + len(best_anchor_members),
            coverage=best_cov,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=sorted_node_names,
            pseudo_tag="",
            label="C-terminal" if best_c_anchored else "N-terminal",
            # provenance for the pass2 fold group: the folded cluster, or a
            # per-node token for a kicked stray so it still stands out.
            source_cluster=(cand["cluster_idx"] if cand["source"] == "cluster"
                            else f"k{rec.node}"),
        )
        alt_isoforms.append(iso_row)

        alt_results.append(ClusterResult(
            members=cand_members,
            id_range=(min(new_ids), max(new_ids)),
            coverage=best_cov,
            module_slots=[],
            isoform_rows=[iso_row],
        ))

        if cand["source"] == "cluster":
            merged_indices.add(cand["cluster_idx"])
            merged_to_host[cand["cluster_idx"]] = best_host
            merged_anchor_exons[cand["cluster_idx"]] = best_anchor_nodes

        if "original_nodes" in cand:
            label = "+".join(sorted(cand["original_nodes"]))
        else:
            label = rec.node
            if cand["source"] == "kicked":
                label += " (kicked)"
        _log("[%s] ALT_SPLICE %s + anchor_exons "
             "from cluster[%d] cov=%.3f iso=%d_%d",
             gene, label, best_host, best_cov, best_host, iso_num)

    return (alt_results, alt_isoforms, merged_indices,
            merged_to_host, merged_anchor_exons)


# ---------------------------------------------------------------------------
# Isoform-row post-processing (replaces former CSV string surgery)
# ---------------------------------------------------------------------------

def _reparent_kept_isoforms(p1_isoforms, merged_to_host, merged_anchor_exons,
                            alt_nodesets, node_to_rec, ref_coords,
                            median_ref_length, host_iso_count, gene):
    """Re-parent a consumed cluster's isoforms onto the host.

    Each isoform (base + module children) is recombined with the host's
    anchor_exons (the constitutive head) under a fresh suffix, so module
    alternatives survive as full isoforms (e.g. 91429_1+91426&&91427 keeps
    91433_1/91433). The single variant whose node-set matches a PASS2 alt
    for that host is the backbone PASS2 already emitted -- skip it so it
    isn't duplicated. Non-consumed isoforms pass through unchanged."""
    if not merged_to_host:
        return list(p1_isoforms)

    def _resolve(name):
        r = node_to_rec.get(name)
        if r is not None:
            return r
        if name.startswith("NODE_"):
            return node_to_rec.get(name.removeprefix("NODE_"))
        return node_to_rec.get(f"NODE_{name}")

    kept = []
    for iso in p1_isoforms:
        if iso.cluster_index not in merged_to_host:
            kept.append(iso)
            continue
        old_base = iso.cluster_index
        new_base = merged_to_host[old_base]
        new_anchor = merged_anchor_exons.get(old_base, set())
        bare_nodes = {_bare(n) for n in iso.nodes} | {_bare(n) for n in new_anchor}
        # The backbone variant PASS2 already emitted for this host.
        if frozenset(bare_nodes) in alt_nodesets.get(new_base, ()):
            continue
        frag_coords = set()
        for nd in iso.nodes:
            r = _resolve(nd)
            if r is not None:
                frag_coords.update(r.seq_data_coords)
        anchor_coords = set()
        for nd in new_anchor:
            r = _resolve(nd)
            if r is not None:
                anchor_coords.update(r.seq_data_coords)
        all_coords = frag_coords | anchor_coords
        combined_cov = (len(all_coords & ref_coords) / median_ref_length
                        if median_ref_length else iso.coverage)
        # Re-classify the terminal label against the merged whole: the p1 label is
        # relative to the source fragment, so once the host anchors are grafted on,
        # content past the labeled terminus makes it an internal cassette (IMX).
        label = iso.label or "N-terminal"
        if frag_coords and anchor_coords:
            if label == "C-terminal" and max(anchor_coords) > max(frag_coords):
                label = "IMX"
            elif label == "N-terminal" and min(anchor_coords) < min(frag_coords):
                label = "IMX"
        n_iso = host_iso_count.get(new_base, 0) + 1
        host_iso_count[new_base] = n_iso
        _log("    MODULE-RECOVER %s host=%s label=%s nodes=%s",
             gene, new_base, label, ";".join(sorted(bare_nodes)))
        kept.append(IsoformRow(
            gene=gene,
            cluster_index=new_base,
            isoform_suffix=n_iso,
            count=len(bare_nodes),
            coverage=combined_cov,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=sorted(bare_nodes),
            pseudo_tag="",
            label=label,
            source_cluster=old_base,
        ))
    return kept


def _reparent_alt_isoforms(alt_isoforms, merged_to_host, merged_anchor_exons,
                            node_to_rec, ref_coords, median_ref_length,
                            host_iso_count, gene):
    """Re-parent alt isoforms whose host cluster was itself consumed.

    When an alt-splice row was emitted with ``cluster_index`` equal to a
    host that was later consumed by another alt-splice merge, the row
    needs to be re-parented to the new host and recombined with the
    new host's anchor_exons.  Rebuilds the IsoformRow with combined node
    set, refreshed coverage, and a fresh suffix under the new host.
    """
    if not merged_to_host:
        return list(alt_isoforms)

    # node_to_rec keys may or may not carry a NODE_ prefix: iso.nodes are bare,
    # new_anchor keeps the original ClusterRec.node form. Resolve each name by
    # trying both forms to tolerate either convention.
    def _resolve(name):
        r = node_to_rec.get(name)
        if r is not None:
            return r
        if name.startswith("NODE_"):
            return node_to_rec.get(name.removeprefix("NODE_"))
        return node_to_rec.get(f"NODE_{name}")

    fixed = []
    for iso in alt_isoforms:
        if iso.cluster_index not in merged_to_host:
            fixed.append(iso)
            continue

        old_base = iso.cluster_index
        new_base = merged_to_host[old_base]
        new_anchor = merged_anchor_exons.get(old_base, set())

        if not new_anchor:
            fixed.append(iso)
            continue

        # Union of bare node names for the new IsoformRow.
        bare_nodes = {_bare(n) for n in iso.nodes} | {_bare(n) for n in new_anchor}

        all_coords = set()
        for nd in iso.nodes:
            r = _resolve(nd)
            if r is not None:
                all_coords.update(r.seq_data_coords)
        for nd in new_anchor:
            r = _resolve(nd)
            if r is not None:
                all_coords.update(r.seq_data_coords)
        combined_cov = (
            len(all_coords & ref_coords) / median_ref_length
            if median_ref_length else 0.0
        )

        n_iso = host_iso_count.get(new_base, 0) + 1
        host_iso_count[new_base] = n_iso

        fixed.append(IsoformRow(
            gene=gene,
            cluster_index=new_base,
            isoform_suffix=n_iso,
            count=len(bare_nodes),
            coverage=combined_cov,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=sorted(bare_nodes),
            pseudo_tag="",
            label="N-terminal",
            source_cluster=iso.source_cluster,
        ))
    return fixed


def _label_base_isoforms(isoforms):
    """Label each cluster's base row (suffix=None) BASE when it has
    alternatives, mirroring Pass 1's labeling."""
    by_cluster = {}
    for iso in isoforms:
        by_cluster.setdefault(iso.cluster_index, []).append(iso)
    for rows in by_cluster.values():
        if len(rows) <= 1:
            continue
        for row in rows:
            if row.isoform_suffix is None:
                row.label = "BASE"
                break


def _iso_genomic_key(iso, node_to_rec):
    """Genomic-order sort key for isoform suffix numbering.

    An isoform's sorted genomic coords: siblings share their common exons (which
    tie) and differ at the distinguishing exon (which breaks the tie), so
    sorting by this key numbers isoforms in genomic order. Node ids -- which
    increase along a scaffold -- are a fallback for any record that carries no
    genomic coord, and also break ties.
    """
    def _resolve(name):
        r = node_to_rec.get(name)
        if r is not None:
            return r
        if name.startswith("NODE_"):
            return node_to_rec.get(name.removeprefix("NODE_"))
        return node_to_rec.get(f"NODE_{name}")

    gpos, ids = [], []
    for nd in iso.nodes:
        # nd may be one node or an ``&&``-merged slot; resolve the whole slot
        # first, else its parts.
        rec = _resolve(nd)
        recs = [rec] if rec is not None else [_resolve(p) for p in nd.split("&&")]
        for r in recs:
            if r is not None and r.genomic_start is not None:
                gpos.append(r.genomic_start)
        for part in nd.split("&&"):
            num = part.removeprefix("NODE_").split("_", 1)[0]
            if num.isdigit():
                ids.append(int(num))
    return (sorted(gpos), sorted(ids))


def _iso_prox_key(iso, base_anchor, node_to_rec):
    """Sort key ordering isoforms by proximity to the base row.

    ``base_anchor`` is the base isoform's 5'-most genomic coord; the alternative
    whose anchor is nearest it becomes ``_1``, the next ``_2`` ... . Falls back
    to absolute genomic order (the raw key) when the base or this isoform has no
    genomic coordinate, so the result stays deterministic. ``gpos``/``ids`` are
    the tiebreak when two alternatives are equidistant from the base.
    """
    gpos, ids = _iso_genomic_key(iso, node_to_rec)
    anchor = gpos[0] if gpos else None
    if base_anchor is not None and anchor is not None:
        return (0, abs(anchor - base_anchor), gpos, ids)
    return (1, 0, gpos, ids)


def _renumber_isoforms(isoforms, node_to_rec):
    """Sort isoform rows under their base row and renumber sequentially.

    Mutates each ``IsoformRow.cluster_index`` so base indices are dense integers
    in row order, then reassigns each cluster's isoform suffixes by proximity to
    the base row (the exon nearest the base becomes ``_1``, the next ``_2`` ...)
    -- the Pass-2 counter handed suffixes out in processing order, not by
    position. Returns the list (sorted, mutated in place).
    """
    isoforms.sort(key=lambda r: (
        r.cluster_index,
        r.isoform_suffix if r.isoform_suffix is not None else -1,
    ))
    old_to_new = {}
    next_new = 0
    for iso in isoforms:
        if iso.cluster_index not in old_to_new:
            old_to_new[iso.cluster_index] = next_new
            next_new += 1
        iso.cluster_index = old_to_new[iso.cluster_index]

    by_cluster = defaultdict(list)
    for iso in isoforms:
        by_cluster[iso.cluster_index].append(iso)
    for rows in by_cluster.values():
        base = next((r for r in rows if r.isoform_suffix is None), None)
        base_key = _iso_genomic_key(base, node_to_rec) if base is not None else ([], [])
        base_anchor = base_key[0][0] if base_key[0] else None
        alts = sorted(
            (r for r in rows if r.isoform_suffix is not None),
            key=lambda r: _iso_prox_key(r, base_anchor, node_to_rec),
        )
        for new_suffix, r in enumerate(alts, start=1):
            r.isoform_suffix = new_suffix
    # Reorder rows to match the genomic suffixes just assigned; the sort above
    # only relabelled, leaving the list (and thus the CSV row order) in the old
    # Pass-2 order. Base rows (suffix None -> -1) sort first within each cluster.
    isoforms.sort(key=lambda r: (
        r.cluster_index,
        r.isoform_suffix if r.isoform_suffix is not None else -1,
    ))
    return isoforms


def _assign_pass2_groups(isoforms):
    """Number the Pass-2 folds within each final cluster.

    Isoforms folded in during Pass 2 carry ``source_cluster`` (the copy they
    came from); a cluster's own rows carry None. Within each cluster, assign a
    small group index (0, 1, ...) per distinct source so folds from the same
    copy share a number and different copies differ. Clusters with no folds are
    left blank -- the group only appears where something was added.

    Each fold copy also gets a ``group_primary`` flag on its anchor row -- the
    lowest-suffix row emitted for that source, which was the consumed cluster's
    own base -- so a folded copy has an identifiable primary the way the host
    cluster's BASE row does (it would otherwise be an anonymous numbered
    variant among its siblings)."""
    by_cluster = {}
    for iso in isoforms:
        by_cluster.setdefault(iso.cluster_index, []).append(iso)
    for rows in by_cluster.values():
        sources = []
        for iso in rows:
            if iso.source_cluster is not None and iso.source_cluster not in sources:
                sources.append(iso.source_cluster)
        if not sources:
            continue
        order = {s: i for i, s in enumerate(sorted(sources, key=str))}
        by_source = {}
        for iso in rows:
            if iso.source_cluster is not None:
                iso.pass2_group = order[iso.source_cluster]
                by_source.setdefault(iso.source_cluster, []).append(iso)
        for group_rows in by_source.values():
            anchor = min(
                group_rows,
                key=lambda r: (r.isoform_suffix
                               if r.isoform_suffix is not None else -1),
            )
            anchor.group_primary = True
    return isoforms


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def cluster_ids(
    gene,
    ids,
    max_id_distance,
    max_gap,
    ref_coords,
    median_ref_length,
    output_csv=False,
    **kwargs,
):
    """Two-pass clustering with alt-splice detection.

    All keyword arguments (``req_seq_coverage``, ``forced_pairs``,
    ``max_candidate_overlap``, ``min_new_fraction``, ``min_new_coverage``,
    ``fragment_ratio``, ``wall_positions``) are forwarded to
    ``_cluster_ids_pass1``, which owns their defaults.

    Returns ``(cluster_results, kicks, csv_data)`` consistent with the
    Pass 1 signature.  ``cluster_results`` includes both Pass 1 clusters
    that survived (i.e., were not consumed by a Pass 2 merge) and the
    new alt-splice clusters appended.
    """
    global _dbg_fh
    _dbg_fh = _open_log(gene)
    ref_coords_set = (frozenset(ref_coords)
                      if not isinstance(ref_coords, frozenset)
                      else ref_coords)

    _log("[%s] records=%d", gene, len(ids))

    # ---- Pass 1 ----
    p1_results, p1_kicks, _ = _cluster_ids_pass1(
        gene, ids, max_id_distance, max_gap, ref_coords,
        median_ref_length, output_csv=False, **kwargs)

    _log("[%s] PASS1 clusters=%d kicks=%d",
         gene, len(p1_results), len(p1_kicks))

    # ---- Pass 2 ----
    node_to_rec = {r.node: r for r in ids}

    (alt_results, alt_isoforms, merged_indices,
     merged_to_host, merged_anchor_exons) = _pass2(
        p1_results, p1_kicks, node_to_rec, ref_coords_set,
        median_ref_length, max_id_distance, gene,
        wall_positions=kwargs.get("wall_positions"))

    # ---- Merge Pass 1 + Pass 2 results ----
    if merged_indices:
        kept_results = [c for i, c in enumerate(p1_results)
                        if i not in merged_indices]
    else:
        kept_results = list(p1_results)

    all_results = kept_results + alt_results

    # Collect Pass 1 isoform rows from kept results, then re-parent
    # rows that belong to consumed clusters.
    p1_isoforms = []
    for cr in p1_results:
        p1_isoforms.extend(cr.isoform_rows)

    # Seed suffix counts from rows that keep their cluster (non-merged P1)
    # plus the PASS2 alts, so re-parented module variants get collision-
    # free suffixes. Index the alts' node-sets per host so the re-parent
    # can skip the backbone variant PASS2 already emitted.
    host_iso_count = _seed_iso_counts(
        [iso for iso in p1_isoforms if iso.cluster_index not in merged_to_host]
        + alt_isoforms)
    alt_nodesets = defaultdict(set)
    for alt in alt_isoforms:
        alt_nodesets[alt.cluster_index].add(
            frozenset(_bare(n) for n in alt.nodes))

    kept_isoforms = _reparent_kept_isoforms(
        p1_isoforms, merged_to_host, merged_anchor_exons, alt_nodesets,
        node_to_rec, ref_coords_set, median_ref_length, host_iso_count, gene)

    # If alt-splice host itself was consumed, the alt rows need
    # re-parenting and recombining with the new host's anchor_exons.
    final_alt_isoforms = _reparent_alt_isoforms(
        alt_isoforms, merged_to_host, merged_anchor_exons,
        node_to_rec, ref_coords_set, median_ref_length,
        host_iso_count, gene,
    )

    all_isoforms = kept_isoforms + final_alt_isoforms
    _label_base_isoforms(all_isoforms)
    _renumber_isoforms(all_isoforms, node_to_rec)
    _assign_pass2_groups(all_isoforms)

    _log("[%s] PASS2 alt_splice=%d merged_out=%d",
         gene, len(alt_results), len(merged_indices))
    _log("[%s] FINAL clusters=%d kicks=%d",
         gene, len(all_results), len(p1_kicks))

    if _dbg_fh is not None:
        _dbg_fh.close()
        _dbg_fh = None

    if output_csv:
        csv_data = [iso.to_csv() for iso in all_isoforms]
        return all_results, p1_kicks, csv_data
    return all_results, p1_kicks, None
