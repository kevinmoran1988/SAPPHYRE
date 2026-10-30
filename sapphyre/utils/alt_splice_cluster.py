"""Two-pass alt-splice clustering.

Pass 1 (``directional_cluster._cluster_ids_pass1``) returns ``ClusterResult``
objects with members tagged by role ("extending" / "module").

Pass 2 reads the roles: the module is the largest "extending" member reaching
``large_thresh``; anchor exons are the other "extending" members with <0.70
overlap against it; "module"-role members are alternatives, not tiling.

CSV emission operates on ``IsoformRow`` objects throughout.
"""

from __future__ import annotations

import bisect
from collections import defaultdict, namedtuple

from .read_through import read_through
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
_host_debug = False  # per-host rejection lines (-ddd)
# record -> (columns, ungapped nt, (scaffold, start, end, strand)) and the genome, for the
# read-through check at a kept-share refusal; None: no check
_READ_THROUGH = None

# Per-cluster info, computed once and reused. ``strand_coords`` maps strand ->
# union of member data columns (precomputed for the host N-anchor filter).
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


def set_read_through_context(records, genome):
    """Records and genome of the gene about to be clustered (None, None: no read-through check)."""
    global _READ_THROUGH
    _READ_THROUGH = (records, genome) if records is not None else None


def _read_through_cut(cand, kept, mode, acceptor_min=None):
    """(candidate columns, kept columns) that are intron read-through at the join; None without.
    acceptor_min: acceptor score floor (None: read_through's own)."""
    if _READ_THROUGH is None:
        return None
    ctx, genome = _READ_THROUGH
    recs = [r for r in cand["recs"] if r.node in ctx and r.seq_data_coords]
    ks = [s for s in kept if s.node in ctx and s.seq_data_coords]
    if not recs or not ks:
        return None
    if mode == "N":
        a, b = max(recs, key=lambda r: r.max_data_col), min(ks, key=lambda s: s.min_data_col)
        rt = read_through(ctx[a.node], ctx[b.node], genome, *(() if acceptor_min is None else (acceptor_min,)))
        return rt and (rt[0], rt[1])
    a, b = max(ks, key=lambda s: s.max_data_col), min(recs, key=lambda r: r.min_data_col)
    rt = read_through(ctx[a.node], ctx[b.node], genome, *(() if acceptor_min is None else (acceptor_min,)))
    return rt and (rt[1], rt[0])


def enable_alt_splice_debug(level=2):
    """Buffer this process's alt-splice debug lines from debug level 2 (drained per gene
    with take_alt_splice_log), per-host rejections from level 3. Set inside each resolve
    worker, so no other stage or taxon writes them."""
    global _alt_splice_debug, _host_debug
    _alt_splice_debug, _host_debug = level >= 2, level >= 3


_dbg_lines = None
_dbg_taken = []


def take_alt_splice_log():
    """Return the buffered alt-splice debug lines and clear the buffer."""
    lines = list(_dbg_taken)
    _dbg_taken.clear()
    return lines


def _log(fmt, *args):
    """Write a debug line to the alt-splice log, if open. Lazy ``%`` formatting:
    the substitution is skipped when logging is off."""
    if _dbg_lines is not None:
        _dbg_lines.append(fmt % args if args else fmt)


def _log_host(fmt, *args):
    """A host-rejection line: one per candidate and host, most of the log, so only at -ddd."""
    if _host_debug:
        _log(fmt, *args)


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


# Splice-junction slop (aligner smear past a boundary) that still counts an
# anchor as an acceptor, not a re-coverer: max(absolute floor, fraction of its
# columns). A complete copy re-covers far more and is still excluded.
_ANCHOR_SEAM_TOL = 5
_ANCHOR_SEAM_FRAC = 0.30


def _seam_tol(anchor):
    """Max anchor/candidate column overlap still treated as junction slop."""
    return max(_ANCHOR_SEAM_TOL, int(_ANCHOR_SEAM_FRAC * len(anchor.seq_data_coords)))


def _frontier_ids(frontier, di, strand, info):
    """Growing same-strand node-ID frontier for host ``di``: seeded from its
    same-strand member ids, extended by _pass2 as modules fold in. Keyed by
    strand so a reverse-strand walk can't bridge a forward one."""
    key = (di, strand)
    ids = frontier.get(key)
    if ids is None:
        ids = {i for r in info[di].members
               if r.strand == strand for i in r.ids}
        frontier[key] = ids
    return ids


def _within_flank_bracket(ci, module_strand, cand_gpos, cand_lo_v, cand_hi, di):
    """Internal-bracketing monotonicity: when host anchors flank the candidate's
    MSA band on both sides, its gpos must lie between theirs (catching a
    paralogous fragment elsewhere). True if bracketed or not flanked both sides."""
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
            _log_host("    host[%d] SKIP internal monotonicity "
                 "(cand gpos %d outside flank bracket %d-%d, MSA %d-%d)",
                 di, cand_gpos, lo_g, hi_g, cand_lo_v, cand_hi)
            return False
    return True


def _progression_ok(anchor_mems, cand_coords, cand_gpos, module_strand, di):
    """Per-anchor column progression: each acceptor exon's columns must lie on
    the strand-correct side of the candidate's window given its gpos. False (and
    logs) if any anchor has >=50% of its columns on the wrong side."""
    cand_min_col = min(cand_coords)
    cand_max_col = max(cand_coords)
    for s in anchor_mems:
        if not s.seq_data_coords or s.genomic_start is None:
            continue
        if module_strand == "-":
            downstream = s.genomic_start < cand_gpos
        else:
            downstream = s.genomic_start > cand_gpos
        # Short-circuit on cached extents: an anchor usually falls fully in
        # or out of the candidate's window, so a min/max compare suffices.
        s_min = s.min_data_col
        s_max = s.max_data_col
        s_total = len(s.seq_data_coords)
        # A straddling anchor reaching >seam_tol past the candidate's edge is a
        # genuine terminal exon the candidate over-extends into (splitpoint trim
        # cuts the overlap downstream); the over-extension is not "wrong side".
        if downstream:
            if s_min > cand_max_col:
                violating = 0
            elif s_max <= cand_max_col:
                violating = s_total
            else:
                past = sum(1 for c in s.seq_data_coords if c > cand_max_col)
                violating = 0 if past > _seam_tol(s) else s_total - past
        else:
            if s_max < cand_min_col:
                violating = 0
            elif s_min >= cand_min_col:
                violating = s_total
            else:
                past = sum(1 for c in s.seq_data_coords if c < cand_min_col)
                violating = 0 if past > _seam_tol(s) else s_total - past
        if violating / s_total >= 0.50:
            _log_host("    host[%d] SKIP anchor exon %s failed progression "
                 "(%.1f%% violating)",
                 di, s.node, 100 * violating / s_total)
            return False
    return True


def _direction_ok(anchor_mems, cand_gpos, module_strand, c_anchored, di):
    """Aggregate genomic direction: the average anchor gpos must sit on the
    strand-correct side of the candidate (N-anchored anchors lie C-terminal;
    C-anchored flips it). True when cand_gpos is unknown or no anchor has gpos."""
    if cand_gpos is None:
        return True
    anchor_gpos = [s.genomic_start for s in anchor_mems
                   if s.genomic_start is not None]
    if not anchor_gpos:
        return True
    avg_anchor_gpos = sum(anchor_gpos) / len(anchor_gpos)
    if not c_anchored:
        bad = (avg_anchor_gpos > cand_gpos if module_strand == "-"
               else avg_anchor_gpos < cand_gpos)
    else:
        bad = (avg_anchor_gpos < cand_gpos if module_strand == "-"
               else avg_anchor_gpos > cand_gpos)
    if bad:
        _log_host("    host[%d] SKIP genomic direction "
             "(%s strand, c_anchored=%s, avg_anchor=%.0f, cand=%.0f)",
             di, module_strand, c_anchored, avg_anchor_gpos, cand_gpos)
        return False
    return True


def _id_distance(cand_lo, cand_hi, cand_ids, bounds, ids):
    """Minimum node-ID distance, skipping the pairwise scan when the two id
    ranges do not overlap -- then the gap between them is the answer. Most
    hosts sit elsewhere in the assembly, so most comparisons are disjoint.
    """
    if bounds is None:
        return float("inf")
    lo, hi = bounds
    if cand_hi < lo:
        return lo - cand_hi
    if hi < cand_lo:
        return cand_lo - hi
    return get_min_distance(cand_ids, ids)


def _build_host_index(info, median_ref_length, large_thresh):
    """Per-cluster sets derived from info, which is fixed for the gene.

    The candidate loop rebuilt each of these on every call, so a gene with
    tens of thousands of candidates paid for them that many times over.
    """
    return (
        [({id(s) for s in ci.anchor_exons} if ci is not None else None)
         for ci in info],
        [({s.strand for s in ci.anchor_exons} if ci is not None else frozenset())
         for ci in info],
        [({m.parent for m in ci.members} if ci is not None else frozenset())
         for ci in info],
        [({m.strand for m in ci.members} if ci is not None else frozenset())
         for ci in info],
        [(_is_body_array(ci, median_ref_length, large_thresh)
          if ci is not None else False) for ci in info],
        [((min(ci.ids), max(ci.ids)) if ci is not None and ci.ids else None)
         for ci in info],
    )


def _find_best_host(cand_rec, cand_ids, cand_cov, module_strand,
                     hosts, info, ref_coords, median_ref_length,
                     max_id_distance, cand_parents, wall_positions=None,
                     is_kicked=False, cand_cluster_idx=None,
                     cand_multiexon=False, apply_mono_gate=True,
                     frontier=None, host_index=None):
    """Find the closest same-strand host for a candidate. is_kicked restricts to
    the nearest eligible host; cand_cluster_idx is excluded from the contiguity
    guard; cand_multiexon enables the C-terminal alternative path."""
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
    # Built once per gene by the caller; only a direct call rebuilds them.
    if host_index is None:
        host_index = _build_host_index(info, median_ref_length, large_thresh)
    (acceptor_ids, host_strands, host_parents,
     _member_strands, body_arrays, host_bounds) = host_index
    cand_lo_id = min(cand_ids) if cand_ids else 0
    cand_hi_id = max(cand_ids) if cand_ids else 0

    for di in hosts:
        ci = info[di]

        if module_strand not in host_strands[di]:
            continue

        dist = _id_distance(cand_lo_id, cand_hi_id, cand_ids,
                            host_bounds[di], ci.ids)
        if dist > max_id_distance:
            # Tandem-array tail: intervening siblings inflate the node-ID gap,
            # hiding a far member behind the cutoff. Only complete-gene module
            # hosts (not body arrays) qualify.
            if not (ci.is_module and ci.anchor_exons and not body_arrays[di]):
                continue
            # ...and only if the frontier (host core + modules folded in so far)
            # bridges the gap: candidates walk nearest-first, so a real array
            # advances it step by step while a lone far fragment can't.
            if frontier is not None:
                fdist = get_min_distance(
                    cand_ids, _frontier_ids(frontier, di, module_strand, info))
                if fdist > max_id_distance:
                    _log_host("    host[%d] SKIP frontier gap "
                         "(base_dist=%d, frontier_dist=%d > %d)",
                         di, dist, fdist, max_id_distance)
                    continue

        if not (cand_parents & host_parents[di]):
            continue

        # MSA-overlap tested against the full span; N-anchoring (below) against
        # only the anchor exons taken, so a body member can't widen the span.
        c_anchored = False
        host_strand_coords = ci.strand_coords.get(module_strand, set())
        if host_strand_coords and cand_coords:
            d_lo = min(host_strand_coords)
            d_hi = max(host_strand_coords)
            cand_lo_v = min(cand_coords)
            cand_hi = max(cand_coords)
            msa_gap = max(d_lo - cand_hi, cand_lo_v - d_hi, 0)
            if msa_gap > 0:
                _log_host("    host[%d] SKIP MSA-disjoint "
                     "(cand MSA %d-%d, host MSA %d-%d, gap=%d)",
                     di, cand_lo_v, cand_hi, d_lo, d_hi, msa_gap)
                continue
            # Internal-bracketing monotonicity (terminal candidates exempt).
            if apply_mono_gate and cand_gpos is not None:
                if not _within_flank_bracket(
                        ci, module_strand, cand_gpos, cand_lo_v, cand_hi, di):
                    continue
            # Anchoring span = anchor exons the cand would take (<50% overlap,
            # monotonicity-consistent); full span as fallback if none.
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
                # C-terminal alternative: a multi-exon module reaching the full
                # C-terminus past >=2 non-overlapping N-terminal anchors.
                d_span = d_hi - d_lo
                c_ok = (cand_multiexon and len(anchor_exons) >= 2
                        and d_span > 0
                        and cand_lo_v >= a_hi
                        and (d_hi - cand_hi) <= 0.05 * d_span)
                if not (n_ok or c_ok):
                    _log_host("    host[%d] SKIP not anchored "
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
                _log_host("    host[%d] SKIP module_overlap=%.3f < 0.50",
                     di, ov / max(1, denom))
                continue

        same_strand = [s for s in ci.anchor_exons if s.strand == module_strand]
        # An acceptor supplies columns the candidate lacks. Keep it on junction
        # slop (small overlap) OR when it still adds real coverage past the
        # overlap -- the candidate may over-extend into a genuine exon, which
        # splitpoint trim cuts downstream. Only re-coverers (high overlap, no
        # gain) are rejected.
        anchor_mems = [
            s for s in same_strand
            if len(s.seq_data_coords & cand_coords) <= _seam_tol(s)
            or len(s.seq_data_coords - cand_coords) > _seam_tol(s)
        ]
        if not anchor_mems:
            # Log each anchor's overlap vs its slop threshold: distinguishes a
            # too-strict seam (small overlap) from a real complete-copy overlap.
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
            _log_host("    host[%d] SKIP no acceptor exons "
                 "(cand cols %d-%d; anchors: %s)",
                 di, min(cand_coords), max(cand_coords), detail)
            continue

        # Paralog: most anchor_exons get filtered, only a tail/head escapes.
        if len(anchor_mems) / len(ci.anchor_exons) < 0.20:
            _log_host("    host[%d] SKIP paralog signature "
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
                    _log_host("    host[%d] SKIP wall enforcement", di)
                    continue

        pre_mono = len(anchor_mems)
        anchor_mems = _check_monotonicity(cand_rec, anchor_mems, module_strand)
        if not anchor_mems:
            _log_host("    host[%d] SKIP monotonicity (%d -> 0)", di, pre_mono)
            continue

        if not _progression_ok(anchor_mems, cand_coords, cand_gpos,
                               module_strand, di):
            continue

        anchor_coords = set().union(*(s.seq_data_coords for s in anchor_mems))

        if not _direction_ok(anchor_mems, cand_gpos, module_strand,
                             c_anchored, di):
            continue

        ms_ov = len(cand_coords & anchor_coords)
        if ms_ov / max(1, min(len(cand_coords), len(anchor_coords))) >= 0.50:
            _log_host("    host[%d] SKIP module/anchor exon overlap=%.3f >= 0.50",
                 di, ms_ov / max(1, min(len(cand_coords), len(anchor_coords))))
            continue

        combined_cov = (
            len((cand_coords | anchor_coords) & ref_coords)
            / median_ref_length)
        if combined_cov <= cand_cov:
            _log_host("    host[%d] SKIP no coverage improvement "
                 "(combined=%.3f <= cand=%.3f)", di, combined_cov, cand_cov)
            continue
        # Merged coverage must be >= 70% of the host's original.
        if combined_cov < ci.coverage * 0.70:
            _log_host("    host[%d] SKIP substitute weaker than host "
                 "(combined=%.3f < host=%.3f * 0.70)",
                 di, combined_cov, ci.coverage)
            continue

        # Contiguity guard: reject reaching the host across a whole gene copy --
        # another cluster's body-sized member in the gap overlapping anchor >=50%
        # (monotonicity checks order, not contiguity).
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
                    # Another host's acceptor exons block regardless of size --
                    # reaching past a nearer tail to a farther one.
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
                    _log_host("    host[%d] SKIP crosses intervening complete "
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

# Below this MSA-col gap, an anchor exon abuts the body and reads as a split-
# alignment continuation (one block in two records), not a distinct exon.
_MIN_ANCHOR_MSA_GAP = 15

# Exemption to the above: if body+fragment reaches within this fraction of both
# reference termini, the fragment is the terminal exon that completes the copy
# -- keep it an anchor (so the copy is a host) rather than a body-fragment.
_COMPLETE_TERMINAL_FRAC = 0.10
# Coverage a 1- or 2-member anchored cluster needs to act as an alt-splice
# host. Clusters with >=3 members are admitted on count regardless.
_HOST_MIN_COVERAGE = 0.40


def _ref_end_cuts(ref_coords):
    """Columns opening the first and last _COMPLETE_TERMINAL_FRAC of reference columns, by rank."""
    cols = sorted(ref_coords)
    k = int(_COMPLETE_TERMINAL_FRAC * (len(cols) - 1))
    return cols[k], cols[len(cols) - 1 - k]


def _msa_range_gap(rec_a, rec_b):
    """MSA-col gap between two records' span ranges: the integer gap (0 if
    abutting) when disjoint, or None when they overlap (shared MSA territory =
    a real anchor, not a clean split). Body-fragment detection needs disjoint
    spans."""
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
    # Reference termini zones, for the completes-the-gene exemption below.
    lo_cut, hi_cut = _ref_end_cuts(ref_coords) if ref_coords else (None, None)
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
                        # ...unless body+fragment spans both termini: then it's
                        # the terminal exon completing the copy -> anchor (host).
                        union = largest.seq_data_coords | r.seq_data_coords
                        completes = (lo_cut is not None
                                     and min(union) <= lo_cut
                                     and max(union) >= hi_cut)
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

    # Host eligibility: has anchor_exons AND (>=3 members OR cov >= floor).
    # The two arms are complementary: anchors are a subset of members, so a
    # cluster with >=3 anchors is admitted on count alone -- which is what lets
    # an MXE array in, where alternatives stack on the same columns and drive
    # coverage down. The coverage arm therefore only ever decides 1- and
    # 2-member clusters, so the floor is safe to set for that case alone.
    hosts = [ci for ci in range(len(cluster_results))
              if info[ci] is not None
              and info[ci].anchor_exons
              and (len(info[ci].members) >= 3
                   or cluster_results[ci].coverage >= _HOST_MIN_COVERAGE)]

    # Why an anchored cluster missed the gate. Without this the failing arm has
    # to be inferred from coverage printed elsewhere, which is a different
    # quantity and straddles the threshold.
    for ci in range(len(cluster_results)):
        if info[ci] is None or not info[ci].anchor_exons or ci in hosts:
            continue
        _log("  cluster[%d] NOT a host: members=%d (<3) cov=%.4f (<%.2f) "
             "anchors=%d", ci, len(info[ci].members),
             cluster_results[ci].coverage, _HOST_MIN_COVERAGE,
             len(info[ci].anchor_exons))

    _log("[%s] PASS2 hosts=%d", gene, len(hosts))

    candidates = _build_candidates(
        cluster_results, info, p1_kicks, node_to_rec,
        ref_coords, median_ref_length, large_thresh)

    # Frontier walk for tandem arrays: per-(host, strand) node-ID set, extended
    # as modules fold in. Sorting candidates nearest-host-first (same-parent
    # only) lets a far array member bridge through its accepted neighbors while
    # a lone far fragment stays rejected.
    frontier = {}

    # info is fixed for the gene, so every per-cluster set the candidate loop
    # needs is built once here and shared by the sort key and _find_best_host.
    host_index = _build_host_index(info, median_ref_length, large_thresh)
    _host_parent_sets = host_index[2]
    host_parents = [(di, _host_parent_sets[di]) for di in hosts]

    host_bounds = host_index[5]

    def _nearest_host_dist(cand):
        parents = cand["parents"]
        ids = cand["ids"]
        lo = min(ids) if ids else 0
        hi = max(ids) if ids else 0
        best = float("inf")
        for di, di_parents in host_parents:
            if not (parents & di_parents):
                continue
            d = _id_distance(lo, hi, ids, host_bounds[di], info[di].ids)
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
            cand_ids_lo = min(cand_ids_set) if cand_ids_set else 0
            cand_ids_hi = max(cand_ids_set) if cand_ids_set else 0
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
                if not (cand_parents & host_index[2][ci_other]):
                    continue
                if cand_strand not in host_index[3][ci_other]:
                    continue
                d = _id_distance(cand_ids_lo, cand_ids_hi, cand_ids_set,
                                 host_bounds[ci_other], c_other.ids)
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
                host_index=host_index,
            )
        )

        # Audit: re-run without the internal-monotonicity gate; flag (MONO-KICK)
        # when that gate alone changes the outcome.
        if _dbg_lines is not None:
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
                host_index=host_index,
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
        # bridge through it. Every acceptance counts, near ones included.
        _frontier_ids(frontier, best_host, rec.strand, info).update(cand["ids"])

        cand_nodes = cand.get("original_nodes", {rec.node})
        new_nodes = cand_nodes | best_anchor_nodes
        cand_members = []
        for n in cand_nodes:
            nr = node_to_rec.get(n)
            if nr is not None:
                cand_members.append(ClusterMember(nr, "extending"))
        for s in best_anchor_members:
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
# Pass 2, terminal-only: one cut rule for alternative starts and ends
# ---------------------------------------------------------------------------

# Share of host columns a swap keeping a single host exon must leave in place
# (a copy can't borrow only its neighbour's terminal exon).
_TERM_MIN_KEPT_SHARE = 0.20
# Reciprocal column overlap between the candidate and the run it replaces.
_TERM_MIN_FIT = 0.50
# Merged coverage floor relative to the host's own coverage.
_TERM_MIN_HOST_RATIO = 0.70
_TERM_ARRAY_MIN_COV = 0.50   # merge's --cluster-min-coverage default
# Acceptor score a truncated swap's read-through needs (the donor's floor): a looser one finds a split in exon.
_SWAP_ACCEPTOR_MIN = 4.0
# Share of a host's other alternatives that must keep an exon for a truncated swap to keep it (constitutive).
_TERM_KEEP_VOTE = 0.50

# Max genomic distance (bp) of an attachment from its host or the alternatives already attached,
# where another gene's exon lies between them.
_TERM_MAX_LINK_BP = 50000
# Across an empty gap the attachment may go further, but stays this close to the host's own exons.
_TERM_MAX_HOST_BP = 500000
# An established array (this many alternatives attached) earns momentum: a link may
# reach this many times its median step between alternatives.
_TERM_MOMENTUM_MIN = 5
_TERM_MOMENTUM_FACTOR = 8

Chain = namedtuple("Chain", "members ids coverage")


def _link_allowed(link, allowed, near, far, host_gap, strand_walls):
    """A link past the bp limit passes only with no other gene's exon between its ends
    and within _TERM_MAX_HOST_BP of the host's own exons."""
    return link <= allowed or (host_gap <= _TERM_MAX_HOST_BP
                               and not _has_wall_between(strand_walls, near, far))


# Pieces this close in the genome (bp) and alignment (cols) are one exon, not two.
_EXON_SPLIT_BP = 20


def _same_exon(up, down, strand):
    """True if records up and down (in MSA order) are contiguous pieces of one exon."""
    if up.genomic_start is None or down.genomic_start is None:
        return False
    col_gap = down.min_data_col - up.max_data_col
    if col_gap >= _MIN_ANCHOR_MSA_GAP:
        return False
    # Genomic end estimated from the start and three bases per residue.
    if strand == "-":
        gap = up.genomic_start - (down.genomic_start + 3 * len(down.seq_data_coords))
    else:
        gap = down.genomic_start - (up.genomic_start + 3 * len(up.seq_data_coords))
    # Columns both records claim are read-through past a splice site: add them back.
    gap += 3 * max(0, -col_gap)
    return gap <= _EXON_SPLIT_BP


def _exon_groups(slots, strand):
    """Host records grouped into exons: MSA-ordered runs of contiguous pieces."""
    groups = []
    for r in sorted(slots, key=lambda r: (r.min_data_col, r.max_data_col)):
        if groups and _same_exon(groups[-1][-1], r, strand):
            groups[-1].append(r)
        else:
            groups.append([r])
    return groups


def _build_chains(cluster_results):
    """Extending members (with data) of each Pass 1 cluster, or None."""
    chains = []
    for cr in cluster_results:
        recs = [m.rec for m in cr.members
                if m.role == "extending" and m.rec.seq_data_coords]
        if not recs:
            chains.append(None)
            continue
        ids = set()
        for r in recs:
            ids.update(r.ids)
        chains.append(Chain(recs, ids, cr.coverage))
    return chains


def _gpos_index(chains, kicked=()):
    """(parent, strand) -> (sorted gpos, [(gpos, cluster, rec)]) of cluster members and
    kicked records (cluster -1)."""
    rows = defaultdict(list)
    for cj, ch in enumerate(chains):
        if ch is None:
            continue
        for r in ch.members:
            if r.genomic_start is not None:
                rows[(r.parent, r.strand)].append((r.genomic_start, cj, r))
    for r in kicked:
        if r.genomic_start is not None:
            rows[(r.parent, r.strand)].append((r.genomic_start, -1, r))
    out = {}
    for key, v in rows.items():
        v.sort(key=lambda t: t[0])
        out[key] = ([t[0] for t in v], v)
    return out


def _cols_past(s, cut, mode):
    """Columns of slot s past the cut, on the host's side of it."""
    if mode == "N":
        if s.min_data_col > cut:
            return len(s.seq_data_coords)
        if s.max_data_col <= cut:
            return 0
        return sum(1 for c in s.seq_data_coords if c > cut)
    if s.max_data_col < cut:
        return len(s.seq_data_coords)
    if s.min_data_col >= cut:
        return 0
    return sum(1 for c in s.seq_data_coords if c < cut)


def _term_eval(cand, slots, host_cov, di, mode, ref_coords, median_ref_length,
               strand_walls, gpos_idx, array_span=None, iso_recs=(), c_end=None,
               swap_keeps=None, force_swap=frozenset()):
    """Test one host in one mode: (True, (gap, cov, kept, replaced, cut)) or (False, reason).
    iso_recs: records of the host's alternative rows. swap_keeps (a set) collects host exons kept against a
    truncated swap; force_swap: (host, mode, exon) the host's alternatives replace, so swapped here."""
    cand_cols = cand["cols"]
    lo, hi = min(cand_cols), max(cand_cols)
    cut = hi if mode == "N" else lo
    # Split whole exons, never a piece of one: a swap splices at an intron.
    replaced, kept = [], []
    n_kept = 0
    # A truncated alternative must sit inside the host's module array, between its
    # own modules; one outside it is more likely a separate (pseudogenic) copy.
    cg = [r.genomic_start for r in cand["recs"] if r.genomic_start is not None]
    inside_array = bool(array_span and cg and array_span[0] < min(cg) and max(cg) < array_span[1])
    groups = _exon_groups(slots, cand["strand"])
    for gi, grp in enumerate(groups):
        past = sum(_cols_past(s, cut, mode) for s in grp)
        cols = sum(len(s.seq_data_coords) for s in grp)
        tol = max(_ANCHOR_SEAM_TOL, int(_ANCHOR_SEAM_FRAC * cols))
        # A truncated alternative (a pseudogenic module ending mid-exon) still
        # replaces the host exon it covers at least half of.
        covered = sum(len(s.seq_data_coords & cand_cols) for s in grp)
        truncated_swap = past > tol and covered >= _TERM_MIN_FIT * cols and inside_array
        if truncated_swap and (di, mode, grp[0].node) in force_swap:
            _log("    host[%d] %s truncated swap of %s: module exon (the host's alternatives replace it)", di, mode, grp[0].node)
        elif truncated_swap:
            # Read-through is intron, not cover: an exon overlapping the host's own exon on the candidate's side
            # reads through its junction (kept); otherwise the candidate's own read-through columns don't count.
            side = groups[:gi] if mode == "N" else groups[gi + 1:]
            own = set().union(*(s.seq_data_coords for g in side for s in g))
            grp_cols = set().union(*(s.seq_data_coords for s in grp))
            ov_own = len(grp_cols & own)
            beyond = [c for c in cand_cols if (c < min(grp_cols) if mode == "N" else c > max(grp_cols))]
            rt = None
            if ov_own > tol:
                truncated_swap = False
            elif len(beyond) >= tol:
                # a candidate on one side of the exon may read past its donor onto it (C: before its acceptor):
                # those columns are intron, not cover; both splice sites must score as a donor does
                rt = _read_through_cut(cand, grp, mode, _SWAP_ACCEPTOR_MIN)
                if rt:
                    c_rt, k_rt = rt
                    real = len(grp_cols - k_rt)
                    truncated_swap = real > 0 and len((grp_cols - k_rt) & (cand_cols - c_rt)) >= _TERM_MIN_FIT * real
            _log("    host[%d] %s truncated swap of %s: own-exon overlap %d (tol %d), candidate read-through %s: %s", di,
                 mode, grp[0].node, ov_own, tol, "-" if ov_own > tol or not rt else "%d+%d cols" % (len(rt[0]), len(rt[1])),
                 "swapped" if truncated_swap else "kept")
            if not truncated_swap and swap_keeps is not None:
                swap_keeps.add(grp[0].node)
        (kept if past > tol and not truncated_swap else replaced).extend(grp)
        n_kept += past > tol and not truncated_swap
    if not kept:
        return False, "nothing kept (cut=%d)" % cut
    # A candidate record lying mostly inside a kept host exon means the candidate
    # already has that exon: a separate copy, not an alternative.
    for k in kept:
        for r in cand["recs"]:
            ov = len(r.seq_data_coords & k.seq_data_coords)
            # Slop scales with the candidate record, not the (often much larger) kept exon.
            if ov > _seam_tol(r) and ov >= 0.5 * len(r.seq_data_coords):
                return False, "candidate has its own %s (%s)" % (k.node, r.node)
    host_cols = set().union(*(s.seq_data_coords for s in slots))
    if not replaced:
        # Completion: the candidate supplies a terminus the host lacks.
        new_frac = len(cand_cols - host_cols) / len(cand_cols)
        if new_frac < _TERM_MIN_FIT:
            return False, "completion re-covers host (new=%.2f)" % new_frac
    else:
        # Terminal only: a replaced slot wholly beyond the candidate's far end is interior.
        for s in replaced:
            if len(s.seq_data_coords & cand_cols) > _seam_tol(s):
                continue
            if (mode == "N" and s.max_data_col < lo) or (mode == "C" and s.min_data_col > hi):
                return False, "interior (%s %d-%d outside cand %d-%d)" % (
                    s.node, s.min_data_col, s.max_data_col, lo, hi)
        rep_cols = set().union(*(s.seq_data_coords for s in replaced))
        ov = len(cand_cols & rep_cols)
        # Candidate columns the host has no data in fill a gap: not counted.
        on_host = len(cand_cols & host_cols)
        fit_c = ov / on_host if on_host else 0.0
        fit_r = ov / len(rep_cols)
        if fit_c < _TERM_MIN_FIT or fit_r < _TERM_MIN_FIT:
            return False, "fit cand=%.2f replaced=%.2f (%s)" % (
                fit_c, fit_r, "; ".join(s.node for s in replaced))
    kept_cols = set().union(*(s.seq_data_coords for s in kept))
    share = len(kept_cols - cand_cols) / len(host_cols)
    if n_kept < 2 and share < _TERM_MIN_KEPT_SHARE:
        rt = _read_through_cut(cand, kept, mode)
        if rt:
            # read-through at the join is intron: neither the candidate's nor the kept exon's
            c_rt, k_rt = rt
            share = len((kept_cols - k_rt) - (cand_cols - c_rt)) / len(host_cols - k_rt)
            _log("    host[%d] %s kept share %.2f without read-through (%d + %d cols)", di, mode, share, len(c_rt), len(k_rt))
    if n_kept < 2 and share < _TERM_MIN_KEPT_SHARE:
        return False, "kept share %.2f < %.2f (%s)" % (
            share, _TERM_MIN_KEPT_SHARE, "; ".join(s.node for s in kept))
    gap = None
    sgn = -1 if cand["strand"] == "-" else 1
    cg = [r.genomic_start for r in cand["recs"] if r.genomic_start is not None]
    kg = [s.genomic_start for s in kept if s.genomic_start is not None]
    if cg and kg:
        # N sits upstream of the first kept slot on the strand, C downstream of the last.
        if mode == "N":
            c_near = max(cg, key=lambda g: sgn * g)
            k_near = min(kg, key=lambda g: sgn * g)
            gap = sgn * (k_near - c_near)
        else:
            c_near = min(cg, key=lambda g: sgn * g)
            k_near = max(kg, key=lambda g: sgn * g)
            gap = sgn * (c_near - k_near)
        if gap <= 0:
            return False, "wrong side (cand %d, kept %d)" % (c_near, k_near)
        # Gene end: an alternative end can't sit past the last exon of a host that
        # already reaches the reference C-terminus, unless the host has an alternative
        # end of its own between them on the same columns: an array of ends.
        if mode == "C" and replaced:
            rg = [s.genomic_start for s in replaced if s.genomic_start is not None]
            if rg and min(sgn * g for g in cg) > max(sgn * g for g in rg):
                host_end = max(s.max_data_col for s in replaced)
                lo_g, hi_g = max(sgn * g for g in rg), min(sgn * g for g in cg)
                array_end = next((r for r in iso_recs if r.genomic_start is not None
                                  and lo_g < sgn * r.genomic_start < hi_g and r.seq_data_coords
                                  and len(r.seq_data_coords & cand_cols)
                                  >= _TERM_MIN_FIT * min(len(r.seq_data_coords), len(cand_cols))), None)
                if host_end >= (c_end if c_end is not None else _ref_end_cuts(ref_coords)[1]):
                    if array_end is None:
                        return False, "past the host's last exon (%s, ends col %d)" % (
                            "; ".join(s.node for s in replaced), host_end)
                    _log("    host[%d] C past its last exon, after its own alternative end %s",
                         di, array_end.node)
        if strand_walls and _has_wall_between(strand_walls, c_near, k_near):
            return False, "wall between %d and %d" % (c_near, k_near)
        # Another copy of the kept part in the gap (clustered or kicked) claims the candidate.
        g_lo, g_hi = min(c_near, k_near), max(c_near, k_near)
        gl, entries = gpos_idx.get((cand["parent"], cand["strand"]), ((), ()))
        for g, cj, r in entries[bisect.bisect_right(gl, g_lo):bisect.bisect_left(gl, g_hi)]:
            if cj == di or (cj >= 0 and cj == cand["cluster_idx"]) or any(r is c for c in cand["recs"]):
                continue
            o = len(r.seq_data_coords & kept_cols)
            if o / min(len(r.seq_data_coords), len(kept_cols)) >= 0.50:
                return False, "crosses %s %s at %d" % ("kicked" if cj < 0 else "cluster[%d]" % cj, r.node, g)
    combined = len((cand_cols | kept_cols) & ref_coords) / median_ref_length
    if combined <= cand["cov"]:
        return False, "no coverage gain (%.3f <= %.3f)" % (combined, cand["cov"])
    # Inside a module array a (pseudogenic) alternative only has to reach merge's
    # coverage floor, not match the host.
    if combined < host_cov * _TERM_MIN_HOST_RATIO and not (
            replaced and inside_array and combined >= _TERM_ARRAY_MIN_COV):
        return False, "weaker than host (%.3f < %.3f * %.2f)" % (
            combined, host_cov, _TERM_MIN_HOST_RATIO)
    return True, (gap, combined, kept, replaced, cut)


def _base_extension(cand, slots, replaced, mode):
    """Candidate records past the host's end on the joining side: a completion gives all of them,
    an alternative only those clear of the exons it replaces."""
    if not replaced:
        return list(cand["recs"])
    host_cols = set().union(*(s.seq_data_coords for s in slots))
    rep_cols = set().union(*(s.seq_data_coords for s in replaced))
    lo, hi = min(host_cols), max(host_cols)
    ext = []
    for r in cand["recs"]:
        if len(r.seq_data_coords & rep_cols) > _seam_tol(r) or len(r.seq_data_coords & host_cols) > _seam_tol(r):
            continue
        if (mode == "C" and r.min_data_col > hi - _ANCHOR_SEAM_TOL) or (
                mode == "N" and r.max_data_col < lo + _ANCHOR_SEAM_TOL):
            ext.append(r)
    return ext


def _ext_crossing(ext, slots, mode, others):
    """A record of others lying between the extension and the host exon it joins and covering both:
    the junction would splice past that alternative. None if there is none."""
    ext = [r for r in ext if r.genomic_start is not None and r.seq_data_coords]
    host = [s for s in slots if s.genomic_start is not None and s.seq_data_coords]
    if not ext or not host:
        return None
    sgn = -1 if ext[0].strand == "-" else 1
    pos = lambda r: sgn * r.genomic_start
    # N: the extension's last exon meets the host's first; C: the host's last meets the extension's first
    a, b = (max(ext, key=pos), min(host, key=pos)) if mode == "N" else (min(ext, key=pos), max(host, key=pos))
    g_lo, g_hi = sorted((a.genomic_start, b.genomic_start))
    for r in others:
        if (r.genomic_start is None or not r.seq_data_coords or r.parent != a.parent or r.strand != a.strand
                or not g_lo < r.genomic_start < g_hi):
            continue
        if all(len(r.seq_data_coords & s.seq_data_coords)
               >= 0.50 * min(len(r.seq_data_coords), len(s.seq_data_coords)) for s in (a, b)):
            return r
    return None


def _extend_rows(isoforms, host_ext, final, p1_results, node_to_rec, ref_coords,
                 median_ref_length):
    """Add each join's extension records to the host's rows that hold the host exons it
    attached to, each record only where the row lacks its columns, then drop rows that became
    copies of their BASE.
    After an alternative join, same-end alternatives keep their own terminus."""
    if not host_ext:
        return list(isoforms)
    for di, exts in host_ext.items():
        target = final.get(di, di)
        for mode, recs, anchors, completion in exts:
            same_end = "C-terminal" if mode == "C" else "N-terminal"
            base_added = []
            for iso in isoforms:
                if iso.cluster_index != target:
                    continue
                held = set(iso.nodes)
                if not all(group & held for group in anchors):
                    continue
                if iso.label == same_end and not completion:
                    continue
                cols = set()
                for nd in iso.nodes:
                    r = _resolve_node(node_to_rec, nd)
                    if r is not None:
                        cols.update(r.seq_data_coords)
                # record by record: one mostly on the row's columns is left out, not the rest with it
                add = [r for r in recs if _bare(r.node) not in held
                       and len(r.seq_data_coords - cols) >= _TERM_MIN_FIT * len(r.seq_data_coords)]
                if not add:
                    continue
                iso.nodes = sorted(held | {_bare(r.node) for r in add})
                iso.count = len(iso.nodes)
                if median_ref_length:
                    cols = cols.union(*(r.seq_data_coords for r in add))
                    iso.coverage = len(cols & ref_coords) / median_ref_length
                if iso.isoform_suffix is None:
                    base_added = add
            if base_added and target < len(p1_results):
                have = p1_results[target].node_set
                p1_results[target].members.extend(
                    ClusterMember(r, "extending") for r in base_added if r.node not in have)
    base_nodes = {iso.cluster_index: frozenset(iso.nodes)
                  for iso in isoforms if iso.isoform_suffix is None}
    return [iso for iso in isoforms
            if iso.isoform_suffix is None
            or frozenset(iso.nodes) != base_nodes.get(iso.cluster_index)]


def _retype_extended(isoforms, hosts, node_to_rec, rows=None):
    """Type the alternatives of extended hosts by where they differ from the BASE in genome
    order: own records all before the shared ones N-terminal, all after C-terminal, between
    them IMX. Extension can put shared exons on both sides of a row typed at its join.
    ``rows`` limits the retyping to those rows (the BASEs still come from all of ``isoforms``)."""
    base = {iso.cluster_index: set(iso.nodes) for iso in isoforms if iso.isoform_suffix is None}
    for iso in (isoforms if rows is None else rows):
        if (iso.isoform_suffix is None or iso.cluster_index not in hosts
                or iso.label not in ("N-terminal", "C-terminal", "IMX")):
            continue
        b = base.get(iso.cluster_index)
        if b is None:
            continue
        held = set(iso.nodes)
        recs = lambda names: [r for r in (_resolve_node(node_to_rec, n) for n in names)
                              if r is not None and r.genomic_start is not None]
        own, shared = recs(held - b), recs(held & b)
        if not own or not shared:
            continue
        sgn = -1 if own[0].strand == "-" else 1
        first, last = min(sgn * r.genomic_start for r in shared), max(sgn * r.genomic_start for r in shared)
        pos = [sgn * r.genomic_start for r in own]
        if all(p < first for p in pos):
            iso.label = "N-terminal"
        elif all(p > last for p in pos):
            iso.label = "C-terminal"
        elif all(first < p < last for p in pos):
            iso.label = "IMX"


def _final_host(ci, merged_to_host):
    """Follow absorbed-into links from cluster ci to the cluster at the end."""
    seen = {ci}
    while ci in merged_to_host and merged_to_host[ci] not in seen:
        ci = merged_to_host[ci]
        seen.add(ci)
    return ci


def _chain_anchors(ci, links, anchors):
    """Anchor exons along ci's absorbed-into chain: every hop's host exons, not only the first."""
    out, seen = set(), {ci}
    while ci in links:
        out |= anchors.get(ci, set())
        ci = links[ci]
        if ci in seen:
            break
        seen.add(ci)
    return out


def _pass2_terminal(cluster_results, p1_kicks, node_to_rec, ref_coords,
                    median_ref_length, max_id_distance, gene,
                    wall_positions=None, force_swap=frozenset()):
    """Attach alternative starts (mode N) and ends (mode C) to host copies.
    Same return shape as _pass2. force_swap: (host, mode, exon) truncated swaps no longer kept (see the end)."""
    alt_results = []
    alt_isoforms = []
    merged_indices = set()
    merged_to_host = {}
    merged_anchor_exons = {}
    # Candidate records that lie past a host's end, owed to the host's own rows.
    host_ext = defaultdict(list)
    siblings = []  # (host, mode, replaced exons, candidate records) of each alternative join
    ext_src = []  # (host, host_ext entry, replaced exons, candidate records, host slots)
    merged_mode = {}  # absorbed cluster -> end it joined at

    chains = _build_chains(cluster_results)
    hosts = [ci for ci, ch in enumerate(chains)
             if ch is not None and len(ch.members) >= 2
             and (len(ch.members) >= 3 or ch.coverage >= _HOST_MIN_COVERAGE)]
    _log("[%s] PASS2T hosts=%d", gene, len(hosts))
    gpos_idx = _gpos_index(chains, [node_to_rec[n] for n in p1_kicks if n in node_to_rec])

    # A complete gene (body-sized exon plus a separate exon past it, reaching the
    # reference C-terminus) is never a candidate, unless its body is an array of pieces.
    large_thresh = median_ref_length * 0.40
    info = _build_cluster_info(cluster_results, large_thresh, ref_coords)
    c_end = _ref_end_cuts(ref_coords)[1]
    cands = []
    for ci, ch in enumerate(chains):
        if ch is None:
            continue
        if (info[ci] is not None and info[ci].is_module and info[ci].anchor_exons
                and not _is_body_array(info[ci], median_ref_length, large_thresh)
                and max(r.max_data_col for r in ch.members) >= c_end):
            _log("  SKIP cluster[%d] complete gene", ci)
            continue
        lead = max(ch.members, key=lambda r: len(r.seq_data_coords))
        recs = [r for r in ch.members
                if r.strand == lead.strand and r.parent == lead.parent]
        ids = set()
        for r in recs:
            ids.update(r.ids)
        cands.append({
            "source": "cluster", "cluster_idx": ci, "recs": recs,
            "nodes": {r.node for r in ch.members},
            "cols": set().union(*(r.seq_data_coords for r in recs)),
            "ids": ids, "cov": ch.coverage,
            "strand": lead.strand, "parent": lead.parent,
        })
    for node in sorted(p1_kicks):
        rec = node_to_rec.get(node)
        if rec is None or not rec.seq_data_coords:
            continue
        cands.append({
            "source": "kicked", "cluster_idx": None, "recs": [rec],
            "nodes": {rec.node}, "cols": set(rec.seq_data_coords),
            "ids": set(rec.ids),
            "cov": len(rec.seq_data_coords & ref_coords) / median_ref_length,
            "strand": rec.strand, "parent": rec.parent,
        })
    _log("  total candidates: %d", len(cands))

    host_parents = {di: {r.parent for r in chains[di].members} for di in hosts}
    host_bounds = {di: (min(chains[di].ids), max(chains[di].ids)) for di in hosts}
    # hosts by contig, in host order: a candidate is only ever tested against hosts on its own contig
    hosts_on = defaultdict(list)
    for di in hosts:
        for p in host_parents[di]:
            hosts_on[p].append(di)

    def _nearest_host_dist(c):
        lo, hi = min(c["ids"]), max(c["ids"])
        best = float("inf")
        for di in hosts_on.get(c["parent"], ()):
            # A cluster is never its own host; counting it would sort it first.
            if di != c["cluster_idx"]:
                best = min(best, _id_distance(lo, hi, c["ids"], host_bounds[di],
                                              chains[di].ids))
        return best

    cands.sort(key=_nearest_host_dist)
    # Nodes of each host's existing module rows, for its module-array span.
    iso_nodes = {}
    for cr in cluster_results:
        for iso in cr.isoform_rows:
            iso_nodes.setdefault(iso.cluster_index, set()).update(iso.nodes)
    frontier = {}
    frontier_lim = {}  # (lowest, highest) id of each frontier, kept with it
    # Genomic positions in each host's family, per strand and contig.
    frontier_pos = {}
    # One position per attached alternative, for the array's step rhythm.
    alt_pos = {}
    host_iso_count = _seed_iso_counts(
        iso for cr in cluster_results for iso in cr.isoform_rows)
    accepted = []  # (host, mode, kept, replaced, kept against a truncated swap)
    # (contig, strand) -> (host, its records there) for hosts with 2+ there, in host order; chains don't change here
    host_slots = {}
    for di in hosts:
        by_place = defaultdict(list)
        for r in chains[di].members:
            by_place[(r.parent, r.strand)].append(r)
        for place, recs in by_place.items():
            if len(recs) >= 2:
                host_slots.setdefault(place, []).append((di, recs))

    # Rounds: a candidate with no host in reach waits until a frontier grows toward it.
    pending = cands
    while pending:
        waiting = []
        for cand in pending:
            strand, parent = cand["strand"], cand["parent"]
            label = "+".join(sorted(cand["nodes"]))
            if cand["source"] == "kicked":
                label += " (kicked)"
            _log("  EVAL %s (source=%s, cluster=%s, strand=%s, cols=%d, cov=%.3f)",
                 label, cand["source"], cand["cluster_idx"], strand,
                 len(cand["cols"]), cand["cov"])
            strand_walls = (wall_positions.get(parent, {}).get(strand, [])
                            if wall_positions else [])
            c_lo, c_hi = min(cand["ids"]), max(cand["ids"])
            is_cluster = cand["source"] == "cluster"
            best = None
            for di, slots in host_slots.get((parent, strand), ()):
                if di == cand["cluster_idx"]:
                    continue
                fr = frontier.get((di, strand))
                if fr is None:
                    fr = {i for r in slots for i in r.ids}
                    lim = (min(fr), max(fr))
                    # a host's frontier starts at the first candidate that may join it
                    if not (is_cluster and _final_host(di, merged_to_host) == cand["cluster_idx"]):
                        frontier[(di, strand)] = fr
                        frontier_lim[(di, strand)] = lim
                else:
                    lim = frontier_lim[(di, strand)]
                dist = _id_distance(c_lo, c_hi, cand["ids"], lim, fr)
                if dist > max_id_distance:
                    continue
                # Joining a host already absorbed into this candidate would form a cycle.
                if is_cluster and _final_host(di, merged_to_host) == cand["cluster_idx"]:
                    _log_host("    host[%d] SKIP cycle", di)
                    continue
                fp = frontier_pos.get((di, strand, parent))
                if fp is None:
                    fp = frontier_pos[(di, strand, parent)] = [
                        r.genomic_start for r in slots if r.genomic_start is not None]
                # Within node-ID reach of a host whose array is in motion (>= _TERM_MOMENTUM_MIN
                # alternatives attached): any distance (long introns). Otherwise the link to the
                # host or its attached alternatives is bp-limited across another gene's exon.
                host_ids = {i for r in slots for i in r.ids}
                in_reach = _id_distance(c_lo, c_hi, cand["ids"], (min(host_ids), max(host_ids)),
                                        host_ids) <= max_id_distance
                in_motion = len(alt_pos.get((di, strand, parent), ())) >= _TERM_MOMENTUM_MIN
                cg = [r.genomic_start for r in cand["recs"] if r.genomic_start is not None]
                if fp and cg and not (in_reach and in_motion):
                    link, ca, hb = min((abs(a - b), a, b) for a in cg for b in fp)
                    allowed = _TERM_MAX_LINK_BP
                    ap = sorted(alt_pos.get((di, strand, parent), ()))
                    if len(ap) >= _TERM_MOMENTUM_MIN:
                        steps = sorted(b - a for a, b in zip(ap, ap[1:]))
                        allowed = max(allowed,
                                      _TERM_MOMENTUM_FACTOR * steps[len(steps) // 2])
                    if link > allowed:
                        hp = [r.genomic_start for r in slots if r.genomic_start is not None]
                        host_gap = min((abs(a - b) for a in cg for b in hp), default=link)
                        if not _link_allowed(link, allowed, ca, hb, host_gap, strand_walls):
                            _log_host("    host[%d] SKIP link %d bp > %d (host %d bp)", di, link, allowed, host_gap)
                            continue
                        _log_host("    host[%d] link %d bp > %d, no wall in the gap", di, link, allowed)
                span_pos = [r.genomic_start for r in slots if r.genomic_start is not None]
                iso_recs = []
                for n in iso_nodes.get(di, ()):
                    r = _resolve_node(node_to_rec, n)
                    if r is not None and r.strand == strand and r.parent == parent and r.genomic_start is not None:
                        span_pos.append(r.genomic_start)
                        iso_recs.append(r)
                span_pos += frontier_pos.get((di, strand, parent), [])
                array_span = (min(span_pos), max(span_pos)) if span_pos else None
                for mode in ("N", "C"):
                    sk = set()
                    ok, det = _term_eval(cand, slots, chains[di].coverage, di, mode,
                                         ref_coords, median_ref_length,
                                         strand_walls, gpos_idx, array_span, iso_recs, c_end,
                                         sk, force_swap)
                    if ok and sk:
                        # a kept exon only completes a candidate the plain swap accepts; it never makes a join
                        ok_swap, why = _term_eval(cand, slots, chains[di].coverage, di, mode,
                                                  ref_coords, median_ref_length, strand_walls, gpos_idx,
                                                  array_span, iso_recs, c_end, None,
                                                  force_swap | {(di, mode, n) for n in sk})
                        if not ok_swap:
                            ok, det = False, "only with %s kept against a truncated swap (swapped: %s)" % (
                                "; ".join(sorted(sk)), why)
                    if not ok:
                        _log_host("    host[%d] %s SKIP %s", di, mode, det)
                        continue
                    gap, comb, kept, replaced, cut = det
                    _log("    host[%d] %s ACCEPT %s dist=%d gap=%s cov=%.3f cut=%d "
                         "replaced=%s anchor_exons=%s", di, mode,
                         "alternative" if replaced else "completion", dist, gap, comb, cut,
                         "; ".join(s.node for s in replaced),
                         "; ".join(s.node for s in kept))
                    key = ((0, gap) if gap is not None else (1, dist), -comb, di)
                    if best is None or key < best[0]:
                        best = (key, di, mode, comb, kept, replaced, sk)
            if best is None:
                _log("    -> NO DONOR FOUND")
                waiting.append(cand)
                continue

            _, di, mode, comb, kept, replaced, sk = best
            accepted.append((di, mode, {s.node for s in kept}, {s.node for s in replaced}, sk))
            frontier[(di, strand)].update(cand["ids"])
            lo, hi = frontier_lim[(di, strand)]
            frontier_lim[(di, strand)] = (min(lo, c_lo), max(hi, c_hi))
            cand_g = [r.genomic_start for r in cand["recs"] if r.genomic_start is not None]
            frontier_pos.setdefault((di, strand, parent), []).extend(cand_g)
            if cand_g:
                alt_pos.setdefault((di, strand, parent), []).append(min(cand_g))
            kept_nodes = {s.node for s in kept}
            if cand["source"] == "cluster":
                merged_indices.add(cand["cluster_idx"])
                merged_to_host[cand["cluster_idx"]] = di
                merged_anchor_exons[cand["cluster_idx"]] = kept_nodes
            merged_mode[cand["cluster_idx"]] = mode
            slots = [r for r in chains[di].members if r.strand == strand and r.parent == parent]
            ext = _base_extension(cand, slots, replaced, mode)
            if not replaced and cand["source"] == "cluster":
                # the candidate's own BASE path, so its moved BASE row duplicates the extended one
                base_row = next((iso for iso in cluster_results[cand["cluster_idx"]].isoform_rows
                                 if iso.isoform_suffix is None), None)
                path = [r for r in (_resolve_node(node_to_rec, n) for n in (base_row.nodes if base_row else ()))
                        if r is not None and r.strand == strand and r.parent == parent and r.seq_data_coords]
                ext = path or ext
            rep_nodes = frozenset(s.node for s in replaced)
            if replaced:
                siblings.append((di, mode, rep_nodes, cand["recs"]))
            if ext:
                # each anchor exon, or a module-slot alternative of it, must be in a row it extends
                mates = {}
                for slot in cluster_results[di].module_slots:
                    group = frozenset(_bare(n) for n in slot)
                    for n in group:
                        mates[n] = group
                anchors = [mates.get(_bare(n), frozenset([_bare(n)])) for n in kept_nodes]
                host_ext[di].append((mode, ext, anchors, not replaced))
                ext_src.append((di, host_ext[di][-1], rep_nodes, cand["recs"], slots))
                _log("    EXTEND host[%d] %s base with %s", di, mode,
                     "; ".join(r.node for r in ext))
            if not replaced:
                # its row stays until the extended BASE is shown to hold all of it
                _log("[%s] COMPLETION %s into cluster[%d] mode=%s", gene, label, di, mode)
            cand_members = [ClusterMember(node_to_rec[n], "extending")
                            for n in sorted(cand["nodes"]) if n in node_to_rec]
            cand_members += [ClusterMember(s, "extending") for s in kept]
            # chains hold extending members only; the source cluster's module variants and slots stay with the fold
            module_slots = []
            if cand["source"] == "cluster":
                src = cluster_results[cand["cluster_idx"]]
                cand_members += [m for m in src.members if m.role == "module"]
                module_slots = [list(s) for s in src.module_slots]
            iso_num = host_iso_count.get(di, 0) + 1
            host_iso_count[di] = iso_num
            iso_row = IsoformRow(
                gene=gene,
                cluster_index=di,
                isoform_suffix=iso_num,
                count=len(cand["nodes"]) + len(kept),
                coverage=comb,
                ambiguous_positions=0,
                ambiguous_fraction=0.0,
                nodes=sorted(_bare(n) for n in cand["nodes"] | kept_nodes),
                pseudo_tag="",
                label="N-terminal" if mode == "N" else "C-terminal",
                source_cluster=(cand["cluster_idx"] if cand["source"] == "cluster"
                                else f"k{cand['recs'][0].node}"),
            )
            alt_isoforms.append(iso_row)
            alt_results.append(ClusterResult(
                members=cand_members, coverage=comb,
                module_slots=module_slots, isoform_rows=[iso_row]))
            _log("[%s] ALT_SPLICE %s + anchor_exons from cluster[%d] cov=%.3f "
                 "iso=%d_%d mode=%s", gene, label, di, comb, di, iso_num, mode)

        if len(waiting) == len(pending):
            break
        _log("  RETRY %d candidates", len(waiting))
        pending = waiting

    # An extension whose junction splices past another alternative of the same slot, covering both sides of it,
    # is not the BASE's: the join keeps its row, the BASE is not extended.
    for di, entry, rep, recs, slots in ext_src:
        mode = entry[0]
        others = [r for dj, mj, rj, rs in siblings if dj == di and mj == mode and rj & rep and rs is not recs
                  for r in rs]
        cross = _ext_crossing(entry[1], slots, mode, others)
        if cross is not None:
            _log("    EXTEND host[%d] %s dropped: %s crosses alternative %s", di, mode,
                 "; ".join(r.node for r in entry[1]), cross.node)
            host_ext[di] = [e for e in host_ext[di] if e is not entry]
            if not host_ext[di]:
                del host_ext[di]

    # The constitutive region is what the host's alternatives share: an exon kept against a truncated swap
    # that most of the host's other alternatives replace (or that none vote on) is module, and is swapped.
    force = set()
    for di, mode, _, _, sk in accepted:
        for n in sk:
            votes = [n in k for dj, mj, k, r, skj in accepted
                     if dj == di and mj == mode and r and n not in skj and n in k | r]
            if not votes or sum(votes) < _TERM_KEEP_VOTE * len(votes):
                force.add((di, mode, n))
    if force - force_swap:
        _log("[%s] PASS2T again: module exons kept against a truncated swap: %s", gene,
             "; ".join("host[%d] %s %s" % f for f in sorted(force - force_swap)))
        return _pass2_terminal(cluster_results, p1_kicks, node_to_rec, ref_coords, median_ref_length,
                               max_id_distance, gene, wall_positions, force_swap | force)
    return (alt_results, alt_isoforms, merged_indices,
            merged_to_host, merged_anchor_exons, host_ext, merged_mode)


# ---------------------------------------------------------------------------
# Isoform-row post-processing (replaces former CSV string surgery)
# ---------------------------------------------------------------------------

def _resolve_node(node_to_rec, name):
    """Look up a rec by node name, tolerating an optional ``NODE_`` prefix on
    either the key or the query (bare and prefixed forms both occur)."""
    r = node_to_rec.get(name)
    if r is not None:
        return r
    if name.startswith("NODE_"):
        return node_to_rec.get(name.removeprefix("NODE_"))
    return node_to_rec.get(f"NODE_{name}")


def _recombine_row(new_base, bare_nodes, all_coords, ref_coords,
                   median_ref_length, host_iso_count, gene, label,
                   source_cluster, cov_fallback):
    """Build a re-parented IsoformRow under ``new_base`` with a fresh suffix and
    coverage refreshed from the merged coords. Shared by the kept/alt re-parent
    paths, which differ only in label, provenance, and the coverage fallback
    used when ``median_ref_length`` is unknown."""
    combined_cov = (len(all_coords & ref_coords) / median_ref_length
                    if median_ref_length else cov_fallback)
    n_iso = host_iso_count.get(new_base, 0) + 1
    host_iso_count[new_base] = n_iso
    return IsoformRow(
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
        source_cluster=source_cluster,
    )


def _reparent_kept_isoforms(p1_isoforms, merged_to_host, merged_anchor_exons,
                            alt_nodesets, node_to_rec, ref_coords,
                            median_ref_length, host_iso_count, gene, merged_mode=None):
    """Re-parent a consumed cluster's isoforms onto the host.

    Each isoform is recombined with the host's anchor_exons under a fresh
    suffix, so module alternatives survive as full isoforms. The variant
    matching an already-emitted PASS2 alt is skipped (not duplicated);
    non-consumed isoforms pass through unchanged."""
    if not merged_to_host:
        return list(p1_isoforms)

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
            r = _resolve_node(node_to_rec, nd)
            if r is not None:
                frag_coords.update(r.seq_data_coords)
        anchor_coords = set()
        for nd in new_anchor:
            r = _resolve_node(node_to_rec, nd)
            if r is not None:
                anchor_coords.update(r.seq_data_coords)
        # Re-classify the terminal label against the merged whole: the p1 label is
        # relative to the source fragment, so once the host anchors are grafted on,
        # content past the labeled terminus makes it an internal cassette (IMX).
        # the consumed cluster's own BASE is the host's alternative at the end it joined
        label = iso.label if iso.label and iso.label != "BASE" else (
            "C-terminal" if (merged_mode or {}).get(old_base) == "C" else "N-terminal")
        if frag_coords and anchor_coords:
            if label == "C-terminal" and max(anchor_coords) > max(frag_coords):
                label = "IMX"
            elif label == "N-terminal" and min(anchor_coords) < min(frag_coords):
                label = "IMX"
        _log("    MODULE-RECOVER %s host=%s label=%s nodes=%s",
             gene, new_base, label, ";".join(sorted(bare_nodes)))
        kept.append(_recombine_row(
            new_base, bare_nodes, frag_coords | anchor_coords, ref_coords,
            median_ref_length, host_iso_count, gene, label, old_base,
            iso.coverage))
    return kept


def _reparent_alt_isoforms(alt_isoforms, merged_to_host, merged_anchor_exons,
                            node_to_rec, ref_coords, median_ref_length,
                            host_iso_count, gene):
    """Re-parent alt isoforms whose host cluster was itself consumed.

    Rebuilds the row under the new host, recombined with its anchor_exons, with
    combined node set, refreshed coverage, and a fresh suffix."""
    if not merged_to_host:
        return list(alt_isoforms)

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
        for nd in list(iso.nodes) + list(new_anchor):
            r = _resolve_node(node_to_rec, nd)
            if r is not None:
                all_coords.update(r.seq_data_coords)

        # Its own label for now; cluster_ids retypes it against the new host's BASE.
        fixed.append(_recombine_row(
            new_base, bare_nodes, all_coords, ref_coords,
            median_ref_length, host_iso_count, gene, iso.label or "N-terminal",
            iso.source_cluster, 0.0))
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
    """Genomic-order sort key for isoform numbering: (sorted gpos, sorted ids).
    Siblings tie on shared exons and split at the distinguishing one; node ids
    (scaffold-ordered) are a fallback for missing gpos and a tiebreak."""
    gpos, ids = [], []
    for nd in iso.nodes:
        # nd may be one node or an ``&&``-merged slot; resolve the whole slot
        # first, else its parts.
        rec = _resolve_node(node_to_rec, nd)
        recs = ([rec] if rec is not None
                else [_resolve_node(node_to_rec, p) for p in nd.split("&&")])
        for r in recs:
            if r is not None and r.genomic_start is not None:
                gpos.append(r.genomic_start)
        for part in nd.split("&&"):
            num = part.removeprefix("NODE_").split("_", 1)[0]
            if num.isdigit():
                ids.append(int(num))
    return (sorted(gpos), sorted(ids))


def _iso_prox_key(iso, base_anchor, node_to_rec):
    """Sort key ordering isoforms by proximity to the base row: the alternative
    whose 5'-most coord is nearest ``base_anchor`` becomes ``_1``. Falls back to
    absolute genomic order when a gpos is missing; ``gpos``/``ids`` tiebreak."""
    gpos, ids = _iso_genomic_key(iso, node_to_rec)
    anchor = gpos[0] if gpos else None
    if base_anchor is not None and anchor is not None:
        return (0, abs(anchor - base_anchor), gpos, ids)
    return (1, 0, gpos, ids)


def _cluster_row_key(r):
    """CSV row order: by cluster, base row (suffix None) first, then suffix."""
    return (r.cluster_index,
            r.isoform_suffix if r.isoform_suffix is not None else -1)


def _renumber_isoforms(isoforms, node_to_rec):
    """Densify base cluster indices (ascending old-index order) and renumber
    each cluster's alternatives by proximity to the base row -- the Pass-2
    counter handed suffixes out in processing order, not by position. Rows end
    ordered by (cluster, suffix). Mutated in place; returns the list."""
    old_to_new = {old: new for new, old in enumerate(
        sorted({iso.cluster_index for iso in isoforms}))}
    for iso in isoforms:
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

    isoforms.sort(key=_cluster_row_key)
    return isoforms


def _assign_pass2_groups(isoforms):
    """Number the Pass-2 folds within each final cluster.

    Folded isoforms carry ``source_cluster`` (own rows carry None). Per cluster,
    assign a group index per distinct source; clusters with no folds stay blank.
    Each source's lowest-suffix row (the consumed cluster's base) is flagged
    ``group_primary`` so a folded copy has an identifiable primary like BASE."""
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

    Extra keyword arguments (``req_seq_coverage``, ``forced_pairs``,
    ``max_candidate_overlap``, ``min_new_fraction``, ``min_new_coverage``,
    ``fragment_ratio``, ``wall_positions``) are forwarded to
    ``_cluster_ids_pass1``. Returns ``(cluster_results, kicks, csv_data)``:
    surviving Pass 1 clusters plus the appended alt-splice clusters."""
    global _dbg_lines
    _dbg_lines = [] if _alt_splice_debug else None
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
     merged_to_host, merged_anchor_exons, host_ext, merged_mode) = _pass2_terminal(
        p1_results, p1_kicks, node_to_rec, ref_coords_set,
        median_ref_length, max_id_distance, gene,
        wall_positions=kwargs.get("wall_positions"))
    # An absorbed cluster's rows go to the end of its chain, not to a host that was absorbed too,
    # and take every hop's anchor exons on the way.
    merged_anchor_exons = {c: _chain_anchors(c, merged_to_host, merged_anchor_exons) for c in merged_to_host}
    merged_to_host = {c: _final_host(c, merged_to_host) for c in merged_to_host}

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

    # Seed suffix counts from non-merged P1 rows + PASS2 alts (collision-free
    # suffixes for re-parented variants); index alt node-sets per host so the
    # re-parent can skip the backbone variant already emitted.
    host_iso_count = _seed_iso_counts(
        [iso for iso in p1_isoforms if iso.cluster_index not in merged_to_host]
        + alt_isoforms)
    # Keyed by the host each alt ends under, with the nodes it will have there
    # (as _reparent_alt_isoforms builds it).
    alt_nodesets = defaultdict(set)
    for alt in alt_isoforms:
        ci, nodes = alt.cluster_index, {_bare(n) for n in alt.nodes}
        if ci in merged_to_host and merged_anchor_exons.get(ci):
            nodes |= {_bare(n) for n in merged_anchor_exons[ci]}
            ci = merged_to_host[ci]
        alt_nodesets[ci].add(frozenset(nodes))

    kept_isoforms = _reparent_kept_isoforms(
        p1_isoforms, merged_to_host, merged_anchor_exons, alt_nodesets,
        node_to_rec, ref_coords_set, median_ref_length, host_iso_count, gene, merged_mode)

    # If alt-splice host itself was consumed, the alt rows need
    # re-parenting and recombining with the new host's anchor_exons.
    final_alt_isoforms = _reparent_alt_isoforms(
        alt_isoforms, merged_to_host, merged_anchor_exons,
        node_to_rec, ref_coords_set, median_ref_length,
        host_iso_count, gene,
    )

    all_isoforms = _extend_rows(
        kept_isoforms + final_alt_isoforms, host_ext, merged_to_host, p1_results,
        node_to_rec, ref_coords_set, median_ref_length)
    _retype_extended(all_isoforms, {merged_to_host.get(di, di) for di in host_ext}, node_to_rec)
    # Re-parented alternatives were labelled against the host that absorbed them;
    # type them against the BASE they now sit under.
    old_alts = {id(iso) for iso in alt_isoforms}
    moved = [iso for iso in final_alt_isoforms if id(iso) not in old_alts]
    _retype_extended(all_isoforms, {iso.cluster_index for iso in moved}, node_to_rec, rows=moved)
    _label_base_isoforms(all_isoforms)
    _renumber_isoforms(all_isoforms, node_to_rec)
    _assign_pass2_groups(all_isoforms)

    _log("[%s] PASS2 alt_splice=%d merged_out=%d",
         gene, len(alt_results), len(merged_indices))
    _log("[%s] FINAL clusters=%d kicks=%d",
         gene, len(all_results), len(p1_kicks))

    if _dbg_lines is not None:
        _dbg_taken.extend(_dbg_lines)
        _dbg_lines = None

    if output_csv:
        csv_data = [iso.to_csv() for iso in all_isoforms]
        return all_results, p1_kicks, csv_data
    return all_results, p1_kicks, None
