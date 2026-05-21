"""Two-pass alt-splice clustering.

Pass 1 (``directional_cluster._cluster_ids_pass1``) returns
``ClusterResult`` objects with members tagged by role
("extending" / "cassette") and cassette-group annotations populated
during the loop.

Pass 2 reads the roles directly:

  - The module is the largest "extending" member if its column count
    reaches ``large_thresh``, else nothing.
  - Scaffolds are the remaining "extending" members whose overlap
    against the largest is below 0.70.
  - Cassette members ("role=='cassette'") are excluded from
    module/scaffold consideration; they are alternatives, not tiling.

Genomically-overlapping complementary-MSA hits are recognised in Pass 1
(virtual-module promotion in ``classify_candidate``), so this module no
longer carries a virtual-module rescue.

CSV emission operates on ``IsoformRow`` objects throughout.  The string
surgery for renumbering and re-parenting in earlier versions of this
file has been replaced by typed-record operations.
"""

from __future__ import annotations

import os
from collections import namedtuple
from dataclasses import replace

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

# Per-cluster info computed once and reused by donor/candidate logic.
# ``strand_coords`` maps strand -> union of member data columns on that
# strand, precomputed so the donor N-anchor filter doesn't rebuild it
# per candidate.
ClusterInfo = namedtuple(
    "ClusterInfo", "members ids largest scaffolds is_module strand_coords")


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
    """Collapse *members* into one synthetic ClusterRec.

    The returned record has ``seq_data_coords`` equal to the union of
    all members so it represents the full module region as a single
    block.  ``genomic_start`` is chosen from the member closest to where
    scaffolds would sit (lowest gpos on minus strand, highest on plus
    strand) so direction and monotonicity checks work.
    """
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


def _median_col(coords):
    """Return the median column index from a non-empty set of ints."""
    s = sorted(coords)
    return s[len(s) // 2]


def enable_alt_splice_debug(log_dir=None):
    """Enable alt-splice debug logging. Called when args.debug is set."""
    global _alt_splice_debug, _alt_splice_log_dir
    _alt_splice_debug = True
    _alt_splice_log_dir = log_dir


def _open_log(gene):
    if not _alt_splice_debug:
        return None
    if _alt_splice_log_dir:
        os.makedirs(_alt_splice_log_dir, exist_ok=True)
        # Per the project convention, debug logs are overwritten each
        # invocation, never appended.
        return open(os.path.join(_alt_splice_log_dir,
                                 f"alt_splice_{gene}.log"), "w")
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

def _check_monotonicity(cand_rec, scaff_mems, module_strand):
    """Return the subset of *scaff_mems* whose genomic-to-MSA-column
    relationship is consistent with *module_strand*.

    On plus-strand genes, higher gpos must correspond to higher MSA
    columns.  On minus-strand genes the relationship is inverted.
    """
    if not scaff_mems or cand_rec.genomic_start is None:
        return list(scaff_mems)
    if not cand_rec.seq_data_coords:
        return list(scaff_mems)

    m_median = _median_col(cand_rec.seq_data_coords)
    sign = -1 if module_strand == "-" else 1

    kept = []
    for s in scaff_mems:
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

        col_delta = _median_col(s.seq_data_coords) - m_median
        if (sign * gpos_delta) * col_delta < 0:
            continue

        kept.append(s)

    return kept


def _no_wall(s, cand_gpos, cand_parent, strand_walls):
    """Return True if no wall intervenes between candidate and scaffold."""
    if s.genomic_start is None or s.parent != cand_parent:
        return True
    return not _has_wall_between(strand_walls, cand_gpos, s.genomic_start)


def _find_best_donor(cand_rec, cand_ids, cand_cov, module_strand,
                     donors, info, ref_coords, median_ref_length,
                     max_id_distance, cand_parents, wall_positions=None,
                     is_kicked=False):
    """Find the closest same-strand donor for a candidate module.

    Returns ``(best_donor, best_scaff_nodes, best_scaff_members, best_cov)``
    or ``(None, None, None, 0.0)``.

    When *is_kicked* is True the candidate is restricted to its nearest
    eligible donor; if that donor fails any downstream check the search
    returns no match rather than falling through to a more distant donor.
    """
    best_dist = float("inf")
    best_donor = None
    best_scaff_nodes = None
    best_scaff_members = None
    best_cov = 0.0
    nearest_eligible_dist = float("inf") if is_kicked else None

    cand_coords = cand_rec.seq_data_coords
    cand_gpos = cand_rec.genomic_start

    for di in donors:
        ci = info[di]

        if not any(s.strand == module_strand for s in ci.scaffolds):
            continue

        dist = get_min_distance(cand_ids, ci.ids)
        if dist > max_id_distance:
            continue

        if not (cand_parents & {m.parent for m in ci.members}):
            continue

        # N-anchor filter: alt-splice in this module is N-terminal only,
        # so cand must start at the donor's N-terminus (within 5% of the
        # donor's MSA span). Body-internal cands cannot be valid N-term
        # alts regardless of how the scaffold filtering shakes out.
        donor_strand_coords = ci.strand_coords.get(module_strand, set())
        if donor_strand_coords and cand_coords:
            d_lo = min(donor_strand_coords)
            d_hi = max(donor_strand_coords)
            d_span = d_hi - d_lo
            if d_span > 0:
                gap = min(cand_coords) - d_lo
                if gap > 0.05 * d_span:
                    _log("    donor[%d] SKIP not N-anchored "
                         "(cand_lo=%d, donor_lo=%d, gap=%d, span=%d, %.1f%%)",
                         di, min(cand_coords), d_lo, gap, d_span,
                         100 * gap / d_span)
                    continue

        if nearest_eligible_dist is not None and dist < nearest_eligible_dist:
            nearest_eligible_dist = dist

        if ci.is_module:
            ov = len(cand_coords & ci.largest.seq_data_coords)
            denom = min(len(cand_coords), len(ci.largest.seq_data_coords))
            if ov / max(1, denom) < 0.50:
                _log("    donor[%d] SKIP module_overlap=%.3f < 0.50",
                     di, ov / max(1, denom))
                continue

        same_strand = [s for s in ci.scaffolds if s.strand == module_strand]
        scaff_mems = [
            s for s in same_strand
            if len(s.seq_data_coords & cand_coords)
                / max(1, len(s.seq_data_coords)) < 0.50
        ]
        if not scaff_mems:
            _log("    donor[%d] SKIP no non-overlapping scaffolds", di)
            continue

        # Paralog: most scaffolds get filtered, only a tail/head escapes.
        if len(scaff_mems) / len(ci.scaffolds) < 0.20:
            _log("    donor[%d] SKIP paralog signature "
                 "(only %d/%d scaffolds non-overlapping)",
                 di, len(scaff_mems), len(ci.scaffolds))
            continue

        if wall_positions and cand_gpos is not None:
            strand_walls = wall_positions.get(
                cand_rec.parent, {}).get(module_strand, [])
            if strand_walls:
                scaff_mems = [
                    s for s in scaff_mems
                    if _no_wall(s, cand_gpos, cand_rec.parent,
                                strand_walls)]
                if not scaff_mems:
                    _log("    donor[%d] SKIP wall enforcement", di)
                    continue

        pre_mono = len(scaff_mems)
        scaff_mems = _check_monotonicity(cand_rec, scaff_mems, module_strand)
        if not scaff_mems:
            _log("    donor[%d] SKIP monotonicity (%d -> 0)", di, pre_mono)
            continue

        cand_min_col = min(cand_coords)
        cand_max_col = max(cand_coords)
        progr_failed = False
        for s in scaff_mems:
            if not s.seq_data_coords or s.genomic_start is None:
                continue
            if module_strand == "-":
                downstream = s.genomic_start < cand_gpos
            else:
                downstream = s.genomic_start > cand_gpos
            # Short-circuit on cached extents: most scaffolds either fall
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
                _log("    donor[%d] SKIP scaffold %s failed progression "
                     "(%.1f%% violating)",
                     di, s.node,
                     100 * violating / s_total)
                progr_failed = True
                break
        if progr_failed:
            continue

        # Body-internal cassette guard: cand must cover at least 70%
        # of the territory the donor scaffolds it displaces. By here,
        # scaff_mems is the final set going into the merge; anything
        # in same_strand not in scaff_mems was dropped (overlap filter,
        # wall, monotonicity, progression). Aggregate cand-coverage
        # (rather than per-scaffold) lets a partial-cassette alt that
        # genuinely misses one of several scaffolds still merge, while
        # rejecting extreme-truncation cands that pass the N-anchor
        # check but cover too little of the displaced region.
        dropped = [s for s in same_strand if s not in scaff_mems]
        if dropped:
            dropped_coords = set().union(
                *(s.seq_data_coords for s in dropped))
            if dropped_coords:
                cand_cov_frac = (len(dropped_coords & cand_coords)
                                 / len(dropped_coords))
                if cand_cov_frac < 0.70:
                    _log("    donor[%d] SKIP body-internal cand "
                         "(cand covers %.0f%% of %d dropped cols)",
                         di, 100 * cand_cov_frac, len(dropped_coords))
                    continue

        scaff_coords = set().union(*(s.seq_data_coords for s in scaff_mems))

        if cand_gpos is not None:
            scaff_gpos = [s.genomic_start for s in scaff_mems
                          if s.genomic_start is not None]
            if scaff_gpos:
                avg_scaff_gpos = sum(scaff_gpos) / len(scaff_gpos)
                if module_strand == "-" and avg_scaff_gpos > cand_gpos:
                    _log("    donor[%d] SKIP genomic direction "
                         "(- strand, avg_scaff=%.0f > cand=%.0f)",
                         di, avg_scaff_gpos, cand_gpos)
                    continue
                if module_strand == "+" and avg_scaff_gpos < cand_gpos:
                    _log("    donor[%d] SKIP genomic direction "
                         "(+ strand, avg_scaff=%.0f < cand=%.0f)",
                         di, avg_scaff_gpos, cand_gpos)
                    continue

        ms_ov = len(cand_coords & scaff_coords)
        if ms_ov / max(1, min(len(cand_coords), len(scaff_coords))) >= 0.50:
            _log("    donor[%d] SKIP module/scaffold overlap=%.3f >= 0.50",
                 di, ms_ov / max(1, min(len(cand_coords), len(scaff_coords))))
            continue

        combined_cov = (
            len((cand_coords | scaff_coords) & ref_coords)
            / median_ref_length)
        if combined_cov <= cand_cov:
            _log("    donor[%d] SKIP no coverage improvement "
                 "(combined=%.3f <= cand=%.3f)", di, combined_cov, cand_cov)
            continue

        _log("    donor[%d] ACCEPT dist=%d cov=%.3f scaffolds=%s",
             di, dist, combined_cov,
             "; ".join(s.node for s in scaff_mems))

        if dist < best_dist:
            best_dist = dist
            best_donor = di
            best_scaff_nodes = {s.node for s in scaff_mems}
            best_scaff_members = scaff_mems
            best_cov = combined_cov

    if (nearest_eligible_dist is not None
            and best_donor is not None
            and best_dist > nearest_eligible_dist):
        return None, None, None, 0.0

    return best_donor, best_scaff_nodes, best_scaff_members, best_cov


# ---------------------------------------------------------------------------
# Pass 2 - cluster info & candidate construction (role-filter only)
# ---------------------------------------------------------------------------

# Minimum MSA-col gap between a "scaffold" and the body for the scaffold
# to count as a real constitutive (N-/C-term) exon rather than a body-
# fragment that's just a split-alignment continuation of the body.  Below
# this threshold the scaffold's MSA range is effectively continuous with
# the body's range -- the cluster is structurally one block alignment
# split into multiple records, not body + distinct constitutive exons.
_MIN_SCAFFOLD_MSA_GAP = 15


def _msa_range_gap(rec_a, rec_b):
    """Return the MSA-col gap between two records' span ranges.

    Returns the integer gap (0 if abutting) when the spans are
    disjoint.  Returns None when the spans overlap -- the records
    aren't a clean adjacent split, they share MSA territory.

    Body-fragment detection only fires for span-disjoint pairs with
    a small gap; span-overlapping members are real scaffolds (their
    alignments cover overlapping MSA, even if data_cols are mostly
    distinct).
    """
    if rec_a.end <= rec_b.start:
        return rec_b.start - rec_a.end
    if rec_b.end <= rec_a.start:
        return rec_a.start - rec_b.end
    return None


def _build_cluster_info(cluster_results, large_thresh):
    """Project each ``ClusterResult`` onto a ``ClusterInfo`` using roles.

    Cassette members are excluded from module/scaffold consideration -
    they are mutually-exclusive alternatives, not tiling pieces.  The
    module is the largest ``role=='extending'`` member when its column
    count reaches ``large_thresh``; scaffolds are the remaining
    extending members whose overlap with the largest is below 0.70.

    Body-fragment scaffolds are filtered out.  A "scaffold" candidate
    whose MSA range is essentially continuous with the body's range
    (gap < ``_MIN_SCAFFOLD_MSA_GAP``) is a split-alignment continuation
    of the same protein region, not a distinct constitutive exon.  Such
    members stay in ``ci.members`` but are excluded from ``ci.scaffolds``
    so the cluster routes as a module-only candidate (synthesizing all
    members) rather than as a "complete gene + scaffolds" donor.
    """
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

        scaffolds = []
        body_fragments = []
        if len(recs) > 1:
            for r in recs:
                if r is largest and is_module:
                    continue
                if r is largest:
                    scaffolds.append(r)
                    continue
                ov = len(r.seq_data_coords & largest.seq_data_coords)
                if ov / max(1, len(r.seq_data_coords)) >= 0.70:
                    continue
                # Distinct-from-body MSA range: real constitutive scaffold.
                # Body-fragment detection: scaffold's span is disjoint
                # from the body's span (no MSA overlap) and the gap
                # between them is small -- a clean split-alignment
                # continuation of the body in MSA, not a distinct
                # constitutive exon.  Span-overlapping members are kept
                # as real scaffolds even if their data_cols overlap is
                # below 70%.
                if is_module:
                    gap = _msa_range_gap(r, largest)
                    # Body-fragment if the candidate is body-class sized
                    # (>=25% of body) AND MSA-adjacent (gap<15).  Small
                    # flanking scaffolds with small MSA gaps are real
                    # downstream exons; body-class pieces with small gaps
                    # are tile-pieces of the body.
                    is_close = gap is not None and gap < _MIN_SCAFFOLD_MSA_GAP
                    is_body_sized = (len(r.seq_data_coords)
                                     >= len(largest.seq_data_coords) * 0.25)
                    if is_close and is_body_sized:
                        body_fragments.append(r)
                        continue
                    # Pass 2 routes N-terminal-isoform candidates; their
                    # scaffolds must lie positionally downstream of the
                    # body (end past the body's end).  A candidate whose
                    # MSA range ends at or before the body's end is a
                    # tile-piece sitting in the body slot, not a real
                    # downstream-flanking scaffold.
                    if r.end <= largest.end:
                        body_fragments.append(r)
                        continue
                scaffolds.append(r)

            if not is_module and not scaffolds:
                scaffolds = list(recs)

        ci_idx = len(info)
        member_names = "; ".join(sorted(r.node for r in recs))
        scaff_names = "; ".join(sorted(s.node for s in scaffolds))
        frag_names = "; ".join(sorted(f.node for f in body_fragments))
        _log("cluster[%d] members=%d (%s) is_module=%s "
                "scaffolds=%d (%s) body_fragments=%d (%s)",
                ci_idx, len(recs), member_names, is_module,
                len(scaffolds), scaff_names or "none",
                len(body_fragments), frag_names or "none")

        info.append(ClusterInfo(recs, all_ids,
                                largest, scaffolds, is_module,
                                strand_coords))
    return info


def _is_body_array(ci, median_ref_length, large_thresh):
    """Return True if the cluster is a borderline body-array.

    A body-array looks like "module + scaffolds" structurally
    (``is_module`` and there are non-overlapping members) but is
    really one isoform's body composed of body-class exons with no
    truly small constitutive C-/N-term scaffold.  The largest member
    is only modestly above the sub-gene cap (< 0.55 * median_ref) and
    every member is at least half the sub-gene cap; clusters with at
    least one small constitutive scaffold (< half the cap) fail this
    test and are treated as complete genes.

    Marked candidates are routed through alt-splice as a synthetic
    tiling candidate so they can find a donor that supplies the
    missing scaffolds.
    """
    if not ci.is_module or len(ci.members) < 2:
        return False
    if len(ci.largest.seq_data_coords) >= median_ref_length * 0.55:
        return False
    body_floor = large_thresh * 0.50
    return all(len(r.seq_data_coords) >= body_floor for r in ci.members)


def _build_candidate(source, ci, rec, ids, cov, parents,
                     exclude_donor, original_nodes=None,
                     is_tiling=False, is_tiled_module=False,
                     is_body_array=False):
    """Build a candidate dict with a consistent key set."""
    cand = {
        "source": source,
        "cluster_idx": ci,
        "rec": rec,
        "ids": ids,
        "cov": cov,
        "parents": parents,
        "exclude_donor": exclude_donor,
    }
    if original_nodes is not None:
        cand["original_nodes"] = original_nodes
    if is_tiling:
        cand["is_tiling"] = True
    if is_tiled_module:
        cand["is_tiled_module"] = True
    if is_body_array:
        cand["is_body_array"] = True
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

        if c.is_module and not c.scaffolds:
            if len(c.members) > 1:
                # Multi-member with a real module piece + body-fragment
                # continuations (split-alignment pieces of the same
                # protein region).  Synthesize so all columns are used
                # in donor matching.  Marked as a "tiled module" so the
                # tiling restriction (which constrains true small-piece
                # tiling from skipping over intervening clusters) does
                # not apply -- the synth contains a real module piece,
                # so reaching across cluster gaps for a donor is not
                # the same risk shape as multi/Novel-style sub-module
                # tiling.
                synth = _make_synthetic_rec(c.members, c.largest)
                candidates.append(_build_candidate(
                    "cluster", ci, synth, c.ids, cr.coverage,
                    parents, ci,
                    original_nodes={m.node for m in c.members},
                    is_tiled_module=True))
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
            # Borderline body-array: looks like "module + scaffolds"
            # because the largest member is just over the sub-gene cap,
            # but every member is body-class (no small constitutive
            # scaffold).  Route as a tiling candidate so Pass 2 can
            # alt-splice-merge the array with a donor that supplies the
            # missing C-/N-term scaffolds.
            synth = _make_synthetic_rec(c.members, c.largest)
            candidates.append(_build_candidate(
                "cluster", ci, synth, c.ids, cr.coverage,
                parents, ci,
                original_nodes={m.node for m in c.members},
                is_body_array=True))
            _log("  CANDIDATE cluster[%d] body-array (%s) "
                 "synth=%d cols, cov=%.3f",
                 ci, "; ".join(m.node for m in c.members),
                 len(synth.seq_data_coords), cr.coverage)

        elif not c.is_module and len(c.members) > 1:
            # Tiling: union of sub-module members. Small unions (below
            # large_thresh) are allowed in too; the tiling restriction
            # in _pass2 limits them to their nearest cluster, and the
            # body-internal guard in _find_best_donor catches merges
            # that would strand donor MSA territory.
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
            if c.is_module and c.scaffolds:
                _log("  SKIP cluster[%d] module+scaffolds (complete gene)", ci)
            elif not c.is_module and len(c.members) == 1:
                _log("  SKIP cluster[%d] singleton sub-module (%s, %d cols)",
                     ci, c.largest.node,
                     len(c.largest.seq_data_coords))

    # Kicked singletons.  is_kicked=True in _find_best_donor restricts
    # each one to its nearest eligible donor as a safety net.  Sorted
    # for deterministic candidate order since p1_kicks is a set.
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
    """Find alt-splice modules and pair them with donor scaffolds.

    Returns ``(alt_results, alt_isoforms, merged_indices, merged_to_donor,
    merged_scaffolds)``.

    - ``alt_results``: list of new ``ClusterResult`` objects representing
      alt-splice merges.
    - ``alt_isoforms``: ``IsoformRow`` list emitted for the merges.
    - ``merged_indices``: set of Pass 1 cluster indices consumed.
    - ``merged_to_donor``: ``{consumed_idx: donor_idx}`` mapping for
      isoform re-parenting.
    - ``merged_scaffolds``: ``{consumed_idx: set[node]}`` of scaffolds
      paired with each consumed cluster, for chained re-parenting.
    """
    large_thresh = median_ref_length * 0.40
    _log("[%s] large_thresh=%.1f (median_ref=%.1f)", gene, large_thresh,
         median_ref_length)

    alt_results = []
    alt_isoforms = []
    merged_indices = set()
    merged_to_donor = {}
    merged_scaffolds = {}

    info = _build_cluster_info(cluster_results, large_thresh)

    # Donor eligibility: a cluster qualifies as a donor only if it
    # looks like a real (possibly fragmented) body. Two paths:
    #   (a) >=3 members -- structurally complex enough to be a real
    #       fragmented body even if individual members are small
    #   (b) coverage >= 0.50 -- a full or near-full body even with
    #       fewer members (e.g. an is_module=True module with one
    #       large piece)
    # 2-member tiling clusters with low coverage are typically random
    # adjacent fragments that pair spuriously with nearby kicks.
    donors = [ci for ci in range(len(cluster_results))
              if info[ci] is not None
              and info[ci].scaffolds
              and (len(info[ci].members) >= 3
                   or cluster_results[ci].coverage >= 0.50)]

    _log("[%s] PASS2 donors=%d", gene, len(donors))

    candidates = _build_candidates(
        cluster_results, info, p1_kicks, node_to_rec,
        ref_coords, median_ref_length, large_thresh)

    # Seed isoform counters from Pass 1 IsoformRows so that Pass 2
    # suffixes never collide with existing _N isoform rows
    # (e.g. from MXE expansion in the first pass).
    donor_iso_count = _seed_iso_counts(
        iso for cr in cluster_results for iso in cr.isoform_rows)

    # Body-outward processing order for tiling cluster cands: on +
    # strand the body sits at high cluster_idx (cassettes are id-lower);
    # on - strand the body is at low cluster_idx. Processing closest-to-
    # body first lets each successive cassette resolve its nearest-by-id
    # cluster to the already-merged donor (whose ids absorb the merged
    # cassette's), cascading outward through the cassette array.
    # Kicks and other sources stay in their original order.
    def _cand_sort_key(c):
        if not c.get("is_tiling"):
            return (0, 0)
        strand = c["rec"].strand
        idx = c.get("cluster_idx", 0)
        return (1, -idx if strand == "+" else idx)
    candidates.sort(key=_cand_sort_key)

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

        eligible_donors = [di for di in donors
                           if di != cand["exclude_donor"]]

        # Tiling-exon candidates must pair with their nearest same-strand
        # neighbor cluster.  Body-array and tiled-module candidates are
        # exempt: their synth contains a real module piece (or full body
        # coverage), so reaching across intervening clusters to find a
        # donor is not the same risk shape as small-piece tiling.
        #
        # Direction matters: on + strand the body sits at higher
        # cluster_idx than N-terminal cassettes (Pass 1 indexes
        # genomically), on - strand at lower. We only consider clusters
        # in the body direction so that a cassette's siblings on the
        # wrong-side-of-body don't sibling-lock the search. Processing
        # body-outward (descending idx on +, ascending on -) plus
        # absorbing merged ids into the donor lets the cascade walk
        # outward through the cassette array.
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
                if cand_strand == "+" and ci_other <= cand_idx_local:
                    continue
                if cand_strand == "-" and ci_other >= cand_idx_local:
                    continue
                c_other = info[ci_other]
                if c_other is None:
                    continue
                if not (cand_parents & {m.parent for m in c_other.members}):
                    continue
                if not any(m.strand == cand_strand for m in c_other.members):
                    continue
                d = get_min_distance(cand_ids_set, c_other.ids)
                if d < nearest_dist:
                    nearest_dist = d
                    nearest_ci = ci_other
            if nearest_ci is not None and nearest_ci in eligible_donors:
                eligible_donors = [nearest_ci]
                _log("    tiling: nearest_ci=%d is donor, restricting",
                     nearest_ci)
            else:
                _log("    tiling: nearest_ci=%s not a donor -> SKIP",
                     nearest_ci)
                continue

        _log("    eligible_donors=%s", eligible_donors)
        best_donor, best_scaff_nodes, best_scaff_members, best_cov = (
            _find_best_donor(
                rec, cand["ids"], cand["cov"], rec.strand,
                eligible_donors, info, ref_coords, median_ref_length,
                max_id_distance, cand["parents"],
                wall_positions=wall_positions,
                is_kicked=(cand["source"] == "kicked"),
            )
        )

        if best_donor is None:
            _log("    -> NO DONOR FOUND")
            continue

        cand_nodes = cand.get("original_nodes", {rec.node})
        new_nodes = cand_nodes | best_scaff_nodes
        new_ids = set()
        cand_members = []
        for n in cand_nodes:
            nr = node_to_rec.get(n)
            if nr is not None:
                new_ids.update(nr.ids)
                cand_members.append(ClusterMember(nr, "extending"))
        for s in best_scaff_members:
            new_ids.update(s.ids)
            cand_members.append(ClusterMember(s, "extending"))

        iso_num = donor_iso_count.get(best_donor, 0) + 1
        donor_iso_count[best_donor] = iso_num

        sorted_node_names = sorted(_bare(n) for n in new_nodes)
        iso_row = IsoformRow(
            gene=gene,
            cluster_index=best_donor,
            isoform_suffix=iso_num,
            count=len(cand_nodes) + len(best_scaff_members),
            coverage=best_cov,
            ambiguous_positions=0,
            ambiguous_fraction=0.0,
            nodes=sorted_node_names,
            pseudo_tag="",
            label="N-terminal",
        )
        alt_isoforms.append(iso_row)

        alt_results.append(ClusterResult(
            members=cand_members,
            id_range=(min(new_ids), max(new_ids)),
            coverage=best_cov,
            cassette_groups=[],
            isoform_rows=[iso_row],
        ))

        if cand["source"] == "cluster":
            merged_indices.add(cand["cluster_idx"])
            merged_to_donor[cand["cluster_idx"]] = best_donor
            merged_scaffolds[cand["cluster_idx"]] = best_scaff_nodes
            # Absorb the cassette's ids into the donor's so subsequent
            # tiling cands processed body-outward see the donor as the
            # nearest cluster.
            absorbed = info[cand["cluster_idx"]]
            if absorbed is not None and info[best_donor] is not None:
                info[best_donor].ids.update(absorbed.ids)

        if "original_nodes" in cand:
            label = "+".join(sorted(cand["original_nodes"]))
        else:
            label = rec.node
            if cand["source"] == "kicked":
                label += " (kicked)"
        _log("[%s] ALT_SPLICE %s + scaffolds "
             "from cluster[%d] cov=%.3f iso=%d_%d",
             gene, label, best_donor, best_cov, best_donor, iso_num)

    return (alt_results, alt_isoforms, merged_indices,
            merged_to_donor, merged_scaffolds)


# ---------------------------------------------------------------------------
# Isoform-row post-processing (replaces former CSV string surgery)
# ---------------------------------------------------------------------------

def _reparent_kept_isoforms(p1_isoforms, merged_to_donor):
    """Drop base rows of consumed clusters; re-parent their child isoforms."""
    if not merged_to_donor:
        return list(p1_isoforms)
    kept = []
    for iso in p1_isoforms:
        if iso.cluster_index in merged_to_donor:
            if iso.isoform_suffix is None:
                # Base row of a consumed cluster - dropped entirely
                # because the alt-splice merge supersedes it.
                continue
            kept.append(replace(
                iso, cluster_index=merged_to_donor[iso.cluster_index],
            ))
        else:
            kept.append(iso)
    return kept


def _reparent_alt_isoforms(alt_isoforms, merged_to_donor, merged_scaffolds,
                            node_to_rec, ref_coords, median_ref_length,
                            donor_iso_count, gene):
    """Re-parent alt isoforms whose donor cluster was itself consumed.

    When an alt-splice row was emitted with ``cluster_index`` equal to a
    donor that was later consumed by another alt-splice merge, the row
    needs to be re-parented to the new donor and recombined with the
    new donor's scaffolds.  Rebuilds the IsoformRow with combined node
    set, refreshed coverage, and a fresh suffix under the new donor.
    """
    if not merged_to_donor:
        return list(alt_isoforms)

    fixed = []
    for iso in alt_isoforms:
        if iso.cluster_index not in merged_to_donor:
            fixed.append(iso)
            continue

        old_base = iso.cluster_index
        new_base = merged_to_donor[old_base]
        new_scaff = merged_scaffolds.get(old_base, set())

        if not new_scaff:
            fixed.append(iso)
            continue

        # node_to_rec key format depends on whether the source headers
        # carried a ``NODE_`` prefix.  iso.nodes are always bare;
        # new_scaff carries the original ClusterRec.node format
        # (prefixed or not, matching node_to_rec's keys).  Resolve
        # each name through node_to_rec by trying both forms so we
        # tolerate either convention.
        def _resolve(name):
            r = node_to_rec.get(name)
            if r is not None:
                return r
            if name.startswith("NODE_"):
                return node_to_rec.get(name.removeprefix("NODE_"))
            return node_to_rec.get(f"NODE_{name}")

        # Union of bare node names for the new IsoformRow.
        bare_nodes = {_bare(n) for n in iso.nodes} | {_bare(n) for n in new_scaff}

        all_coords = set()
        for nd in iso.nodes:
            r = _resolve(nd)
            if r is not None:
                all_coords.update(r.seq_data_coords)
        for nd in new_scaff:
            r = _resolve(nd)
            if r is not None:
                all_coords.update(r.seq_data_coords)
        combined_cov = (
            len(all_coords & ref_coords) / median_ref_length
            if median_ref_length else 0.0
        )

        n_iso = donor_iso_count.get(new_base, 0) + 1
        donor_iso_count[new_base] = n_iso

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
        ))
    return fixed


def _renumber_isoforms(isoforms):
    """Sort isoform rows under their base row and renumber sequentially.

    Mutates each ``IsoformRow.cluster_index`` so they are dense integers
    in row order.  Returns the list (sorted, mutated in place).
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
     merged_to_donor, merged_scaffolds) = _pass2(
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
    kept_isoforms = _reparent_kept_isoforms(p1_isoforms, merged_to_donor)

    # If alt-splice donor itself was consumed, the alt rows need
    # re-parenting and recombining with the new donor's scaffolds.
    donor_iso_count = _seed_iso_counts(kept_isoforms + alt_isoforms)
    final_alt_isoforms = _reparent_alt_isoforms(
        alt_isoforms, merged_to_donor, merged_scaffolds,
        node_to_rec, ref_coords_set, median_ref_length,
        donor_iso_count, gene,
    )

    all_isoforms = kept_isoforms + final_alt_isoforms
    _renumber_isoforms(all_isoforms)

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
