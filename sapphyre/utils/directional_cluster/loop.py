"""Main per-strand clustering pass (``cluster_ids``)."""

from .core import (
    _dbg, debug_enabled, get_min_distance, _bare, ClusterMember,
    _at_frontier_position, _lookahead_extends_walk, _has_wall_between,
    _is_contained_fragment, _has_paralog_overlap, _find_containment,
    _container_overhang, _data_block_summary, _is_pseudogenic_fragment,
    _tiling_fragment_partner,
    _SUB_GENE_FRACTION, _CONTAINMENT_EDGE_TOL,
)
from .detection import (
    classify_candidate, _is_module_of_any, _module_partners,
    _log_decisive_rescue, _assign_module_slot,
)
from .emit import finalize_cluster


# ==========================================================================
# Main per-strand pass
# ==========================================================================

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
    # Frontier-spike eviction is skipped on tiny clusters, where a
    # disjoint frontier is more likely real structure than a stray.
    _MIN_SPIKE_EVICT_MEMBERS = 4
    # A spike jumps a large MSA distance past its predecessor; a normal
    # exon boundary abuts it. Fraction of max_gap the jump must exceed.
    _SPIKE_GAP_FRACTION = 0.25
    # PATH-A spike guard: rec must start this far (fraction of max_gap) past the
    # frontier's end to count as jumped-ahead. A contiguous next exon abuts the
    # frontier (small gap) and must NOT be held; only a record that skipped a
    # real span is a spike. Smaller than _SPIKE_GAP_FRACTION because it gates
    # against an exon-scale gap, not a whole predecessor jump.
    _SPIKE_MIN_FRONTIER_GAP_FRACTION = 0.1
    # Stray skip-in-place: a single out-of-order record behind the frontier,
    # fully contained and tiny, is held aside instead of breaking the cluster.
    _STRAY_MIN_OVERLAP = 0.95
    # Max fraction of the alignment (via max_gap ~ 0.5*aln) a stray may span.
    _STRAY_SIZE_FRACTION = 0.10
    # Tandem-copy vs stray discriminator. A candidate that restarts at the gene
    # origin behind the frontier is a second copy (not a stray) when its genomic
    # jump from the frontier is at least this fraction of the cluster's own
    # genomic span -- a whole gene-copy away. A fraction, not an absolute
    # "jump > span" edge, keeps the split off knife-edges (target tandem ~1.0;
    # pseudogenic stray ~0.1).
    _COPY_BOUNDARY_SPAN_FRACTION = 0.5
    # Intron-split tiling-fragment rescue: min cluster overlap for a partial
    # module half to be treated as an in-array tile rather than a break.
    _TILING_MIN_OVERLAP = 0.90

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
        held_seeds = []
        held_stray = None         # the ONE stray held for the current cluster

        def start(rec):
            nonlocal members_meta, current_indices, current_direction
            nonlocal cluster_coords, last_rec, held_stray
            held_stray = None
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
            # Path A/C extensions ("extending") always advance the frontier. A
            # module is an alternative at the current locus. Keep the current
            # (wider) frontier ONLY when the module is IN-BAND -- it shares data
            # columns with the frontier -- AND narrower, so a narrow array
            # variant (e.g. an intron-split half-tile) can't retreat the
            # frontier and make the next full-width alternative read as
            # out-of-monotonicity. A module that is OUT of the frontier's band
            # (disjoint) still moves the frontier, so an out-of-order spike
            # accepted just before it cannot pin the frontier ahead of the walk
            # and strand the in-order records that follow.
            if (role == "module" and last_rec is not None
                    and rec.seq_data_coords & last_rec.seq_data_coords
                    and rec.max_data_col is not None
                    and last_rec.max_data_col is not None
                    and rec.max_data_col <= last_rec.max_data_col):
                pass  # keep the wider in-band frontier
            else:
                last_rec = rec

        def break_and_seed(rec):
            nonlocal cluster_index, held_stray
            cluster_index = finalize_cluster(
                cluster_index, members_meta, current_indices, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )
            # A stray held during the just-closed cluster's walk that this
            # breaking record continues forward was the head of the copy now
            # breaking off: let it seed the new cluster ("the held sequence
            # qualifies to start a cluster") instead of being orphaned.
            pending = held_stray
            if (pending is not None
                    and pending.parent == rec.parent
                    and pending.max_data_col is not None
                    and rec.min_data_col is not None
                    and rec.min_data_col > pending.max_data_col):
                start(pending)
                accept(rec, role="extending",
                       direction=current_direction or "forward")
                _dbg("  RESTORE held stray %s as copy head; %s continues it",
                     _bare(pending.node), _bare(rec.node))
                return
            if pending is not None:
                held_seeds.append(pending)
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

        def _try_spike_eviction(rec, current_rec, idx):
            """Last-resort rescue at a monotonicity break. If the frontier
            is a lone out-of-order spike, un-accept it and re-test the
            candidate; commit the eviction ONLY if the candidate is then
            admitted as a module. Otherwise restore the spike. Returns the
            evicted spike (to seed its own cluster) or None."""
            if (len(members_meta) < _MIN_SPIKE_EVICT_MEMBERS
                    or not accept_snapshots):
                return None
            prev_last = accept_snapshots[-1]["prev_last_rec"]
            # Spike: frontier disjoint (data cols) from BOTH the candidate
            # and its own predecessor, and sub-gene sized. A real distal
            # exon abuts its predecessor; a substantial disjoint record is
            # a tandem-array member, not a stray fragment.
            fc = current_rec.seq_data_coords
            if (prev_last is None or fc & rec.seq_data_coords
                    or fc & prev_last.seq_data_coords):
                return None
            if (median_ref_length is not None
                    and len(fc) >= median_ref_length * _SUB_GENE_FRACTION):
                return None
            # Require a real MSA gap, not mere disjointness: a contiguous
            # exon boundary (a few cols) is not a spike; an out-of-order
            # fragment sits a large fraction of the alignment past its
            # predecessor.
            if current_rec.min_data_col > prev_last.max_data_col:
                spike_gap = current_rec.min_data_col - prev_last.max_data_col
            else:
                spike_gap = prev_last.min_data_col - current_rec.max_data_col
            if spike_gap <= max_gap * _SPIKE_GAP_FRACTION:
                return None
            spike = _undo_last_accept()
            if spike is not current_rec:
                if spike is not None:
                    accept(spike, role="extending",
                           direction=current_direction or "forward")
                return None
            # TRY: re-test the candidate against the restored frontier.
            # Keep the eviction only if it now joins as a module; a
            # candidate that still breaks means the spike was a real member.
            members_now = [m.rec for m in members_meta]
            _rext, r_ov, r_dir, r_m = classify_candidate(
                rec, members_now, cluster_coords, last_rec,
                current_direction, max_gap, max_candidate_overlap,
                min_new_fraction, min_new_coverage, median_ref_length,
            )
            established = {
                id(m.rec) for m in members_meta if m.module_slot is not None
            }
            module_geom = r_ov and _is_module_of_any(
                rec, members_now, median_ref_length,
                established_recs=established, ref_columns=ref_columns)
            gate = (r_dir is not None
                    or _at_frontier_position(rec, last_rec)
                    or not r_m["has_new_content"])
            if module_geom and (gate or _lookahead_extends_walk(
                    rec, idx, strand_ids, last_rec, max_id_distance)):
                accept(rec, role="module", direction=current_direction)
                return spike
            # Not admitted: restore the spike, report no eviction.
            accept(spike, role="extending",
                   direction=current_direction or "forward")
            return None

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
            if debug_enabled():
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
            # MXE re-entry: a cassette alternative restarts at the array's
            # left edge so it reads as behind the frontier, which after a
            # tiled alternative is only the tail tile. module_geom already
            # proves backbone monotonicity, upstream anchor, sub-gene cap.
            gate_passed = (direction is not None or at_frontier
                           or not metrics["has_new_content"])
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
                spike_next = (
                    strand_ids[idx + 1] if idx + 1 < len(strand_ids) else None
                )
                # Out-of-order spike: rec is disjoint-ahead of the cluster, yet
                # its gstart-successor (spike_next) continues the current
                # frontier. Two things must hold for rec to be a spike rather
                # than a legitimate record:
                #   * shifted strictly downstream of spike_next (starts AND ends
                #     past it) -- not a module alternative co-located in
                #     spike_next's slot, which shares its start/end columns;
                #   * jumped a real span past the frontier -- rec starts more
                #     than an exon-scale gap beyond the frontier's end. A
                #     contiguous next exon abuts the frontier (small gap) and its
                #     gstart-successor may be a co-located tandem revisit; that
                #     is a normal continuation, not a spike, and is NOT held.
                # Together these tolerate a spike overlapping its successor's
                # tail (unlike strict disjointness) while excluding both
                # co-located alternatives and contiguous continuations.
                if (len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                        and not (rec.seq_data_coords & cluster_coords)
                        and spike_next is not None
                        and spike_next.parent == current_rec.parent
                        and (current_rec.seq_data_coords
                             & spike_next.seq_data_coords)
                        and spike_next.min_data_col < rec.min_data_col
                        and spike_next.max_data_col < rec.max_data_col
                        and rec.min_data_col - current_rec.max_data_col
                        > max_gap * _SPIKE_MIN_FRONTIER_GAP_FRACTION):
                    held_seeds.append(rec)
                    _dbg("  => SKIP spike %s (jumped ahead; next %s continues "
                         "frontier MSA %d-%d, not it; held as seed)",
                         rec_name, _bare(spike_next.node),
                         current_rec.start, current_rec.end)
                    continue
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
                                        exclude_rec=current_rec,
                                        median_ref_length=median_ref_length):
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
                    container_rec, ctn_dir, ratio, ctn_exact = ctn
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
                        if debug_enabled():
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
                        elif has_upstream and (ctn_exact
                                or _lookahead_extends_walk(
                                    rec, idx, strand_ids, current_rec,
                                    max_id_distance)):
                            # Near-identical copies (exact=False) only join as
                            # a module if their forward chain pushes the cluster
                            # into new columns; a full paralog re-covers and is
                            # refused (falls through to break_and_seed).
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
                    # A candidate that overlaps the cluster, adds nothing new,
                    # and sits behind the frontier is one of two things: a new
                    # tandem gene copy restarting at the N-terminal origin, or a
                    # pseudogenic stray. BOTH restart near the origin and
                    # re-cover already-clustered columns, so position alone
                    # cannot separate them. The discriminator is the genomic
                    # jump from the frontier as a FRACTION of the cluster's own
                    # genomic span: a second copy sits ~one whole gene-length
                    # away (fraction ~1); a stray is an intron-scale hop
                    # (fraction << 1). One decision handles both.
                    behind_frontier = (
                        rec.min_data_col is not None
                        and current_rec.min_data_col is not None
                        and rec.min_data_col < current_rec.min_data_col
                    )
                    stray_or_copy = (
                        len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                        and metrics["candidate_overlap"] >= _STRAY_MIN_OVERLAP
                        and not metrics["has_new_content"]
                        and behind_frontier
                    )
                    if stray_or_copy:
                        member_gstarts = [
                            m.rec.genomic_start for m in members_meta
                            if m.rec.genomic_start is not None
                        ]
                        cluster_gspan = (
                            max(member_gstarts) - min(member_gstarts)
                            if member_gstarts else 0
                        )
                        gstart_jump = (
                            abs(current_rec.genomic_start - rec.genomic_start)
                            if (current_rec.genomic_start is not None
                                and rec.genomic_start is not None) else 0
                        )
                        jump_fraction = (
                            gstart_jump / cluster_gspan
                            if cluster_gspan > 0 else 0.0
                        )
                        member_min_cols = [
                            m.rec.min_data_col for m in members_meta
                            if m.rec.min_data_col is not None
                        ]
                        cluster_min_col = (
                            min(member_min_cols) if member_min_cols else None
                        )
                        # Origin restart: data ends before the frontier begins
                        # and begins at the cluster's own N-terminus. Necessary
                        # for BOTH a copy and an origin-mapped stray; the jump
                        # fraction below is what tells them apart.
                        origin_restart = (
                            rec.max_data_col is not None
                            and rec.max_data_col < current_rec.min_data_col
                            and cluster_min_col is not None
                            and rec.min_data_col
                            <= cluster_min_col + _CONTAINMENT_EDGE_TOL
                        )
                        # A forward walk must continue from rec itself (not the
                        # current cluster) for it to be a new copy's seed; a
                        # genuine stray has no continuation.
                        next_continues_rec = False
                        if (next_rec is not None
                                and next_rec.parent == current_rec.parent):
                            next_continues_rec, _, _, _ = classify_candidate(
                                next_rec, [rec], rec.seq_data_coords, rec,
                                "forward", max_gap, max_candidate_overlap,
                                min_new_fraction, min_new_coverage,
                                median_ref_length,
                            )
                        # Second tandem copy: origin restart, a whole
                        # gene-copy's genomic distance past the frontier, and a
                        # forward walk continuing from it. Close this copy and
                        # seed the new one so its head, body, and tail cluster
                        # together instead of the head being skip-kicked and the
                        # body absorbed as modules of the first copy.
                        if (origin_restart
                                and jump_fraction >= _COPY_BOUNDARY_SPAN_FRACTION
                                and next_continues_rec):
                            _dbg("  => TANDEM-COPY BOUNDARY %s (origin restart "
                                 "%d<%d, gstart jump %d = %.2f of cluster span "
                                 "%d; %s continues new copy) -- seed new copy",
                                 rec_name, rec.max_data_col,
                                 current_rec.min_data_col, gstart_jump,
                                 jump_fraction, cluster_gspan,
                                 _bare(next_rec.node))
                            break_and_seed(rec)
                            continue
                        # Otherwise an intron-scale hop that re-covers clustered
                        # columns and adds nothing: a pseudogenic stray. The
                        # stray hold carries at most ONE node. A second
                        # consecutive stray means these are not strays but a new
                        # copy: break so the held node seeds the new cluster and
                        # this record continues it.
                        if (len(rec.seq_data_coords)
                                < max_gap * _STRAY_SIZE_FRACTION):
                            if held_stray is None:
                                held_stray = rec
                                _dbg("  => HOLD stray %s (one held; a break or a "
                                     "2nd stray promotes it to a copy seed)",
                                     rec_name)
                                continue
                            # A second stray that continues the held one forward
                            # is the body of a copy whose head is being held:
                            # break so the held head seeds the new copy and this
                            # record continues it. An unrelated second stray just
                            # displaces the first (still hold ONE); the displaced
                            # one is orphaned like any lone stray.
                            if (held_stray.parent == rec.parent
                                    and held_stray.max_data_col is not None
                                    and rec.min_data_col is not None
                                    and rec.min_data_col
                                    > held_stray.max_data_col):
                                _dbg("  => STRAY OVERFLOW %s: continues held %s; "
                                     "held seeds a new copy",
                                     rec_name, _bare(held_stray.node))
                                break_and_seed(rec)
                                continue
                            prev = held_stray
                            held_stray = rec
                            held_seeds.append(prev)
                            _dbg("  => stray %s displaces held %s (unrelated; "
                                 "one held)", rec_name, _bare(prev.node))
                            continue
                    # Frontier may be a lone out-of-order spike. TRY evicting
                    # it; commit only if the candidate is admitted afterward.
                    spike = _try_spike_eviction(rec, current_rec, idx)
                    if spike is not None:
                        held_seeds.append(spike)
                        _dbg("  => EVICT frontier spike %s; %s admitted "
                             "as module", _bare(spike.node), rec_name)
                        continue
                    _dbg("  => PATH B reject %s -- direction-incompatible "
                         "with frontier (monotonicity)", rec_name)
                else:
                    # Intron-split exon fragment: a partial, edge-sharing half
                    # of an array alternative whose completing tile is the next
                    # record. Module detection needs a whole-alternative column
                    # match, which a half-tile fails -- but breaking here splits
                    # the gene and orphans the C-terminal half. Keep it as a
                    # module member of the array slot; never-retreat (see
                    # accept) keeps the frontier full-width so the completing
                    # tile and later full alternatives route normally.
                    tile_partner = _tiling_fragment_partner(
                        rec, next_rec, members_meta,
                        metrics["candidate_overlap"],
                        metrics["has_new_content"], _TILING_MIN_OVERLAP)
                    if tile_partner is not None:
                        accept(rec, role="module", direction=current_direction)
                        new_member = members_meta[-1]
                        if new_member.module_slot is None:
                            _assign_module_slot(
                                new_member, [tile_partner], members_meta)
                        _dbg("  => TILING-FRAGMENT module accept %s (5' half of "
                             "intron-split alternative; %s completes the tile) "
                             "-> slot %s", rec_name, _bare(next_rec.node),
                             new_member.module_slot)
                        continue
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

            # Fragment-frontier eviction: if the frontier is a strict column
            # subset of the breaking candidate, it was a truncated piece of
            # this record (e.g. a cassette-domain tail accepted ahead of the
            # full domain, over-advancing the frontier). The candidate is
            # strictly better: evict the fragment, accept the candidate in
            # its place, and re-seed the fragment (it coverage-kicks alone).
            if (len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                    and accept_snapshots
                    and current_rec is accept_snapshots[-1]["rec"]
                    and len(rec.seq_data_coords) > len(current_rec.seq_data_coords)
                    and len(current_rec.seq_data_coords - rec.seq_data_coords)
                    <= _CONTAINMENT_EDGE_TOL):
                fragment = _undo_last_accept()
                if fragment is current_rec:
                    accept(rec, role="extending", direction=current_direction
                           or "forward")
                    held_seeds.append(fragment)
                    _dbg("  => EVICT fragment frontier %s; %s accepted in "
                         "its place (frontier was a subset)",
                         _bare(fragment.node), rec_name)
                    continue
                # Undo did not return the frontier; restore and break.
                if fragment is not None:
                    accept(fragment, role="extending",
                           direction=current_direction or "forward")

            _dbg("  => PATH D break on %s", rec_name)
            break_and_seed(rec)

        if members_meta is not None:
            cluster_index = finalize_cluster(
                cluster_index, members_meta, current_indices, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )

        # A stray still held at the end never met a break: it was a lone
        # pseudogenic fragment, so orphan it like the evicted spikes below.
        if held_stray is not None:
            held_seeds.append(held_stray)
            held_stray = None

        # Evicted frontier spikes seed their own singleton clusters; tiny
        # fragments are coverage-kicked in finalize, real distal exons kept.
        for spike in held_seeds:
            start(spike)
            cluster_index = finalize_cluster(
                cluster_index, members_meta, current_indices, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene,
            )
        members_meta = None

    if output_csv:
        csv_data = []
        for cr in cluster_results:
            for row in cr.isoform_rows:
                csv_data.append(row.to_csv())
        return cluster_results, kicks, csv_data
    return cluster_results, kicks, None
