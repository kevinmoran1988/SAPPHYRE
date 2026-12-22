"""Main per-strand clustering pass (``cluster_ids``)."""

from .core import (
    _FRAGMENT_SUBSET_THRESHOLD,
    _dbg, debug_enabled, get_min_distance, _bare, ClusterMember,
    _at_frontier_position, _lookahead_extends_walk, _nothing_past_frontier, _has_wall_between,
    _is_contained_fragment, _has_paralog_overlap, _find_containment,
    _container_overhang, _data_block_summary, _is_pseudogenic_fragment,
    _tiling_fragment_partner,
    _SUB_GENE_FRACTION, _CONTAINMENT_EDGE_TOL, _MIN_MODULE_OVERLAP,
    _WALL_BRIDGE_MAX_GAP_COLS, _WALL_BRIDGE_MAX_OVERLAP_COLS,
)
from .detection import (
    classify_candidate, _is_module_of_any, _module_partners,
    _log_decisive_rescue, _assign_module_slot, _tiling_pair, _retained_intron,
    _genomic_reach, _ref_scores,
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
    jump_rewind=False,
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
    # columns a frontier must have jumped past the cluster for the rewind to drop it
    _JUMP_MIN_GAP = 20
    # Frontier-spike eviction is skipped on tiny clusters, where a
    # disjoint frontier is more likely real structure than a stray.
    _MIN_SPIKE_EVICT_MEMBERS = 3
    # ...except a short spike: a stray of this many data columns or fewer is held
    # even in a 1-2 member cluster (a 12-col intron hit accepted after exon 1 made
    # the real exon 2 look out of order and split the gene).
    _SHORT_SPIKE_COLS = 40
    # A spike jumps a large MSA distance past its predecessor; a normal
    # exon boundary abuts it. Fraction of max_gap the jump must exceed.
    _SPIKE_GAP_FRACTION = 0.25
    # Spike guard: min gap (fraction of max_gap) rec must clear past the
    # frontier's end to count as jumped-ahead, not a contiguous next exon.
    _SPIKE_MIN_FRONTIER_GAP_FRACTION = 0.1
    # Stray skip-in-place: a single out-of-order record behind the frontier,
    # fully contained and tiny, is held aside instead of breaking the cluster.
    _STRAY_MIN_OVERLAP = 0.95
    # Max fraction of the alignment (via max_gap ~ 0.5*aln) a stray may span.
    _STRAY_SIZE_FRACTION = 0.10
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
        held_runs = []            # evicted alternative modules, re-seeded as one cluster each
        held_stray = None         # the ONE stray held for the current cluster
        held_tail = None          # undersized fragment dropped past the last accept

        def start(rec):
            nonlocal members_meta, current_indices, current_direction
            nonlocal cluster_coords, last_rec, held_stray, held_tail
            held_stray = None
            held_tail = None
            members_meta = [ClusterMember(rec, "extending")]
            current_indices = set(rec.ids)
            # Both strands iterate in protein-reading order (see sort
            # comment above), so the cluster builds in MSA-cols-ascending
            # direction regardless of strand.
            current_direction = "forward"
            cluster_coords = set(rec.seq_data_coords)
            last_rec = rec
            accept_snapshots.clear()

        def accept(rec, role, direction, restore=False):
            nonlocal current_direction, last_rec, held_tail
            # a rollback re-accept is not a later accept: the held tail stays
            if not restore:
                held_tail = None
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
            # Module annotation fires only for module-role accepts; PATH A/C are
            # extensions, and post-hoc module geometry on them mis-groups
            # seam-overlapping siblings as slot alternatives.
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
            # Extensions advance the frontier; keep it wider only for an in-band
            # narrower module (a narrow variant must not retreat it), but a disjoint
            # module still advances it so a prior spike can't strand later records.
            if (role == "module" and last_rec is not None
                    and rec.seq_data_coords & last_rec.seq_data_coords
                    and rec.max_data_col is not None
                    and last_rec.max_data_col is not None
                    and rec.max_data_col <= last_rec.max_data_col):
                pass  # keep the wider in-band frontier
            else:
                last_rec = rec

        def _stray_by_lookahead(rec, idx, small, why):
            # A small record that would end the cluster is a stray when the next record goes on with the
            # cluster and not with it, or continues the cluster's frontier more closely than it.
            if not small or idx + 1 >= len(strand_ids):
                return False
            nxt = strand_ids[idx + 1]
            if nxt.parent != current_rec.parent or nxt.strand != current_rec.strand:
                return False
            members = [m.rec for m in members_meta]
            ext, ov, _, _ = classify_candidate(
                nxt, members, cluster_coords, current_rec, current_direction, max_gap,
                max_candidate_overlap, min_new_fraction, min_new_coverage, median_ref_length)
            module_join = not (ext and not ov)
            if module_join and not (ov and _is_module_of_any(
                    nxt, members, median_ref_length,
                    established_recs={id(m.rec) for m in members_meta if m.module_slot is not None},
                    ref_columns=ref_columns)):
                return False
            cont, _, _, _ = classify_candidate(
                nxt, [rec], rec.seq_data_coords, rec, "forward", max_gap,
                max_candidate_overlap, min_new_fraction, min_new_coverage, median_ref_length)
            # next joining as the frontier's alternative and continuing rec: rec heads that alternative
            if cont and (module_join or abs(nxt.min_data_col - rec.max_data_col)
                         <= abs(nxt.min_data_col - current_rec.max_data_col)):
                return False
            held_seeds.append(rec)
            _dbg("  => STRAY %s (%s; next %s goes on with the cluster)", _bare(rec.node), why, _bare(nxt.node))
            return True

        def _sub_exon_fragment(rec):
            # Inside the cluster bar the edge tolerance, under half its member, not at the N-terminus.
            if len(rec.seq_data_coords - cluster_coords) > _CONTAINMENT_EDGE_TOL:
                return False
            best = max(members_meta, key=lambda m: len(rec.seq_data_coords & m.rec.seq_data_coords))
            if 2 * len(rec.seq_data_coords & best.rec.seq_data_coords) >= len(best.rec.seq_data_coords):
                return False
            return sum(1 for c in cluster_coords if c < rec.min_data_col) > _CONTAINMENT_EDGE_TOL

        def _read_through_accept(rec, direction):
            # rec overlaps a member only by reading through the intron between them (either way): it is the next exon
            members = [m.rec for m in members_meta]
            slots_of = {id(m.rec): m.module_slot for m in members_meta}
            for m in members:
                if len(m.seq_data_coords & rec.seq_data_coords) > _CONTAINMENT_EDGE_TOL and (
                        _retained_intron(m, rec, members, slots_of, ref_columns)
                        or _retained_intron(rec, m, members, slots_of, ref_columns)):
                    _dbg("  => READ-THROUGH accept %s (next exon past %s's retained intron)", _bare(rec.node), _bare(m.node))
                    accept(rec, role="extending", direction=direction)
                    return True
            return False

        def _inside_run_accept(rec, frontier, direction):
            # fragments inside rec's columns, the frontier among them, give way to rec when the rest of the cluster
            # stays clear of it, it is within reach of the frontier, and it matches the references at least as well there
            nonlocal members_meta, current_indices, cluster_coords, last_rec
            rc = rec.seq_data_coords
            if ref_columns is None or not rc or rec.genomic_start is None:
                return False
            inside = [m for m in members_meta if m.rec.seq_data_coords
                      and len(m.rec.seq_data_coords & rc) >= _FRAGMENT_SUBSET_THRESHOLD * len(m.rec.seq_data_coords)]
            # only fragments give way: an established alternative or a piece half rec's size or more stays
            if any(m.module_slot is not None or len(m.rec.seq_data_coords) >= 0.5 * len(rc) for m in inside):
                return False
            if not any(m.rec is frontier for m in inside):
                return False
            gone = {id(m) for m in inside}
            keep = [m for m in members_meta if id(m) not in gone]
            if not keep or any(len(m.rec.seq_data_coords & rc) > _CONTAINMENT_EDGE_TOL for m in keep):
                return False
            anchor = keep[-1].rec
            if (frontier.parent != rec.parent or frontier.genomic_start is None
                    or abs(rec.genomic_start - frontier.genomic_start)
                    > _genomic_reach([m.rec for m in members_meta], rec.parent)):
                return False
            cols = sorted(set().union(*(m.rec.seq_data_coords for m in inside)) & rc)
            s_rec = _ref_scores(rec.seq, cols, ref_columns)
            s_in = [x for m in inside for x in _ref_scores(m.rec.seq, sorted(m.rec.seq_data_coords & rc), ref_columns)]
            if not s_rec or not s_in or sum(s_rec) / len(s_rec) < sum(s_in) / len(s_in):
                return False
            members_meta = keep
            current_indices = set().union(*(m.rec.ids for m in keep))
            cluster_coords = set().union(*(m.rec.seq_data_coords for m in keep))
            accept_snapshots.clear()
            last_rec = anchor
            run = [m.rec for m in inside]
            if len(run) > 1:
                held_runs.append(run)
            else:
                held_seeds.append(run[0])
            _dbg("  => INSIDE-RUN %s replaces %s (inside its columns)", _bare(rec.node),
                 "; ".join(_bare(r.node) for r in run))
            accept(rec, role="extending", direction=direction)
            return True

        def _is_copy_head(pending, rec):
            """rec continues pending forward within the same locus."""
            return (
                pending is not None
                and pending.parent == rec.parent
                and pending.max_data_col is not None
                and rec.max_data_col is not None
                # rec continues pending forward: it ends past pending's end and
                # tiles onto it (keeps more unique cols than shared) rather than
                # re-covering it. A strict rec.min > pending.max -- or a fixed
                # column tolerance -- drops an N-terminal exon whose splice
                # boundary overlaps the seed by more than a column or two.
                and rec.max_data_col > pending.max_data_col
                and _tiling_pair(pending, rec)
                and get_min_distance(pending.ids, rec.ids) <= max_id_distance
                and not (
                    wall_positions
                    and pending.genomic_start is not None
                    and rec.genomic_start is not None
                    and _has_wall_between(
                        wall_positions[rec.parent][rec.strand],
                        pending.genomic_start, rec.genomic_start,
                    )
                )
            )

        def _wall_bridged(rec, frontier_rec):
            """True if rec may cross a wall: a clean extension (as the classify
            step would call it) in the cluster's direction that starts within
            _WALL_BRIDGE_MAX_GAP_COLS MSA columns of the cluster's edge and
            re-covers at most _WALL_BRIDGE_MAX_OVERLAP_COLS of its columns."""
            if not cluster_coords or rec.min_data_col is None or rec.max_data_col is None:
                return False
            ext, ov, direction, _ = classify_candidate(
                rec, [m.rec for m in members_meta], cluster_coords, frontier_rec,
                current_direction, max_gap, max_candidate_overlap,
                min_new_fraction, min_new_coverage, median_ref_length,
                genome_gap=held_tail is None,
            )
            if not ext or ov or direction is None:
                return False
            if current_direction is not None and direction != current_direction:
                return False
            if direction == "forward":
                gap = rec.min_data_col - max(cluster_coords)
            else:
                gap = min(cluster_coords) - rec.max_data_col
            return -_WALL_BRIDGE_MAX_OVERLAP_COLS <= gap <= _WALL_BRIDGE_MAX_GAP_COLS

        def break_and_seed(rec):
            nonlocal cluster_index, held_stray, held_tail
            # A tail held past the last accept sits after the finished cluster.
            tail = held_tail
            held_tail = None
            released = []
            cluster_index = finalize_cluster(
                cluster_index, members_meta, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene, released_out=released, ref_columns=ref_columns,
            )
            # A fragment the finalize filter released (evicted, outside the
            # finished cluster's span) may seed/continue the next cluster via
            # held_stray -- but only if it does not STRADDLE the span it came
            # off: the origin cluster must not lie between the fragment and
            # `rec`, or the copy-head pairing would reach back across a resolved
            # copy. A straddling or surplus release just goes to held_seeds.
            for frag, lo, hi in released:
                g = frag.genomic_start
                rg = rec.genomic_start
                straddles = (g is not None and rg is not None
                             and min(g, rg) <= lo and max(g, rg) >= hi)
                if held_stray is None and not straddles:
                    held_stray = frag
                else:
                    held_seeds.append(frag)
            # A held stray is the copy head only if `rec` continues it forward
            # AND within the same locus: the restore accepts `rec` directly, past
            # the main loop's wall + id-distance gates, so re-apply both here -- a
            # stray from a walled-off locus must not glue to `rec` on MSA-column
            # adjacency alone.
            # Restore the held pieces rec continues, in walk order, as the copy head.
            heads = sorted(
                (h for h in (tail, held_stray) if h is not None),
                key=lambda h: (h.genomic_start or 0) * (-1 if h.strand == "-" else 1))
            chain = []
            for h in heads:
                if not chain or _is_copy_head(chain[-1], h):
                    chain.append(h)
            while chain and not _is_copy_head(chain[-1], rec):
                chain.pop()
            if not chain:
                # a first piece that leads nowhere must not block a later one rec continues
                chain = [h for h in heads[1:] if _is_copy_head(h, rec)][-1:]
            if held_stray is not None and all(h is not held_stray for h in chain):
                held_seeds.append(held_stray)
            if chain:
                start(chain[0])
                for h in chain[1:]:
                    accept(h, role="extending",
                           direction=current_direction or "forward")
                accept(rec, role="extending",
                       direction=current_direction or "forward")
                _dbg("  RESTORE held %s as copy head; %s continues it",
                     " + ".join(_bare(h.node) for h in chain), _bare(rec.node))
                return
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
            spike_snap = accept_snapshots[-1]
            spike = _undo_last_accept()
            if spike is not current_rec:
                if spike is not None:
                    accept(spike, role=spike_snap["role"],
                           direction=spike_snap["direction"], restore=True)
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
            accept(spike, role=spike_snap["role"],
                   direction=spike_snap["direction"], restore=True)
            return None

        def _try_fragment_frontier_eviction(rec, current_rec):
            """If the frontier is a near-subset (within edge tolerance) of the
            breaking candidate, it over-advanced as a truncated tail; evict it,
            accept the candidate in its place, and hold the fragment to re-seed.
            Returns True if evicted+accepted (caller continues), else False
            (frontier restored if it was disturbed)."""
            if not (len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                    and accept_snapshots
                    and current_rec is accept_snapshots[-1]["rec"]
                    and len(rec.seq_data_coords)
                    > len(current_rec.seq_data_coords)
                    and len(current_rec.seq_data_coords - rec.seq_data_coords)
                    <= _CONTAINMENT_EDGE_TOL):
                return False
            # Direction guard on the newly-enabled small (3-member) evictions:
            # a candidate overlapping the cluster BEYOND the frontier is reaching
            # back across an earlier member -- a distinct backward-aligned exon,
            # not a truncated tail -- so it must not evict a real member.
            # Established clusters (>=4 members, e.g. MXE cassettes) are exempt:
            # co-slot modules legitimately overlap at the same slot there.
            if len(members_meta) < 4:
                back_reach = rec.seq_data_coords & (
                    (cluster_coords or set()) - current_rec.seq_data_coords)
                if len(back_reach) > _CONTAINMENT_EDGE_TOL:
                    return False
            # a frontier that module-pairs with the candidate is its alternative, not a fragment to evict
            if _is_module_of_any(
                    rec, [current_rec] + [m.rec for m in members_meta if m.rec is not current_rec],
                    median_ref_length,
                    established_recs={id(m.rec) for m in members_meta if m.module_slot is not None},
                    ref_columns=ref_columns):
                _dbg("  => MODULE accept %s (frontier %s is its module partner, not a fragment)",
                     _bare(rec.node), _bare(current_rec.node))
                accept(rec, role="module", direction=current_direction)
                return True
            frag_snap = accept_snapshots[-1]
            fragment = _undo_last_accept()
            if fragment is current_rec:
                # The members before the frontier may be the rest of an
                # alternative module the candidate spans: evict them with it
                # and hold the run to re-seed as one cluster.
                run = [fragment]
                def _inside(r):
                    return (len(r.seq_data_coords & rec.seq_data_coords)
                            >= _FRAGMENT_SUBSET_THRESHOLD * len(r.seq_data_coords))
                while accept_snapshots and _inside(accept_snapshots[-1]["rec"]):
                    run.append(_undo_last_accept())
                if len(run) > 1 and len(members_meta) == 1 and _inside(members_meta[0].rec):
                    run.append(members_meta[0].rec)
                    start(rec)
                else:
                    accept(rec, role="extending",
                           direction=current_direction or "forward")
                if len(run) > 1:
                    held_runs.append(run[::-1])
                else:
                    held_seeds.append(fragment)
                _dbg("  => EVICT fragment frontier %s; %s accepted in its "
                     "place (frontier was a subset)",
                     "; ".join(_bare(r.node) for r in run), _bare(rec.node))
                return True
            # Undo did not return the frontier; restore and report no eviction.
            if fragment is not None:
                accept(fragment, role=frag_snap["role"],
                       direction=frag_snap["direction"], restore=True)
            return False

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

            # True if the dropped frontier was a jump ahead: it left a column gap
            # of at least _JUMP_MIN_GAP past the cluster it joined, `rec` lies in
            # those skipped columns (not past the dropped rec's end), carries more
            # columns than the dropped rec, and both sit within the cluster's
            # genomic reach. Then the dropped rec, not `rec`, is the misfit: a
            # short weak hit placed too far on in the alignment, with the real
            # exon it jumped over arriving behind it. A next copy's first exon
            # does not fill a gap the frontier skipped, so this keeps 344cd83d.
            def _jumped_ahead(dropped, r_direction):
                if not cluster_coords or not dropped.seq_data_coords or not rec.seq_data_coords:
                    return False
                if len(dropped.seq_data_coords) >= len(rec.seq_data_coords):
                    return False
                if (dropped.genomic_start is None or rec.genomic_start is None
                        or dropped.parent != rec.parent
                        or abs(rec.genomic_start - dropped.genomic_start)
                        > _genomic_reach([m.rec for m in members_meta] + [dropped], rec.parent)):
                    return False
                if (r_direction or current_direction or "forward") == "reverse":
                    edge = min(cluster_coords)
                    gap = edge - dropped.max_data_col
                    inside = (rec.max_data_col < edge + _CONTAINMENT_EDGE_TOL
                              and rec.min_data_col >= dropped.min_data_col)
                else:
                    edge = max(cluster_coords)
                    gap = dropped.min_data_col - edge
                    inside = (rec.min_data_col > edge - _CONTAINMENT_EDGE_TOL
                              and rec.max_data_col <= dropped.max_data_col)
                if gap < _JUMP_MIN_GAP or not inside:
                    return False
                _dbg("  jump-ahead frontier %s (MSA %d-%d, %d cols) skipped %d columns that %s fills",
                     _bare(dropped.node), dropped.min_data_col, dropped.max_data_col,
                     len(dropped.seq_data_coords), gap, _bare(rec.node))
                return True

            rolled = []
            snaps = []
            for _ in range(_REWIND_MAX_DEPTH):
                if not accept_snapshots:
                    break
                snap = accept_snapshots[-1]
                undone = _undo_last_accept()
                rolled.append(undone)
                snaps.append(snap)
                cluster_members_now = [m.rec for m in members_meta]
                r_extends, r_overlaps, r_direction, _m = classify_candidate(
                    rec, cluster_members_now, cluster_coords, last_rec,
                    current_direction, max_gap,
                    max_candidate_overlap, min_new_fraction,
                    min_new_coverage, median_ref_length,
                )
                # Commit the rewind only if `rec` now passes as a clean PATH A
                # extension AND precedes the dropped rec in reading order, or the
                # dropped rec jumped the frontier ahead over the columns `rec`
                # fills; other routings need more state, so conservatively don't commit.
                if (r_extends and not r_overlaps
                        and (_precedes_in_reading_order(undone)
                             or (jump_rewind and len(rolled) == 1
                                 and _jumped_ahead(undone, r_direction)))):
                    return (r_extends, r_overlaps, r_direction), rolled
            # No commit -- re-accept every rolled record in original order,
            # restoring each record's saved role and direction so a rolled-off
            # module member keeps its role/slot instead of downgrading to
            # "extending".
            for r, snap in zip(reversed(rolled), reversed(snaps)):
                accept(r, role=snap["role"], direction=snap["direction"], restore=True)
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

            # ---- Scaffold change (hard break): a copy never spans scaffolds ----
            if rec.parent != current_rec.parent:
                _dbg("  -> SCAFFOLD %s -> %s -> BREAK", current_rec.parent, rec.parent)
                break_and_seed(rec)
                continue

            # ---- Wall enforcement (hard break, except for the next exon) ----
            if (
                wall_positions
                and current_rec.genomic_start is not None
                and rec.genomic_start is not None
                and _has_wall_between(
                    wall_positions[rec.parent][rec.strand],
                    current_rec.genomic_start, rec.genomic_start,
                )
            ):
                if _wall_bridged(rec, current_rec):
                    _dbg("  -> WALL between %s and %s BRIDGED (next exon)", curr_name, rec_name)
                else:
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

            # ---- ID-distance gate (heuristic prerequisite) ----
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
                # a held next-copy head sits between the frontier and rec: rec continues that copy
                genome_gap=held_tail is None,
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
            # in the last exon slot no forward chain can confirm a module pair: let it through
            if (not gate_passed and overlaps
                    and _nothing_past_frontier(rec, idx, strand_ids, cluster_coords, max_id_distance)):
                gate_passed = True
                _dbg("  -> terminal module gate: nothing past the frontier for %s", rec_name)
            # Module geometry relaxes only vs actual slot members.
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
                # Out-of-order spike: rec is disjoint-ahead but its successor
                # continues the frontier. Hold rec only if the successor is a
                # genuine forward continuation of THIS cluster: rec sits
                # downstream of the successor (not a co-located alt), the
                # successor does not reach back to the cluster origin (a
                # re-covering second copy, not a continuation) and actually
                # extends the walk past the frontier (not a terminal same-slot
                # retread), and rec jumped a real span past the frontier.
                # A jump past the alignment gap cap only reached the frontier
                # through the genome-gap rule (classify_candidate), so it is
                # checked as a spike even in a 1-2 member cluster.
                far_jump = (rec.min_data_col is not None
                            and current_rec.max_data_col is not None
                            and rec.min_data_col - current_rec.max_data_col
                            > max_gap)
                if ((len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                     or len(rec.seq_data_coords) <= _SHORT_SPIKE_COLS
                     or far_jump)
                        and not (rec.seq_data_coords & cluster_coords)
                        and spike_next is not None
                        and spike_next.parent == current_rec.parent
                        and (current_rec.seq_data_coords
                             & spike_next.seq_data_coords)
                        and spike_next.min_data_col < rec.min_data_col
                        and spike_next.max_data_col < rec.max_data_col
                        and spike_next.min_data_col
                        > min(cluster_coords) + _CONTAINMENT_EDGE_TOL
                        and _lookahead_extends_walk(
                            spike_next, idx + 1, strand_ids, current_rec,
                            max_id_distance)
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
                    if _read_through_accept(rec, direction):
                        continue
                    if _inside_run_accept(rec, current_rec, direction):
                        continue
                    _dbg("  => PATH C reject %s as paralog", rec_name)
                    if _is_pseudogenic_fragment(
                            rec, cluster_members, cluster_coords,
                            median_ref_length, current_direction):
                        _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path C paralog) -- skip",
                             rec_name)
                        continue
                    break_and_seed(rec)
                    continue
                # A candidate that heavily re-covers the cluster but does NOT
                # advance its MSA frontier is the next copy in a tandem array,
                # not an extension of this one -- it restarts a profile the
                # cluster has already walked. Close the cluster and seed a new
                # one on it.
                #
                # This is the same action PATH C reject takes for a paralog, so
                # the two agree by construction. It previously deferred the
                # record to a singleton WITHOUT closing the cluster, which left
                # the incumbent open to meet the next copy's tail; that tail was
                # then measured against the wrong cluster, read as a redundant
                # contained copy, and orphaned as pseudogenic. Closing here makes
                # the pairing automatic -- the tail extends the new cluster via
                # Path A.
                #
                # Gate on NOT-a-module (a real module is slotted by accept()
                # below) and on non-advance (a genuine forward extension -- e.g.
                # a dscam tiling exon -- reaches past the frontier and is kept).
                # A record that restarts at the cluster's origin is the next copy
                # even when it reaches past the frontier: a whole copy after a
                # fragmented one ends past the fragments.
                #
                # A record that reaches no column past the cluster's last is not
                # an extension whatever it re-covers: classify_candidate's
                # `extends` comes from span overlap and any new column, interior
                # holes included, which a sparse record over a wide MSA nearly
                # always has.
                cluster_max = max(cluster_coords) if cluster_coords else -1
                recover = (len(rec.seq_data_coords & cluster_coords)
                           / max(1, len(rec.seq_data_coords)))
                restarts = (rec.min_data_col is not None and cluster_coords
                            and rec.min_data_col <= min(cluster_coords) + _CONTAINMENT_EDGE_TOL)
                advances = rec.max_data_col is not None and rec.max_data_col > cluster_max
                if (rec.max_data_col is not None
                        and (not advances or (recover >= 0.55 and restarts))
                        and not _is_module_of_any(
                            rec, [m.rec for m in members_meta],
                            median_ref_length,
                            established_recs={id(m.rec) for m in members_meta
                                              if m.module_slot is not None},
                            ref_columns=ref_columns)):
                    if _read_through_accept(rec, direction):
                        continue
                    if _inside_run_accept(rec, current_rec, direction):
                        continue
                    _dbg("  => PATH C COPY BREAK %s (re-covers %.2f, %s, not a "
                         "module -- next tandem copy)", rec_name, recover,
                         f"no MSA advance past {cluster_max}" if not advances
                         else "restarts at the cluster origin")
                    break_and_seed(rec)
                    continue
                _dbg("  => PATH C accept %s (advances frontier past %d)",
                     rec_name, cluster_max)
                accept(rec, role="extending", direction=direction)
                continue

            if not extends and overlaps:
                # Path B: contained record = module only if it edge-touches the
                # container (shared splice) and clears the size threshold; else the
                # forward chain splits a real interior alt from a re-walking copy.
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
                    # Edge-touching measured in data-col space (container cols
                    # outside the contained's extent), so a joined X&&Y record's
                    # internal gap collapses and a sub-exon at the edge reads adjacent.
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
                            # Unless the walk is already past that member: then rec
                            # lies beyond it in the genome, the next copy re-walking
                            # the profile, and starts a cluster of its own.
                            if container_rec is not current_rec and not _stray_by_lookahead(
                                    rec, idx, ratio < 0.50, f"re-walks {_bare(container_rec.node)}, behind the frontier"):
                                _dbg("  => PATH B COPY HEAD %s (re-walks %s, behind "
                                     "the frontier) -- next copy", rec_name,
                                     _bare(container_rec.node))
                                break_and_seed(rec)
                            continue
                        # Reverse containment (rec holds a member). If rec's data
                        # cols PROPERLY superset the whole cluster so far, the
                        # cluster is just an inferior seed rec subsumes -- the
                        # genomic sort fed the narrower seed first (lower gstart
                        # despite a narrower MSA extent). Reseat on rec instead of
                        # dropping it as a stray; the seed loses no columns since
                        # rec covers them all.
                        if cluster_coords < set(rec.seq_data_coords):
                            _dbg("  => PATH B reseat: %s reverse-contains whole "
                                 "cluster (members=%d, ratio=%.3f) -> reseed on "
                                 "superior container",
                                 rec_name, len(members_meta), ratio)
                            start(rec)
                            continue
                        # rec holds only part of the cluster: fall through to the
                        # shared stray lookahead below.
                    else:
                        # Upstream-context check: require a member whose data ends
                        # strictly before the candidate's begins (real N-term anchor);
                        # the looser "min < pair_min" form admitted paralog starts.
                        rec_min = rec.min_data_col
                        has_upstream = any(
                            m.rec is not container_rec
                            and m.rec.seq_data_coords
                            and m.rec.max_data_col < rec_min
                            for m in members_meta
                        )
                        effective_ratio = ratio
                        # Bypass the contained size check when rec already
                        # shares columns with an established slot member;
                        # computed inline here (its only consumer) to avoid the
                        # per-member scan on every candidate.
                        if effective_ratio < 0.50 and not any(
                                m.module_slot is not None
                                and m.rec.seq_data_coords & rec.seq_data_coords
                                for m in members_meta):
                            # Only rec contained in a member is the undersized piece.
                            if ctn_dir == "forward" and _retained_intron(
                                    container_rec, rec, [m.rec for m in members_meta],
                                    {id(m.rec): m.module_slot for m in members_meta}, ref_columns):
                                # contained only in the container's retained intron: the next exon
                                _dbg("  => PATH B accept %s (next exon past %s's retained intron)",
                                     rec_name, _bare(container_rec.node))
                                accept(rec, role="extending", direction=direction)
                                continue
                            if ctn_dir == "forward" and _lookahead_extends_walk(
                                    rec, idx, strand_ids, current_rec,
                                    max_id_distance):
                                # Undersized contained fragment, but the copy
                                # provably continues past the frontier within
                                # this locus: a redundant sub-fragment. Drop it
                                # (held as the tail in case a break follows)
                                # -- breaking would strand the continuation.
                                _dbg("  -> PATH B drop undersized sub-fragment "
                                     "%s vs %s (walk continues past frontier)",
                                     rec_name, _bare(container_rec.node))
                                if held_tail is None:
                                    held_tail = rec
                                continue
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
                    next_extends, next_overlaps, _, _ = classify_candidate(
                        next_rec, cluster_members, cluster_coords,
                        current_rec, current_direction, max_gap,
                        max_candidate_overlap, min_new_fraction,
                        min_new_coverage, median_ref_length,
                    )
                    # Stray only if next would actually be ACCEPTED (continues the
                    # walk). A next that overlaps and is a paralog or contained
                    # fragment seeds its own cluster, so rec is not a stray then.
                    next_accepted = next_extends and not (
                        next_overlaps and (
                            _is_contained_fragment(
                                next_rec, current_rec, fragment_ratio)
                            or _has_paralog_overlap(
                                next_rec, members_meta, max_candidate_overlap,
                                exclude_rec=current_rec,
                                median_ref_length=median_ref_length)
                        )
                    )
                    # ...and only if next does NOT continue rec itself. If next
                    # tiles onto rec, rec is the seed of a new copy that next
                    # completes -- not a stray (mirrors the Path D lookahead).
                    next_extends_rec, _, _, _ = classify_candidate(
                        next_rec, [rec], rec.seq_data_coords, rec, "forward",
                        max_gap, max_candidate_overlap, min_new_fraction,
                        min_new_coverage, median_ref_length,
                    )
                    if next_accepted and not next_extends_rec:
                        _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path B stray: next %s "
                             "extends cluster)",
                             rec_name, _bare(next_rec.node))
                        continue
                if direction is None:
                    # A candidate overlapping, adding nothing, and behind the frontier
                    # is a tandem copy or a pseudogenic stray; the discriminator is the
                    # genomic jump as a fraction of the cluster span (~1 copy, <<1 stray).
                    behind_frontier = (
                        rec.min_data_col is not None
                        and current_rec.min_data_col is not None
                        and rec.min_data_col < current_rec.min_data_col
                    )
                    stray_or_copy = (
                        len(members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                        and (metrics["candidate_overlap"] >= _STRAY_MIN_OVERLAP
                             or _sub_exon_fragment(rec))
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
                        # and begins at the cluster's own N-terminus -- a second
                        # N-terminal exon means a new gene copy. next_continues_rec
                        # below separates a real copy from a lone origin-mapped stray.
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
                        # New gene copy: rec restarts at the cluster's N-terminus and
                        # a forward walk continues from it. NOT gated on the genomic
                        # jump -- an intergenic gap can be smaller than the gene's own
                        # introns (jump was 0.497 of the span in one P450 case), so a
                        # jump-fraction threshold is a knife edge; the N-terminal
                        # restart + forward walk are the reliable signals.
                        if origin_restart and next_continues_rec:
                            _dbg("  => TANDEM-COPY BOUNDARY %s (origin restart "
                                 "%d<%d, gstart jump %d = %.2f of cluster span "
                                 "%d; %s continues new copy) -- seed new copy",
                                 rec_name, rec.max_data_col,
                                 current_rec.min_data_col, gstart_jump,
                                 jump_fraction, cluster_gspan,
                                 _bare(next_rec.node))
                            break_and_seed(rec)
                            continue
                        # Pseudogenic stray: re-covers clustered columns, adds
                        # nothing. Hold at most ONE.
                        if (len(rec.seq_data_coords)
                                < max_gap * _STRAY_SIZE_FRACTION):
                            if held_stray is None:
                                held_stray = rec
                                _dbg("  => HOLD stray %s (one held; a break or a "
                                     "2nd stray promotes it to a copy seed)",
                                     rec_name)
                                continue
                            # A second stray continuing the held one is the copy
                            # body: break so the held head seeds it. An unrelated
                            # one just displaces (the old one orphans).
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
                    # Subset-frontier eviction: the frontier over-advanced as a
                    # truncated tail (e.g. a two-part module alternative whose
                    # other half isn't recovered yet) that this wider candidate
                    # contains. _try_spike_eviction only handles a DISJOINT spike;
                    # evict the subset frontier so an overlapping slot stays
                    # attached instead of breaking the cluster here. Guard: the
                    # candidate must be local to the frontier, not reach back to
                    # the cluster's N-terminal origin -- a wider record that spans
                    # to the origin is a second paralog copy re-covering the whole
                    # cluster, and evicting there fuses the two copies.
                    if (rec.min_data_col is not None and cluster_coords
                            and rec.min_data_col
                            > min(cluster_coords) + _CONTAINMENT_EDGE_TOL
                            and _try_fragment_frontier_eviction(
                                rec, current_rec)):
                        continue
                    if _read_through_accept(rec, current_direction or "forward"):
                        continue
                    if _inside_run_accept(rec, current_rec, current_direction or "forward"):
                        continue
                    _dbg("  => PATH B reject %s -- direction-incompatible "
                         "with frontier (monotonicity)", rec_name)
                else:
                    # Intron-split exon fragment: an edge-sharing half of an array
                    # alternative completed by the next record; module detection fails
                    # on a half-tile, but breaking orphans the other half, so keep it.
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
                    # One of the two reads through the other's intron: rec is the next exon.
                    slots_of = {id(m.rec): m.module_slot for m in members_meta}
                    if (_retained_intron(current_rec, rec, cluster_members, slots_of, ref_columns)
                            or _retained_intron(rec, current_rec, cluster_members, slots_of, ref_columns)):
                        _dbg("  => PATH B accept %s (next exon past %s's retained intron)",
                             rec_name, _bare(current_rec.node))
                        accept(rec, role="extending", direction=direction)
                        continue
                    # A near-equal overlap of the frontier is its alternative when the next record extends
                    # past both, cleanly and continuing each; otherwise break as before. As for any module
                    # pair, a member must start before both: alternatives need an anchor.
                    la, lb = len(rec.seq_data_coords), len(current_rec.seq_data_coords)
                    pair_min = min(rec.min_data_col, current_rec.min_data_col) if la and lb else None
                    nxt = strand_ids[idx + 1] if idx + 1 < len(strand_ids) else None
                    if (nxt is not None and nxt.parent == rec.parent and nxt.strand == rec.strand
                            and la and lb and min(la, lb) / max(la, lb) >= 0.50
                            and any(m is not current_rec and m.seq_data_coords and m.min_data_col < pair_min
                                    for m in cluster_members)
                            and len(rec.seq_data_coords & current_rec.seq_data_coords) / min(la, lb)
                            >= _MIN_MODULE_OVERLAP
                            and (median_ref_length is None
                                 or max(la, lb) < median_ref_length * _SUB_GENE_FRACTION)
                            and not _retained_intron(*((current_rec, rec) if lb > la else (rec, current_rec)),
                                                     cluster_members, None, ref_columns)):
                        ext, ov, _, _ = classify_candidate(
                            nxt, cluster_members, cluster_coords, current_rec, current_direction, max_gap,
                            max_candidate_overlap, min_new_fraction, min_new_coverage, median_ref_length)
                        cont, _, _, _ = classify_candidate(
                            nxt, [rec], rec.seq_data_coords, rec, current_direction or "forward", max_gap,
                            max_candidate_overlap, min_new_fraction, min_new_coverage, median_ref_length)
                        if ext and not ov and cont:
                            partner = current_rec
                            accept(rec, role="module", direction=current_direction)
                            new_member = members_meta[-1]
                            if new_member.module_slot is None:
                                _assign_module_slot(new_member, [partner], members_meta)
                            _dbg("  => ALTERNATIVE %s of %s (next %s extends past both) -> slot %s",
                                 rec_name, _bare(partner.node), _bare(nxt.node), new_member.module_slot)
                            continue
                    if _inside_run_accept(rec, current_rec, current_direction or "forward"):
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

            # Lookahead-1 stray detection: if the next same-parent record extends
            # the current cluster but not rec, rec is a stray between cluster and
            # continuation -- pseudogenic-fragment it (same-parent gating required).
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
            # Before breaking, un-accept recent records in case `rec` was just
            # out-of-order in gpos; on success drop the rolled records and accept it.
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

            # Fragment-frontier eviction: if the frontier is a subset of the
            # breaking candidate, it over-advanced as a truncated piece; evict
            # it, accept the candidate, and re-seed the fragment.
            if _try_fragment_frontier_eviction(rec, current_rec):
                continue

            sizes = sorted(len(m.rec.seq_data_coords) for m in members_meta)
            if _stray_by_lookahead(rec, idx, len(rec.seq_data_coords) < 0.50 * sizes[len(sizes) // 2],
                                   "neither extends nor overlaps"):
                continue
            if _read_through_accept(rec, current_direction or "forward"):
                continue
            if _inside_run_accept(rec, current_rec, current_direction or "forward"):
                continue
            _dbg("  => PATH D break on %s", rec_name)
            break_and_seed(rec)

        if members_meta is not None:
            released = []
            cluster_index = finalize_cluster(
                cluster_index, members_meta, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene, released_out=released, ref_columns=ref_columns,
            )
            # End of strand: no following record to pair with, so a released
            # fragment seeds its own cluster via the held_seeds drain below.
            held_seeds.extend(frag for (frag, _lo, _hi) in released)

        # A stray still held at the end never met a break: it was a lone
        # pseudogenic fragment, so orphan it like the evicted spikes below.
        if held_stray is not None:
            held_seeds.append(held_stray)
            held_stray = None

        # An evicted alternative module re-seeds as one cluster, in walk order.
        for run in held_runs:
            start(run[0])
            for r in run[1:]:
                accept(r, role="extending", direction="forward")
            cluster_index = finalize_cluster(
                cluster_index, members_meta, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene, ref_columns=ref_columns,
            )

        # Evicted frontier spikes seed their own singleton clusters; tiny
        # fragments are coverage-kicked in finalize, real distal exons kept.
        for spike in held_seeds:
            start(spike)
            cluster_index = finalize_cluster(
                cluster_index, members_meta, ref_coords,
                cluster_results, kicks, req_seq_coverage,
                median_ref_length, gene, ref_columns=ref_columns,
            )
        members_meta = None

    if output_csv:
        csv_data = []
        for cr in cluster_results:
            for row in cr.isoform_rows:
                csv_data.append(row.to_csv())
        return cluster_results, kicks, csv_data
    return cluster_results, kicks, None
