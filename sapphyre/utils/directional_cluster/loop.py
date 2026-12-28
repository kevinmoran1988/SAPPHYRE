"""Main per-strand clustering pass (``cluster_ids``).

``StrandWalk`` takes a strand's records in reading order and places each one: ``step`` applies the hard
breaks, classifies the record and sends it to one path. A path accepts the record, holds or skips it, or
ends the cluster and starts the next one on it. The cluster itself, and undoing an accept, are in
``walk_state.WalkState``.
"""

from bisect import bisect_left, bisect_right

from .core import (
    _FRAGMENT_SUBSET_THRESHOLD,
    _dbg, debug_enabled, get_min_distance, _bare,
    _at_frontier_position, _lookahead_extends_walk, _nothing_past_frontier, _has_wall_between,
    _is_contained_fragment, _has_paralog_overlap, _find_containment,
    _container_overhang, _data_block_summary, _is_pseudogenic_fragment,
    _tiling_fragment_partner,
    _SUB_GENE_FRACTION, _CONTAINMENT_EDGE_TOL, _MIN_MODULE_OVERLAP,
    _WALL_BRIDGE_MAX_GAP_COLS, _WALL_BRIDGE_MAX_OVERLAP_COLS,
)
from .detection import (
    _log_decisive_rescue, _assign_module_slot, _retained_intron, _genomic_reach, _ref_scores,
)
from .walk_state import Candidate, WalkState


# residues a frontier must have jumped past the cluster for the rewind to drop it
_JUMP_MIN_GAP = 20
# Frontier-spike eviction is skipped on tiny clusters, where a
# disjoint frontier is more likely real structure than a stray.
_MIN_SPIKE_EVICT_MEMBERS = 3
# ...except a short spike: a stray of this many data columns or fewer is held
# even in a 1-2 member cluster (a 12-col intron hit accepted after exon 1 made
# the real exon 2 look out of order and split the gene).
_SHORT_SPIKE_COLS = 40
# A spike jumps a large distance along the protein past its predecessor; a normal
# exon boundary abuts it. Fraction of max_gap the jump must exceed.
_SPIKE_GAP_FRACTION = 0.25
# Spike guard: min gap (fraction of max_gap) rec must clear past the
# frontier's end to count as jumped-ahead. Longer than one exon (a tenth of the
# protein), so a gene that only misses a short exon keeps the exon after it.
_SPIKE_MIN_FRONTIER_GAP_FRACTION = 0.2
# ... but never more than a typical exon: a tenth of a 2,000-residue protein is several.
_SPIKE_MIN_FRONTIER_GAP_CAP = 60
# Stray skip-in-place: a single out-of-order record behind the frontier,
# fully contained and tiny, is held aside instead of breaking the cluster.
_STRAY_MIN_OVERLAP = 0.95
# Max size of a stray, as a fraction of max_gap (half the protein).
_STRAY_SIZE_FRACTION = 0.10
# Intron-split tiling-fragment rescue: min cluster overlap for a partial
# module half to be treated as an in-array tile rather than a break.
_TILING_MIN_OVERLAP = 0.90
# A record is the exon before it again, not the next exon with a seam, when they share half the shorter one's
# columns and half of their residue pairs do not run forward (a third, when they share most of the longer one too).
# Neighboring exons whose hits read into the intron share as many columns, but run forward.
_REPEAT_MIN_SHARED = 0.50
_REPEAT_MIN_BACKWARD = 0.50
_REPEAT_MUTUAL_SHARED = 0.65
_REPEAT_MUTUAL_BACKWARD = 0.35
# conserved columns a last exon may stop short of the end of the protein
_LAST_EXON_SLACK = 20


def _backward_share(first, second):
    """Share of residue pairs in which second's column does not lie past first's (a tie counts half)."""
    cols = sorted(first)
    back = sum(len(cols) - (bisect_left(cols, c) + bisect_right(cols, c)) / 2 for c in second)
    return back / (len(first) * len(second))


class StrandWalk(WalkState):
    """Places a strand's records one at a time. Methods named ``_path_*`` and the hard breaks return True
    (or nothing, where the path always settles the record) once the record is dealt with."""

    def run_strand(self, strand_ids):
        self.reset(strand_ids)
        for idx, rec in enumerate(strand_ids):
            self.step(idx, rec)
        self._finish_strand()

    def step(self, idx, rec):
        """Place one record."""
        if self.members_meta is None:
            _dbg("[%s] START cluster with %s (MSA %d-%d, %d cols, gstart=%s)",
                 self.gene, _bare(rec.node), rec.start, rec.end,
                 len(rec.seq_data_coords), rec.genomic_start)
            self.start(rec)
            return

        frontier = self.last_rec
        _dbg("[%s] candidate %s (MSA %d-%d, %d cols, gstart=%s, strand=%s) "
             "vs cluster(%d members, %d coords, last=%s MSA %d-%d gstart=%s)",
             self.gene, _bare(rec.node), rec.start, rec.end, len(rec.seq_data_coords),
             rec.genomic_start, rec.strand,
             len(self.members_meta), len(self.cluster_coords),
             _bare(frontier.node), frontier.start, frontier.end,
             frontier.genomic_start)
        nxt = self.strand_ids[idx + 1] if idx + 1 < len(self.strand_ids) else None
        c = Candidate(idx, rec, frontier, nxt)
        if self._leaves_copy(c) or self._forced_pair(c) or self._too_far(c):
            return

        c.members = self._member_recs()
        # a held next-copy head sits between the frontier and rec: rec continues that copy
        c.extends, c.overlaps, c.direction, c.metrics = self._classify(
            rec, frontier, genome_gap=self.held_tail is None)
        if debug_enabled():
            _dbg("  classify: extends=%s, overlaps=%s, direction=%s, "
                 "ov_cols=%d, ov_vs_cand=%.3f, ov_vs_clust=%.3f, "
                 "cand_ov=%.3f, new_frac=%.3f, new_cov=%.3f, "
                 "has_new=%s, vm_promoted=%s",
                 c.extends, c.overlaps, c.direction,
                 *(c.metrics[k] for k in (
                     "overlap_cols", "overlap_vs_cand", "overlap_vs_cluster", "candidate_overlap",
                     "new_fraction", "new_coverage", "has_new_content", "virtual_module")))
        if self._module_accept(c):
            return
        if c.extends:
            (self._path_c if c.overlaps else self._path_a)(c)
        else:
            (self._path_b if c.overlaps else self._path_d)(c)

    def _finish_strand(self):
        """Emit the open cluster, then seed one from each record or run still held."""
        if self.members_meta is not None:
            released = []
            self._finalize(released)
            # End of strand: no following record to pair with, so a released
            # fragment seeds its own cluster via the held_seeds drain below.
            self.held_seeds.extend(frag for (frag, _lo, _hi) in released)

        # A stray still held at the end never met a break: it was a lone
        # pseudogenic fragment, so orphan it like the evicted spikes below.
        if self.held_stray is not None:
            self.held_seeds.append(self.held_stray)
            self.held_stray = None

        # An evicted alternative module re-seeds as one cluster, in walk order.
        for run in self.held_runs:
            self.start(run[0])
            for r in run[1:]:
                self.accept(r, role="extending", direction="forward")
            self._finalize()

        # Evicted frontier spikes seed their own singleton clusters; tiny
        # fragments are coverage-kicked in finalize, real distal exons kept.
        for spike in self.held_seeds:
            self.start(spike)
            self._finalize()

    def _leaves_copy(self, c):
        """Hard breaks: a scaffold change, or a wall that is not bridged by the next exon."""
        rec, current_rec = c.rec, c.frontier
        rec_name = _bare(rec.node)
        curr_name = _bare(current_rec.node)
        # ---- Scaffold change (hard break): a copy never spans scaffolds ----
        if rec.parent != current_rec.parent:
            _dbg("  -> SCAFFOLD %s -> %s -> BREAK", current_rec.parent, rec.parent)
            self.break_and_seed(rec)
            return True

        # ---- Wall enforcement (hard break, except for the next exon) ----
        if (
            self.wall_positions
            and current_rec.genomic_start is not None
            and rec.genomic_start is not None
            and _has_wall_between(
                self.wall_positions[rec.parent][rec.strand],
                current_rec.genomic_start, rec.genomic_start,
            )
        ):
            if self._wall_bridged(rec, current_rec):
                _dbg("  -> WALL between %s and %s BRIDGED (next exon)", curr_name, rec_name)
            else:
                _dbg("  -> WALL between %s and %s -> BREAK", curr_name, rec_name)
                self.break_and_seed(rec)
                return True
        return False

    def _forced_pair(self, c):
        """Accept a record the caller paired with the frontier."""
        rec, current_rec = c.rec, c.frontier
        rec_name = _bare(rec.node)
        # ---- Forced pair override ----
        forced_pair_match = (
            current_rec.header in self.forced_pairs
            and rec.header == self.forced_pairs[current_rec.header]
        ) or (
            rec.header in self.forced_pairs
            and current_rec.header == self.forced_pairs[rec.header]
        )
        if forced_pair_match:
            _dbg("  -> ACCEPT forced pair %s into cluster", rec_name)
            self.accept(rec, role="extending", direction=self.current_direction)
            return True
        return False

    def _too_far(self, c):
        """Node-ID distance gate (heuristic prerequisite)."""
        rec = c.rec
        # ---- ID-distance gate (heuristic prerequisite) ----
        cluster_distance = get_min_distance(self.current_indices, rec.ids)
        if cluster_distance > self.max_id_distance:
            _dbg("  -> SKIP heuristic: cluster_distance=%d > max_id_distance=%d",
                 cluster_distance, self.max_id_distance)
            self.break_and_seed(rec)
            return True
        return False

    def _module_accept(self, c):
        """Accept a module partner of a member, when the frontier or the forward chain allows it."""
        rec, idx, current_rec, cluster_members = c.rec, c.idx, c.frontier, c.members
        overlaps, direction, metrics = c.overlaps, c.direction, c.metrics
        rec_name = _bare(rec.node)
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
                and _nothing_past_frontier(rec, idx, self.strand_ids, self.cluster_coords, self.max_id_distance)):
            gate_passed = True
            _dbg("  -> terminal module gate: nothing past the frontier for %s", rec_name)
        # Module geometry relaxes only vs actual slot members.
        established_recs = self._slotted()
        module_geom = (
            overlaps
            and self._pairs_as_module(rec)
        )
        if module_geom and gate_passed:
            _dbg("  => MODULE accept %s (direction=%s, at_frontier=%s)",
                 rec_name, direction, at_frontier)
            _log_decisive_rescue(rec, cluster_members, self.median_ref_length,
                                 established_recs, self.ref_columns)
            self.accept(rec, role="module", direction=self.current_direction)
            return True
        if module_geom and _lookahead_extends_walk(
                rec, idx, self.strand_ids, current_rec, self.max_id_distance):
            _dbg("  => MODULE accept %s "
                 "(lookahead-extends-walk past frontier.end=%d)",
                 rec_name, current_rec.end)
            _log_decisive_rescue(rec, cluster_members, self.median_ref_length,
                                 established_recs, self.ref_columns)
            self.accept(rec, role="module", direction=self.current_direction)
            return True
        return False

    def _path_a(self, c):
        """Extends, no overlap: a clean extension, unless the record jumped ahead."""
        rec, idx, current_rec, direction = c.rec, c.idx, c.frontier, c.direction
        rec_name = _bare(rec.node)
        spike_next = c.next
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
                    and self.scale.gap(current_rec.max_data_col, rec.min_data_col)
                    > self.max_gap)
        if ((len(self.members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
             or len(rec.seq_data_coords) <= _SHORT_SPIKE_COLS
             or far_jump)
                and not (rec.seq_data_coords & self.cluster_coords)
                and spike_next is not None
                and spike_next.parent == current_rec.parent
                and (current_rec.seq_data_coords
                     & spike_next.seq_data_coords)
                and spike_next.min_data_col < rec.min_data_col
                and spike_next.max_data_col < rec.max_data_col
                and spike_next.min_data_col
                > min(self.cluster_coords) + _CONTAINMENT_EDGE_TOL
                and _lookahead_extends_walk(
                    spike_next, idx + 1, self.strand_ids, current_rec,
                    self.max_id_distance)
                and self.scale.gap(current_rec.max_data_col, rec.min_data_col)
                > min(self.max_gap * _SPIKE_MIN_FRONTIER_GAP_FRACTION,
                      _SPIKE_MIN_FRONTIER_GAP_CAP)):
            self.held_seeds.append(rec)
            _dbg("  => SKIP spike %s (jumped ahead; next %s continues "
                 "frontier MSA %d-%d, not it; held as seed)",
                 rec_name, _bare(spike_next.node),
                 current_rec.start, current_rec.end)
            return
        # Path A: clean extension.
        _dbg("  => PATH A accept %s", rec_name)
        self.accept(rec, role="extending", direction=direction)
        return

    def _path_c(self, c):
        """Extends with overlap: an extension with a seam, a fragment, or the next copy."""
        rec, current_rec, cluster_members, direction = c.rec, c.frontier, c.members, c.direction
        rec_name = _bare(rec.node)
        # Path C: extending with seam overlap.
        if _is_contained_fragment(rec, current_rec, self.fragment_ratio):
            _dbg("  -> PATH C drop: fragment containment "
                 "(ratio=%.3f < %.3f)",
                 len(rec.seq_data_coords) / max(1, len(current_rec.seq_data_coords)),
                 self.fragment_ratio)
            return
        if _has_paralog_overlap(rec, self.members_meta,
                                self.max_candidate_overlap,
                                exclude_rec=current_rec,
                                median_ref_length=self.median_ref_length):
            if self._read_through_accept(rec, direction):
                return
            if self._inside_run_accept(rec, current_rec, direction):
                return
            _dbg("  => PATH C reject %s as paralog", rec_name)
            if _is_pseudogenic_fragment(
                    rec, cluster_members, self.cluster_coords,
                    self.median_ref_length, self.current_direction):
                _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path C paralog) -- skip",
                     rec_name)
                return
            self.break_and_seed(rec)
            return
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
        cluster_max = max(self.cluster_coords) if self.cluster_coords else -1
        recover = (len(rec.seq_data_coords & self.cluster_coords)
                   / max(1, len(rec.seq_data_coords)))
        restarts = (rec.min_data_col is not None and self.cluster_coords
                    and rec.min_data_col <= min(self.cluster_coords) + _CONTAINMENT_EDGE_TOL)
        advances = rec.max_data_col is not None and rec.max_data_col > cluster_max
        if (rec.max_data_col is not None
                and (not advances or (recover >= 0.55 and restarts))
                and not self._pairs_as_module(rec)):
            if self._read_through_accept(rec, direction):
                return
            if self._inside_run_accept(rec, current_rec, direction):
                return
            _dbg("  => PATH C COPY BREAK %s (re-covers %.2f, %s, not a "
                 "module -- next tandem copy)", rec_name, recover,
                 f"no MSA advance past {cluster_max}" if not advances
                 else "restarts at the cluster origin")
            self.break_and_seed(rec)
            return
        if self._repeats_frontier(c):
            return
        _dbg("  => PATH C accept %s (advances frontier past %d)",
             rec_name, cluster_max)
        self.accept(rec, role="extending", direction=direction)
        return

    def _repeats_frontier(self, c):
        """The exon before rec, met again: its alternative when the gene goes on past both or ends with both,
        else the start of the next copy. One transcript never holds both."""
        rec, current_rec = c.rec, c.frontier
        rc, fc = rec.seq_data_coords, current_rec.seq_data_coords
        small = min(len(rc), len(fc))
        shared = len(rc & fc)
        if not small or shared < _REPEAT_MIN_SHARED * small:
            return False
        mutual = shared >= _REPEAT_MUTUAL_SHARED * max(len(rc), len(fc))
        if _backward_share(fc, rc) < (_REPEAT_MUTUAL_BACKWARD if mutual else _REPEAT_MIN_BACKWARD):
            return False
        if self._read_through_accept(rec, c.direction) or self._inside_run_accept(rec, current_rec, c.direction):
            return True
        if self._alternative_of_frontier(c):
            self.accept(rec, role="module", direction=self.current_direction)
            new_member = self.members_meta[-1]
            if new_member.module_slot is None:
                _assign_module_slot(new_member, [current_rec], self.members_meta)
            _dbg("  => REPEAT %s of %s: alternative -> slot %s", _bare(rec.node), _bare(current_rec.node),
                 new_member.module_slot)
            return True
        _dbg("  => REPEAT %s of %s: next copy", _bare(rec.node), _bare(current_rec.node))
        self.break_and_seed(rec)
        return True

    def _alternative_of_frontier(self, c):
        """rec and the frontier are of like size, short of a whole gene, with an exon before both;
        and either no later record goes past them (alternative last exons) or the next one extends each."""
        rec, current_rec, nxt = c.rec, c.frontier, c.next
        la, lb = len(rec.seq_data_coords), len(current_rec.seq_data_coords)
        if min(la, lb) < 0.5 * max(la, lb) or (
                self.median_ref_length is not None and max(la, lb) >= self.median_ref_length * _SUB_GENE_FRACTION):
            return False
        first = min(rec.min_data_col, current_rec.min_data_col)
        if not any(m is not current_rec and m.seq_data_coords and m.min_data_col < first for m in c.members):
            return False
        if (_nothing_past_frontier(rec, c.idx, self.strand_ids, self.cluster_coords, self.max_id_distance)
                or self.scale.gap(min(rec.max_data_col, current_rec.max_data_col), self.scale.cols[-1] + 1)
                <= _LAST_EXON_SLACK):
            return True
        if nxt is None or nxt.parent != rec.parent or nxt.strand != rec.strand:
            return False
        ext, ov, _, _ = self._classify(nxt, current_rec)
        return ext and not ov and self._continues(nxt, rec, self.current_direction or "forward")

    def _path_b(self, c):
        """Overlaps without extending: a module, a fragment, a stray or another copy."""
        if self._path_b_contained(c) or self._path_b_stray(c):
            return
        if c.direction is None:
            if self._path_b_behind_frontier(c) or self._path_b_evict_frontier(c):
                return
        elif self._path_b_alternative(c):
            return
        self.break_and_seed(c.rec)

    def _path_b_contained(self, c):
        """A record contained in a member (or holding one): module, fragment, or neither."""
        rec, idx, current_rec, direction = c.rec, c.idx, c.frontier, c.direction
        rec_name = _bare(rec.node)
        # Path B: contained record = module only if it edge-touches the
        # container (shared splice) and clears the size threshold; else the
        # forward chain splits a real interior alt from a re-walking copy.
        pathb_gate = (
            direction is not None
            or _at_frontier_position(rec, current_rec)
            or _lookahead_extends_walk(
                rec, idx, self.strand_ids, current_rec, self.max_id_distance)
        )
        ctn = _find_containment(rec, self.members_meta) if pathb_gate else None
        if not pathb_gate:
            _dbg("  -> PATH B containment skipped: %s fails "
                 "frontier-monotonicity and forward chain does not "
                 "extend past frontier MSA %d-%d",
                 rec_name, current_rec.start, current_rec.end)
        if ctn is not None and self.median_ref_length is not None:
            _container_rec = ctn[0]
            _sub_gene_cap = self.median_ref_length * _SUB_GENE_FRACTION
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
            container_rec, ctn_dir, ratio, _exact = ctn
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
            if touches_edge:
                return self._edge_containment(c, *ctn)
            return self._internal_containment(c, container_rec, ctn_dir, ratio, contained_ref, container_ref,
                                              overhang_left, overhang_right)
        return False

    def _internal_containment(self, c, container_rec, ctn_dir, ratio, contained_ref, container_ref,
                              overhang_left, overhang_right):
        """Contained without a shared splice edge: a redundant fragment, the next copy, or a better seed."""
        rec, idx, current_rec = c.rec, c.idx, c.frontier
        rec_name = _bare(rec.node)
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
            if container_rec is not current_rec and not self._stray_by_lookahead(
                    rec, idx, ratio < 0.50, f"re-walks {_bare(container_rec.node)}, behind the frontier",
                    current_rec):
                _dbg("  => PATH B COPY HEAD %s (re-walks %s, behind "
                     "the frontier) -- next copy", rec_name,
                     _bare(container_rec.node))
                self.break_and_seed(rec)
            return True
        # Reverse containment (rec holds a member). If rec's data
        # cols PROPERLY superset the whole cluster so far, the
        # cluster is just an inferior seed rec subsumes -- the
        # genomic sort fed the narrower seed first (lower gstart
        # despite a narrower MSA extent). Reseat on rec instead of
        # dropping it as a stray; the seed loses no columns since
        # rec covers them all.
        if self.cluster_coords < set(rec.seq_data_coords):
            _dbg("  => PATH B reseat: %s reverse-contains whole "
                 "cluster (members=%d, ratio=%.3f) -> reseed on "
                 "superior container",
                 rec_name, len(self.members_meta), ratio)
            self.start(rec)
            return True
        # rec holds only part of the cluster: fall through to the
        # shared stray lookahead below.
        return False

    def _edge_containment(self, c, container_rec, ctn_dir, ratio, ctn_exact):
        """Contained and sharing a splice edge: a module when it is large enough and anchored upstream."""
        rec, idx, current_rec, direction = c.rec, c.idx, c.frontier, c.direction
        rec_name = _bare(rec.node)
        # Upstream-context check: require a member whose data ends
        # strictly before the candidate's begins (real N-term anchor);
        # the looser "min < pair_min" form admitted paralog starts.
        rec_min = rec.min_data_col
        has_upstream = any(
            m.rec is not container_rec
            and m.rec.seq_data_coords
            and m.rec.max_data_col < rec_min
            for m in self.members_meta
        )
        effective_ratio = ratio
        # Bypass the contained size check when rec already
        # shares columns with an established slot member;
        # computed inline here (its only consumer) to avoid the
        # per-member scan on every candidate.
        if effective_ratio < 0.50 and not any(
                m.module_slot is not None
                and m.rec.seq_data_coords & rec.seq_data_coords
                for m in self.members_meta):
            # Only rec contained in a member is the undersized piece.
            if ctn_dir == "forward" and _retained_intron(
                    container_rec, rec, self._member_recs(),
                    {id(m.rec): m.module_slot for m in self.members_meta}, self.ref_columns):
                # contained only in the container's retained intron: the next exon
                _dbg("  => PATH B accept %s (next exon past %s's retained intron)",
                     rec_name, _bare(container_rec.node))
                self.accept(rec, role="extending", direction=direction)
                return True
            if ctn_dir == "forward" and _lookahead_extends_walk(
                    rec, idx, self.strand_ids, current_rec,
                    self.max_id_distance):
                # Undersized contained fragment, but the copy
                # provably continues past the frontier within
                # this locus: a redundant sub-fragment. Drop it
                # (held as the tail in case a break follows)
                # -- breaking would strand the continuation.
                _dbg("  -> PATH B drop undersized sub-fragment "
                     "%s vs %s (walk continues past frontier)",
                     rec_name, _bare(container_rec.node))
                if self.held_tail is None:
                    self.held_tail = rec
                return True
            _dbg("  => PATH B reject %s vs %s -- size "
                 "mismatch (ratio=%.3f < 0.50)",
                 rec_name, _bare(container_rec.node),
                 effective_ratio)
            # Fall through to break_and_seed.
        elif has_upstream and (ctn_exact
                or _lookahead_extends_walk(
                    rec, idx, self.strand_ids, current_rec,
                    self.max_id_distance)):
            # Near-identical copies (exact=False) only join as
            # a module if their forward chain pushes the cluster
            # into new columns; a full paralog re-covers and is
            # refused (falls through to break_and_seed).
            _dbg("  => PATH B module accept %s vs %s "
                 "(%s containment, ratio=%.3f, edge-touching)",
                 rec_name, _bare(container_rec.node),
                 ctn_dir, ratio)
            self.accept(rec, role="module",
                        direction=self.current_direction)
            new_member = self.members_meta[-1]
            if new_member.module_slot is None:
                _assign_module_slot(
                    new_member, [container_rec], self.members_meta)
                _dbg("    module annotation for %s with "
                     "partners %s -> slot %s",
                     _bare(rec.node),
                     _bare(container_rec.node),
                     new_member.module_slot)
            return True
        return False

    def _path_b_stray(self, c):
        """Skip a sub-gene record when the next one goes on with the cluster and not with it."""
        rec, current_rec = c.rec, c.frontier
        rec_name = _bare(rec.node)
        # Stray lookahead for every Path B exit: an overhanging rec
        # yields no containment, so ctn-gating made this unreachable.
        # Sub-gene sized only: a full paralogous copy re-covers every
        # column, so has_new goes false and it lands here looking like a
        # stray. Skipping it would delete a whole gene.
        sub_gene = (
            self.median_ref_length is None
            or len(rec.seq_data_coords)
            < self.median_ref_length * _SUB_GENE_FRACTION
        )
        next_rec = c.next
        if (sub_gene and next_rec is not None
                and next_rec.parent == current_rec.parent):
            next_extends, next_overlaps, _, _ = self._classify(next_rec, current_rec)
            # Stray only if next would actually be ACCEPTED (continues the
            # walk). A next that overlaps and is a paralog or contained
            # fragment seeds its own cluster, so rec is not a stray then.
            next_accepted = next_extends and not (
                next_overlaps and (
                    _is_contained_fragment(
                        next_rec, current_rec, self.fragment_ratio)
                    or _has_paralog_overlap(
                        next_rec, self.members_meta, self.max_candidate_overlap,
                        exclude_rec=current_rec,
                        median_ref_length=self.median_ref_length)
                )
            )
            # ...and only if next does NOT continue rec itself. If next
            # tiles onto rec, rec is the seed of a new copy that next
            # completes -- not a stray (mirrors the Path D lookahead).
            next_extends_rec = (self._continues(next_rec, rec)
                                and not self._joins_first(next_rec, current_rec, rec))
            if next_accepted and not next_extends_rec:
                _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path B stray: next %s "
                     "extends cluster)",
                     rec_name, _bare(next_rec.node))
                return True
        return False

    def _joins_first(self, nxt, frontier, rec):
        """True if nxt is the cluster's next exon although it could also follow rec, a fragment lying between them.

        The cluster has to be a gene under way (two exons, or rec no longer than a short exon): after a
        single module, rec can be a decayed module that shares nxt. A rec at the cluster's own start is a new copy."""
        def missing(a):
            return self.scale.gap(min(a.max_data_col, nxt.max_data_col), max(a.min_data_col, nxt.min_data_col))
        if self.current_direction == "reverse":
            return False
        under_way = sum(m.role == "extending" for m in self.members_meta) >= 2
        return ((under_way or len(rec.seq_data_coords) <= _SHORT_SPIKE_COLS)
                and self.scale.gap(min(self.cluster_coords), rec.min_data_col) > _SHORT_SPIKE_COLS
                and missing(rec) - max(0, missing(frontier)) > _SHORT_SPIKE_COLS)

    def _path_b_behind_frontier(self, c):
        """A record behind the frontier that adds nothing: the next copy's first exon, or a stray to hold."""
        rec, current_rec, metrics, next_rec = c.rec, c.frontier, c.metrics, c.next
        rec_name = _bare(rec.node)
        # A candidate overlapping, adding nothing, and behind the frontier
        # is a tandem copy or a pseudogenic stray; the discriminator is the
        # genomic jump as a fraction of the cluster span (~1 copy, <<1 stray).
        behind_frontier = (
            rec.min_data_col is not None
            and current_rec.min_data_col is not None
            and rec.min_data_col < current_rec.min_data_col
        )
        stray_or_copy = (
            len(self.members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
            and (metrics["candidate_overlap"] >= _STRAY_MIN_OVERLAP
                 or self._sub_exon_fragment(rec))
            and not metrics["has_new_content"]
            and behind_frontier
        )
        if stray_or_copy:
            member_gstarts = [
                m.rec.genomic_start for m in self.members_meta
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
                m.rec.min_data_col for m in self.members_meta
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
                next_continues_rec = self._continues(next_rec, rec)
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
                self.break_and_seed(rec)
                return True
            # Pseudogenic stray: re-covers clustered columns, adds
            # nothing. Hold at most ONE.
            if (len(rec.seq_data_coords)
                    < self.max_gap * _STRAY_SIZE_FRACTION):
                if self.held_stray is None:
                    self.held_stray = rec
                    _dbg("  => HOLD stray %s (one held; a break or a "
                         "2nd stray promotes it to a copy seed)",
                         rec_name)
                    return True
                # A second stray continuing the held one is the copy
                # body: break so the held head seeds it. An unrelated
                # one just displaces (the old one orphans).
                if (self.held_stray.parent == rec.parent
                        and self.held_stray.max_data_col is not None
                        and rec.min_data_col is not None
                        and rec.min_data_col
                        > self.held_stray.max_data_col):
                    _dbg("  => STRAY OVERFLOW %s: continues held %s; "
                         "held seeds a new copy",
                         rec_name, _bare(self.held_stray.node))
                    self.break_and_seed(rec)
                    return True
                prev = self.held_stray
                self.held_stray = rec
                self.held_seeds.append(prev)
                _dbg("  => stray %s displaces held %s (unrelated; "
                     "one held)", rec_name, _bare(prev.node))
                return True
        return False

    def _path_b_evict_frontier(self, c):
        """Make room for the record by evicting a frontier that is a spike, a fragment or inside it."""
        rec, idx, current_rec = c.rec, c.idx, c.frontier
        rec_name = _bare(rec.node)
        # Frontier may be a lone out-of-order spike. TRY evicting
        # it; commit only if the candidate is admitted afterward.
        spike = self._try_spike_eviction(rec, current_rec, idx)
        if spike is not None:
            self.held_seeds.append(spike)
            _dbg("  => EVICT frontier spike %s; %s admitted "
                 "as module", _bare(spike.node), rec_name)
            return True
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
        if (rec.min_data_col is not None and self.cluster_coords
                and rec.min_data_col
                > min(self.cluster_coords) + _CONTAINMENT_EDGE_TOL
                and self._try_fragment_frontier_eviction(
                    rec, current_rec)):
            return True
        if self._read_through_accept(rec, self.current_direction or "forward"):
            return True
        if self._inside_run_accept(rec, current_rec, self.current_direction or "forward"):
            return True
        _dbg("  => PATH B reject %s -- direction-incompatible "
             "with frontier (monotonicity)", rec_name)
        return False

    def _path_b_alternative(self, c):
        """A record adjacent to the frontier: half a module, the next exon, or the frontier's alternative."""
        rec, current_rec, cluster_members = c.rec, c.frontier, c.members
        direction, metrics, next_rec = c.direction, c.metrics, c.next
        rec_name = _bare(rec.node)
        # Intron-split exon fragment: an edge-sharing half of an array
        # alternative completed by the next record; module detection fails
        # on a half-tile, but breaking orphans the other half, so keep it.
        tile_partner = _tiling_fragment_partner(
            rec, next_rec, self.members_meta,
            metrics["candidate_overlap"],
            metrics["has_new_content"], _TILING_MIN_OVERLAP)
        if tile_partner is not None:
            self.accept(rec, role="module", direction=self.current_direction)
            new_member = self.members_meta[-1]
            if new_member.module_slot is None:
                _assign_module_slot(
                    new_member, [tile_partner], self.members_meta)
            _dbg("  => TILING-FRAGMENT module accept %s (5' half of "
                 "intron-split alternative; %s completes the tile) "
                 "-> slot %s", rec_name, _bare(next_rec.node),
                 new_member.module_slot)
            return True
        # One of the two reads through the other's intron: rec is the next exon.
        slots_of = {id(m.rec): m.module_slot for m in self.members_meta}
        if (_retained_intron(current_rec, rec, cluster_members, slots_of, self.ref_columns)
                or _retained_intron(rec, current_rec, cluster_members, slots_of, self.ref_columns)):
            _dbg("  => PATH B accept %s (next exon past %s's retained intron)",
                 rec_name, _bare(current_rec.node))
            self.accept(rec, role="extending", direction=direction)
            return True
        # A near-equal overlap of the frontier is its alternative when the next record extends
        # past both, cleanly and continuing each; otherwise break as before. As for any module
        # pair, a member must start before both: alternatives need an anchor.
        la, lb = len(rec.seq_data_coords), len(current_rec.seq_data_coords)
        pair_min = min(rec.min_data_col, current_rec.min_data_col) if la and lb else None
        nxt = c.next
        if (nxt is not None and nxt.parent == rec.parent and nxt.strand == rec.strand
                and la and lb and min(la, lb) / max(la, lb) >= 0.50
                and any(m is not current_rec and m.seq_data_coords and m.min_data_col < pair_min
                        for m in cluster_members)
                and len(rec.seq_data_coords & current_rec.seq_data_coords) / min(la, lb)
                >= _MIN_MODULE_OVERLAP
                and (self.median_ref_length is None
                     or max(la, lb) < self.median_ref_length * _SUB_GENE_FRACTION)
                and not _retained_intron(*((current_rec, rec) if lb > la else (rec, current_rec)),
                                         cluster_members, None, self.ref_columns)):
            ext, ov, _, _ = self._classify(nxt, current_rec)
            cont = self._continues(nxt, rec, self.current_direction or "forward")
            if ext and not ov and cont:
                partner = current_rec
                self.accept(rec, role="module", direction=self.current_direction)
                new_member = self.members_meta[-1]
                if new_member.module_slot is None:
                    _assign_module_slot(new_member, [partner], self.members_meta)
                _dbg("  => ALTERNATIVE %s of %s (next %s extends past both) -> slot %s",
                     rec_name, _bare(partner.node), _bare(nxt.node), new_member.module_slot)
                return True
        if self._inside_run_accept(rec, current_rec, self.current_direction or "forward"):
            return True
        _dbg("  => PATH B reject %s -- not a module", rec_name)
        return False

    def _path_d(self, c):
        """Neither extends nor overlaps: skip a stray, rescue an out-of-order record, or break."""
        rec, idx, current_rec, cluster_members = c.rec, c.idx, c.frontier, c.members
        rec_name = _bare(rec.node)
        # Path D: neither extends nor overlaps.
        if _is_pseudogenic_fragment(
                rec, cluster_members, self.cluster_coords,
                self.median_ref_length, self.current_direction):
            _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path D) -- skip", rec_name)
            return

        # Lookahead-1 stray detection: if the next same-parent record extends
        # the current cluster but not rec, rec is a stray between cluster and
        # continuation -- pseudogenic-fragment it (same-parent gating required).
        next_rec = c.next
        if (next_rec is not None
                and next_rec.parent == current_rec.parent):
            next_extends_cluster, *_ = self._classify(next_rec, current_rec)
            next_extends_rec = self._continues(next_rec, rec)
            if next_extends_cluster and not next_extends_rec:
                _dbg("  => PSEUDOGENIC-FRAGMENT %s (Path D, stray-fragment "
                     "lookahead: next %s extends cluster but not rec)",
                     rec_name, _bare(next_rec.node))
                return

        # ---- Rewind attempt ----
        # Before breaking, un-accept recent records in case `rec` was just
        # out-of-order in gpos; on success drop the rolled records and accept it.
        rewound = self._try_rewind(rec)
        if rewound is not None:
            dropped, r_direction = rewound
            _dbg("  => REWIND %s: dropped %s, accept as PATH A "
                 "(direction=%s)",
                 rec_name, _bare(dropped.node), r_direction)
            self.accept(rec, role="extending", direction=r_direction)
            return

        # Fragment-frontier eviction: if the frontier is a subset of the
        # breaking candidate, it over-advanced as a truncated piece; evict
        # it, accept the candidate, and re-seed the fragment.
        if self._try_fragment_frontier_eviction(rec, current_rec):
            return

        sizes = sorted(len(m.rec.seq_data_coords) for m in self.members_meta)
        if self._stray_by_lookahead(rec, idx, len(rec.seq_data_coords) < 0.50 * sizes[len(sizes) // 2],
                                    "neither extends nor overlaps", current_rec):
            return
        if self._read_through_accept(rec, self.current_direction or "forward"):
            return
        if self._inside_run_accept(rec, current_rec, self.current_direction or "forward"):
            return
        _dbg("  => PATH D break on %s", rec_name)
        self.break_and_seed(rec)

    def _stray_by_lookahead(self, rec, idx, small, why, current_rec):
        # A small record that would end the cluster is a stray when the next record goes on with the
        # cluster and not with it, or continues the cluster's frontier more closely than it.
        if not small or idx + 1 >= len(self.strand_ids):
            return False
        nxt = self.strand_ids[idx + 1]
        if nxt.parent != current_rec.parent or nxt.strand != current_rec.strand:
            return False
        ext, ov, _, _ = self._classify(nxt, current_rec)
        module_join = not (ext and not ov)
        if module_join and not (ov and self._pairs_as_module(nxt)):
            return False
        cont = self._continues(nxt, rec)
        # next joining as the frontier's alternative and continuing rec: rec heads that alternative
        if cont and (module_join or abs(nxt.min_data_col - rec.max_data_col)
                     <= abs(nxt.min_data_col - current_rec.max_data_col)):
            return False
        self.held_seeds.append(rec)
        _dbg("  => STRAY %s (%s; next %s goes on with the cluster)", _bare(rec.node), why, _bare(nxt.node))
        return True

    def _sub_exon_fragment(self, rec):
        # Inside the cluster bar the edge tolerance, under half its member, not at the N-terminus.
        if len(rec.seq_data_coords - self.cluster_coords) > _CONTAINMENT_EDGE_TOL:
            return False
        best = max(self.members_meta, key=lambda m: len(rec.seq_data_coords & m.rec.seq_data_coords))
        if 2 * len(rec.seq_data_coords & best.rec.seq_data_coords) >= len(best.rec.seq_data_coords):
            return False
        return sum(1 for c in self.cluster_coords if c < rec.min_data_col) > _CONTAINMENT_EDGE_TOL

    def _read_through_accept(self, rec, direction):
        # rec overlaps a member only by reading through the intron between them (either way): it is the next exon
        members = self._member_recs()
        slots_of = {id(m.rec): m.module_slot for m in self.members_meta}
        for m in members:
            if len(m.seq_data_coords & rec.seq_data_coords) > _CONTAINMENT_EDGE_TOL and (
                    _retained_intron(m, rec, members, slots_of, self.ref_columns)
                    or _retained_intron(rec, m, members, slots_of, self.ref_columns)):
                _dbg("  => READ-THROUGH accept %s (next exon past %s's retained intron)", _bare(rec.node), _bare(m.node))
                self.accept(rec, role="extending", direction=direction)
                return True
        return False

    def _inside_run_accept(self, rec, frontier, direction):
        # fragments inside rec's columns, the frontier among them, give way to rec when the rest of the cluster
        # stays clear of it, it is within reach of the frontier, and it matches the references at least as well there
        rc = rec.seq_data_coords
        if self.ref_columns is None or not rc or rec.genomic_start is None:
            return False
        inside = [m for m in self.members_meta if m.rec.seq_data_coords
                  and len(m.rec.seq_data_coords & rc) >= _FRAGMENT_SUBSET_THRESHOLD * len(m.rec.seq_data_coords)]
        # only fragments give way: an established alternative or a piece half rec's size or more stays
        if any(m.module_slot is not None or len(m.rec.seq_data_coords) >= 0.5 * len(rc) for m in inside):
            return False
        if not any(m.rec is frontier for m in inside):
            return False
        gone = {id(m) for m in inside}
        keep = [m for m in self.members_meta if id(m) not in gone]
        if not keep or any(len(m.rec.seq_data_coords & rc) > _CONTAINMENT_EDGE_TOL for m in keep):
            return False
        anchor = keep[-1].rec
        if (frontier.parent != rec.parent or frontier.genomic_start is None
                or abs(rec.genomic_start - frontier.genomic_start)
                > _genomic_reach(self._member_recs(), rec.parent)):
            return False
        cols = sorted(set().union(*(m.rec.seq_data_coords for m in inside)) & rc)
        s_rec = _ref_scores(rec.seq, cols, self.ref_columns)
        s_in = [x for m in inside for x in _ref_scores(m.rec.seq, sorted(m.rec.seq_data_coords & rc), self.ref_columns)]
        if not s_rec or not s_in or sum(s_rec) / len(s_rec) < sum(s_in) / len(s_in):
            return False
        self.members_meta = keep
        self.current_indices = set().union(*(m.rec.ids for m in keep))
        self.cluster_coords = set().union(*(m.rec.seq_data_coords for m in keep))
        self.accept_snapshots.clear()
        self.last_rec = anchor
        run = [m.rec for m in inside]
        if len(run) > 1:
            self.held_runs.append(run)
        else:
            self.held_seeds.append(run[0])
        _dbg("  => INSIDE-RUN %s replaces %s (inside its columns)", _bare(rec.node),
             "; ".join(_bare(r.node) for r in run))
        self.accept(rec, role="extending", direction=direction)
        return True

    def _wall_bridged(self, rec, frontier_rec):
        """True if rec may cross a wall: a clean extension (as the classify
        step would call it) in the cluster's direction that starts within
        _WALL_BRIDGE_MAX_GAP_COLS MSA columns of the cluster's edge and
        re-covers at most _WALL_BRIDGE_MAX_OVERLAP_COLS of its columns."""
        if not self.cluster_coords or rec.min_data_col is None or rec.max_data_col is None:
            return False
        ext, ov, direction, _ = self._classify(rec, frontier_rec, genome_gap=self.held_tail is None)
        if not ext or ov or direction is None:
            return False
        if self.current_direction is not None and direction != self.current_direction:
            return False
        if direction == "forward":
            gap = self.scale.gap(max(self.cluster_coords), rec.min_data_col)
        else:
            gap = self.scale.gap(rec.max_data_col, min(self.cluster_coords))
        return -_WALL_BRIDGE_MAX_OVERLAP_COLS <= gap <= _WALL_BRIDGE_MAX_GAP_COLS

    def _try_spike_eviction(self, rec, current_rec, idx):
        """Last-resort rescue at a monotonicity break. If the frontier
        is a lone out-of-order spike, un-accept it and re-test the
        candidate; commit the eviction ONLY if the candidate is then
        admitted as a module. Otherwise restore the spike. Returns the
        evicted spike (to seed its own cluster) or None."""
        if (len(self.members_meta) < _MIN_SPIKE_EVICT_MEMBERS
                or not self.accept_snapshots):
            return None
        prev_last = self.accept_snapshots[-1]["prev_last_rec"]
        # Spike: frontier disjoint (data cols) from BOTH the candidate
        # and its own predecessor, and sub-gene sized. A real distal
        # exon abuts its predecessor; a substantial disjoint record is
        # a tandem-array member, not a stray fragment.
        fc = current_rec.seq_data_coords
        if (prev_last is None or fc & rec.seq_data_coords
                or fc & prev_last.seq_data_coords):
            return None
        if (self.median_ref_length is not None
                and len(fc) >= self.median_ref_length * _SUB_GENE_FRACTION):
            return None
        # Require a real MSA gap, not mere disjointness: a contiguous
        # exon boundary (a few cols) is not a spike; an out-of-order
        # fragment sits a large fraction of the alignment past its
        # predecessor.
        if current_rec.min_data_col > prev_last.max_data_col:
            spike_gap = self.scale.gap(prev_last.max_data_col, current_rec.min_data_col)
        else:
            spike_gap = self.scale.gap(current_rec.max_data_col, prev_last.min_data_col)
        if spike_gap <= self.max_gap * _SPIKE_GAP_FRACTION:
            return None
        spike_snap = self.accept_snapshots[-1]
        spike = self._undo_last_accept()
        if spike is not current_rec:
            if spike is not None:
                self.accept(spike, role=spike_snap["role"],
                            direction=spike_snap["direction"], restore=True)
            return None
        # TRY: re-test the candidate against the restored frontier.
        # Keep the eviction only if it now joins as a module; a
        # candidate that still breaks means the spike was a real member.
        _rext, r_ov, r_dir, r_m = self._classify(rec, self.last_rec)
        module_geom = r_ov and self._pairs_as_module(rec)
        gate = (r_dir is not None
                or _at_frontier_position(rec, self.last_rec)
                or not r_m["has_new_content"])
        if module_geom and (gate or _lookahead_extends_walk(
                rec, idx, self.strand_ids, self.last_rec, self.max_id_distance)):
            self.accept(rec, role="module", direction=self.current_direction)
            return spike
        # Not admitted: restore the spike, report no eviction.
        self.accept(spike, role=spike_snap["role"],
                    direction=spike_snap["direction"], restore=True)
        return None

    def _try_fragment_frontier_eviction(self, rec, current_rec):
        """If the frontier is a near-subset (within edge tolerance) of the
        breaking candidate, it over-advanced as a truncated tail; evict it,
        accept the candidate in its place, and hold the fragment to re-seed.
        Returns True if evicted+accepted (caller continues), else False
        (frontier restored if it was disturbed)."""
        if not (len(self.members_meta) >= _MIN_SPIKE_EVICT_MEMBERS
                and self.accept_snapshots
                and current_rec is self.accept_snapshots[-1]["rec"]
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
        if len(self.members_meta) < 4:
            back_reach = rec.seq_data_coords & (
                (self.cluster_coords or set()) - current_rec.seq_data_coords)
            if len(back_reach) > _CONTAINMENT_EDGE_TOL:
                return False
        # a frontier that module-pairs with the candidate is its alternative, not a fragment to evict
        if self._pairs_as_module(rec, [current_rec] + [m.rec for m in self.members_meta if m.rec is not current_rec]):
            _dbg("  => MODULE accept %s (frontier %s is its module partner, not a fragment)",
                 _bare(rec.node), _bare(current_rec.node))
            self.accept(rec, role="module", direction=self.current_direction)
            return True
        frag_snap = self.accept_snapshots[-1]
        fragment = self._undo_last_accept()
        if fragment is current_rec:
            # The members before the frontier may be the rest of an
            # alternative module the candidate spans: evict them with it
            # and hold the run to re-seed as one cluster.
            run = [fragment]
            def _inside(r):
                return (len(r.seq_data_coords & rec.seq_data_coords)
                        >= _FRAGMENT_SUBSET_THRESHOLD * len(r.seq_data_coords))
            while self.accept_snapshots and _inside(self.accept_snapshots[-1]["rec"]):
                run.append(self._undo_last_accept())
            if len(run) > 1 and len(self.members_meta) == 1 and _inside(self.members_meta[0].rec):
                run.append(self.members_meta[0].rec)
                self.start(rec)
            else:
                self.accept(rec, role="extending",
                            direction=self.current_direction or "forward")
            if len(run) > 1:
                self.held_runs.append(run[::-1])
            else:
                self.held_seeds.append(fragment)
            _dbg("  => EVICT fragment frontier %s; %s accepted in its "
                 "place (frontier was a subset)",
                 "; ".join(_bare(r.node) for r in run), _bare(rec.node))
            return True
        # Undo did not return the frontier; restore and report no eviction.
        if fragment is not None:
            self.accept(fragment, role=frag_snap["role"],
                        direction=frag_snap["direction"], restore=True)
        return False

    def _try_rewind(self, rec):
        """Un-accept the last record if `rec` then extends the cluster cleanly: it was only out of order.

        Returns (dropped record, direction of `rec`), or None with the cluster as it was. One step only:
        deeper rewinds are left out on purpose."""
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
            if not self.cluster_coords or not dropped.seq_data_coords or not rec.seq_data_coords:
                return False
            # a misplaced hit can hold as many insert columns as an exon, so it also counts as the
            # smaller one with at most half the conserved columns
            if (len(dropped.seq_data_coords) >= len(rec.seq_data_coords)
                    and 2 * len(dropped.seq_data_coords & self.ref_coords) > len(rec.seq_data_coords & self.ref_coords)):
                return False
            if (dropped.genomic_start is None or rec.genomic_start is None
                    or dropped.parent != rec.parent
                    or abs(rec.genomic_start - dropped.genomic_start)
                    > _genomic_reach(self._member_recs() + [dropped], rec.parent)):
                return False
            if (r_direction or self.current_direction or "forward") == "reverse":
                edge = min(self.cluster_coords)
                gap = self.scale.gap(dropped.max_data_col, edge)
                inside = (rec.max_data_col < edge + _CONTAINMENT_EDGE_TOL
                          and rec.min_data_col >= dropped.min_data_col)
            else:
                edge = max(self.cluster_coords)
                gap = self.scale.gap(edge, dropped.min_data_col)
                inside = (rec.min_data_col > edge - _CONTAINMENT_EDGE_TOL
                          and rec.max_data_col <= dropped.max_data_col)
            if gap < _JUMP_MIN_GAP or not inside:
                return False
            _dbg("  jump-ahead frontier %s (MSA %d-%d, %d cols) skipped %d columns that %s fills",
                 _bare(dropped.node), dropped.min_data_col, dropped.max_data_col,
                 len(dropped.seq_data_coords), gap, _bare(rec.node))
            return True

        if not self.accept_snapshots:
            return None
        snap = self.accept_snapshots[-1]
        undone = self._undo_last_accept()
        extends, overlaps, direction, _ = self._classify(rec, self.last_rec)
        # Commit the rewind only if `rec` now passes as a clean PATH A
        # extension AND precedes the dropped rec in reading order, or the
        # dropped rec jumped the frontier ahead over the columns `rec`
        # fills; other routings need more state, so conservatively don't commit.
        if (extends and not overlaps
                and (_precedes_in_reading_order(undone)
                     or (self.jump_rewind and _jumped_ahead(undone, direction)))):
            return undone, direction
        # No commit -- re-accept the record with its saved role and direction so
        # a module member keeps its role instead of downgrading to "extending".
        self.accept(undone, role=snap["role"], direction=snap["direction"], restore=True)
        return None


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

    walk = StrandWalk(
        gene, max_id_distance, max_gap, ref_coords, median_ref_length, req_seq_coverage, forced_pairs,
        max_candidate_overlap, min_new_fraction, min_new_coverage, fragment_ratio,
        wall_positions, ref_columns, jump_rewind)
    for strand_ids in (negative_ids, positive_ids):
        walk.run_strand(strand_ids)

    csv_data = None
    if output_csv:
        csv_data = [row.to_csv() for cr in walk.cluster_results for row in cr.isoform_rows]
    return walk.cluster_results, walk.kicks, csv_data
