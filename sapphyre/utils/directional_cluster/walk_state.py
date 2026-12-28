"""State of one per-strand clustering walk: the open cluster, its undo stack and the records held aside."""

from dataclasses import dataclass, field

from .core import (
    _dbg, get_min_distance, _bare, ClusterMember, ResidueScale, _has_wall_between,
)
from .detection import (
    classify_candidate, _is_module_of_any, _module_partners, _assign_module_slot, _tiling_pair,
)
from .emit import finalize_cluster


@dataclass
class Candidate:
    """The record being placed, and how it relates to the open cluster."""
    idx: int                 # its place in the strand's reading order
    rec: object
    frontier: object         # last accepted record when the candidate was reached
    next: object             # the record after it, or None
    members: list = field(default_factory=list)   # the cluster's records
    extends: bool = False
    overlaps: bool = False
    direction: object = None
    metrics: dict = field(default_factory=dict)


class WalkState:
    """The open cluster and the operations that change it. The placement rules are in ``loop.StrandWalk``."""

    def __init__(self, gene, max_id_distance, max_gap, ref_coords, median_ref_length, req_seq_coverage, forced_pairs,
                 max_candidate_overlap, min_new_fraction, min_new_coverage, fragment_ratio,
                 wall_positions, ref_columns, jump_rewind):
        self.gene = gene
        self.max_id_distance = max_id_distance
        self.scale = ResidueScale(ref_coords)
        self.max_gap = max_gap  # residues
        self.ref_coords = ref_coords
        self.median_ref_length = median_ref_length
        self.req_seq_coverage = req_seq_coverage
        self.forced_pairs = forced_pairs or {}
        self.max_candidate_overlap = max_candidate_overlap
        self.min_new_fraction = min_new_fraction
        self.min_new_coverage = min_new_coverage
        self.fragment_ratio = fragment_ratio
        self.wall_positions = wall_positions
        self.ref_columns = ref_columns
        self.jump_rewind = jump_rewind
        # shared by both strands
        self.cluster_results = []
        self.kicks = set()
        self.cluster_index = 0
        self.reset([])

    def reset(self, strand_ids):
        """Begin a strand: no open cluster, nothing held."""
        self.strand_ids = strand_ids
        self.members_meta = None       # list[ClusterMember] or None
        self.current_indices = None    # set[int]
        self.current_direction = None
        self.cluster_coords = None     # set[int]
        self.last_rec = None           # the iteration frontier
        # Stack of snapshots, one per accept. Each entry captures the state
        # prior to that accept so ``_undo_last_accept`` can restore it.
        self.accept_snapshots = []
        self.held_seeds = []
        self.held_runs = []            # evicted alternative modules, re-seeded as one cluster each
        self.held_stray = None         # the ONE stray held for the current cluster
        self.held_tail = None          # undersized fragment dropped past the last accept

    def _member_recs(self):
        return [m.rec for m in self.members_meta]

    def _slotted(self):
        """ids of the members that already hold a module slot."""
        return {id(m.rec) for m in self.members_meta if m.module_slot is not None}

    def _classify(self, rec, frontier, genome_gap=False):
        """``classify_candidate`` of a record against the open cluster."""
        return classify_candidate(
            rec, self._member_recs(), self.cluster_coords, frontier, self.current_direction,
            self.max_gap, self.max_candidate_overlap, self.min_new_fraction,
            self.min_new_coverage, self.median_ref_length, genome_gap=genome_gap, scale=self.scale)

    def _continues(self, nxt, rec, direction="forward"):
        """True if nxt extends a cluster made of rec alone."""
        return classify_candidate(
            nxt, [rec], rec.seq_data_coords, rec, direction,
            self.max_gap, self.max_candidate_overlap, self.min_new_fraction,
            self.min_new_coverage, self.median_ref_length, scale=self.scale)[0]

    def _pairs_as_module(self, rec, members=None):
        """True if rec is a module alternative of a member (or of the given records). Gates relax only
        against members that already hold a slot."""
        return _is_module_of_any(
            rec, self._member_recs() if members is None else members, self.median_ref_length,
            established_recs=self._slotted(), ref_columns=self.ref_columns)

    def _finalize(self, released=None):
        """Emit the open cluster; fragments it lets go of are added to ``released``."""
        self.cluster_index = finalize_cluster(
            self.cluster_index, self.members_meta, self.ref_coords, self.cluster_results, self.kicks,
            self.req_seq_coverage, self.median_ref_length, self.gene,
            released_out=released, ref_columns=self.ref_columns)

    def start(self, rec):
        self.held_stray = None
        self.held_tail = None
        self.members_meta = [ClusterMember(rec, "extending")]
        self.current_indices = set(rec.ids)
        # Both strands iterate in protein-reading order (see sort
        # comment above), so the cluster builds in MSA-cols-ascending
        # direction regardless of strand.
        self.current_direction = "forward"
        self.cluster_coords = set(rec.seq_data_coords)
        self.last_rec = rec
        self.accept_snapshots.clear()

    def accept(self, rec, role, direction, restore=False):
        # a rollback re-accept is not a later accept: the held tail stays
        if not restore:
            self.held_tail = None
        new_member = ClusterMember(rec, role)
        # Snapshot pre-accept state so a later rewind can undo this
        # accept cleanly.  We snapshot every "extending" accept;
        # module accepts (role=='module') still snapshot since
        # they also move the frontier.
        self.accept_snapshots.append({
            "rec": rec,
            "role": role,
            "direction": direction,
            "prev_last_rec": self.last_rec,
            "prev_direction": self.current_direction,
            "added_ids": set(rec.ids) - self.current_indices,
            "added_coords": set(rec.seq_data_coords) - self.cluster_coords,
            "members_count": len(self.members_meta),
        })
        self.members_meta.append(new_member)
        self.current_indices.update(rec.ids)
        self.cluster_coords.update(rec.seq_data_coords)
        # Module annotation fires only for module-role accepts; PATH A/C are
        # extensions, and post-hoc module geometry on them mis-groups
        # seam-overlapping siblings as slot alternatives.
        if role == "module":
            cluster_members = [m.rec for m in self.members_meta[:-1]]
            # Relax gates only vs actual slot members; a bare overlapping
            # neighbor (e.g. the constitutive exon abutting the block) must
            # still face the strict edge/span test.
            established_recs = {
                id(m.rec) for m in self.members_meta[:-1]
                if m.module_slot is not None
            }
            partners = _module_partners(
                rec, cluster_members, self.median_ref_length,
                established_recs=established_recs,
                ref_columns=self.ref_columns,
            )
            if partners:
                _assign_module_slot(new_member, partners, self.members_meta)
                _dbg("    module annotation for %s with partners %s "
                     "-> slot %s",
                     _bare(rec.node),
                     "; ".join(_bare(p.node) for p in partners),
                     new_member.module_slot)
        if direction is not None and direction != "bi":
            self.current_direction = direction
        # Extensions advance the frontier; keep it wider only for an in-band
        # narrower module (a narrow variant must not retreat it), but a disjoint
        # module still advances it so a prior spike can't strand later records.
        if (role == "module" and self.last_rec is not None
                and rec.seq_data_coords & self.last_rec.seq_data_coords
                and rec.max_data_col is not None
                and self.last_rec.max_data_col is not None
                and rec.max_data_col <= self.last_rec.max_data_col):
            pass  # keep the wider in-band frontier
        else:
            self.last_rec = rec

    def _undo_last_accept(self):
        """Pop the most recent accept's snapshot and restore state.

        Returns the rec that was un-accepted, or None if the stack
        is empty (i.e., nothing to rewind to -- the cluster is at
        its seed).
        """
        if not self.accept_snapshots:
            return None
        snap = self.accept_snapshots.pop()
        self.members_meta[:] = self.members_meta[: snap["members_count"]]
        self.current_indices.difference_update(snap["added_ids"])
        self.cluster_coords.difference_update(snap["added_coords"])
        self.last_rec = snap["prev_last_rec"]
        self.current_direction = snap["prev_direction"]
        return snap["rec"]

    def _is_copy_head(self, pending, rec):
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
            and get_min_distance(pending.ids, rec.ids) <= self.max_id_distance
            and not (
                self.wall_positions
                and pending.genomic_start is not None
                and rec.genomic_start is not None
                and _has_wall_between(
                    self.wall_positions[rec.parent][rec.strand],
                    pending.genomic_start, rec.genomic_start,
                )
            )
        )

    def break_and_seed(self, rec):
        # A tail held past the last accept sits after the finished cluster.
        tail = self.held_tail
        self.held_tail = None
        released = []
        self._finalize(released)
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
            if self.held_stray is None and not straddles:
                self.held_stray = frag
            else:
                self.held_seeds.append(frag)
        # A held stray is the copy head only if `rec` continues it forward
        # AND within the same locus: the restore accepts `rec` directly, past
        # the main loop's wall + id-distance gates, so re-apply both here -- a
        # stray from a walled-off locus must not glue to `rec` on MSA-column
        # adjacency alone.
        # Restore the held pieces rec continues, in walk order, as the copy head.
        heads = sorted(
            (h for h in (tail, self.held_stray) if h is not None),
            key=lambda h: (h.genomic_start or 0) * (-1 if h.strand == "-" else 1))
        chain = []
        for h in heads:
            if not chain or self._is_copy_head(chain[-1], h):
                chain.append(h)
        while chain and not self._is_copy_head(chain[-1], rec):
            chain.pop()
        if not chain:
            # a first piece that leads nowhere must not block a later one rec continues
            chain = [h for h in heads[1:] if self._is_copy_head(h, rec)][-1:]
        if self.held_stray is not None and all(h is not self.held_stray for h in chain):
            self.held_seeds.append(self.held_stray)
        if chain:
            self.start(chain[0])
            for h in chain[1:]:
                self.accept(h, role="extending",
                            direction=self.current_direction or "forward")
            self.accept(rec, role="extending",
                        direction=self.current_direction or "forward")
            _dbg("  RESTORE held %s as copy head; %s continues it",
                 " + ".join(_bare(h.node) for h in chain), _bare(rec.node))
            return
        self.start(rec)
        _dbg("  START new cluster with seed %s (MSA %d-%d, "
             "gstart=%s, direction=%s)",
             _bare(rec.node), rec.start, rec.end, rec.genomic_start,
             self.current_direction)
