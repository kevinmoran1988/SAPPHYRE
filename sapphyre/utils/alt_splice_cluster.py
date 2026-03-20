"""Strand-aware clustering of exon fragments into gene models.

Assumptions
-----------
1. Each gene = one large module exon + several small scaffold exons.
   Modules from different copies overlap in alignment space.
   Scaffolds don't overlap each other or the module.

2. Within a gene, exons progress monotonically through the protein
   model (strand-aware).

3. A fragment overlapping the module region is: alt-splice of same gene,
   pseudogenic fragment (overlaps but much smaller), or next gene copy.

4. Pseudogenes identifiable pre-clustering by low density, no neighbors,
   small size.

5. Walls justified only by low-quality fragments should be removed.

6. Scaffolds are shared between alt-splice isoforms; deferred modules
   need replay to collect them.

7. The greedy scan can be wrong; finalization decides viability.

Architecture
------------
Phase 0  -- FragmentScorer scores fragments, _validate_walls cleans walls
Phase 1  -- Greedy streaming: quality-gated seeds, deferral of alt-splice
            modules, seed swap
Phase 2  -- Bidirectional replay of deferred modules to collect scaffolds
Dedup    -- Remove subset clusters
"""

from __future__ import annotations

import bisect
from dataclasses import dataclass

from sapphyre_tools import get_overlap

WRITE_DEBUG_LOGS = True


def _open_log(gene):
    if not WRITE_DEBUG_LOGS:
        return None
    return open(f"{gene}.log", "w")


def _log(fh, msg):
    if fh is not None:
        fh.write(msg + "\n")


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ClusterConfig:
    max_id_distance: int
    max_gap: int
    ref_coords: frozenset
    median_ref_length: float
    req_seq_coverage: float = 0.5
    max_candidate_overlap: float = 0.70
    min_new_fraction: float = 0.20
    min_new_coverage: float = 0.03
    fragment_ratio: float = 0.90
    min_density: float = 0.55
    min_neighbor_exons: int = 1
    min_seed_quality: float = 0.45

    @classmethod
    def from_kwargs(cls, max_id_distance, max_gap, ref_coords,
                    median_ref_length, **kw) -> ClusterConfig:
        ref = frozenset(ref_coords) if not isinstance(ref_coords, frozenset) else ref_coords
        accepted = {k: v for k, v in kw.items() if k in cls.__dataclass_fields__}
        return cls(max_id_distance=max_id_distance, max_gap=max_gap,
                   ref_coords=ref, median_ref_length=median_ref_length, **accepted)


# ---------------------------------------------------------------------------
# Record
# ---------------------------------------------------------------------------

class ClusterRec:
    __slots__ = (
        "header", "node", "seq", "start", "end", "genomic_start",
        "parent", "seq_data_coords", "strand", "_ids", "density", "quality",
    )

    def __init__(self, header, node, seq, start, end,
                 genomic_start, parent, seq_data_coords, strand):
        self.header = header
        self.node = node
        self.seq = seq
        self.start = start
        self.end = end
        self.genomic_start = genomic_start
        self.parent = parent
        self.seq_data_coords = seq_data_coords
        self.strand = strand
        self._ids = None
        span = max(1, end - start)
        self.density = len(seq_data_coords) / span if seq_data_coords else 0.0
        self.quality = 1.0

    @property
    def ids(self):
        if self._ids is None:
            self._ids = node_to_ids(self.node)
        return self._ids

    def get_first_id(self):
        return min(self.ids)

    @property
    def data_size(self):
        return len(self.seq_data_coords)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def node_to_components(node):
    return node.removeprefix("NODE_").split("&&")

def node_to_ids(node):
    return [int(x.split("_")[0]) for x in node_to_components(node)]

def get_min_distance(a, b):
    min_d = float("inf")
    for ai in a:
        for bi in b:
            d = abs(ai - bi)
            if d == 0:
                return 0
            if d < min_d:
                min_d = d
    return min_d

def quick_rec(header, frame, seq, start, end, genomic_start=None, parent=None):
    node = header.split("|")[3]
    data_cols = {i for i, let in enumerate(seq[start:end], start) if let != "-"}
    strand = None if frame is None else "-" if frame < 0 else "+"
    return ClusterRec(header, node, seq, start, end, genomic_start,
                      parent, data_cols, strand)

def _has_wall_between(wall_positions, left, right):
    if not wall_positions:
        return False
    if left >= right:
        left, right = right, left
    i = bisect.bisect_right(wall_positions, left)
    return i < len(wall_positions) and wall_positions[i] < right


# ---------------------------------------------------------------------------
# Phase 0: Fragment scoring (Assumption 4)
# ---------------------------------------------------------------------------

class FragmentScorer:
    """Score fragments on density, neighbor context, and size.

    Large fragments (data_size >= median_ref_length * min_large_frac) are
    self-evidently real gene modules and skip the neighbor/isolation
    penalty entirely.  Only small fragments need neighbor validation.

    Two-pass for small fragments: pass 1 computes raw quality, pass 2
    re-evaluates using only high-quality neighbors so noise can't
    self-validate.
    """

    _MIN_LARGE_FRAC = 0.40  # fraction of median_ref_length to be "large"

    def __init__(self, strand_records, cfg):
        self._score(strand_records, cfg)

    @classmethod
    def _score(cls, records, cfg):
        if not records:
            return

        large_threshold = cfg.median_ref_length * cls._MIN_LARGE_FRAC

        # Pass 1: raw scores.
        for rec in records:
            score = 1.0

            if rec.density < cfg.min_density:
                score *= 0.3
            elif rec.density < 0.70:
                ramp = (rec.density - cfg.min_density) / max(0.01, 0.70 - cfg.min_density)
                score *= 0.5 + 0.5 * ramp

            # Large fragments skip the neighbor check — a 400+ col
            # exon is a real module regardless of what surrounds it.
            if rec.data_size >= large_threshold:
                rec.quality = score
                continue

            rec_ids = set(rec.ids)
            neighbor_regions = set()
            for other in records:
                if other is rec:
                    continue
                if get_min_distance(rec_ids, other.ids) > cfg.max_id_distance:
                    continue
                if not other.seq_data_coords:
                    continue
                mid = (min(other.seq_data_coords) + max(other.seq_data_coords)) // 2
                region_bin = mid // 100
                ov = len(rec.seq_data_coords & other.seq_data_coords)
                if ov / max(1, rec.data_size) < cfg.max_candidate_overlap:
                    neighbor_regions.add(region_bin)

            no_neighbors = len(neighbor_regions) < cfg.min_neighbor_exons
            if no_neighbors:
                score *= 0.6

            if rec.data_size < 15:
                score *= 0.7

            if no_neighbors and rec.data_size < 100:
                score *= 0.5

            rec.quality = score

        # Pass 2: re-evaluate small fragments using only neighbors
        # that passed the quality threshold.  Prevents noise clusters
        # from self-validating.
        for rec in records:
            if rec.quality < cfg.min_seed_quality:
                continue  # already low, skip
            if rec.data_size >= large_threshold:
                continue  # large fragments are exempt

            rec_ids = set(rec.ids)
            good_neighbor_regions = set()
            for other in records:
                if other is rec:
                    continue
                if other.quality < cfg.min_seed_quality:
                    continue  # don't count low-quality neighbors
                if get_min_distance(rec_ids, other.ids) > cfg.max_id_distance:
                    continue
                if not other.seq_data_coords:
                    continue
                mid = (min(other.seq_data_coords) + max(other.seq_data_coords)) // 2
                region_bin = mid // 100
                ov = len(rec.seq_data_coords & other.seq_data_coords)
                if ov / max(1, rec.data_size) < cfg.max_candidate_overlap:
                    good_neighbor_regions.add(region_bin)

            if len(good_neighbor_regions) < cfg.min_neighbor_exons:
                # Lost all good neighbors. Re-score with isolation penalty.
                score = rec.quality * 0.6
                if rec.data_size < 100:
                    score *= 0.5
                rec.quality = score


# ---------------------------------------------------------------------------
# Phase 0: Wall validation (Assumption 5)
# ---------------------------------------------------------------------------

def _validate_walls(wall_positions, strand_records, cfg, gene, fh):
    """Remove walls that don't represent real gene boundaries.

    A wall is valid only when it separates two independent gene copies
    (both substantial, both overlapping the same protein region).

    A wall should be removed when:
    - It sits next to noise (low quality or tiny contained fragments).
    - The fragments it separates are complementary (module + scaffold
      from the same gene).
    - The gap between the flanking fragments contains only noise.
    """
    if not wall_positions or not strand_records:
        return

    by_key = {}
    for r in strand_records:
        if r.genomic_start is not None:
            by_key.setdefault((r.parent, r.strand), []).append(r)

    large_threshold = cfg.median_ref_length * FragmentScorer._MIN_LARGE_FRAC

    for (parent, strand), recs in by_key.items():
        if parent not in wall_positions:
            continue
        if strand not in wall_positions[parent]:
            continue
        wp_list = wall_positions[parent][strand]
        if not wp_list:
            continue

        recs_sorted = sorted(recs, key=lambda r: r.genomic_start)
        to_remove = set()

        for wall_pos in wp_list:
            before_wall = None
            after_wall = None
            for r in recs_sorted:
                if r.genomic_start < wall_pos:
                    before_wall = r
                elif r.genomic_start > wall_pos and after_wall is None:
                    after_wall = r

            if not before_wall or not after_wall:
                continue

            gap_frags = [r for r in recs_sorted
                         if before_wall.genomic_start < r.genomic_start < after_wall.genomic_start]

            if gap_frags:
                # Noise gap: all low quality or collectively non-viable.
                gap_coords = set()
                for r in gap_frags:
                    gap_coords.update(r.seq_data_coords)
                gap_cov = len(gap_coords & cfg.ref_coords) / cfg.median_ref_length

                all_low = all(r.quality < cfg.min_seed_quality for r in gap_frags)
                all_tiny = all(r.data_size < large_threshold for r in gap_frags)
                non_viable = gap_cov < cfg.req_seq_coverage

                if all_low or (all_tiny and non_viable):
                    to_remove.add(wall_pos)
                    _log(fh, f"[{gene}] WALL_REMOVED pos={wall_pos} parent={parent} "
                         f"strand={strand} reason=noise_gap all_low={all_low} "
                         f"all_tiny={all_tiny} gap_cov={gap_cov:.3f}")
                continue

            # No gap fragments.  Decide based on structural relationship
            # between before_wall and after_wall.
            remove, reason = _should_remove_wall(
                before_wall, after_wall, cfg, large_threshold)
            if remove:
                to_remove.add(wall_pos)
                _log(fh, f"[{gene}] WALL_REMOVED pos={wall_pos} parent={parent} "
                     f"strand={strand} reason={reason}")

        if to_remove:
            wall_positions[parent][strand] = [w for w in wp_list if w not in to_remove]


def _should_remove_wall(before, after, cfg, large_threshold):
    """Decide whether a wall between two adjacent fragments is valid.

    Returns (should_remove: bool, reason: str).
    """
    ov = before.seq_data_coords & after.seq_data_coords
    smaller = min(before.data_size, after.data_size)
    larger = max(before.data_size, after.data_size)
    ov_frac = len(ov) / max(1, smaller)
    size_ratio = smaller / max(1, larger)

    # Case 1: One side is tiny and contained in the other — noise, not
    # a gene boundary.
    if size_ratio < 0.20 and ov_frac >= cfg.max_candidate_overlap:
        return True, f"contained_junk size_ratio={size_ratio:.3f}"

    # Case 2: Complementary protein regions (low overlap) — module +
    # scaffold from the same gene, wall splits them.
    if ov_frac < cfg.max_candidate_overlap:
        return True, f"complementary ov_frac={ov_frac:.3f}"

    # Case 3: Both large with high overlap — real gene copies.  Keep wall.
    if before.data_size >= large_threshold and after.data_size >= large_threshold:
        return False, ""

    # Case 4: One side is small, high overlap with the other — noise
    # fragment that happens to overlap the module region.
    if smaller < large_threshold and ov_frac >= cfg.max_candidate_overlap:
        return True, f"small_overlap size={smaller} ov_frac={ov_frac:.3f}"

    # Default: keep the wall.
    return False, ""


# ---------------------------------------------------------------------------
# Direction / coverage / gap checks (Assumption 2)
# ---------------------------------------------------------------------------

def determine_direction(start, end, current_start, current_end,
                        current_direction, force_overlap=0.5):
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
    if (current_direction == "bi" or this_direction == "bi"
            or this_direction == current_direction):
        return this_direction
    return None


def _check_coverage_fail(rec, cluster_coords, cluster_members, cfg):
    """Return True if rec fails overlap/new-contribution checks."""
    if not (cluster_coords and rec.seq_data_coords):
        return False

    new_cols = rec.seq_data_coords - cluster_coords
    overlap_cols = rec.seq_data_coords & cluster_coords
    new_frac = len(new_cols) / max(1, rec.data_size)
    new_cov = len(new_cols) / cfg.median_ref_length
    ov_vs_cand = len(overlap_cols) / max(1, rec.data_size)
    ov_vs_clus = len(overlap_cols) / max(1, len(cluster_coords))
    cand_ov = max(ov_vs_cand, ov_vs_clus)

    if cand_ov >= cfg.max_candidate_overlap:
        return True
    if new_frac < cfg.min_new_fraction and new_cov < cfg.min_new_coverage:
        return True

    if len(cluster_members) > 1:
        for member in cluster_members:
            m_ov = rec.seq_data_coords & member.seq_data_coords
            if not m_ov:
                continue
            if max(len(m_ov) / max(1, rec.data_size),
                   len(m_ov) / max(1, member.data_size)) >= cfg.max_candidate_overlap:
                return True
    return False


def _check_direction_and_gap(rec, anchor_rec, cluster_members,
                             current_direction, cfg):
    """Check alignment gap, containment, and directional coherence."""
    gap_overlap = get_overlap(rec.start, rec.end, anchor_rec.start,
                              anchor_rec.end, -(cfg.max_gap) + 1)

    if rec.start == anchor_rec.start and rec.end == anchor_rec.end:
        return current_direction

    if not gap_overlap:
        if rec.strand == "-" and len(cluster_members) > 1:
            for member in cluster_members[:-1]:
                if not get_overlap(rec.start, rec.end, member.start,
                                   member.end, -(cfg.max_gap) + 1):
                    continue
                d = determine_direction(rec.start, rec.end, member.start,
                                        member.end, current_direction)
                if d:
                    return d
        return None

    if rec.start >= anchor_rec.start and rec.end <= anchor_rec.end:
        if anchor_rec.data_size > 0:
            ratio = rec.data_size / anchor_rec.data_size
            if rec.seq_data_coords.issubset(anchor_rec.seq_data_coords) and ratio < cfg.fragment_ratio:
                return None

    if "_A" in rec.node or "_B" in rec.node:
        return current_direction

    d = determine_direction(rec.start, rec.end, anchor_rec.start,
                            anchor_rec.end, current_direction)
    if d:
        return d

    if rec.strand == "-" and len(cluster_members) > 1:
        for member in cluster_members[:-1]:
            if not get_overlap(rec.start, rec.end, member.start,
                               member.end, -(cfg.max_gap) + 1):
                continue
            d = determine_direction(rec.start, rec.end, member.start,
                                    member.end, current_direction)
            if d:
                return d
    return None


# ---------------------------------------------------------------------------
# Finalization
# ---------------------------------------------------------------------------

def _finalize_members(members, coords, ref_coords, median_ref_length,
                      req_seq_coverage, clusters_out, kicks_out,
                      csv_out, gene, cluster_label=None):
    if not members:
        return False

    if len(members) >= 2:
        total_pos = len(coords)
        ambiguous = 0
        if total_pos:
            for col in coords:
                residues = set()
                support = 0
                for rec in members:
                    if col < len(rec.seq):
                        aa = rec.seq[col]
                        if aa != "-":
                            residues.add(aa)
                            support += 1
                if support >= 2 and len(residues) > 1:
                    ambiguous += 1
            ambig_frac = ambiguous / total_pos
        else:
            ambig_frac = 0.0

        coverage = len(coords & ref_coords) / median_ref_length
        indices = set()
        for m in members:
            indices.update(m.ids)

        clusters_out.append(({m.node for m in members},
                             (min(indices), max(indices)), coverage))

        if csv_out is not None:
            label = cluster_label if cluster_label is not None else len(clusters_out) - 1
            nodes = sorted({m.header.split("|")[3].removeprefix("NODE_") for m in members})
            csv_out.append(f"{gene},{label},{len(members)},{coverage},"
                           f"{ambiguous},{ambig_frac},{'; '.join(nodes)}")
        return True

    only = members[0]
    coverage = len(only.seq_data_coords & ref_coords) / median_ref_length
    if coverage > req_seq_coverage:
        clusters_out.append(({only.node},
                             (min(only.ids), max(only.ids)), coverage))
        if csv_out is not None:
            label = cluster_label if cluster_label is not None else len(clusters_out) - 1
            n = only.header.split("|")[3].removeprefix("NODE_")
            csv_out.append(f"{gene},{label},1,{coverage},0,0.0,{n}")
        return True

    kicks_out.add(only.node)
    return False


# ---------------------------------------------------------------------------
# Phase 1: Greedy streaming cluster (Assumptions 1-4)
# ---------------------------------------------------------------------------

class ClusterState:
    def __init__(self, seed, cfg):
        self.members = [seed]
        self.indices = set(seed.ids)
        self.coords = set(seed.seq_data_coords)
        self.direction = "reverse" if seed.strand == "-" else "forward"
        self.deferred = []
        self.found_scaffold = False
        self.cfg = cfg
        self._events = []

    @property
    def last(self):
        return self.members[-1]

    @property
    def largest(self):
        return max(self.members, key=lambda m: m.data_size)

    @property
    def ref_coverage(self):
        return len(self.coords & self.cfg.ref_coords) / self.cfg.median_ref_length

    def log(self, msg):
        self._events.append(msg)

    def flush_log(self, gene, fh):
        for e in self._events:
            _log(fh, f"[{gene}] {e}")
        self._events.clear()

    def add(self, rec, direction):
        self.members.append(rec)
        self.indices.update(rec.ids)
        self.coords.update(rec.seq_data_coords)
        if direction != "bi":
            self.direction = direction

        if not self.found_scaffold:
            largest = self.largest
            join_ov = rec.seq_data_coords & largest.seq_data_coords
            if len(join_ov) / max(1, rec.data_size) < self.cfg.max_candidate_overlap:
                self.found_scaffold = True
                self.log(f"SCAFFOLD_FOUND rec={rec.node} vs={largest.node}")

    def defer(self, strand_i, rec):
        self.deferred.append((strand_i, rec))
        self.indices.update(rec.ids)

    def seed_swap(self, new_rec, strand_i):
        old = self.members[0]
        self.members = [new_rec]
        self.indices = set(new_rec.ids)
        self.coords = set(new_rec.seq_data_coords)
        self.deferred.append((strand_i, old))
        self.log(f"SEED_SWAP old={old.node} new={new_rec.node}")

    def finalize(self, clusters_out, kicks_out, csv_out, gene, label=None):
        return _finalize_members(
            self.members, self.coords, self.cfg.ref_coords,
            self.cfg.median_ref_length, self.cfg.req_seq_coverage,
            clusters_out, kicks_out, csv_out, gene, cluster_label=label)

    def try_add(self, rec, strand_i, forced_pairs, wall_positions):
        """Attempt to add rec. Returns: added / deferred / break / skip."""
        cfg = self.cfg
        current_rec = self.last

        # Wall.
        if wall_positions and current_rec.genomic_start is not None and rec.genomic_start is not None:
            wp = wall_positions.get(rec.parent, {}).get(rec.strand, [])
            if wp and _has_wall_between(wp, current_rec.genomic_start, rec.genomic_start):
                self.log(f"[{strand_i}] {rec.node} WALL_BREAK gpos={rec.genomic_start} last_gpos={current_rec.genomic_start}")
                return "break"

        # Forced pairs.
        forced = (
            (current_rec.header in forced_pairs and rec.header == forced_pairs[current_rec.header])
            or (rec.header in forced_pairs and current_rec.header == forced_pairs[rec.header])
        )
        if forced:
            self.add(rec, self.direction)
            self.log(f"[{strand_i}] {rec.node} FORCED_PAIR")
            return "added"

        if rec.strand != current_rec.strand:
            return "skip"

        if get_min_distance(self.indices, rec.ids) > cfg.max_id_distance:
            self.log(f"[{strand_i}] {rec.node} ID_DIST_FAIL aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
            return "skip"

        fail_cov = _check_coverage_fail(rec, self.coords, self.members, cfg)

        if not fail_cov:
            anchor_rec = current_rec
            passed_dir = _check_direction_and_gap(
                rec, anchor_rec, self.members, self.direction, cfg)
            if passed_dir is not None:
                self.add(rec, passed_dir)
                self.log(f"[{strand_i}] {rec.node} PASSED dir={passed_dir} size={len(self.members)} aln=({rec.start},{rec.end}) gpos={rec.genomic_start} data={rec.data_size}")
                return "added"
            else:
                self.log(f"[{strand_i}] {rec.node} DIR_FAIL aln=({rec.start},{rec.end}) vs anchor=({anchor_rec.start},{anchor_rec.end}) gpos={rec.genomic_start}")
                return "skip"

        return self._handle_coverage_fail(rec, strand_i)

    def _handle_coverage_fail(self, rec, strand_i):
        """Assumption 3: classify coverage-failed fragment."""
        cfg = self.cfg
        current_rec = self.last
        cluster_cov = self.ref_coverage

        if cluster_cov >= cfg.req_seq_coverage:
            # Cluster is viable. Is this an overlapping module?
            last_ov = rec.seq_data_coords & current_rec.seq_data_coords
            ov_vs_last = len(last_ov) / max(1, current_rec.data_size)

            if ov_vs_last >= cfg.max_candidate_overlap:
                # Overlaps the last member heavily. Alt-splice candidate.
                if self.found_scaffold:
                    # Check if it extends into scaffold territory.
                    excess = rec.seq_data_coords - current_rec.seq_data_coords
                    scaff = self.coords - current_rec.seq_data_coords - rec.seq_data_coords
                    frac = len(excess & scaff) / max(1, len(excess)) if excess else 0.0
                    if frac < cfg.max_candidate_overlap:
                        self.defer(strand_i, rec)
                        self.log(f"[{strand_i}] {rec.node} COV->MODULE_DEFER excess_scaff={frac:.3f} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                        return "deferred"
                    else:
                        self.log(f"[{strand_i}] {rec.node} COV->HARD_BREAK excess_scaff={frac:.3f} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                        return "break"
                else:
                    # No scaffolds yet. Defer optimistically.
                    self.defer(strand_i, rec)
                    self.log(f"[{strand_i}] {rec.node} COV->MODULE_DEFER no_scaffold aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                    return "deferred"
            else:
                # Doesn't overlap last member much. But is it a tiny
                # fragment contained within the cluster's alignment
                # range?  If so, skip rather than break -- it's not
                # a gene boundary, just a small fragment that adds
                # nothing new.
                rec_in_cluster = len(rec.seq_data_coords & self.coords)
                if rec_in_cluster / max(1, rec.data_size) >= cfg.max_candidate_overlap:
                    self.log(f"[{strand_i}] {rec.node} COV->CONTAINED_SKIP ov_last={ov_vs_last:.3f} contained={rec_in_cluster}/{rec.data_size} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                    return "skip"
                self.log(f"[{strand_i}] {rec.node} COV->HARD_BREAK ov_last={ov_vs_last:.3f} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                return "break"
        else:
            # Cluster not yet viable.
            # Seed swap: if this record subsumes the current seed, swap.
            if (len(self.members) == 1 and self.coords
                    and rec.data_size > len(self.coords)):
                cluster_in_rec = len(self.coords & rec.seq_data_coords)
                if cluster_in_rec / len(self.coords) >= 0.90:
                    self.seed_swap(rec, strand_i)
                    return "deferred"

            # Low quality against low coverage: skip, don't defer.
            if rec.quality < cfg.min_seed_quality:
                self.log(f"[{strand_i}] {rec.node} COV+LOW_Q={rec.quality:.2f} SKIP")
                return "skip"

            self.defer(strand_i, rec)
            self.log(f"[{strand_i}] {rec.node} DEFERRED cov={cluster_cov:.3f} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
            return "deferred"


# ---------------------------------------------------------------------------
# Phase 2: Replay (Assumption 6)
# ---------------------------------------------------------------------------

class ReplayState:
    def __init__(self, seed, cfg, primary_module_coords=None,
                 known_records=None):
        self.members = [seed]
        self.indices = set(seed.ids)
        self.coords = set(seed.seq_data_coords)
        self.cfg = cfg
        self.primary_module_coords = primary_module_coords or set()
        self.known_records = known_records or set()
        self._events = []

        if self.primary_module_coords:
            ov = seed.seq_data_coords & self.primary_module_coords
            self.seed_is_module = (
                len(ov) / max(1, seed.data_size) >= cfg.max_candidate_overlap)
        else:
            self.seed_is_module = True

    def log(self, msg):
        self._events.append(msg)

    def flush_log(self, gene, fh):
        for e in self._events:
            _log(fh, f"[{gene}] REPLAY {e}")
        self._events.clear()

    def _is_module_exon(self, rec):
        if not self.primary_module_coords:
            return True
        in_mod = rec.seq_data_coords & self.primary_module_coords
        return len(in_mod) / max(1, rec.data_size) >= self.cfg.max_candidate_overlap

    def finalize(self, clusters_out, kicks_out, csv_out, gene, label=None):
        return _finalize_members(
            self.members, self.coords, self.cfg.ref_coords,
            self.cfg.median_ref_length, self.cfg.req_seq_coverage,
            clusters_out, kicks_out, csv_out, gene, cluster_label=label)

    def scan_pass(self, scan_records, pass_direction, seed,
                  forced_pairs, wall_positions):
        """Scan one direction from the seed, collecting scaffold exons."""
        cfg = self.cfg
        direction = pass_direction
        pass_found_scaffold = False

        for rec in scan_records:
            if rec is seed:
                continue

            last = self.members[-1]

            # Wall.
            if (wall_positions and last.genomic_start is not None
                    and rec.genomic_start is not None):
                wp = wall_positions.get(rec.parent, {}).get(rec.strand, [])
                if wp and _has_wall_between(wp, last.genomic_start, rec.genomic_start):
                    self.log(f"{seed.node}-> {rec.node} WALL_BREAK")
                    break

            # Anchor: use the member with the widest alignment span.
            # This prevents a tiny added fragment from stranding the
            # anchor far from the seed's module range.
            anchor_rec = max(self.members, key=lambda m: m.end - m.start)
            forced = (
                (anchor_rec.header in forced_pairs and rec.header == forced_pairs[anchor_rec.header])
                or (rec.header in forced_pairs and anchor_rec.header == forced_pairs[rec.header])
            )

            passed = False
            passed_dir = None
            fail_cov = False

            if rec.strand == last.strand and not forced:
                fail_cov = _check_coverage_fail(rec, self.coords, self.members, cfg)

                if not fail_cov:
                    passed_dir = _check_direction_and_gap(
                        rec, anchor_rec, self.members, direction, cfg)
                    if passed_dir is not None:
                        passed = True
                    else:
                        self.log(f"{seed.node}-> {rec.node} DIR_FAIL aln=({rec.start},{rec.end}) anchor=({anchor_rec.start},{anchor_rec.end})")
                        if pass_found_scaffold:
                            self.log(f"{seed.node}-> SCAFFOLD+DIR_FAIL BREAK")
                            break
                else:
                    # Coverage fail during replay.
                    if pass_found_scaffold:
                        self.log(f"{seed.node}-> {rec.node} COV+SCAFFOLD BREAK aln=({rec.start},{rec.end})")
                        break

                    is_known = id(rec) in self.known_records
                    if not is_known:
                        ov_vs_rec = len(rec.seq_data_coords & self.coords) / max(1, rec.data_size)
                        if ov_vs_rec < cfg.max_candidate_overlap:
                            # Foreign record. Does it bring new protein columns?
                            new_to_cluster = rec.seq_data_coords - self.coords
                            if not new_to_cluster:
                                self.log(f"{seed.node}-> {rec.node} COV FOREIGN SKIP (no new cols) aln=({rec.start},{rec.end})")
                            else:
                                self.log(f"{seed.node}-> {rec.node} COV FOREIGN BREAK aln=({rec.start},{rec.end}) new_cols={len(new_to_cluster)}")
                                break

                    self.log(f"{seed.node}-> {rec.node} COV SKIP aln=({rec.start},{rec.end}) data={rec.data_size} gpos={rec.genomic_start} known={is_known}")

            if forced:
                passed = True
                passed_dir = direction

            if passed:
                self.members.append(rec)
                self.indices.update(rec.ids)
                self.coords.update(rec.seq_data_coords)
                if passed_dir != "bi":
                    direction = passed_dir

                is_module = self._is_module_exon(rec)
                if not is_module:
                    if not pass_found_scaffold:
                        pass_found_scaffold = True
                self.log(f"{seed.node}-> {rec.node} ADDED scaffold={pass_found_scaffold} is_module={is_module} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")

            elif pass_found_scaffold and not fail_cov:
                self.log(f"{seed.node}-> {rec.node} SCAFFOLD+NO_CHAIN BREAK")
                break


# ---------------------------------------------------------------------------
# Phase 2 driver
# ---------------------------------------------------------------------------

def _replay_deferred(deferred, strand_ids, parent_cluster_index, cfg,
                     gene, clusters_out, kicks_out, csv_out,
                     forced_pairs, wall_positions, fh=None,
                     primary_module_coords=None, known_records=None):
    sub_i = 1
    for def_strand_i, def_rec in deferred:
        replay = ReplayState(def_rec, cfg,
                             primary_module_coords=primary_module_coords,
                             known_records=known_records)

        if def_rec.strand == "-":
            passes = [
                (list(reversed(strand_ids[:def_strand_i])), "forward"),
                (strand_ids[def_strand_i + 1:], "reverse"),
            ]
        else:
            passes = [
                (list(reversed(strand_ids[:def_strand_i])), "reverse"),
                (strand_ids[def_strand_i + 1:], "forward"),
            ]

        for scan_recs, direction in passes:
            replay.scan_pass(scan_recs, direction, def_rec,
                             forced_pairs, wall_positions)

        label = None
        if parent_cluster_index is not None:
            label = f"{parent_cluster_index}_{sub_i}"

        if replay.finalize(clusters_out, kicks_out, csv_out, gene, label=label):
            if parent_cluster_index is not None:
                sub_i += 1

        replay.flush_log(gene, fh)


# ---------------------------------------------------------------------------
# Phase 1 -> Phase 2 bridge
# ---------------------------------------------------------------------------

def _finalize_and_replay(cluster, strand_ids, cfg, gene, clusters_out,
                         kicks_out, csv_out, forced_pairs, wall_positions, fh=None):
    parent_idx = len(clusters_out)
    accepted = cluster.finalize(clusters_out, kicks_out, csv_out, gene)
    parent_cluster_index = parent_idx if accepted else None

    if cluster.deferred:
        all_recs = list(cluster.members) + [r for _, r in cluster.deferred]
        largest = max(all_recs, key=lambda r: r.data_size)
        primary_module_coords = set(largest.seq_data_coords)
        known = {id(r) for r in all_recs}

        _replay_deferred(
            cluster.deferred, strand_ids, parent_cluster_index, cfg,
            gene, clusters_out, kicks_out, csv_out,
            forced_pairs, wall_positions, fh=fh,
            primary_module_coords=primary_module_coords,
            known_records=known)

    cluster.flush_log(gene, fh)


# ---------------------------------------------------------------------------
# Deduplication
# ---------------------------------------------------------------------------

def _deduplicate(clusters, csv_out):
    if len(clusters) <= 1:
        return
    keep = set(range(len(clusters)))
    node_sets = [c[0] for c in clusters]
    for i in range(len(clusters)):
        if i not in keep:
            continue
        for j in range(len(clusters)):
            if j == i or j not in keep:
                continue
            if node_sets[j] <= node_sets[i]:
                keep.discard(j)
    if len(keep) < len(clusters):
        clusters[:] = [clusters[i] for i in sorted(keep)]
        if csv_out is not None:
            csv_out[:] = [csv_out[i] for i in sorted(keep) if i < len(csv_out)]


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def cluster_ids(
    gene, ids, max_id_distance, max_gap, ref_coords, median_ref_length,
    output_csv=False, req_seq_coverage=0.5, forced_pairs=None,
    max_candidate_overlap=0.70, min_new_fraction=0.20, min_new_coverage=0.03,
    fragment_ratio=0.90, wall_positions=None, debug_gene=None,
):
    forced_pairs = forced_pairs or {}
    fh = _open_log(gene)

    cfg = ClusterConfig.from_kwargs(
        max_id_distance=max_id_distance, max_gap=max_gap,
        ref_coords=ref_coords, median_ref_length=median_ref_length,
        req_seq_coverage=req_seq_coverage,
        max_candidate_overlap=max_candidate_overlap,
        min_new_fraction=min_new_fraction,
        min_new_coverage=min_new_coverage,
        fragment_ratio=fragment_ratio)

    clusters = []
    kicks = set()
    csv_data = [] if output_csv else None

    negative_ids = sorted(
        [x for x in ids if x.strand == "-"],
        key=lambda x: (x.parent or "", x.genomic_start if x.genomic_start is not None else x.start))
    positive_ids = sorted(
        [x for x in ids if x.strand == "+"],
        key=lambda x: (x.parent or "", x.genomic_start if x.genomic_start is not None else x.start))

    for strand_ids in (negative_ids, positive_ids):
        if not strand_ids:
            continue

        # Phase 0: score and validate walls.
        FragmentScorer(strand_ids, cfg)
        if wall_positions:
            _validate_walls(wall_positions, strand_ids, cfg, gene, fh)

        _log(fh, f"[{gene}] strand={strand_ids[0].strand} records={len(strand_ids)}")
        for si, r in enumerate(strand_ids):
            _log(fh, f"  [{si}] node={r.node} gpos={r.genomic_start} aln=({r.start},{r.end}) data={r.data_size} dens={r.density:.2f} q={r.quality:.2f} parent={r.parent}")

        # Phase 1: greedy chain.
        cluster = None

        for strand_i, rec in enumerate(strand_ids):
            if cluster is None:
                if rec.quality < cfg.min_seed_quality:
                    _log(fh, f"[{gene}] SKIP_SEED [{strand_i}] {rec.node} q={rec.quality:.2f}")
                    kicks.add(rec.node)
                    continue
                cluster = ClusterState(rec, cfg)
                _log(fh, f"[{gene}] SEED [{strand_i}] {rec.node} q={rec.quality:.2f} aln=({rec.start},{rec.end}) gpos={rec.genomic_start}")
                continue

            result = cluster.try_add(rec, strand_i, forced_pairs, wall_positions)

            if result == "break":
                _finalize_and_replay(
                    cluster, strand_ids, cfg, gene, clusters, kicks,
                    csv_data, forced_pairs, wall_positions, fh=fh)
                if rec.quality < cfg.min_seed_quality:
                    _log(fh, f"[{gene}] SKIP_SEED [{strand_i}] {rec.node} q={rec.quality:.2f}")
                    kicks.add(rec.node)
                    cluster = None
                else:
                    cluster = ClusterState(rec, cfg)
            elif result == "skip":
                # Record doesn't fit this cluster but isn't a gene
                # boundary. Continue scanning with the same cluster.
                pass

        if cluster is not None:
            _finalize_and_replay(
                cluster, strand_ids, cfg, gene, clusters, kicks,
                csv_data, forced_pairs, wall_positions, fh=fh)

    _deduplicate(clusters, csv_data)

    _log(fh, f"[{gene}] FINAL clusters={len(clusters)} kicks={len(kicks)}")

    if fh is not None:
        fh.close()

    if output_csv:
        return clusters, kicks, csv_data
    return clusters, kicks, None
