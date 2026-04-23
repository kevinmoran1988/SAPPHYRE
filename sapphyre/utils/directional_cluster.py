import os
from collections import defaultdict
from functools import cached_property
import bisect

from sapphyre_tools import get_overlap


# ---- Debug logging for MXE clustering ----
# Messages are buffered in memory per-process so that concurrent workers
# don't interleave their output in a shared log file.  Callers drain the
# buffer with ``take_cluster_debug_log`` at a natural boundary (e.g. after
# a per-gene ``cluster_gene`` call) and emit the grouped lines in one go.
_log_buffer = []
_log_enabled = False


def _dbg(msg, *args):
    if _log_enabled:
        if args:
            msg = msg % args
        _log_buffer.append(msg)


def enable_cluster_debug(log_path=None):
    """Enable in-memory cluster debug logging for this process.

    The ``log_path`` argument is accepted for backwards compatibility but
    is unused: messages are now buffered in memory and written out by the
    caller once concurrent work has joined.
    """
    global _log_enabled
    _log_enabled = True


def disable_cluster_debug():
    """Disable cluster debug logging and drop any buffered messages."""
    global _log_enabled
    _log_enabled = False
    _log_buffer.clear()


def take_cluster_debug_log():
    """Return the buffered cluster debug lines and clear the buffer."""
    lines = list(_log_buffer)
    _log_buffer.clear()
    return lines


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

    def get_first_id(self):
        """Return the smallest integer node ID."""
        return min(self.ids)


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


_MIN_CASSETTE_OVERLAP = 0.80
_MIN_INTRON_BP = 15


def _is_cassette_of_any(rec, cluster_members, median_ref_length=None,
                         ref_coords=None):
    """Return True if rec is a cassette exon of any member in cluster_members.

    A cassette pair shares >= 80% of MSA columns (against the smaller),
    sits at a distinct genomic position (>= intron length apart), same
    contig/strand, both sub-gene sized (< 40% of reference).

    ``ref_coords``: reference MSA columns, used by the containment
    fallback's upstream gate when cluster content hasn't reached the
    N-terminal side yet.
    """
    node_name = rec.header.split("|")[3].removeprefix("NODE_")
    if rec.genomic_start is None:
        _dbg("  _is_cassette_of_any(%s): no genomic_start -> False", node_name)
        return False

    len_r = len(rec.seq_data_coords)
    # Cassette exons are exchangeable sub-gene pieces, not full modules.
    if median_ref_length is not None and len_r >= median_ref_length * 0.40:
        _dbg("  _is_cassette_of_any(%s): len_r=%d >= %.0f (0.40*median) -> False",
             node_name, len_r, median_ref_length * 0.40)
        return False

    for member in cluster_members:
        m_name = member.header.split("|")[3].removeprefix("NODE_")
        if member.genomic_start is None:
            _dbg("    _ioca(%s) vs %s: no member gstart -> skip",
                 node_name, m_name)
            continue
        if member.parent != rec.parent:
            _dbg("    _ioca(%s) vs %s: parent mismatch -> skip",
                 node_name, m_name)
            continue
        if member.strand != rec.strand:
            _dbg("    _ioca(%s) vs %s: strand mismatch -> skip",
                 node_name, m_name)
            continue
        if abs(member.genomic_start - rec.genomic_start) < _MIN_INTRON_BP:
            _dbg("    _ioca(%s) vs %s: gpos too close (dist=%d) -> skip",
                 node_name, m_name,
                 abs(member.genomic_start - rec.genomic_start))
            continue

        len_m = len(member.seq_data_coords)
        if len_r == 0 or len_m == 0:
            _dbg("    _ioca(%s) vs %s: empty coords (len_r=%d, len_m=%d) -> skip",
                 node_name, m_name, len_r, len_m)
            continue
        size_ratio = min(len_r, len_m) / max(len_r, len_m)
        if size_ratio < 0.75:
            # Containment fallback for truncated cassettes (0.50-0.75).
            # Upstream gate blocks AFEs: requires cluster or ref_coords
            # content below cand_min.
            ov = len(rec.seq_data_coords & member.seq_data_coords)
            ov_over_cand = (ov / len_r) if len_r > 0 else 0.0
            ov_over_member = (ov / len_m) if len_m > 0 else 0.0
            if len_r > 0 and (ov_over_cand >= _MIN_CASSETTE_OVERLAP
                              or ov_over_member >= _MIN_CASSETTE_OVERLAP):
                # Partner must also be sub-gene sized.
                if median_ref_length is not None and len_m >= median_ref_length * 0.40:
                    _dbg("    _ioca(%s) vs %s: containment, but member "
                         "len_m=%d >= 0.40*median=%.0f -> skip",
                         node_name, m_name, len_m, median_ref_length * 0.40)
                    continue
                cand_min = min(rec.seq_data_coords)
                has_upstream_in_cluster = any(
                    m.seq_data_coords and max(m.seq_data_coords) < cand_min
                    for m in cluster_members
                )
                has_upstream_in_ref = bool(
                    ref_coords and any(c < cand_min for c in ref_coords)
                )
                if has_upstream_in_cluster or has_upstream_in_ref:
                    upstream_src = (
                        "cluster" if has_upstream_in_cluster else "ref"
                    )
                    _dbg("  _is_cassette_of_any(%s): CONTAINMENT match with "
                         "%s (ov/cand=%.3f, ov/member=%.3f, "
                         "size_ratio=%.3f, upstream=%s) -> True",
                         node_name, m_name, ov_over_cand,
                         ov_over_member, size_ratio, upstream_src)
                    return True
                else:
                    _dbg("    _ioca(%s) vs %s: containment upstream gate "
                         "fail (ov/cand=%.3f, ov/member=%.3f, "
                         "size_ratio=%.3f, cand_min=%d) -> skip",
                         node_name, m_name, ov_over_cand,
                         ov_over_member, size_ratio, cand_min)
            else:
                _dbg("    _ioca(%s) vs %s: containment ov below threshold "
                     "(size_ratio=%.3f, ov/cand=%.3f, ov/member=%.3f "
                     "< %.3f) -> skip",
                     node_name, m_name, size_ratio, ov_over_cand,
                     ov_over_member, _MIN_CASSETTE_OVERLAP)
            continue
        # The partner must also be sub-gene sized.
        if median_ref_length is not None and len_m >= median_ref_length * 0.40:
            _dbg("    _ioca(%s) vs %s: strict, but member len_m=%d >= "
                 "0.40*median=%.0f -> skip",
                 node_name, m_name, len_m, median_ref_length * 0.40)
            continue

        ov = len(rec.seq_data_coords & member.seq_data_coords)
        smaller = min(len_r, len_m)
        ov_over_smaller = (ov / smaller) if smaller > 0 else 0.0
        if ov_over_smaller >= _MIN_CASSETTE_OVERLAP:
            _dbg("  _is_cassette_of_any(%s): MATCH with %s (ov/smaller=%.3f) -> True",
                 node_name, m_name, ov_over_smaller)
            return True
        else:
            _dbg("    _ioca(%s) vs %s: strict ov below threshold "
                 "(size_ratio=%.3f, ov/smaller=%.3f < %.3f) -> skip",
                 node_name, m_name, size_ratio, ov_over_smaller,
                 _MIN_CASSETTE_OVERLAP)

    _dbg("  _is_cassette_of_any(%s): no match found among %d members -> False",
         node_name, len(cluster_members))
    return False


def _find_cassette_groups(cluster_members, median_ref_length=None,
                           ref_coords=None):
    """Find connected components of cassette exons within a cluster.

    Returns list of groups (each a list of ClusterRec). Empty if none.
    ``ref_coords``: see ``_is_cassette_of_any``.
    """
    recs_with_gpos = [r for r in cluster_members if r.genomic_start is not None]
    _dbg("  _find_cassette_groups: %d members with gpos (of %d total)",
         len(recs_with_gpos), len(cluster_members))
    if len(recs_with_gpos) < 2:
        _dbg("  _find_cassette_groups: <2 members with gpos -> []")
        return []

    partners = defaultdict(set)
    for i in range(len(recs_with_gpos)):
        r_i = recs_with_gpos[i]
        ni = r_i.header.split("|")[3].removeprefix("NODE_")
        for j in range(i + 1, len(recs_with_gpos)):
            r_j = recs_with_gpos[j]
            nj = r_j.header.split("|")[3].removeprefix("NODE_")
            if r_i.parent != r_j.parent:
                _dbg("    pair %s vs %s: parent mismatch (%s vs %s) -> skip",
                     ni, nj, r_i.parent, r_j.parent)
                continue
            if r_i.strand != r_j.strand:
                _dbg("    pair %s vs %s: strand mismatch (%s vs %s) -> skip",
                     ni, nj, r_i.strand, r_j.strand)
                continue
            if abs(r_i.genomic_start - r_j.genomic_start) < _MIN_INTRON_BP:
                _dbg("    pair %s vs %s: gpos too close (dist=%d < %d) -> skip",
                     ni, nj, abs(r_i.genomic_start - r_j.genomic_start),
                     _MIN_INTRON_BP)
                continue
            len_i = len(r_i.seq_data_coords)
            len_j = len(r_j.seq_data_coords)
            if len_i == 0 or len_j == 0:
                _dbg("    pair %s vs %s: empty coords (len_i=%d, len_j=%d) -> skip",
                     ni, nj, len_i, len_j)
                continue
            # Both must be sub-gene sized.
            if median_ref_length is not None:
                if len_i >= median_ref_length * 0.40 or len_j >= median_ref_length * 0.40:
                    _dbg("    pair %s vs %s: exceeds sub-gene cap "
                         "(len_i=%d, len_j=%d vs 0.40*median=%.0f) -> skip",
                         ni, nj, len_i, len_j, median_ref_length * 0.40)
                    continue
            # Cassette exons must be similar in size. A pseudogenic
            # fragment below this threshold will be caught by the
            # speedbump logic in cluster_ids instead.
            size_ratio = min(len_i, len_j) / max(len_i, len_j)
            if size_ratio < 0.75:
                # Containment fallback (0.50-0.75 size ratio).
                # Upstream gate blocks AFEs; accepts cluster or ref
                # evidence.
                if size_ratio < 0.50:
                    _dbg("    pair %s vs %s: size_ratio=%.3f < 0.50 -> skip",
                         ni, nj, size_ratio)
                    continue
                ov = len(r_i.seq_data_coords & r_j.seq_data_coords)
                smaller_rec = r_i if len_i <= len_j else r_j
                len_smaller = min(len_i, len_j)
                ov_over_smaller = (ov / len_smaller) if len_smaller > 0 else 0.0
                if len_smaller > 0 and ov_over_smaller >= _MIN_CASSETTE_OVERLAP:
                    cand_min = min(smaller_rec.seq_data_coords)
                    has_upstream_in_cluster = any(
                        m.seq_data_coords and max(m.seq_data_coords) < cand_min
                        for m in cluster_members
                    )
                    has_upstream_in_ref = bool(
                        ref_coords and any(c < cand_min for c in ref_coords)
                    )
                    if has_upstream_in_cluster or has_upstream_in_ref:
                        upstream_src = (
                            "cluster" if has_upstream_in_cluster else "ref"
                        )
                        _dbg("    pair %s vs %s: CONTAINMENT match "
                             "(size_ratio=%.3f, ov/smaller=%.3f, upstream=%s) "
                             "-> partners",
                             ni, nj, size_ratio, ov_over_smaller, upstream_src)
                        partners[r_i.node].add(r_j.node)
                        partners[r_j.node].add(r_i.node)
                    else:
                        _dbg("    pair %s vs %s: containment upstream gate "
                             "fail (size_ratio=%.3f, ov/smaller=%.3f, "
                             "cand_min=%d, no cluster or ref cols below) "
                             "-> skip",
                             ni, nj, size_ratio, ov_over_smaller, cand_min)
                else:
                    _dbg("    pair %s vs %s: containment ov below threshold "
                         "(size_ratio=%.3f, ov/smaller=%.3f < %.3f) -> skip",
                         ni, nj, size_ratio, ov_over_smaller,
                         _MIN_CASSETTE_OVERLAP)
                continue
            ov = len(r_i.seq_data_coords & r_j.seq_data_coords)
            smaller = min(len_i, len_j)
            ov_over_smaller = (ov / smaller) if smaller > 0 else 0.0
            if ov_over_smaller >= _MIN_CASSETTE_OVERLAP:
                _dbg("    pair %s vs %s: STRICT match "
                     "(size_ratio=%.3f, ov/smaller=%.3f) -> partners",
                     ni, nj, size_ratio, ov_over_smaller)
                partners[r_i.node].add(r_j.node)
                partners[r_j.node].add(r_i.node)
            else:
                _dbg("    pair %s vs %s: strict ov below threshold "
                     "(size_ratio=%.3f, ov/smaller=%.3f < %.3f) -> skip",
                     ni, nj, size_ratio, ov_over_smaller, _MIN_CASSETTE_OVERLAP)

    if not partners:
        _dbg("  _find_cassette_groups: no partners found -> []")
        return []

    node_to_rec = {r.node: r for r in recs_with_gpos}
    visited = set()
    groups = []
    # Sort seeds and neighbors for deterministic component ordering:
    # partners values are sets (hash-randomized iteration), which would
    # otherwise make component member order vary across runs.
    for seed in sorted(partners):
        if seed in visited:
            continue
        queue = [seed]
        visited.add(seed)
        component = []
        while queue:
            cur = queue.pop()
            component.append(node_to_rec[cur])
            for nb in sorted(partners[cur]):
                if nb not in visited:
                    visited.add(nb)
                    queue.append(nb)
        comp_names = sorted(
            r.node.replace("NODE_", "") for r in component
        )
        if len(component) >= 2:
            _dbg("  _find_cassette_groups: component accepted (%d members): %s",
                 len(component), "; ".join(comp_names))
            groups.append(component)
        else:
            _dbg("  _find_cassette_groups: singleton component dropped: %s",
                 "; ".join(comp_names))

    _dbg("  _find_cassette_groups: returning %d groups", len(groups))
    return groups


def _classify_cassette_groups(cassette_groups, shared_recs):
    """Classify cassette groups as terminal (N/C) or internal.

    A cassette group is terminal if no constitutive (shared) exon has
    data columns beyond the group's MSA range in the relevant direction:
      - N-terminal: no shared exon has columns *before* the group's
        earliest column.
      - C-terminal: no shared exon has columns *after* the group's
        latest column.
    Everything else is internal.

    Terminal groups have all their members folded into the shared set
    (they appear in every isoform row).  Internal groups are expanded
    one-variant-per-row.

    Args:
        cassette_groups: List of groups from ``_find_cassette_groups``.
            Each group is a list of ClusterRec objects.
        shared_recs: List of ClusterRec objects that are NOT in any
            cassette group (the constitutive exons).

    Returns:
        (terminal_groups, internal_groups) where each is a list of
        groups (same structure as the input).
    """
    if not shared_recs:
        # No constitutive context to judge against; treat all as internal.
        return [], list(cassette_groups)

    # Compute the overall shared MSA range.
    shared_min = None
    shared_max = None
    for rec in shared_recs:
        if not rec.seq_data_coords:
            continue
        rmin = min(rec.seq_data_coords)
        rmax = max(rec.seq_data_coords)
        if shared_min is None or rmin < shared_min:
            shared_min = rmin
        if shared_max is None or rmax > shared_max:
            shared_max = rmax

    if shared_min is None:
        return [], list(cassette_groups)

    terminal = []
    internal = []
    for grp in cassette_groups:
        # Compute group MSA range.
        grp_min = None
        grp_max = None
        for rec in grp:
            if not rec.seq_data_coords:
                continue
            rmin = min(rec.seq_data_coords)
            rmax = max(rec.seq_data_coords)
            if grp_min is None or rmin < grp_min:
                grp_min = rmin
            if grp_max is None or rmax > grp_max:
                grp_max = rmax

        if grp_min is None:
            internal.append(grp)
            continue

        is_n_terminal = grp_min <= shared_min
        is_c_terminal = grp_max >= shared_max
        if is_n_terminal or is_c_terminal:
            label = "N-terminal" if is_n_terminal else "C-terminal"
            terminal.append((grp, label))
        else:
            internal.append(grp)

    return terminal, internal


def _is_mxe_speedbump(rec, current_cluster, cluster_coords, median_ref_length,
                      current_direction):
    """Return True if rec is a small pseudogenic MXE remnant that should be
    stepped over rather than breaking the cluster.

    A speedbump is a degraded fragment that:
      - is sub-gene sized
      - contributes no (or almost no) new MSA columns to the cluster
      - does NOT maintain directional progression across the gene model
        relative to any existing cluster member
      - sits at a distinct genomic locus on the same contig/strand as
        at least one cluster member
      - is smaller than the median size of cluster members that
        overlap it in MSA space (i.e., it's degraded relative to its
        neighbors)

    When detected, the caller should ``continue`` (skip the candidate)
    instead of breaking the cluster.
    """
    if rec.genomic_start is None:
        return False

    len_r = len(rec.seq_data_coords)
    if len_r == 0:
        return True  # empty fragment, always skip

    # Must be sub-gene sized.
    if median_ref_length is not None and len_r >= median_ref_length * 0.40:
        return False

    # Must contribute almost nothing new to the cluster.
    new_cols = rec.seq_data_coords - cluster_coords
    if len(new_cols) > max(3, len_r * 0.10):
        return False

    # If the candidate maintains directional progression relative to
    # any cluster member, it is advancing across the gene model and
    # is not a degraded remnant.  This prevents legitimate exons from
    # being swallowed when a large multi-exon contig in the cluster
    # happens to cover the same MSA columns.
    for member in current_cluster:
        d = determine_direction(
            rec.start, rec.end,
            member.start, member.end,
            current_direction,
        )
        if d is not None:
            return False

    # Find cluster members that overlap this candidate in MSA space.
    overlapping_sizes = []
    has_genomic_neighbor = False
    for member in current_cluster:
        ov = len(rec.seq_data_coords & member.seq_data_coords)
        if ov == 0:
            continue
        overlapping_sizes.append(len(member.seq_data_coords))
        # Check if at least one overlapping member is on the same
        # contig/strand at a distinct genomic locus.
        if (member.genomic_start is not None
                and member.parent == rec.parent
                and member.strand == rec.strand
                and abs(member.genomic_start - rec.genomic_start) >= _MIN_INTRON_BP):
            has_genomic_neighbor = True

    if not has_genomic_neighbor:
        return False

    if not overlapping_sizes:
        return False

    # Must be smaller than the cassette recognition threshold relative
    # to its neighbors. Anything at or above 0.75 of the median neighbor
    # would be recognised as a functional cassette member by
    # _is_cassette_of_any; anything below is a degraded remnant.
    overlapping_sizes.sort()
    median_neighbor = overlapping_sizes[len(overlapping_sizes) // 2]
    if len_r >= median_neighbor * 0.75:
        return False

    return True


def finalize_cluster(
    cluster_index,
    current_cluster,
    current_indices,
    ref_coords,
    clusters,
    kicks,
    req_seq_coverage,
    median_ref_length,
    gene,
    csv_list,
    cluster_coords=None,
    cassette_group_data=None,
):
    """Finalize current cluster, computing coverage and pseudogene status."""
    all_node_names = sorted({r.header.split("|")[3].removeprefix("NODE_") for r in current_cluster})
    _dbg("finalize_cluster(index=%d, members=%d): %s",
         cluster_index, len(current_cluster), "; ".join(all_node_names))
    if len(current_cluster) >= 2:
        _dbg("  finalize_cluster entry: %d members (append order): %s",
             len(current_cluster),
             "; ".join(
                 "%s[MSA %d-%d, %d cols, gstart=%s]" % (
                     m.header.split("|")[3].removeprefix("NODE_"),
                     m.start, m.end, len(m.seq_data_coords),
                     m.genomic_start,
                 )
                 for m in current_cluster
             ))
        # ---- Pre-eviction cassette detection ----
        # Detect cassette exon groups BEFORE eviction. Eviction removes
        # cassette variants from the cluster (they look like pseudogenic
        # subsets of each other), which is correct for the resolve loop
        # but wrong for the CSV: the isoform rows must list all variants.
        # We save the groups here and use them for CSV emission below.
        pre_cassette_groups = _find_cassette_groups(
            current_cluster, median_ref_length, ref_coords,
        )
        if pre_cassette_groups:
            _dbg("  pre-eviction cassette groups: %d", len(pre_cassette_groups))
            for gi, grp in enumerate(pre_cassette_groups):
                grp_names = [r.header.split("|")[3].removeprefix("NODE_") for r in grp]
                _dbg("    group %d: %s", gi, "; ".join(sorted(grp_names)))
        # Record cassette groups for downstream consumers (genome_resolve).
        # Each entry maps the post-eviction cluster node-set to its
        # pre-eviction cassette groups (lists of node names).
        if cassette_group_data is not None and pre_cassette_groups:
            # Deferred: cluster node-set appended after eviction (see below).
            _pending_cassette_entry = [
                [r.header.split("|")[3] for r in grp] for grp in pre_cassette_groups
            ]
        else:
            _pending_cassette_entry = None
        # ---- end pre-eviction cassette detection ----

        # ---- Subset fragment eviction ----
        # After all members are known, evict tiny fragments whose MSA
        # columns are a near-perfect subset of a larger member on the
        # same parent/strand. These are pseudogenic echoes (e.g. from
        # local duplications) that could not be detected during the
        # forward pass because the larger member had not yet arrived.
        #
        # IMPORTANT: Members that belong to the same pre-eviction
        # cassette group are protected. Cassette exons overlap almost
        # perfectly in MSA column space by definition, so they would
        # otherwise be mis-evicted as pseudogenic subsets of each other.
        cassette_protected = set()  # frozenset pairs of node names
        if pre_cassette_groups:
            for grp in pre_cassette_groups:
                cassette_protected.add(frozenset(r.header.split("|")[3] for r in grp))

        evict = set()
        sub_threshold = 0.80  # fraction of columns that must overlap
        for i, rec_a in enumerate(current_cluster):
            len_a = len(rec_a.seq_data_coords)
            if len_a == 0:
                continue
            for j, rec_b in enumerate(current_cluster):
                if i == j:
                    continue
                len_b = len(rec_b.seq_data_coords)
                if len_b == 0:
                    continue
                # Only check smaller against larger.
                if len_a >= len_b:
                    continue
                # Smaller must be sub-gene sized.
                if median_ref_length is not None and len_a >= median_ref_length * 0.40:
                    continue
                # Must be on the same parent/strand at a distinct locus.
                if rec_a.parent is None or rec_b.parent is None:
                    continue
                if rec_a.parent != rec_b.parent or rec_a.strand != rec_b.strand:
                    continue
                if rec_a.genomic_start is None or rec_b.genomic_start is None:
                    continue
                if abs(rec_a.genomic_start - rec_b.genomic_start) < _MIN_INTRON_BP:
                    continue
                # Skip if both belong to the same cassette group.
                node_a = rec_a.header.split("|")[3]
                node_b = rec_b.header.split("|")[3]
                in_same_cassette = any(
                    node_a in grp_nodes and node_b in grp_nodes
                    for grp_nodes in cassette_protected
                )
                if in_same_cassette:
                    a_name = node_a.removeprefix("NODE_")
                    b_name = node_b.removeprefix("NODE_")
                    _dbg("  SKIP eviction of %s vs %s -- same cassette group",
                         a_name, b_name)
                    continue
                # Check column subset.
                shared = len(rec_a.seq_data_coords & rec_b.seq_data_coords)
                if shared / len_a >= sub_threshold:
                    evict.add(i)
                    a_name = rec_a.header.split("|")[3].removeprefix("NODE_")
                    b_name = rec_b.header.split("|")[3].removeprefix("NODE_")
                    _dbg("  EVICT subset fragment %s (%d cols, gstart=%s)"
                         " -- %.0f%% contained in %s (%d cols, gstart=%s)",
                         a_name, len_a, rec_a.genomic_start,
                         (shared / len_a) * 100, b_name, len_b, rec_b.genomic_start)
                    break  # no need to check further partners

        if evict:
            current_cluster = [r for i, r in enumerate(current_cluster) if i not in evict]
            current_indices = set()
            for r in current_cluster:
                current_indices.update(r.ids)
            if cluster_coords is not None:
                cluster_coords = set()
                for r in current_cluster:
                    cluster_coords.update(r.seq_data_coords)
            all_node_names = sorted({r.header.split("|")[3].removeprefix("NODE_") for r in current_cluster})
            _dbg("  after eviction: %d members remain: %s",
                 len(current_cluster), "; ".join(all_node_names))

        if len(current_cluster) < 2:
            if not current_cluster:
                # All members evicted; nothing to emit.
                return cluster_index
            # Eviction reduced cluster to a singleton; handle via singleton path.
            return finalize_cluster(
                cluster_index, current_cluster, current_indices,
                ref_coords, clusters, kicks, req_seq_coverage,
                median_ref_length, gene, csv_list,
                cluster_coords=cluster_coords,
                cassette_group_data=cassette_group_data,
            )
        # ---- end subset fragment eviction ----

        if cluster_coords is None:
            cluster_data_cols = set()
            for rec in current_cluster:
                cluster_data_cols.update(rec.seq_data_coords)
        else:
            cluster_data_cols = cluster_coords

        ambiguous_positions = 0
        total_positions = len(cluster_data_cols)

        if total_positions:
            for col in cluster_data_cols:
                residues = set()
                support = 0

                for rec in current_cluster:
                    if col < len(rec.seq):
                        aa = rec.seq[col]
                        if aa != "-":
                            residues.add(aa)
                            support += 1

                # Only consider ambiguity where we have overlap support (>=2 non-gap residues)
                if support >= 2 and len(residues) > 1:
                    ambiguous_positions += 1

            ambiguous_fraction = ambiguous_positions / total_positions
        else:
            ambiguous_fraction = 0.0

        cluster_coverage = (
            len(cluster_data_cols.intersection(ref_coords)) / median_ref_length
        )
        cluster_node_set = {i.node for i in current_cluster}
        clusters.append((
            cluster_node_set,
            (min(current_indices), max(current_indices)),
            cluster_coverage,
        ))

        # Emit deferred cassette group entry now that eviction is done.
        if _pending_cassette_entry is not None and cassette_group_data is not None:
            cassette_group_data.append((cluster_node_set, _pending_cassette_entry))

        nodes = sorted({rec.header.split("|")[3].removeprefix("NODE_") for rec in current_cluster})
        pseudo_tag = ""
        if csv_list is not None:
            # Use the cassette groups detected BEFORE eviction.
            # Eviction removes cassette variants from current_cluster
            # (they are column-subsets of each other), but the CSV
            # must list all variants as isoform rows.
            cassette_groups = pre_cassette_groups

            _dbg("  cassette_groups found: %d", len(cassette_groups))
            for gi, grp in enumerate(cassette_groups):
                grp_node_names = [r.header.split("|")[3].removeprefix("NODE_") for r in grp]
                _dbg("    group %d (%d members): %s", gi, len(grp),
                     "; ".join(sorted(grp_node_names)))

            if not cassette_groups:
                _dbg("  no cassette groups -> emit single row with all %d nodes", len(nodes))
                csv_list.append(
                    f"{gene},{cluster_index},{len(current_cluster)},{cluster_coverage},"
                    f"{ambiguous_positions},{ambiguous_fraction},{'; '.join(nodes)},{pseudo_tag}"
                )
            else:
                # Build set of all cassette node names.
                all_cassette_names = {
                    rec.header.split("|")[3].removeprefix("NODE_")
                    for grp in cassette_groups for rec in grp
                }

                shared_names = [n for n in nodes if n not in all_cassette_names]
                _dbg("  shared (non-cassette) nodes (%d): %s",
                     len(shared_names), "; ".join(shared_names))

                # Identify which recs are shared (constitutive).
                shared_recs = [
                    r for r in current_cluster
                    if r.header.split("|")[3].removeprefix("NODE_") not in all_cassette_names
                ]

                # Classify each cassette group as terminal or internal.
                terminal_groups, internal_groups = _classify_cassette_groups(
                    cassette_groups, shared_recs,
                )
                _dbg("  terminal groups: %d, internal groups: %d",
                     len(terminal_groups), len(internal_groups))

                # N-terminal groups are excluded from first-pass
                # expansion; Pass 2 (alt_splice_cluster) handles
                # them with proper donor/scaffold context.  Fold
                # N-terminal members back into the shared set.
                # C-terminal groups are expanded here.
                for grp, label in terminal_groups:
                    if label == "N-terminal":
                        for rec in grp:
                            n = rec.header.split("|")[3].removeprefix("NODE_")
                            if n not in shared_names:
                                shared_names.append(n)
                            _dbg("  N-terminal member %s folded into shared set", n)

                def _sorted_grp_names(grp):
                    is_minus = any(r.strand == "-" for r in grp)
                    sorted_grp = sorted(
                        grp,
                        key=lambda r: r.genomic_start if r.genomic_start is not None else 0,
                        reverse=is_minus,
                    )
                    return [r.header.split("|")[3].removeprefix("NODE_") for r in sorted_grp]

                all_expand_groups = []  # list of (names_list, label)
                for grp, label in terminal_groups:
                    if label == "N-terminal":
                        continue
                    # Sort by genomic position in reading order:
                    # ascending for plus strand, descending for minus.
                    all_expand_groups.append((_sorted_grp_names(grp), label))

                for grp in internal_groups:
                    all_expand_groups.append((_sorted_grp_names(grp), "MXE"))

                if not all_expand_groups:
                    # No groups to expand (shouldn't happen but safe).
                    csv_list.append(
                        f"{gene},{cluster_index},{len(nodes)},"
                        f"{cluster_coverage},"
                        f"{ambiguous_positions},{ambiguous_fraction},"
                        f"{'; '.join(nodes)},{pseudo_tag}"
                    )
                else:
                    grp_names = [g[0] for g in all_expand_groups]
                    grp_labels = [g[1] for g in all_expand_groups]
                    grp_reps = [n[0] for n in grp_names]

                    for gi, (names, rep) in enumerate(zip(grp_names, grp_reps)):
                        _dbg("  expand group %d (%s): %d variants, rep=%s",
                             gi, grp_labels[gi], len(names), rep)

                    # Emit rows: for each group, one row per
                    # variant.  Every other group contributes
                    # its representative.  Track emitted
                    # node-sets to avoid duplicate rows.
                    iso_counter = 0
                    emitted = set()
                    for gi, (names, label) in enumerate(zip(grp_names, grp_labels)):
                        other_reps = [grp_reps[j] for j in range(len(grp_names)) if j != gi]
                        for variant_name in names:
                            iso_nodes = sorted(shared_names + other_reps + [variant_name])
                            row_key = tuple(iso_nodes)
                            if row_key in emitted:
                                continue
                            emitted.add(row_key)

                            if iso_counter == 0:
                                iso_idx = str(cluster_index)
                            else:
                                iso_idx = f"{cluster_index}_{iso_counter}"

                            csv_list.append(
                                f"{gene},{iso_idx},{len(iso_nodes)},"
                                f"{cluster_coverage},"
                                f"{ambiguous_positions},"
                                f"{ambiguous_fraction},"
                                f"{'; '.join(iso_nodes)},"
                                f"{pseudo_tag},{label}"
                            )
                            iso_counter += 1
                    _dbg("  emitted %d isoform rows", iso_counter)

        return cluster_index + 1

    # len == 1
    only_rec = current_cluster[0]
    only_name = only_rec.header.split("|")[3].removeprefix("NODE_")
    cluster_coverage = (
        len(only_rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
    )
    if cluster_coverage > req_seq_coverage:
        _dbg("  singleton %s: coverage=%.4f > %.2f -> KEEP",
             only_name, cluster_coverage, req_seq_coverage)
        clusters.append((
            {only_rec.node},
            (min(current_indices), max(current_indices)),
            cluster_coverage,
        ))

        nodes = sorted({rec.header.split("|")[3].removeprefix("NODE_") for rec in current_cluster})
        if csv_list is not None:
            csv_list.append(
                f"{gene},{cluster_index},1,{cluster_coverage},0,0.0,{'; '.join(nodes)},"
            )

        return cluster_index + 1

    _dbg("  singleton %s: coverage=%.4f <= %.2f -> KICKED",
         only_name, cluster_coverage, req_seq_coverage)
    kicks.add(only_rec.node)
    return cluster_index


def _has_wall_between(wall_positions, left, right) -> bool:
    """Return True if any wall position exists strictly between left and right."""
    if not wall_positions:
        return False
    if left >= right:
        left, right = right, left
    i = bisect.bisect_right(wall_positions, left)
    return i < len(wall_positions) and wall_positions[i] < right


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
    max_candidate_overlap=0.55,
    min_new_fraction=0.20,
    min_new_coverage=0.03,
    fragment_ratio=0.90,
    wall_positions=None,
):
    """Cluster ids by overlap/direction/id distance rules.

    Overlap logic uses a unified new-contribution check:
    1. If the candidate's overlap with the cluster (measured against whichever
       is larger -- the candidate or the cluster) exceeds max_candidate_overlap,
       the candidate is rejected as a likely separate gene copy.
    2. Otherwise, the candidate must contribute sufficient new aligned positions:
       at least min_new_fraction of its own columns must be new to the cluster,
       AND at least min_new_coverage of the reference model must be newly covered.
    3. If the candidate passes the aggregate check but the cluster contains
       multiple members, it is additionally checked against each individual
       member. If the candidate heavily overlaps any single member (exceeding
       max_candidate_overlap), it is rejected. This prevents paralogs from
       slipping through when non-overlapping exons in the cluster dilute the
       aggregate overlap.

    Args:
        max_candidate_overlap: Maximum allowed overlap fraction (measured as
            the greater of overlap/candidate_size and overlap/cluster_size).
        min_new_fraction: Minimum fraction of candidate columns that must be
            new to the cluster.
        min_new_coverage: Minimum fraction of reference model that must be
            newly covered by the candidate.
    """
    forced_pairs = forced_pairs or {}

    clusters = []
    kicks = set()
    cassette_group_data = []

    negative_ids = sorted(
        [x for x in ids if x.strand == "-"],
        key=lambda x: (x.parent or "", x.genomic_start if x.genomic_start is not None else x.start),
    )
    positive_ids = sorted(
        [x for x in ids if x.strand == "+"],
        key=lambda x: (x.parent or "", x.genomic_start if x.genomic_start is not None else x.start),
    )

    csv_data = [] if output_csv else None
    cluster_index = 0

    for strand_ids in (negative_ids, positive_ids):
        current_cluster = None
        cluster_coords = None  # union of seq_data_coords for current cluster (maintained incrementally)
        speedbump_stash = []   # nodes skipped by speedbump, may join next cluster
        # Last record visited by the outer iteration loop.  Differs from
        # current_cluster[-1] after speedbump recovery (which appends
        # records iterated earlier).  Updated on ACCEPT and BREAK, not
        # on SPEEDBUMP stash or RECOVERY.
        last_rec = None

        for rec in strand_ids:
            rec_name = rec.header.split("|")[3].removeprefix("NODE_")
            if current_cluster is None:
                _dbg("[%s] START cluster with %s (MSA %d-%d, %d cols, gstart=%s)",
                     gene, rec_name, rec.start, rec.end,
                     len(rec.seq_data_coords), rec.genomic_start)
                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                last_rec = rec
                continue

            passed = False
            passed_direction = None
            current_rec = last_rec
            curr_name = current_rec.header.split("|")[3].removeprefix("NODE_")

            _dbg("[%s] candidate %s (MSA %d-%d, %d cols, gstart=%s, strand=%s) "
                 "vs cluster(%d members, %d coords, last=%s MSA %d-%d gstart=%s)",
                 gene, rec_name, rec.start, rec.end, len(rec.seq_data_coords),
                 rec.genomic_start, rec.strand,
                 len(current_cluster), len(cluster_coords),
                 curr_name, current_rec.start, current_rec.end,
                 current_rec.genomic_start)

            # ---- Wall enforcement (hard break) ----
            # Only meaningful if both sides have genomic_start.
            if (
                wall_positions
                and current_rec.genomic_start is not None
                and rec.genomic_start is not None
                and _has_wall_between(
                    wall_positions[rec.parent][rec.strand],
                    current_rec.genomic_start,
                    rec.genomic_start,
                )
            ):
                _dbg("  -> WALL between %s and %s -> BREAK", curr_name, rec_name)
                cluster_index = finalize_cluster(
                    cluster_index,
                    current_cluster,
                    current_indices,
                    ref_coords,
                    clusters,
                    kicks,
                    req_seq_coverage,
                    median_ref_length,
                    gene,
                    csv_data,
                    cluster_coords=cluster_coords,
                    cassette_group_data=cassette_group_data,
                )
                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                speedbump_stash.clear()
                last_rec = rec
                _dbg("  START new cluster (post-wall) with seed %s "
                     "(MSA %d-%d, gstart=%s, direction=%s)",
                     rec_name, rec.start, rec.end, rec.genomic_start,
                     current_direction)
                continue

            # Forced pairs is a hard override: allows a pass regardless of other heuristics.
            forced_pair_match = (
                current_rec.header in forced_pairs
                and rec.header == forced_pairs[current_rec.header]
            ) or (
                rec.header in forced_pairs
                and current_rec.header == forced_pairs[rec.header]
            )

            # Strand must match for heuristic clustering path
            if rec.strand != current_rec.strand and not forced_pair_match:
                _dbg("  -> SKIP heuristic: strand mismatch (cand=%s vs last=%s)",
                     rec.strand, current_rec.strand)
            if rec.strand == current_rec.strand and not forced_pair_match:
                cluster_distance = get_min_distance(current_indices, rec.ids)

                if cluster_distance > max_id_distance:
                    _dbg("  -> SKIP heuristic: cluster_distance=%d > max_id_distance=%d",
                         cluster_distance, max_id_distance)

                if cluster_distance <= max_id_distance:
                    fail_coverage = False

                    # ---- Overlap and new-contribution check ----
                    if cluster_coords and rec.seq_data_coords:
                        new_cols = rec.seq_data_coords - cluster_coords
                        overlap_cols = rec.seq_data_coords.intersection(cluster_coords)
                        new_fraction = len(new_cols) / max(1, len(rec.seq_data_coords))
                        new_coverage = len(new_cols) / median_ref_length
                        overlap_vs_candidate = len(overlap_cols) / max(
                            1, len(rec.seq_data_coords)
                        )
                        overlap_vs_cluster = len(overlap_cols) / max(
                            1, len(cluster_coords)
                        )
                        candidate_overlap = max(
                            overlap_vs_candidate, overlap_vs_cluster
                        )

                        _dbg("  overlap: %d ov_cols, ov_vs_cand=%.3f, "
                             "ov_vs_clust=%.3f, cand_ov=%.3f (threshold=%.3f), "
                             "new_frac=%.3f, new_cov=%.3f, "
                             "cand_cols=%d, clust_cols=%d",
                             len(overlap_cols), overlap_vs_candidate,
                             overlap_vs_cluster, candidate_overlap,
                             max_candidate_overlap, new_fraction, new_coverage,
                             len(rec.seq_data_coords), len(cluster_coords))

                        if candidate_overlap >= max_candidate_overlap:
                            # Cassette exons overlap heavily in MSA space
                            # but sit at distinct genomic loci. Allow them.
                            if not _is_cassette_of_any(
                                rec, current_cluster, median_ref_length,
                                ref_coords,
                            ):
                                # Small exons with overshot boundaries may
                                # overlap heavily relative to themselves but
                                # pose no threat to cluster identity.  Allow
                                # if the cluster's perspective is clean, the
                                # candidate is a minor fraction of the
                                # cluster, and the candidate still has
                                # meaningful unique content (ov_vs_cand
                                # capped at 0.80 to block near-duplicates).
                                if (overlap_vs_candidate <= 0.80
                                        and overlap_vs_cluster < max_candidate_overlap
                                        and len(rec.seq_data_coords)
                                            < 0.50 * len(cluster_coords)):
                                    _dbg("  -> small-exon exemption "
                                         "(ov_vs_cand=%.3f, ov_vs_clust=%.3f, "
                                         "cand/clust=%.3f)",
                                         overlap_vs_candidate, overlap_vs_cluster,
                                         len(rec.seq_data_coords) / max(1, len(cluster_coords)))
                                else:
                                    _dbg("  -> FAIL aggregate overlap gate")
                                    fail_coverage = True
                        elif (
                            new_fraction < min_new_fraction
                            and new_coverage < min_new_coverage
                        ):
                            _dbg("  -> FAIL new-contribution gate")
                            fail_coverage = True

                    # ---- end overlap check ----

                    # ---- Pairwise member check ----
                    # Even if the candidate looks acceptable against the
                    # aggregate cluster, check whether it heavily overlaps any
                    # individual member. This catches paralogs that slip through
                    # when non-overlapping exons dilute the aggregate overlap.
                    if not fail_coverage and len(current_cluster) > 1:
                        for member in current_cluster:
                            member_overlap = rec.seq_data_coords.intersection(
                                member.seq_data_coords
                            )
                            if not member_overlap:
                                continue
                            ov_vs_rec = len(member_overlap) / max(
                                1, len(rec.seq_data_coords)
                            )
                            ov_vs_member = len(member_overlap) / max(
                                1, len(member.seq_data_coords)
                            )
                            # If the member is tiny relative to the
                            # candidate (ov_vs_rec is low), this is a
                            # pseudogene fragment contained within a
                            # real module, not a paralog signal. Skip.
                            if ov_vs_rec < 0.20:
                                continue
                            m_name = member.header.split("|")[3].removeprefix("NODE_")
                            _dbg("  pairwise %s vs %s: ov=%d, ov_vs_rec=%.3f, "
                                 "ov_vs_member=%.3f, max=%.3f (threshold=%.3f), "
                                 "rec_cols=%d, member_cols=%d",
                                 rec_name, m_name, len(member_overlap),
                                 ov_vs_rec, ov_vs_member,
                                 max(ov_vs_rec, ov_vs_member),
                                 max_candidate_overlap,
                                 len(rec.seq_data_coords), len(member.seq_data_coords))
                            if max(ov_vs_rec, ov_vs_member) >= max_candidate_overlap:
                                # Same exemption: cassette exons are allowed
                                # to overlap a single member heavily.
                                # Both must be sub-gene sized.
                                len_r = len(rec.seq_data_coords)
                                len_m = len(member.seq_data_coords)
                                if (rec.genomic_start is not None
                                        and member.genomic_start is not None
                                        and rec.parent == member.parent
                                        and rec.strand == member.strand
                                        and abs(rec.genomic_start - member.genomic_start) >= _MIN_INTRON_BP
                                        and min(len_r, len_m) / max(1, max(len_r, len_m)) >= 0.55
                                        and len_r < median_ref_length * 0.40
                                        and len_m < median_ref_length * 0.40):
                                    _dbg("  -> pairwise cassette exemption for %s vs %s", rec_name, m_name)
                                    continue
                                # Small exon: high overlap relative to
                                # itself but minor from the member's
                                # perspective, with a cap to block
                                # near-duplicates.
                                if (ov_vs_rec <= 0.80
                                        and ov_vs_member < max_candidate_overlap
                                        and len_r < 0.50 * len_m):
                                    _dbg("  -> pairwise small-exon exemption for %s vs %s "
                                         "(ov_vs_rec=%.3f, ov_vs_member=%.3f, "
                                         "rec/member=%.3f)",
                                         rec_name, m_name, ov_vs_rec,
                                         ov_vs_member, len_r / max(1, len_m))
                                    continue
                                # Subsumption bypass: the blocking member
                                # is a small fragment whose column space
                                # is largely contained within the candidate.
                                # The candidate covers the same region more
                                # completely and should not be rejected on
                                # account of a fragment it subsumes.
                                if (ov_vs_member >= max_candidate_overlap
                                        and ov_vs_rec < max_candidate_overlap
                                        and len_m < 0.35 * len_r):
                                    _dbg("  -> pairwise subsumption bypass for %s vs %s "
                                         "(ov_vs_rec=%.3f, ov_vs_member=%.3f, "
                                         "len_m/len_r=%.3f)",
                                         rec_name, m_name, ov_vs_rec,
                                         ov_vs_member, len_m / max(1, len_r))
                                    continue
                                # Reverse-subsumption bypass: the candidate
                                # is fully contained in a longer member's
                                # column span. Mirror of the subsumption
                                # case -- a short cassette isoform nested
                                # inside a longer reference exon rather
                                # than a long candidate swallowing a
                                # fragment. The cassette arm above would
                                # have handled this, but its length-parity
                                # floor (0.55) cliffs on borderline ratios
                                # where the containing member is slightly
                                # longer than its cassette-group peers.
                                # Requires full containment plus sub-gene
                                # size and distinct locus on both sides.
                                if (ov_vs_rec >= max_candidate_overlap
                                        and ov_vs_member < max_candidate_overlap
                                        and len_r < len_m
                                        and rec.genomic_start is not None
                                        and member.genomic_start is not None
                                        and rec.parent == member.parent
                                        and rec.strand == member.strand
                                        and abs(rec.genomic_start - member.genomic_start) >= _MIN_INTRON_BP
                                        and len_r < median_ref_length * 0.40
                                        and len_m < median_ref_length * 0.40):
                                    _dbg("  -> pairwise reverse-subsumption bypass for %s vs %s "
                                         "(ov_vs_rec=%.3f, ov_vs_member=%.3f, "
                                         "len_r/len_m=%.3f)",
                                         rec_name, m_name, ov_vs_rec,
                                         ov_vs_member, len_r / max(1, len_m))
                                    continue
                                _dbg("  -> FAIL pairwise overlap gate (%s vs %s)", rec_name, m_name)
                                fail_coverage = True
                                break
                    # ---- end pairwise member check ----

                    if not fail_coverage:
                        cluster_overlap = get_overlap(
                            rec.start,
                            rec.end,
                            current_rec.start,
                            current_rec.end,
                            -(max_gap) + 1,
                        )
                        _dbg("  direction-block: cluster_overlap(cand=%d-%d, "
                             "curr=%s %d-%d, tol=%d) = %s, current_direction=%s",
                             rec.start, rec.end, curr_name,
                             current_rec.start, current_rec.end,
                             -(max_gap) + 1, cluster_overlap, current_direction)

                        if (
                            rec.start == current_rec.start
                            and rec.end == current_rec.end
                        ):
                            _dbg("  -> direction-pass: exact-match MSA span")
                            passed = True
                            passed_direction = current_direction

                        elif cluster_overlap:
                            # ---- Fragment containment filter (alt-splice aware) ----
                            if (
                                rec.start >= current_rec.start
                                and rec.end <= current_rec.end
                            ):
                                cand_len = len(rec.seq_data_coords)
                                curr_len = len(current_rec.seq_data_coords)
                                if curr_len > 0:
                                    ratio = cand_len / curr_len
                                    no_new_cols = rec.seq_data_coords.issubset(
                                        current_rec.seq_data_coords
                                    )
                                    if no_new_cols and ratio < fragment_ratio:
                                        # Cassette exons may be contained
                                        # within each other. Don't kick.
                                        if not _is_cassette_of_any(
                                            rec, current_cluster,
                                            median_ref_length, ref_coords,
                                        ):
                                            _dbg("  -> fragment-containment "
                                                 "drop: cand fully inside "
                                                 "curr and no new cols "
                                                 "(ratio=%.3f < %.3f)",
                                                 ratio, fragment_ratio)
                                            continue

                            if "_A" in rec.node or "_B" in rec.node:
                                _dbg("  -> direction-pass: MXE-named node (_A/_B)")
                                passed = True
                                passed_direction = current_direction
                            else:
                                this_direction = determine_direction(
                                    rec.start,
                                    rec.end,
                                    current_rec.start,
                                    current_rec.end,
                                    current_direction,
                                )
                                if this_direction:
                                    _dbg("  -> direction-pass: determine_direction=%s",
                                         this_direction)
                                    passed = True
                                    passed_direction = this_direction
                                else:
                                    _dbg("  -> direction-fail: determine_direction "
                                         "returned None (cand=%d-%d vs curr=%d-%d, "
                                         "current_direction=%s)",
                                         rec.start, rec.end,
                                         current_rec.start, current_rec.end,
                                         current_direction)
                        else:
                            _dbg("  -> direction-fail: no cluster_overlap with "
                                 "current_rec=%s (gap %d cols > tol %d)",
                                 curr_name,
                                 max(0, min(abs(rec.end - current_rec.start),
                                            abs(rec.start - current_rec.end))),
                                 max_gap)

            # Forced-pairs override (but walls already handled above as hard breaks)
            if forced_pair_match:
                passed = True
                passed_direction = current_direction

            if passed:
                _dbg("  => ACCEPTED %s into cluster (now %d members)",
                     rec_name, len(current_cluster) + 1)
                current_cluster.append(rec)
                current_indices.update(rec.ids)
                cluster_coords.update(rec.seq_data_coords)
                last_rec = rec

                if passed_direction != "bi":
                    current_direction = passed_direction
            else:
                # ---- MXE speedbump check ----
                # Before breaking the cluster, check if the candidate is
                # a small pseudogenic remnant of an MXE exon. If so, skip
                # it for now but stash it -- it may belong with the next
                # cluster if the current one breaks.
                if _is_mxe_speedbump(rec, current_cluster, cluster_coords, median_ref_length,
                                     current_direction):
                    _dbg("  => SPEEDBUMP %s (%d cols) -- stashing for possible recovery",
                         rec_name, len(rec.seq_data_coords))
                    speedbump_stash.append(rec)
                    continue
                # ---- end speedbump check ----

                _dbg("  => REJECTED %s -> BREAK cluster (%d members), start new",
                     rec_name, len(current_cluster))
                _dbg("     cluster membership at rejection (append order): %s",
                     "; ".join(
                         "%s[MSA %d-%d, gstart=%s]" % (
                             m.header.split("|")[3].removeprefix("NODE_"),
                             m.start, m.end, m.genomic_start,
                         )
                         for m in current_cluster
                     ))
                cluster_index = finalize_cluster(
                    cluster_index,
                    current_cluster,
                    current_indices,
                    ref_coords,
                    clusters,
                    kicks,
                    req_seq_coverage,
                    median_ref_length,
                    gene,
                    csv_data,
                    cluster_coords=cluster_coords,
                    cassette_group_data=cassette_group_data,
                )

                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                last_rec = rec
                _dbg("  START new cluster with seed %s (MSA %d-%d, "
                     "gstart=%s, direction=%s)",
                     rec_name, rec.start, rec.end, rec.genomic_start,
                     current_direction)

                # ---- Speedbump recovery ----
                # Recover stashed nodes that belong with the new seed.
                # Does not update last_rec (these were iterated earlier).
                if speedbump_stash:
                    recovered = []
                    for stashed in speedbump_stash:
                        st_name = stashed.header.split("|")[3].removeprefix("NODE_")
                        ov = len(stashed.seq_data_coords & cluster_coords)
                        ov_vs_stashed = ov / max(1, len(stashed.seq_data_coords))
                        ov_vs_cluster = ov / max(1, len(cluster_coords))
                        passes_overlap_gate = (
                            max(ov_vs_stashed, ov_vs_cluster)
                            < max_candidate_overlap
                        )
                        # Cassette bypass: high MSA overlap at distinct
                        # gpos is the cassette signature, not a duplicate.
                        is_cassette = False
                        if not passes_overlap_gate:
                            is_cassette = _is_cassette_of_any(
                                stashed, current_cluster,
                                median_ref_length, ref_coords,
                            )
                        if passes_overlap_gate or is_cassette:
                            reason = (
                                "cassette of existing member"
                                if is_cassette and not passes_overlap_gate
                                else "overlap gate"
                            )
                            _dbg("  => RECOVERED speedbump %s into new cluster "
                                 "(ov_vs_stashed=%.3f, ov_vs_cluster=%.3f, "
                                 "via=%s)",
                                 st_name, ov_vs_stashed, ov_vs_cluster,
                                 reason)
                            current_cluster.append(stashed)
                            current_indices.update(stashed.ids)
                            cluster_coords.update(stashed.seq_data_coords)
                            recovered.append(stashed)
                        else:
                            _dbg("  => stashed %s does not fit new cluster "
                                 "(ov_vs_stashed=%.3f, ov_vs_cluster=%.3f, "
                                 "not a cassette)",
                                 st_name, ov_vs_stashed, ov_vs_cluster)
                    speedbump_stash.clear()

                    _dbg("  after speedbump recovery: cluster has %d members "
                         "in append order: %s",
                         len(current_cluster),
                         "; ".join(
                             "%s[MSA %d-%d, gstart=%s]" % (
                                 m.header.split("|")[3].removeprefix("NODE_"),
                                 m.start, m.end, m.genomic_start,
                             )
                             for m in current_cluster
                         ))
                    _dbg("  after speedbump recovery: current_cluster[-1] = %s "
                         "(MSA %d-%d, gstart=%s)",
                         current_cluster[-1].header.split("|")[3].removeprefix("NODE_"),
                         current_cluster[-1].start,
                         current_cluster[-1].end,
                         current_cluster[-1].genomic_start)
                    _dbg("  after speedbump recovery: last_rec (iteration "
                         "bookmark) = %s (MSA %d-%d, gstart=%s)",
                         last_rec.header.split("|")[3].removeprefix("NODE_"),
                         last_rec.start, last_rec.end, last_rec.genomic_start)

        if current_cluster:
            cluster_index = finalize_cluster(
                cluster_index,
                current_cluster,
                current_indices,
                ref_coords,
                clusters,
                kicks,
                req_seq_coverage,
                median_ref_length,
                gene,
                csv_data,
                cluster_coords=cluster_coords,
                cassette_group_data=cassette_group_data,
            )

    if output_csv:
        return clusters, kicks, csv_data, cassette_group_data
    return clusters, kicks, None, cassette_group_data


def compute_wall_positions(cluster_recs, node_to_gff_data):
    """Compute wall positions from GFF data, excluding nodes present in cluster_recs.

    Walls are genomic positions of nodes from *other* genes on the same
    contig/strand. They act as hard breaks in ``cluster_ids``.

    Args:
        cluster_recs: List of ClusterRec objects for the current gene.
        node_to_gff_data: Dict mapping node name to (parent, genomic_start).

    Returns:
        A defaultdict of {parent: {strand: sorted_list_of_positions}}.
    """
    joining_nodes_by_strand = {"+": set(), "-": set()}
    for rec in cluster_recs:
        bare = rec.node.replace("NODE_", "")
        if rec.strand in ("+", "-"):
            joining_nodes_by_strand[rec.strand].add(bare)

    wall_positions = defaultdict(lambda: {"+": [], "-": []})
    for node, (parent, start, gff_strand) in node_to_gff_data.items():
        # A node is only a wall on its own strand.  Opposite-strand
        # exons are invisible and must not block same-strand pairings.
        if gff_strand == "+" and node not in joining_nodes_by_strand["+"]:
            wall_positions[parent]["+"].append(start)
        elif gff_strand == "-" and node not in joining_nodes_by_strand["-"]:
            wall_positions[parent]["-"].append(start)

    for parent in wall_positions:
        wall_positions[parent]["+"].sort()
        wall_positions[parent]["-"].sort()

    return wall_positions


def cluster_gene(gene, candidates, node_to_gff_data, ref_coords,
                 median_ref_len, alignment_len, max_id_distance=200,
                 output_csv=False):
    """Build ClusterRecs, compute walls, and run cluster_ids for one gene.

    This is the shared entry point used by both blosum and genome_resolve
    to perform directional clustering on a gene's candidate sequences.

    Args:
        gene: Gene identifier string.
        candidates: Iterable of (header, frame, sequence) tuples. Headers
            should NOT have a leading '>'.  ``frame`` is an int whose sign
            determines strand (negative = '-', else '+').
        node_to_gff_data: Dict mapping node name (without NODE_ prefix)
            to (parent_contig, genomic_start).
        ref_coords: Set of MSA column indices where any reference has data.
        median_ref_len: Median reference non-gap length.
        alignment_len: Full MSA alignment length (used to compute max_gap).
        max_id_distance: Maximum node-ID distance for clustering (default 200).
        output_csv: Whether to return per-cluster CSV lines.

    Returns:
        (clusters, kicks, csv_data) -- same as cluster_ids.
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
        return [], set(), [] if output_csv else None, []

    wall_positions = compute_wall_positions(ids, node_to_gff_data)
    max_gap_size = round(alignment_len * 0.3)

    return cluster_ids(
        gene, ids, max_id_distance, max_gap_size,
        ref_coords, median_ref_len,
        output_csv=output_csv, wall_positions=wall_positions,
    )


if os.getenv("SAPPHYRE_ALT_SPLICE_CLUSTER") == "1":
    from . import alt_splice_cluster as _alt_splice_cluster

    ClusterRec = _alt_splice_cluster.ClusterRec
    determine_direction = _alt_splice_cluster.determine_direction
    quick_rec = _alt_splice_cluster.quick_rec
    node_to_components = _alt_splice_cluster.node_to_components
    node_to_ids = _alt_splice_cluster.node_to_ids
    get_min_distance = _alt_splice_cluster.get_min_distance
    cluster_ids = _alt_splice_cluster.cluster_ids
