from functools import cached_property
import bisect
import sys

from sapphyre_tools import get_overlap


_dbg_log_cleared = False


def _dbg_print(msg):
    """Print debug message to stderr and write to log file."""
    global _dbg_log_cleared
    print(msg, file=sys.stderr)
    mode = "w" if not _dbg_log_cleared else "a"
    with open("alt_splice_debug.log", mode) as f:
        f.write(msg + "\n")
    _dbg_log_cleared = True


class ClusterRec:
    def __init__(
        self,
        header,
        node,
        seq,
        start,
        end,
        genomic_start,
        parent,
        seq_data_coords,
        strand,
    ) -> None:
        """Initialize a ClusterRec instance.

        Args:
        ----
            header (Any): Value for header.
            node (Any): Value for node.
            seq (Any): Value for seq.
            start (Any): Value for start.
            end (Any): Value for end.
            genomic_start (Any): Value for genomic start.
            parent (Any): Value for parent.
            seq_data_coords (Any): Value for seq data coords.
            strand (Any): Value for strand.
        Returns:
        -------
            None: None.
        """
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
        """Return parsed integer node IDs for this record.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for ids.
        """
        return node_to_ids(self.node)

    def get_first_id(self):
        """Return first ID.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for get first id.
        """
        return min(self.ids)


def determine_direction(
    start, end, current_start, current_end, current_direction, force_overlap=0.5
):
    """Infer traversal direction from overlap and start positions.

    Args:
    ----
        start (Any): Value for start.
        end (Any): Value for end.
        current_start (Any): Value for current start.
        current_end (Any): Value for current end.
        current_direction (Any): Value for current direction.
        force_overlap (Any): Value for force overlap.
    Returns:
    -------
        Any: Computed result for determine direction.
    """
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
    """Build a `ClusterRec` from header and sequence coordinates.

    Args:
    ----
        header (Any): Value for header.
        frame (Any): Value for frame.
        seq (Any): Value for seq.
        start (Any): Value for start.
        end (Any): Value for end.
        genomic_start (Any): Value for genomic start.
        parent (Any): Value for parent.
    Returns:
    -------
        Any: Computed result for quick rec.
    """
    node = header.split("|")[3]
    data_cols = {i for i, let in enumerate(seq[start:end], start) if let != "-"}
    strand = None if frame is None else "-" if frame < 0 else "+"
    return ClusterRec(
        header, node, seq, start, end, genomic_start, parent, data_cols, strand
    )


def node_to_components(node):
    """Split a NODE token into its component IDs.

    Args:
    ----
        node (Any): Value for node.
    Returns:
    -------
        Any: Computed result for node to components.
    """
    node = node.removeprefix("NODE_")
    return node.split("&&")


def node_to_ids(node):
    """Extract integer node IDs from a NODE token.

    Args:
    ----
        node (Any): Value for node.
    Returns:
    -------
        Any: Computed result for node to ids.
    """
    return [int(x.split("_")[0]) for x in node_to_components(node)]


def get_min_distance(a, b) -> int:
    """Get the minimum absolute distance between any element of a and any element of b.

    Args:
    ----
        a (Any): Value for a.
        b (Any): Value for b.
    Returns:
    -------
        int: Computed result for get min distance.
    """
    min_distance = float("inf")
    for a_obj in a:
        for b_obj in b:
            distance = abs(a_obj - b_obj)
            if distance == 0:
                return 0
            if distance < min_distance:
                min_distance = distance
    return min_distance


# ---------------------------------------------------------------------------
# Shared overlap / direction / gap helpers
# ---------------------------------------------------------------------------

def _check_coverage_fail(
    rec, cluster_coords, cluster_members, median_ref_length,
    max_candidate_overlap, min_new_fraction, min_new_coverage,
):
    """Return True if *rec* fails the overlap/new-contribution checks.

    A candidate fragment is rejected if its overlap with the existing
    cluster (or any individual cluster member) exceeds a configurable
    threshold, measured as the greater of overlap relative to the
    candidate and overlap relative to the cluster.  Candidates must
    also contribute a minimum fraction of new aligned positions.  The
    pairwise member check prevents paralogs from being absorbed into
    clusters where non-overlapping exons dilute the aggregate overlap.
    """
    if not (cluster_coords and rec.seq_data_coords):
        return False

    new_cols = rec.seq_data_coords - cluster_coords
    overlap_cols = rec.seq_data_coords.intersection(cluster_coords)
    new_fraction = len(new_cols) / max(1, len(rec.seq_data_coords))
    new_coverage = len(new_cols) / median_ref_length
    overlap_vs_candidate = len(overlap_cols) / max(1, len(rec.seq_data_coords))
    overlap_vs_cluster = len(overlap_cols) / max(1, len(cluster_coords))
    candidate_overlap = max(overlap_vs_candidate, overlap_vs_cluster)

    if candidate_overlap >= max_candidate_overlap:
        return True
    if new_fraction < min_new_fraction or new_coverage < min_new_coverage:
        return True

    # Pairwise member check: even if the candidate looks acceptable
    # against the aggregate cluster, check whether it heavily overlaps
    # any individual member.
    if len(cluster_members) > 1:
        for member in cluster_members:
            member_overlap = rec.seq_data_coords.intersection(member.seq_data_coords)
            if not member_overlap:
                continue
            ov_vs_rec = len(member_overlap) / max(1, len(rec.seq_data_coords))
            ov_vs_member = len(member_overlap) / max(1, len(member.seq_data_coords))
            if max(ov_vs_rec, ov_vs_member) >= max_candidate_overlap:
                return True

    return False


def _check_direction_and_gap(
    rec, anchor_rec, current_cluster, current_direction,
    max_gap, fragment_ratio,
):
    """Check alignment gap, containment, and directional coherence.

    Returns the resolved direction on success, or None on failure.
    The candidate must overlap the anchor record (or a prior cluster
    member for minus-strand fallback) within *max_gap* alignment
    columns, must not be a redundant contained fragment, and must
    progress through the protein model in a direction consistent with
    the cluster's established direction.
    """
    cluster_overlap = get_overlap(
        rec.start, rec.end,
        anchor_rec.start, anchor_rec.end,
        -(max_gap) + 1,
    )

    if rec.start == anchor_rec.start and rec.end == anchor_rec.end:
        return current_direction

    if not cluster_overlap:
        # For minus-strand clusters with multiple members, a candidate
        # may be reachable from an earlier member even if the last
        # member has moved past it in alignment space.
        if rec.strand == "-" and len(current_cluster) > 1:
            for member in current_cluster[:-1]:
                mem_ov = get_overlap(
                    rec.start, rec.end,
                    member.start, member.end,
                    -(max_gap) + 1,
                )
                if not mem_ov:
                    continue
                alt_dir = determine_direction(
                    rec.start, rec.end,
                    member.start, member.end,
                    current_direction,
                )
                if alt_dir:
                    return alt_dir
        return None

    # Fragment containment filter
    if rec.start >= anchor_rec.start and rec.end <= anchor_rec.end:
        cand_len = len(rec.seq_data_coords)
        curr_len = len(anchor_rec.seq_data_coords)
        if curr_len > 0:
            ratio = cand_len / curr_len
            no_new_cols = rec.seq_data_coords.issubset(anchor_rec.seq_data_coords)
            if no_new_cols and ratio < fragment_ratio:
                return None  # skip contained fragment

    if "_A" in rec.node or "_B" in rec.node:
        return current_direction

    this_direction = determine_direction(
        rec.start, rec.end,
        anchor_rec.start, anchor_rec.end,
        current_direction,
    )
    if this_direction:
        return this_direction

    # Minus-strand fallback: check earlier members
    if rec.strand == "-" and len(current_cluster) > 1:
        for member in current_cluster[:-1]:
            mem_ov = get_overlap(
                rec.start, rec.end,
                member.start, member.end,
                -(max_gap) + 1,
            )
            if not mem_ov:
                continue
            alt_dir = determine_direction(
                rec.start, rec.end,
                member.start, member.end,
                current_direction,
            )
            if alt_dir:
                return alt_dir

    return None


# ---------------------------------------------------------------------------
# Finalization
# ---------------------------------------------------------------------------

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
    cluster_label=None,
    increment_index=True,
):
    """Finalize current cluster, appending it to *clusters* if it passes coverage.

    Args:
    ----
        cluster_index (Any): Value for cluster index.
        current_cluster (Any): Value for current cluster.
        current_indices (Any): Value for current indices.
        ref_coords (Any): Value for ref coords.
        clusters (Any): Value for clusters.
        kicks (Any): Value for kicks.
        req_seq_coverage (Any): Fraction/ratio used for req seq coverage.
        median_ref_length (Any): Value for median ref length.
        gene (Any): Gene identifier.
        csv_list (Any): Value for csv list.
        cluster_coords (Any): Value for cluster coords.
        cluster_label (Any): Optional output label for this cluster.
        increment_index (bool): Whether this cluster consumes a new
            top-level cluster index.
    Returns:
    -------
        int: Updated cluster_index.
    """
    output_label = cluster_index if cluster_label is None else cluster_label

    if len(current_cluster) >= 2:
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

                if support >= 2 and len(residues) > 1:
                    ambiguous_positions += 1

            ambiguous_fraction = ambiguous_positions / total_positions
        else:
            ambiguous_fraction = 0.0

        cluster_coverage = (
            len(cluster_data_cols.intersection(ref_coords)) / median_ref_length
        )
        clusters.append(
            (
                {i.node for i in current_cluster},
                (min(current_indices), max(current_indices)),
                cluster_coverage,
            )
        )

        nodes = sorted(
            {rec.header.split("|")[3].removeprefix("NODE_") for rec in current_cluster}
        )
        if csv_list is not None:
            csv_list.append(
                f"{gene},{output_label},{len(current_cluster)},{cluster_coverage},"
                f"{ambiguous_positions},{ambiguous_fraction},{'; '.join(nodes)}"
            )

        return cluster_index + 1 if increment_index else cluster_index

    # len == 1
    only_rec = current_cluster[0]
    cluster_coverage = (
        len(only_rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
    )
    if cluster_coverage > req_seq_coverage:
        clusters.append(
            (
                {only_rec.node},
                (min(current_indices), max(current_indices)),
                cluster_coverage,
            )
        )

        nodes = sorted(
            {rec.header.split("|")[3].removeprefix("NODE_") for rec in current_cluster}
        )
        if csv_list is not None:
            csv_list.append(
                f"{gene},{output_label},1,{cluster_coverage},0,0.0,{'; '.join(nodes)}"
            )

        return cluster_index + 1 if increment_index else cluster_index

    kicks.add(only_rec.node)
    return cluster_index


def _format_subcluster_label(parent_cluster_index, subcluster_index):
    """Return a stable label for a replay-generated subcluster."""
    return f"{parent_cluster_index}_{subcluster_index}"


# ---------------------------------------------------------------------------
# Wall helpers
# ---------------------------------------------------------------------------

def _has_wall_between(wall_positions, left, right) -> bool:
    """Return True if there exists w in wall_positions such that left < w < right.

    Args:
    ----
        wall_positions (Any): Value for wall positions.
        left (Any): Value for left.
        right (Any): Value for right.
    Returns:
    -------
        bool: Computed result for  has wall between.
    """
    if not wall_positions:
        return False
    if left >= right:
        left, right = right, left
    i = bisect.bisect_right(wall_positions, left)
    return i < len(wall_positions) and wall_positions[i] < right


# ---------------------------------------------------------------------------
# Phase 2: replay deferred records through directional clustering
# ---------------------------------------------------------------------------

def _replay_deferred(
    deferred,
    strand_ids,
    cluster_index,
    parent_cluster_index,
    ref_coords,
    clusters,
    kicks,
    req_seq_coverage,
    median_ref_length,
    gene,
    csv_data,
    max_id_distance,
    max_gap,
    max_candidate_overlap,
    min_new_fraction,
    min_new_coverage,
    fragment_ratio,
    forced_pairs,
    wall_positions,
    primary_module_coords=None,
    known_records=None,
    debug_gene=None,
):
    """Replay directional clustering for each deferred record.

    Each deferred record seeds its own cluster and scans outward in
    both directions through strand_ids, collecting records that pass
    the standard overlap/distance/direction checks.  This allows each
    alternative splice module to pick up shared scaffold exons
    regardless of whether they are upstream or downstream in genomic
    order.

    The two scan passes (backward and forward in strand_ids) share
    the same replay cluster, coords, and indices, but maintain
    independent protein-space direction tracking.  Each pass starts
    with direction "bi" so the first record encountered establishes
    the direction for that pass.

    A module can be any exon (or set of exons) within the gene, so
    scaffolds may appear on either side of the module in genomic
    order.  The contiguity constraint is enforced by the coverage-
    fail-after-scaffold rule: once scaffolds have been collected on
    a given side, a coverage-failed record (another module) on that
    same side triggers a break because the scan would have to pass
    through a scaffold to reach it.
    """
    if not deferred:
        return cluster_index

    _dbg = debug_gene is not None and gene == debug_gene
    subcluster_index = 1
    use_subcluster_labels = parent_cluster_index is not None

    for def_strand_i, def_rec in deferred:
        replay_cluster = [def_rec]
        replay_indices = set(def_rec.ids)
        replay_coords = set(def_rec.seq_data_coords)

        if primary_module_coords:
            seed_vs_module = def_rec.seq_data_coords.intersection(
                primary_module_coords
            )
            seed_is_module = (
                len(seed_vs_module) / max(1, len(def_rec.seq_data_coords))
                >= max_candidate_overlap
            )
        else:
            seed_is_module = True

        # Build scan passes.  Scan both directions from the seed
        # position so scaffolds on either side can be collected.
        # A module can be any exon in the gene, so scaffolds may
        # be upstream or downstream in genomic order.
        #
        # Direction labels reflect protein-space direction:
        #   Plus-strand:  backward in genomic = reverse in protein
        #                 forward  in genomic = forward in protein
        #   Minus-strand: backward in genomic = forward in protein
        #                 forward  in genomic = reverse in protein
        if def_rec.strand == "-":
            scan_passes = [
                (list(reversed(strand_ids[:def_strand_i])), "forward"),
                (strand_ids[def_strand_i + 1:], "reverse"),
            ]
        else:
            scan_passes = [
                (list(reversed(strand_ids[:def_strand_i])), "reverse"),
                (strand_ids[def_strand_i + 1:], "forward"),
            ]

        # found_scaffold is shared across passes so that the
        # contiguity constraint is tracked globally.
        found_scaffold = False

        for scan_records, pass_direction in scan_passes:
            if _dbg:
                _dbg_print(f"DBG [{gene}] REPLAY seed={def_rec.node} strand_i={def_strand_i} is_module={seed_is_module} dir={pass_direction} scan_len={len(scan_records)}")
                _dbg_print(f"  scan nodes: {[r.node for r in scan_records[:15]]}")

            # Track direction independently per pass.
            replay_direction = pass_direction
            # Track whether scaffolds were found in THIS pass
            # specifically, for the contiguity break rule.
            pass_found_scaffold = False

            for rec in scan_records:
                if rec is def_rec:
                    continue

                replay_rec = replay_cluster[-1]

                # Wall enforcement
                if (
                    wall_positions
                    and replay_rec.genomic_start is not None
                    and rec.genomic_start is not None
                    and _has_wall_between(
                        wall_positions[rec.parent][rec.strand],
                        replay_rec.genomic_start,
                        rec.genomic_start,
                    )
                ):
                    if _dbg:
                        _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} WALL_BREAK")
                    break

                # Forced-pairs check
                forced_pair_match = (
                    replay_rec.header in forced_pairs
                    and rec.header == forced_pairs[replay_rec.header]
                ) or (
                    rec.header in forced_pairs
                    and replay_rec.header == forced_pairs[rec.header]
                )

                passed = False
                passed_direction = None
                fail_coverage = False

                if rec.strand == replay_rec.strand and not forced_pair_match:

                    fail_coverage = _check_coverage_fail(
                        rec, replay_coords, replay_cluster,
                        median_ref_length, max_candidate_overlap,
                        min_new_fraction, min_new_coverage,
                    )

                    if not fail_coverage:
                        passed_direction = _check_direction_and_gap(
                            rec, replay_rec, replay_cluster,
                            replay_direction, max_gap, fragment_ratio,
                        )
                        if passed_direction is not None:
                            passed = True
                        elif _dbg:
                            _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} DIR_FAIL anchor={replay_rec.node} dir={replay_direction}")
                    else:
                        # Coverage fail: the candidate overlaps the
                        # replay cluster too much.

                        # If scaffolds have been found in THIS pass,
                        # a coverage-failed record means we've hit a
                        # module from the next gene copy.  Break
                        # (contiguity constraint).
                        if pass_found_scaffold:
                            if _dbg:
                                _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} COV_FAIL+SCAFFOLD BREAK")
                            break

                        # A coverage-failed record can be skipped if:
                        # (a) it is a parent cluster member (the module
                        #     being substituted or a scaffold already
                        #     claimed), OR
                        # (b) it has high mutual overlap with the
                        #     replay cluster (a fellow alternative
                        #     module covering the same protein region).
                        # Records that fail both checks are from
                        # different genes and block the scan.
                        is_known = known_records and id(rec) in known_records
                        if not is_known:
                            cluster_ov = rec.seq_data_coords.intersection(
                                replay_coords
                            )
                            ov_vs_rec = len(cluster_ov) / max(1, len(rec.seq_data_coords))
                            ov_vs_cluster = len(cluster_ov) / max(1, len(replay_coords))
                            is_mutual = (
                                ov_vs_rec >= max_candidate_overlap
                                and ov_vs_cluster >= max_candidate_overlap
                            )
                            if not is_mutual:
                                if _dbg:
                                    _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} COV_FAIL FOREIGN ov_rec={ov_vs_rec:.3f} ov_clus={ov_vs_cluster:.3f} BREAK")
                                break
                        if _dbg:
                            tag = "KNOWN" if is_known else "MUTUAL"
                            _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} COV_FAIL SKIP ({tag})")

                        # Pseudogene guard: if the accumulated
                        # replay cluster is much smaller than the
                        # coverage-failed record, the seed is likely
                        # pseudogenic.
                        if seed_is_module:
                            cluster_len = len(replay_coords)
                            failed_len = len(rec.seq_data_coords)
                            if (
                                failed_len > cluster_len
                                and cluster_len / failed_len < fragment_ratio
                            ):
                                if _dbg:
                                    _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} COV_FAIL PSEUDO_GUARD cluster={cluster_len} failed={failed_len} ratio={cluster_len/failed_len:.3f} BREAK")
                                break
                        if _dbg:
                            _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} COV_FAIL SKIP")

                if forced_pair_match:
                    passed = True
                    passed_direction = replay_direction

                if passed:
                    replay_cluster.append(rec)
                    replay_indices.update(rec.ids)
                    replay_coords.update(rec.seq_data_coords)
                    if passed_direction != "bi":
                        replay_direction = passed_direction

                    # Scaffold detection: a record whose data falls
                    # mostly outside the primary module region is a
                    # scaffold.  Records within the module region
                    # are fellow module exons.
                    if not pass_found_scaffold:
                        is_module_exon = False
                        if primary_module_coords:
                            in_module = rec.seq_data_coords.intersection(
                                primary_module_coords
                            )
                            is_module_exon = (
                                len(in_module)
                                / max(1, len(rec.seq_data_coords))
                                >= max_candidate_overlap
                            )
                        if not is_module_exon:
                            pass_found_scaffold = True
                            found_scaffold = True
                    if _dbg:
                        _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} ADDED size={len(replay_cluster)} scaffold={pass_found_scaffold} coords={len(replay_coords)}")

                elif pass_found_scaffold and not fail_coverage:
                    # After scaffolds, a non-coverage-fail that can't
                    # chain directionally marks the gene boundary.
                    if _dbg:
                        _dbg_print(f"  REPLAY {def_rec.node}-> rec={rec.node} SCAFFOLD+NO_CHAIN BREAK")
                    break

        # Finalize the replay subcluster.
        before_cluster_count = len(clusters)
        finalize_kwargs = {"cluster_coords": replay_coords}
        if use_subcluster_labels:
            finalize_kwargs["cluster_label"] = _format_subcluster_label(
                parent_cluster_index, subcluster_index
            )
            finalize_kwargs["increment_index"] = False

        if _dbg:
            cov = len(replay_coords.intersection(ref_coords)) / median_ref_length
            _dbg_print(f"  REPLAY FINALIZE seed={def_rec.node} members={[r.node for r in replay_cluster]} cov={cov:.3f} coords={len(replay_coords)}")

        cluster_index = finalize_cluster(
            cluster_index,
            replay_cluster,
            replay_indices,
            ref_coords,
            clusters,
            kicks,
            req_seq_coverage,
            median_ref_length,
            gene,
            csv_data,
            **finalize_kwargs,
        )
        if use_subcluster_labels and len(clusters) > before_cluster_count:
            subcluster_index += 1

    return cluster_index


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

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
    max_candidate_overlap=0.70,
    min_new_fraction=0.20,
    min_new_coverage=0.03,
    fragment_ratio=0.90,
    wall_positions=None,
    debug_gene=None,
):
    """Cluster exon fragments into gene models with alt-splice awareness.

    Two-phase design:

    Phase 1 (streaming):
        Process records in genomic order, building clusters with
        strand-aware directional clustering guided by coherence in
        alignment space, genomic ordering, and directional progression
        through the protein model.  A candidate fragment is rejected if
        its overlap with the existing cluster (or any individual cluster
        member) exceeds a configurable threshold, measured as the
        greater of overlap relative to the candidate and overlap
        relative to the cluster.  Candidates must also contribute a
        minimum fraction of new aligned positions; the pairwise member
        check prevents paralogs from being absorbed into clusters where
        non-overlapping exons dilute the aggregate overlap.

        When a record fails the coverage check, it is deferred for
        Phase 2.  Its node IDs are bridged into the current cluster so
        that downstream records remain reachable by the distance check.

        Scaffold detection: once a record is added whose data columns
        do not heavily overlap the cluster seed (i.e. it covers a
        different protein region), the cluster is considered to have
        found its scaffold.  After that point, coverage-failed records
        trigger a hard break rather than a defer, because they are
        likely modules from the next gene copy rather than alternative
        exons of the current gene.

        A single-record cluster whose data is subsumed by a deferred
        record is swapped: the larger record becomes the cluster seed
        and the original is deferred, ensuring the cluster can extend
        properly on subsequent records.

    Phase 2 (replay):
        When a cluster boundary is reached (wall, chain break, or end
        of strand), each deferred record seeds its own directional
        clustering pass through the full strand record list.  This lets
        each alternative splice module pick up shared scaffold exons
        that were already absorbed by the parent cluster during Phase 1.
        The replay uses the same overlap/direction/distance/gap checks
        as Phase 1.  Coverage-failed records during replay are bridged
        (IDs only) until a scaffold is found or the chain breaks.

        Replay subclusters are labeled as children of the parent cluster.
        A deduplication pass removes clusters whose node sets are strict
        subsets of other clusters.

    Args:
    ----
        gene (Any): Gene identifier.
        ids (Any): Value for ids.
        max_id_distance (Any): Value for max id distance.
        max_gap (Any): Value for max gap.
        ref_coords (Any): Value for ref coords.
        median_ref_length (Any): Value for median ref length.
        output_csv (Any): Value for output csv.
        req_seq_coverage (Any): Fraction/ratio used for req seq coverage.
        forced_pairs (Any): Value for forced pairs.
        max_candidate_overlap (Any): Maximum allowed overlap fraction (measured
            as the greater of overlap/candidate_size and overlap/cluster_size).
            Default 0.70.
        min_new_fraction (Any): Minimum fraction of candidate columns that must
            be new to the cluster. Default 0.20.
        min_new_coverage (Any): Minimum fraction of reference model that must be
            newly covered by the candidate. Default 0.03.
        fragment_ratio (Any): Fraction/ratio used for fragment ratio.
        wall_positions (Any): Value for wall positions.
    Returns:
    -------
        tuple: (clusters, kicks, csv_data or None).
    """
    forced_pairs = forced_pairs or {}

    clusters = []
    kicks = set()

    negative_ids = sorted(
        [x for x in ids if x.strand == "-"],
        key=lambda x: (x.genomic_start if x.genomic_start is not None else x.start),
    )
    positive_ids = sorted(
        [x for x in ids if x.strand == "+"],
        key=lambda x: (x.genomic_start if x.genomic_start is not None else x.start),
    )

    csv_data = [] if output_csv else None
    cluster_index = 0
    _dbg = debug_gene is not None and gene == debug_gene

    for strand_ids in (negative_ids, positive_ids):
        if _dbg and strand_ids:
            _dbg_print(f"DBG [{gene}] strand={'−' if strand_ids[0].strand=='-' else '+'} records={len(strand_ids)}")
            for si, r in enumerate(strand_ids):
                _dbg_print(f"  [{si}] node={r.node} gstart={r.genomic_start} align=({r.start},{r.end}) datacols={len(r.seq_data_coords)} parent={r.parent}")
        current_cluster = None
        cluster_coords = None
        current_indices = None
        current_direction = None
        deferred = []
        found_main_scaffold = False

        for strand_i, rec in enumerate(strand_ids):
            if current_cluster is None:
                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                found_main_scaffold = False
                if _dbg:
                    seed_ref_coverage = (
                        len(rec.seq_data_coords.intersection(ref_coords))
                        / median_ref_length
                    )
                    _dbg_print(f"DBG [{gene}] SEED [{strand_i}] node={rec.node} seedcov={seed_ref_coverage:.3f}")
                continue

            passed = False
            passed_direction = None
            failed_due_to_coverage = False
            current_rec = current_cluster[-1]

            # ---- Wall enforcement (hard break) ----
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
                cluster_index = _finalize_and_replay(
                    current_cluster, current_indices, cluster_coords,
                    deferred, strand_ids, cluster_index,
                    ref_coords, clusters, kicks, req_seq_coverage,
                    median_ref_length, gene, csv_data,
                    max_id_distance, max_gap, max_candidate_overlap,
                    min_new_fraction, min_new_coverage, fragment_ratio,
                    forced_pairs, wall_positions,
                    debug_gene=debug_gene,
                )
                deferred = []
                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                found_main_scaffold = False
                continue
            # ---- end wall enforcement ----

            # Forced pairs override
            forced_pair_match = (
                current_rec.header in forced_pairs
                and rec.header == forced_pairs[current_rec.header]
            ) or (
                rec.header in forced_pairs
                and current_rec.header == forced_pairs[rec.header]
            )

            # Standard clustering path
            if rec.strand == current_rec.strand and not forced_pair_match:
                cluster_distance = get_min_distance(current_indices, rec.ids)

                if cluster_distance <= max_id_distance:
                    fail_coverage = _check_coverage_fail(
                        rec, cluster_coords, current_cluster,
                        median_ref_length, max_candidate_overlap,
                        min_new_fraction, min_new_coverage,
                    )

                    if not fail_coverage:
                        passed_direction = _check_direction_and_gap(
                            rec, current_rec, current_cluster,
                            current_direction, max_gap, fragment_ratio,
                        )
                        if passed_direction is not None:
                            passed = True
                        elif _dbg:
                            _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} DIR_FAIL anchor={current_rec.node}")
                    else:
                        failed_due_to_coverage = True
                elif _dbg:
                    _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} ID_DIST={cluster_distance} > max={max_id_distance}")

            # Forced-pairs override
            if forced_pair_match:
                passed = True
                passed_direction = current_direction

            if passed:
                if _dbg:
                    _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} PASSED dir={passed_direction} clus_size={len(current_cluster)+1}")
                current_cluster.append(rec)
                current_indices.update(rec.ids)
                cluster_coords.update(rec.seq_data_coords)

                if passed_direction != "bi":
                    current_direction = passed_direction

                if not found_main_scaffold:
                    seed_data = current_cluster[0].seq_data_coords
                    join_ov = rec.seq_data_coords.intersection(seed_data)
                    if (
                        len(join_ov) / max(1, len(rec.seq_data_coords))
                        < max_candidate_overlap
                    ):
                        found_main_scaffold = True
                        if _dbg:
                            _dbg_print(f"DBG [{gene}] [{strand_i}] SCAFFOLD_FOUND join_ov={len(join_ov)} rec_size={len(rec.seq_data_coords)}")

            elif failed_due_to_coverage:
                rec_ref_coverage = (
                    len(rec.seq_data_coords.intersection(ref_coords))
                    / median_ref_length
                )
                cluster_ref_coverage = (
                    len(cluster_coords.intersection(ref_coords))
                    / median_ref_length
                )
                if cluster_ref_coverage >= req_seq_coverage:
                    # The cluster already has good coverage.  A
                    # coverage-failed record is likely a duplicate
                    # gene, unless it's an immediate alt-splice of
                    # the last cluster member.
                    last_ov = rec.seq_data_coords.intersection(
                        current_rec.seq_data_coords
                    )
                    ov_vs_last = len(last_ov) / max(1, len(current_rec.seq_data_coords))
                    if ov_vs_last >= max_candidate_overlap:
                        # Check if excess columns overlap scaffolds
                        excess_cols = rec.seq_data_coords - current_rec.seq_data_coords
                        scaffold_coords = cluster_coords - current_rec.seq_data_coords
                        excess_in_scaffold = excess_cols.intersection(scaffold_coords)
                        excess_scaffold_frac = len(excess_in_scaffold) / max(1, len(excess_cols)) if excess_cols else 0.0
                        if excess_scaffold_frac < max_candidate_overlap:
                            deferred.append((strand_i, rec))
                            current_indices.update(rec.ids)
                            if _dbg:
                                _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} COV_FAIL->MODULE_DEFER ov_last={ov_vs_last:.3f} excess_scaff={excess_scaffold_frac:.3f} last={current_rec.node}")
                        else:
                            failed_due_to_coverage = False
                            if _dbg:
                                _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} COV_FAIL->HARD_BREAK ov_last={ov_vs_last:.3f} excess_scaff={excess_scaffold_frac:.3f}")
                    else:
                        failed_due_to_coverage = False
                        if _dbg:
                            _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} COV_FAIL->HARD_BREAK ov_last={ov_vs_last:.3f} clus_cov={cluster_ref_coverage:.3f}")
                else:
                    if _dbg:
                        _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} DEFERRED scaffold={found_main_scaffold} refcov={rec_ref_coverage:.3f}")

                    if (
                        len(current_cluster) == 1
                        and cluster_coords
                        and len(rec.seq_data_coords) > len(cluster_coords)
                    ):
                        cluster_in_rec = len(
                            cluster_coords.intersection(rec.seq_data_coords)
                        )
                        if cluster_in_rec / len(cluster_coords) >= 0.90:
                            old_rec = current_cluster[0]
                            current_cluster = [rec]
                            current_indices = set(rec.ids)
                            cluster_coords = set(rec.seq_data_coords)
                            deferred.append((strand_i, old_rec))
                            if _dbg:
                                _dbg_print(f"DBG [{gene}] [{strand_i}] SEED_SWAP old={old_rec.node} new={rec.node}")
                            continue

                    deferred.append((strand_i, rec))
                    current_indices.update(rec.ids)

            # Cluster break: finalize current cluster and start new one.
            if not passed and not failed_due_to_coverage:
                if _dbg:
                    _dbg_print(f"DBG [{gene}] [{strand_i}] node={rec.node} CLUSTER_BREAK members={[r.node for r in current_cluster]} deferred={[r.node for _,r in deferred]}")
                cluster_index = _finalize_and_replay(
                    current_cluster, current_indices, cluster_coords,
                    deferred, strand_ids, cluster_index,
                    ref_coords, clusters, kicks, req_seq_coverage,
                    median_ref_length, gene, csv_data,
                    max_id_distance, max_gap, max_candidate_overlap,
                    min_new_fraction, min_new_coverage, fragment_ratio,
                    forced_pairs, wall_positions,
                    debug_gene=debug_gene,
                )
                deferred = []

                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                found_main_scaffold = False

        # End of strand: finalize remaining cluster.
        if current_cluster:
            cluster_index = _finalize_and_replay(
                current_cluster, current_indices, cluster_coords,
                deferred, strand_ids, cluster_index,
                ref_coords, clusters, kicks, req_seq_coverage,
                median_ref_length, gene, csv_data,
                max_id_distance, max_gap, max_candidate_overlap,
                min_new_fraction, min_new_coverage, fragment_ratio,
                forced_pairs, wall_positions,
                debug_gene=debug_gene,
            )

    # ---- Multi-exon module merge ----
    # Detect cases where a cluster of multiple small exons collectively
    # covers the same protein region as a single module member in
    # another cluster.  When found, create a new subcluster combining
    # the small-exon cluster's nodes with the other cluster's scaffold
    # nodes.
    #
    # Constraints:
    # - Both clusters must have 2+ members.
    # - The matched member must be larger than any individual member
    #   of the candidate cluster.
    # - High mutual overlap between candidate cluster's combined
    #   coords and the matched member.
    # - Same parent (contig) for all merged nodes.
    # - No walls between the candidate cluster and the scaffolds.
    # - Contiguity: only records from these two clusters (or the
    #   matched module) may appear between the candidate cluster
    #   and the scaffold nodes in the strand ordering. No foreign
    #   records from other genes.
    if len(clusters) > 1:
        node_to_rec = {r.node: r for r in ids}
        # Build strand-ordered lists per parent+strand for contiguity checks
        strand_order = {}
        for r in ids:
            key = (r.parent, r.strand)
            strand_order.setdefault(key, []).append(r)
        # They should already be genomic-sorted but ensure it
        for key in strand_order:
            strand_order[key].sort(key=lambda r: r.genomic_start)

        new_subclusters = []

        for i, (nodes_i, range_i, cov_i) in enumerate(clusters):
            if len(nodes_i) < 2:
                continue

            member_sizes_i = []
            coords_i = set()
            parents_i = set()
            for n in nodes_i:
                rec = node_to_rec.get(n)
                if rec:
                    coords_i.update(rec.seq_data_coords)
                    member_sizes_i.append(len(rec.seq_data_coords))
                    parents_i.add((rec.parent, rec.strand))
            if not member_sizes_i or len(parents_i) != 1:
                continue
            max_member_i = max(member_sizes_i)
            parent_key = next(iter(parents_i))

            for j, (nodes_j, range_j, cov_j) in enumerate(clusters):
                if i == j or len(nodes_j) < 2:
                    continue

                for n in nodes_j:
                    member = node_to_rec.get(n)
                    if not member:
                        continue
                    member_coords = member.seq_data_coords
                    if not member_coords:
                        continue
                    member_size = len(member_coords)
                    if member_size <= max_member_i:
                        continue

                    overlap = coords_i.intersection(member_coords)
                    ov_vs_i = len(overlap) / max(1, len(coords_i))
                    ov_vs_member = len(overlap) / max(1, member_size)
                    if not (
                        ov_vs_i >= max_candidate_overlap
                        and ov_vs_member >= max_candidate_overlap
                    ):
                        continue

                    scaffold_nodes = nodes_j - {n}
                    if not scaffold_nodes:
                        continue

                    # Same parent check
                    scaffold_parents = set()
                    for sn in scaffold_nodes:
                        srec = node_to_rec.get(sn)
                        if srec:
                            scaffold_parents.add((srec.parent, srec.strand))
                    if scaffold_parents != parents_i:
                        continue

                    # Contiguity and wall check using strand ordering
                    so = strand_order.get(parent_key, [])
                    allowed_nodes = nodes_i | nodes_j
                    # Find the genomic span covering both clusters
                    gstarts = []
                    for an in nodes_i | scaffold_nodes:
                        arec = node_to_rec.get(an)
                        if arec:
                            gstarts.append(arec.genomic_start)
                    if not gstarts:
                        continue
                    gmin, gmax = min(gstarts), max(gstarts)

                    # Check for walls
                    wp = (wall_positions or {}).get(parent_key[0], {}).get(parent_key[1], [])
                    if wp and _has_wall_between(wp, gmin, gmax):
                        continue

                    # Check contiguity: all records in the strand
                    # ordering between gmin and gmax must belong to
                    # cluster i or cluster j (no foreign records)
                    contiguous = True
                    for r in so:
                        if r.genomic_start < gmin or r.genomic_start > gmax:
                            continue
                        if r.node not in allowed_nodes:
                            contiguous = False
                            break
                    if not contiguous:
                        continue

                    # Direction check: scaffolds should progress
                    # consistently in alignment space relative to the
                    # module region
                    merged_nodes = nodes_i | scaffold_nodes
                    merged_coords = set(coords_i)
                    merged_ids = set()
                    for mn in merged_nodes:
                        mrec = node_to_rec.get(mn)
                        if mrec:
                            merged_coords.update(mrec.seq_data_coords)
                            merged_ids.update(mrec.ids)
                    merged_cov = (
                        len(merged_coords.intersection(ref_coords))
                        / median_ref_length
                    )
                    new_subclusters.append(
                        (
                            merged_nodes,
                            (min(merged_ids), max(merged_ids)),
                            merged_cov,
                        )
                    )
                    if _dbg:
                        _dbg_print(f"DBG [{gene}] MULTI_EXON_MERGE cluster[{i}] replaces {n} in cluster[{j}] -> merged cov={merged_cov:.3f}")
                    break

        if new_subclusters:
            clusters.extend(new_subclusters)
            if csv_data is not None:
                for sc in new_subclusters:
                    nodes = sorted(
                        {n.removeprefix("NODE_") for n in sc[0]}
                    )
                    csv_data.append(
                        f"{gene},merged,{len(sc[0])},{sc[2]},0,0.0,{'; '.join(nodes)}"
                    )

    # ---- Deduplicate clusters ----
    if _dbg and clusters:
        _dbg_print(f"DBG [{gene}] PRE-DEDUP clusters={len(clusters)} kicks={kicks}")
        for ci, (ns, rng, cov) in enumerate(clusters):
            _dbg_print(f"  cluster[{ci}] nodes={ns} range={rng} cov={cov:.3f}")
    if len(clusters) > 1:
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
            if _dbg:
                _dbg_print(f"DBG [{gene}] DEDUP removed {set(range(len(clusters)))-keep}")
            clusters[:] = [clusters[i] for i in sorted(keep)]
            if csv_data is not None:
                csv_data[:] = [csv_data[i] for i in sorted(keep) if i < len(csv_data)]

    if _dbg:
        _dbg_print(f"DBG [{gene}] FINAL clusters={len(clusters)} kicks={kicks}")

    if output_csv:
        return clusters, kicks, csv_data
    return clusters, kicks, None


def _finalize_and_replay(
    current_cluster, current_indices, cluster_coords,
    deferred, strand_ids, cluster_index,
    ref_coords, clusters, kicks, req_seq_coverage,
    median_ref_length, gene, csv_data,
    max_id_distance, max_gap, max_candidate_overlap,
    min_new_fraction, min_new_coverage, fragment_ratio,
    forced_pairs, wall_positions,
    debug_gene=None,
):
    """Finalize the parent cluster, then replay its deferred records."""
    parent_cluster_index = None
    before_count = len(clusters)
    candidate_parent_index = cluster_index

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
    )

    if len(clusters) > before_count:
        parent_cluster_index = candidate_parent_index

    if deferred:
        _dbg = debug_gene is not None and gene == debug_gene
        all_recs = list(current_cluster) + [r for _, r in deferred]
        largest = max(all_recs, key=lambda r: len(r.seq_data_coords))
        primary_module_coords = set(largest.seq_data_coords)

        # Build the set of records from this gene group (parent
        # cluster members + deferred alternatives).
        known_records = set(id(r) for r in all_recs)

        if _dbg:
            _dbg_print(f"DBG [{gene}] FINALIZE_AND_REPLAY parent_members={[r.node for r in current_cluster]} deferred={[r.node for _,r in deferred]}")
            _dbg_print(f"  largest={largest.node} ({len(largest.seq_data_coords)} cols) primary_module range=({min(primary_module_coords)},{max(primary_module_coords)})")
            _dbg_print(f"  parent_cluster_index={parent_cluster_index} clusters_so_far={len(clusters)}")

        cluster_index = _replay_deferred(
            deferred,
            strand_ids,
            cluster_index,
            parent_cluster_index,
            ref_coords,
            clusters,
            kicks,
            req_seq_coverage,
            median_ref_length,
            gene,
            csv_data,
            max_id_distance,
            max_gap,
            max_candidate_overlap,
            min_new_fraction,
            min_new_coverage,
            fragment_ratio,
            forced_pairs,
            wall_positions,
            primary_module_coords=primary_module_coords,
            known_records=known_records,
            debug_gene=debug_gene,
        )

    return cluster_index
