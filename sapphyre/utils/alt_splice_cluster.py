from functools import cached_property
import bisect

from sapphyre_tools import get_overlap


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
    """Finalize current cluster. If cluster_coords (union of seq_data_coords) is provided,.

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
        Any: Computed result for finalize cluster.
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

                # Only consider ambiguity where we have overlap support (>=2 non-gap residues)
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
):
    """Replay clustering for each deferred record.

    Each deferred record seeds its own cluster and scans forward through
    strand_ids from its original position, collecting records that pass
    the standard overlap/distance/direction checks. This allows multiple
    alternative splice modules to each form their own replay subcluster
    while still picking up shared downstream (or upstream) exons.

    Args:
    ----
        deferred (list): List of (strand_index, rec) tuples for records
            that were skipped due to coverage overlap during the main pass.
        strand_ids (list): The full sorted record list for this strand.
        cluster_index (int): Current cluster index counter.
        parent_cluster_index (Any): Top-level cluster label that deferred
            replay results should be attached to as subclusters.
        ref_coords (set): Reference coordinate set.
        clusters (list): Accumulator for finalized clusters.
        kicks (set): Accumulator for kicked nodes.
        req_seq_coverage (float): Minimum coverage to keep a cluster.
        median_ref_length (float): Median reference length.
        gene (str): Gene identifier.
        csv_data (list or None): CSV log accumulator.
        max_id_distance (int): Maximum allowed ID distance.
        max_gap (int): Maximum alignment gap.
        max_candidate_overlap (float): Maximum allowed overlap fraction.
        min_new_fraction (float): Minimum new column fraction.
        min_new_coverage (float): Minimum new reference coverage.
        fragment_ratio (float): Fragment containment ratio.
        forced_pairs (dict): Forced pair mappings.
        wall_positions (dict or None): Wall position data.
    Returns:
    -------
        int: Updated cluster_index.
    """
    if not deferred:
        return cluster_index

    subcluster_index = 1
    use_subcluster_labels = parent_cluster_index is not None

    for def_strand_i, def_rec in deferred:
        replay_cluster = [def_rec]
        replay_indices = set(def_rec.ids)
        replay_coords = set(def_rec.seq_data_coords)

        # Determine whether the deferred record is a module or a
        # scaffold by checking how much of its data overlaps the
        # primary module's data.  Modules overlap heavily (they
        # were deferred because they compete for the same alignment
        # region). Scaffolds have little or no overlap with the
        # module region.
        if primary_module_coords:
            seed_vs_module = def_rec.seq_data_coords.intersection(
                primary_module_coords
            )
            seed_ov_frac = len(seed_vs_module) / max(
                1, len(def_rec.seq_data_coords)
            )
        else:
            seed_ov_frac = 1.0  # assume module if no info

        if def_rec.strand == "-":
            if seed_ov_frac >= max_candidate_overlap:
                # Deferred record is a module -> scan backward for scaffolds
                scan_records = list(reversed(strand_ids[:def_strand_i]))
                replay_direction = "forward"
            else:
                # Deferred record is a scaffold -> scan forward for modules
                scan_records = strand_ids[def_strand_i + 1:]
                replay_direction = "reverse"
        else:
            scan_records = strand_ids[def_strand_i + 1:]
            replay_direction = "forward"

        # Coverage-failed module exons may sit between the seed and the
        # shared scaffold exons.  Track their furthest alignment extent
        # so that the scaffold overlap check can bridge past them.
        bridged_end = def_rec.end
        found_scaffold = False

        for rec in scan_records:
            # Skip the deferred record itself (already the seed)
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
                cluster_distance = get_min_distance(replay_indices, rec.ids)

                if cluster_distance > max_id_distance:
                    break  # chain ended

                fail_coverage = False

                if replay_coords and rec.seq_data_coords:
                    new_cols = rec.seq_data_coords - replay_coords
                    overlap_cols = rec.seq_data_coords.intersection(replay_coords)
                    new_fraction = len(new_cols) / max(1, len(rec.seq_data_coords))
                    new_coverage = len(new_cols) / median_ref_length
                    overlap_vs_candidate = len(overlap_cols) / max(
                        1, len(rec.seq_data_coords)
                    )
                    overlap_vs_cluster = len(overlap_cols) / max(
                        1, len(replay_coords)
                    )
                    candidate_overlap = max(
                        overlap_vs_candidate, overlap_vs_cluster
                    )

                    if candidate_overlap >= max_candidate_overlap:
                        fail_coverage = True
                    elif (
                        new_fraction < min_new_fraction
                        or new_coverage < min_new_coverage
                    ):
                        fail_coverage = True

                if not fail_coverage and len(replay_cluster) > 1:
                    for member in replay_cluster:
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
                        if max(ov_vs_rec, ov_vs_member) >= max_candidate_overlap:
                            fail_coverage = True
                            break

                if not fail_coverage:
                    cluster_overlap = get_overlap(
                        rec.start,
                        rec.end,
                        replay_rec.start,
                        replay_rec.end,
                        -(max_gap) + 1,
                    )
                    # Scaffold exons may be unreachable from replay_rec
                    # when coverage-failed modules span the gap.  Fall
                    # back to bridged_end which tracks the furthest
                    # alignment extent seen so far.  Only allow this
                    # when the seed module spans a comparable portion
                    # of the alignment as the real modules; a much
                    # smaller seed is pseudogenic and should not pick
                    # up scaffolds.
                    if not cluster_overlap and bridged_end > replay_rec.end:
                        seed_span = def_rec.end - def_rec.start
                        bridged_span = bridged_end - def_rec.start
                        if bridged_span <= 0 or seed_span / bridged_span >= fragment_ratio:
                            cluster_overlap = get_overlap(
                                rec.start,
                                rec.end,
                                replay_rec.start,
                                bridged_end,
                                -(max_gap) + 1,
                            )

                    if (
                        rec.start == replay_rec.start
                        and rec.end == replay_rec.end
                    ):
                        passed = True
                        passed_direction = replay_direction

                    elif cluster_overlap:
                        if (
                            rec.start >= replay_rec.start
                            and rec.end <= replay_rec.end
                        ):
                            cand_len = len(rec.seq_data_coords)
                            curr_len = len(replay_rec.seq_data_coords)
                            if curr_len > 0:
                                ratio = cand_len / curr_len
                                no_new_cols = rec.seq_data_coords.issubset(
                                    replay_rec.seq_data_coords
                                )
                                if no_new_cols and ratio < fragment_ratio:
                                    continue

                        if "_A" in rec.node or "_B" in rec.node:
                            passed = True
                            passed_direction = replay_direction
                        else:
                            this_direction = determine_direction(
                                rec.start,
                                rec.end,
                                replay_rec.start,
                                replay_rec.end,
                                replay_direction,
                            )
                            if this_direction:
                                passed = True
                                passed_direction = this_direction
                else:
                    # Coverage fail during replay.
                    # If scaffolds have already been found, a coverage-
                    # failed record is a module from the next gene copy.
                    # The scaffold region cannot extend through it.
                    if found_scaffold:
                        break
                    # Bridge IDs but skip coords
                    replay_indices.update(rec.ids)
                    if rec.end > bridged_end:
                        bridged_end = rec.end
                    # If the seed is a module and its data is a small
                    # fraction of a bridged record's data, the seed is
                    # a pseudogenic fragment that should not pick up
                    # any scaffolds.  Use a data-column comparison so
                    # the check works regardless of scan direction.
                    if seed_ov_frac >= max_candidate_overlap:
                        seed_len = len(def_rec.seq_data_coords)
                        bridged_len = len(rec.seq_data_coords)
                        if (
                            bridged_len > seed_len
                            and seed_len / bridged_len < fragment_ratio
                        ):
                            break
                        # Also check alignment-span ratio (original
                        # forward-scan heuristic).
                        cluster_start = min(r.start for r in replay_cluster)
                        cluster_end = max(r.end for r in replay_cluster)
                        cluster_span = cluster_end - cluster_start
                        bridged_span = max(bridged_end, rec.end) - min(cluster_start, rec.start)
                        if bridged_span > 0 and cluster_span / bridged_span < fragment_ratio:
                            break

            if forced_pair_match:
                passed = True
                passed_direction = replay_direction

            if passed:
                replay_cluster.append(rec)
                replay_indices.update(rec.ids)
                replay_coords.update(rec.seq_data_coords)
                if passed_direction != "bi":
                    replay_direction = passed_direction
                # A record whose data columns do not heavily overlap
                # the seed module is a scaffold exon.
                if not found_scaffold:
                    seed_ov = rec.seq_data_coords.intersection(
                        def_rec.seq_data_coords
                    )
                    if len(seed_ov) / max(1, len(rec.seq_data_coords)) < max_candidate_overlap:
                        found_scaffold = True
            elif found_scaffold and not fail_coverage:
                # After scaffolds have been collected, a record that
                # passes coverage checks but cannot chain from the
                # last scaffold marks the gene boundary.
                break
                # A record whose data columns do not heavily overlap
                # the seed module is a scaffold exon.  Once scaffolds
                # have been collected, an alignment gap from the last-
                # added record means we have left this gene.
                if not found_scaffold:
                    seed_ov = rec.seq_data_coords.intersection(
                        def_rec.seq_data_coords
                    )
                    if len(seed_ov) / max(1, len(rec.seq_data_coords)) < max_candidate_overlap:
                        found_scaffold = True

        before_cluster_count = len(clusters)
        finalize_kwargs = {"cluster_coords": replay_coords}
        if use_subcluster_labels:
            finalize_kwargs["cluster_label"] = _format_subcluster_label(
                parent_cluster_index, subcluster_index
            )
            finalize_kwargs["increment_index"] = False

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
            Default 0.50.
        min_new_fraction (Any): Minimum fraction of candidate columns that must
            be new to the cluster. Default 0.20.
        min_new_coverage (Any): Minimum fraction of reference model that must be
            newly covered by the candidate. Default 0.03.
        fragment_ratio (Any): Fraction/ratio used for fragment ratio.
        wall_positions (Any): Value for wall positions.
    Returns:
    -------
        Any: Tuple containing computed output values.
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

    for strand_ids in (negative_ids, positive_ids):
        current_cluster = None
        cluster_coords = None  # union of seq_data_coords for current cluster (maintained incrementally)
        deferred = []  # (index, rec) pairs skipped due to coverage overlap
        fragment_cluster = False  # True when a deferred record subsumes cluster_coords
        parent_cluster_index = None

        for strand_i, rec in enumerate(strand_ids):
            if current_cluster is None:
                current_cluster = [rec]
                current_indices = set(rec.ids)
                fragment_cluster = False
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                # If the seed already covers most of the reference model
                # (e.g. an intronless gene), treat it as having found its
                # scaffold so that coverage-failed records trigger a break
                # instead of being deferred as alt-splice candidates.
                seed_ref_coverage = (
                    len(rec.seq_data_coords.intersection(ref_coords))
                    / median_ref_length
                )
                found_main_scaffold = seed_ref_coverage >= req_seq_coverage
                continue

            passed = False
            passed_direction = None
            failed_due_to_coverage = False
            current_rec = current_cluster[-1]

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
                parent_cluster_index = None
                before_cluster_count = len(clusters)
                candidate_parent_cluster_index = cluster_index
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
                if len(clusters) > before_cluster_count:
                    parent_cluster_index = candidate_parent_cluster_index
                # Replay deferred records from the previous cluster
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
                    primary_module_coords=set(max(list(current_cluster) + [r for _, r in deferred], key=lambda r: len(r.seq_data_coords)).seq_data_coords) if (current_cluster or deferred) else None,
                )
                deferred = []
                # start a new cluster at rec (rec is still a valid joining hit)
                current_cluster = [rec]
                current_indices = set(rec.ids)
                fragment_cluster = False
                seed_ref_coverage = (
                    len(rec.seq_data_coords.intersection(ref_coords))
                    / median_ref_length
                )
                found_main_scaffold = seed_ref_coverage >= req_seq_coverage
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                continue
            # ---- end wall enforcement ----

            # Forced pairs is a hard override: allows a pass regardless of other heuristics.
            forced_pair_match = (
                current_rec.header in forced_pairs
                and rec.header == forced_pairs[current_rec.header]
            ) or (
                rec.header in forced_pairs
                and current_rec.header == forced_pairs[rec.header]
            )

            # Strand must match for heuristic clustering path
            if rec.strand == current_rec.strand and not forced_pair_match:
                cluster_distance = get_min_distance(current_indices, rec.ids)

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

                        if candidate_overlap >= max_candidate_overlap:
                            fail_coverage = True
                        elif (
                            new_fraction < min_new_fraction
                            or new_coverage < min_new_coverage
                        ):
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
                            if max(ov_vs_rec, ov_vs_member) >= max_candidate_overlap:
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

                        if (
                            rec.start == current_rec.start
                            and rec.end == current_rec.end
                        ):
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
                                        continue

                            if "_A" in rec.node or "_B" in rec.node:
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
                                    passed = True
                                    passed_direction = this_direction
                                elif rec.strand == "-" and len(current_cluster) > 1:
                                    for member in current_cluster[:-1]:
                                        mem_overlap = get_overlap(
                                            rec.start,
                                            rec.end,
                                            member.start,
                                            member.end,
                                            -(max_gap) + 1,
                                        )
                                        if not mem_overlap:
                                            continue
                                        alt_dir = determine_direction(
                                            rec.start,
                                            rec.end,
                                            member.start,
                                            member.end,
                                            current_direction,
                                        )
                                        if alt_dir:
                                            passed = True
                                            passed_direction = alt_dir
                                            break
                    else:
                        failed_due_to_coverage = True

            # Forced-pairs override (but walls already handled above as hard breaks)
            if forced_pair_match:
                passed = True
                passed_direction = current_direction

            # If the cluster is built on a pseudogenic scaffold
            # fragment, force-defer passing records so they pair
            # with the real scaffold in replay instead.
            if passed and fragment_cluster:
                passed = False
                failed_due_to_coverage = True

            if passed:
                current_cluster.append(rec)
                current_indices.update(rec.ids)
                cluster_coords.update(rec.seq_data_coords)

                if passed_direction != "bi":
                    current_direction = passed_direction

                # Detect scaffold exons: records whose data does not
                # heavily overlap the first cluster member (the module).
                if not found_main_scaffold:
                    seed_data = current_cluster[0].seq_data_coords
                    join_ov = rec.seq_data_coords.intersection(seed_data)
                    if len(join_ov) / max(1, len(rec.seq_data_coords)) < max_candidate_overlap:
                        found_main_scaffold = True
            elif failed_due_to_coverage:
                # If scaffolds have already been collected, a coverage-
                # failed record (a module from the next gene copy) means
                # the scaffold region cannot extend any further.  Break
                # instead of deferring.
                #
                # Exception: if the candidate itself has high reference
                # coverage it is likely an alt-splice scaffold for the
                # same gene, not the start of the next copy.  Defer it
                # so replay can build a sub-cluster for it.
                rec_ref_coverage = (
                    len(rec.seq_data_coords.intersection(ref_coords))
                    / median_ref_length
                )
                if found_main_scaffold and rec_ref_coverage < req_seq_coverage:
                    failed_due_to_coverage = False
                else:
                    # The candidate overlaps too much with the current cluster
                    # but this does NOT mean the cluster chain has ended.
                    # Defer this record for replay; add its IDs to bridge the
                    # distance chain so downstream records remain reachable.

                    # If the cluster is a single record and the deferred
                    # record covers nearly all of it while being strictly
                    # larger, the cluster seed is a fragment.  Replace it
                    # with the better record so the cluster can extend
                    # properly.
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
                            continue

                    deferred.append((strand_i, rec))
                    current_indices.update(rec.ids)
                    # If the deferred record's data is a superset of the
                    # current cluster's data, the cluster is built on a
                    # pseudogenic fragment.  Force-defer subsequent records
                    # so they pair with the real scaffold in replay instead.
                    if (
                        not fragment_cluster
                        and cluster_coords.issubset(rec.seq_data_coords)
                    ):
                        fragment_cluster = True

            # Cluster break: finalize current cluster and start a new one.
            if not passed and not failed_due_to_coverage:
                parent_cluster_index = None
                before_cluster_count = len(clusters)
                candidate_parent_cluster_index = cluster_index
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
                if len(clusters) > before_cluster_count:
                    parent_cluster_index = candidate_parent_cluster_index
                # Replay deferred records from the previous cluster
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
                    primary_module_coords=set(max(list(current_cluster) + [r for _, r in deferred], key=lambda r: len(r.seq_data_coords)).seq_data_coords) if (current_cluster or deferred) else None,
                )
                deferred = []

                current_cluster = [rec]
                current_indices = set(rec.ids)
                fragment_cluster = False
                seed_ref_coverage = (
                    len(rec.seq_data_coords.intersection(ref_coords))
                    / median_ref_length
                )
                found_main_scaffold = seed_ref_coverage >= req_seq_coverage
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)

        if current_cluster:
            parent_cluster_index = None
            before_cluster_count = len(clusters)
            candidate_parent_cluster_index = cluster_index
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
            if len(clusters) > before_cluster_count:
                parent_cluster_index = candidate_parent_cluster_index

        # Replay any remaining deferred records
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
            primary_module_coords=set(max(list(current_cluster) + [r for _, r in deferred], key=lambda r: len(r.seq_data_coords)).seq_data_coords) if (current_cluster or deferred) else None,
        )

    # ---- Deduplicate clusters ----
    # Replay can produce clusters whose node sets are strict subsets
    # of other clusters (e.g. a deferred scaffold picks up a module
    # that already appears in a fuller cluster).  Remove subsets,
    # keeping the larger cluster.  Also remove exact duplicates.
    if len(clusters) > 1:
        # Sort largest first so we check subsets against bigger clusters
        indexed = list(enumerate(clusters))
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
            if csv_data is not None:
                csv_data[:] = [csv_data[i] for i in sorted(keep) if i < len(csv_data)]

    if output_csv:
        return clusters, kicks, csv_data
