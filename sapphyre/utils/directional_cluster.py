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
    Returns:
    -------
        Any: Computed result for finalize cluster.
    """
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
                f"{gene},{cluster_index},{len(current_cluster)},{cluster_coverage},"
                f"{ambiguous_positions},{ambiguous_fraction},{'; '.join(nodes)}"
            )

        return cluster_index + 1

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
                f"{gene},{cluster_index},1,{cluster_coverage},0,0.0,{'; '.join(nodes)}"
            )

        return cluster_index + 1

    kicks.add(only_rec.node)
    return cluster_index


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
    high_coverage_seq=0.66,
    high_overlap=0.9,
    fragment_ratio=0.90,
    conflict_overlap=0.70,
    wall_positions=None,
):
    """Cluster ids by overlap/direction/id distance rules.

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
        high_coverage_seq (Any): Fraction/ratio used for high coverage seq.
        high_overlap (Any): Value for high overlap.
        fragment_ratio (Any): Fraction/ratio used for fragment ratio.
        conflict_overlap (Any): Value for conflict overlap.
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
        key=lambda x: (
            x.get_first_id(),
            (x.genomic_start if x.genomic_start is not None else x.start),
        ),
    )
    positive_ids = sorted(
        [x for x in ids if x.strand == "+"],
        key=lambda x: (
            x.get_first_id(),
            (x.genomic_start if x.genomic_start is not None else x.start),
        ),
    )

    csv_data = [] if output_csv else None
    cluster_index = 0

    for strand_ids in (negative_ids, positive_ids):
        current_cluster = None
        cluster_coords = None  # union of seq_data_coords for current cluster (maintained incrementally)

        for rec in strand_ids:
            if current_cluster is None:
                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)
                continue

            passed = False
            passed_direction = None
            current_rec = current_cluster[-1]

            # ---- NEW: wall enforcement (hard break) ----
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
                # start a new cluster at rec (rec is still a valid joining hit)
                current_cluster = [rec]
                current_indices = set(rec.ids)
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
                    seq_coverage = (
                        len(rec.seq_data_coords.intersection(ref_coords))
                        / median_ref_length
                    )
                    fail_coverage = False

                    if cluster_coords and rec.seq_data_coords:
                        intersection = cluster_coords.intersection(rec.seq_data_coords)
                        denom = min(len(cluster_coords), len(rec.seq_data_coords))
                        overlap_frac = len(intersection) / max(1, denom)

                        if overlap_frac >= conflict_overlap:
                            fail_coverage = True

                    # Suppress high-coverage umbrella contigs that only weakly match
                    # the immediately adjacent sequence in the current cluster.
                    if not fail_coverage:
                        current_seq_coverage = (
                            len(current_rec.seq_data_coords.intersection(ref_coords))
                            / median_ref_length
                        )
                        high_cov_pair = (
                            seq_coverage >= high_coverage_seq
                            or current_seq_coverage >= high_coverage_seq
                        )
                    else:
                        high_cov_pair = False

                    if high_cov_pair:
                        shared_cols = current_rec.seq_data_coords.intersection(
                            rec.seq_data_coords
                        )
                        if len(shared_cols) >= 5:
                            matches = sum(
                                1
                                for col in shared_cols
                                if rec.seq[col] == current_rec.seq[col]
                            )
                            overlap_identity = matches / len(shared_cols)
                            if overlap_identity < 0.35:
                                fail_coverage = True

                    # High overlap suppression for high coverage sequences
                    if seq_coverage >= high_coverage_seq:
                        denom = max(len(cluster_coords), len(rec.seq_data_coords))
                        if denom:
                            seq_cluster_overlap = (
                                len(cluster_coords.intersection(rec.seq_data_coords))
                                / denom
                            )
                            if seq_cluster_overlap > high_overlap:
                                fail_coverage = True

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

            # Forced-pairs override (but walls already handled above as hard breaks)
            if forced_pair_match:
                passed = True
                passed_direction = current_direction

            if passed:
                current_cluster.append(rec)
                current_indices.update(rec.ids)
                cluster_coords.update(rec.seq_data_coords)

                if passed_direction != "bi":
                    current_direction = passed_direction
            else:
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

                current_cluster = [rec]
                current_indices = set(rec.ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
                cluster_coords = set(rec.seq_data_coords)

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
            )

    if output_csv:
        return clusters, kicks, csv_data
    return clusters, kicks, None
