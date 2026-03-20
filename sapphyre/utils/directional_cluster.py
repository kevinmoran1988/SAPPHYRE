import os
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
        # ---- Pseudogene detection ----
        # If any two members overlap or are separated by < 21bp in
        # genomic space, there is no room for a real intron. This
        # indicates a frameshift or other pseudogenic disruption.
        # Tag the cluster but still output it.
        is_pseudogenic = False
        _MIN_INTRON = 21
        for i, rec_a in enumerate(current_cluster):
            if rec_a.genomic_start is None:
                continue
            for rec_b in current_cluster[i + 1:]:
                if rec_b.genomic_start is None:
                    continue
                if rec_a.parent != rec_b.parent:
                    continue
                # Estimate genomic end from data size (codons * 3).
                span_a = len(rec_a.seq_data_coords) * 3
                span_b = len(rec_b.seq_data_coords) * 3
                # Determine which is upstream.
                if rec_a.genomic_start <= rec_b.genomic_start:
                    end_a = rec_a.genomic_start + span_a
                    gap = rec_b.genomic_start - end_a
                else:
                    end_b = rec_b.genomic_start + span_b
                    gap = rec_a.genomic_start - end_b
                if gap < _MIN_INTRON:
                    is_pseudogenic = True
                    break
            if is_pseudogenic:
                break
        # ---- end pseudogene detection ----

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
        pseudo_tag = "Pseudogenic" if is_pseudogenic else ""
        if csv_list is not None:
            csv_list.append(
                f"{gene},{cluster_index},{len(current_cluster)},{cluster_coverage},"
                f"{ambiguous_positions},{ambiguous_fraction},{'; '.join(nodes)},{pseudo_tag}"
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
                f"{gene},{cluster_index},1,{cluster_coverage},0,0.0,{'; '.join(nodes)},"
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
    max_candidate_overlap=0.50,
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
                            and new_coverage < min_new_coverage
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
                            # If the member is tiny relative to the
                            # candidate (ov_vs_rec is low), this is a
                            # pseudogene fragment contained within a
                            # real module, not a paralog signal. Skip.
                            if ov_vs_rec < 0.20:
                                continue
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


if os.getenv("SAPPHYRE_ALT_SPLICE_CLUSTER") == "1":
    from . import alt_splice_cluster as _alt_splice_cluster

    ClusterRec = _alt_splice_cluster.ClusterRec
    determine_direction = _alt_splice_cluster.determine_direction
    quick_rec = _alt_splice_cluster.quick_rec
    node_to_components = _alt_splice_cluster.node_to_components
    node_to_ids = _alt_splice_cluster.node_to_ids
    get_min_distance = _alt_splice_cluster.get_min_distance
    cluster_ids = _alt_splice_cluster.cluster_ids
