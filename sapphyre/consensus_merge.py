"""Merges all sequences per taxa into single sequence in each gene.

PyLint 9.61/10
"""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import makedirs, path, listdir
from shutil import rmtree
from statistics import median

from msgspec import Struct
from sapphyre_tools import find_index_pair, get_overlap
from .utils.common import is_genome_by_flag
from .utils.directional_cluster import cluster_ids, quick_rec


from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.core import iter_queue, printv
from .utils.parsers import parse_fasta, write_fasta

IUPAC_COMBINATIONS = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "AG": "R",
    "CT": "Y",
    "CG": "S",
    "AT": "W",
    "GT": "K",
    "AC": "M",
    "CGT": "B",
    "AGT": "D",
    "ACT": "H",
    "ACG": "V",
    "ACGT": "N",
}


def get_IUPAC(combination_set):
    """Return iupac.

    Args:
    ----
        combination_set (Any): Value for combination set.
    Returns:
    -------
        Any: Computed result for get IUPAC.
    """
    return IUPAC_COMBINATIONS.get(
        "".join(sorted(c for c in combination_set if c != "-")), "N"
    )


def make_nt(aa_gene):
    """Build NT.

    Args:
    ----
        aa_gene (Any): Value for aa gene.
    Returns:
    -------
        Any: Computed result for make nt.
    """
    return aa_gene.replace(".aa.", ".nt.")


def expand_region(original: tuple, expansion: tuple) -> tuple:
    """Expands two (start, end) tuples to cover the entire region.

    Args:
    ----
        original (tuple): tuple value for original.
        expansion (tuple): tuple value for expansion.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    start = min(original[0], expansion[0])
    end = max(original[1], expansion[1])
    return start, end


def disperse_into_overlap_groups(taxa_pair: list, min_overlap: int = 3) -> list[tuple]:
    """Splits list of (header,sequence) into overlap based groups.

    Args:
    ----
        taxa_pair (list): list value for taxa pair.
    Returns:
    -------
        list[tuple]: Computed result for disperse into overlap groups.
    """
    result = []
    current_group = []
    current_region = None

    for sequence in taxa_pair:
        if (
            current_region is None
            or get_overlap(
                sequence.start, sequence.end, current_region[0], current_region[1], min_overlap
            )
            is None
        ):
            if current_group:
                result.append(current_group)
            current_region = (sequence.start, sequence.end)
            current_group = [sequence]
        else:
            current_group.append(sequence)
            current_region = expand_region(
                current_region, (sequence.start, sequence.end)
            )

    if current_group:
        result.append(current_group)

    return result


class Node(Struct):
    header: str
    node: str
    sequence: str
    count: int
    start: int
    end: int

    def clone(self):
        """Return a copy of this node.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for clone.
        """
        return Node(
            self.header, self.node, self.sequence, self.count, self.start, self.end
        )


def get_header_parts(nodes):
    """Return header parts.

    Args:
    ----
        nodes (Any): Value for nodes.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    node_part = "&&".join(node.node for node in nodes)
    ref_part = Counter(node.header.split("|")[1] for node in nodes).most_common(1)[0][0]
    return node_part, ref_part, nodes[0].header.split("|")[2]


def get_node_gff_info(node: str, node_to_gff_data: dict):
    """Return `(parent, start, end, strand)` for a node, with fallbacks.

    Args:
    ----
        node (str): Node header token (with or without `NODE_`).
        node_to_gff_data (dict): Mapping from node ids to gff tuple data.
    Returns:
    -------
        tuple: Parent, start, end, strand (or None values if missing).
    """
    normalized = node.replace("NODE_", "").strip()
    lookup_keys = [normalized]
    if "&&" in normalized:
        lookup_keys.extend(part.strip() for part in normalized.split("&&") if part.strip())

    seen = set()
    for key in lookup_keys:
        if key in seen:
            continue
        seen.add(key)
        gff_data = node_to_gff_data.get(key)
        if gff_data is None and "_" in key:
            gff_data = node_to_gff_data.get(key.split("_", 1)[0])
        if gff_data is None:
            continue
        parent = gff_data[0]
        start = int(gff_data[1])
        end = int(gff_data[2]) if len(gff_data) >= 3 else None
        strand = gff_data[3] if len(gff_data) >= 4 else None
        return parent, start, end, strand

    return None, None, None, None


def get_group_gff_coords_and_strand(nodes: list[Node], node_to_gff_data: dict) -> tuple[str, str]:
    """Compute merged genomic coordinate span and strand from grouped nodes.

    Args:
    ----
        nodes (list[Node]): Nodes participating in a merge.
        node_to_gff_data (dict): Mapping from node ids to gff tuple data.
    Returns:
    -------
        tuple[str, str]: `start-end` span and strand symbol.
    """
    starts = []
    ends = []
    strands = Counter()

    for node in nodes:
        _, start, end, strand = get_node_gff_info(node.node, node_to_gff_data)
        if start is None:
            continue
        starts.append(start)
        if end is not None:
            ends.append(end)
        if strand in {"+", "-"}:
            strands[strand] += 1

    if not starts:
        return "0-0", "+"

    gff_start = min(starts)
    gff_end = max(ends) if ends else max(starts)
    gff_strand = "+" if strands["+"] >= strands["-"] else "-"
    return f"{gff_start}-{gff_end}", gff_strand


def do_consensus(nodes, threshold):
    """Run consensus.

    Args:
    ----
        nodes (Any): Value for nodes.
        threshold (Any): Threshold used for threshold.
    Returns:
    -------
        Any: Computed result for do consensus.
    """
    if not nodes:
        return ""

    length = len(nodes[0].sequence)
    consensus_sequence = []
    cand_coverage = {}

    for i in range(length):
        counts = {}

        for node in nodes:
            if i >= node.start and i < node.end:
                counts.setdefault(node.sequence[i], 0)
                counts[node.sequence[i]] += node.count

        if not counts:
            consensus_sequence.append("-")
            cand_coverage[i] = 0
            continue

        total_count = sum(counts.values())
        cand_coverage[i] = total_count

        # Check if gaps are dominant
        gap_count = counts.get("-", 0)
        if gap_count / total_count > 0.5:
            consensus_sequence.append("-")
            continue

        # Determine the most common nucleotide (excluding gaps for consensus)
        filtered_counts = {nt: count for nt, count in counts.items() if nt != "-"}
        max_count_filtered = max(filtered_counts.values(), default=0)

        if max_count_filtered / total_count > threshold:
            consensus_sequence.append(max(filtered_counts, key=filtered_counts.get))
        else:
            key_set = set(filtered_counts.keys())
            if len(key_set) == 1:
                consensus_sequence.append(key_set.pop())
            else:
                consensus_sequence.append("X")

    return "".join(consensus_sequence)


def detect_ambig_with_gaps(nodes, gap_percentage=0.25):
    """Identify ambiguous regions where gap-heavy columns cluster.

    Args:
    ----
        nodes (Any): Value for nodes.
        gap_percentage (Any): Fraction/ratio used for gap percentage.
    Returns:
    -------
        Any: Computed result for detect ambig with gaps.
    """
    if not nodes:
        return []

    length = len(nodes[0].sequence)
    indices = []
    prev_indx_target_or_internal_gap = False

    for i in range(length):

        counts = {}

        for node in nodes:
            if i >= node.start and i < node.end:
                counts.setdefault(node.sequence[i], 0)
                counts[node.sequence[i]] += node.count

        if not counts:
            continue

        if (
            prev_indx_target_or_internal_gap
            and "-" in counts
            and len(counts.keys()) == 1
        ):
            indices.append((i, False))
            prev_indx_target_or_internal_gap = True
            continue

        prev_indx_target_or_internal_gap = False

        total_count = sum(counts.values())

        if "-" in counts and len(counts.keys()) > 1:
            if counts["-"] / total_count >= gap_percentage:
                indices.append((i, True))
                prev_indx_target_or_internal_gap = True

    if not indices:
        return []

    flag_start = None
    flag_end = None
    flag_regions = []

    start = None
    end = None

    regions = []

    # print(indices)

    for index, flag in indices:
        if flag:
            if flag_start is None:
                flag_start = index
                flag_end = index
            elif flag_end + 1 == index:
                flag_end = index
            else:
                flag_regions.append((flag_start, flag_end))
                flag_start = index
                flag_end = index

        elif flag_end is not None:
            flag_regions.append((flag_start, flag_end))
            flag_start = None
            flag_end = None

        if start is None:
            start = index
            end = index
        elif end + 1 == index:
            end = index
        else:
            regions.append(((start, end), flag_regions))
            start = None
            end = None
            flag_regions = []

    if start is not None:
        if flag_start is not None:
            flag_regions.append((flag_start, flag_end))
        regions.append(((start, end), flag_regions))

    return regions


class Consensus_merge:
    def __init__(
        self,
        aa_gene_input,
        nt_gene_input,
        aa_gene_output,
        nt_gene_output,
        is_genome,
        is_gfm,
        compress,
        debug,
        threshold,
        req_seq_coverage,
        cluster_max_distance,
        node_to_gff_data,
    ) -> None:
        """Initialize a Consensus_merge instance.

        Args:
        ----
            aa_gene_input (Any): Value for aa gene input.
            nt_gene_input (Any): Value for nt gene input.
            aa_gene_output (Any): Value for aa gene output.
            nt_gene_output (Any): Value for nt gene output.
            is_genome (Any): Boolean flag controlling whether to genome.
            is_gfm (Any): Boolean flag controlling whether to gfm.
            compress (Any): Whether to gzip-compress output files.
            debug (Any): Debug level.
            threshold (Any): Threshold used for threshold.
            req_seq_coverage (Any): Fraction/ratio used for req seq coverage.
            cluster_max_distance (Any): Value for cluster max distance.
            node_to_gff_data (Any): Value for node to gff data.
        Returns:
        -------
            None: None.
        """
        self.aa_gene_input = aa_gene_input
        self.nt_gene_input = nt_gene_input

        self.aa_gene_output = aa_gene_output
        self.nt_gene_output = nt_gene_output

        self.compress = compress
        self.debug = debug

        self.threshold = threshold
        self.is_gfm = is_gfm
        self.is_genome = is_genome
        self.req_seq_coverage = req_seq_coverage
        self.cluster_max_distance = cluster_max_distance
        self.node_to_gff_data = node_to_gff_data

        self.jobs_queue = None
        self.results_queue = None

    def do_threaded(self, index):
        """Run threaded.

        Args:
        ----
            index (Any): Worker index used for tracking progress.
        Returns:
        -------
            Any: Computed result for do threaded.
        """
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            self.results_queue.put(self.do_gene(*queue_entry))
        return index

    def do_gene(self, aa_gene, nt_gene, consecutive_nodes):
        """Run gene.

        Args:
        ----
            aa_gene (Any): Value for aa gene.
            nt_gene (Any): Value for nt gene.
            consecutive_nodes (Any): Value for consecutive nodes.
        Returns:
        -------
            Any: Computed result for do gene.
        """
        raw_gene = aa_gene.split(".")[0]
        # print("Doing:",raw_gene)

        aa_gene_path = path.join(self.aa_gene_input, aa_gene)
        nt_gene_path = path.join(self.nt_gene_input, nt_gene)

        nt_seqs = parse_fasta(nt_gene_path)
        aa_seqs = parse_fasta(aa_gene_path)

        aa_out = []
        aa_candidates = []
        reference_cluster_data = set()
        ref_lengths = []
        for header, seq in aa_seqs:
            if header.endswith("."):
                start, end = find_index_pair(seq, "-")
                ref_lengths.append(len(seq) - seq.count("-"))
                for i in range(start, end):
                    if i not in reference_cluster_data and seq[i] != "-":
                        reference_cluster_data.add(i)
                aa_out.append((header, seq))
            else:
                fields = header.split("|")
                count = int(fields[5])
                aa_candidates.append(
                    Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                )

        nt_out = []
        candidates = []
        move_log = []
        cluster_coords = []
        merged_aa_nodes = set()
        for header, seq in nt_seqs:
            if header.endswith("."):
                nt_out.append((header, seq))
            else:
                fields = header.split("|")
                count = int(fields[5])
                candidates.append(
                    Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                )

        this_cluster_csv = []
        if not self.is_gfm:
            final_clusters = [None]
        else:
            ids = []
            for node in aa_candidates:
                parent, genomic_start, _, _ = get_node_gff_info(
                    node.node, self.node_to_gff_data
                )
                if parent is None or genomic_start is None:
                    raise KeyError(f"Missing GFF data for node: {node.node}")
                ids.append(
                    quick_rec(
                        node.header,
                        int(node.header.split("|")[4]),
                        node.sequence,
                        node.start,
                        node.end,
                        genomic_start,
                        parent,
                    )
                )

            # build joining nodes split by strand from the actual ids we're clustering
            joining_nodes_by_strand = {"+": set(), "-": set()}
            for rec in ids:
                if rec.strand in ("+", "-"):
                    joining_nodes_by_strand[rec.strand].add(
                        rec.node.replace("NODE_", "")
                    )

            # walls per strand: for '+' clustering, anything NOT hit on '+' is a wall (including '-' hits)
            wall_positions = defaultdict(lambda: {"+": [], "-": []})
            for node, gff_info in self.node_to_gff_data.items():
                parent = gff_info[0]
                start = gff_info[1]
                if node not in joining_nodes_by_strand["+"]:
                    wall_positions[parent]["+"].append(start)
                if node not in joining_nodes_by_strand["-"]:
                    wall_positions[parent]["-"].append(start)

            # sort for bisect in _has_wall_between
            for parent in wall_positions:
                wall_positions[parent]["+"].sort()
                wall_positions[parent]["-"].sort()

            max_gap_size = round(
                len(aa_candidates[0].sequence) * 0.3
            )  # 0.3 of MSA length

            clusters, _, this_cluster_csv = cluster_ids(
                aa_gene,
                ids,
                self.cluster_max_distance,
                max_gap_size,
                reference_cluster_data,
                median(ref_lengths),
                output_csv=True,
                req_seq_coverage=0,
                wall_positions=wall_positions,  # <-- NEW
            )

            if clusters:
                # Apply post-clustering coverage filter (-cmc). `cluster_ids` has returned
                # different tuple shapes across versions. Common shapes include:
                #   (nodes, coords, coverage)
                #   (nodes, coords, total_nodes, coverage)
                # This script should filter by the *coverage* field, so we defensively extract it.
                def _cluster_cov(c):
                    # Prefer the 4th element if present (nodes, coords, total_nodes, coverage)
                    """Cluster cov.

                    Args:
                    ----
                        c (Any): Value for c.
                    Returns:
                    -------
                        Any: Computed result for  cluster cov.
                    """
                    if isinstance(c, (list, tuple)):
                        if len(c) >= 4:
                            try:
                                return float(c[3])
                            except Exception:
                                pass
                        # Otherwise try the 3rd element (nodes, coords, coverage)
                        if len(c) >= 3:
                            try:
                                return float(c[2])
                            except Exception:
                                pass
                        # Fallback: scan from the end for a float-like value
                        for v in reversed(c):
                            try:
                                return float(v)
                            except Exception:
                                continue
                    return 0.0

                filtered_clusters = [
                    c for c in clusters if _cluster_cov(c) >= self.req_seq_coverage
                ]
                cluster_coords = [c[1] for c in filtered_clusters]
                clusters = [c[0] for c in filtered_clusters]
                final_clusters = []
                for cluster in clusters:
                    sub_cluster = set()
                    previous_number = None

                    for node in cluster:
                        stripped_node = node.replace("NODE_", "")

                        if stripped_node in consecutive_nodes:
                            current_number = consecutive_nodes[stripped_node]
                            if (
                                previous_number is not None
                                and current_number != previous_number
                            ):
                                final_clusters.append(sub_cluster)
                                sub_cluster = set()
                            previous_number = current_number

                        sub_cluster.add(node)

                    if sub_cluster:
                        final_clusters.append(sub_cluster)

            if final_clusters is None:
                return raw_gene, [], cluster_coords, this_cluster_csv
        for cluster_set in final_clusters:
            aa_subset = [
                node
                for node in aa_candidates
                if (cluster_set is None or node.node in cluster_set)
            ]
            aa_subset.sort(key=lambda x: x.start)

            if self.is_gfm:
                aa_overlap_groups = [aa_subset]
            else:
                aa_min_overlap = 0 if self.is_genome else 3
                aa_overlap_groups = disperse_into_overlap_groups(
                    aa_subset, aa_min_overlap
                )

            final_aa_overlap_groups = [(group, "") for group in aa_overlap_groups]
            move_record = defaultdict(list)
            for group in aa_overlap_groups:
                gap_regions = detect_ambig_with_gaps(group)

                for gap_region, kmers in gap_regions:
                    for i in range(len(kmers) - 1, -1, -1):
                        if i - 1 < 0:
                            continue

                        kmer_right_start, kmer_right_end = kmers[i]
                        kmer_left_start, kmer_left_end = kmers[i - 1]

                        kmer_left_distance = kmer_left_end - kmer_left_start
                        kmer_right_distance = kmer_right_end - kmer_right_start

                        if kmer_left_distance != kmer_right_distance:
                            continue

                        # If sequence has overlap with the gap region, generate a flex consensus
                        # using the left kmer and check if right kmers should merge.
                        left_consensus = set()
                        check_again_for_right = []
                        for i, node in enumerate(group):
                            if (
                                get_overlap(
                                    node.start,
                                    node.end,
                                    gap_region[0],
                                    gap_region[1],
                                    0,
                                )
                                is not None
                            ):
                                kmer = "".join(
                                    c
                                    for c in node.sequence[
                                        kmer_left_start : kmer_left_end + 1
                                    ]
                                    if c != "-"
                                )
                                if kmer:
                                    left_consensus.add(kmer)
                                else:
                                    check_again_for_right.append(i)

                        for i in check_again_for_right:
                            node = group[i]

                            right_kmer = node.sequence[
                                kmer_right_start : kmer_right_end + 1
                            ].replace("-", "")
                            if right_kmer in left_consensus:

                                this_sequence = list(node.sequence)

                                for x, i in zip(
                                    range(kmer_right_start, kmer_right_end + 1),
                                    range(kmer_left_start, kmer_left_end + 1),
                                ):
                                    this_sequence[i] = this_sequence[x]
                                    this_sequence[x] = "-"
                                    move_record[node.header].append((i, x))

                                node.sequence = "".join(this_sequence)
                                node.start, node.end = find_index_pair(
                                    node.sequence, "-"
                                )
            candidates_subset = [
                node
                for node in candidates
                if (cluster_set is None or node.node in cluster_set)
            ]

            for node in candidates_subset:
                header = node.header
                moves = move_record[header]
                if moves:
                    seq = node.sequence
                    seq_as_triplets = [seq[i : i + 3] for i in range(0, len(seq), 3)]

                    for i, x in moves:
                        seq_as_triplets[i] = seq_as_triplets[x]
                        seq_as_triplets[x] = "---"

                    if self.debug:
                        move_log.append((header + "_Before", seq))
                        move_log.append((header + "_After", "".join(seq_as_triplets)))

                    seq = "".join(seq_as_triplets)
                    node.sequence = seq
                    node.start, node.end = find_index_pair(seq, "-")

            candidates_subset.sort(key=lambda x: x.start)

            if self.is_gfm:
                nt_overlap_groups = [candidates_subset]
            else:
                nt_min_overlap = 0 if self.is_genome else 9
                nt_overlap_groups = disperse_into_overlap_groups(
                    candidates_subset, nt_min_overlap
                )

            final_nt_overlap_groups = [(group, "") for group in nt_overlap_groups]

            ambig_fails = set()
            AMBIG_PERC = 0.15
            for group, tag in final_aa_overlap_groups:
                merge_nodes = [node for node in group]
                if not self.is_gfm:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_ref, old_taxa = get_header_parts(merge_nodes)
                if self.is_genome:
                    coords, strand = get_group_gff_coords_and_strand(
                        merge_nodes, self.node_to_gff_data
                    )
                    new_header = (
                        f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}{tag}|{coords}|{strand}"
                    )
                else:
                    total = sum(node.count for node in group)

                    new_header = (
                        f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}{tag}|{total}"
                    )

                new_seq = []

                cand_seq = do_consensus(group, self.threshold)
                ambig_percent = cand_seq.count("X") / (
                    len(cand_seq) - cand_seq.count("-")
                )
                if ambig_percent > AMBIG_PERC:
                    if self.debug == 1:
                        print(
                            f"Gene {raw_gene}: {new_node} failed with {ambig_percent:.2%} ambig percent"
                        )
                    ambig_fails.add(new_node)
                    for i in group:
                        formatted_header = i.header.rsplit("|", 2)
                        formatted_header = formatted_header[0]
                        aa_out.append((formatted_header, i.sequence))
                    continue

                aa_out.append((new_header, cand_seq))

                for n in group:
                    merged_aa_nodes.add(n.node.replace("NODE_", "").strip())
                if self.debug > 1:
                    for node in group:
                        aa_out.append((node.node, node.sequence))

            for group, tag in final_nt_overlap_groups:
                merge_nodes = [node for node in group]
                if not self.is_gfm:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_ref, old_taxa = get_header_parts(merge_nodes)

                if new_node in ambig_fails:
                    for i in group:
                        formatted_header = i.header.rsplit("|", 2)
                        formatted_header = formatted_header[0]
                        nt_out.append((formatted_header, i.sequence))
                    continue

                if self.is_genome:
                    coords, strand = get_group_gff_coords_and_strand(
                        merge_nodes, self.node_to_gff_data
                    )
                    new_header = (
                        f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}{tag}|{coords}|{strand}"
                    )
                else:
                    total = sum(node.count for node in group)

                    new_header = (
                        f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}{tag}|{total}"
                    )

                min_start = min(node.start for node in group)
                msa_end = len(group[0].sequence)
                node_max_end = max(node.end for node in group)

                out_seq = []

                # Step 2: Resolve each nucleotide column consistently, handling gaps appropriately
                for i in range(min_start, node_max_end):
                    column_counts = {"A": 0, "C": 0, "G": 0, "T": 0, "-": 0}
                    total_count = 0
                    for node in group:
                        if node.start <= i < node.end:
                            column_counts[node.sequence[i]] += node.count
                            total_count += node.count

                    # Determine if gaps are dominant

                    gap_percent = (
                        1 if total_count == 0 else column_counts["-"] / total_count
                    )
                    if gap_percent > 0.5:
                        out_seq.append("-")
                        continue

                    # Filter out nucleotides that are less than 10% of the total count (ignore gaps here)
                    filtered_counts = {
                        nt: count
                        for nt, count in column_counts.items()
                        if nt != "-" and count / total_count >= 0.1
                    }

                    # Most common nucleotide check after filtering
                    if filtered_counts:
                        most_common = Counter(filtered_counts).most_common(1)[0]
                        if (
                            most_common[1] / sum(filtered_counts.values())
                            > self.threshold
                        ):
                            out_seq.append(most_common[0])
                            continue

                        # Get the unique nucleotides after filtering
                        key_set = set(filtered_counts.keys())

                        # If there's only one unique nucleotide left, use it directly
                        if len(key_set) == 1:
                            out_seq.append(key_set.pop())
                        else:
                            # Use IUPAC code for the set of nucleotides
                            out_seq.append(get_IUPAC(key_set))
                    else:
                        # If no valid nucleotides remain after filtering, use a gap
                        out_seq.append("-")

                # Step 3: Construct the final consensus sequence
                new_seq = ("-" * min_start) + "".join(out_seq)
                new_seq = new_seq + ("-" * (msa_end - len(new_seq)))
                nt_out.append((new_header, new_seq))

        if nt_out:
            write_fasta(path.join(self.nt_gene_output, nt_gene), nt_out, self.compress)
            write_fasta(path.join(self.aa_gene_output, aa_gene), aa_out, self.compress)

        return raw_gene, move_log, cluster_coords, this_cluster_csv, merged_aa_nodes


def do_folder(input_folder, args):
    """Run folder.

    Args:
    ----
        input_folder (Any): Directory containing input.
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    alternative_gene_finding_mode = not args.gene_finding_mode in {
        "normal",
        "map",
        "mapreads",
    }
    print("Processing:", input_folder)

    if args.gene_finding_mode == "prokka":
        aa_gene_input = path.join(input_folder, "coverage", "pass", "aa")
        nt_gene_input = path.join(input_folder, "coverage", "pass", "nt")
        if not path.exists(aa_gene_input):
            aa_gene_input = path.join(input_folder, "align")
            nt_gene_input = path.join(input_folder, "nt_aligned")
    else:
        for p_folder in [
            "recovered",
            "internal",
            "excise",
            "resolve",
            "clusters",
            "hmmfilter",
            "blosum",
        ]:
            p_path = path.join(input_folder, "outlier", p_folder)
            if not path.exists(p_path):
                p_path = None
            else:
                break

        if p_path is None:
            printv("ERROR: Outlier folder not found.", args.verbose, 0)
            return False

        aa_gene_input = path.join(p_path, "aa")
        nt_gene_input = path.join(p_path, "nt")

    is_genome = is_genome_by_flag(input_folder)

    aa_gene_output = path.join(input_folder, "merge", "aa")
    nt_gene_output = path.join(input_folder, "merge", "nt")

    if path.exists(aa_gene_output):
        rmtree(aa_gene_output)
    if path.exists(nt_gene_output):
        rmtree(nt_gene_output)

    makedirs(aa_gene_output)
    makedirs(nt_gene_output)

    gff_consecutive_genes = defaultdict(dict)
    expected_gff_path = path.join(input_folder, "coords", args.orthoset + "_coords.gff")
    if alternative_gene_finding_mode:
        resolve_gff_path = path.join(
            input_folder, "outlier", "resolve", f"{args.orthoset}_resolve_coords.gff"
        )
        if path.exists(resolve_gff_path):
            expected_gff_path = resolve_gff_path
        else:
            resolve_gff_path = path.join(
                input_folder, "outlier", "excise", f"{args.orthoset}_splice_coords.gff"
            )  # TODO BANDAID REMOVE
            if path.exists(resolve_gff_path):
                expected_gff_path = resolve_gff_path
    gff_data = {}
    gff_parents = {}
    gff_result = defaultdict(list)
    node_to_gff_data = {}
    if is_genome:
        if alternative_gene_finding_mode:
            current_group_index = 0
            current_gene = ""

        with open(expected_gff_path) as fp:
            for line in fp:
                fields = line.strip().split("\t")
                if line.startswith("#"):
                    if line.startswith("##sequence-region"):
                        gff_parents[fields[1]] = line
                    continue
                if len(fields) < 9:
                    continue
                attributes = fields[8]
                strand = fields[6]

                # Extract Name (group ID) and Parent (gene)
                name = attributes.split("Name=")[1].split(";")[0]
                gene = attributes.split("Parent=")[1].split(";")[0]

                parent = fields[0]
                start = fields[3]
                end = fields[4]

                node_to_gff_data[name] = parent, int(start), int(end), strand

                if alternative_gene_finding_mode:
                    gff_data[name] = parent, int(start), int(end), strand
                    gff_result[parent].append((int(start), line.strip()))

                    # Detect gene change
                    if gene != current_gene:
                        current_gene = gene
                        current_group_index += 1  # Reset group index for new gene

                    gff_consecutive_genes[gene][name] = current_group_index

    consensus_merge = Consensus_merge(
        aa_gene_input,
        nt_gene_input,
        aa_gene_output,
        nt_gene_output,
        is_genome,
        alternative_gene_finding_mode,
        args.compress,
        args.debug,
        args.consensus_threshold,
        args.cluster_min_coverage,
        args.cluster_max_distance,
        node_to_gff_data,
    )

    logs = []
    if args.processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()

        for aa_gene in listdir(aa_gene_input):
            nt_gene = make_nt(aa_gene)

            gene_name = aa_gene.split(".")[0]

            this_gff_consecutive_genes = gff_consecutive_genes.get(gene_name, {})

            jobs_queue.put((aa_gene, nt_gene, this_gff_consecutive_genes))

        for _ in range(args.processes):
            jobs_queue.put(None)

        consensus_merge.jobs_queue = jobs_queue
        consensus_merge.results_queue = results_queue

        with Pool(args.processes) as pool:
            pool.map(consensus_merge.do_threaded, range(args.processes), chunksize=1)

        logs = iter_queue(results_queue)
    else:
        for aa_gene in listdir(aa_gene_input):
            nt_gene = make_nt(aa_gene)

            gene_name = aa_gene.split(".")[0]

            this_gff_consecutive_genes = gff_consecutive_genes.get(gene_name, {})

            logs.append(
                consensus_merge.do_gene(aa_gene, nt_gene, this_gff_consecutive_genes)
            )

    taxa = path.basename(input_folder)
    gene_to_cluster_coords = defaultdict(list)
    log_distances = []
    this_cluster_csv = []
    log_output = []
    gene_to_merged_aa_nodes = defaultdict(set)

    for gene, log, clusters, cluster_csv, merged_aa_nodes in logs:
        gene_to_cluster_coords[gene].extend(clusters)
        if merged_aa_nodes:
            gene_to_merged_aa_nodes[gene].update(merged_aa_nodes)
        if cluster_csv:
            this_cluster_csv.extend(cluster_csv)

        if args.debug and log:
            log_output.extend(log)

    csv_log_output = path.join(input_folder, "merge", "merge_cluster.csv")
    if this_cluster_csv:
        with open(csv_log_output, "w") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
                "ambiguous_positions,ambiguous_fraction,nodes_in_cluster,genome,cluster_gff_start,cluster_gff_end\n"
            )
            for line in this_cluster_csv:
                as_fields = line.split(",")
                # Filter CSV to POST -cmc clusters in GFM
                if alternative_gene_finding_mode:
                    try:
                        cov = float(as_fields[3])
                    except Exception:
                        cov = 0.0
                    if cov < args.cluster_min_coverage:
                        continue
                nodes = [
                    n.replace("NODE_", "").strip()
                    for n in as_fields[-1].split("; ")
                    if n.strip()
                ]
                gene = as_fields[0].split(".")[0]
                cluster_index = as_fields[1]
                cluster_name = f"{gene}_clus_{cluster_index}"

                # If this cluster did not produce a merged AA output, do NOT annotate it as a gene in the GFF
                if not any(
                    n in gene_to_merged_aa_nodes.get(gene, set()) for n in nodes
                ):
                    lowest_start = None
                    highest_end = None
                    this_parent = None
                    for node in nodes:
                        gff_parent, gff_start, gff_end, gff_frame = gff_data[node]
                        if this_parent is None:
                            this_parent = gff_parent
                        if lowest_start is None or gff_start < lowest_start:
                            lowest_start = gff_start
                        if highest_end is None or gff_end > highest_end:
                            highest_end = gff_end
                    csv_fp.write(
                        line + f",{this_parent},{lowest_start},{highest_end}\n"
                    )
                    continue

                lowest_start = None
                highest_end = None
                this_parent = None

                for node in nodes:
                    gff_parent, gff_start, gff_end, gff_frame = gff_data[node]
                    gff_result[gff_parent].append(
                        (
                            gff_start,
                            f"{gff_parent}	Sapphyre	gene	{gff_start}	{gff_end}	.	{gff_frame}	. ID={cluster_name};Name={cluster_name};",
                        )
                    )

                    if this_parent is None:
                        this_parent = gff_parent

                    if lowest_start is None or gff_start < lowest_start:
                        lowest_start = gff_start

                    if highest_end is None or gff_end > highest_end:
                        highest_end = gff_end

                csv_fp.write(line + f",{this_parent},{lowest_start},{highest_end}\n")

    new_gff_output = path.join(input_folder, "merge", "merge_coords.gff")
    with open(new_gff_output, "w") as gff_fp:
        gff_fp.write("##gff-version	3\n")
        for parent, lines in gff_result.items():
            gff_fp.write(gff_parents[parent])
            lines.sort(key=lambda x: x[0])
            gff_fp.write("\n".join([i[1] for i in lines]))

    if args.cluster_log_output is not None:
        for gene_a, gene_b in combinations(gene_to_cluster_coords.keys(), 2):
            for cluster_a in gene_to_cluster_coords[gene_a]:
                for cluster_b in gene_to_cluster_coords[gene_b]:
                    # distance = get_min_distance(cluster_a, cluster_b)
                    # if distance > 100:
                    #     continue
                    overlap = get_overlap(
                        cluster_a[0], cluster_a[1], cluster_b[0], cluster_b[1], 1
                    )
                    if overlap is None:
                        continue
                    overlap_amount = overlap[1] - overlap[0]
                    log_distances.append(
                        (
                            f"{taxa},{gene_a},{cluster_a[0]}-{cluster_a[1]},{gene_b},{cluster_b[0]}-{cluster_b[1]},{overlap_amount}\n",
                            overlap_amount,
                        )
                    )

        if not path.exists(args.cluster_log_output):
            with open(path.join(args.cluster_log_output), "w") as f:
                f.write("Taxa,GeneA,RegionA,GeneB,RegionB,Overlap\n")

        with open(path.join(args.cluster_log_output), "a") as f:
            if log_distances:
                log_distances.sort(key=lambda x: x[1], reverse=True)
                for log, _ in log_distances:
                    f.write(log)


def main(args):
    """Run the consensus merge entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    global_time = TimeKeeper(KeeperMode.DIRECT)
    if not all(path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exists.", args.verbose, 0)
        return False
    for folder in args.INPUT:
        do_folder(folder, args)
    printv(f"Took {global_time.differential():.2f}s overall.", args.verbose, 0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre MergeOverlap"
    raise Exception(
        msg,
    )
