from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
import re
from statistics import median
from msgspec import Struct
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    get_overlap,
    find_index_pair,
    is_same_kmer,
)
from ..utils.directional_cluster import cluster_ids, quick_rec

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import printv


def check_covered_bad_regions(
    consensus, min_ambiguous, ambig_char="X", max_distance=18
):
    """Check covered bad regions.

    Args:
    ----
        consensus (Any): Value for consensus.
        min_ambiguous (Any): Value for min ambiguous.
        ambig_char (Any): Value for ambig char.
        max_distance (Any): Value for max distance.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    x_indices = []
    current_group = []

    start, stop = find_index_pair(consensus, "X")

    for i, base in enumerate(consensus[start:stop], start):
        if base == ambig_char:
            x_indices.append(i)

    for num in x_indices:
        if not current_group:
            current_group.append(num)
        elif num - current_group[-1] <= max_distance:
            current_group.append(num)
        else:
            if len(current_group) >= min_ambiguous:
                return (current_group[0], current_group[-1] + 1)
            current_group = [num]

    if current_group:
        if len(current_group) >= min_ambiguous:
            return (current_group[0], current_group[-1] + 1)

    return None, None


class NODE(Struct):
    header: str
    frame: int
    sequence: str
    nt_sequence: str
    start: int
    end: int
    children: list

    def extend(self, node_2, overlap_coord):
        """
        Merges two nodes together, extending the current node to include the other node.
        Merges only occur if the overlapping kmer is a perfect match.

        Args:
        ----
            node_2 (NODE): The node to be merged into the current node
            overlap_coord (int): The index of the first matching character in the overlapping kmer
        Returns:
        -------
            None
        """
        # If node_2 is contained inside self
        if node_2.start >= self.start and node_2.end <= self.end:
            self.sequence = (
                self.sequence[: overlap_coord // 3]
                + node_2.sequence[overlap_coord // 3 : node_2.end]
                + self.sequence[node_2.end :]
            )

            self.nt_sequence = (
                self.nt_sequence[: overlap_coord // 3]
                + node_2.nt_sequence[overlap_coord // 3 : node_2.end * 3]
                + self.nt_sequence[node_2.end * 3 :]
            )

        # If node_2 contains self
        elif self.start >= node_2.start and self.end <= node_2.end:
            self.sequence = (
                node_2.sequence[: overlap_coord // 3]
                + self.sequence[overlap_coord // 3 : self.end]
                + node_2.sequence[self.end :]
            )

            self.nt_sequence = (
                node_2.nt_sequence[: overlap_coord // 3]
                + self.nt_sequence[overlap_coord // 3 : self.end * 3]
                + node_2.nt_sequence[self.end * 3 :]
            )

            self.start = node_2.start
            self.end = node_2.end
        # If node_2 is to the right of self
        elif node_2.start >= self.start:
            self.sequence = (
                self.sequence[: overlap_coord // 3]
                + node_2.sequence[overlap_coord // 3 :]
            )

            self.nt_sequence = (
                self.nt_sequence[: overlap_coord // 3]
                + node_2.nt_sequence[overlap_coord // 3 :]
            )

            self.end = node_2.end
        # If node_2 is to the left of self
        else:
            self.sequence = (
                node_2.sequence[: overlap_coord // 3]
                + self.sequence[overlap_coord // 3 :]
            )

            self.nt_sequence = (
                node_2.nt_sequence[: overlap_coord // 3]
                + self.nt_sequence[overlap_coord // 3 :]
            )

            self.start = node_2.start

        # Save node_2 and the children of node_2 to self
        self.children.append(node_2.header)
        self.children.extend(node_2.children)

    def clone(self):
        """Return a copy of this node.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for clone.
        """
        return NODE(
            self.header,
            self.frame,
            self.sequence,
            self.nt_sequence,
            self.start,
            self.end,
            self.children,
        )

    def contig_header(self):
        """Generates a header containg the contig node and all children nodes for debug.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for contig header.
        """
        contig_node = self.header.split("|")[3]
        children_nodes = "|".join([i.split("|")[3] for i in self.children])
        return f"CONTIG_{contig_node}|{children_nodes}"


def del_cols(sequence, columns, nt=False):
    """Mask (do not remove) specified columns.

    Args:
    ----
        sequence (Any): Value for sequence.
        columns (Any): Value for columns.
        nt (Any): Value for nt.
    Returns:
    -------
        Any: Computed result for del cols.
    """
    if not columns:
        return sequence

    # Ensure we don't iterate duplicates and we have fast membership
    cols = columns if isinstance(columns, (set, frozenset)) else set(columns)

    if nt:
        # Treat sequence as codons
        n_codons = len(sequence) // 3
        # Defensive: ignore columns outside range
        cols = [i for i in cols if 0 <= i < n_codons]
        if not cols:
            return sequence

        codons = [sequence[i : i + 3] for i in range(0, len(sequence), 3)]
        for i in cols:
            codons[i] = "---"
        return "".join(codons)

    # AA mode
    n = len(sequence)
    cols = [i for i in cols if 0 <= i < n]
    if not cols:
        return sequence

    seq = list(sequence)
    for i in cols:
        seq[i] = "-"
    return "".join(seq)


def get_coverage(aa_seqs, ref_avg_len):
    """Return coverage.

    Args:
    ----
        aa_seqs (Any): Value for aa seqs.
        ref_avg_len (Any): Value for ref avg len.
    Returns:
    -------
        Any: Computed result for get coverage.
    """
    data_cols = 0
    for i in range(len(aa_seqs[0])):
        for seq in aa_seqs:
            if seq[i] != "-":
                data_cols += 1
                break

    return data_cols / ref_avg_len


def calculate_split(
    node_a, node_b, overlapping_coords: tuple, ref_consensus: dict
) -> int:
    """O(L) version of calculate_split using prefix sums.

    Args:
    ----
        node_a (Any): Value for node a.
        node_b (Any): Value for node b.
        overlapping_coords (tuple): tuple value for overlapping coords.
        ref_consensus (dict): dict value for ref consensus.
    Returns:
    -------
        int: Computed result for calculate split.
    """
    overlap_start, overlap_end = overlapping_coords
    L = (
        overlap_end - overlap_start
    )  # note: end is exclusive in the original slicing logic

    # Edge cases
    if L <= 0:
        return overlap_start

    # Precompute per-position contribution if we choose node_a at position x
    # and if we choose node_b at position x
    contrib_a = [0] * L
    contrib_b = [0] * L

    seq_a = node_a.sequence
    seq_b = node_b.sequence

    # Build contrib arrays across [overlap_start .. overlap_end-1]
    for j, x in enumerate(range(overlap_start, overlap_end)):
        ra = ref_consensus[x]
        la = seq_a[x]
        lb = seq_b[x]

        # A contribution
        if la in ra:
            score = ra.count(la)
        else:
            score = -1
        if la == "-":
            score -= 1
        contrib_a[j] = score

        # B contribution
        if lb in ra:
            score = ra.count(lb)
        else:
            score = -1
        if lb == "-":
            score -= 1
        contrib_b[j] = score

    # Prefix sums
    pref_a = [0] * (L + 1)
    pref_b = [0] * (L + 1)
    for i in range(L):
        pref_a[i + 1] = pref_a[i] + contrib_a[i]
        pref_b[i + 1] = pref_b[i] + contrib_b[i]

    total_b = pref_b[L]

    # Scan resolve positions
    highest_score = -1
    highest_scoring_pos = overlap_start

    # IMPORTANT: we keep tie-breaking behavior (>= picks later position)
    # In original code i ranged overlap_start..overlap_end inclusive,
    # but the slicing uses overlap_end as exclusive, so the effective boundary
    # range is overlap_start..overlap_end.
    for i in range(overlap_start, overlap_end + 1):
        j = i - overlap_start  # boundary index in [0..L]
        score = pref_a[j] + (total_b - pref_b[j])

        if score >= highest_score:
            highest_score = score
            highest_scoring_pos = i

    return highest_scoring_pos


_MIN_CASSETTE_OVERLAP = 0.80
_MIN_INTRON_BP = 21


def _is_cassette_pair(node_a, node_b, node_to_gff_data):
    """Return True if two nodes are cassette exons (alt-splice variants).

    Cassette exons occupy the same MSA footprint (high reciprocal overlap
    in aligned data columns) but sit at distinct genomic positions on the
    same parent contig, separated by at least one intron length.
    Ambiguity between such pairs is genuine isoform variation and should
    not be resolved.
    """
    name_a = node_a.header.split("|")[3].replace("NODE_", "")
    name_b = node_b.header.split("|")[3].replace("NODE_", "")

    gff_a = node_to_gff_data.get(name_a)
    gff_b = node_to_gff_data.get(name_b)
    if gff_a is None or gff_b is None:
        return False

    parent_a, gpos_a = gff_a
    parent_b, gpos_b = gff_b

    if parent_a != parent_b:
        return False

    if abs(gpos_a - gpos_b) < _MIN_INTRON_BP:
        return False

    coords_a = {
        i for i, c in enumerate(node_a.sequence[node_a.start:node_a.end], node_a.start)
        if c != "-"
    }
    coords_b = {
        i for i, c in enumerate(node_b.sequence[node_b.start:node_b.end], node_b.start)
        if c != "-"
    }

    if not coords_a or not coords_b:
        return False

    overlap = len(coords_a & coords_b)
    smaller = min(len(coords_a), len(coords_b))
    return (overlap / smaller) >= _MIN_CASSETTE_OVERLAP


# TODO Make this a module
def log_resolved_consensus(
    gene: str,
    input_path: Path,
    output_path: Path,
    compress: bool,
    resolve_overlap_merge,
    resolve_overlap_ambig,
    resolve_region_overlap,
    resolve_consensus,
    resolve_maximum_depth,
    resolve_minimum_ambig,
    allowed_distance,
    node_to_gff_data,
):
    """Resolve ambiguous regions using consensus over cluster members.

    Args:
    ----
        gene (str): Gene identifier.
        input_path (Path): Input path.
        output_path (Path): Output path.
        compress (bool): Whether to gzip-compress output files.
        resolve_overlap_merge (Any): Value for resolve overlap merge.
        resolve_overlap_ambig (Any): Value for resolve overlap ambig.
        resolve_region_overlap (Any): Value for resolve region overlap.
        resolve_consensus (Any): Value for resolve consensus.
        resolve_maximum_depth (Any): Value for resolve maximum depth.
        resolve_minimum_ambig (Any): Value for resolve minimum ambig.
        allowed_distance (Any): Value for allowed distance.
        node_to_gff_data (Any): Value for node to gff data.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    log_output = []
    this_rescues = []
    trim_info = {}
    kept_nodes = set()

    aa_in = input_path.joinpath("aa", gene)
    aa_out = output_path.joinpath("aa", gene)

    nt_in = input_path.joinpath("nt", gene.replace(".aa.", ".nt."))
    nt_out = output_path.joinpath("nt", gene.replace(".aa.", ".nt."))

    x_positions = defaultdict(set)

    bp_count = lambda x: len(x) - x.count("-")

    raw_aa = list(parse_fasta(str(aa_in)))

    ref_lens = []
    aa_nodes = []
    reference_cluster_data = set()
    ref_consensus = defaultdict(list)
    for header, seq in raw_aa:
        if header.endswith("."):
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq[start:end], start):
                if bp != "-":
                    reference_cluster_data.add(i)
                ref_consensus[i].append(bp)

            ref_lens.append(bp_count(seq))
            continue

        aa_nodes.append(
            NODE(
                header,
                int(header.split("|")[4]),
                seq,
                None,
                *find_index_pair(seq, "-"),
                [],
            )
        )

    ref_avg_len = sum(ref_lens) / len(ref_lens)
    kicked_headers = set()

    ids = []

    raw_sequences = {
        header: del_cols(seq, x_positions[header], True)
        for header, seq in parse_fasta(str(nt_in))
    }
    for node in aa_nodes:
        nt_seq = raw_sequences[node.header]
        node.nt_sequence = nt_seq

    for node in aa_nodes:
        node_kmer = node.sequence[node.start : node.end]
        data_len = bp_count(node_kmer)
        if data_len < 10:
            log_output.append(f"Kicking {node.header} due to < 10 AA")
            kicked_headers.add(node.header)
            continue

        if node.header in kicked_headers:
            continue

        start, end = find_index_pair(node.sequence, "-")
        parent, genomic_start = node_to_gff_data[
            node.header.split("|")[3].replace("NODE_", "")
        ]
        ids.append(
            quick_rec(
                node.header,
                node.frame,
                node.sequence,
                start,
                end,
                genomic_start,
                parent,
            )
        )

    # STEP 2: compute walls from GFF subtraction
    joining_nodes_by_strand = {"+": set(), "-": set()}
    for rec in ids:
        if rec.strand in ("+", "-"):
            joining_nodes_by_strand[rec.strand].add(rec.node.replace("NODE_", ""))

    wall_positions = defaultdict(lambda: {"+": [], "-": []})
    for node, (parent, start) in node_to_gff_data.items():
        if node not in joining_nodes_by_strand["+"]:
            wall_positions[parent]["+"].append(start)
        if node not in joining_nodes_by_strand["-"]:
            wall_positions[parent]["-"].append(start)

    for parent in wall_positions:
        wall_positions[parent]["+"].sort()
        wall_positions[parent]["-"].sort()

    max_gap_size = round(len(aa_nodes[0].sequence) * 0.3)  # Half MSA length
    # wall_positions = {}
    clusters, _, cluster_csv_data = cluster_ids(
        gene,
        ids,
        200,
        max_gap_size,
        reference_cluster_data,
        median(ref_lens),
        output_csv=True,
        wall_positions=wall_positions,
    )  # TODO: Make distance an arg
    cluster_sets = []
    if clusters:
        cluster_sets = [i[0] for i in clusters]

    for node in aa_nodes:
        node.start, node.end = find_index_pair(node.sequence, "-")

    # Search for slices of the consensus seq with a high ratio of 'X' to total characters
    has_region = True
    had_region = False
    recursion_max = 5 * len(cluster_sets)
    last_region = {}
    consensus_seq = ""
    while has_region:
        has_region = False

        for cluster_i, cluster_set in enumerate(cluster_sets):

            aa_subset = [
                node
                for node in aa_nodes
                if node.header not in kicked_headers
                and node.header.split("|")[3] in cluster_set
            ]

            sequences = [node.nt_sequence for node in aa_subset]
            if not sequences:
                break

            consensus_seq = dumb_consensus(sequences, resolve_consensus, 0)

            consensus_seq = convert_consensus(sequences, consensus_seq)
            region_start, region_end = check_covered_bad_regions(
                consensus_seq, resolve_minimum_ambig
            )
            if region_start == last_region.get(cluster_i, -1):
                recursion_max -= 1
                if recursion_max <= 0:
                    region_start = None
                    continue
            last_region[cluster_i] = region_start

            if region_start:
                has_region = True
                had_region = True
                sequences_in_region = []
                sequences_out_of_region = []

                for i, node in enumerate(aa_subset):

                    if node.header in kicked_headers:
                        continue

                    overlap_coords = get_overlap(
                        region_start, region_end, node.start * 3, node.end * 3, 1
                    )
                    if overlap_coords:
                        overlap_amount = overlap_coords[1] - overlap_coords[0]
                        overlap_percent = overlap_amount / (node.end - node.start)
                        if (
                            overlap_percent >= resolve_region_overlap
                        ):  # Adjustable percent
                            sequences_in_region.append(aa_subset[i])
                        else:
                            sequences_out_of_region.append(aa_subset[i])

                if len(sequences_in_region) > resolve_maximum_depth:
                    continue

                log_output.append(
                    f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}"
                )

                aa_subset.sort(key=lambda node: node.start)
                for (_, prev_node), (i, node) in combinations(enumerate(aa_subset), 2):

                    if (
                        prev_node.header in kicked_headers
                        or node.header in kicked_headers
                    ):
                        continue

                    overlapping_coords = get_overlap(
                        node.start, node.end, prev_node.start, prev_node.end, 1
                    )
                    if overlapping_coords:
                        kmer = node.sequence[
                            overlapping_coords[0] : overlapping_coords[1]
                        ]
                        prev_kmer = prev_node.sequence[
                            overlapping_coords[0] : overlapping_coords[1]
                        ]

                        if is_same_kmer(kmer, prev_kmer):
                            continue

                        # Skip resolve between cassette exon pairs.
                        # Their ambiguity is real isoform variation.
                        if _is_cassette_pair(
                            prev_node, node, node_to_gff_data
                        ):
                            continue

                        resolve_index = calculate_split(
                            prev_node, node, overlapping_coords, ref_consensus
                        )
                        prev_positions = set()
                        node_positions = set()

                        consecutive_match = True
                        for x in range(resolve_index - 1, node.start - 1, -1):
                            if (
                                consecutive_match
                                and node.sequence[x] == prev_node.sequence[x]
                            ):
                                continue

                            consecutive_match = False
                            node_positions.add(x)

                        for x in range(resolve_index, prev_node.end):
                            prev_positions.add(x)

                        log_output.append(f">{prev_node.header} vs {node.header}")
                        log_output.append(f"Split at {resolve_index}")

                        prev_node.sequence = del_cols(
                            prev_node.sequence, prev_positions
                        )
                        node.sequence = del_cols(node.sequence, node_positions)

                        if len(prev_node.sequence) - prev_node.sequence.count("-") < 15:
                            log_output.append(
                                f"Kicking {prev_node.header} due to < 15 bp after resolve"
                            )
                            kicked_headers.add(prev_node.header)

                        if len(node.sequence) - node.sequence.count("-") < 15:
                            log_output.append(
                                f"Kicking {node.header} due to < 15 bp after resolve"
                            )
                            kicked_headers.add(node.header)

                        prev_node.nt_sequence = del_cols(
                            prev_node.nt_sequence, prev_positions, True
                        )
                        node.nt_sequence = del_cols(
                            node.nt_sequence, node_positions, True
                        )

                        node.start, node.end = find_index_pair(node.sequence, "-")
                        prev_node.start, prev_node.end = find_index_pair(
                            prev_node.sequence, "-"
                        )

                        x_positions[node.header].update(node_positions)
                        x_positions[prev_node.header].update(prev_positions)

                if sequences_in_region:
                    log_output.append(
                        f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}"
                    )
                    log_output.extend(
                        [
                            f">{node.header}_{'kept' if node.header not in kicked_headers else 'kicked'}\n{node.nt_sequence}"
                            for node in sequences_in_region
                        ]
                    )
                    log_output.append("\n")
        if recursion_max <= 0:
            break

    # Remove kicked nodes from the cluster CSV data so that it reflects
    # the actual resolve output rather than the pre-resolve clustering.
    if cluster_csv_data and kicked_headers:
        kicked_nodes = {
            h.split("|")[3].removeprefix("NODE_") for h in kicked_headers
        }
        filtered_csv_data = []
        for csv_line in cluster_csv_data:
            fields = csv_line.split(",", 6)  # gene,idx,count,cov,ambig,frac,nodes
            raw_nodes = [n.strip() for n in fields[6].split("; ") if n.strip()]
            surviving = [n for n in raw_nodes if n not in kicked_nodes]
            if not surviving:
                continue
            fields[2] = str(len(surviving))
            fields[6] = "; ".join(surviving)
            filtered_csv_data.append(",".join(fields))
        cluster_csv_data = filtered_csv_data

    aa_output = [
        (header, del_cols(seq, x_positions[header]))
        for header, seq in raw_aa
        if header not in kicked_headers
    ]

    aa_has_candidate = False
    for header, _ in aa_output:
        if not header.endswith("."):
            aa_has_candidate = True
            break

    if aa_has_candidate:
        gene_coverage = get_coverage(
            [seq for header, seq in aa_output if header[-1] != "."], ref_avg_len
        )
        req_coverage = 0.4
        if gene_coverage < req_coverage:
            log_output.append(
                f">{gene}_kicked_coverage_{gene_coverage}_of_{req_coverage}\n{consensus_seq}"
            )
            return (
                log_output,
                False,
                False,
                gene,
                False,
                len(aa_nodes),
                this_rescues,
                cluster_csv_data,
                trim_info,
                kept_nodes,
            )

        write_fasta(aa_out, aa_output, compress)
        nt_output = [
            (header, del_cols(seq, x_positions[header], True))
            for header, seq in raw_sequences.items()
            if header not in kicked_headers
        ]
        write_fasta(nt_out, nt_output, compress)

        def count_trimmed_codons(raw_seq, final_seq):
            """Count trimmed codons.

            Args:
            ----
                raw_seq (Any): Value for raw seq.
                final_seq (Any): Value for final seq.
            Returns:
            -------
                Any: Tuple containing computed output values.
            """
            raw_codons = [raw_seq[i : i + 3] for i in range(0, len(raw_seq), 3)]
            final_codons = [final_seq[i : i + 3] for i in range(0, len(final_seq), 3)]

            first_kept = next(
                (i for i, codon in enumerate(final_codons) if codon != "---"), None
            )
            if first_kept is None:
                return None
            last_kept = (
                len(final_codons)
                - 1
                - next(
                    (
                        i
                        for i, codon in enumerate(reversed(final_codons))
                        if codon != "---"
                    ),
                    None,
                )
            )

            left_trim = sum(1 for i in range(0, first_kept) if raw_codons[i] != "---")
            right_trim = sum(
                1
                for i in range(last_kept + 1, len(raw_codons))
                if raw_codons[i] != "---"
            )
            return left_trim, right_trim

        for header, final_seq in nt_output:
            if header.endswith("."):
                continue
            raw_seq = raw_sequences[header]
            trims = count_trimmed_codons(raw_seq, final_seq)
            if trims is None:
                continue
            node_name = header.split("|")[3].replace("NODE_", "")
            trim_info[node_name] = trims
            trim_info[f"NODE_{node_name}"] = trims
            kept_nodes.add(node_name)
            kept_nodes.add(f"NODE_{node_name}")

        return (
            log_output,
            had_region,
            False,
            False,
            gene,
            len(kicked_headers),
            this_rescues,
            cluster_csv_data,
            trim_info,
            kept_nodes,
        )
    return (
        log_output,
        had_region,
        gene,
        False,
        None,
        len(kicked_headers),
        this_rescues,
        cluster_csv_data,
        trim_info,
        kept_nodes,
    )


def main(args, sub_dir):
    """Run the genome resolve entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        sub_dir (Any): Directory containing sub.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    timer = TimeKeeper(KeeperMode.DIRECT)
    if args.resolve_overlap_merge > 1.0:
        if 0 < args.resolve_overlap_merge <= 100:
            args.resolve_overlap_merge = args.resolve_overlap_merge / 100
        else:
            raise ValueError(
                "Cannot convert resolve_overlap_merge to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.resolve_overlap_ambig > 1.0:
        if 0 < args.resolve_overlap_ambig <= 100:
            args.resolve_overlap_ambig = args.resolve_overlap_ambig / 100
        else:
            raise ValueError(
                "Cannot convert resolve_overlap_ambig to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.resolve_consensus > 1.0:
        if 0 < args.resolve_consensus <= 100:
            args.resolve_consensus = args.resolve_consensus / 100
        else:
            raise ValueError(
                "Cannot convert resolve_consensus to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.resolve_region_overlap > 1.0:
        if 0 < args.resolve_region_overlap <= 100:
            args.resolve_region_overlap = args.resolve_region_overlap / 100
        else:
            raise ValueError(
                "Cannot convert resolve_region_overlap to a percent. Use a decimal or a whole number between 0 and 100"
            )

    folder = args.INPUT
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    output_folder = Path(folder, "outlier", "resolve")

    output_aa_folder = output_folder.joinpath("aa")
    output_nt_folder = output_folder.joinpath("nt")

    if not path.exists(output_aa_folder):
        makedirs(str(output_aa_folder), exist_ok=True)
        makedirs(str(output_nt_folder), exist_ok=True)

    aa_input = input_folder.joinpath("aa")

    compress = args.compress

    node_to_gff_data = {}
    expected_gff_path = path.join(folder, "coords", args.orthoset + "_coords.gff")
    column_cull_gff_path = path.join(
        folder, "coords", f"{args.orthoset}_column_cull_coords.gff"
    )
    if path.exists(column_cull_gff_path):
        expected_gff_path = column_cull_gff_path
    if path.exists(expected_gff_path):
        with open(expected_gff_path) as fp:
            for line in fp:
                if line.startswith("#"):
                    continue

                fields = line.split("\t")
                parent = fields[0]
                start = int(fields[3])
                name = re.search(r"Name=([^;]+);", fields[8]).group(1)
                node_to_gff_data[name] = parent, start

    genes = [fasta for fasta in listdir(aa_input) if ".fa" in fasta]
    log_path = Path(output_folder, "resolve_regions.txt")
    gene_log_path = Path(output_folder, "resolve_genes.txt")
    if args.processes > 1:
        arguments = [
            (
                gene,
                input_folder,
                output_folder,
                compress,
                args.resolve_overlap_merge,
                args.resolve_overlap_ambig,
                args.resolve_region_overlap,
                args.resolve_consensus,
                args.resolve_maximum_depth,
                args.resolve_minimum_ambig,
                args.resolve_allowed_distance,
                node_to_gff_data,
            )
            for gene in genes
        ]
        with Pool(args.processes) as pool:
            results = pool.starmap(log_resolved_consensus, arguments)
    else:
        results = []
        for gene in genes:
            results.append(
                log_resolved_consensus(
                    gene,
                    input_folder,
                    output_folder,
                    compress,
                    args.resolve_overlap_merge,
                    args.resolve_overlap_ambig,
                    args.resolve_region_overlap,
                    args.resolve_consensus,
                    args.resolve_maximum_depth,
                    args.resolve_minimum_ambig,
                    args.resolve_allowed_distance,
                    node_to_gff_data,
                )
            )

    kicked_sequences = 0
    log_output = []
    loci_containing_bad_regions = 0
    kicked_no_resolve = []
    kicked_coverage = []
    has_resolution = []
    no_ambig = []
    rescues = []
    csv_log = []

    trim_info = {}
    kept_nodes = set()

    for (
        gene_log,
        gene_has_ambig,
        gene_has_no_resolution,
        gene_coverage_kick,
        gene_has_resolution,
        gene_kicked_seq,
        gene_rescues,
        gene_csv_data,
        gene_trim_info,
        gene_kept_nodes,
    ) in results:
        log_output.extend(gene_log)
        rescues.extend(gene_rescues)
        if gene_trim_info:
            trim_info.update(gene_trim_info)
        if gene_kept_nodes:
            kept_nodes.update(gene_kept_nodes)
        if gene_has_ambig:
            loci_containing_bad_regions += 1
        kicked_sequences += gene_kicked_seq
        if gene_has_no_resolution:
            kicked_no_resolve.append(gene_has_no_resolution)
        if gene_coverage_kick:
            kicked_coverage.append(gene_coverage_kick)
        if gene_has_resolution:
            if gene_has_ambig:
                has_resolution.append(gene_has_resolution)
            else:
                no_ambig.append(gene_has_resolution)
        if gene_csv_data:
            csv_log.extend(gene_csv_data)

    if csv_log:
        with output_folder.joinpath("resolve_clusters.csv").open("w") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_positions,ambiguous_fraction,nodes_in_cluster,pseudogenic\n"
            )
            csv_fp.write("\n".join(csv_log))

    if path.exists(expected_gff_path) and kept_nodes:
        # Build set of pseudogenic nodes from the cluster CSV.
        pseudogenic_nodes = set()
        for csv_line in csv_log:
            fields = csv_line.split(",")
            if len(fields) >= 8 and fields[7].strip() == "Pseudogenic":
                nodes_str = fields[6]
                for n in nodes_str.split("; "):
                    n = n.strip()
                    if n:
                        pseudogenic_nodes.add(n)

        resolve_gff_path = output_folder.joinpath(f"{args.orthoset}_resolve_coords.gff")
        gff_lines = []
        with open(expected_gff_path) as fp:
            for line in fp:
                if line.startswith("#"):
                    gff_lines.append(line.rstrip("\n"))
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9:
                    continue
                attributes = fields[8]
                name_match = re.search(r"Name=([^;]+)", attributes)
                if not name_match:
                    continue
                name = name_match.group(1)
                if name not in kept_nodes:
                    continue
                trims = trim_info.get(name)
                if trims:
                    left_trim, right_trim = trims
                    start = int(fields[3])
                    end = int(fields[4])
                    strand = fields[6]
                    trim_left_bp = left_trim * 3
                    trim_right_bp = right_trim * 3

                    if strand == "-":
                        new_start = start + trim_right_bp
                        new_end = end - trim_left_bp
                    else:
                        new_start = start + trim_left_bp
                        new_end = end - trim_right_bp

                    if new_start > new_end:
                        continue
                    fields[3] = str(new_start)
                    fields[4] = str(new_end)

                # Tag pseudogenic nodes.
                if name in pseudogenic_nodes and fields[2] == "exon":
                    fields[2] = "pseudogene"

                gff_lines.append("\t".join(fields))

        if gff_lines:
            with resolve_gff_path.open("w") as fp:
                fp.write("\n".join(gff_lines))

    printv(
        f"{input_folder}: {loci_containing_bad_regions} ambiguous loci found. {len(kicked_coverage)} genes kicked due to low coverage. Kicked {kicked_sequences} sequences total.",
        args.verbose,
    )

    if args.debug:
        with open(log_path, "w") as f:
            f.write("Gene,Cut-Indices,Consensus Sequence\n")
            f.write("\n".join(log_output))
        with open(gene_log_path, "w") as f:
            f.write(
                f"{len(kicked_no_resolve)} gene(s) kicked due to no seqs with resolution:\n"
            )
            f.write("\n".join(kicked_no_resolve))
            f.write("\n\n")
            f.write(f"{len(kicked_coverage)} gene(s) kicked due to low coverage:\n")
            f.write("\n".join(kicked_coverage))
            f.write("\n\n")
            f.write(f"{len(has_resolution)} gene(s) with resolution and ambig:\n")
            f.write("\n".join(has_resolution))
            f.write("\n\n")
            f.write(f"{len(no_ambig)} gene(s) resolve with no ambig:\n")
            f.write("\n".join(no_ambig))
            f.write("\n\n")
        with open(Path(output_folder, "rescues.txt"), "w") as f:
            f.write("\n".join(rescues))

    printv(f"Done! Took {timer.differential():.2f} seconds", args.verbose)
    if len(genes) == 0:
        printv("WARNING: No genes in output.", args.verbose, 0)
        return True, True
    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre resolve"
    raise RuntimeError(
        MSG,
    )
