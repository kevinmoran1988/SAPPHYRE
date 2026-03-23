"""Outlier Check."""

from __future__ import annotations

from collections import defaultdict
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import mkdir, path, remove, makedirs
from pathlib import Path
from sys import exit

from msgspec import Struct
from numpy import float16, isnan, nan, nanpercentile, nanmedian
from sapphyre_tools import (
    blosum62_candidate_to_reference,
    blosum62_distance,
    # delete_empty_columns,
    find_index_pair,
)
from wrap_rocks import RocksDB

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import iter_queue, printv
from ..utils.parsers import parse_fasta, write_two_line_fasta


class Record(Struct):
    id: str
    raw: str
    start: int
    end: int
    sequence: str = None
    upper_bound: float16 = None
    iqr: float16 = None
    mean_distance: float16 = None
    grade: str = None

    def __str__(self) -> str:
        """Return a string representation of this object.

        Args:
        ----
            None
        Returns:
        -------
            str: Computed result for   str  .
        """
        return self.sequence

    def get_result(self):
        """Return result.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for get result.
        """
        return (
            self.id
            + ", "
            + str(self.mean_distance)
            + ", "
            + str(self.upper_bound)
            + ", "
            + self.grade
            + ", "
            + str(self.iqr)
            + "\n"
        )


def nan_check(iterable) -> bool:
    """Checks elements in iterable for numeric values.

    Args:
    ----
        iterable (Any): Value for iterable.
    Returns:
    -------
        bool: Computed result for nan check.
    """
    return any(not isnan(element) for element in iterable)


def folder_check(taxa_path: Path, debug: bool) -> None:
    """Create subfolders 'aa' and 'nt' to given path.

    Args:
    ----
        taxa_path (Path): Path to taxa.
        debug (bool): Debug level.
    Returns:
    -------
        None: None.
    """
    aa_folder = Path(taxa_path, "aa")
    nt_folder = Path(taxa_path, "nt")

    aa_folder.mkdir(parents=True, exist_ok=True)
    nt_folder.mkdir(parents=True, exist_ok=True)

    if debug:
        logs_folder = Path(taxa_path, "logs")
        logs_folder.mkdir(parents=True, exist_ok=True)


def split_sequences(gene_path: str) -> tuple:
    """Reads over a fasta record in the given list and returns a tuple of two smaller lists.

    Args:
    ----
        gene_path (str): Path to gene.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    references = []
    candidates = []
    end_of_references = False
    ref_check = set()
    try:
        for header, sequence in parse_fasta(gene_path):
            header = ">" + header
            start, end = find_index_pair(sequence, "-")
            if end_of_references is False:
                # The reference header identifier is present in the header
                if header[-1] == ".":
                    if header[-9] == ":":
                        ref_check.add(header[:-9])

                    references.append(Record(header, sequence, start, end))
                else:
                    end_of_references = True

            if end_of_references is True:
                candidates.append(Record(header, sequence, start, end))
    except ValueError as e:
        print(f"Error in file: {path}, Problem with {header},\n{e}")
        exit(1)
    except TypeError as e:
        print(f"Wrong IO type: {path},\n{e}")
        exit(1)
    return references, candidates, ref_check


def find_index_groups(candidates: list) -> dict:
    """Iterate over a list of candidate fastas as lines of text and finds their start.

    Args:
    ----
        candidates (list): list value for candidates.
    Returns:
    -------
        dict: Computed result for find index groups.
    """

    def lst():
        """Return a new empty list for defaultdict values.

        Args:
        ----
            None
        Returns:
        -------
            list: List containing computed output values.
        """
        return []

    candidate_dict = defaultdict(lst)
    for candidate in candidates:
        start, stop = find_index_pair(candidate.raw, "-")
        candidate.sequence = candidate.raw[start:stop]
        # candidate.id = candidate.id + f"$${start}$${stop}"
        candidate_dict[(start, stop)].append(candidate)
    return candidate_dict


def candidate_pairwise_calls(candidate: Record, refs: list) -> list:
    """Calls calc._pairwise on a candidate and each ref sequence in the list.

    Args:
    ----
        candidate (Record): Record value for candidate.
        refs (list): list value for refs.
    Returns:
    -------
        list: Computed result for candidate pairwise calls.
    """
    return [
        blosum62_candidate_to_reference(candidate.sequence, ref.sequence)
        for ref in refs
    ]


def has_minimum_data(
    seq: str, cand_rejected_indices: set, min_data: float, start_offset: int, gap="-"
):
    """Return whether minimum data.

    Args:
    ----
        seq (str): str value for seq.
        cand_rejected_indices (set): set value for cand rejected indices.
        min_data (float): float value for min data.
        start_offset (int): int value for start offset.
        gap (Any): Value for gap.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    data_chars = []
    for raw_i, character in enumerate(seq):
        i = raw_i + start_offset
        if i not in cand_rejected_indices:
            data_chars.append(character != gap)

    if len(data_chars) == 0:
        return False

    return sum(data_chars) / len(data_chars) >= min_data


def is_same_variant(header1, header2) -> bool:
    """Return whether same variant.

    Args:
    ----
        header1 (Any): Value for header1.
        header2 (Any): Value for header2.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    return header1[0:-8] == header2[0:-8]


def calc_ref_distance(ref1, ref2, start, stop) -> float:
    """Compute constrained BLOSUM distance between two references.

    Args:
    ----
        ref1 (Any): Value for ref1.
        ref2 (Any): Value for ref2.
        start (Any): Value for start.
        stop (Any): Value for stop.
    Returns:
    -------
        float: Computed result for calc ref distance.
    """
    if ref1.start > start:
        start = ref1.start
    if ref2.start > start:
        start = ref2.start

    if ref1.end < stop:
        stop = ref1.end
    if ref2.end < stop:
        stop = ref2.end

    return blosum62_distance(ref1.raw[start:stop], ref2.raw[start:stop])


def compare_means(
    references: list,
    regulars: list,
    candidates_dict: dict,
    threshold: float,
    refs_in_file: int,
    rejected_indices: set,
    index_group_min_bp: int,
    ref_gap_percent: float,
    ref_min_percent: float,
    top_refs: set,
    filename: str,
    debug: int,
) -> tuple:
    """For each candidate record, finds the index of the first non-gap bp and makes.

    Args:
    ----
        references (list): list value for references.
        regulars (list): list value for regulars.
        candidates_dict (dict): dict value for candidates dict.
        threshold (float): Threshold used for threshold.
        refs_in_file (int): File path for refs in.
        rejected_indices (set): set value for rejected indices.
        index_group_min_bp (int): int value for index group min bp.
        ref_gap_percent (float): Fraction/ratio used for ref gap percent.
        ref_min_percent (float): Fraction/ratio used for ref min percent.
        top_refs (set): set value for top refs.
        filename (str): str value for filename.
        debug (int): Debug level.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    dist_dir_path = None
    dist_log = None
    if debug > 1:
        dist_dir_path = Path("distance_logs", filename)
        makedirs(dist_dir_path, exist_ok=True)

    passing = []
    failing = []
    for index_pair, candidates_at_index in candidates_dict.items():
        if dist_dir_path:
            dist_log_path = Path(dist_dir_path, f"{index_pair[0]}-{index_pair[1]}.csv")
            dist_log = open(dist_log_path, "w")
        # constrain refs here to avoid deepcopy
        for ref in references:
            ref.sequence = ref.raw[index_pair[0] : index_pair[1]]
        # get first candidate in group and check the amount of bp left after
        # column cull
        first_candidate = str(candidates_at_index[0])
        bp_count = 0
        for raw_i, _ in enumerate(first_candidate):
            i = raw_i + index_pair[0]
            if i in rejected_indices:
                continue
            if first_candidate[raw_i] != "-":
                bp_count += 1
            if bp_count >= index_group_min_bp:
                break
        # this line kicks the index group if it fails the bp requirement
        if bp_count < index_group_min_bp:
            for candidate in candidates_at_index:
                mean_distance = "No refs"
                candidate.mean_distance = mean_distance
                candidate.upper_bound = "N/A"
                candidate.grade = "Fail"
                candidate.iqr = "min_candidate_bp"
                failing.append(candidate)
            continue

        # first we have to calculate the reference distances to make the ref mean
        ref_alignments = [
            ref
            for ref in references
            if has_minimum_data(
                ref.sequence, rejected_indices, ref_gap_percent, index_pair[0]
            )
        ]
        if dist_log:
            dist_log.write(
                f"index, header, {','.join(ref.id for ref in ref_alignments)}"
            )
            dist_log.write("\n")
        ref_distances = []
        # find number of unique ref variants remaining after bp kick
        if references[0].id[-9] == ":":
            found_set = set()
            for ref in references:
                found_set.add(ref.id[:-9])
            found = len(found_set)
        else:
            found = len(references)
        # hadrcode a lower bound in case there are too few refs
        refs_needed = max(2, refs_in_file * ref_min_percent)
        if found < refs_needed:
            has_ref_distances = False
        else:
            ref_distances = [0] * len(ref_alignments)
            for i, ref1 in enumerate(ref_alignments):
                rd = [
                    calc_ref_distance(ref1, ref2, index_pair[0], index_pair[1])
                    for j, ref2 in enumerate(ref_alignments)
                    if j != i and not is_same_variant(ref1.id, ref2.id)
                ]
                ref_distances[i] = nanmedian(rd) if rd else nan
                rd.insert(i, "Self")
                if dist_log:
                    dist_log.write(
                        f"{i}, {ref1.id}, {','.join((str(dist) for dist in rd))}\n"
                    )
            has_ref_distances = nan_check(ref_distances)

        if dist_log:
            dist_log.close()
        if has_ref_distances:
            # First quartile (Q1)
            try:
                Q1 = nanpercentile(ref_distances, 25, method="midpoint")
            except IndexError:
                Q1 = 0.0
                print(
                    f'Q1 Runtime Error caused by references in {ref_alignments[0].id.split("|")[0]}',
                )
            except RuntimeError:
                Q1 = 0.0
                print(
                    f'Index Error caused by references in {ref_alignments[0].id.split("|")[0]}',
                )
            # Third quartile (Q3)
            try:
                Q3 = nanpercentile(ref_distances, 75, method="midpoint")
            except IndexError:
                Q3 = 0.0
                print(
                    f'Index Error caused by references in {ref_alignments[0].id.split("|")[0]}',
                )
            except RuntimeError:
                Q3 = 0.0
                print(
                    f'Runtime Error caused by references in {ref_alignments[0].id.split("|")[0]}',
                )
            # Interquartile range (IQR)
            IQR = Q3 - Q1
            # margin = 0.02
            # if IQR <= .2: margin = .025
            # if IQR <= .1: margin = .05
            IQR = max(IQR, 0.02)
            upper_bound = Q3 + (threshold * IQR)
        else:  # if no ref_distances, reject
            upper_bound = "N/A"
            IQR = "N/A"
        for candidate in candidates_at_index:
            mean_distance = "No refs"
            candidate.grade = "Ref Fail"
            cupper_bound = upper_bound

            if has_ref_distances:
                candidate_distances = candidate_pairwise_calls(
                    candidate,
                    ref_alignments,
                )
                if not candidate_distances:
                    print("Cand")
                candidate.mean_distance = nanmedian(candidate_distances)
                candidate.iqr = IQR

                candidate.upper_bound = cupper_bound
                if candidate.mean_distance <= cupper_bound:
                    candidate.grade = "Pass"
                    passing.append(candidate)
                else:
                    failing.append(candidate)
            else:
                candidate.mean_distance = mean_distance
                candidate.iqr = IQR
                candidate.upper_bound = cupper_bound
                failing.append(candidate)
    return regulars, passing, failing


def align_col_removal(raw_fed_sequences: list, positions_to_keep: list) -> list:
    """Iterates over each sequence and deletes columns.

    Args:
    ----
        raw_fed_sequences (list): list value for raw fed sequences.
        positions_to_keep (list): list value for positions to keep.
    Returns:
    -------
        list: Computed result for align col removal.
    """
    raw_sequences = [
        i.replace("\n", "") for i in raw_fed_sequences if i.replace("\n", "") != ""
    ]

    result = []

    for i in range(0, len(raw_sequences), 2):
        result.append(raw_sequences[i])

        sequence = raw_sequences[i + 1]

        sequence = [sequence[i * 3 : (i * 3) + 3] for i in positions_to_keep]

        result.append("".join(sequence))

    return result


def remove_excluded_sequences(lines: list, excluded: set) -> list:
    """Given a list of fasta lines and a set of headers to be excluded from output,.

    Args:
    ----
        lines (list): list value for lines.
        excluded (set): set value for excluded.
    Returns:
    -------
        list: Computed result for remove excluded sequences.
    """
    output = []
    for i in range(0, len(lines), 2):
        if lines[i].strip() not in excluded:
            output.append(lines[i])
            output.append(lines[i + 1])
    return output


def original_order_sort(original: list, candidate_records: list) -> list:
    """Accepts a list of headers and a list of Records. Returns a list of.

    Args:
    ----
        original (list): list value for original.
        candidate_records (list): list value for candidate records.
    Returns:
    -------
        list: Computed result for original order sort.
    """
    candidates = {cand.id: cand for cand in candidate_records}
    output = [candidates.get(header, False) for header in original]
    return [x for x in output if x]


def cull_reference_outliers(reference_records: list) -> list:
    """Removes reference sequences which have an unusually large mean.

    Args:
    ----
        reference_records (list): list value for reference records.
    Returns:
    -------
        list: Tuple containing computed output values.
    """
    distances_by_index = defaultdict(list)
    all_distances = []
    indices = {
        i: find_index_pair(reference_records[i].raw, "-")
        for i in range(len(reference_records))
    }
    # generate reference distances
    for i, ref1 in enumerate(reference_records[:-1]):
        start1, stop1 = indices[i]
        for j, ref2 in enumerate(reference_records[i + 1 :], i + 1):
            start2, stop2 = indices[j]
            start = max(start1, start2)
            stop = min(stop1, stop2)
            # avoid the occasional rust-nan result
            if start >= stop:
                distances_by_index[i].append(1)
                distances_by_index[j].append(1)
                continue
            dist = blosum62_distance(ref1.raw[start:stop], ref2.raw[start:stop])
            distances_by_index[i].append(dist)
            distances_by_index[j].append(dist)
            all_distances.append(dist)

    total_mean = sum(all_distances) / len(all_distances)
    ALLOWABLE_COEFFICENT = 2
    allowable = max(total_mean * ALLOWABLE_COEFFICENT, 0.3)

    # if a record's mean is too high, cull it
    filtered = []
    for index, distances in distances_by_index.items():
        mean = sum(distances) / len(distances)
        if mean > allowable:
            distances_by_index[index] = None
            filtered.append((reference_records[index], mean))
        # else:
        #     distances_by_index[index] = mean
    # get all remaining records
    output = [
        reference_records[i]
        for i in range(len(reference_records))
        if distances_by_index[i] is not None
    ]
    return output, filtered, total_mean


def do_cluster(ids, ref_coords, max_distance=100):
    """Run cluster.

    Args:
    ----
        ids (Any): Value for ids.
        ref_coords (Any): Value for ref coords.
        max_distance (Any): Value for max distance.
    Returns:
    -------
        Any: Computed result for do cluster.
    """
    clusters = []
    ids.sort(key=lambda x: x[0])

    req_seq_coverage = 0.5

    current_cluster = []
    for i, (child_index, seq_coords, passed) in enumerate(ids):

        coverage = len(seq_coords.intersection(ref_coords)) / len(ref_coords)

        if not current_cluster:
            current_cluster.append((child_index, coverage, i, passed))
            current_index = child_index
        else:
            if child_index - current_index <= max_distance:
                current_cluster.append((child_index, coverage, i, passed))
                current_index = child_index
            else:
                amt_passed = sum([passed for _, _, _, passed in current_cluster])
                if len(current_cluster) >= 2:
                    cluster_data_cols = set()
                    for _, _, index, _ in current_cluster:
                        cluster_data_cols.update(ids[index][1])

                    cluster_coverage = len(
                        cluster_data_cols.intersection(ref_coords)
                    ) / len(ref_coords)

                    clusters.append(
                        (
                            current_cluster[0][0],
                            current_cluster[-1][0],
                            cluster_coverage,
                            amt_passed / len(current_cluster),
                        )
                    )
                elif len(current_cluster) == 1:
                    if current_cluster[0][1] > req_seq_coverage:
                        cluster_coverage = current_cluster[0][1]
                        clusters.append(
                            (
                                current_cluster[0][0],
                                current_cluster[0][0],
                                cluster_coverage,
                                amt_passed / len(current_cluster),
                            )
                        )

                current_cluster = [(child_index, coverage, i, passed)]
                current_index = child_index

    if current_cluster:
        amt_passed = sum([passed for _, _, _, passed in current_cluster])
        if len(current_cluster) >= 2:
            cluster_data_cols = set()
            for _, _, index, _ in current_cluster:
                cluster_data_cols.update(ids[index][1])

            cluster_coverage = len(cluster_data_cols.intersection(ref_coords)) / len(
                ref_coords
            )

            clusters.append(
                (
                    current_cluster[0][0],
                    current_cluster[-1][0],
                    cluster_coverage,
                    amt_passed / len(current_cluster),
                )
            )
        elif len(current_cluster) == 1:
            if current_cluster[0][1] > req_seq_coverage:
                cluster_coverage = current_cluster[0][1]
                clusters.append(
                    (
                        current_cluster[0][0],
                        current_cluster[0][0],
                        cluster_coverage,
                        amt_passed / len(current_cluster),
                    )
                )

    return clusters


# def do_cluster(ids, ref_coords, id_chomp_distance=100, max_distance=120):
#     clusters = []
#     ids.sort(key = lambda x: x[0])
#     grouped_ids = defaultdict(list)
#     for i, (child_index, seq_coords, start, end, child_passed) in enumerate(ids):
#         id = int(child_index.split("_")[0])
#         grouped_ids[id].append((i, child_index, seq_coords, start, end, child_passed))

#     ids_ascending = sorted(grouped_ids.keys())


#     req_seq_coverage = 0.5

#     current_cluster = []

#     for id in ids_ascending:
#         seq_list = grouped_ids[id]
#         if not current_cluster:
#             current_cluster = [(id, len(seq_coords.intersection(ref_coords)) / len(ref_coords), i, cpassed) for i, _, seq_coords, _, _, cpassed in seq_list]
#             current_index = id
#             current_seqs = seq_list
#             current_direction = "bi"
#         else:
#             passed = False
#             passing_direction = None

#             if id - current_index <= id_chomp_distance:
#                 for i, child_index, seq_coords, start, end, _ in seq_list:
#                     for _, _, _, current_start, current_end, _ in current_seqs:
#                         this_direction = None
#                         if start == current_start and end == current_end:
#                             this_direction = "bi"
#                         else:
#                             if start == current_start:
#                                 if end >= current_end:
#                                     this_direction = "forward"
#                                 else:
#                                     this_direction = "reverse"
#                             else:
#                                 if start >= current_start:
#                                     this_direction = "forward"
#                                 else:
#                                     this_direction = "reverse"

#                         if current_direction == "bi" or this_direction == "bi" or this_direction == current_direction:
#                             # distance = get_overlap(start, end, current_start, current_end, -max_distance)
#                             # if distance is not None:
#                             #     distance = abs(distance[1] - distance[0])
#                             # if distance is not None and distance < max_distance:
#                             passed = True
#                             passing_direction = this_direction
#                             break
#                     if passed:
#                         break


#             if passed:
#                 current_cluster.extend([(id, len(seq_coords.intersection(ref_coords)) / len(ref_coords), i, cpassed) for i, _, seq_coords, _, _, cpassed in seq_list])
#                 current_index = id
#                 current_seqs = seq_list
#                 if passing_direction != "bi":
#                     current_direction = passing_direction
#             else:
#                 amt_passed = sum([passed for _, _, _, passed in current_cluster])
#                 if len(current_cluster) >= 2:
#                     cluster_data_cols = set()
#                     for _, _, index, _ in current_cluster:
#                         cluster_data_cols.update(ids[index][1])

#                     cluster_coverage = len(cluster_data_cols.intersection(ref_coords)) / len(ref_coords)

#                     clusters.append((current_cluster[0][0], current_cluster[-1][0], cluster_coverage, amt_passed / len(current_cluster)))
#                 elif len(current_cluster) == 1:
#                     if current_cluster[0][1] > req_seq_coverage:
#                         cluster_coverage = current_cluster[0][1]
#                         clusters.append((current_cluster[0][0], current_cluster[0][0], cluster_coverage, amt_passed / len(current_cluster)))

#                 current_cluster = [(id, len(seq_coords.intersection(ref_coords)) / len(ref_coords), i, cpassed) for i, _, seq_coords, _, _, cpassed in seq_list]
#                 current_index = id
#                 current_seqs = seq_list
#                 current_direction = "bi"

#     if current_cluster:
#         amt_passed = sum([passed for _, _, _, passed in current_cluster])
#         if len(current_cluster) >= 2:
#             cluster_data_cols = set()
#             for _, _, index, _ in current_cluster:
#                 cluster_data_cols.update(ids[index][1])

#             cluster_coverage = len(cluster_data_cols.intersection(ref_coords)) / len(ref_coords)

#             clusters.append((current_cluster[0][0], current_cluster[-1][0], cluster_coverage, amt_passed / len(current_cluster)))
#         elif len(current_cluster) == 1:
#             if current_cluster[0][1] > req_seq_coverage:
#                 cluster_coverage = current_cluster[0][1]
#                 clusters.append((current_cluster[0][0], current_cluster[0][0], cluster_coverage, amt_passed / len(current_cluster)))

#     return clusters


class Blosum:
    def __init__(
        self,
        nt_input,
        output,
        threshold,
        nt_output,
        debug,
        verbose,
        compress,
        true_cluster_threshold,
        col_cull_percent,
        index_group_min_bp,
        ref_gap_percent,
        ref_min_percent,
        is_genome,
        top_refs,
        passing_rescue_percent,
        rescue_consensus_percent,
        gene_finding_mode,
    ):
        """Initialize a Blosum instance.

        Args:
        ----
            nt_input (Any): Value for nt input.
            output (Any): Output collection populated by this function.
            threshold (Any): Threshold used for threshold.
            nt_output (Any): Value for nt output.
            debug (Any): Debug level.
            verbose (Any): Verbosity level.
            compress (Any): Whether to gzip-compress output files.
            true_cluster_threshold (Any): Threshold used for true cluster threshold.
            col_cull_percent (Any): Fraction/ratio used for col cull percent.
            index_group_min_bp (Any): Value for index group min bp.
            ref_gap_percent (Any): Fraction/ratio used for ref gap percent.
            ref_min_percent (Any): Fraction/ratio used for ref min percent.
            is_genome (Any): Boolean flag controlling whether to genome.
            top_refs (Any): Value for top refs.
            passing_rescue_percent (Any): Fraction/ratio used for passing rescue percent.
            rescue_consensus_percent (Any): Fraction/ratio used for rescue consensus percent.
            gene_finding_mode (Any): Value for gene finding mode.
        Returns:
        -------
            None: None.
        """
        self.nt_input = nt_input
        self.output = output
        self.threshold = threshold
        self.nt_output_folder = nt_output
        self.debug = debug
        self.verbose = verbose
        self.compress = compress
        self.true_cluster_threshold = true_cluster_threshold
        self.col_cull_percent = col_cull_percent
        self.index_group_min_bp = index_group_min_bp
        self.ref_gap_percent = ref_gap_percent
        self.ref_min_percent = ref_min_percent
        self.is_genome = is_genome
        self.top_refs = top_refs
        self.passing_rescue_percent = passing_rescue_percent
        self.rescue_consensus_percent = rescue_consensus_percent
        self.gene_finding_mode = gene_finding_mode

        self.jobs_queue = None
        self.results_queue = None

    def process_threaded(self, _):
        """Process threaded.

        Args:
        ----
            _ (Any): Value for  .
        Returns:
        -------
            None: None.
        """
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            aa_input = queue_entry
            self.results_queue.put(self.main_process(aa_input))

    def main_process(
        self,
        args_input,
    ):
        """Run BLOSUM outlier filtering for one gene file.

        Args:
        ----
            args_input (Any): Value for args input.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        file_input = args_input
        filename = path.basename(file_input)

        printv(f"Doing: {filename}", self.verbose, 2)

        threshold = self.threshold
        aa_output = path.join(self.output, "aa")
        aa_output = path.join(aa_output, filename.rstrip(".gz"))
        reference_records, candidate_records, ref_check = split_sequences(file_input)

        original_order = [candidate.id for candidate in candidate_records]

        candidates_dict = find_index_groups(candidate_records)
        # if not assembly:
        #     candidates_dict = find_index_groups(candidate_records)
        # else:
        #     candidates_dict = find_asm_index_groups(candidate_records)

        # calculate indices that have valid data columns
        rejected_indices = set()
        # ref_seqs = reference_sequences[1::2]
        ref_seqs = [ref.raw for ref in reference_records]
        for i in range(len(ref_seqs[0])):
            percent_of_non_dash = len(
                [ref[i] for ref in ref_seqs if ref[i] != "-"]
            ) / len(
                ref_seqs,
            )
            if percent_of_non_dash <= self.col_cull_percent:
                rejected_indices.add(i)
        # find number of unique reference variants in file, use for refs_in_file
        if ref_check:
            refs_in_file = len(ref_check)
        else:
            refs_in_file = len(ref_seqs)
        regulars = []

        for ref in reference_records:
            regulars.append(ref.id)
            regulars.append(ref.raw)

        raw_regulars, passing, failing = compare_means(
            reference_records,
            regulars,
            candidates_dict,
            threshold,
            refs_in_file,
            rejected_indices,
            self.index_group_min_bp,
            self.ref_gap_percent,
            self.ref_min_percent,
            self.top_refs,
            filename,
            self.debug,
        )
        logs = []
        ids = []
        cluster_out = None
        saved_fails = set()
        save_data_cols = {}
        if self.is_genome and self.gene_finding_mode:  # Rescue
            passed = {candidate.id for candidate in passing}
            ref_coords = set()
            # get_id = lambda header: header.split("|")[3].replace("NODE_","")
            get_id = lambda header: int(
                header.split("|")[3].split("&&")[0].split("_")[1]
            )
            for ref in reference_records:
                start, end = find_index_pair(ref.raw, "-")
                for i, let in enumerate(ref.raw[start:end], start):
                    if let != "-":
                        ref_coords.add(i)
            candidate_flex_consensus = defaultdict(set)
            for candidate in candidate_records:
                data_cols = set()
                for i, let in enumerate(
                    candidate.raw[candidate.start : candidate.end], candidate.start
                ):
                    if let != "-":
                        if candidate.id in passed:
                            candidate_flex_consensus[i].add(let)
                        data_cols.add(i)

                save_data_cols[candidate.id] = data_cols
                ids.append((get_id(candidate.id), data_cols, candidate.id in passed))

            clusters = []
            cluster_sets = set()
            if ids:
                clusters = do_cluster(ids, ref_coords, self.true_cluster_threshold)
                cluster_sets = [
                    set(range(start, end + 1))
                    for start, end, _, perc_passed in clusters
                    if perc_passed > self.passing_rescue_percent
                ]
                if cluster_sets:
                    flattened_set = set.union(*cluster_sets)

            if cluster_sets:
                for i, candidate in enumerate(failing):
                    if get_id(candidate.id) in flattened_set:

                        matches = 0
                        for x, let in enumerate(
                            candidate.raw[candidate.start : candidate.end],
                            candidate.start,
                        ):
                            if (
                                not candidate_flex_consensus[x]
                                or let in candidate_flex_consensus[x]
                            ):
                                matches += 1

                        if (
                            matches / (candidate.end - candidate.start)
                            < self.rescue_consensus_percent
                        ):
                            continue

                        candidate.grade = "Saved By Cluster / " + candidate.grade
                        passing.append(candidate)
                        saved_fails.add(i)

        passing = original_order_sort(original_order, passing)
        for candidate in passing:
            raw_regulars.extend([candidate.id, candidate.raw])

        # logging
        if self.debug:
            logs = [candidate.get_result() for candidate in failing]

        if saved_fails:
            failing = [
                candidate for i, candidate in enumerate(failing) if i not in saved_fails
            ]

        # update cluster
        if self.is_genome and self.gene_finding_mode:
            ids = []
            for candidate in passing:
                data_cols = save_data_cols[candidate.id]
                # data_cols = {i for i, let in enumerate(candidate.raw[candidate.start:candidate.end], candidate.start) if let != "-"}
                ids.append((get_id(candidate.id), data_cols, candidate.id in passed))

            clusters = do_cluster(ids, ref_coords, self.true_cluster_threshold)

            cluster_string = ", ".join(
                [
                    f"{cluster[0]}-{cluster[1]} {(cluster[2]*100):.2f}%"
                    for cluster in clusters
                ]
            )
            gene = filename.split(".")[0]
            cluster_out = (gene, f"{gene},{len(ids)},{len(clusters)},{cluster_string}")

        # regulars, allowed_columns = delete_empty_columns(raw_regulars, self.verbose)
        # regulars, allowed_columns = delete_empty_columns(raw_regulars)
        # if assembly:
        #     to_be_excluded = make_asm_exclusions(passing, failing)
        # else:

        to_be_excluded = {candidate.id for candidate in failing}

        if passing:  # If candidate added to fasta
            write_two_line_fasta(aa_output, regulars, self.compress)

            nt_file = filename.replace(".aa.", ".nt.")
            nt_input_path = path.join(self.nt_input, nt_file)
            if not path.exists(self.nt_output_folder):
                mkdir(self.nt_output_folder)
            nt_output_path = path.join(self.nt_output_folder, nt_file.rstrip(".gz"))
            lines = []
            for header, sequence in parse_fasta(nt_input_path):
                lines.append(">" + header)
                lines.append(sequence)

            non_empty_lines = remove_excluded_sequences(lines, to_be_excluded)
            # if assembly:
            #     non_empty_lines = align_intron_removal(non_empty_lines, header_to_indices)
            # non_empty_lines = align_col_removal(non_empty_lines, allowed_columns)

            write_two_line_fasta(nt_output_path, non_empty_lines, self.compress)

        return logs, cluster_out


def do_folder(folder, args, is_genome, gene_source):
    """Run folder.

    Args:
    ----
        folder (Any): Value for folder.
        args (Any): Parsed command-line arguments.
        is_genome (Any): Boolean flag controlling whether to genome.
        gene_source (Any): Value for gene source.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    ALLOWED_EXTENSIONS = {".fa", ".fas", ".fasta", ".gz", ".fq", ".fastq"}
    reference_kick_path = Path(folder, "reference_kicks.log")
    if path.exists(reference_kick_path):
        remove(reference_kick_path)

    time_keeper = TimeKeeper(KeeperMode.DIRECT)
    wanted_aa_path = Path(folder, "outlier", gene_source, "aa")
    if wanted_aa_path.exists():
        aa_input = wanted_aa_path
        nt_input = Path(folder, "outlier", gene_source, "nt")
    elif gene_source == "trimmed" or gene_source == "motif":
        aa_input = Path(folder, gene_source, "aa")
        nt_input = Path(folder, gene_source, "nt")
        if not aa_input.exists():
            if gene_source == "motif":
                aa_input = Path(folder, "trimmed", "aa")
                nt_input = Path(folder, "trimmed", "nt")
    elif gene_source == "align":
        aa_input = Path(folder, "align", "aa")
        nt_input = Path(folder, "align", "nt")
    rocks_db_path = Path(folder, "rocksdb", "sequences", "nt")
    if not rocks_db_path.exists():
        err = f"cannot find dupe databases for {folder}"
        raise FileNotFoundError(err)
    rocksdb_db = RocksDB(str(rocks_db_path), read_only=True)
    top_refs = set(rocksdb_db.get("getall:valid_refs").split(",")[:1])

    # debugging lines, uncomment to manually set a flag
    # is_assembly = False
    # is_genome = False
    # top_refs = set()
    del rocksdb_db

    if not aa_input.exists():  # exit early
        printv(
            f"WARNING: Can't find aa folder for taxa {folder}: '{wanted_aa_path}'. Aborting",
            args.verbose,
            0,
        )
        return True

    file_inputs = [
        gene
        for gene in aa_input.iterdir()
        if ".aa" in gene.suffixes and gene.suffix in ALLOWED_EXTENSIONS
    ]
    output_path = Path(folder, "outlier", "blosum")
    nt_output_path = path.join(output_path, "nt")
    folder_check(output_path, args.debug)

    #  convert threshold to percent
    args.threshold = args.threshold / 100
    if not 0 < args.col_cull_percent < 1.0:
        if 0 < args.col_cull_percent <= 100:
            args.col_cull_percent = args.col_cull_percent / 100
        else:
            raise ValueError(
                "Cannot convert column cull percent to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if not 0 < args.ref_gap_percent < 1.0:
        if 0 < args.ref_gap_percent <= 100:
            args.ref_gap_percent = args.ref_gap_percent / 100
        else:
            raise ValueError(
                "Cannot convert ref gap percent to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if not 0 < args.ref_min_percent < 1.0:
        if 0 < args.ref_min_percent <= 100:
            args.ref_min_percent = args.ref_min_percent / 100
        else:
            raise ValueError(
                "Cannot convert ref min percent to a percent. Use a decimal or a whole number between 0 and 100"
            )

    blosum = Blosum(
        nt_input,
        output_path,
        args.threshold,
        nt_output_path,
        args.debug,
        args.verbose,
        args.compress,
        args.true_cluster_threshold,
        args.col_cull_percent,
        args.index_group_min_bp,
        args.ref_gap_percent,
        args.ref_min_percent,
        is_genome,
        top_refs,
        args.rescue_passing_cluster,
        args.rescue_consensus_percent,
        args.gene_finding_mode != "normal",
    )

    file_inputs.sort(key=lambda x: x.stat().st_size, reverse=True)
    if args.processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()
        blosum.jobs_queue = jobs_queue
        blosum.results_queue = results_queue
        for gene in file_inputs:
            jobs_queue.put(gene)
        for _ in range(args.processes):
            jobs_queue.put(None)
        with Pool(args.processes) as pool:
            pool.starmap(blosum.process_threaded, [(i,) for i in range(args.processes)])
        process_data = iter_queue(results_queue)
    else:
        process_data = []
        for gene in file_inputs:
            process_data.append(blosum.main_process(gene))
    if args.debug:
        log_folder_path = path.join(output_path, "logs")
        global_csv_path = path.join(log_folder_path, "outliers_global.csv")
        with open(global_csv_path, "w", encoding="UTF-8") as global_csv:
            global_csv.write("Header,Candidate_Median,Upper_Bound, Grade, IQR\n")
            cluster_data = []
            for log_data, cluster_line in process_data:
                cluster_data.append(cluster_line)
                for line in log_data:
                    if line.split(",")[-2] != "Pass":
                        if line[-1] != "\n":
                            line = f"{line}\n"
                        global_csv.write(line)

        if any(cluster_data):
            cluster_data = [x for x in cluster_data if x]
            cluster_data.sort(key=lambda x: x[0])
            cluster_data = [x[1] for x in cluster_data]

            with open(path.join(folder, "blosum_clusters.csv"), "w") as f:
                f.write("Gene,Seq count,Cluster count,Cluster ranges\n")
                f.write("\n".join(cluster_data))

    printv(f"Done! Took {time_keeper.differential():.2f} seconds", args.verbose)
    return True


def main(args, is_genome=False, gene_source="trimmed"):
    """Run the blosum entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        is_genome (Any): Boolean flag controlling whether to genome.
        gene_source (Any): Value for gene source.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    success = False
    if isinstance(args.INPUT, list):
        success = all(
            do_folder(Path(folder), args, is_genome, gene_source)[0]
            for folder in args.INPUT
        )
    elif isinstance(args.INPUT, str):
        success = do_folder(Path(args.INPUT), args, is_genome, gene_source)
    return success


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre OutlierCheck"
    raise RuntimeError(
        MSG,
    )
