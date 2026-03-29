"""FlexCull: Trim and filter aligned sequences based on reference matching."""

from __future__ import annotations

from collections import Counter, defaultdict
import os
import traceback
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import makedirs, path
from shutil import rmtree
from statistics import median

from blosum import BLOSUM
from numpy import percentile
from sapphyre_tools import (
    find_index_pair,
    join_by_tripled_index,
    join_triplets_with_exclusions,
    join_with_exclusions,
    blosum62_distance,
)
from .utils.common import get_orthoset
from wrap_rocks import RocksDB

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.core import iter_queue, printv
from .utils.parsers import parse_fasta, write_fasta

FASTA_EXTENSIONS = {"fa", "gz", "fq", "fastq", "fasta"}


def _write_lines(out_path, lines):
    """Write a list of strings to a file."""
    with open(out_path, "w") as handle:
        handle.writelines(lines)


def _sorted_gene_inputs(aa_path):
    """Return gene input filenames sorted by descending file size."""
    file_inputs = []
    with os.scandir(aa_path) as entries:
        for entry in entries:
            if entry.is_file() and entry.name.split(".")[-1] in FASTA_EXTENSIONS:
                file_inputs.append((entry.name, entry.stat().st_size))
    file_inputs.sort(key=lambda x: x[1], reverse=True)
    return [name for name, _ in file_inputs]


def _blosum_mode_threshold(strictness):
    """Translate BLOSUM strictness mode to a score threshold."""
    if strictness == "lax":
        return -1
    if strictness == "strict":
        return 0
    return 999999


def _extract_node_id(header):
    """Extract the numeric node identifier from a FASTA header."""
    return header.split("|")[3].replace("NODE_", "")


def align_col_removal(raw_fed_sequences, positions_to_keep):
    """Remove columns from NT sequences based on AA positions to keep."""
    return [
        (header, join_by_tripled_index(sequence, positions_to_keep))
        for header, sequence in raw_fed_sequences
    ]


def delete_empty_columns(raw_fed_sequences, verbose):
    """Remove columns that are 100% gaps. Returns (filtered_seqs, positions_to_keep)."""
    result = []
    positions_to_keep = []
    sequences = [x[1] for x in raw_fed_sequences]
    if sequences:
        sequence_length = len(sequences[0])
        for i in range(sequence_length):
            if any(seq[i] != "-" for seq in sequences):
                positions_to_keep.append(i)

        for header, seq in raw_fed_sequences:
            try:
                filtered = "".join(seq[x] for x in positions_to_keep)
            except IndexError:
                if verbose:
                    print(f"WARNING: Sequence length mismatch: {header}")
                continue
            result.append((header, filtered))

    return result, positions_to_keep


def folder_check(output_target_path):
    """Reset and create aa/nt output subdirectories."""
    for sub in ("aa", "nt"):
        p = path.join(output_target_path, sub)
        rmtree(p, ignore_errors=True)
        makedirs(p, exist_ok=True)


def parse_fasta_file(fasta_path):
    """Split a fasta file into (references, candidates) tuples."""
    references = []
    candidates = []
    end_of_references = False

    try:
        for header, sequence in parse_fasta(fasta_path):
            if end_of_references:
                candidates.append((header, sequence))
                continue
            if header[-1] == ".":
                references.append((header, sequence))
                continue
            candidates.append((header, sequence))
            end_of_references = True
    except (ValueError, OSError) as e:
        print(f"Error parsing FASTA {fasta_path}: {e}\n{traceback.format_exc()}")
        return [], []

    return references, candidates


def trim_around(
    starting_index, lower_limit, upper_limit, sequence,
    amt_matches, mismatches, all_dashes_by_index,
    character_at_each_pos, gap_present_threshold,
):
    """Trim from starting index outward, returning the range of the kept slice.

    Scans right then left from starting_index, stopping once amt_matches
    consecutive reference-matching positions are found.
    """
    offset = amt_matches + 1
    cull_end = upper_limit
    seq = sequence
    all_dashes = all_dashes_by_index
    char_at = character_at_each_pos
    gap_thresh = gap_present_threshold

    # Trim to the right
    for i in range(starting_index, len(seq) - 1):
        skip_first = 0
        char = seq[i]
        mismatch = mismatches

        if i == upper_limit - offset:
            break
        if char == "-" or all_dashes[i]:
            continue

        if char not in char_at[i]:
            skip_first = 1
            mismatch -= 1
        if mismatch < 0:
            continue

        pass_all = True
        checks = amt_matches - 1
        match_i = 1

        while checks > 0:
            if i + match_i >= upper_limit:
                pass_all = False
                break
            next_char = seq[i + match_i]
            if next_char == "-":
                if gap_thresh[i + match_i]:
                    pass_all = False
                    break
                match_i += 1
            elif next_char not in char_at[i + match_i]:
                mismatch -= 1
                if mismatch < 0:
                    pass_all = False
                    break
                match_i += 1
                checks -= 1
            else:
                match_i += 1
                checks -= 1

        if pass_all:
            cull_end = i + skip_first
            break

    cull_start = starting_index

    # Trim to the left
    for i in range(starting_index - 1, -1, -1):
        mismatch = mismatches
        skip_last = 0
        char = seq[i]

        if i < lower_limit + offset:
            break
        if char == "-" or all_dashes[i]:
            continue

        if char not in char_at[i]:
            skip_last += 1
            mismatch -= 1
        if mismatch < 0:
            continue

        pass_all = True
        checks = amt_matches - 1
        match_i = 1

        while checks > 0:
            if i - match_i < lower_limit:
                pass_all = False
                break
            prev_char = seq[i - match_i]
            if prev_char == "-":
                if gap_thresh[i - match_i]:
                    pass_all = False
                    break
                match_i += 1
            elif prev_char not in char_at[i - match_i]:
                mismatch -= 1
                if mismatch < 0:
                    pass_all = False
                    break
                match_i += 1
                checks -= 1
            else:
                match_i += 1
                checks -= 1

        if pass_all:
            cull_start = i - skip_last + 1
            break

    return range(cull_start, cull_end)


def get_data_difference(trim, ref):
    """Return the ratio trim/ref, handling zero edge cases."""
    if trim == 0:
        return 0.0
    if ref == 0:
        return 1.0
    return trim / ref


def do_cull(
    sequence, sequence_length, offset, amt_matches, mismatches,
    all_dashes_by_index, character_at_each_pos, blosum_max_percent,
    blosum_at_each_pos, gap_present_threshold,
):
    """Cull leading and trailing residues based on reference matching.

    Returns (cull_start, cull_end, kick).
    """
    cull_start = None
    cull_end = None
    kick = False
    seq = sequence
    seq_len = sequence_length
    all_dashes = all_dashes_by_index
    char_at = character_at_each_pos
    blosum_at = blosum_at_each_pos
    gap_thresh = gap_present_threshold

    # Forward scan for cull_start
    for i, char in enumerate(seq):
        mismatch = mismatches
        skip_first = 0

        if i == seq_len - offset:
            kick = True
            break
        if char == "-":
            continue

        window_start = i
        if all_dashes[i]:
            continue

        if char not in char_at[i]:
            skip_first = 1
            if window_start == i:
                continue
            mismatch -= 1
        if mismatch < 0:
            continue

        blosum_matches = 1 if char in blosum_at[i] else 0
        pass_all = True
        checks = amt_matches - 1
        match_i = 1

        while checks > 0:
            if i + match_i + 1 >= seq_len:
                pass_all = False
                break
            if seq[i + match_i] == "-":
                if gap_thresh[i + match_i] and gap_thresh[i + match_i + 1]:
                    pass_all = False
                    break
                match_i += 1
            elif seq[i + match_i] not in char_at[i + match_i]:
                mismatch -= 1
                if mismatch < 0 or seq[i + match_i] == "*":
                    pass_all = False
                    break
                match_i += 1
                checks -= 1
            else:
                if seq[i + match_i] in blosum_at[i + match_i]:
                    blosum_matches += 1
                match_i += 1
                checks -= 1

        if pass_all:
            if blosum_max_percent != -1 and blosum_matches / match_i > blosum_max_percent:
                continue
            cull_start = i + skip_first
            break

    if not kick:
        # Reverse scan for cull_end
        window_end = -1
        for i in range(seq_len - 1, -1, -1):
            mismatch = mismatches
            skip_last = 0
            char = seq[i]

            if i < cull_start + offset:
                kick = True
                break
            if char == "-":
                continue
            window_end = i

            if all_dashes[i]:
                continue
            if char not in char_at[i]:
                skip_last += 1
                if window_end == i:
                    continue
                mismatch -= 1
            if mismatch < 0:
                continue

            blosum_matches = 1 if char in blosum_at[i] else 0
            pass_all = True
            checks = amt_matches - 1
            match_i = 1

            while checks > 0:
                if i - match_i < 0:
                    pass_all = False
                    break
                if seq[i - match_i] == "-":
                    if gap_thresh[i - match_i] and (i - match_i - 1 < 0 or gap_thresh[i - match_i - 1]):
                        pass_all = False
                        break
                    match_i += 1
                elif seq[i - match_i] not in char_at[i - match_i]:
                    mismatch -= 1
                    if mismatch < 0 or seq[i - match_i] == "*":
                        pass_all = False
                        break
                    match_i += 1
                    checks -= 1
                else:
                    if seq[i - match_i] in blosum_at[i - match_i]:
                        blosum_matches += 1
                    match_i += 1
                    checks -= 1

            if pass_all:
                if blosum_max_percent != -1 and blosum_matches / match_i > blosum_max_percent:
                    continue
                cull_end = i - skip_last + 1
                break

    return cull_start, cull_end, kick


def process_refs(references, gap_threshold, column_cull_percent, mat):
    """Process references to build per-column lookup tables.

    Returns (blosum_at_each_pos, character_at_each_pos, gap_present_threshold,
    all_dashes_by_index, column_cull).
    """
    character_at_each_pos = defaultdict(list)
    blosum_at_each_pos = defaultdict(set)
    gap_present_threshold = {}
    column_cull = set()

    max_ref_length = max(len(seq) for _, seq in references)
    all_dashes_by_index = {i: True for i in range(max_ref_length)}

    for _, sequence in references:
        start, end = find_index_pair(sequence, "-")
        for i, char in enumerate(sequence.replace("*", "-")):
            character_at_each_pos[i].append("#" if i < start or i >= end else char)

    for i, chars in list(character_at_each_pos.items()):
        gap_present = (chars.count("-") + chars.count("#")) / len(chars)
        internal_count = len(chars) - chars.count("#")
        data_present = (1 - (chars.count("-") / internal_count)) if internal_count > 0 else 0

        all_dashes_by_index[i] = gap_present >= 0.85
        gap_present_threshold[i] = data_present >= gap_threshold
        if data_present < column_cull_percent:
            column_cull.add(i * 3)

        blosum_chars = {
            blosum_sub for char in chars for blosum_sub in mat.get(char, {}).keys()
        }
        chars = set(chars)
        character_at_each_pos[i] = chars.union(blosum_chars)
        blosum_at_each_pos[i] = blosum_chars - chars

    return blosum_at_each_pos, character_at_each_pos, gap_present_threshold, all_dashes_by_index, column_cull


def column_cull_seqs(this_seqs, column_cull, minimum_bp):
    """Cull weak columns and kick sequences below minimum bp.

    Returns (aa_out, kicks, this_column_cull).
    """
    aa_out = []
    kicks = []
    this_column_cull = set()

    for nt_i in column_cull:
        i = nt_i // 3
        this_sequence = Counter()
        internal_count = 0
        for _, seq, start, end in this_seqs:
            if start <= i <= end:
                internal_count += 1
                if seq[i] != "-":
                    this_sequence[seq[i]] += 1

        if sum(this_sequence.values()) >= 5:
            if this_sequence.most_common()[0][1] > internal_count / 3:
                continue
        this_column_cull.add(i * 3)

    if this_column_cull:
        for header, seq, _, _ in this_seqs:
            new_seq = join_with_exclusions(seq, this_column_cull)
            if len(new_seq) - new_seq.count("-") < minimum_bp:
                kicks.append(header)
                continue
            aa_out.append((header, new_seq))
    else:
        aa_out.extend((header, seq) for header, seq, _, _ in this_seqs)

    return aa_out, kicks, this_column_cull


def cull_codons(
    out_line, cull_start, cull_end, amt_matches, mismatches,
    all_dashes_by_index, character_at_each_pos, gap_present_threshold,
):
    """Trim around stop codons within the culled region.

    Returns (out_line, positions_to_trim, kick).
    """
    positions_to_trim = set()
    codons = [i for i in range(cull_start, cull_end) if out_line[i] == "*"]
    kick = False

    non_trimmed_codons = [c for c in codons if c * 3 not in positions_to_trim]
    while non_trimmed_codons:
        i = non_trimmed_codons[len(non_trimmed_codons) // 2]

        positions = trim_around(
            i, cull_start, cull_end, out_line, amt_matches, mismatches,
            all_dashes_by_index, character_at_each_pos, gap_present_threshold,
        )
        for x in positions:
            positions_to_trim.add(x * 3)
            out_line[x] = "-"

        left_after = out_line[cull_start:i]
        right_after = out_line[i:cull_end]

        left_ref_data = sum(gap_present_threshold[x] for x in range(cull_start, i))
        left_data = len(left_after) - left_after.count("-")
        right_ref_data = sum(gap_present_threshold[x] for x in range(i, cull_end))
        right_data = len(right_after) - right_after.count("-")

        def _highest_consecutive(segment, start_idx):
            highest = 0
            current = 0
            for ix, let in enumerate(segment, start_idx):
                if let == "-":
                    if not gap_present_threshold[ix]:
                        continue
                    highest = max(highest, current)
                    current = 0
                elif let in character_at_each_pos[ix]:
                    current += 1
            return max(highest, current)

        left_consec = _highest_consecutive(left_after, cull_start)
        right_consec = _highest_consecutive(right_after, i)

        if left_consec < 30 and get_data_difference(left_data, left_ref_data) < 0.55:
            for x in range(cull_start, i):
                positions_to_trim.add(x * 3)
                out_line[x] = "-"

        if right_consec < 30 and get_data_difference(right_data, right_ref_data) < 0.55:
            for x in range(i, cull_end):
                positions_to_trim.add(x * 3)
                out_line[x] = "-"

        non_trimmed_codons.remove(i)

    return out_line, positions_to_trim, kick


def trim_large_gaps(
    aa_out, reference_gap_col, amt_matches, mismatches,
    post_all_dashes_by_index, post_character_at_each_pos,
    post_gap_present_threshold, minimum_bp, debug,
):
    """Trim gaps of 10+ non-reference-gap columns.

    Returns (aa_out, gap_pass_through, log, kicks).
    """
    log = []
    kicks = []
    gap_pass_through = {}

    for record_index, record in enumerate(aa_out):
        header, sequence = record
        if header.endswith("."):
            continue

        gap_cull = set()
        seq_start, seq_end = find_index_pair(sequence, "-")
        change_made = False
        non_ref_gap_dash_count = 0
        raw_dash_count = 0
        out_line = list(sequence)

        for j, let in enumerate(out_line[seq_start:seq_end], seq_start):
            if let == "-":
                if j not in reference_gap_col:
                    non_ref_gap_dash_count += 1
                raw_dash_count += 1
            else:
                if non_ref_gap_dash_count >= 10:
                    i = j - (raw_dash_count // 2)
                    positions = trim_around(
                        i, seq_start, seq_end, out_line, amt_matches, mismatches,
                        post_all_dashes_by_index, post_character_at_each_pos,
                        post_gap_present_threshold,
                    )
                    for x in positions:
                        out_line[x] = "-"

                    left_after = out_line[seq_start:i]
                    right_after = out_line[i:seq_end]

                    left_ref_data = sum(post_gap_present_threshold[x] for x in range(seq_start, i))
                    left_data = len(left_after) - left_after.count("-")
                    right_ref_data = sum(post_gap_present_threshold[x] for x in range(i, seq_end))
                    right_data = len(right_after) - right_after.count("-")

                    keep_left = False
                    keep_right = False
                    if (get_data_difference(left_data, left_ref_data) < 0.75
                            and get_data_difference(right_data, right_ref_data) < 0.75):
                        keep_left = left_data >= right_data
                        keep_right = not keep_left

                    if get_data_difference(left_data, left_ref_data) < 0.75 and not keep_left:
                        for x in positions:
                            gap_cull.add(x * 3)
                        for x in range(seq_start, i):
                            gap_cull.add(x * 3)
                            out_line[x] = "-"
                        change_made = "Left"

                    if get_data_difference(right_data, right_ref_data) < 0.75 and not keep_right:
                        for x in positions:
                            gap_cull.add(x * 3)
                        for x in range(i, seq_end):
                            gap_cull.add(x * 3)
                            out_line[x] = "-"
                        change_made = "Right"

                non_ref_gap_dash_count = 0
                raw_dash_count = 0

        if change_made:
            bp_after_cull = len(out_line) - out_line.count("-")
            if bp_after_cull < minimum_bp:
                if debug:
                    removed_section = sequence[:seq_start] + sequence[seq_end:]
                    data_removed = len(removed_section) - removed_section.count("-")
                    log.append(
                        f"{header.split('|')[0]},{header},Not enough BP after gap cull,,{bp_after_cull},{data_removed}\n"
                    )
                kicks.append(header)
                aa_out[record_index] = None
            else:
                log.append(f"{header.split('|')[0]},{header},Trimmed {change_made} side,,,\n")
                aa_out[record_index] = (header, "".join(out_line))

            gap_pass_through[header] = gap_cull

    aa_out = [i for i in aa_out if i is not None]
    return aa_out, gap_pass_through, log, kicks


def align_to_aa_order(nt_out, aa_content):
    """Yield NT records in AA header order (candidates only)."""
    nt_out_map = dict(nt_out)
    for header, _ in aa_content:
        if not header.endswith("."):
            yield header, nt_out_map[header]


def do_cluster(ids, ref_coords, id_chomp_distance=100):
    """Cluster candidate IDs by genomic proximity with directional constraints.

    Returns list of (start, end) tuples.
    """
    REQ_SEQ_COVERAGE = 0.5
    clusters = []
    ids.sort(key=lambda x: x[0])

    grouped_ids = defaultdict(list)
    for i, (child_index, seq_coords, start, end) in enumerate(ids):
        node_id = int(child_index.split("&&")[0].split("_")[0])
        grouped_ids[node_id].append((i, child_index, seq_coords, start, end))

    ids_ascending = sorted(grouped_ids.keys())

    def _make_entries(node_id, seq_list):
        return [
            (node_id, len(sc.intersection(ref_coords)) / len(ref_coords), idx)
            for idx, _, sc, _, _ in seq_list
        ]

    def _flush_cluster(cluster):
        if not cluster:
            return
        if len(cluster) >= 2:
            clusters.append((cluster[0][0], cluster[-1][0]))
        elif cluster[0][1] > REQ_SEQ_COVERAGE:
            clusters.append((cluster[0][0], cluster[0][0]))

    current_cluster = []
    current_index = None
    current_seqs = None
    current_direction = "bi"

    for node_id in ids_ascending:
        seq_list = grouped_ids[node_id]
        if not current_cluster:
            current_cluster = _make_entries(node_id, seq_list)
            current_index = node_id
            current_seqs = seq_list
            current_direction = "bi"
            continue

        passed = False
        passing_direction = None

        if node_id - current_index <= id_chomp_distance:
            for _, _, _, start, end in seq_list:
                for _, _, _, cs, ce in current_seqs:
                    if start == cs and end == ce:
                        this_dir = "bi"
                    elif start == cs:
                        this_dir = "forward" if end >= ce else "reverse"
                    else:
                        this_dir = "forward" if start >= cs else "reverse"

                    if current_direction == "bi" or this_dir == "bi" or this_dir == current_direction:
                        passing_direction = this_dir
                        passed = True
                        break
                if passed:
                    break

        if passed:
            current_cluster.extend(_make_entries(node_id, seq_list))
            current_index = node_id
            current_seqs = seq_list
            if passing_direction != "bi":
                current_direction = passing_direction
        else:
            _flush_cluster(current_cluster)
            current_cluster = _make_entries(node_id, seq_list)
            current_index = node_id
            current_seqs = seq_list
            current_direction = "bi"

    _flush_cluster(current_cluster)
    return clusters


def cull_reference_outliers(reference_records, debug):
    """Iteratively remove references with unusually large median distance.

    Returns (kept_records, filtered_log, total_median, allowable, iqr).
    """
    needs_to_check = True
    filtered = []
    while needs_to_check:
        needs_to_check = False
        distances_by_index = defaultdict(list)
        all_distances = []
        indices = {
            i: find_index_pair(rec[1], "-")
            for i, rec in enumerate(reference_records)
        }

        for i, ref1 in enumerate(reference_records[:-1]):
            start1, stop1 = indices[i]
            for j, ref2 in enumerate(reference_records[i + 1:], i + 1):
                start2, stop2 = indices[j]
                start = max(start1, start2)
                stop = min(stop1, stop2)
                if start >= stop:
                    distances_by_index[i].append(1)
                    distances_by_index[j].append(1)
                    continue
                dist = blosum62_distance(ref1[1][start:stop], ref2[1][start:stop]) ** 2
                distances_by_index[i].append(dist)
                distances_by_index[j].append(dist)
                all_distances.append(dist)

        if not all_distances:
            return reference_records, filtered, 0, 0, 0

        total_median = median(all_distances)
        q3, q1 = percentile(all_distances, [75, 25])
        iqr = q3 - q1
        allowable = max(total_median + iqr, 0.02)

        for index, distances in distances_by_index.items():
            this_median = median(distances)
            if this_median > allowable:
                distances_by_index[index] = None
                filtered.append((reference_records[index], this_median, "kicked"))
                needs_to_check = True
            if debug == 2:
                filtered.append((reference_records[index], this_median, ""))

        reference_records = [
            reference_records[i]
            for i in range(len(reference_records))
            if distances_by_index[i] is not None
        ]

    output = [
        reference_records[i]
        for i in range(len(reference_records))
        if distances_by_index[i] is not None
    ]
    return output, filtered, total_median, allowable, iqr


class Flexcull:
    def __init__(
        self, aa_path, nt_path, output_path, amt_matches, debug, bp,
        verbose, compress, gap_threshold, mismatches, column_cull_percent,
        filtered_mat, is_genome, keep_codons, blosum_max_percent,
    ):
        self.aa_input = aa_path
        self.nt_input = nt_path
        self.output = output_path
        self.amt_matches = amt_matches
        self.debug = debug
        self.bp = bp
        self.verbosity = verbose
        self.compress = compress
        self.gap_threshold = gap_threshold
        self.mismatches = mismatches
        self.column_cull_percent = column_cull_percent
        self.filtered_mat = filtered_mat
        self.is_genome = is_genome
        self.keep_codons = keep_codons
        self.blosum_max_percent = blosum_max_percent
        self.jobs_queue = None
        self.results_queue = None

    def do_threaded(self, index):
        """Pull genes from the jobs queue and process them."""
        while True:
            queue_item = self.jobs_queue.get()
            if queue_item is None:
                break
            gene, is_ncg = queue_item
            self.results_queue.put(self.do_gene(gene, is_ncg))
        return index

    def do_gene(self, aa_file, is_ncg):
        """Run FlexCull on a single gene file."""
        gene_path = path.join(self.aa_input, aa_file)
        this_gene = aa_file.split(".")[0]

        printv(f"Doing: {this_gene}", self.verbosity, 2)
        references, candidates = parse_fasta_file(gene_path)

        culled_references = []

        if not references:
            printv(f"No references for {this_gene} after cull", self.verbosity, 1)
            return [], 0, culled_references

        (
            blosum_at_each_pos, character_at_each_pos,
            gap_present_threshold, all_dashes_by_index, column_cull,
        ) = process_refs(
            references, self.gap_threshold, self.column_cull_percent, self.filtered_mat
        )

        log = []
        codon_log = []
        follow_through = {}
        offset = self.amt_matches + 1

        aa_out_path = path.join(self.output, "aa", aa_file.rstrip(".gz"))
        aa_out = references.copy()
        this_seqs = []
        kicks = []

        # Build cluster set for genome rescue
        flattened_set = set()
        if self.is_genome:
            ids = []
            for header, raw_sequence in candidates:
                start, end = find_index_pair(raw_sequence, "-")
                data_cols = {
                    i for i, let in enumerate(raw_sequence[start:end], start)
                    if let != "-"
                }
                ids.append((_extract_node_id(header), data_cols, start, end))

            ref_coords = set()
            for _, sequence in references:
                start, end = find_index_pair(sequence, "-")
                for i, let in enumerate(sequence[start:end], start):
                    if let != "-":
                        ref_coords.add(i)

            clusters = do_cluster(ids, ref_coords)
            if clusters:
                cluster_sets = [set(range(s, e + 1)) for s, e in clusters]
                flattened_set = set.union(*cluster_sets) if cluster_sets else set()

        for header, raw_sequence in candidates:
            sequence = list(raw_sequence)
            node_id = _extract_node_id(header)
            sequence_length = len(sequence)

            cull_start, cull_end, kick = do_cull(
                sequence, sequence_length, offset, self.amt_matches,
                self.mismatches, all_dashes_by_index, character_at_each_pos,
                self.blosum_max_percent, blosum_at_each_pos, gap_present_threshold,
            )

            if not kick:
                out_line = ["-"] * cull_start + sequence[cull_start:cull_end]
                out_line += ["-"] * (sequence_length - len(out_line))

                positions_to_trim = set()
                if not self.is_genome and not is_ncg and not self.keep_codons:
                    out_line, positions_to_trim, kick = cull_codons(
                        out_line, cull_start, cull_end, self.amt_matches,
                        self.mismatches, all_dashes_by_index,
                        character_at_each_pos, gap_present_threshold,
                    )
                    if kick:
                        follow_through[header] = True, 0, 0, []
                        if self.debug:
                            codon_log.append(f"{header},{kick}\n")
                        kick = False

                out_line = "".join(out_line)
                data_length = cull_end - cull_start
                bp_after_cull = len(out_line) - out_line.count("-")

                if node_id in flattened_set or bp_after_cull >= self.bp:
                    follow_through[header] = (False, cull_start, cull_end, positions_to_trim)
                    this_seqs.append((header, out_line, *find_index_pair(out_line, "-")))

                    if self.debug:
                        rescued = " - Rescued" if node_id in flattened_set and bp_after_cull < self.bp else ""
                        removed_section = sequence[:cull_start] + sequence[cull_end:]
                        data_removed = len(removed_section) - removed_section.count("-")
                        log.append(
                            f"{this_gene},{header}{rescued},{cull_start},{cull_end},{data_length},{data_removed}\n"
                        )
                else:
                    follow_through[header] = True, 0, 0, []
                    if self.debug:
                        log.append(f"{this_gene},{header},Kicked,Minimum BP Not Met,{bp_after_cull},\n")

            if kick:
                follow_through[header] = True, 0, 0, []
                if self.debug:
                    log.append(f"{this_gene},{header},Kicked,Zero Data After Cull,0,\n")

        # Column cull and empty column removal
        if this_seqs:
            this_seqs, col_kicks, this_column_cull = column_cull_seqs(
                this_seqs, column_cull, self.gap_threshold
            )
            for header in col_kicks:
                follow_through[header] = True, 0, 0, []

            aa_out, aa_positions_to_keep = delete_empty_columns(aa_out + this_seqs, False)
            if len(aa_out) == len(references):
                return log, culled_references, codon_log

            for kick_header in kicks:
                follow_through[kick_header] = True, 0, 0, []

            if len(aa_out) != len(references):
                write_fasta(aa_out_path, aa_out, self.compress)

                nt_file_name = aa_file.replace(".aa.", ".nt.")
                gene_path = path.join(self.nt_input, nt_file_name)
                references_nt, candidates_nt = parse_fasta_file(gene_path)

                nt_out_path = path.join(self.output, "nt", nt_file_name.rstrip(".gz"))
                nt_out = references_nt.copy()

                for header, sequence in candidates_nt:
                    kick, cull_start, cull_end, positions_to_trim = follow_through[header]
                    if not kick:
                        cull_start_adj = cull_start * 3
                        cull_end_adj = cull_end * 3
                        out_line = ("-" * cull_start_adj) + sequence[cull_start_adj:cull_end_adj]
                        out_line += "-" * (len(sequence) - len(out_line))
                        out_line = join_triplets_with_exclusions(
                            out_line, positions_to_trim, this_column_cull
                        )
                        nt_out.append((header, out_line))

                nt_out = align_col_removal(nt_out, aa_positions_to_keep)
                out_nt = list(align_to_aa_order(nt_out, aa_out))
                write_fasta(nt_out_path, out_nt, self.compress)

        return log, culled_references, codon_log


def main(args, is_genome):
    """Run the flexcull entry point."""
    folder = args.INPUT
    folder_time = TimeKeeper(KeeperMode.DIRECT)
    printv(f"Processing: {folder}", args.verbose, 0)

    orthoset_path = get_orthoset(args.orthoset_input, args.orthoset, folder)
    orthoset_db = RocksDB(path.join(orthoset_path, "rocksdb"), read_only=True)
    orthoset_non_coding_genes = orthoset_db.get("get:nc_genes")
    non_coding_gene = set(orthoset_non_coding_genes.split(",")) if orthoset_non_coding_genes else set()

    if args.gene_finding_mode in {"map", "mapmulti"}:
        aa_path = path.join(folder, "coverage", "pass", "aa")
        nt_path = path.join(folder, "coverage", "pass", "nt")
    else:
        aa_path = path.join(folder, "align", "aa")
        nt_path = path.join(folder, "align", "nt")

    output_path = path.join(folder, args.output)
    if not path.exists(aa_path) or not path.exists(nt_path):
        printv(f"WARNING: Can't find aa ({aa_path}) and nt ({nt_path}) folders. Abort", args.verbose)
        return

    folder_check(output_path)
    file_inputs = _sorted_gene_inputs(aa_path)

    blosum_mode_lower_threshold = _blosum_mode_threshold(args.blosum_strictness)
    mat = BLOSUM(62)
    filtered_mat = {
        key: {sub_key: value for sub_key, value in sub_dict.items() if value > blosum_mode_lower_threshold}
        for key, sub_dict in mat.items()
    }

    flexcull = Flexcull(
        aa_path, nt_path, output_path, args.matches, args.debug,
        args.base_pair, args.verbose, args.compress, args.gap_threshold,
        args.mismatches, args.column_cull, filtered_mat, is_genome,
        args.keep_codons, args.blosum_max_percent,
    )

    if args.processes > 1:
        manager = Manager()
        job_queue = manager.Queue()
        result_queue = manager.Queue()
        for input_gene in file_inputs:
            job_queue.put((input_gene, input_gene in non_coding_gene))
        for _ in range(args.processes):
            job_queue.put(None)
        flexcull.jobs_queue = job_queue
        flexcull.results_queue = result_queue
        with Pool(args.processes) as pool:
            pool.starmap(flexcull.do_threaded, [(i,) for i in range(args.processes)])
        log_components = iter_queue(flexcull.results_queue)
    else:
        log_components = [
            flexcull.do_gene(gene, gene in non_coding_gene) for gene in file_inputs
        ]

    if args.debug:
        log_global = []
        ref_log_global = []
        codon_log_global = []
        for component, ref_kicks, codon_kicks in log_components:
            log_global.extend(component)
            ref_log_global.extend(ref_kicks)
            codon_log_global.extend(codon_kicks)

        log_global.sort()
        log_global.insert(0, "Gene,Header,Cull To Start,Cull To End,Data Length,Data Removed\n")
        _write_lines(path.join(output_path, "Culls.csv"), log_global)

        ref_log_global.insert(0, "Header,Median\n")
        _write_lines(path.join(output_path, "Reference_culls.csv"), ref_log_global)

        codon_log_global.insert(0, "Header,Index\n")
        _write_lines(path.join(output_path, "Codon_culls.csv"), codon_log_global)

    printv(f"Done! Took {folder_time.differential():.2f}s.", args.verbose)
    return True


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre FlexCull")
