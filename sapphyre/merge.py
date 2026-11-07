"""Merges all sequences per taxa into single sequence in each gene.

PyLint 9.61/10
"""

from __future__ import annotations

from collections import Counter, defaultdict
from operator import itemgetter
from multiprocessing.pool import Pool
from os import makedirs, path, remove
from pathlib import Path
from shutil import rmtree
from typing import Literal

from msgspec import Struct
from numpy import int32
from sapphyre_tools import find_index_pair, get_overlap
from wrap_rocks import RocksDB

from .utils.parsers import make_nt_name, parse_fasta_file, write_fasta
from .utils.core import log_step, logv, get_temp_dir, reset_elapsed
from .utils.common import decode_db, hits_db_path, log_worker_errors, run_root, set_taxa_log

DNA_CODONS = {
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TGT": "C",
    "TGC": "C",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TTT": "F",
    "TTC": "F",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
    "CAT": "H",
    "CAC": "H",
    "ATA": "I",
    "ATT": "I",
    "ATC": "I",
    "AAA": "K",
    "AAG": "K",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATG": "M",
    "AAT": "N",
    "AAC": "N",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGA": "R",
    "AGG": "R",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "AGT": "S",
    "AGC": "S",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TGG": "W",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGA": "*",
    "---": "---",
}


def _is_coord_span(token: str) -> bool:
    """Return True when token matches genomic span format `start-end`."""
    left, sep, right = token.partition("-")
    return bool(sep) and left.isdigit() and right.isdigit()


def candidate_header_fields(header: str) -> list[str]:
    """Return candidate header fields without optional genomic coord/strand suffix."""
    fields = header.split("|")
    if len(fields) >= 6 and _is_coord_span(fields[-2]) and fields[-1] in {"+", "-"}:
        return fields[:-2]
    return fields


def make_seq_dict(sequences: list, data_start: int = None, data_end: int = None) -> tuple:
    """Maps headers to sequences and groups the region into constant-coverage segments.

    Coverage only changes where a sequence starts or ends, so the headers
    present are constant between those breakpoints. Emitting segments avoids
    building an entry per position.

    Args:
    ----
        sequences (list): Sequence records to process.
        data_start (int): First position of the region. Defaults to the earliest start.
        data_end (int): One past the last position. Defaults to the latest end.
    Returns:
    -------
        tuple: (seq_dict, segments), segments being (start, end, headers) with
            headers ordered as in `sequences`.
    """
    seq_dict = {seq.header: seq.sequence for seq in sequences}
    if not sequences:
        return seq_dict, []

    if data_start is None:
        data_start = min(seq.start for seq in sequences)
    if data_end is None:
        data_end = max(seq.end for seq in sequences)

    events = defaultdict(list)
    breakpoints = {data_start, data_end}
    for index, sequence in enumerate(sequences):
        events[sequence.start].append((index, True))
        events[sequence.end].append((index, False))
        if data_start < sequence.start < data_end:
            breakpoints.add(sequence.start)
        if data_start < sequence.end < data_end:
            breakpoints.add(sequence.end)

    # Fold in everything already open at the start of the region
    active = set()
    for position in sorted(position for position in events if position <= data_start):
        for index, opening in events[position]:
            if opening:
                active.add(index)
            else:
                active.discard(index)

    segments = []
    bounds = sorted(breakpoints)
    for segment_start, segment_end in zip(bounds, bounds[1:]):
        if segment_start != data_start:
            for index, opening in events.get(segment_start, ()):
                if opening:
                    active.add(index)
                else:
                    active.discard(index)
        segments.append(
            (
                segment_start,
                segment_end,
                [sequences[index].header for index in sorted(active)],
            ),
        )
    return seq_dict, segments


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


def disperse_into_overlap_groups(taxa_pair: list) -> list[tuple]:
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
                sequence.start, sequence.end, current_region[0], current_region[1], 0
            )
            is None
        ):
            if current_group:
                result.append((current_region, current_group))
            current_region = (sequence.start, sequence.end)
            current_group = [sequence]
        else:
            current_group.append(sequence)
            current_region = expand_region(
                current_region, (sequence.start, sequence.end)
            )

    if current_group:
        result.append((current_region, current_group))

    return result


def calculate_split(
    sequence_a: str, sequence_b: str, comparison_sequences: dict
) -> int:
    """Column where the merge hands over from A to B within their overlap.

    The merge keeps A before the split and B from it on, so a split s scores
    the reference counts of A over [start, s) plus B over [s, end); the last
    best s wins.

    Args:
    ----
        sequence_a (str): str value for sequence a.
        sequence_b (str): str value for sequence b.
        comparison_sequences (dict): dict value for comparison sequences.
    Returns:
    -------
        int: Computed result for calculate split.
    """
    pair_a = find_index_pair(sequence_a, "-")
    pair_b = find_index_pair(sequence_b, "-")

    overlap_start, overlap_end = get_overlap(
        pair_a[0], pair_a[1], pair_b[0], pair_b[1], 1
    )

    # comparison_sequences[i] is a Counter; Counter[missing] == 0, so the
    # explicit membership tests are unnecessary (adding 0 is a no-op).
    # Split at overlap_start: B over the whole overlap.
    base_score = 0
    for i in range(overlap_start, overlap_end):
        base_score += comparison_sequences[i][sequence_b[i]]
    highest_score = base_score
    highest_scoring_pos = overlap_start

    # Moving the split past column i hands that column from B to A.
    for i in range(overlap_start, overlap_end):
        col = comparison_sequences[i]
        base_score += col[sequence_a[i]] - col[sequence_b[i]]
        if base_score >= highest_score:
            highest_score = base_score
            highest_scoring_pos = i + 1
    return highest_scoring_pos


def directory_check(target_output_path) -> str:
    """Creates necessary directories for merge output.

    Args:
    ----
        target_output_path (Any): Path to target output.
    Returns:
    -------
        str: Computed result for directory check.
    """
    tmp_path = get_temp_dir()

    aa_merged_path = path.join(target_output_path, "merge", "aa")
    nt_merged_path = path.join(target_output_path, "merge", "nt")
    rmtree(aa_merged_path, ignore_errors=True)
    rmtree(nt_merged_path, ignore_errors=True)

    makedirs(aa_merged_path)
    makedirs(nt_merged_path)
    if not tmp_path:
        tmp_path = path.join(target_output_path, "tmp")
        makedirs(tmp_path, exist_ok=True)

    return tmp_path


def grab_merge_start_end(taxa_pair: list) -> list[tuple]:
    """Grabs start and end of merge sequences.

    Args:
    ----
        taxa_pair (list): list value for taxa pair.
    Returns:
    -------
        list[tuple]: Tuple containing computed output values.
    """
    merge_start = min(seq.start for seq in taxa_pair)
    merge_end = max(seq.end for seq in taxa_pair)

    return merge_start, merge_end


class Sequence(Struct, frozen=True):
    """Sequence object for merge."""

    start: int32
    end: int32
    header: str
    sequence: str

    def get_count(self, second_run=False) -> str:
        """Return count.

        Args:
        ----
            second_run (Any): Value for second run.
        Returns:
        -------
            str: Computed result for get count.
        """
        fields = candidate_header_fields(self.header)
        if second_run:
            if len(fields) > 4:
                try:
                    return int(fields[4])
                except ValueError:
                    return 1
            return 1

        if len(fields) > 5:
            try:
                return int(fields[5])
            except ValueError:
                return 1
        return 1


def non_overlap_chunks(sequence_list: list) -> list[Sequence]:
    """Group sequences into non-overlapping coordinate chunks.

    Args:
    ----
        sequence_list (list): list value for sequence list.
    Returns:
    -------
        list[Sequence]: Computed result for non overlap chunks.
    """
    current_region = None
    current_group = []

    result = []

    for sequence in sequence_list:
        if (
            current_region is None
            or get_overlap(
                sequence.start, sequence.end, current_region[0], current_region[1], 1
            )
            is None
        ):
            if current_group:
                result.append((current_region, current_group))

            current_region = (sequence.start, sequence.end)
            current_group = [sequence]
        else:
            current_group.append(sequence)
            current_region = expand_region(
                current_region, (sequence.start, sequence.end)
            )

    if current_group:
        result.append((current_region, current_group))

    return result


def do_protein(
    protein: Literal["aa", "nt"],
    gene_path,
    output_dir: Path,
    ref_stats,
    already_calculated_splits,
    gene,
    majority,
    minimum_mr_amount,
    ignore_overlap_chunks,
    special_merge,
    debug,
    min_count,
    second_run,
    aa_order_feed=None,
    aa_sequences=None,
    nfill=False,
):
    """Run protein.

    Args:
    ----
        protein (Literal['aa', 'nt']): Literal['aa', 'nt'] value for protein.
        gene_path (Any): Path to gene.
        output_dir (Path): Directory containing output.
        ref_stats (list): Diamond's top reference taxa for this gene, best first.
        already_calculated_splits (Any): Value for already calculated splits.
        gene (Any): Gene identifier.
        majority (Any): Value for majority.
        minimum_mr_amount (Any): Value for minimum mr amount.
        ignore_overlap_chunks (Any): Value for ignore overlap chunks.
        special_merge (Any): Value for special merge.
        debug (Any): Debug level.
        min_count (Any): Count value for min count.
        second_run (Any): Value for second run.
        aa_order_feed (Any): Value for aa order feed.
        aa_sequences (dict): Filled with candidate AA rows by the aa pass; the nt pass votes on them.
    Returns:
    -------
        Any: Computed result for do protein.
    """
    if aa_order_feed is None:
        aa_order_feed = {}

    references, candidates = parse_fasta_file(gene_path)
    if protein == "aa" and aa_sequences is not None:
        aa_sequences.update(candidates)

    gene_out = []

    # Grab all the reference sequences. Per-column Counters so calculate_split
    # can look up a character's frequency in O(1) instead of a list `in` +
    # `.count()` scan (O(n_refs)) per position.
    comparison_sequences = defaultdict(Counter)
    for header, sequence in references:
        gene_out.append((header, sequence))
        for i, let in enumerate(sequence):
            comparison_sequences[i][let] += 1

    # Grab all the candidate sequences and sort into taxa id based groups
    taxa_groups = {}

    def get_taxa(header: str) -> str:
        """Return taxa.

        Args:
        ----
            header (str): str value for header.
        Returns:
        -------
            str: Computed result for get taxa.
        """
        return candidate_header_fields(header)[2]

    for header, sequence in candidates:
        start, end = find_index_pair(sequence, "-")
        this_object = Sequence(start, end, header, sequence)

        if second_run:
            fields = candidate_header_fields(header)
            if len(fields) > 4:
                try:
                    if int(fields[4]) < min_count:
                        continue
                except ValueError:
                    pass

        taxa = get_taxa(header)
        taxa_groups.setdefault(taxa, []).append(this_object)

    for group_taxa, sequences_to_merge in taxa_groups.items():
        # Sort by start position
        if protein == "aa":
            sequences_to_merge.sort(key=lambda x: (x.start, x.end))
            aa_order = [i.header for i in sequences_to_merge]
            aa_order_feed[group_taxa] = aa_order
        else:
            this_order = aa_order_feed[group_taxa]
            order_index = {h: idx for idx, h in enumerate(this_order)}
            sequences_to_merge.sort(key=lambda x: order_index.get(x.header, len(this_order)))
        # Disperse sequences into clusters of overlap
        if special_merge:
            overlap_groups = non_overlap_chunks(sequences_to_merge)
        elif ignore_overlap_chunks:
            overlap_groups = [
                (grab_merge_start_end(sequences_to_merge), sequences_to_merge)
            ]
        else:
            overlap_groups = disperse_into_overlap_groups(sequences_to_merge)

        for overlap_region, this_sequences in overlap_groups:
            # Use the header of the sequence that starts first as the base
            base_header = this_sequences[0].header
            base_fields = candidate_header_fields(base_header)
            if len(base_fields) < 4:
                continue
            this_gene, _, this_taxa_id, node = base_fields[:4]

            # Create a list of each header and sequence that is present in this overlap region
            consists_of = []

            for sequence in this_sequences:
                # if protein == "aa":
                count = sequence.get_count(second_run=second_run)
                consists_of.append((sequence.header, sequence.sequence, count))

            # Parse fields once per sequence for reuse
            all_fields = [candidate_header_fields(seq.header) for seq in this_sequences]

            # Gets last pipe of each component of a merge
            stitch = "&&".join(
                [fields[3] for fields in all_fields[1:]],
            )

            taxons = [fields[1] for fields in all_fields]
            taxons_filtered = [i for i in taxons if i in ref_stats]
            if not taxons_filtered:
                this_taxa = taxons[0]
            else:
                most_occuring = Counter(taxons_filtered).most_common(1)[0]
                if len(taxons_filtered) > 1 and most_occuring[1] > 1:
                    this_taxa = most_occuring[0]
                elif len(taxons_filtered) == 1:
                    this_taxa = taxons_filtered[0]
                else:
                    # Grab most common
                    for reference in ref_stats:
                        if reference in taxons_filtered:
                            this_taxa = reference
                            break

            if ignore_overlap_chunks:
                total = sum([i[2] for i in consists_of])
                base_header = "|".join(
                    [this_gene, this_taxa, this_taxa_id, f"contig_sequence_{total}"],
                )
                final_header = base_header
            else:
                base_header = "|".join([this_gene, this_taxa, this_taxa_id, node])

                if stitch != "":
                    final_header = f"{base_header}&&{stitch}"
                else:  # If only single component aka no merge occurs don't change header
                    final_header = base_header

            # The overlap region is the first and last index of data
            data_start, data_end = overlap_region

            # As the fasta is aligned the trailing end of all sequences can be assumed to be the same as the length of the last sequence
            trailing_end = len(this_sequences[-1].sequence)

            # Add gap characters until the first data index
            new_merge = ["-"] * data_start

            # Headers covering the region, grouped into constant-coverage segments
            sequences_dict, coverage_segments = make_seq_dict(
                this_sequences,
                data_start,
                data_end,
            )

            # Create a hashmap to store the split quality taxons

            # Single-coverage spans copy as one slice instead of one index per
            # character. Only mixed-coverage spans need the per-cursor split.
            for (
                segment_start,
                segment_end,
                headers_at_current_point,
            ) in coverage_segments:
                amount_of_seqs_at_cursor = len(headers_at_current_point)

                if amount_of_seqs_at_cursor == 0:
                    new_merge.extend(["-"] * (segment_end - segment_start))
                    continue
                if amount_of_seqs_at_cursor == 1:
                    new_merge.extend(
                        sequences_dict[headers_at_current_point[0]][
                            segment_start:segment_end
                        ]
                    )
                    continue

                # If there is more than one sequence at this current index
                splits = amount_of_seqs_at_cursor - 1

                for cursor in range(segment_start, segment_end):
                    next_character = sequences_dict[headers_at_current_point[0]][cursor]

                    # Iterate over each split if cursor is past calculated split
                    # position add from sequence B. We only want to add from one
                    # sequence out of every possible split, so we calculate which
                    # sequence to add from here then add the character to the
                    # final merge in the next line.
                    for split_count in range(splits - 1, -1, -1):
                        header_a = headers_at_current_point[split_count]
                        sequence_a = sequences_dict[header_a]
                        header_b = headers_at_current_point[split_count + 1]
                        sequence_b = sequences_dict[header_b]

                        split_key = header_a + header_b

                        if protein == "aa":
                            if split_key in already_calculated_splits:
                                split_position = already_calculated_splits[split_key]
                            else:
                                split_position = calculate_split(
                                    sequence_a,
                                    sequence_b,
                                    comparison_sequences,
                                )
                                already_calculated_splits[split_key] = split_position

                        elif protein == "nt":
                            split_position = already_calculated_splits[split_key] * 3
                        if cursor >= split_position:
                            next_character = sequence_b[cursor]
                            break

                    new_merge.append(next_character)

            new_merge.extend(["-"] * (trailing_end - data_end))

            # Doing MR Outlier Check
            #
            # Each position of the new merge is checked with each position of overlapping
            # candidates at that point. If majority (args.majority percent) of characters
            # are the same but differ from the character chosen in the merge it will replace
            # it with the majority rules letter.

            if protein == "aa":
                if debug:
                    majority_assignments = ["-"] * len(new_merge)  # Used for debug log

                # Resolve each candidate's bounds once, not per position
                start_ends = {}
                bounded_candidates = []
                for header, sequence, count in consists_of:
                    if header not in start_ends:
                        start_ends[header] = find_index_pair(sequence, "-")
                    start, end = start_ends[header]
                    bounded_candidates.append((sequence, count, start, end))

                for i in range(data_start, data_end):
                    candidate_characters = {}
                    total_characters = 0
                    mode = -999
                    mode_char = None

                    char = new_merge[i]

                    for sequence, count, start, end in bounded_candidates:
                        # If sequence has data at this position
                        if start <= i < end:
                            total_characters += count
                            this_char = sequence[i]

                            char_total = candidate_characters.get(this_char, 0) + count
                            candidate_characters[this_char] = char_total
                            if char_total > mode:
                                mode_char = this_char
                                mode = char_total

                    if (
                        total_characters >= minimum_mr_amount
                        and total_characters > 0
                        and mode / total_characters >= majority
                        and mode_char != char
                    ):
                        new_merge[i] = mode_char
                        if debug:
                            majority_assignments[i] = (
                                "X" if mode_char == "-" else mode_char
                            )

            elif protein == "nt":
                length = len(new_merge)
                # Join once, then slice the string. The previous form built a
                # 3-element list slice and joined it per codon -- 82M joins.
                merged_nt = "".join(new_merge)
                new_merge = [merged_nt[i : i + 3] for i in range(0, length, 3)]

                # Resolve each candidate's bounds once, not per position
                start_ends = {}
                bounded_candidates = []
                for header, sequence, count in consists_of:
                    if header not in start_ends:
                        start_ends[header] = find_index_pair(sequence, "-")
                    start, end = start_ends[header]
                    bounded_candidates.append(
                        (sequence, (aa_sequences or {}).get(header), count, start, end)
                    )

                triplet_data_start = int(data_start / 3)
                triplet_data_end = int(data_end / 3)

                if debug:
                    majority_assignments = ["---"] * len(
                        new_merge,
                    )  # Used for debug log

                for raw_i in range(triplet_data_start, triplet_data_end):
                    i = raw_i * 3
                    char = new_merge[raw_i]

                    # Plain dicts, not Counters: these tallies hold at most a
                    # handful of codons and are rebuilt per column, so Counter's
                    # __missing__/update machinery and most_common's heapq cost
                    # more than the counting. most_common(1) is max() for n == 1.
                    nt_counts = {}
                    total_characters = 0

                    # Vote on the residue each row has in the AA file, so an
                    # IUPAC codon counts as the AA pass counted it.
                    for sequence, aa_seq, count, start, end in bounded_candidates:
                        if start <= i < end:
                            codon = sequence[i : i + 3]
                            aa = aa_seq[raw_i] if aa_seq else DNA_CODONS.get(codon, "X")
                            total_characters += count
                            key = (aa, codon)
                            nt_counts[key] = nt_counts.get(key, 0) + count

                    if total_characters and total_characters >= minimum_mr_amount:
                        # Translate NT triplet counts into AA counts
                        aa_counts = {}
                        for (aa, _codon), cnt in nt_counts.items():
                            aa_counts[aa] = aa_counts.get(aa, 0) + cnt

                        # Figure out what AA occurs the most
                        most_occuring_translated_char, translated_char_count = max(
                            aa_counts.items(), key=itemgetter(1)
                        )

                        # Check to see if its majority
                        perc_appearing = translated_char_count / total_characters

                        if perc_appearing >= majority:
                            # Grab all the NT that map to that AA that triggered majority
                            # Most-occurring NT mapping to that AA. Strict > keeps
                            # the first maximum, matching most_common(1).
                            mode_cand_raw_character = None
                            best_count = -1
                            for (aa, codon), cnt in nt_counts.items():
                                if aa == most_occuring_translated_char and cnt > best_count:
                                    mode_cand_raw_character = codon
                                    best_count = cnt
                            if mode_cand_raw_character != char:
                                new_merge[raw_i] = mode_cand_raw_character
                                if debug:
                                    majority_assignments[raw_i] = (
                                        "XXX"
                                        if mode_cand_raw_character == "---"
                                        else mode_cand_raw_character
                                    )

                    # N-fill: a codon left holding a masked N (merge's row-end fix) has its N bases filled from another
                    # row's codon here that matches its other bases and codes the same residue; most reads wins.
                    if nfill and "N" in new_merge[raw_i]:
                        cur = new_merge[raw_i]
                        cur_aa = next(((a_s[raw_i] if a_s else DNA_CODONS.get(sq[i:i + 3], "X"))
                                       for sq, a_s, _c, st, en in bounded_candidates if st <= i < en and sq[i:i + 3] == cur), None)
                        best, best_count = None, -1
                        for sq, a_s, cnt, st, en in bounded_candidates:
                            if not st <= i < en:
                                continue
                            cod = sq[i:i + 3]
                            if "N" in cod or "-" in cod or any(c != f for c, f in zip(cur, cod) if c != "N"):
                                continue
                            if cur_aa is not None and (a_s[raw_i] if a_s else DNA_CODONS.get(cod, "X")) != cur_aa:
                                continue
                            if cnt > best_count:
                                best, best_count = cod, cnt
                        if best is not None:
                            new_merge[raw_i] = best

            # str.join, not Seq.join: new_merge holds plain codon strings and
            # the result was str()'d anyway. Seq.join isinstance-checks every
            # element, which dominated this loop.
            new_merge = "".join(new_merge)
            gene_out.append((final_header, new_merge))
            if debug:
                # If debug enabled add each component under final merge
                gene_out.append(
                    (
                        f"{this_taxa_id}|MajorityRulesAssigned",
                        "".join(majority_assignments),
                    ),
                )
                for header, sequence, count in consists_of:
                    fields = candidate_header_fields(header)
                    node = fields[3] if len(fields) > 3 else header
                    frame = fields[4] if len(fields) > 4 else ""
                    gene_out.append((f"{node}|{frame}|{count}", sequence))

    output_path = path.join(output_dir, "merge", protein, gene.removesuffix(".gz"))

    return output_path, gene_out, aa_order_feed


@log_worker_errors
def do_gene(
    gene,
    output_dir: Path,
    aa_path,
    nt_path,  # this one
    ref_stats,
    second_run,
    debug,
    majority,
    minimum_mr_amount,
    verbosity,
    ignore_overlap_chunks,
    special_merge,
    compress,
    min_count,
    nfill=True,
) -> None:
    """Merge main loop. Opens fasta file, parses sequences and merges based on taxa.

    Args:
    ----
        gene (Any): Gene identifier.
        output_dir (Path): Directory containing output.
        aa_path (Any): Path to amino-acid FASTA data.
        nt_path (Any): Path to nucleotide FASTA data.
        ref_stats (list): Diamond's top reference taxa for this gene, best first.
        second_run (Any): Value for second run.
        debug (Any): Debug level.
        majority (Any): Value for majority.
        minimum_mr_amount (Any): Value for minimum mr amount.
        verbosity (Any): Verbosity level.
        ignore_overlap_chunks (Any): Value for ignore overlap chunks.
        special_merge (Any): Value for special merge.
        compress (Any): Whether to gzip-compress output files.
        min_count (Any): Count value for min count.
    Returns:
    -------
        None: None.
    """
    already_calculated_splits = {}
    aa_sequences = {}
    logv(f"Doing: {gene}", level=2)

    aa_out_path, aa_data, aa_order_feed = do_protein(
        "aa",
        aa_path,
        output_dir,
        ref_stats,
        already_calculated_splits,
        gene,
        majority,
        minimum_mr_amount,
        ignore_overlap_chunks,
        special_merge,
        debug,
        min_count,
        second_run,
        aa_sequences=aa_sequences,
    )

    nt_out_path, nt_data, _ = do_protein(
        "nt",
        nt_path,
        output_dir,
        ref_stats,
        already_calculated_splits,
        make_nt_name(gene),
        majority,
        minimum_mr_amount,
        ignore_overlap_chunks,
        special_merge,
        debug,
        min_count,
        second_run,
        aa_order_feed=aa_order_feed,
        aa_sequences=aa_sequences,
        nfill=nfill and second_run,
    )

    if nt_data:
        if ignore_overlap_chunks:
            def _taxa_key(rec):
                fields = candidate_header_fields(rec[0])
                return fields[2] if len(fields) > 2 else ""

            aa_data.sort(key=_taxa_key)
            nt_data.sort(key=_taxa_key)
        write_fasta(aa_out_path, aa_data, compress)
        write_fasta(nt_out_path, nt_data, compress)


def do_folder(folder: Path, args):
    """Run folder.

    Args:
    ----
        folder (Path): Path value for folder.
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """

    logv(f"Processing: {path.basename(folder)}", level=0)

    # Reconcile (args.second_run=True) feeds us a flat combined output
    # whose aa/, nt/, align/ live directly under the input folder, with
    # no per-orthoset / iteration<N> nesting.  Use the folder verbatim
    # in that mode; standard pipeline runs still resolve via run_root.
    if getattr(args, "second_run", False):
        orthoset_root = Path(folder)
    else:
        orthoset_root = Path(run_root(str(folder), args.orthoset))
    tmp_dir = directory_check(str(orthoset_root))
    dupe_tmp_file = Path(tmp_dir, "DupeSeqs.tmp")
    # The hits RocksDB only exists for a standard (first) run, and resolving
    # its path needs an orthoset. Reconcile / second run on flat combined
    # input has neither, so skip the lookup when no orthoset was given.
    # Diamond's top reference taxa per gene, best first.
    gene_refs = {}
    if args.orthoset:
        rocks_db_path = Path(hits_db_path(str(folder), args.orthoset))
        if rocks_db_path.exists():
            rocksdb_db = RocksDB(str(rocks_db_path), read_only=True)
            gene_refs = decode_db(rocksdb_db.get_bytes("getall:valid_refs"), dict[str, list],
                                  "getall:valid_refs", "Diamond") or {}
            rocksdb_db.close()  # release the read-only handle

    if args.second_run:
        aa_input = Path(orthoset_root, "aa_blasted")
        nt_input = Path(orthoset_root, "nt_blasted")
        if not aa_input.exists() or not nt_input.exists():
            aa_input = Path(orthoset_root, "align", "aa")
            nt_input = Path(orthoset_root, "align", "nt")
    else:
        input_path = None
        for subfolder in [
            "resolve",
            "clusters",
            "blosum",
        ]:
            if Path(orthoset_root, "outlier", subfolder).exists():
                input_path = Path(orthoset_root, "outlier", subfolder)
                break

        if not input_path or not path.exists(input_path):
            print(input_path)
            logv(f"WARNING: Can't find folder for taxa, {folder}", level=0)
            return

        aa_input = Path(input_path, "aa")
        nt_input = Path(input_path, "nt")

    target_genes = []
    for item in aa_input.iterdir():
        if item.suffix in [".fa", ".gz", ".fq", ".fastq", ".fasta"]:
            target_genes.append(item.name)

    if args.processes > 1:
        arguments = []
        for target_gene in target_genes:
            target_aa_path = Path(aa_input, target_gene)
            target_nt_path = Path(nt_input, make_nt_name(target_gene))
            arguments.append(
                (
                    target_gene,
                    orthoset_root,
                    target_aa_path,
                    target_nt_path,
                    gene_refs.get(target_gene.split(".")[0], []),
                    args.second_run,
                    args.debug,
                    args.majority,
                    args.majority_count,
                    args.verbose,
                    args.ignore_overlap_chunks,
                    args.special_merge,
                    args.compress,
                    args.min_count,
                    not getattr(args, "no_nfill", False),
                ),
            )
        with Pool(args.processes) as pool:
            pool.starmap(do_gene, arguments, chunksize=1)
    else:
        for target_gene in target_genes:
            target_aa_path = path.join(aa_input, target_gene)
            target_nt_path = path.join(nt_input, make_nt_name(target_gene))
            do_gene(
                target_gene,
                orthoset_root,
                target_aa_path,
                target_nt_path,
                gene_refs.get(target_gene.split(".")[0], []),
                args.second_run,
                args.debug,
                args.majority,
                args.majority_count,
                args.verbose,
                args.ignore_overlap_chunks,
                args.special_merge,
                args.compress,
                args.min_count,
                not getattr(args, "no_nfill", False),
            )
    log_step("Done!", elapsed=True)

    if path.exists(dupe_tmp_file):
        remove(dupe_tmp_file)


def main(args):
    """Run the merge entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    if not all(path.exists(i) for i in args.INPUT):
        logv("ERROR: All folders passed as argument must exists.", level=0)
        return False
    for folder in args.INPUT:
        reset_elapsed()  # taxa boundary
        set_taxa_log(folder, args)
        do_folder(Path(folder), args)
    if len(args.INPUT) > 1 or not args.verbose:
        log_step("", "overall.", module=True, level=0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre MergeOverlap"
    raise Exception(
        msg,
    )
