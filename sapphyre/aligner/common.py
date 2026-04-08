"""Shared functions for alignment methods.
This module contains functions that are used across different alignment methods.
"""

### Functions to consolidate subalignments ###

from collections import Counter
from os import listdir, path
from sapphyre.utils.parsers import parse_fasta
from sapphyre_tools import find_index_pair


def get_insertions(
    parent_tmpdir: str,
    target_dict: dict[str, str],
    ref_path: str,
    candidate_headers: set[str],
) -> tuple[
    list[int], list[tuple[list[tuple[str, str]], Counter]], list[tuple[str, str]]
]:
    """
    Identifies insertion coordinates introduced by candidate sequences
    across subalignments and generates data to reinsert them.

    Args:
        parent_tmpdir (str): Temp dir containing subalignment outputs (part_*.fa)
        target_dict (dict): Mapping of normalized headers to original headers
        ref_path (str): Path to current reference profile
        candidate_headers (set): Set of candidate sequence headers

    Returns:
        tuple:
            - List of insertion positions
            - List of (candidate seqs, insertion Counter) per part file
            - List of reference (header, sequence) pairs
    """
    subalignments = {}
    global_insertions = Counter()
    refs = []

    # Restore reference headers
    for header, seq in parse_fasta(ref_path, True):
        if header in target_dict:
            refs.append((target_dict[header], seq))
        elif header.endswith("."):
            refs.append((header, seq))

    # Process each part_*.fa file
    for item in listdir(parent_tmpdir):
        if not item.startswith("part_"):
            continue

        references = []
        candidates = []
        for header, seq in parse_fasta(path.join(parent_tmpdir, item), True):
            if header not in candidate_headers:
                references.append(seq)
            else:
                candidates.append((header, seq))

        # A part file with no reference sequences has no insertion columns
        # to contribute to the global profile — skip it.
        if not references:
            continue

        # Find insertion positions: gaps in all refs, but bases in candidates
        insertion_coords = []
        for i in range(len(references[0])):
            if all(seq[i] == "-" for seq in references):
                insertion_coords.append(i - len(insertion_coords))

        this_insertions = Counter(insertion_coords)

        # The global profile holds the maximum gap count per position across
        # all parts, so every part has enough gap columns reserved at that
        # position. Counter's |= is an element-wise max union.
        global_insertions |= this_insertions

        subalignments[item] = (candidates, this_insertions)

    alignment_insertion_coords = []
    for key, value in global_insertions.items():
        alignment_insertion_coords.extend([key] * value)

    # insert_gaps requires positions in ascending order because it tracks
    # gap_offset monotonically as it walks the list.
    alignment_insertion_coords.sort()

    return alignment_insertion_coords, subalignments.values(), refs


def insert_gaps(input_string, positions, existing_gaps=None):
    """
    Inserts gaps into a sequence at the given positions skipping any existing gaps in the profile.

    Args:
    ----
        input_string (str): The sequence to insert gaps into
        positions (list[int]): The positions to insert gaps at
        existing_gaps (dict[int, int]): The existing gaps in the profile
    Returns:
        str: The sequence with gaps inserted
    """
    if existing_gaps is None:
        existing_gaps = {}
    input_string = list(input_string)
    gap_offset = 0

    for coord in positions:
        if existing_gaps.get(coord, 0) > 0:
            gap_offset += 1
            existing_gaps[coord] -= 1
            continue

        input_string.insert(coord + gap_offset, "-")
        gap_offset += 1

    return "".join(input_string)


def insert_refs(refs, alignment_insertion_coords):
    """
    Inserts insertion gaps into the reference sequences at the given positions.

    Args:
    ----
        refs (list[tuple[str, str]]): The reference sequences
        alignment_insertion_coords (list[int]): The insertion coords
    Returns:
    -------
        list[tuple[str, str]]: The reference sequences with gaps inserted
    """
    if not alignment_insertion_coords:
        return list(refs)

    return [
        (header, insert_gaps(seq, alignment_insertion_coords))
        for header, seq in refs
    ]


def insert_sequences(
    subalignments: list, alignment_insertion_coords: list[int]
) -> list[tuple[str, str]]:
    """
    Inserts insertion gaps into the candidate sequences while ignoring and masking existing gaps.

    Args:
    ----
        subalignments (list): The subalignments
        alignment_insertion_coords (list[int]): The insertion coords
    Returns:
    -------
        list[tuple[str, str]]: The candidate sequences with gaps inserted
    """
    out_seqs = []
    if alignment_insertion_coords:
        for seqs, this_msa_insertions in subalignments:
            for header, seq in seqs:
                # insert_gaps decrements existing_gaps as it consumes them,
                # so each sequence needs its own copy of the per-part profile.
                existing_gaps = dict(this_msa_insertions)
                seq = insert_gaps(seq, alignment_insertion_coords, existing_gaps)
                out_seqs.append((header, seq))
    else:
        for seqs, _ in subalignments:
            out_seqs.extend(seqs)

    out_seqs.sort(key=lambda x: find_index_pair(x[1], "-")[0])

    return out_seqs


def postprocess_subalignments(
    parent_tmpdir: str,
    target_dict: dict[str, str],
    ref_path: str,
    candidate_headers: set[str],
) -> list[tuple[str, str]]:
    """
    Postprocesses subalignments to insert gaps and restore headers.

    Args:
        parent_tmpdir (str): Temp dir containing subalignment outputs (part_*.fa)
        target_dict (dict): Mapping of normalized headers to original headers
        ref_path (str): Path to current reference profile
        candidate_headers (set): Set of candidate sequence headers

    Returns:
        List of aligned candidate sequences with restored headers
    """
    insertion_coords, subalignments, refs = get_insertions(
        parent_tmpdir, target_dict, ref_path, candidate_headers
    )
    refs = insert_refs(refs, insertion_coords)
    final_seqs = insert_sequences(subalignments, insertion_coords)

    return refs + final_seqs
