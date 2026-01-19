from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
import re
import copy
from statistics import median
from msgspec import Struct
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    dumb_consensus_dupe,
    get_overlap,
    find_index_pair,
    is_same_kmer,
    constrained_distance,
)
from ..utils.directional_cluster import cluster_ids, quick_rec

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import printv


def check_covered_bad_regions(consensus, min_ambiguous, ambig_char='X', max_distance=18):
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

def make_duped_consensus(
    raw_sequences: list, threshold: float
) -> str:
    bundled_seqs = [(seq, int(header.split("|")[5])) for header, seq in raw_sequences if header[-1] != "."]
    return dumb_consensus_dupe(bundled_seqs, threshold, 0)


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
                self.sequence[:overlap_coord // 3]
                + node_2.sequence[overlap_coord // 3 : node_2.end]
                + self.sequence[node_2.end :]
            )

            self.nt_sequence = (
                self.nt_sequence[:overlap_coord // 3]
                + node_2.nt_sequence[overlap_coord // 3 : node_2.end * 3]
                + self.nt_sequence[node_2.end * 3 :]
            )

        # If node_2 contains self
        elif self.start >= node_2.start and self.end <= node_2.end:
            self.sequence = (
                node_2.sequence[:overlap_coord // 3]
                + self.sequence[overlap_coord // 3 : self.end]
                + node_2.sequence[self.end :]
            )

            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord // 3]
                + self.nt_sequence[overlap_coord // 3 : self.end * 3]
                + node_2.nt_sequence[self.end * 3 :]
            )

            self.start = node_2.start
            self.end = node_2.end
        # If node_2 is to the right of self
        elif node_2.start >= self.start:
            self.sequence = (
                self.sequence[:overlap_coord // 3] + node_2.sequence[overlap_coord // 3:]
            )

            self.nt_sequence = (
                self.nt_sequence[:overlap_coord // 3] + node_2.nt_sequence[overlap_coord // 3:]
            )

            self.end = node_2.end
        # If node_2 is to the left of self
        else:
            self.sequence = (
                node_2.sequence[:overlap_coord // 3] + self.sequence[overlap_coord // 3:]
            )

            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord // 3] + self.nt_sequence[overlap_coord // 3:]
            )

            self.start = node_2.start

        # Save node_2 and the children of node_2 to self
        self.children.append(node_2.header)
        self.children.extend(node_2.children)

    def clone(self):
        return NODE(self.header, self.frame, self.sequence, self.nt_sequence, self.start, self.end, self.children)

    def contig_header(self):
        """
        Generates a header containg the contig node and all children nodes for debug

        Returns:
        -------
            str: The contig header
        """
        contig_node = self.header.split("|")[3]
        children_nodes = "|".join([i.split("|")[3] for i in self.children])
        return f"CONTIG_{contig_node}|{children_nodes}"


def simple_assembly(nodes, min_merge_overlap_percent):
    merged = set()
    for i, node in enumerate(nodes):
        if i in merged:
            continue
        merge_occured = True
        while merge_occured:
            merge_occured = False
            for j, node_b in enumerate(nodes):
                if j in merged:
                    continue
                if i == j:
                    continue

                overlap_coords=  get_overlap(node.start*3, node.end*3, node_b.start*3, node_b.end*3, 1)
                if overlap_coords:
                    overlap_amount = overlap_coords[1] - overlap_coords[0]
                    overlap_percent = overlap_amount / ((node.end - node.start) * 3 )
                    if overlap_percent < min_merge_overlap_percent:
                        continue


                    kmer_a = node.nt_sequence[overlap_coords[0]:overlap_coords[1]]
                    kmer_b = node_b.nt_sequence[overlap_coords[0]:overlap_coords[1]]

                    if not is_same_kmer(kmer_a, kmer_b):
                        continue

                    merged.add(j)

                    overlap_coord = overlap_coords[0]
                    merge_occured = True
                    node.extend(node_b, overlap_coord)

                    nodes[j] = None

    nodes = [node for node in nodes if node is not None]

    return nodes


def identity(nodes_in_region, best_index, allowed_mismatches):
    indices = [i for i, node in enumerate(nodes_in_region) if i != best_index]
    best_node = nodes_in_region[best_index]
    #best_length = len(best_node.sequence) - best_node.sequence.count("-")
    extend_region = set()
    for i in indices:
        node = nodes_in_region[i]
        overlap_coords = get_overlap(best_node.start, best_node.end, node.start, node.end, 1)
        if overlap_coords is None:
            continue
        kmer_node = node.sequence[overlap_coords[0]:overlap_coords[1]]
        kmer_best = best_node.sequence[overlap_coords[0]:overlap_coords[1]]
        distance = constrained_distance(kmer_node, kmer_best)
        # node_length = len(node.sequence) - node.sequence.count("-")

        # if node_length < best_length * (1 - length_percentage):
        #     continue

        if distance < allowed_mismatches:
            extend_region.add(i)

    return extend_region


def indices_that_resolve(nodes, sequences_out_of_region, merge_percent):
    """
    This function is used to find the longest sequence in the list of sequences_out_of_region
    that can be merged into the list of nodes. If a sequence is found that can be merged,
    it is removed from the list of sequences_out_of_region and added to the list of nodes.
    """
    indices = []
    for i, node in enumerate(nodes):
        this_seq_out = copy.deepcopy(sequences_out_of_region)
        has_unambig_overlap = False
        for node_b in this_seq_out:
            overlap_coords = get_overlap(node.start, node.end, node_b.start, node_b.end, 1)

            if overlap_coords:
                overlap_amount = overlap_coords[1] - overlap_coords[0]
                overlap_percent = overlap_amount / (node.end - node.start)

                if overlap_percent > merge_percent:
                    has_unambig_overlap = True
                    break

        if has_unambig_overlap:
            indices.append(i)

    return indices


def del_cols(sequence, columns, nt=False):
    """
    Mask (do not remove) specified columns.
    - AA mode: replace selected indices with '-'
    - NT mode: replace selected codons with '---'
    Keeps sequence length unchanged (required by downstream consensus code).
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

        codons = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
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
    data_cols = 0
    for i in range(len(aa_seqs[0])):
        for seq in aa_seqs:
            if seq[i] != "-":
                data_cols += 1
                break

    return data_cols / ref_avg_len

def calculate_split(node_a, node_b, overlapping_coords: tuple, ref_consensus: dict) -> int:
    """
    O(L) version of calculate_split using prefix sums.
    Preserves existing scoring rules and tie-breaking behavior.
    """
    overlap_start, overlap_end = overlapping_coords
    L = overlap_end - overlap_start  # note: end is exclusive in the original slicing logic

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

    # Scan splice positions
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


def _scan_gap_run(seq: str, ref_has_data: list, i: int) -> tuple:
    """
    Given seq[i] == '-', return (j, ref_supported_cols) where j is first index after the run.
    """
    n = len(seq)
    j = i
    ref_supported = 0
    while j < n and seq[j] == "-":
        if ref_has_data[j]:
            ref_supported += 1
        j += 1
    return j, ref_supported


def _block_is_real(total_res: int, best_contig: int, anchor_run: int, tail_max_data: int) -> bool:
    # "Real" continuation either has a decent contiguous run or enough total residues.
    return best_contig >= anchor_run or total_res > tail_max_data


def pick_final_block_start(
    seq: str,
    ref_has_data: list,
    min_ref_supported_gap: int,
    anchor_run: int,
    tail_max_data: int,
) -> int:
    """
    Single left-to-right pass that segments by large ref-supported gaps and returns the start
    index of the *best* block.

    "Best" is chosen by maximizing the total number of non-gap residues in the block.
    This avoids picking a small rightmost tail fragment when an earlier block
    contains far more data.

    "Real" means it has either:
      - a contiguous non-gap run >= anchor_run, OR
      - total residues > tail_max_data

    This keeps the intended main block while ignoring tiny tail fragments that can appear
    after large gaps near the right edge (the failure mode in NODE_42180).

    Fallbacks:
      - if no real block exists, return the start of the non-empty block with most residues
      - if the whole sequence is empty, return 0
    """

    n = len(seq)
    block_start = 0
    total_res = 0
    contig = 0
    best_contig = 0
    best_nonempty_start = None
    best_nonempty_res = -1

    best_real_start = None
    best_real_res = -1


    i = 0
    while i < n:
        c = seq[i]
        if c == "-":
            contig = 0
            j, ref_supported = _scan_gap_run(seq, ref_has_data, i)
            if ref_supported >= min_ref_supported_gap:
                # boundary large gap: close block [block_start, i)
                if total_res > 0:
                    if total_res > best_nonempty_res:
                        best_nonempty_res = total_res
                        best_nonempty_start = block_start

                    if _block_is_real(total_res, best_contig, anchor_run, tail_max_data):
                        if total_res > best_real_res:
                            best_real_res = total_res
                            best_real_start = block_start
                # reset for next block after the gap
                block_start = j
                total_res = 0
                best_contig = 0
                contig = 0
            i = j
            continue
        else:
            total_res += 1
            contig += 1
            if contig > best_contig:
                best_contig = contig
            i += 1

    # close final block [block_start, n)
    if total_res > 0:
        if total_res > best_nonempty_res:
            best_nonempty_res = total_res
            best_nonempty_start = block_start
        if _block_is_real(total_res, best_contig, anchor_run, tail_max_data):
            if total_res > best_real_res:
                best_real_res = total_res
                best_real_start = block_start

    if best_real_start is not None:
        return best_real_start
    if best_nonempty_start is not None:
        return best_nonempty_start
    return 0


def trim_sparse_tail_end(
    seq: str,
    ref_has_data: list,
    start: int,
    min_ref_supported_gap: int,
    anchor_run: int,
    tail_max_data: int,
) -> int:
    """
    Single right-to-left pass (within [start, n)) that trims *sparse tails* that occur after
    one or more large ref-supported gaps near the right edge.

    Mechanism:
      - Walk from right to left, accumulating residue stats for the current tail segment.
      - When we hit a large ref-supported gap, we decide whether the segment to its right is
        "real". If it is NOT real (short/sparse), we trim it (set end to the gap start),
        reset tail stats, and continue scanning left to catch earlier large gaps.
      - Stop once we encounter a large gap where the segment to its right IS real (we keep it).

    Returns the new end index (exclusive) for the kept region.
    """
    n = len(seq)
    end = n

    # Stats for the segment (i+1 .. end) while scanning left
    total_res = 0
    contig = 0
    best_contig = 0

    i = n - 1
    while i >= start:
        # Ignore anything already to the right of the current end
        if i >= end:
            i = end - 1
            continue

        c = seq[i]
        if c == "-":
            contig = 0
            # scan gap run to the left
            j = i
            ref_supported = 0
            while j >= start and seq[j] == "-":
                if ref_has_data[j]:
                    ref_supported += 1
                j -= 1
            gap_start = j + 1  # first '-' of the run
            gap_end = i + 1    # exclusive

            if ref_supported >= min_ref_supported_gap:
                # Decide whether tail (gap_end..end) is real.
                #
                # For tail trimming we intentionally use a stricter rule than
                # the "real block" definition used when selecting the main block start.
                # A short contiguous tail fragment can satisfy anchor_run but still
                # be an artifact that should be trimmed if it contains little data.
                #
                # So: only keep the tail segment if it has > tail_max_data residues.
                if total_res <= tail_max_data:
                    # Trim sparse tail and keep scanning for earlier large gaps
                    end = gap_start
                    total_res = 0
                    best_contig = 0
                    contig = 0
                    i = j
                    continue
                else:
                    # Tail is real; stop.
                    break

            i = j
            continue
        else:
            total_res += 1
            contig += 1
            if contig > best_contig:
                best_contig = contig
            i -= 1

    return end

def mask_outside(seq: str, keep_start: int, keep_end: int) -> str:
    if keep_start <= 0 and keep_end >= len(seq):
        return seq
    s = list(seq)
    for i in range(0, keep_start):
        s[i] = "-"
    for i in range(keep_end, len(s)):
        s[i] = "-"
    return "".join(s)


def apply_singlepass_trim(aa_nodes, x_positions, ref_gap_percent):
    """
    Computes reference mask once, then trims nodes and updates both 
    AA and NT sequences via del_cols.
    """
    if not aa_nodes:
        return

    # Configuration
    max_allowed_gaps_in_ref = 0.33
    min_gaps = 10
    anchor = 12
    max_tail = 25

    # Calculate reference mask ONCE for the whole MSA
    msa_length = len(aa_nodes[0].sequence)
    ref_has_data = [
        ref_gap_percent.get(i, 1.0) < max_allowed_gaps_in_ref 
        for i in range(msa_length)
    ]

    for node in aa_nodes:
        # Get indices from both ends
        left_trim_point = pick_final_block_start(
            node.sequence,
            ref_has_data=ref_has_data,
            min_ref_supported_gap=min_gaps,
            anchor_run=anchor,
            tail_max_data=max_tail,
        )
        
        right_trim_point = trim_sparse_tail_end(
            node.sequence,
            ref_has_data=ref_has_data,
            start=left_trim_point,
            min_ref_supported_gap=min_gaps,
            anchor_run=anchor,
            tail_max_data=max_tail,
        )
        
        to_trim = set()
        
        if left_trim_point is not None:
            to_trim.update(set(range(node.start, left_trim_point)))
            
        if right_trim_point is not None:
            to_trim.update(set(range(right_trim_point, node.end)))

        # Apply using the standard del_cols utility
        
        if to_trim:
            # Mask AA sequence
            node.sequence = del_cols(node.sequence, to_trim, nt=False)
            
            # Mask NT sequence (handles 3x codon logic automatically)
            node.nt_sequence = del_cols(node.nt_sequence, to_trim, nt=True)
            
            if len(node.sequence) - node.sequence.count("-") == 0:
                continue
            
            # Synchronize with global x_positions and node bounds
            x_positions[node.header].update(to_trim)
            node.start, node.end = find_index_pair(node.sequence, "-")
            
            
# TODO Make this a module
def log_excised_consensus(
    gene: str,
    input_path: Path,
    output_path: Path,
    compress: bool,
    excise_overlap_merge,
    excise_overlap_ambig,
    excise_region_overlap,
    excise_consensus,
    excise_maximum_depth,
    excise_minimum_ambig,
    allowed_distance,
    no_dupes,
    node_to_gff_data,
):
    """
    By default, this does non-dupe consensus. If you pass "dupes=True", it will call
    the dupe-weighted version of consensus. If dupes is enable, the program needs dupe counts
    in the standard rocksDB location.

    Consensus_threshold is a value between 0.0 and 1.0 which represents a ratio.
    At each location, a bp is chosen as the consensus bp if the ratio of occurrences/total_characters_at_location
    exceeds the consensus_threshold. Raising this value makes the selection more strict. If you want this to match
    the default in outlier.py, set this to 0.65

    After the consensus sequence is made, the tail is checked for excessive X placeholder characters.
    Excise_threshold is a value between 0.0 and 1.0, which represents the maximum allowable ratio of X/total_characters.
    The tail is checked in blocks of 16 characters. The block checks are cumulative, so the percentage at each block is
    affected directly by all the preceding blocks. For example, if there are 8 X in the first block, and 10 X in the
    second block, the percentage at the second block is calculated as (10+8)/(16+16) = 18/32 = 0.5625 .
    Lowering this value makes the check more strict. Small changes in the excise_threshold can result in
    disproportionately large increases in truncation. My best results happen around 0.40 so far.

    The first field in the log file is the gene name.
    The second field in the log file is the cut-index in regular slice notation. It starts at the index of the
    first removed character, inclusive. The end is the length of the string, which is exclusive.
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
    ref_gap_percent = {}
    for header, seq in raw_aa:
        if header.endswith('.'):
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq[start:end], start):
                if bp != "-":
                    reference_cluster_data.add(i)
                ref_consensus[i].append(bp)

            ref_lens.append(bp_count(seq))
            continue

        aa_nodes.append(NODE(header, int(header.split("|")[4]), seq, None, *find_index_pair(seq, "-"), []))

    for i, bp in ref_consensus.items():
        if bp:
            ref_gap_percent[i] = bp.count("-") / len(bp)

    ref_avg_len = sum(ref_lens) / len(ref_lens)
    kicked_headers = set()

    ids = []
    
    raw_sequences = {header: del_cols(seq, x_positions[header], True) for header, seq in parse_fasta(str(nt_in))}
    for node in aa_nodes:
        nt_seq = raw_sequences[node.header]
        node.nt_sequence = nt_seq
    
    apply_singlepass_trim(aa_nodes, x_positions, ref_gap_percent)

    for node in aa_nodes:
        node_kmer = node.sequence[node.start:node.end]
        data_len = bp_count(node_kmer)
        if data_len < 15:
            log_output.append(f"Kicking {node.header} due to < 15 bp")
            kicked_headers.add(node.header)
            continue
        
        if node.header in kicked_headers:
            continue
        
        start, end = find_index_pair(node.sequence, "-")
        parent, genomic_start = node_to_gff_data[node.header.split("|")[3].replace("NODE_","")]
        ids.append(
            quick_rec(
                node.header,
                node.frame,
                node.sequence,
                start,
                end,
                parent,
                genomic_start,
            )
        )

    # STEP 2: compute walls from GFF subtraction
    joining_nodes = {
        rec.node.replace("NODE_", "")
        for rec in ids
    }

    wall_positions = defaultdict(list)
    for node, (parent, start) in node_to_gff_data.items():
        if node not in joining_nodes:
            wall_positions[parent].append(start)


    max_gap_size = round(len(aa_nodes[0].sequence) * 0.3) # Half MSA length
    clusters, _, cluster_csv_data = cluster_ids(gene, ids, 100, max_gap_size, reference_cluster_data, median(ref_lens), output_csv=True, wall_positions=wall_positions,) #TODO: Make distance an arg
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

            aa_subset = [node for node in aa_nodes if node.header not in kicked_headers and node.header.split("|")[3] in cluster_set]

            sequences = [node.nt_sequence for node in aa_subset]
            if not sequences:
                break

            if not no_dupes:
                nt_sequences = [(node.header, node.nt_sequence) for node in aa_subset]
                consensus_seq = make_duped_consensus(
                    nt_sequences, excise_consensus
                )
            else:
                consensus_seq = dumb_consensus(sequences, excise_consensus, 0)

            consensus_seq = convert_consensus(sequences, consensus_seq)
            region_start, region_end = check_covered_bad_regions(consensus_seq, excise_minimum_ambig)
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

                    overlap_coords = get_overlap(region_start, region_end, node.start * 3, node.end * 3, 1)
                    if overlap_coords:
                        overlap_amount = overlap_coords[1] - overlap_coords[0]
                        overlap_percent = overlap_amount / (node.end - node.start)
                        if overlap_percent >= excise_region_overlap: # Adjustable percent
                            sequences_in_region.append(aa_subset[i])
                        else:
                            sequences_out_of_region.append(aa_subset[i])

                if len(sequences_in_region) > excise_maximum_depth:
                    continue

                cluster_resolve_failed = True
                nodes_in_region = None

                log_output.append(f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}")
                
                aa_subset.sort(key = lambda node: node.start)
                for (_, prev_node), (i, node) in combinations(enumerate(aa_subset), 2):
                    
                    if prev_node.header in kicked_headers or node.header in kicked_headers:
                        continue
                    
                    overlapping_coords = get_overlap(node.start, node.end, prev_node.start, prev_node.end, 1)
                    if overlapping_coords:
                        kmer = node.sequence[overlapping_coords[0]:overlapping_coords[1]]
                        prev_kmer = prev_node.sequence[overlapping_coords[0]:overlapping_coords[1]]

                        if is_same_kmer(kmer, prev_kmer):
                            continue

                        splice_index = calculate_split(prev_node, node, overlapping_coords, ref_consensus)
                        prev_positions = set()
                        node_positions = set()

                        consecutive_match = True
                        for x in range(splice_index - 1, node.start - 1, -1):
                            if consecutive_match and node.sequence[x] == prev_node.sequence[x]:
                                continue

                            consecutive_match = False
                            node_positions.add(x)

                        for x in range(splice_index, prev_node.end):
                            prev_positions.add(x)

                        log_output.append(f">{prev_node.header} vs {node.header}")
                        log_output.append(f"Split at {splice_index}")

                        prev_node.sequence = del_cols(prev_node.sequence, prev_positions)
                        node.sequence = del_cols(node.sequence, node_positions)

                        cluster_resolve_failed = False

                        if len(prev_node.sequence) - prev_node.sequence.count("-") < 15:
                            log_output.append(f"Kicking {prev_node.header} due to < 15 bp after splice")
                            kicked_headers.add(prev_node.header)


                        if len(node.sequence) - node.sequence.count("-") < 15:
                            log_output.append(f"Kicking {node.header} due to < 15 bp after splice")
                            kicked_headers.add(node.header)


                        prev_node.nt_sequence = del_cols(prev_node.nt_sequence, prev_positions, True)
                        node.nt_sequence = del_cols(node.nt_sequence, node_positions, True)

                        node.start, node.end = find_index_pair(node.sequence, "-")
                        prev_node.start, prev_node.end = find_index_pair(prev_node.sequence, "-")

                        x_positions[node.header].update(node_positions)
                        x_positions[prev_node.header].update(prev_positions)

                if cluster_resolve_failed:
                    sequences_in_region = copy.deepcopy(sequences_in_region)
                    nodes_in_region = simple_assembly(sequences_in_region, excise_overlap_ambig)

                    node_indices = indices_that_resolve(nodes_in_region, sequences_out_of_region, excise_overlap_merge)

                    keep_indices = set()
                    if node_indices:
                        best_index = max(node_indices, key=lambda x: len(nodes_in_region[x].sequence) - nodes_in_region[x].sequence.count("-"))
                        keep_indices.update([best_index])

                        similar_indices = identity(nodes_in_region, best_index, allowed_distance)
                        keep_indices.update(similar_indices)

                    for i, node in enumerate(nodes_in_region):
                        if i in keep_indices:
                            continue

                        kicked_headers.add(node.header)
                        kicked_headers.update(node.children)

                if sequences_in_region:
                    log_output.append(f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}")
                    if nodes_in_region:
                        log_output.extend([f">{node.contig_header()}_{'kept' if i in keep_indices else 'kicked'}\n{node.nt_sequence}" for i, node in enumerate(nodes_in_region)])
                    else:
                        log_output.extend([f">{node.header}_{'kept' if node.header not in kicked_headers else 'kicked'}\n{node.nt_sequence}" for node in sequences_in_region])
                    log_output.append("\n")
        if recursion_max <= 0:
            break

    aa_output = [(header, del_cols(seq, x_positions[header])) for header, seq in raw_aa if header not in kicked_headers]

    aa_has_candidate = False
    for header, _ in aa_output:
        if not header.endswith("."):
            aa_has_candidate = True
            break

    if aa_has_candidate:
        gene_coverage = get_coverage([seq for header, seq in aa_output if header[-1] != "."], ref_avg_len)
        req_coverage = 0.4
        if gene_coverage < req_coverage:
            log_output.append(f">{gene}_kicked_coverage_{gene_coverage}_of_{req_coverage}\n{consensus_seq}")
            return log_output, False, False, gene, False, len(aa_nodes), this_rescues, cluster_csv_data, trim_info, kept_nodes

        write_fasta(aa_out, aa_output, compress)
        nt_output = [(header, del_cols(seq, x_positions[header], True)) for header, seq in raw_sequences.items() if header not in kicked_headers]
        write_fasta(nt_out, nt_output, compress)

        def count_trimmed_codons(raw_seq, final_seq):
            raw_codons = [raw_seq[i:i + 3] for i in range(0, len(raw_seq), 3)]
            final_codons = [final_seq[i:i + 3] for i in range(0, len(final_seq), 3)]

            first_kept = next((i for i, codon in enumerate(final_codons) if codon != "---"), None)
            if first_kept is None:
                return None
            last_kept = len(final_codons) - 1 - next(
                (i for i, codon in enumerate(reversed(final_codons)) if codon != "---"),
                None,
            )

            left_trim = sum(1 for i in range(0, first_kept) if raw_codons[i] != "---")
            right_trim = sum(1 for i in range(last_kept + 1, len(raw_codons)) if raw_codons[i] != "---")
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

        return log_output, had_region, False, False, gene, len(kicked_headers), this_rescues, cluster_csv_data, trim_info, kept_nodes
    return log_output, had_region, gene, False, None, len(kicked_headers), this_rescues, cluster_csv_data, trim_info, kept_nodes


def main(args, sub_dir):
    timer = TimeKeeper(KeeperMode.DIRECT)
    if args.excise_overlap_merge > 1.0:
        if 0 < args.excise_overlap_merge <= 100:
            args.excise_overlap_merge = args.excise_overlap_merge / 100
        else:
            raise ValueError(
                "Cannot convert excise_overlap_merge to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.excise_overlap_ambig > 1.0:
        if 0 < args.excise_overlap_ambig <= 100:
            args.excise_overlap_ambig = args.excise_overlap_ambig / 100
        else:
            raise ValueError(
                "Cannot convert excise_overlap_ambig to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.excise_consensus > 1.0:
        if 0 < args.excise_consensus <= 100:
            args.excise_consensus = args.excise_consensus / 100
        else:
            raise ValueError(
                "Cannot convert excise_consensus to a percent. Use a decimal or a whole number between 0 and 100"
            )
    if args.excise_region_overlap > 1.0:
        if 0 < args.excise_region_overlap <= 100:
            args.excise_region_overlap = args.excise_region_overlap / 100
        else:
            raise ValueError(
                "Cannot convert excise_region_overlap to a percent. Use a decimal or a whole number between 0 and 100"
            )

    folder = args.INPUT
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    output_folder = Path(folder, "outlier", "excise")

    output_aa_folder = output_folder.joinpath("aa")
    output_nt_folder = output_folder.joinpath("nt")

    if not path.exists(output_aa_folder):
        makedirs(str(output_aa_folder), exist_ok=True)
        makedirs(str(output_nt_folder), exist_ok=True)

    aa_input = input_folder.joinpath("aa")

    compress = args.compress
    no_dupes = False
    
    node_to_gff_data = {}
    expected_gff_path = path.join(folder, "coords", args.orthoset+"_coords.gff")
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
    log_path = Path(output_folder, "excise_regions.txt")
    gene_log_path = Path(output_folder, "excise_genes.txt")
    if args.processes > 1:
        arguments = [
            (
                gene,
                input_folder,
                output_folder,
                compress,
                args.excise_overlap_merge,
                args.excise_overlap_ambig,
                args.excise_region_overlap,
                args.excise_consensus,
                args.excise_maximum_depth,
                args.excise_minimum_ambig,
                args.excise_allowed_distance,
                no_dupes,
                node_to_gff_data,
            )
            for gene in genes
        ]
        with Pool(args.processes) as pool:
            results = pool.starmap(log_excised_consensus, arguments)
    else:
        results = []
        for gene in genes:
            results.append(
                log_excised_consensus(
                    gene,
                    input_folder,
                    output_folder,
                    compress,
                    args.excise_overlap_merge,
                    args.excise_overlap_ambig,
                    args.excise_region_overlap,
                    args.excise_consensus,
                    args.excise_maximum_depth,
                    args.excise_minimum_ambig,
                    args.excise_allowed_distance,
                    no_dupes,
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

    for gene_log, gene_has_ambig, gene_has_no_resolution, gene_coverage_kick, gene_has_resolution, gene_kicked_seq, gene_rescues, gene_csv_data, gene_trim_info, gene_kept_nodes in results:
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
        with output_folder.joinpath("splice_clusters.csv").open("w") as csv_fp:
            csv_fp.write("gene,cluster_index,total_nodes_in_cluster,cluster_coverage,ambiguous_positions,ambiguous_fraction,nodes_in_cluster\n")
            csv_fp.write("\n".join(csv_log))

    if path.exists(expected_gff_path) and kept_nodes:
        splice_gff_path = output_folder.joinpath(f"{args.orthoset}_splice_coords.gff")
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

                gff_lines.append("\t".join(fields))

        if gff_lines:
            with splice_gff_path.open("w") as fp:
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
            f.write(f"{len(kicked_no_resolve)} gene(s) kicked due to no seqs with resolution:\n")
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
    MSG = "Cannot be called directly, please use the module:\nsapphyre excise"
    raise RuntimeError(
        MSG,
    )
