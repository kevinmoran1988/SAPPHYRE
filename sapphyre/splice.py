from collections import defaultdict
from itertools import combinations, groupby, product
from math import ceil, floor
from multiprocessing import Pool
from operator import itemgetter
from os import listdir, makedirs, path, system
from pathlib import Path
from shutil import move
import copy
from statistics import median
from tempfile import NamedTemporaryFile
from time import time
from msgspec import Struct, json
from pyfamsa import Aligner, Alignment, GappedSequence, Sequence
from .aligner import codon_map_nt
from openpyxl.utils.cell import get_column_letter # Borrow the get col letter function from excel

from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    dumb_consensus_dupe,
    find_index_pair,
    get_overlap,
    constrained_distance,
    bio_revcomp,
    join_with_exclusions,
    join_triplets_with_exclusions,
)
from Bio.Seq import Seq
from wrap_rocks import RocksDB
from .utils.directional_cluster import cluster_ids, node_to_ids, quick_rec, within_distance

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.core import get_temp_dir, printv
from .utils.common import get_node_to_seq
from .utils.parsers import parse_fasta, write_fasta

def make_duped_consensus(
    raw_sequences: list, threshold: float
) -> str:
    bundled_seqs = [(seq, int(header.split("|")[5])) for header, seq in raw_sequences if header[-1] != "."]
    return dumb_consensus_dupe(bundled_seqs, threshold, 0)


class NODE(Struct):
    header: str
    id: str
    frame: int
    sequence: str
    nt_sequence: str
    start: int
    end: int
    children: list
    is_long_exon: bool
    
    def clone(self):
        return NODE(self.header, self.id, self.frame, self.sequence, self.nt_sequence, self.start, self.end, self.children, self.is_long_exon)
    
def insert_gaps(input_string, positions, offset):
    input_string = list(input_string)
    
    for coord in positions:
        input_string.insert(offset + coord, "-")

    return "".join(input_string)


def process_node(node, formed_seqs, head_to_seq, overlap_length):
    """
    Processes a single node:
    - Builds its full sequence from children.
    - Applies reverse complement if frame < 0.
    - If introns need to be removed, removes them and updates exon coordinates.
    - Stores the processed sequence in formed_seqs.
    
    Returns the processed sequence.
    """
    # If this node's sequence was already formed, just return it
    children = sorted(set(node_to_ids(node.id)))
    if node.header in formed_seqs:
        return formed_seqs[node.header], children[0]

    # Gather children and build the full sequence
    
    # First child's full sequence
    full_seq = head_to_seq[children[0]].decode()
    # Append subsequences (skipping first bp) from other children
    for child in children[1:]:
        full_seq += head_to_seq[child][overlap_length:].decode()
    
    # Reverse complement if frame < 0
    if node.frame < 0:
        full_seq = bio_revcomp(full_seq)
        
    # Cache the processed sequence
    formed_seqs[node.header] = full_seq
    return full_seq, children[0]

def delete_empty_columns(records):
    """Delete empty columns from an alignment.

    Args:
    ----
        records (list[tuple[str, str]]): A list of headers and sequences.
    Returns:
    -------
        list[tuple[str, str]]: A list of headers and sequences with empty columns removed.
    """
    # Get the length of the first sequence
    length = len(records[0][1])

    # Create a set of indices to keep
    keep_indices = set()

    # Iterate over the columns
    for i in range(length):
        # If any sequence has a letter in the column, add it to the set
        if any(seq[i] != "-" for _, seq in records):
            keep_indices.add(i)

    # Create a list of the filtered sequences
    return [(header, "".join([seq[i] for i in keep_indices])) for header, seq in records]


def remove_intron(node, reference_cluster_data, formed_seqs, head_to_seq, overlap_length, EXTEND_INTRON):
    gaps = []
    to_remove_on_og = set()
    intron_coords = []
    
    stop_points = set()
    for i, bp in enumerate(node.sequence[node.start:node.end], node.start):
        if (bp != "-" and not i in reference_cluster_data) or bp == "*":
            gaps.append(i)
            stop_points.add(i)
            
    groups = [(id, list(map(int,map(itemgetter(1),g)))) for id, g in groupby(enumerate(gaps),lambda x:x[0]-x[1])]
    merge_occured = True
    while merge_occured:
        
        merge_occured = False
        for i in range(len(groups)-1):
            if groups[i] is None or groups[i+1] is None:
                continue
            
            key_a, group_a = groups[i]
            group_b = groups[i+1][1]
            if min(group_b) - max(group_a) > 10:
                continue
            
            groups[i] = (key_a, list(range(min(group_a), max(group_b))))
            groups[i+1] = None
            merge_occured = True
            break
            
        groups = [i for i in groups if i is not None]
        
    nt_kmer = node.nt_sequence.replace("-","")
    aa_kmer = node.sequence.replace("-", "")
    groups_to_remove_on_hit = [group for _, group in groups if len(group) >= 10 or (set(group).intersection(stop_points) and len(group) >= 5)]

    if groups_to_remove_on_hit:
        og, _ = process_node(node, formed_seqs, head_to_seq, overlap_length)
        lower_bound = og.find(nt_kmer)
        
        if lower_bound == -1:
            input("Error at part 0")
            return
        
        upper_bound = lower_bound + len(nt_kmer) - 1
        points = []
        for group in groups_to_remove_on_hit:
            group_unaligned = []
            current_unaligned = 0
            for i, aa in enumerate(node.sequence):
                if aa != "-":
                    current_unaligned += 1
                if i in group:
                    group_unaligned.append(current_unaligned)

            half_len = len(group_unaligned) // 2
            extend_intron = (half_len) + EXTEND_INTRON
            stops_left = []
            stops_right = []
            middle_point = group_unaligned[half_len]
            for i in range(max(0, middle_point - extend_intron), middle_point):
                if aa_kmer[i] == "*":
                    stops_left.append(i)
                    
            
            for i in range(middle_point, min(middle_point + extend_intron, len(aa_kmer))):
                if aa_kmer[i] == "*":
                    stops_right.append(i)
            
            left = (min(stops_left) * 3) + lower_bound if stops_left else (middle_point * 3) + lower_bound
            right =(max(stops_right) * 3) + lower_bound if stops_right else (middle_point * 3) + lower_bound
            
            points.append((left, right)) 

        to_remove_final = set()
        for min_point, max_point in points:
            gt_positions = []
            ag_positions = []
            
            for i in range(lower_bound, min_point):
                if og[i: i + 2] == "GT":
                    gt_positions.append(i)
            
            for i in range(max_point, upper_bound):
                if og[i: i + 2] == "AG":
                    ag_positions.append(i + 2)
                    
            gt_positions.reverse()
                
            for gt_coord, ag_coord in product(gt_positions, ag_positions):
                intron = og[gt_coord:ag_coord]
                
                
                if gt_coord >= ag_coord:
                    continue
                
                if (ag_coord - gt_coord) % 3 != 0:
                    continue
                
                if ag_coord - gt_coord < 30:
                    continue

                this_to_remove = set(range(gt_coord-lower_bound, ag_coord-lower_bound))
                if this_to_remove.intersection(to_remove_final):
                    continue
                
                # Debug here
                # print(f"{node.header}\n{nt_kmer}\nPhase {phase} ({intron})")
                to_remove_final.update(this_to_remove)
                intron_coords.append((len(this_to_remove), min(this_to_remove), {i + lower_bound for i in this_to_remove}))
                break
            
        if to_remove_final:
            nt_seq = list(nt_kmer)
            nt_seq = [let for i, let in enumerate(nt_seq) if i not in to_remove_final]
            nt_seq = "".join(nt_seq)
            
            node.nt_sequence = nt_seq
            node.sequence = str(Seq(nt_seq).translate())
            
            to_remove_on_og = {i + lower_bound for i in to_remove_final}
            
            og = formed_seqs[node.header]
                
            og = list(og)
            og = [let for i, let in enumerate(og) if i not in to_remove_on_og]
            og = "".join(og)

            formed_seqs[node.header] = og
    intron_coords.sort(key = lambda x: x[1])
    return intron_coords

def profile_align(raw_seqs, ref_profile_path, method):
    
    ref_profile_tmp = None
    if ref_profile_path.endswith(".gz") and method != "famsa":
        ref_seqs = list(parse_fasta(ref_profile_path, True))
        ref_profile_tmp = NamedTemporaryFile(dir=get_temp_dir())
        ref_profile_path = ref_profile_tmp.name
        write_fasta(ref_profile_path, ref_seqs)
    
    if method == "mafft":
        with NamedTemporaryFile(dir=get_temp_dir()) as aln_file, NamedTemporaryFile(dir=get_temp_dir()) as tmp_seqs:
            write_fasta(tmp_seqs.name, raw_seqs)
            trimmed_header = {header[:128]: header for header, _ in raw_seqs}
            system(f"mafft --anysymbol --quiet --legacygappenalty --addfragments {tmp_seqs.name} --thread 1 {ref_profile_path} > {aln_file.name}")
            out_seqs = [(trimmed_header.get(header[:128], header), seq) for header, seq in parse_fasta(aln_file.name, True)]
    elif method == "clustal":
        with NamedTemporaryFile(dir=get_temp_dir()) as aln_file, NamedTemporaryFile(dir=get_temp_dir()) as tmp_raw_seqs, NamedTemporaryFile(dir=get_temp_dir()) as tmp_seqs:
            
            if len(raw_seqs) > 1:
                write_fasta(tmp_raw_seqs.name, raw_seqs)
                system(f"clustalo -i {tmp_raw_seqs.name} -o {tmp_seqs.name} --threads=1 --force")
                is_profile = "--is-profile"
            else:
                write_fasta(tmp_seqs.name, raw_seqs)
                is_profile = ""

            system(f"clustalo --p1 {ref_profile_path} --p2 {tmp_seqs.name} -o {aln_file.name} --threads=1 --full {is_profile} --force")
            out_seqs = list(parse_fasta(aln_file.name, True))
    else:
        aligner = Aligner(threads=1)
        raw_seqs = [Sequence(header.encode(), seq.encode()) for header, seq in raw_seqs]
        raw_profile = aligner.align(raw_seqs)
        ref_profile = Alignment([GappedSequence(header.encode(), seq.encode()) for header, seq in parse_fasta(ref_profile_path)])
        ref_alignment = aligner.align_profiles(ref_profile, raw_profile)
        out_seqs = [(aln.id.decode(), aln.sequence.decode()) for aln in ref_alignment]
        del aligner
        
    if ref_profile_tmp:
        del ref_profile_tmp
    return out_seqs

def get_consecutive_excluding(indices, start, end, header):
    indices = sorted(set(indices))  # Ensure uniqueness and sorting
    result = []
    
    # Handle the case where the start point is not in the indices set
    if start not in indices:
        prev = start
    else:
        non_flagged_indices = [i for i in range(start, end + 1) if i not in indices]
        # if not non_flagged_indices:
        #     print(header) TODO DEBUG HERE
        prev = min(non_flagged_indices)
    
    for i in range(start, end + 1):
        if i in indices:
            if prev is not None and prev < i:
                if result:
                    result.append((prev + 1, i))
                else: #Todo this goes to the right of the end of the last one need to do this better
                    result.append((start, i))
            prev = None  # Reset
        else:
            if prev is None:
                prev = i  # Start new range
    
    # Handle the final range
    if prev is not None and prev < end:
        if result:
            result.append((prev + 1, end))
        else:#Todo this goes to the right of the end of the last one need to do this better
            result.append((start, end))
     
    return result

def log_excised_consensus(
    verbose: int,
    gene: str,
    aa_input_path: Path,
    nt_input_path: Path,
    output_path: Path,
    compress: bool,
    excise_consensus,
    excise_minimum_ambig,
    excise_rescue_match,
    excise_trim_consensus,
    no_dupes,
    head_to_seq,
    original_coords,
    introns_removals,
    cluster_max_distance,
    overlap_length,
    top_path,
    align_method,
    true_cluster_threshold = 24,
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
    # printv(f"Processing {gene}", verbose, 2)
    log_output = []
    scan_log = []
    combo_log = []
    multi_log = []
    this_rescues = []
    rescue_jank_log = set()

    aa_in = aa_input_path.joinpath(gene)
    aa_out = output_path.joinpath("aa", gene)

    nt_in = nt_input_path.joinpath(gene.replace(".aa.", ".nt."))
    nt_out = output_path.joinpath("nt", gene.replace(".aa.", ".nt."))

    x_positions = defaultdict(set)

    bp_count = lambda x: len(x) - x.count("-")

    ref_lengths = []
    aa_nodes = []
    reference_cluster_data = set()
    references = []
    ref_consensus = defaultdict(list)
    ref_gaps = set()
    original_headers = {}
    for header, seq in parse_fasta(str(aa_in)):
        if header.endswith('.'):
            original_headers[header.split("|")[2]] = header
            references.append((header,seq))
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq[start:end], start):
                ref_consensus[i].append(bp)
                
            ref_lengths.append(len(seq) - seq.count("-"))
            continue

        frame = int(header.split("|")[4])
        aa_nodes.append(NODE(header, header.split("|")[3], frame, seq, None, *find_index_pair(seq, "-"), [], False))

    ref_gap_percent = 0.7
    gap_set = {"-"}
    for i, lets in ref_consensus.items():
        if gap_set != set(lets):
            reference_cluster_data.add(i)
            
        if lets.count("-") / len(lets) > ref_gap_percent:
            ref_gaps.add(i)

    kicked_headers = set()
    median_ref_length = median(ref_lengths)


    cluster_sets = [None]
    cluster_indices = [None]
    ids = []
    for node in aa_nodes:
        if (node.end - node.start) >= median_ref_length * 0.66:
            node.is_long_exon = True
        start, end = find_index_pair(node.sequence, "-")
        ids.append(quick_rec(node.header, node.frame, node.sequence, start, end))

    max_gap_size = round(len(aa_nodes[0].sequence) * 0.3) # Half MSA length
    clusters, _ = cluster_ids(ids, cluster_max_distance, max_gap_size, reference_cluster_data, median_ref_length)

    if clusters:
        cluster_sets = [i[0] for i in clusters]
        cluster_indices = [set(range(i[1][0],i[1][1]+1)) for i in clusters]
    
    alternate_possible_sites = {}#find_alternate_sites(aa_nodes, cluster_sets, kicked_headers)

    head_to_node = {}
    for node in aa_nodes:
        head_to_node[node.header] = node
         
    MAX_SCORE = 10   
    exon_overlaps = defaultdict(list)
    if cluster_sets[0] is not None:
        for cluster_i, cluster_set in enumerate(cluster_sets):
            # print(cluster_i)
            aa_subset = [node for node in aa_nodes if node.header not in kicked_headers and node.id in cluster_set]
            for node_a, node_b in combinations(aa_subset, 2):
                # overlap by 90%
                overlap = get_overlap(node_a.start, node_a.end, node_b.start, node_b.end, 1)
                if not overlap:
                    continue
                
                amount = overlap[1] - overlap[0]
                percent = amount / min((node_a.end - node_a.start), (node_b.end - node_b.start))
                
                if (node_a.is_long_exon or node_b.is_long_exon) and node_a.is_long_exon != node_b.is_long_exon:
                    if percent > 0.8:
                        exon = node_a if node_a.is_long_exon else node_b
                        non_exon = node_b if node_a.is_long_exon else node_a
                        exon_overlaps[exon.header].append(non_exon.header)
                    continue
                
                if percent < 0.9:
                    continue
                    
                node_a_motif_score = 0
                for i, let in enumerate(node_a.sequence[node_a.start:node_a.end], node_a.start):
                    node_a_motif_score += min(ref_consensus[i].count(let), MAX_SCORE)
                    
                node_b_motif_score = 0
                for i, let in enumerate(node_b.sequence[node_b.start:node_b.end], node_b.start):
                    node_b_motif_score += min(ref_consensus[i].count(let), MAX_SCORE)
            
                if min(node_a_motif_score, node_b_motif_score) == 0:
                    continue
                
                if max(node_a_motif_score, node_b_motif_score) / min(node_a_motif_score, node_b_motif_score) < 1.2:
                    continue
                    
                if node_a_motif_score > node_b_motif_score:
                    kicked_headers.add(node_b.header)
                    # print(f"Kicking {node_b.header} due to lower motif score ({node_b_motif_score}) than {node_a.header} ({node_b_motif_score})")
                    log_output.append(f"Kicking {node_b.header} due to lower motif score ({node_b_motif_score}) than {node_a.header} ({node_b_motif_score})")
                else:
                    kicked_headers.add(node_a.header)
                    # print(f"Kicking {node_a.header} due to lower motif score ({node_a_motif_score}) than {node_b.header} ({node_a_motif_score})")
                    log_output.append(f"Kicking {node_a.header} due to lower motif score ({node_a_motif_score}) than {node_b.header} ({node_a_motif_score})")

        
    aa_nodes = [node for node in aa_nodes if node.header not in kicked_headers]


    EXTEND_INTRON = 10
    raw_sequences = {header: seq for header, seq in parse_fasta(str(nt_in)) if header not in kicked_headers}
    formed_seqs = {}
    for node in aa_nodes:
        nt_seq = raw_sequences[node.header]
        node.nt_sequence = nt_seq
                    
    aa_nodes = [node for node in aa_nodes if node.header not in kicked_headers]
    ends = {}
    gff_out = defaultdict(dict)
    gff_coords = {}
    left_orphan_skip = {}
    right_orphan_skip = {}
    existing_ends = {}
    existing_starts = {}
    intron_coords = defaultdict(set)
    has_exisiting_result = defaultdict(dict)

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
        "---": "-",
    }
    gene_name = gene.split(".")[0]
    alignment_times = []
    
    OVERLAP_PENALTY = 50
    DISTANCE_PENALTY = 10
    MOTIF_BONUS = 100
    EXTENSION_PENALTY = 5
    ORPHAN_BONUS = 250
    EXTEND_WINDOW = 15
    MAX_ADD_SCORE = 10
    SIMILARITY_SKIP = 0.95
    MAX_SCAN = 120
    
    alternate_site_sides = defaultdict(list)
    side_pairs = {}
    
    overlapping_combinations = []

    this_combinations = True
    top_ref_path = path.join(top_path, gene_name + ".aln.fa")
    if not path.exists(top_ref_path):
        top_ref_path = path.join(top_path, gene_name + ".aln.fa.gz")
    already_spliced = set()
    gene_start = time()
    for cluster_i, cluster_set in enumerate(cluster_sets):
        # print(cluster_i)
        aa_subset = [(i, node) for i, node in enumerate(aa_nodes) if node.header not in kicked_headers and (cluster_set is None or node.id in cluster_set)]
        aa_subset.sort(key = lambda x: x[1].start)
        
        best_overlapping_combaintions = []
        for (prev_i, prev_node), (node_i, node) in combinations(aa_subset, 2):
            overlapping_coords = get_overlap(node.start, node.end, prev_node.start, prev_node.end, -45)
            fail = False
            if overlapping_coords:
                amount = overlapping_coords[1] - overlapping_coords[0]
                
                if amount > 1:
                    early_start = min(prev_node.start, node.start) * 3
                    late_end = max(prev_node.end, node.end) * 3
                    
                    distance = constrained_distance(prev_node.nt_sequence[early_start : late_end], node.nt_sequence[early_start : late_end])
                    percent_matching = 1 - (distance / (late_end - early_start))
                    if percent_matching >= SIMILARITY_SKIP:
                        continue
                    
                    if amount == (node.end - node.start) or amount == (prev_node.end - prev_node.start):
                        #Containment
                        
                        node_bp_indices = [i for i,let in enumerate(node.nt_sequence) if let != "-"]
                        node_avg_bp_index = sum(node_bp_indices) / len(node_bp_indices)
                        
                        prev_bp_indices = [i for i,let in enumerate(prev_node.nt_sequence) if let != "-"]
                        prev_avg_bp_index = sum(prev_bp_indices) / len(prev_bp_indices)
                        
                        if node_avg_bp_index < prev_avg_bp_index:
                            prev_i, node_i = node_i, prev_i
                else:
                    # Detect if seq occurs inbetween the two current nodes
                    gap_start = prev_node.end
                    gap_end = node.start
                    for other_node_i, other_node in enumerate(aa_nodes):
                        if other_node_i == prev_i or other_node_i == node_i:
                            continue
                        overlap = get_overlap(gap_start, gap_end, other_node.start, other_node.end, 1)
                        if not overlap:
                            continue
                        overlap_percent = (overlap[1] - overlap[0]) / (gap_end - gap_start)
                        if overlap_percent > 0.75:
                            fail = True
                            break
                if not fail:
                    
                    # Scan prev seq internal gaps from og AA start
                    prev_gaps = []
                    # print(prev_node.sequence)
                    for i, let in enumerate(prev_node.sequence[prev_node.start: prev_node.end], prev_node.start):
                        prev_gaps.append((i - prev_node.start, let == "-"))
                            
                    node_gaps = []
                    for i, let in enumerate(node.sequence[node.start: node.end], node.start):
                        node_gaps.append((i - node.start, let == "-"))
                    
                    overlap_extend = max(0, amount) * 3
                    best_overlapping_combaintions.append((prev_i, node_i, overlap_extend, sorted(prev_gaps), sorted(node_gaps)))

        #INTRON
        
        for _, node in aa_subset:
            intron_coords[node.header] = remove_intron(node, reference_cluster_data, formed_seqs, head_to_seq, overlap_length, EXTEND_INTRON)

        changes_made = {}
        
        this_combinations = [((prev_i, aa_nodes[prev_i], prev_gaps), (node_i, aa_nodes[node_i], node_gaps), overlap_amount) for prev_i, node_i, overlap_amount, prev_gaps, node_gaps in best_overlapping_combaintions if not (prev_i, node_i) in already_spliced]
        while this_combinations:
            for (prev_i, prev_node, prev_gaps), (node_i, node, node_gaps), overlap_amount in this_combinations:
                already_spliced.add((prev_i, node_i))                                
                scan_log.append("")
                scan_log.append("")
                scan_log.append(f"Comparing {prev_node.header} vs {node.header}")

                prev_kmer = prev_node.nt_sequence
                prev_kmer = prev_kmer.replace("-","")
                
                kmer = node.nt_sequence
                kmer = kmer.replace("-","")
                
                # Example usage of the helper function for prev_node and node
                prev_og, prev_start_id = process_node(prev_node, formed_seqs, head_to_seq, overlap_length)
                node_og, node_start_id = process_node(node, formed_seqs, head_to_seq, overlap_length)
                
                prev_og_length = len(prev_og)
                node_og_length = len(node_og)
                    
                prev_parent, prev_og_parent_start, _, _, _ = original_coords[prev_start_id]
                node_parent, node_og_parent_start, _, _, _ = original_coords[node_start_id]
                    
                prev_start_index = prev_og.find(prev_kmer)
                    
                if prev_start_index == -1:
                    input("Error at part 3")
                    print(prev_node.header)
                    continue
                
                prev_end_index = prev_start_index + len(prev_kmer)
                
                node_start_index = node_og.find(kmer)
                if node_start_index == -1:
                    input("Error at part 4", node.header)
                    continue
                
                node_end_index = node_start_index + len(kmer)

                # print(prev_node.nt_sequence)
                gt_positions = []
                # G index, phase, motif
                scan_start = prev_end_index - EXTEND_WINDOW - overlap_amount
                scan_end = min(len(prev_og) - 2, prev_end_index + MAX_SCAN)
                for x, i in enumerate(range(scan_start, scan_end)):
                    if x % 3 == 0:
                        if prev_og[i:i+3] in {"TAA", "TAG", "TGA"}:
                            break
                        
                    if prev_og[i:i+2] == "GT": #in {"GT", "GC"}:
                        # is_gc = prev_og[i:i+2] == "GC"
                        prev_kmer = prev_og[prev_start_index: i]
                        prev_leftover = (len(prev_kmer) % 3)
                        
                        gt_positions.append((i, prev_leftover, prev_og[i: i + 6])) # Calc orphan better

                ag_positions = []
                scan_start = node_start_index + EXTEND_WINDOW + overlap_amount
                scan_end = max(-1, scan_start - MAX_SCAN)
                # AG Index, phase, motif
                for x,i in enumerate(range(scan_start, scan_end, -1)):
                    if x % 3 == 0:
                        if node_og[i: i+3] in {"TAA", "TAG", "TGA"}:
                            break
                    if node_og[i:i+2] == "AG":
                        kmer = node_og[i + 2: node_end_index]
                        kmer_leftover = (len(kmer) % 3)
                        ag_positions.append((i, kmer_leftover, node_og[i - 3: i+2])) # Calc orphan better
                
                ranked_hits = []
                for gt_pos, gt_orphans, gt_motif in gt_positions:
                    correct_orphans = []
                    
                    #TODO DO Some proper maths here
                    for ag_pos, ag_orphans, ag_motif in ag_positions:
                        total_orphans = gt_orphans + ag_orphans
                        if total_orphans == 3 or total_orphans == 0:
                            correct_orphans.append((ag_pos, ag_orphans, ag_motif, total_orphans))    
                            
                    for ag_pos, ag_orphans, ag_motif, total_orphan_bp in correct_orphans:
                        # print(f"Found a match at {gt_pos}, {ag_pos}")
                        gt_orphan_bp = prev_og[gt_pos - gt_orphans: gt_pos]
                        ag_orphan_bp = node_og[ag_pos + 2: ag_pos + 2 + ag_orphans]
                        
                        spliced_prev_kmer = prev_og[prev_start_index: gt_pos]
                        orphaned_prev_kmer = spliced_prev_kmer + ag_orphan_bp
                        
                        spliced_node_kmer = node_og[ag_pos + 2: node_end_index]
                        orphaned_node_kmer = gt_orphan_bp + spliced_node_kmer
                        
                        if len(orphaned_prev_kmer) < 30 or len(orphaned_node_kmer) < 30:
                            # print("Skipped due to 30 bp")
                            continue
                        
                        #Save the bp and positions they would go of the ag orphans on the prev og so we can add them later
                        prev_orphan_changes = [(gt_pos + i, let) for i, let in enumerate(ag_orphan_bp)]
                        node_orphan_changes = [
                            ((ag_pos + 2) - len(gt_orphan_bp) + i, let) 
                            for i, let in enumerate(gt_orphan_bp)
                        ]
                        translated_sequences = {"Prev": str(Seq(orphaned_prev_kmer).translate()), "Node": str(Seq(orphaned_node_kmer).translate())}
                        # if False:
                        old_offset = changes_made.get(node.header, 0)
                        new_change = ((ag_pos + 2 - gt_orphans) - node_start_index)
                        if new_change % 3 != 0:
                            input("Error at part 5")
                        new_change = -(new_change // 3)
                        added_aa_node = old_offset + new_change
                        
                        if overlap_amount > 0:
                            aligned_seqs = references.copy()
                            # aligned_seqs.append()

                            prev_added_aa = changes_made.get(prev_node.header, 0)
                            if prev_added_aa > 0:
                                columns_skipped = -prev_added_aa
                                prev_gap_columns = [col + prev_added_aa for (col, is_gap) in prev_gaps if is_gap]
                            else:
                                columns_skipped = 0
                                bp_skipped = 0
                                gap_pos = -1
                                prev_gap_columns = []
                                for col, is_gap in prev_gaps:
                                    if bp_skipped == abs(prev_added_aa):
                                        gap_pos += 1
                                        if is_gap:
                                            prev_gap_columns.append(gap_pos)
                                    else:
                                        columns_skipped += 1
                                        if not is_gap:
                                            bp_skipped += 1

                            prev_aa = insert_gaps(translated_sequences["Prev"], prev_gap_columns, 0)
                            prev_aligned_seq = "-" * (prev_node.start + columns_skipped) + prev_aa
                            prev_aligned_seq += "-" * (len(aligned_seqs[0][1]) - len(prev_aligned_seq))
                            aligned_seqs.append(("Prev", prev_aligned_seq))

                            if added_aa_node > 0:
                                node_gap_columns = [col + added_aa_node for (col, is_gap) in node_gaps if is_gap]
                            else:
                                bp_skipped = 0
                                gap_pos = -1
                                node_gap_columns = []
                                for col, is_gap in node_gaps:
                                    if bp_skipped == abs(added_aa_node):
                                        gap_pos += 1
                                        if is_gap:
                                            node_gap_columns.append(gap_pos)
                                    elif not is_gap:
                                        bp_skipped += 1
                            nt_aa = insert_gaps(translated_sequences["Node"], node_gap_columns, 0)
                            node_aligned_seq = nt_aa + "-" * (len(aligned_seqs[0][1]) - node.end)
                            node_aligned_seq = "-" * (len(aligned_seqs[0][1]) - len(node_aligned_seq)) + node_aligned_seq
                            aligned_seqs.append(("Node", node_aligned_seq))
                        else:
                            align_start = time()
                            aligned_seqs = profile_align(translated_sequences.items(), top_ref_path, align_method)
                            alignment_times.append(time() - align_start)

                        
                        
                        fail =  False
                        this_score = 0
                        
                        this_ref_consensus = defaultdict(list)
                        candidates = {}
                        candidate_coords = []#do this better TODO
                        for header, seq in aligned_seqs:
                            if header not in {"Prev", "Node"}:
                                for i, let in enumerate(seq):
                                    this_ref_consensus[i].append(let)
                            else:
                                start, end = find_index_pair(seq, "-")
                                if "*" in seq:
                                    fail = True
                                candidates[header] = set(range(start, end + 1)), header, seq
                                candidate_coords.append((start, end))
                                
                        if fail:
                            # print("* in sequence")
                            continue
                        
                        # data_columns = len(set(candidates["Prev"][0]).union(set(candidates["Node"][0])))
                        # print(data_columns)
                        seq_overlap = get_overlap(candidate_coords[0][0], candidate_coords[0][1], candidate_coords[1][0], candidate_coords[1][1], -30)
                        seq_overlap_amount = seq_overlap[1] - seq_overlap[0] if seq_overlap else -30
                        
                        #Bandaid, handle boundaries
                        if seq_overlap_amount > 30:
                            # print("Skipped due to overlap")
                            continue
                        
                        if seq_overlap_amount < 0:
                            this_score += seq_overlap_amount * DISTANCE_PENALTY
                        elif seq_overlap_amount > 1:
                            this_score -= seq_overlap_amount * OVERLAP_PENALTY
                            
                        # from_consensus = []
                        
                        for i in range(len(this_ref_consensus)):
                            if i in candidates["Prev"][0] and i in candidates["Node"][0]:
                                continue
                            elif i in candidates["Prev"][0]:
                                this_score += min(this_ref_consensus[i].count(candidates["Prev"][2][i]), MAX_ADD_SCORE)
                                # from_consensus.append(min(this_ref_consensus[i].count(candidates["Prev"][2][i]), MAX_ADD_SCORE))
                            elif i in candidates["Node"][0]:
                                this_score += min(this_ref_consensus[i].count(candidates["Node"][2][i]), MAX_ADD_SCORE)
                                # from_consensus.append(min(this_ref_consensus[i].count(candidates["Node"][2][i]), MAX_ADD_SCORE))

                        prev_extensions = gt_pos - prev_end_index
                        node_extensions = node_start_index - ag_pos
                        
                        if prev_extensions > 0:
                            this_score -= prev_extensions * EXTENSION_PENALTY
                        if node_extensions > 0:
                            this_score -= node_extensions * EXTENSION_PENALTY

                        if len(ag_motif) == 5:
                            if ag_motif[0] in {"C", "T"} and ag_motif[2] in {"C", "T"}:
                                this_score += MOTIF_BONUS
                            
                        if len(gt_motif) == 6:
                            if constrained_distance("GTAAGT", gt_motif) <= 2:
                                this_score += MOTIF_BONUS
                                
                        if total_orphan_bp == 3 and translated_sequences["Prev"][-1] == translated_sequences["Node"][0]: # Strip gaps better as in take from prior to alignment
                            this_score += ORPHAN_BONUS
                                
                        ranked_hits.append((this_score, 
                                            candidates, 
                                            orphaned_prev_kmer, 
                                            orphaned_node_kmer, 
                                            spliced_prev_kmer,
                                            spliced_node_kmer,
                                            prev_orphan_changes, 
                                            node_orphan_changes, 
                                            added_aa_node, 
                                            gt_orphans, 
                                            ag_orphans,))     
                        
                if ranked_hits:      
                    best_winner = max(ranked_hits, key = lambda x: x[0])
                    (best_score, 
                     best_candidates, 
                     best_prev, 
                     best_node, 
                     spliced_prev,
                     spliced_node,
                     prev_orphan_changes, 
                     node_orphan_changes, 
                     added_aa_node, 
                     prev_orphans, 
                     node_orphans,) = best_winner
                    
                    prev_node.nt_sequence = best_prev
                    node.nt_sequence = best_node
                    
                    changes_made[node.header] = added_aa_node
                    
                    add_gaps = "-" * (node_start_index - prev_start_index)
                    
                    existing_prev_orhpans = left_orphan_skip.get(prev_node.header, 0)
                    existing_node_orphans = right_orphan_skip.get(node.header, 0)
                    
                    # 
                    
                    if existing_prev_orhpans:
                        prev_orphan_from_other = 3 - existing_prev_orhpans
                        
                        donated_orphan = spliced_prev[:prev_orphan_from_other]
                        orphans = spliced_prev[prev_orphan_from_other:prev_orphan_from_other+existing_prev_orhpans].lower()
                        log_spliced_prev = donated_orphan + orphans + spliced_prev[3:]
                        
                    else:
                        log_spliced_prev = spliced_prev
                    
                    if existing_node_orphans:
                        node_from_other = 3 - existing_node_orphans
                        donated_orphan = spliced_node[-node_from_other:]
                        orphans = spliced_node[-(existing_node_orphans+node_from_other):-node_from_other].lower()
                        log_spliced_node = spliced_node[:-3] + orphans + donated_orphan
                    else:
                        log_spliced_node = spliced_node
                        
                    if node_orphans:
                        log_spliced_node = log_spliced_node[:node_orphans].lower() + log_spliced_node[node_orphans:]
                    if prev_orphans:
                        log_spliced_prev = log_spliced_prev[:-prev_orphans] + log_spliced_prev[-prev_orphans:].lower()
                    
                    scan_log.append(f"Raw:\n>{prev_node.header}\n{spliced_prev}\n>{node.header}\n{spliced_node}")
                    scan_log.append(f"Spliced:\n>{prev_node.header}\n{log_spliced_prev}\n>{node.header}\n{add_gaps}{log_spliced_node}")
                    scan_log.append(f"Resulting sequences:\n>{prev_node.header}\n{best_prev}\n>{node.header}\n{best_node}")
                    scan_log.append(f"Existing Prev Orphans: {existing_prev_orhpans}, Existing Node Orphans: {existing_node_orphans}")
                    scan_log.append(f"Prev Orphans: {prev_orphans}, Node Orphans: {node_orphans}")
                    scan_log.append(f"Prev OG Start: {prev_og_parent_start}, Node OG Start: {node_og_parent_start}")
                    scan_log.append(prev_og)
                    scan_log.append(f"prev start on chomp: {prev_og.find(spliced_prev)}, node start on chomp: {node_og.find(spliced_node)}")
                    
                    # Abstract this out to a function TODO
                    prev_og = list(prev_og)
                    for i, let in prev_orphan_changes:
                        prev_og[i] = let
                    prev_og = "".join(prev_og)
                    formed_seqs[prev_node.header] = prev_og
                
                    node_og = list(node_og)
                    for i, let in node_orphan_changes:
                        node_og[i] = let                        
                        
                    node_og = "".join(node_og)
                    
                    if node.frame > 0:
                        prev_offset = (3 - existing_prev_orhpans) if existing_prev_orhpans else 0
                        prev_start_on_og = prev_og_parent_start + prev_og.find(spliced_prev) + 1 + prev_offset
                        prev_end_on_og = prev_start_on_og + len(spliced_prev) - 1 - prev_offset
                        
                        node_offset = (3 - existing_node_orphans) if existing_node_orphans else 0
                        node_start_on_og = node_og_parent_start + node_og.find(spliced_node) + 1
                        node_end_on_og = node_start_on_og + len(spliced_node) - 1 - node_offset
                        
                        prev_intron_coords = set()
                        for _, _, group in intron_coords.get(prev_node.header, []):
                            for i in group:
                                prev_intron_coords.add(prev_og_parent_start + i)
                        
                        node_intron_coords = set()
                        for _, _, group in intron_coords.get(node.header, []):
                            for i in group:
                                node_intron_coords.add(node_og_parent_start + i)
                    else:
                        prev_offset = (3 - existing_prev_orhpans) if existing_prev_orhpans else 0
                        prev_end_on_og = prev_og_parent_start + (prev_og_length - prev_og.find(spliced_prev)) - prev_offset
                        prev_start_on_og = prev_end_on_og - len(spliced_prev) + 1 + prev_offset
                        
                        node_offset = (3 - existing_node_orphans) if existing_node_orphans else 0
                        node_end_on_og = node_og_parent_start + (node_og_length - node_og.find(spliced_node)) - node_offset
                        node_start_on_og = node_end_on_og - len(spliced_node) + 1 + node_offset
                        
                        prev_intron_coords = set()
                        for intron_size, _, group in intron_coords.get(prev_node.header, []):
                            for i in group:
                                prev_intron_coords.add(prev_og_parent_start + (prev_og_length - i) + intron_size)
                        
                        node_intron_coords = set()
                        for intron_size, _, group in intron_coords.get(node.header, []):
                            for i in group:
                                node_intron_coords.add(node_og_parent_start + (node_og_length - i) + intron_size)
                
                    right_orphan_skip[prev_node.header] = prev_orphans
                    left_orphan_skip[node.header] = node_orphans
                    
                    # prev_coords = get_consecutive_excluding(prev_intron_coords, prev_start_on_og, prev_end_on_og, prev_node.header)
                    # node_coords = get_consecutive_excluding(node_intron_coords, node_start_on_og, node_end_on_og, node.header)
                    
                    #TODO Fix negative thingos
                    prev_coords = [(prev_start_on_og, prev_end_on_og)]
                    node_coords = [(node_start_on_og, node_end_on_og)]
                    
                    gff_coords[prev_node.header] = prev_parent, gene_name, cluster_i, prev_coords
                    gff_coords[node.header] = node_parent, gene_name, cluster_i, node_coords

                    formed_seqs[node.header] = node_og
            this_combinations = [((prev_i, aa_nodes[prev_i], prev_gaps), (node_i, aa_nodes[node_i], node_gaps), overlap_amount) for prev_i, node_i, overlap_amount, prev_gaps, node_gaps in best_overlapping_combaintions if not (prev_i, node_i) in already_spliced]
    nt_seqs = []
    to_align = []
    for node in aa_nodes:
        nt_seqs.append((node.header, node.nt_sequence))
        to_align.append((node.header, str(Seq(node.nt_sequence.replace("-","")).translate())))
    
    aligned_seqs = profile_align(to_align, top_ref_path, align_method)
    aligned_seqs = [
        (original_headers.get(header, header), seq)
        for header, seq in aligned_seqs
    ]
        
    write_fasta(aa_out, aligned_seqs, compress)
    
    with NamedTemporaryFile(dir=get_temp_dir()) as raw_nt:
        write_fasta(raw_nt.name, nt_seqs)
        codon_map_nt.align_nt(str(aa_out), raw_nt.name, nt_out, 1, 0, compress)
    
    avg = sum(alignment_times) / len(alignment_times) if alignment_times else 0
    # print(gene_name, f"Done! took {time() - gene_start:.2f} seconds", f"Alignment time: {sum(alignment_times):.2f}", f"Average alignment time: {avg:.2f}", f"Total alignments: {len(alignment_times)}")
           
    return gff_coords, scan_log 
                    
def get_args(args, top_path, genes, head_to_seq, gene_introns, aa_input_path, nt_input_path, output_folder, compress, no_dupes, original_coords, cluster_max_distance):
    for gene in genes:
        this_headers = []
        for header, _ in parse_fasta(str(Path(aa_input_path, gene))):
            if header.endswith("."):
                continue
            this_headers.extend(
                node_to_ids(header.split("|")[3])
            )

            this_seqs = {i: head_to_seq[i] for i in set(this_headers)}
            this_original_coords = {i: original_coords[str(i)] for i in set(this_headers)}
            
        this_gene_introns = gene_introns.get(gene.split(".")[0], {})
        yield (
            args.verbose,
            gene,
            aa_input_path,
            nt_input_path,
            output_folder,
            compress,
            args.excise_consensus,
            args.excise_trim_consensus,
            args.excise_minimum_ambig,
            args.excise_rescue_match,
            no_dupes,
            this_seqs,
            this_original_coords,
            this_gene_introns,
            cluster_max_distance,
            args.overlap_length,
            top_path,
            args.align_method,
        )
    

def main(args, sub_dir):
    timer = TimeKeeper(KeeperMode.DIRECT)
    if args.excise_consensus > 1.0:
        if 0 < args.excise_consensus <= 100:
            args.excise_consensus = args.excise_consensus / 100
        else:
            raise ValueError(
                "Cannot convert excise_consensus to a percent. Use a decimal or a whole number between 0 and 100"
            )

    folder = args.INPUT
    if sub_dir == "align":
        input_folder = Path(folder, "align")
        aa_input_path = Path(folder, "align")
        nt_input_path = Path(folder, "nt_aligned")
    else:
        if sub_dir == "trimmed" or sub_dir == "coverage/pass":
            input_folder = Path(folder, sub_dir)
        else:
            input_folder = Path(folder, "outlier", sub_dir)
        aa_input_path = Path(input_folder, "aa")
        nt_input_path = Path(input_folder, "nt")

    output_folder = Path(folder, "outlier", "excise")

    output_aa_folder = output_folder.joinpath("aa")
    output_nt_folder = output_folder.joinpath("nt")

    if not path.exists(output_aa_folder):
        makedirs(str(output_aa_folder), exist_ok=True)
        makedirs(str(output_nt_folder), exist_ok=True)

    

    rocksdb_path = path.join(folder, "rocksdb", "sequences", "nt")
    nt_db = RocksDB(rocksdb_path)

    head_to_seq = {}
    original_coords = {}
    raw_data = nt_db.get("getall:original_coords")
    
    if raw_data:
        original_coords = json.decode(raw_data, type = dict[str, tuple[str, int, int, int, int]])
        
    raw_introns = nt_db.get("getall:intron_removals")
    
    if raw_introns:
        introns = json.decode(raw_introns, type = dict[str, dict[str, tuple[int, int, list[int]]]])

    head_to_seq = get_node_to_seq(nt_db)

    genes = [fasta for fasta in listdir(aa_input_path) if ".fa" in fasta]# and "GH18" in fasta]
    log_path = Path(output_folder, "excise_regions.txt")
    scan_log_path = Path(output_folder, "gt_ag_scan.txt")
    combo_log_path = Path(output_folder, "combo_log.txt")
    multi_log_path = Path(output_folder, "multi_log.txt")
    internal_path = Path(output_folder, "internal.txt")
    gene_log_path = Path(output_folder, "excise_genes.txt")
    new_rescue_path = Path(output_folder, "new_rescues.txt")
    coords_path = Path(folder, "coords")
    top_path = Path(folder, "top")
    arguments = get_args(args, top_path, genes, head_to_seq, introns, aa_input_path, nt_input_path, output_folder, args.compress, args.no_dupes, original_coords, args.cluster_max_distance)
    if args.processes > 1:
        with Pool(args.processes) as pool:
            results = pool.starmap(log_excised_consensus, arguments)
    else:
        results = []
        for arg in arguments:
            results.append(
                log_excised_consensus(
                    *arg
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
    gt_ag_scan_log = []
    multi_scan_log = []
    combo_scan_log = []
    this_debug_out = []
    jank_log = []
    gt_hits = 0
    gc_hits = 0
    
    gene_to_sequences_with_alternate = defaultdict(list)
    gene_to_alternate_key = defaultdict(dict)
    gene_alternate_pairs = defaultdict(dict)

    parent_gff_output = defaultdict(list)
    end_bp = {}
    raw_tags = nt_db.get("getall:input_tags")
    input_tags = {}
    if raw_tags:
        input_tags = json.decode(raw_tags, type = dict[str, tuple[bool, bool, bool]])

    clusters_to_gene = []
    cluster_index = 1
    has_none_clusters = True
    printv(f"Done! Took {timer.differential():.2f} seconds", args.verbose)
    end_bp = {}
    for parent, chomp_start, chomp_end, input_len, chomp_len in original_coords.values():
        if parent not in end_bp:
            end_bp[parent] = input_len
       
    global_index = {} 
    global_i = 1
    for gff_result, slog in results:
        log_output.extend(slog)
        for header, (parent, gene, internal_index, coords) in gff_result.items():
            this_node = header.split("|")[3].replace("NODE_", "")
            key = f"{gene}{internal_index}"
            if not key in global_index:
                global_index[key] = global_i
                global_i += 1
            this_id = f"{gene}_{global_index[key]}"
            
            frame = int(header.split("|")[4])
            strand = "+"
            if frame < 0:
                strand = "-"
            # out_data[parent].append((this_node, chomp_start, chomp_end))

    # for parent, node, coords, strand, frame in gff:
            tags = input_tags.get(parent, [None, None, None])
            note = [str(frame)]
            if any(tags):
                if tags[0]:
                    note.append("Chromosome")
                if tags[1]:
                    note.append("Mitochondrial")
                if tags[2]:
                    note.append("Plasmid")
            note = ",".join(note)
            if len(coords) > 1:
                for i, (act_start, act_end) in enumerate(coords, 1):
                    let = get_column_letter(i)
                    parent_gff_output[parent].append(((act_start), f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t.\t{strand}\t.\tID={this_id};Name={this_id};Node={this_node} Exon {let};Parent={gene};Note={note};"))
            else:
                act_start, act_end = coords[0]
                parent_gff_output[parent].append(((act_start), f"{parent}\tSapphyre\texon\t{act_start}\t{act_end}\t.\t{strand}\t.\tID={this_id};Name={this_id};Node={this_node};Parent={gene};Note={note};"))
         
    gff_output = []       
    for parent, rows in parent_gff_output.items():
        end = end_bp[parent]
        gff_output.append(f"##sequence-region\t{parent}\t{1}\t{end}")
        rows.sort(key = lambda x: (x[0]))
        gff_output.extend(i[1] for i in rows)
    
    if gff_output:
        with open(path.join(coords_path, args.orthoset+"_splice.gff"), "w") as fp:
            fp.write("\n".join(gff_output))
            
    if log_output:
        with open(scan_log_path, "w") as fp:
            fp.write("\n".join(log_output))
            
    return True
    for (glog,
        ghas_ambig,
        ghas_no_resolution,
        gcoverage_kick,
        g_has_resolution,
        gkicked_seq,
        grescues,
        slog,
        clog,
        dlog,
        input_lengths,
        gff_result,
        debug_lines,
        jlog,
        gene,
        cluster_sets,
        this_sequences_with_alternates,
        this_alternate_key,
        this_alt_pairs) in results:
        
        gene_to_sequences_with_alternate[gene] = this_sequences_with_alternates
        gene_to_alternate_key[gene] = this_alternate_key
        gene_alternate_pairs[gene] = this_alt_pairs
        
        for set in cluster_sets: # TODO Instead of just making a tuple of each set make a dict of each id
            if set is not None:
                has_none_clusters = False
            clusters_to_gene.append((set, gene, cluster_index))
            cluster_index += 1
        for parent, node_values in gff_result.items():
            for id, values in node_values.items():
                parent_gff_output[parent][id] = values
                
        end_bp.update(input_lengths)
        
        jank_log.extend(jlog)
        log_output.extend(glog)
        gt_ag_scan_log.extend(slog)
        this_debug_out.extend(debug_lines)
        multi_scan_log.extend(dlog)
        for line in clog:
            if line:
                if "GT-AG" in line:
                    gt_hits += 1
                if "GC-AG" in line:
                    gc_hits += 1
                combo_scan_log.append(line)
                
        rescues.extend(grescues)
        if ghas_ambig:
            loci_containing_bad_regions += 1
        kicked_sequences += gkicked_seq
        if ghas_no_resolution:
            kicked_no_resolve.append(ghas_no_resolution)
        if gcoverage_kick:
            kicked_coverage.append(gcoverage_kick)
        if g_has_resolution:
            if ghas_ambig:
                has_resolution.append(g_has_resolution)
            else:
                no_ambig.append(g_has_resolution)

    reporter_coords_path = coords_path.joinpath(args.orthoset+"_coords.gff")
    reporter_fill_in = defaultdict(lambda: defaultdict(list))
    if reporter_coords_path.exists():
        with open(reporter_coords_path, "r") as fp:
            for line in fp:
                if line.startswith("#"):
                    continue
                line = line.strip().split("\t")
                parent = line[0]
                start = int(line[3])
                
                fields = line[-1].split(";")
                for field in fields:
                    if field.startswith("Name="):
                        id = field.split("=")[1].split(" ")[0]
                        break
                
                if not parent in parent_gff_output:
                    continue
                
                if not id in parent_gff_output[parent]:
                    continue
                
                if parent_gff_output[parent][id] is None:
                    reporter_fill_in[parent][id].append((start, id, "\t".join(line)))
    else:
        printv("No reporter coords found. Unable to fill in the blank.", args.verbose, 0)
    
    for parent, values in reporter_fill_in.items():
        for id, lines in values.items():
            parent_gff_output[parent][id] = lines
    

    nt_db.put_bytes("get:alternate_affected", json.encode(gene_to_sequences_with_alternate))
    nt_db.put_bytes("get:alternate_sites", json.encode(gene_to_alternate_key))
    nt_db.put_bytes("get:alternate_pairs", json.encode(gene_alternate_pairs))
    nt_db.flush()
    del nt_db
    
    gff_output= []
    for parent, rows in parent_gff_output.items():
        rows = [row for rows in rows.values() if rows is not None for row in rows if row]
        rows.sort(key = lambda x: x[0])
        end = end_bp[parent]
        gff_output.append(f"##sequence-region\t{parent}\t{1}\t{end}")
        # Unpack all_rows into rows
        
        for row in rows:
            _, id, line = row
            new_id = None
            crange = "None"
            
            # fields = line.split("\t")
            # start = int(fields[3])
            # end = int(fields[4])
            # if end < start:
            #     print(line)
            
            for set, gene, index in clusters_to_gene:
                if set is None:
                    if has_none_clusters:
                        new_id = f"{gene}_{index}"
                        break
                elif within_distance(node_to_ids(id), set, 0):
                    crange = f"{min(set)}-{max(set)}"
                    new_id = f"{gene}_{index}"
                    break
                else:
                    new_id = f"{gene}_{cluster_index}"
                    cluster_index += 1
                
            # if not cluster_found:
            #     print(f"WARNING: No cluster found for {id}")
                
            gff_output.append(line+f"ID={new_id};Name={new_id};Description={crange};")
            

    if gff_output:
        with open(path.join(coords_path, "splice.gff"), "w") as fp:
            fp.write("\n".join(gff_output))


    printv(
        f"{input_folder}: {loci_containing_bad_regions} ambiguous loci found. {len(kicked_coverage)} genes kicked due to low coverage. Kicked {kicked_sequences} sequences total.",
        args.verbose,
    )

    if args.debug:
        combo_scan_log.insert(0, f"GT-AG Hits: {gt_hits}\nGC-AG Hits: {gc_hits}\n")
        with open(log_path, "w") as f:
            f.write("Gene,Cut-Indices,Consensus Sequence\n")
            f.write("\n".join(log_output))
        with open(scan_log_path, "w") as f:
            f.write("\n".join(gt_ag_scan_log))
        with open(combo_log_path, "w") as f:
            f.write("\n".join(combo_scan_log))
        with open(multi_log_path, "w") as f:
            f.write("\n".join(multi_scan_log))
        with open(internal_path, "w") as f:
            f.write("\n".join(this_debug_out))
        with open(new_rescue_path, "w") as f:
            f.write("\n".join(jank_log))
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
        return True
    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre excise"
    raise RuntimeError(
        MSG,
    )