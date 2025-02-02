from collections import defaultdict
from itertools import combinations, product
from math import ceil, floor
from multiprocessing import Pool
from os import listdir, makedirs, path, system
from pathlib import Path
from shutil import move
import copy
from statistics import median
from tempfile import NamedTemporaryFile
from time import time
from msgspec import Struct, json
from .align import align_nt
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
from openpyxl.utils.cell import get_column_letter # Borrow the get col letter function from excel
from .directional_cluster import cluster_ids, node_to_ids, quick_rec, within_distance

from .timekeeper import KeeperMode, TimeKeeper
from .utils import gettempdir, parseFasta, printv, writeFasta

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
    
    def clone(self):
        return NODE(self.header, self.id, self.frame, self.sequence, self.nt_sequence, self.start, self.end, self.children)
    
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
    printv(f"Processing {gene}", verbose, 2)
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
    for header, seq in parseFasta(str(aa_in)):
        if header.endswith('.'):
            original_headers[header.split("|")[2]] = header
            references.append((header,seq))
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq[start:end], start):
                ref_consensus[i].append(bp)
                
            ref_lengths.append(end - start)
            continue

        frame = int(header.split("|")[4])
        aa_nodes.append(NODE(header, header.split("|")[3], frame, seq, None, *find_index_pair(seq, "-"), []))

    ref_gap_percent = 0.7
    gap_set = {"-"}
    for i, lets in ref_consensus.items():
        if gap_set != set(lets):
            reference_cluster_data.add(i)
            
        if lets.count("-") / len(lets) > ref_gap_percent:
            ref_gaps.add(i)

    kicked_headers = set()

    cluster_sets = [None]
    cluster_indices = [None]
    ids = []
    for node in aa_nodes:
        start, end = find_index_pair(node.sequence, "-")
        ids.append(quick_rec(node.header, node.frame, node.sequence, start, end))

    max_gap_size = round(len(aa_nodes[0].sequence) * 0.3) # Half MSA length

    clusters, _ = cluster_ids(ids, cluster_max_distance, max_gap_size, reference_cluster_data, median(ref_lengths))

    if clusters:
        cluster_sets = [i[0] for i in clusters]
        cluster_indices = [set(range(i[1][0],i[1][1]+1)) for i in clusters]
    
    alternate_possible_sites = {}#find_alternate_sites(aa_nodes, cluster_sets, kicked_headers)

    head_to_node = {}
    for node in aa_nodes:
        head_to_node[node.header] = node
         
    MAX_SCORE = 10   
    if cluster_sets[0] is not None:
        for cluster_i, cluster_set in enumerate(cluster_sets):
            aa_subset = [node for node in aa_nodes if node.header not in kicked_headers and node.id in cluster_set]
            for node_a, node_b in combinations(aa_subset, 2):
                # overlap by 90%
                overlap = get_overlap(node_a.start, node_a.end, node_b.start, node_b.end, 1)
                if not overlap:
                    continue
                
                amount = overlap[1] - overlap[0]
                if amount / min((node_a.end - node_a.start), (node_b.end - node_b.start)) < 0.9:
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
                    log_output.append(f"Kicking {node_b.header} due to lower motif score ({node_b_motif_score}) than {node_a.header} ({node_b_motif_score})")
                else:
                    kicked_headers.add(node_a.header)
                    log_output.append(f"Kicking {node_a.header} due to lower motif score ({node_a_motif_score}) than {node_b.header} ({node_a_motif_score})")

        
    aa_nodes = [node for node in aa_nodes if node.header not in kicked_headers]

    raw_sequences = {header: seq for header, seq in parseFasta(str(nt_in)) if header not in kicked_headers}
    for node in aa_nodes:
        nt_seq = raw_sequences[node.header]
        node.nt_sequence = nt_seq
                    
    aa_nodes = [node for node in aa_nodes if node.header not in kicked_headers]
    ends = {}
    gff_out = defaultdict(dict)
    gff_coords = {}
    formed_seqs = {}
    intron_coords = defaultdict(list)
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

        changes_made = {}
        
        this_combinations = [((prev_i, aa_nodes[prev_i], prev_gaps), (node_i, aa_nodes[node_i], node_gaps), overlap_amount) for prev_i, node_i, overlap_amount, prev_gaps, node_gaps in best_overlapping_combaintions if not (prev_i, node_i) in already_spliced]
        while this_combinations:
            for (prev_i, prev_node, prev_gaps), (node_i, node, node_gaps), overlap_amount in this_combinations:
                already_spliced.add((prev_i, node_i))                                
                scan_log.append("")
                scan_log.append("")
                # print(f"Comparing {prev_node.header} vs {node.header}")
                scan_log.append(f"Comparing {prev_node.header} vs {node.header}")

                prev_kmer = prev_node.nt_sequence
                prev_kmer = prev_kmer.replace("-","")
                
                kmer = node.nt_sequence
                kmer = kmer.replace("-","")
                
                # Example usage of the helper function for prev_node and node
                prev_og, prev_start_id = process_node(prev_node, formed_seqs, head_to_seq, overlap_length)
                node_og, node_start_id = process_node(node, formed_seqs, head_to_seq, overlap_length)
                    
                _, prev_og_parent_start, _, prev_input_length, _ = original_coords[prev_start_id]
                _, node_og_parent_start, _, node_input_length, _ = original_coords[node_start_id]
                    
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
                        if node.frame > 0:
                            gt_position_on_prev = prev_og_parent_start + gt_pos
                            ag_position_on_node = node_og_parent_start + ag_pos + 2
                        else:
                            gt_position_on_prev = node_input_length - (prev_og_parent_start + (len(prev_og) - gt_pos - 1))
                            ag_position_on_node = prev_input_length - (node_og_parent_start + (len(node_og) - ag_pos - 1))
                        
                        # if "AA3_2|BAV12991.1|GCA_964656825|NODE_63467|-3|1" == prev_node.header and node.header == "AA3_2|ALC48838.1|GCA_964656825|NODE_63463&&63464&&63465&&63466|-2|1":
                        #     print(original_coords[prev_start_id])
                        #     print(prev_node.nt_sequence.replace("-",""))
                        #     print(gt_pos)
                        #     print(prev_node.header)
                        #     print(prev_og)
                        #     print(len(prev_og))
                        #     print(gt_position_on_prev)
                        #     print(ag_position_on_node)
                        #     print(gt_position_on_prev > ag_position_on_node)
                        #     input()
                        if gt_position_on_prev > ag_position_on_node:
                            # print("GT > AG")
                            continue
                        
                        if node.frame > 0:
                            node_end_on_og = node_og_parent_start + node_end_index
                            prev_start_on_og = prev_og_parent_start + prev_start_index
                        else:
                            node_end_on_og = node_input_length - (node_og_parent_start + (len(node_og) - node_end_index - 1))
                            prev_start_on_og = prev_input_length - (prev_og_parent_start + (len(prev_og) - prev_start_index - 1))
                        
                        overlap = get_overlap(gt_position_on_prev, prev_start_on_og, ag_position_on_node, node_end_on_og, 1)
                        if overlap:
                            # print("OVERLAP")
                            continue
                        
                        total_orphans = gt_orphans + ag_orphans
                        if total_orphans == 3 or total_orphans == 0:
                            correct_orphans.append((ag_pos, ag_orphans, ag_motif, total_orphans))    
                            
                    for ag_pos, ag_orphans, ag_motif, total_orphan_bp in correct_orphans:
                        # print(f"Found a match at {gt_pos}, {ag_pos}")
                        gt_orphan_bp = prev_og[gt_pos - gt_orphans: gt_pos]
                        ag_orphan_bp = node_og[ag_pos + 2: ag_pos + 2 + ag_orphans]
                        
                        orphaned_prev_kmer = prev_og[prev_start_index: gt_pos] + ag_orphan_bp
                        orphaned_node_kmer = gt_orphan_bp + node_og[ag_pos + 2: node_end_index]
                        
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
                            with NamedTemporaryFile(dir=gettempdir()) as aln_file, NamedTemporaryFile(dir=gettempdir()) as tmp_seqs:
                                writeFasta(tmp_seqs.name, translated_sequences.items())
                                align_start = time()
                                system(f"mafft --anysymbol --quiet --legacygappenalty --addfragments {tmp_seqs.name} --thread 1 {top_ref_path} > {aln_file.name}")
                                alignment_times.append(time() - align_start)
                                aligned_seqs = list(parseFasta(aln_file.name, True))

                        
                        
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
                            
                        # average_score_per_column = sum(from_consensus) / data_columns
                        # if "NODE_201436&&201437" in prev_node.header and "NODE_201437_1" in node.header:
                        #     writeFasta("debug.fa", aligned_seqs)
                        #     input(this_score)
                        # if "AA3_2|BAV12991.1|GCA_964656825|NODE_63467|-3|1" == prev_node.header and node.header == "AA3_2|ALC48838.1|GCA_964656825|NODE_63463&&63464&&63465&&63466|-2|1":
                        #     # print(total_orphan_bp, candidates["Prev"][2].replace("-","")[-1], candidates["Node"][2].replace("-","")[0], candidates["Prev"][2].replace("-","")[-1] == candidates["Node"][2].replace("-","")[0])
                        #     print(changes_made.get(prev_node.header, 0))
                        #     writeFasta("debug.fa", aligned_seqs)
                        #     print(prev_extensions, node_extensions)
                        #     print(this_score, prev_node.header, node.header)
                        #     input()
                                
                        ranked_hits.append((this_score, candidates, orphaned_prev_kmer, orphaned_node_kmer, prev_orphan_changes, node_orphan_changes, added_aa_node))     
                        
                if ranked_hits:      
                    best_winner = max(ranked_hits, key = lambda x: x[0])
                    
                    changes_made[node.header] = best_winner[6]
                    
                    prev_node.nt_sequence = best_winner[2]
                    node.nt_sequence = best_winner[3]
                    
                    # Abstract this out to a function TODO
                    prev_og = list(prev_og)
                    for i, let in best_winner[4]:
                        prev_og[i] = let
                    prev_og = "".join(prev_og)
                    formed_seqs[prev_node.header] = prev_og
                
                    node_og = list(node_og)
                    for i, let in best_winner[5]:
                        node_og[i] = let                        
                        
                    node_og = "".join(node_og)

                    
                    formed_seqs[node.header] = node_og
            this_combinations = [((prev_i, aa_nodes[prev_i], prev_gaps), (node_i, aa_nodes[node_i], node_gaps), overlap_amount) for prev_i, node_i, overlap_amount, prev_gaps, node_gaps in best_overlapping_combaintions if not (prev_i, node_i) in already_spliced]
    nt_seqs = []
    to_align = []
    for node in aa_nodes:
        nt_seqs.append((node.header, node.nt_sequence))
        to_align.append((node.header, str(Seq(node.nt_sequence.replace("-","")).translate())))
    
    with NamedTemporaryFile(dir=gettempdir()) as aln_file, NamedTemporaryFile(dir=gettempdir()) as tmp_seqs:
        writeFasta(tmp_seqs.name, to_align)
        system(f"mafft --anysymbol --quiet --jtt 1 --legacygappenalty --addfragments {tmp_seqs.name} --thread 1 {top_ref_path} > {aln_file.name}")
        aligned_seqs = [(original_headers.get(header, header), seq) for header, seq in parseFasta(aln_file.name, True)]
        
    writeFasta(aa_out, aligned_seqs, compress)
    
    with NamedTemporaryFile(dir=gettempdir()) as raw_nt:
        writeFasta(raw_nt.name, nt_seqs)
        align_nt(str(aa_out), raw_nt.name, nt_out, 1, verbose, compress)
    
    # print("Done! took {:.2f} seconds".format(time() - gene_start))
    # print("Alignment time: {:.2f}".format(sum(alignment_times)))
    # print("Average alignment time: {:.2f}".format(sum(alignment_times) / len(alignment_times)))
    # print("Total alignments: {}".format(len(alignment_times)))
    # input()
    avg = sum(alignment_times) / len(alignment_times) if alignment_times else 0
    print(gene_name, f"Done! took {time() - gene_start:.2f} seconds", f"Alignment time: {sum(alignment_times):.2f}", f"Average alignment time: {avg:.2f}", f"Total alignments: {len(alignment_times)}")
              
                    
def get_args(args, top_path, genes, head_to_seq, gene_introns, aa_input_path, nt_input_path, output_folder, compress, no_dupes, original_coords, cluster_max_distance):
    for gene in genes:
        this_headers = []
        for header, _ in parseFasta(str(Path(aa_input_path, gene))):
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
        )
    
def get_head_to_seq(nt_db):
    """Get a dictionary of headers to sequences.

    Args:
    ----
        nt_db (RocksDB): The NT rocksdb database.
    Returns:
    -------
        dict[int, bytes]: A dictionary of headers to sequences.
    """

    head_to_seq = json.decode(nt_db.get_bytes("getall:nodetoseq"), type=dict[int, bytes])

    return head_to_seq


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

    head_to_seq = get_head_to_seq(nt_db)

    genes = [fasta for fasta in listdir(aa_input_path) if ".fa" in fasta]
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

    parent_gff_output = defaultdict(lambda: defaultdict(list))
    end_bp = {}

    clusters_to_gene = []
    cluster_index = 1
    has_none_clusters = True
    printv(f"Done! Took {timer.differential():.2f} seconds", args.verbose)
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

    reporter_coords_path = coords_path.joinpath("coords.gff")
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