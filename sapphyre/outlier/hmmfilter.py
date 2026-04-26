import traceback
from collections import defaultdict
from itertools import combinations
from math import ceil
from multiprocessing import Pool
from os import listdir, makedirs, mkdir, path

from msgspec import Struct, json
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    dumb_consensus_dupe,
    find_index_pair,
    get_overlap,
    is_same_kmer,
    OverlapTree,
)
from wrap_rocks import RocksDB

from ..utils.common import hits_db_path, orthoset_dir, to_percent
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import printv


class HmmfilterArgs(Struct):
    compress: bool
    processes: int

    verbose: int
    debug: int
    consensus: float

    from_folder: str
    min_overlap_hmmfilter: float
    score_diff_internal: float
    matching_consensus_percent: float
    no_dupes: bool


class BatchArgs(Struct):
    args: HmmfilterArgs
    genes: list
    nt_input_path: str
    nt_out_path: str
    aa_input_path: str
    aa_out_path: str
    compress: bool
    gene_scores: dict
    has_dupes: bool


class NODE(Struct):
    header: str
    bh_id: str
    score: float
    sequence: str | list
    start: int
    end: int
    index: int
    kicks: list
    saves: list
    has_been_saved: bool


def do_consensus(nodes, threshold, dupes):
    """Run consensus.

    Args:
    ----
        nodes (Any): Value for nodes.
        threshold (Any): Threshold used for threshold.
        dupes (Any): Value for dupes.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    if not nodes:
        return "", False

    if dupes:
        sequences = [(node.sequence, int(node.header.split("|")[5])) for node in nodes]
        consensus_seq = dumb_consensus_dupe(sequences, threshold, 0)
        converted = convert_consensus([node.sequence for node in nodes], consensus_seq)
    else:
        sequences = [node.sequence for node in nodes]
        consensus_seq = dumb_consensus(sequences, threshold, 0)

        converted = convert_consensus(sequences, consensus_seq)

    start = len(converted)
    converted = converted.lstrip("X")
    left = start - len(converted)
    converted = converted.rstrip("X")
    right = start - left - len(converted)

    has_consensus = "X" in converted

    return (("-" * left) + converted.replace("?", "-") + ("-" * right)), has_consensus


class Leaf:

    __slots__ = "children", "length"

    def __init__(self, length):
        """Initialize a Leaf instance.

        Args:
        ----
            length (Any): Value for length.
        Returns:
        -------
            None: None.
        """
        self.children = []
        self.length = length


def process_kicks(nodes, debug, gene, filtered_sequences_log):
    """Process kicks.

    Args:
    ----
        nodes (Any): Value for nodes.
        debug (Any): Debug level.
        gene (Any): Gene identifier.
        filtered_sequences_log (Any): Value for filtered sequences log.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    kicks = set()
    for hit_a in nodes:
        if hit_a is None:
            continue
        for b_index in hit_a.saves:
            if hit_b := nodes[b_index]:  # walrus operator introduced in version 3.8
                hit_b.has_been_saved = True
        for b_index in hit_a.kicks:
            hit_b = nodes[b_index]
            if hit_b is None:
                continue
            if hit_b.has_been_saved:
                continue
            kicks.add(hit_b.header)
            start, end = get_overlap(hit_a.start, hit_a.end, hit_b.start, hit_b.end, 0)
            kmer_a = hit_a.sequence[start:end]
            kmer_b = hit_b.sequence[start:end]
            if debug:
                filtered_sequences_log.append(
                    f"{gene},{hit_b.header},{hit_b.score},{hit_b.start},{hit_b.end},Internal Overlapped with Highest Score,{gene},{hit_a.header},{hit_a.score},{hit_a.start},{hit_a.end}\nHit A Kmer: {kmer_a}\nHit B Kmer: {kmer_b}\n"
                )
            nodes[b_index] = None
    return [node for node in nodes if node], kicks, filtered_sequences_log


def compare_hit_to_leaf(hit_a, targets, overlap, score_diff) -> None:
    """Compare one hit to overlapping targets and mark kicks or saves.

    Args:
    ----
        hit_a (Any): Value for hit a.
        targets (Any): Value for targets.
        overlap (Any): Value for overlap.
        score_diff (Any): Value for score diff.
    Returns:
    -------
        None: None.
    """
    for hit_b in targets:
        if hit_a.bh_id == hit_b.bh_id:
            continue
        if hit_b.score == 0:
            continue
        if hit_a.score / hit_b.score < score_diff:
            continue
        kmer_a = hit_a.sequence[overlap[0] : overlap[1]]
        kmer_b = hit_b.sequence[overlap[0] : overlap[1]]
        if not is_same_kmer(kmer_b, kmer_a):
            hit_a.kicks.append(hit_b.index)
        else:
            hit_a.saves.append(hit_b.index)



def internal_filter_gene(
    nodes, debug, gene, min_overlap_hmmfilter, score_diff_internal
):
    """Filter lower-scoring internal overlaps by score and kmer mismatch.

    Args:
    ----
        nodes (Any): Value for nodes.
        debug (Any): Debug level.
        gene (Any): Gene identifier.
        min_overlap_hmmfilter (Any): Value for min overlap hmmfilter.
        score_diff_internal (Any): Value for score diff internal.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    nodes.sort(key=lambda hit: hit.score, reverse=True)
    filtered_sequences_log = []
    kicks = set()
    safe = set()
    kicked_indices = set()

    for i, hit_a in enumerate(nodes):
        if i in kicked_indices:
            continue
        for j in range(len(nodes) - 1, i, -1):
            if j in kicked_indices:
                continue
            hit_b = nodes[j]
            if j in safe:
                continue
            if hit_a.bh_id == hit_b.bh_id:
                continue
            if hit_b.score == 0:
                continue

            if hit_a.score / hit_b.score < score_diff_internal:
                break

            overlap_coords = get_overlap(
                hit_a.start,
                hit_a.end,
                hit_b.start,
                hit_b.end,
                1,
            )
            amount_of_overlap = (
                0 if overlap_coords is None else overlap_coords[1] - overlap_coords[0]
            )

            length = (
                min((hit_b.end - hit_b.start), (hit_a.end - hit_a.start)) + 1
            )  # Inclusive
            percentage_of_overlap = amount_of_overlap / length
            if percentage_of_overlap >= min_overlap_hmmfilter:

                kmer_a = hit_a.sequence[overlap_coords[0] : overlap_coords[1]]
                kmer_b = hit_b.sequence[overlap_coords[0] : overlap_coords[1]]

                if not is_same_kmer(kmer_a, kmer_b):
                    kicks.add(hit_b.header)
                    kicked_indices.add(j)
                    if debug:
                        filtered_sequences_log.append(
                            f"{gene},{hit_b.header},{hit_b.score},{hit_b.start},{hit_b.end},Internal Overlapped with Highest Score,{gene},{hit_a.header},{hit_a.score},{hit_a.start},{hit_a.end}\nHit A Kmer: {kmer_a}\nHit B Kmer: {kmer_b}\n"
                        )
                else:
                    safe.add(j)

    return (
        [node for i, node in enumerate(nodes) if not i in kicked_indices],
        filtered_sequences_log,
        kicks,
    )


def kick_read_consensus(
    ref_consensus,
    match_percent,
    nodes,
    kicked_headers,
    consensus_kicks,
    debug,
    gene,
):
    """
    Generates a consensus sequence from the reference sequences and kicks any reads that have a score
    generated by average_match() below the given threshold.

    Args:
    ----
        aa_output (list): The list of reference sequences
        match_percent (float): The minimum percent of matching characters required for a kick
        nodes (list): The list of nodes to be kicked
        kicked_headers (set): The set of headers that have been kicked
        consensus_kicks (list): The list of kicks for debug
        debug (bool): Whether or not debug mode is enabled
        gene (str): The gene being processed
    Returns:
    -------
        float: The average length of the reference sequences
        list: The list of nodes to be kicked
        str: The consensus sequence formed from the reference sequences
    """

    # Kick reads with a score below the threshold
    for i, read in enumerate(nodes):
        average_matching_cols = average_match(
            read.sequence,
            ref_consensus,
            read.start,
            read.end,
        )
        if average_matching_cols < match_percent:
            if debug:
                length = read.end - read.start
                consensus_kicks.append(
                    f"{gene},{read.header},{average_matching_cols},{length}\n"
                )
            kicked_headers.add(read.header)
            nodes[i] = None

    return [i for i in nodes if i is not None]


def average_match(seq_a, consensus, start, end):
    """
    Returns a score based on the matching percent of characters in the given sequence and the consensus.
    The score is calculated by taking the total matching characters where the sequence does not contain a gap
    and less than 50% of references contain a gap, and dividing it by the total number of characters in the sequence.

    Args:
    ----
        seq_a (str): The sequence to be checked
        consensus (dict): The consensus formed by all the candidates
        start (int): The start index of the sequence
        end (int): The end index of the sequence
    Returns:
    -------
        float: The matching score
    """
    match = 0
    total = 0
    for i in range(start, end):
        if consensus[i].count("-") / len(consensus[i]) > 0.5:
            continue

        total += 1

        if seq_a[i] == "-":
            match -= 1
            continue

        if seq_a[i] in consensus[i]:
            match += 1

    if total == 0:
        return 0

    return match / total


def process_batch(
    batch_args: BatchArgs,
):
    """
    Processes a batch of genes

    Args:
    ----
        batch_args (BatchArgs): The arguments for the batch
    Returns:
    -------
        bool: True if the batch was successful, False otherwise
        list: The list of kicks for debug
        int: The total number of kicks
        list: The list of genes that were kicked
        list: The list of consensus kicks for debug
        int: The total number of sequences that passed
    """
    args = batch_args.args
    consensus_kicks = []
    reported_regions = []
    overlap_kicks = []
    internal_kicks = []

    for input_gene in batch_args.genes:
        gene = input_gene.split(".")[0]
        kicked_headers = set()
        printv(f"Doing: {gene}", args.verbose, 2)

        nt_out = path.join(batch_args.nt_out_path, input_gene)
        aa_out = path.join(batch_args.aa_out_path, input_gene.replace(".nt.", ".aa."))

        nt_in = path.join(batch_args.nt_input_path, input_gene)
        aa_in = path.join(batch_args.aa_input_path, input_gene.replace(".nt.", ".aa."))

        try:
            aa_sequences = list(parse_fasta(aa_in))
        except (ValueError, OSError):
            print(f"[hmmfilter] Failed to parse fasta for gene '{input_gene}': {traceback.format_exc()}")
            continue

        aa_output = []

        nodes = []

        this_gene_scores = batch_args.gene_scores.get(gene, {})

        # make nodes out of the non reference sequences for processing
        aa_count = 0
        base_to_id = {}
        for header, sequence in aa_sequences:
            aa_output.append((header, sequence))
            if header.endswith("."):
                continue

            aa_count += 1

            start, end = find_index_pair(sequence, "-")
            try:
                base = header.split("|")[3]
            except IndexError:
                print(f"[hmmfilter] Could not parse header '{header}' in gene '{input_gene}': {traceback.format_exc()}")
                continue
            score_key = "_".join(base.split("_")[0:2])
            nodes.append(
                NODE(
                    header=header,
                    bh_id=base_to_id.setdefault(base, len(nodes)),
                    score=this_gene_scores.get(score_key, 0),
                    sequence=sequence,
                    start=start,
                    end=end,
                    index=0,
                    kicks=[],
                    saves=[],
                    has_been_saved=False,
                )
            )

        ref_average_data_length = []
        ref_consensus = defaultdict(list)

        # Create a consensus using dumb_consensus from sapphyre_tools
        reference_seqs = [seq for header, seq in aa_output if header.endswith(".")]
        # Create a flex consensus using the reference sequences
        for seq in reference_seqs:
            start, end = find_index_pair(seq, "-")
            inner_gaps = 0
            for i in range(start, end):
                ch = seq[i]
                ref_consensus[i].append(ch)
                if ch == "-":
                    inner_gaps += 1

            # Non-gap count = (end - start) - inner_gaps; chars outside [start, end) are all gaps
            ref_average_data_length.append((end - start) - inner_gaps)

        nodes = kick_read_consensus(
            ref_consensus,
            args.matching_consensus_percent,
            nodes,
            kicked_headers,
            consensus_kicks,
            args.debug,
            gene,
        )

        # Calculate the average amount of data characters in the reference sequences
        if ref_average_data_length:
            ref_average_data_length = sum(ref_average_data_length) / len(
                ref_average_data_length
            )
        else:
            ref_average_data_length = 0

        nodes.sort(key=lambda hit: hit.score, reverse=True)
        header_to_hits = defaultdict(list)
        for node in nodes:
            header_to_hits[node.bh_id].append(node)

        for node, hits in header_to_hits.items():
            for hit, hit_b in combinations(hits, 2):

                overlap_coords = get_overlap(
                    hit.start, hit.end, hit_b.start, hit_b.end, 1
                )
                amount_of_overlap = (
                    0
                    if overlap_coords is None
                    else overlap_coords[1] - overlap_coords[0]
                )
                distance = (hit_b.end - hit_b.start) + 1
                percentage_of_overlap = amount_of_overlap / distance if distance else 0
                if percentage_of_overlap >= 0.8:
                    kicked_headers.add(hit_b.header)
                    if args.debug:
                        overlap_kicks.append(
                            f"{hit_b.header},{hit_b.score},{hit_b.start},{hit_b.end},Same Header Overlap Lowest Score,{hit.header},{hit.score},{hit.start},{hit.end}"
                        )

        nodes = [i for i in nodes if i.header not in kicked_headers]
        nodes, internal_log, internal_header_kicks = internal_filter_gene(
            nodes,
            args.debug,
            gene,
            args.min_overlap_hmmfilter,
            args.score_diff_internal,
        )
        kicked_headers.update(internal_header_kicks)
        internal_kicks.extend(internal_log)

        x_cand_consensus, _ = do_consensus(nodes, args.consensus, batch_args.has_dupes)

        for i, let in enumerate(x_cand_consensus):
            if let == "X":
                reported_regions.append(f"{gene},{i}")

        aa_output = [
            (header, seq) for header, seq in aa_output if header not in kicked_headers
        ]
        # Align kicks to the NT
        nt_sequences = [
            (header, sequence)
            for header, sequence in parse_fasta(nt_in)
            if header not in kicked_headers
        ]

        aa_has_candidate = False
        for header, sequence in aa_output:
            if not header.endswith("."):
                aa_has_candidate = True
                break

        if aa_has_candidate:
            write_fasta(aa_out, aa_output, batch_args.compress)
            write_fasta(nt_out, nt_sequences, batch_args.compress)

    return (
        consensus_kicks,
        internal_kicks,
        reported_regions,
        overlap_kicks,
    )


def do_folder(args: HmmfilterArgs, input_path: str):
    """
    Seperates the genes into batches and processes them in parallel

    Args:
    ----
        args (HmmfilterArgs): The arguments for the Hmmfilter
        input_path (str): The path to the input folder
    Returns:
    -------
        bool: True if the folder was processed successfully, False otherwise
    """
    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    orthoset_root = orthoset_dir(input_path, args.orthoset)
    hmmfilter_path = path.join(orthoset_root, "outlier", "hmmfilter")
    nt_out_path = path.join(hmmfilter_path, "nt")
    aa_out_path = path.join(hmmfilter_path, "aa")

    mkdir(hmmfilter_path)
    mkdir(nt_out_path)
    mkdir(aa_out_path)

    hits_path = hits_db_path(input_path, args.orthoset)
    gene_scores = {}
    has_dupes = not args.no_dupes
    if path.exists(hits_path):
        hits_db = RocksDB(hits_path, read_only=True)
        gene_scores = json.decode(
            hits_db.get("getall:hmm_gene_scores"), type=dict[str, dict[str, float]]
        )
        del hits_db

    if args.from_folder == "align":
        aa_input_path = path.join(orthoset_root, "align")
        nt_input_path = path.join(orthoset_root, "nt_aligned")
    else:
        if args.from_folder == "trimmed":
            input_folder = path.join(orthoset_root, args.from_folder)
        else:
            input_folder = path.join(orthoset_root, "outlier", args.from_folder)
        nt_input_path = path.join(input_folder, "nt")
        aa_input_path = path.join(input_folder, "aa")

    # Process NT
    genes = [
        gene
        for gene in listdir(nt_input_path)
        if gene.split(".")[-1] in ["fa", "gz", "fq", "fastq", "fasta"]
    ]

    per_thread = ceil(len(genes) / args.processes)

    batched_arguments = []
    for i in range(0, len(genes), per_thread):
        this_batch_genes = genes[i : i + per_thread]
        this_batch_scores = {}

        for raw_gene in this_batch_genes:
            gene = raw_gene.split(".")[0]
            this_batch_scores[gene] = gene_scores.get(gene, {})

        batched_arguments.append(
            BatchArgs(
                args,
                this_batch_genes,
                nt_input_path,
                nt_out_path,
                aa_input_path,
                aa_out_path,
                args.compress,
                this_batch_scores,
                has_dupes,
            )
        )

    if args.processes <= 1:
        results = []
        for batch in batched_arguments:
            results.append(process_batch(batch))
    else:
        with Pool(args.processes) as pool:
            results = pool.map(process_batch, batched_arguments)

    consensus_log = []
    internal_log = []
    reported_regions = []
    overlap_log = []
    for consensus_kicks, internal_kicks, batch_regions, overlap_kicks in results:
        consensus_log.extend(consensus_kicks)
        internal_log.extend(internal_kicks)
        reported_regions.extend(batch_regions)
        overlap_log.extend(overlap_kicks)

    if args.debug:
        print(f"Internal Kicks: {len(internal_log)}")
        hmm_log_dir = path.join(orthoset_root, "logs")
        makedirs(hmm_log_dir, exist_ok=True)

        with open(path.join(hmm_log_dir, "hmmfilter_kicked_consensus.txt"), "w") as fp:
            fp.write("Kicked Gene,Header,Score,Start,End\n")
            fp.write("\n".join(consensus_log))

        with open(path.join(hmm_log_dir, "hmmfilter_region_of_X.txt"), "w") as fp:
            fp.write("Gene,Position,Coverage\n")
            fp.write("\n".join(reported_regions))

        with open(path.join(hmm_log_dir, "hmmfilter_internal_kicks.txt"), "w") as fp:
            fp.write(
                "Kicked Gene,Header,Frame,Score,Start,End,Reason,Master Gene,Header,Frame,Score,Start,End\n"
            )
            fp.write("\n".join(internal_log))

        with open(path.join(hmm_log_dir, "hmmfilter_overlap_kicks.txt"), "w") as fp:
            fp.write("Header,Score,Start,End,Reason,Header,Frame,Score,Start,End\n")
            fp.write("\n".join(overlap_log))

    printv(f"Done! Took {time_keeper.differential():.2f} seconds", args.verbose, 1)

    return True


def main(args, from_folder):
    """Run the hmmfilter entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        from_folder (Any): Directory containing from.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    matching_consensus_percent = to_percent(args.matching_consensus_percent, "matching_consensus_percent")
    this_args = HmmfilterArgs(
        compress=args.compress,
        processes=args.processes,
        verbose=args.verbose,
        debug=args.debug,
        consensus=args.hmmfilter_consensus,
        from_folder=from_folder,
        min_overlap_hmmfilter=args.min_overlap_hmmfilter,
        score_diff_internal=args.score_diff_internal,
        matching_consensus_percent=matching_consensus_percent,
        no_dupes=args.no_dupes,
    )
    return do_folder(this_args, args.INPUT)


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Outlier"
    raise Exception(
        msg,
    )
