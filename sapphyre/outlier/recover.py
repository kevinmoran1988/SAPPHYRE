from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
from msgspec import Struct
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    dumb_consensus_dupe,
    find_index_pair,
    get_overlap,
    is_same_kmer,
)
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import printv
from ..utils.parsers import parse_fasta, write_fasta


class NODE(Struct):
    header: str
    count: int
    nt_sequence: str
    sequence: str
    start: int
    end: int
    children: list
    codename: str
    is_contig: bool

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
        before = len(self.nt_sequence) - self.nt_sequence.count("-")
        # If node_2 is contained inside self
        if node_2.start >= self.start and node_2.end <= self.end:
            self.nt_sequence = (
                self.nt_sequence[:overlap_coord]
                + node_2.nt_sequence[overlap_coord : node_2.end]
                + self.nt_sequence[node_2.end :]
            )

        # If node_2 contains self
        elif self.start >= node_2.start and self.end <= node_2.end:
            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord]
                + self.nt_sequence[overlap_coord : self.end]
                + node_2.nt_sequence[self.end :]
            )

            self.start = node_2.start
            self.end = node_2.end
        # If node_2 is to the right of self
        elif node_2.start >= self.start:
            self.nt_sequence = (
                self.nt_sequence[:overlap_coord] + node_2.nt_sequence[overlap_coord:]
            )

            self.end = node_2.end
        # If node_2 is to the left of self
        else:
            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord] + self.nt_sequence[overlap_coord:]
            )

            self.start = node_2.start

        # Save node_2 and the children of node_2 to self
        self.children.append(node_2.header)
        self.children.extend(node_2.children)
        if (len(self.nt_sequence) - self.nt_sequence.count("-")) > before:
            self.is_contig = True

    def get_children(self):
        """Returns the children of the current node.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for get children.
        """
        return [self.header.split("|")[3]] + [i.split("|")[3] for i in self.children]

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


def make_duped_consensus(raw_sequences: list, threshold: float) -> str:
    """Build duped consensus.

    Args:
    ----
        raw_sequences (list): list value for raw sequences.
        threshold (float): Threshold used for threshold.
    Returns:
    -------
        str: Computed result for make duped consensus.
    """
    bundled_seqs = [
        (seq, int(header.split("|")[5]))
        for header, seq in raw_sequences
        if header[-1] != "."
    ]
    return dumb_consensus_dupe(bundled_seqs, threshold, 0)


def find_non_depth_regions(sequence, buffer=10):
    """Find non depth regions.

    Args:
    ----
        sequence (Any): Value for sequence.
        buffer (Any): Value for buffer.
    Returns:
    -------
        Any: Computed result for find non depth regions.
    """
    # Single pass: identify non-'X'/'?' regions and merge any whose gap is
    # within `buffer` directly into the running merged region.
    merged_regions = []
    region_start = None  # start of the current open non-X/? region
    current_start = None
    current_end = None

    for i, char in enumerate(sequence):
        if char != "X" and char != "?":
            if region_start is None:
                region_start = i
        else:
            if region_start is not None:
                # Close this region at i and try to merge into the running one.
                if current_start is None:
                    current_start, current_end = region_start, i
                elif region_start <= current_end + buffer:
                    current_end = max(current_end, i)
                else:
                    merged_regions.append((current_start, current_end))
                    current_start, current_end = region_start, i
                region_start = None

    # Close the trailing region if the sequence ends mid-region.
    if region_start is not None:
        end = len(sequence)
        if current_start is None:
            current_start, current_end = region_start, end
        elif region_start <= current_end + buffer:
            current_end = max(current_end, end)
        else:
            merged_regions.append((current_start, current_end))
            current_start, current_end = region_start, end

    if current_start is not None:
        merged_regions.append((current_start, current_end))

    return merged_regions


def do_gene(
    gene,
    blosum_nt_folder,
    trimmed_folder,
    aa_input,
    nt_input,
    aa_output,
    nt_output,
    verbose,
    compress,
):
    """Run gene.

    Args:
    ----
        gene (Any): Gene identifier.
        blosum_nt_folder (Any): Directory containing blosum nt.
        trimmed_folder (Any): Directory containing trimmed.
        aa_input (Any): Value for aa input.
        nt_input (Any): Value for nt input.
        aa_output (Any): Value for aa output.
        nt_output (Any): Value for nt output.
        verbose (Any): Verbosity level.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        Any: Computed result for do gene.
    """
    printv(f"Processing: {gene}", verbose, 2)

    min_overlap = 12  # Minimum overlap between read and consensus data

    aa_gene = gene.replace(".nt.", ".aa.")

    internal_seqs = list(parse_fasta(Path(nt_input, gene)))
    blosum_headers = {header for header, _ in parse_fasta(Path(blosum_nt_folder, gene))}
    internal_headers = {header for header, _ in internal_seqs}

    # Single pass over trimmed_seqs: build kicked_sequences + per-header non-gap
    # bounds. Sequences are not mutated across the recovery loop, so caching
    # the (start, end) here saves an O(passes * kicked) rescan later.
    kicked_sequences = []
    kicked_bounds = {}
    for header, sequence in parse_fasta(Path(trimmed_folder, "nt", gene)):
        if header in blosum_headers or header in internal_headers:
            continue
        kicked_sequences.append((header, sequence))
        kicked_bounds[header] = find_index_pair(sequence, "-")
    recovered = []
    saved_headers = set()

    # added_sequences = set()
    new_seq_added = True
    while new_seq_added:
        new_seq_added = False
        internal_sequences = [x[1] for x in internal_seqs]
        consensus_seq = make_duped_consensus(internal_seqs, 0.5)

        kicked_sequences = [
            (header, sequence)
            for header, sequence in kicked_sequences
            if header not in saved_headers
        ]
        if not kicked_sequences:
            break

        consensus_seq = convert_consensus(internal_sequences, consensus_seq)
        regions = find_non_depth_regions(consensus_seq)
        to_check = []
        for header, sequence in kicked_sequences:
            start, end = kicked_bounds[header]

            doesnt_overlap = True
            best_small_overlap = min_overlap
            bso_coords = None
            for rstart, rend in regions:
                overlap_coords = get_overlap(start, end, rstart, rend, 1)
                if overlap_coords:
                    amount = overlap_coords[1] - overlap_coords[0]

                    if amount >= min((end - start), (rend - rstart)):
                        doesnt_overlap = False
                        break

                    if amount >= best_small_overlap:  # Greater than 12
                        best_small_overlap = amount
                        bso_coords = overlap_coords

            if doesnt_overlap and bso_coords:
                to_check.append((header, sequence, bso_coords[0], bso_coords[1]))

        if to_check:
            for header, sequence, start, end in to_check:
                kick_kmer = sequence[start:end]
                consensus_kmer = consensus_seq[start:end]
                if is_same_kmer(kick_kmer, consensus_kmer):
                    recovered.append(header)
                    saved_headers.add(header)
                    internal_seqs.append((header, sequence))
                    new_seq_added = True

    out_nt = internal_seqs.copy()

    aa_references = []
    aa_candidates = []
    for header, sequence in parse_fasta(Path(aa_input, aa_gene)):
        if header.endswith("."):
            aa_references.append((header, sequence))
        else:
            aa_candidates.append((header, sequence))

    if saved_headers:
        for header, sequence in parse_fasta(Path(trimmed_folder, "aa", aa_gene)):
            if header in saved_headers:
                aa_candidates.append((header, sequence))

    if aa_candidates:
        aa_candidates.sort(key=lambda x: find_index_pair(x[1], "-")[0])
        aa_order = [header for header, _ in aa_candidates]
        nt_sequences = dict(out_nt)
        out_nt = [
            (header, nt_sequences[header])
            for header in aa_order
            if not header.endswith(".")
        ]

        write_fasta(Path(nt_output, gene), out_nt, compress)
        write_fasta(
            Path(aa_output, gene.replace(".nt.", ".aa.")),
            aa_references + aa_candidates,
            compress,
        )

    return recovered


def main(args, sub_dir):
    """Run the recover entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        sub_dir (Any): Directory containing sub.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    timer = TimeKeeper(KeeperMode.DIRECT)

    folder = args.INPUT
    outlier_folder = Path(folder, "outlier")
    blosum_nt_folder = Path(outlier_folder, "blosum", "nt")
    trimmed_folder = Path(folder, "trimmed")
    if not trimmed_folder.exists():
        printv(
            f"ERROR: trimmed folder not found at {trimmed_folder} — "
            "did the trim stage run? Skipping recover.",
            args.verbose,
            0,
        )
        return False
    input_folder = Path(outlier_folder, sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    printv(f"Processing: {folder}", args.verbose)

    output_folder = Path(folder, "outlier", "recovered")

    aa_output = output_folder.joinpath("aa")
    nt_output = output_folder.joinpath("nt")

    if not path.exists(aa_output):
        makedirs(str(aa_output), exist_ok=True)
        makedirs(str(nt_output), exist_ok=True)

    aa_input = input_folder.joinpath("aa")
    nt_input = input_folder.joinpath("nt")

    genes = [fasta for fasta in listdir(nt_input) if ".fa" in fasta]

    arguments = [
        (
            gene,
            blosum_nt_folder,
            trimmed_folder,
            aa_input,
            nt_input,
            aa_output,
            nt_output,
            args.verbose,
            args.compress,
        )
        for gene in genes
    ]
    if args.processes > 1:
        with Pool(args.processes) as pool:
            results = pool.starmap(do_gene, arguments)
    else:
        results = []
        for arg in arguments:
            results.append(do_gene(*arg))

    printv(f"Recovered {sum(len(i) for i in results)} sequences.", args.verbose)

    if args.debug:
        recover_log_dir = Path(folder, "logs")
        recover_log_dir.mkdir(parents=True, exist_ok=True)
        with open(recover_log_dir / "recovered_sequences.txt", "w") as f:
            for gene_result in results:
                for header in gene_result:
                    if header:
                        f.write(header + "\n")

    printv(f"Done! Took {timer.differential():.2f} seconds", args.verbose)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre outlier"
    raise RuntimeError(
        MSG,
    )
