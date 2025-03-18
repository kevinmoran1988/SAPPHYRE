from __future__ import annotations
from collections import Counter, defaultdict, namedtuple
import itertools
from multiprocessing import Manager, cpu_count
import subprocess
from math import ceil
from multiprocessing.pool import Pool
from os import listdir, makedirs, mkdir, path, remove, stat, system
from shutil import rmtree
from statistics import median
from subprocess import Popen, run
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import time
from numpy import percentile
from psutil import Process
import pyfamsa
from sapphyre_tools import blosum62_distance, find_index_pair, sigclust, delete_empty_columns
from xxhash import xxh3_64
from wrap_rocks import RocksDB
from pr2codon import pn2codon
from .timekeeper import KeeperMode, TimeKeeper
from .utils import gettempdir, parseFasta, printv, writeFasta, iter_queue
from .directional_cluster import cluster_ids, node_to_ids, quick_rec, within_distance

def get_aln_path(orthoset_dir: str) -> str:
    """
    Checks if /trimmed subdirectory exists. If so, returns a path to /trimmed.
    Otherwise, returns a path to /aln dir.
    """
    ALN_FOLDER = "aln"
    TRIMMED_FOLDER = "trimmed"
    CLEAN_FOLDER = "cleaned"
    FINAL_FOLDER = "final"
    RAW_FOLDER = "raw"

    final = path.join(orthoset_dir, FINAL_FOLDER)
    if path.exists(final):
        return final
    
    cleaned = path.join(orthoset_dir, CLEAN_FOLDER)
    if path.exists(cleaned):
        return cleaned

    trimmed = path.join(orthoset_dir, TRIMMED_FOLDER)
    if path.exists(trimmed):
        return trimmed
    
    aln = path.join(orthoset_dir, ALN_FOLDER)
    if path.exists(aln):    
        return aln
    
    return path.join(orthoset_dir, RAW_FOLDER)


def get_start(sequence: str) -> int:
    """Returns the index of the first non-gap character in the sequence.

    Args:
    ----
        sequence (str): The sequence to check
    Returns:
        int: The index of the first non-gap character
    """
    for i, char in enumerate(sequence):
        if char != "-":
            return i
    return -1


def process_genefile(
    gene_path: str,
) -> tuple[int, dict[str, str], dict[str, str], dict[str, list[str]], dict[str, str]]:
    """Returns the number of sequences, the sequences, the target references, the reinsertions and the
    trimmed header to full header.

    Reinsertions are dupes where the sequences are exactly the same. To save on computation we
    insert these duplicates into the alignment after it has been generated right next to their
    duplicate parents with the same alignment.

    Args:
    ----
        path (str): The path to the gene file
    Returns:
        tuple[int, dict[str, str], dict[str, str], dict[str, list[str]], dict[str, str]]:
        The number of sequences, the sequences, the targets, the reinsertions and the
        trimmed header to full header.
    """
    data = {}
    targets = {}
    reinsertions = defaultdict(list)

    seq_to_first_header = {}
    trimmed_header_to_full = {}
    for header, sequence in parseFasta(gene_path):
        if header.endswith("."):
            targets[header.split("|")[2]] = header
            continue

        seq_hash = xxh3_64(sequence).hexdigest()
        header_hash = xxh3_64(header).hexdigest()
        trimmed_header_to_full[header_hash] = header
        if seq_hash not in seq_to_first_header:
            seq_to_first_header[seq_hash] = header
        else:
            reinsertions[seq_to_first_header[seq_hash]].append(header)
            continue
        # Delete gaps from previous alignment
        data[header_hash] = sequence.replace("-", "")

    return len(data), data, targets, reinsertions, trimmed_header_to_full


def compare_cluster(
    cluster_a: list[str],
    cluster_b: list[str],
    kmers: dict[str, set],
) -> float:
    """Calculates the average kmer similarity between children of two clusters.

    Args:
    ----
        cluster_a (list[str]): A list of headers in cluster a
        cluster_b (list[str]): A list of headers in cluster b
        kmers (dict[str, set]): A dictionary of header -> set of kmers
    Returns:
        float: The average similarity between children of two clusters
    """
    average_identity = []
    for head_a in cluster_a:
        for head_b in cluster_b:
            if head_a == head_b:
                continue
            akmers = kmers[head_a]
            bkmers = kmers[head_b]

            similar = akmers.intersection(bkmers)
            average_identity.append(len(similar) / min(len(akmers), len(bkmers)))

    return sum(average_identity) / len(average_identity)


def generate_clusters(data: dict[str, str], second_run) -> list[list[str]]:
    """Generates clusters from a dictionary of header -> sequence.

    Clusters are based on the average identity of kmers between sequences.

    Args:
    ----
        data (dict[str, str]): A dictionary of header -> sequence
    Returns:
        list[list[str]]: A list of each clusters' headers
    """

    with NamedTemporaryFile(
        dir=gettempdir(), mode="w+", suffix=".fa"
    ) as tmp_in, NamedTemporaryFile(
        dir=gettempdir(), mode="w+", suffix=".txt"
    ) as tmp_result:
        writeFasta(tmp_in.name, data.items())
        tmp_in.flush()

        # if second_run:
        #     system(
        #         f"diamond cluster -d {tmp_in.name} -o {tmp_result.name} --approx-id 85 --member-cover 65 --threads 1 --ignore-warnings --quiet"
        #     )
        # else:
        #     system(
        #         f"diamond cluster -d {tmp_in.name} -o {tmp_result.name} --approx-id 85 --member-cover 70 --threads 1 --ignore-warnings --quiet"
        #     )
        terminal_args = [
            "diamond", "cluster",
            "-d", str(tmp_in.name),
            "-o", str(tmp_result.name),
            "--approx-id", "87.5" if second_run else "85",
            "--member-cover", "75" if second_run else "70",
            "--threads", "1",
            "--ignore-warnings", "--quiet"]
        with Popen(terminal_args) as diamond_run:
            diamond_process = Process(diamond_run.pid)
            first_zero_time = None
            DIAMOND_WAIT = 10
            while True:
                try:
                    cpu_percent = diamond_process.cpu_percent()
                    if diamond_run.poll() is not None:  # if process has a finished, break
                        break
                    if cpu_percent == 0.0:  # if process is not using cpu, break
                        if first_zero_time is None:
                            first_zero_time = time()
                        else:
                            if time() - first_zero_time > DIAMOND_WAIT:
                                diamond_process.terminate()
                                print(f"Zombie diamond process {diamond_run.pid} found. Breaking and rerunning")
                                diamond_process.terminate()
                                break
                    else:
                        first_zero_time = None
                    #sleep(1)  # sleep to avoid spamming the cpu with polling ops
                except KeyboardInterrupt:
                    break
                
            if diamond_run.returncode != 0:
                print(f"Non-zero exit code for diamond, rerunning process {diamond_run.pid} on {tmp_in.name}")
                run(terminal_args, check=False)
            cluster_children = defaultdict(list)

        for line in tmp_result.read().splitlines():
            if line.strip():
                master, child = line.split("\t")
                cluster_children[master].append(child)

    return cluster_children.values()


def seperate_into_clusters(
    cluster_children: list[list[str]],
    data: dict[str, str],
) -> list[list[str]]:
    """Seperates sequence records into clusters and subclusters
    if they are larger than SUBCLUSTER_AT.

    Args:
    ----
        cluster_children (list[list[str]]): A list of each clusters' headers
        data (dict[str, str]): A dictionary of header -> sequence
    Returns:
        list[list[str]]: A list of each clusters' headers
    """
    SUBCLUSTER_AT = 1000  # Subcluster threshold
    CLUSTER_EVERY = 500  # Sequences per subcluster
    clusters = []
    for this_cluster in cluster_children:
        if this_cluster is not None:
            if len(this_cluster) > SUBCLUSTER_AT:
                clusters_to_create = ceil(len(this_cluster) / CLUSTER_EVERY)
                records = [(header, data[header]) for header in this_cluster]
                sub_clusters = sigclust(records, 8, clusters_to_create)
                clusters.extend(sub_clusters)
                continue

            clusters.append(this_cluster)

    return clusters


def generate_tmp_aln(
    aln_file: str,
    targets: dict[str, str],
    dest: NamedTemporaryFile,
    parent_tmpdir: str,
    debug: float,
    this_intermediates: str,
    align_method: str,
    second_run: bool,
    aligner_threads: int,
    gene,
) -> None:
    """Grabs target reference sequences. If the current align method is equal to base, then delete empty columns.
    For all other methods, return the sequences without gaps and realign them.

    Args:
    ----
        aln_file (str): The path to the alignment file
        targets (dict[str, str]): A dictionary of target -> header
        tmp (NamedTemporaryFile): The temporary file to write to
        debug (float): Whether to write debug files
        this_intermediates (str): The path to the intermediates debug folder
    Returns:
        None
    """
    with NamedTemporaryFile(
        dir=parent_tmpdir, mode="w+", prefix="References_"
    ) as tmp_prealign:
        sequences = []
        for header, sequence in parseFasta(aln_file, True):
            if header.split(" ")[0] in targets:
                if len(sequence) != sequence.count("-"):
                    sequences.append((targets[header.split(" ")[0]], sequence))
                    
        if align_method == "famsa":
            writeFasta(dest.name, sequences)
            return

        if align_method == "base":
            empty_columns = None
            for header, sequence in sequences:
                if empty_columns is None:
                    empty_columns = [True] * len(sequence)

                for col, let in enumerate(sequence):
                    if let != "-":
                        empty_columns[col] = False

            to_write = []
            for header, sequence in sequences:
                to_write.append(
                    (
                        header,
                        "".join(
                            [
                                let
                                for col, let in enumerate(sequence)
                                if not empty_columns[col]
                            ],
                        ),
                    ),
                )
        else:
            to_write = []
            for header, sequence in sequences:
                to_write.append(
                    (
                        header,
                        sequence.replace("-", ""),
                    ),
                )
        # Skip realignment if there is only one sequence
        if len(to_write) <= 1 or align_method == "base":
            writeFasta(dest.name, to_write)
        else:
            writeFasta(tmp_prealign.name, to_write)
            tmp_prealign.flush()

            if align_method == "clustal":
                
                cmd = ["clustalo", "-i", tmp_prealign.name, "-o", dest.name, f"--thread={aligner_threads}", "--full", "--force"]
                subprocess.run(cmd, stdout=subprocess.DEVNULL)
                #system(
                    #f"clustalo -i '{tmp_prealign.name}' -o '{dest.name}' --thread=1 --full --force"
                #)
            else:
                system(
                    f"mafft --localpair --quiet --thread {aligner_threads} --anysymbol '{tmp_prealign.name}' > '{dest.name}'"
                )

            references = list(parseFasta(dest.name, True))
            if second_run:
                del_columns = set()
                for i in range(len(references[0][1])):
                    if all(j[1][i].replace("X","-") == "-" for j in references):
                        del_columns.add(i)

                references = [(header, "".join([let for i, let in enumerate(seq) if i not in del_columns])) for header, seq in references]

            writeFasta(dest.name, references)
    dest.flush()
    if debug:
        writeFasta(
            path.join(this_intermediates, "references.fa"), parseFasta(dest.name, True)
        )

CmdArgs = namedtuple(
    "CmdArgs",
    [
        "string",
        "gene_file",
        "result_file",
        "gene",
        "verbose",
        "compress",
        "aln_path",
        "debug",
        "align_method",
        "second_run",
        "top_folder",
        "cluster_max_distance",
        "is_genome",
        "nt_path",
        "table",
    ],
)


def insert_gaps(input_string, positions, existing_gaps={}):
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


def align_cluster(
    cluster_seqs,
    cluster_i,
    gene,
    raw_files_tmp,
    aligned_files_tmp,
    debug,
    this_intermediates,
    trimmed_header_to_full,
    aligner_threads,
):
    """
    Performs a pairwise alignment on a cluster of sequences.

    Args:
    ----
        cluster_seqs (list[tuple[str, str]]): A list of sequence records
        cluster_i (int): And index for the current cluster
        gene (str): The name of the current gene
        raw_files_tmp (str): The path to the raw files temporary directory
        aligned_files_tmp (str): The path to the aligned files temporary directory
        debug (bool): Whether to write debug files
        this_intermediates (str): The path to the intermediates debug folder
    Returns:
    -------
        tuple[str, int, int]: The path to the aligned file, the number of sequences in the cluster and the cluster index
    """
    cluster_length = len(cluster_seqs)
    this_clus_align = f"aligned_cluster_{cluster_i}"
    aligned_cluster = path.join(aligned_files_tmp, this_clus_align)

    raw_cluster = path.join(
        raw_files_tmp,
        f"{gene}_cluster{cluster_i}",
    )
    if cluster_length == 1:
        writeFasta(aligned_cluster, cluster_seqs)

        if debug:
            writeFasta(
                path.join(
                    this_intermediates,
                    this_clus_align,
                ),
                [(trimmed_header_to_full[header], seq) for header, seq in cluster_seqs],
            )
        return (aligned_cluster, len(cluster_seqs), cluster_i)

    writeFasta(raw_cluster, cluster_seqs)
    if debug:
        writeFasta(
            path.join(this_intermediates, this_clus_align),
            [(trimmed_header_to_full[header], seq) for header, seq in cluster_seqs],
        )

    system(f"clustalo -i {raw_cluster} -o {aligned_cluster} --threads={aligner_threads} --full")

    aligned_sequences = list(parseFasta(aligned_cluster, True))

    if debug:
        print(f"clustalo -i {raw_cluster} -o {aligned_cluster} --threads={aligner_threads} --full")
        writeFasta(
            path.join(
                this_intermediates,
                this_clus_align,
            ),
            [(trimmed_header_to_full[header], seq) for header, seq in aligned_sequences],
        )

    return (aligned_cluster, len(aligned_sequences), cluster_i)


def create_subalignment(
    align_method: str,
    parent_tmpdir: str,
    file: str,
    tmp_aln: str,
    cluster_i: int,
    seq_count: int,
    debug: bool,
    this_intermediates: str,
    aligner_threads,
) -> list[tuple[str, str]]:
    """
    Creates a subalignment by aligning an aligned cluster with the reference alignment.

    Args:
    ----
        align_method (str): The alignment method to use
        parent_tmpdir (str): The path to the parent temporary directory
        file (str): The path to the aligned cluster
        tmp_aln (NamedTemporaryFile): The temporary file containing the reference alignment
        cluster_i (int): The index of the current cluster
        seq_count (int): The number of sequences in the cluster
        debug (bool): Whether to write debug files
        this_intermediates (str): The path to the intermediates debug folder
    Returns:
    -------
        list[tuple[str, str]]: The sequences in the subalignment
    """
    if align_method == "famsa":
        raw_seqs = list(parseFasta(file, True)) + [(header, seq.replace("-","")) for header, seq in parseFasta(tmp_aln, True)]
        out_file = path.join(parent_tmpdir, "aligned.fa")
        famsa_sequences = [pyfamsa.Sequence(header.encode(),  seq.encode()) for header, seq in raw_seqs]
        aligner = pyfamsa.Aligner(threads=aligner_threads)
        msa = aligner.align(famsa_sequences)
        return [(sequence.id.decode(), sequence.sequence.decode()) for sequence in msa]
    
    if align_method == "frags":
        out_file = path.join(parent_tmpdir, "aligned.fa")
        command = f"mafft --anysymbol --quiet --jtt 1 --legacygappenalty --addfragments {file} --thread {aligner_threads} {tmp_aln} > {out_file}"

        system(command)

        return list(parseFasta(out_file, True))

    out_file = path.join(parent_tmpdir, f"part_{cluster_i}.fa")

    if seq_count >= 1:
        is_profile = "--is-profile"
    else:
        is_profile = ""

    cmd = ["clustalo", "--p1", tmp_aln, "--p2", file, "-o", out_file, f"--threads={aligner_threads}", "--full", is_profile, "--force"]
    subprocess.run(cmd)
    #system(
        #f"clustalo --p1 {tmp_aln} --p2 {file} -o {out_file} --threads=1 --full {is_profile} --force",
    #)

    if debug:
        print(
            f"clustalo --p1 {tmp_aln} --p2 {file} -o {out_file} --threads={aligner_threads} --full {is_profile} --force"
        )
        writeFasta(
            path.join(
                this_intermediates,
                f"reference_subalignment_{cluster_i}.fa",
            ),
            parseFasta(out_file, True),
        )

    return []


def get_insertions(parent_tmpdir: str, target_dict, ref_path, candidate_headers) -> tuple[list, list, list]:
    """
    Gets the insertion coords for each subalignment

    Args:
    ----
        parent_tmpdir (str): The path to the parent temporary directory containing all the subalignmnets
    Returns:
    -------
        tuple[list, list, list]: The insertion coords, the subalignments and the reference sequences
    """
    subalignments = {}

    global_insertions = Counter()

    refs = []
    for header, seq in parseFasta(ref_path, True):
        if header in target_dict:
            refs.append((target_dict[header], seq))
        elif header.endswith('.'):
            refs.append((header, seq))
    for item in listdir(parent_tmpdir):
        if not item.startswith("part_"):
            continue

        references = []
        this_seqs = []
        for header, seq in parseFasta(path.join(parent_tmpdir, item), True):
            if not header in candidate_headers:
                references.append(seq)
                continue

            this_seqs.append((header, seq))

        insertion_coords = []
        for i in range(len(references[0])):
            if all(seq[i] == "-" for seq in references):
                insertion_coords.append(i - len(insertion_coords))

        this_counter = Counter(insertion_coords).items()

        for key, value in this_counter:
            if global_insertions.get(key, 0) < value:
                global_insertions[key] = value

        subalignments[item] = this_seqs, this_counter

    alignment_insertion_coords = []
    for key, value in global_insertions.items():
        alignment_insertion_coords.extend([key] * value)

    return alignment_insertion_coords, subalignments.values(), refs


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
    final_refs = []

    alignment_insertion_coords.sort()
    for header, seq in refs:
        if alignment_insertion_coords:
            seq = insert_gaps(seq, alignment_insertion_coords)

        final_refs.append((header, seq))

    return final_refs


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
    for seqs, this_msa_insertions in subalignments:
        for header, seq in seqs:
            if alignment_insertion_coords:
                existing_gaps = {k: v for k, v in this_msa_insertions if v > 0}
                seq = insert_gaps(seq, alignment_insertion_coords, existing_gaps)
            out_seqs.append((header, seq))

    out_seqs.sort(key=lambda x: find_index_pair(x[1], "-")[0])

    return out_seqs


def original_order_sort(order: list, sequences: list) -> list:
    """Accepts a list of headers and a list of Records. Returns a list of
    Records in the order of the original list.
    """
    candidates = {header: (header, seq) for header, seq in sequences}
    output = [candidates.get(header, False) for header in order]
    return [x for x in output if x]


def align_nt(
    aa_file: str,
    nt_file: str,
    out_file: str,
    specified_dna_table: int,
    verbose: bool,
    compress: bool,
) -> bool:
    """
    Runs pr2codon on a single gene and writes the result to a file

    Args:
    ----
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        out_file (Path): Path to output file
        specified_dna_table (dict): DNA table to use
        verbose (int): Verbosity level
        compress (bool): Whether to compress output
    Returns:
    -------
        bool: Whether the gene was processed successfully
    """
    gene = path.basename(aa_file).split(".")[0]
    printv(f"Doing: {gene}", verbose, 2)
    if not path.exists(aa_file):
        if path.exists(aa_file + ".gz"):
            aa_file += ".gz"
        else:
            if path.exists(aa_file.replace(".gz", "")):
                aa_file = aa_file.replace(".gz", "")
            else:
                printv(f"ERROR CAUGHT in {gene}: AA file does not exist", verbose, 0)
                return False
    if not path.exists(nt_file):
        if path.exists(nt_file + ".gz"):
            nt_file += ".gz"
        else:
            if path.exists(nt_file.replace(".gz", "")):
                nt_file = nt_file.replace(".gz", "")
            else:
                printv(f"ERROR CAUGHT in {gene}: NT file does not exist", verbose, 0)
                return False
    seqs, order = read_and_convert_fasta_files(gene, aa_file, nt_file, verbose)

    if seqs is False:
        return False

    outfile_stem = path.basename(out_file).split(".")[0]
    aligned_result = pn2codon(outfile_stem, specified_dna_table, seqs)
    aligned_lines = aligned_result.splitlines()

    records = []
    for i in range(0, len(aligned_lines) - 1, 2):
        records.append((aligned_lines[i].lstrip(">"), aligned_lines[i + 1]))

    records = original_order_sort(order, records)

    writeFasta(str(out_file), records, compress)

    return True


def read_and_convert_fasta_files(
    gene: str,
    aa_file: str,
    nt_file: str,
    verbose: bool,
) -> dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]:
    """
    Grabs the aa and nt sequence pairs while also checking whether the NT file has refs or if any of the headers are missing in either files

    Args:
    ----
        gene (str): Name of gene
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        verbose (int): Verbosity level
    Returns:
    -------
        dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]: Dictionary of headers to tuples of (AA header, AA sequence) and (NT header, NT sequence)
    """
    aas = []
    nts = {}

    aa_order = []

    nt_has_refs = False
    for i, nt in enumerate(parseFasta(nt_file)):
        nt_header = nt[0]
        if i == 0 and nt_header[-1] == ".":
            nt_has_refs = True

        nts[nt_header] = nt
    # sort shouldn't affect refs, so they need a seperate list
    aa_intermediate = []

    for aa_header, aa_seq in parseFasta(aa_file, True):
        if aa_header[-1] == ".":
            aas.append((aa_header.strip(), aa_seq.strip()))
        else:
            aa_order.append(aa_header)
            aa_intermediate.append((aa_header.strip(), aa_seq.strip()))
    # sort aa candidates by first and last data bp
    aa_intermediate.sort(key=lambda x: find_index_pair(x[1], "-"))
    # add candidates to references
    aas.extend(aa_intermediate)

    # if no nt refs found, do not process aa refs
    aa_final = aas
    if not nt_has_refs:
        aa_final = aa_intermediate

    # Nt has header AA doesn't
    if len(nts) > len(aa_final):
        printv(
            f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA ({len(nts)}) file than in PEP sequence FASTA file ({len(aa_final)})",
            verbose,
            0,
        )
        return False, []

    result = {}
    i = -1
    for header, sequence in aa_final:
        try:
            if header not in result:
                i += 1
            result[header] = ((header, sequence), (i, *nts[header]))
        except KeyError as e:
            printv(
                f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence FASTA file that does not exist in NUC sequence FASTA file",
                verbose,
                0,
            )
            printv(f"SEQUENCE MISSING: {e}", verbose, 0)
            return False, []
    return result, aa_order


class Aligner:
    def __init__(self, verbose, compress, aligner_threads, aln_path, debug, align_method, second_run, top_folder, cluster_max_distance, is_genome, nt_path, table, aa_pass_path, nt_pass_path, aa_fail_path, nt_fail_path, isolate_aa_path, isolate_nt_path, gfm, parent_length_kick, mito_kick, flag_scaffold, map_mode, map_coverage, coverage_pass):
        self.verbose = verbose
        self.compress = compress
        self.aligner_threads = aligner_threads
        self.aln_path = aln_path
        self.debug = debug
        
        actual_method = align_method
        if gfm == "prokka" or (gfm in {"multi", "exonfinder"} and second_run):
            actual_method = "famsa"

        self.align_method = actual_method
        
        self.second_run = second_run
        self.top_folder = top_folder
        self.cluster_max_distance = cluster_max_distance
        self.is_genome = is_genome
        self.nt_path = nt_path
        self.table = table
        self.aa_pass_path = aa_pass_path
        self.nt_pass_path = nt_pass_path
        self.aa_fail_path = aa_fail_path
        self.nt_fail_path = nt_fail_path
        self.isolate_aa_path = isolate_aa_path
        self.isolate_nt_path = isolate_nt_path
        self.gfm = gfm
        self.parent_length_kick = parent_length_kick
        self.mito_kick = mito_kick
        self.flag_scaffold = flag_scaffold
        self.map_mode = map_mode
        self.map_coverage = map_coverage
        self.coverage_pass = coverage_pass
        
        self.jobs_queue = None
        self.results_queue = None
        
    def align_jobs(self, id):
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            gene_file, result_file, gene = queue_entry
 
            self.results_queue.put(self.align(gene_file, result_file, gene))
        return id

    def align(self, gene_file, result_file, gene):
        keeper = TimeKeeper(KeeperMode.DIRECT)
        debug = self.debug
        printv(f"Doing: {gene} ", self.verbose, 2)

        temp_dir = gettempdir()
        clusters = []
        cluster_string = ""
        aligned_ingredients = []
        if self.is_genome:
            get_id = lambda header: header.split("|")[3].split("&&")[0].replace("NODE_","")
        else:
            get_id = lambda header: header

        if not path.exists(result_file) and not path.exists(result_file + ".gz"):
            this_intermediates = path.join("intermediates", gene)
            if debug and not path.exists(this_intermediates):
                mkdir(this_intermediates)
            aln_file = path.join(self.aln_path, gene + ".fa" if "raw" in self.aln_path else gene + ".aln.fa")

        result_path = None
        if path.exists(result_file):
            if stat(result_file).st_size > 0:
                result_path = result_file
        elif path.exists(result_file + ".gz"):
            if stat(result_file + ".gz").st_size > 0:
                result_path = result_file + ".gz"
        ids = []
        if result_path is None:
            this_intermediates = path.join("intermediates", gene)
            if debug and not path.exists(this_intermediates):
                mkdir(this_intermediates)
            aln_file = path.join(self.aln_path, gene + ".fa" if "raw" in self.aln_path else gene + ".aln.fa")
            if not path.exists(aln_file):
                aln_file += ".gz"

            with TemporaryDirectory(dir=temp_dir) as parent_tmpdir, TemporaryDirectory(
                dir=parent_tmpdir,
            ) as raw_files_tmp, TemporaryDirectory(dir=parent_tmpdir) as aligned_files_tmp:
                printv(
                    f"Cleaning AA file. Elapsed time: {keeper.differential():.2f}",
                    self.verbose,
                    3,
                )  # Debug

                # Grab sequences, reinsertions, trimmed header to full header dict and targets
                (
                    seq_count,
                    data,
                    targets,
                    reinsertions,
                    trimmed_header_to_full,
                ) = process_genefile(gene_file)


                # If only one sequence is present we can just output the singleton
                if seq_count == 1:
                    printv(
                        f"Outputting singleton alignment. Elapsed time: {keeper.differential():.2f}",
                        self.verbose,
                        3,
                    )  # Debug
                    aligned_file = path.join(aligned_files_tmp, f"{gene}_cluster_1_0")
                    sequences = list(data.items())
                    writeFasta(aligned_file, sequences)
                    if debug:
                        writeFasta(path.join(this_intermediates, aligned_file), sequences)
                        unaligned_path = path.join(
                            this_intermediates, "unaligned_cluster_singleton"
                        )
                        writeFasta(unaligned_path, sequences)
                    aligned_ingredients.append((aligned_file, len(sequences), 0))
                # Otherwise if align method is frags
                elif self.align_method in {"frags", "famsa"}:
                    aligned_file = path.join(aligned_files_tmp, f"{gene}_sequences")

                    sequences = list(data.items())

                    if debug:
                        writeFasta(
                            path.join(this_intermediates, f"{gene}_sequences"),
                            [(trimmed_header_to_full[header], seq) for header, seq in sequences],
                        )

                    # Write the aligned ingredients to a temp file and set the aligned ingredients
                    # to equal just this file
                    writeFasta(aligned_file, sequences)

                    aligned_ingredients = [(aligned_file, len(sequences), 0)]
                # Else any other method is selected
                else:
                    printv(
                        f"Generating Cluster. Elapsed time: {keeper.differential():.2f}",
                        self.verbose,
                        3,
                    )  # Debug

                    # Seperate into clusters if more than 5 sequences are present
                    if len(data) < 5:
                        cluster_children = [[i] for i in data]
                    else:
                        cluster_children = generate_clusters(data, self.second_run)
                    clusters = seperate_into_clusters(cluster_children, data)

                    if debug:
                        for i, cluster in enumerate(clusters):
                            unaligned_path = path.join(
                                this_intermediates, f"unaligned_cluster_{i}"
                            )
                            test_output = [(trimmed_header_to_full[header], data[header]) for header in cluster]
                            writeFasta(unaligned_path, test_output)

                    printv(
                        f"Found {seq_count} sequences over {len(clusters)} clusters. Elapsed time: {keeper.differential():.2f}",
                        self.verbose,
                        3,
                    )
                    printv(
                        f"Aligning Clusters. Elapsed time: {keeper.differential():.2f}",
                        self.verbose,
                        3,
                    )

                    # Align each cluster
                    for cluster_i, cluster in enumerate(clusters):
                        cluster_seqs = [(header, data[header]) for header in cluster]

                        printv(
                            f"Aligning cluster {cluster_i}. Elapsed time: {keeper.differential():.2f}",
                            self.verbose,
                            3,
                        )  # Debug

                        aligned_ingredients.append(
                            align_cluster(
                                cluster_seqs,
                                cluster_i,
                                gene,
                                raw_files_tmp,
                                aligned_files_tmp,
                                debug,
                                this_intermediates,
                                trimmed_header_to_full,
                                self.aligner_threads,
                            )
                        )

    
                if aligned_ingredients:
                    # Merge subalignments in order by seq count
                    aligned_ingredients.sort(key=lambda x: x[1])
                    printv(
                        f"Merging Alignments. Elapsed time: {keeper.differential():.2f}",
                        self.verbose,
                        3,
                    )  # Debug

                    # Grab target reference sequences
                    top_aln_path = path.join(self.top_folder, gene + ".aln.fa")
                    realign_rec = self.second_run or not path.exists(top_aln_path)

                    tmp_aln = NamedTemporaryFile(dir=parent_tmpdir, mode="w+", prefix="References_")

                    if realign_rec:
                        generate_tmp_aln(
                            aln_file,
                            targets,
                            tmp_aln,
                            parent_tmpdir,
                            debug,
                            this_intermediates,
                            self.align_method,
                            self.second_run,
                            self.aligner_threads,
                            gene,
                        )
                    else:
                        references = list(parseFasta(top_aln_path, has_interleave=True))
                        writeFasta(tmp_aln.name, references)
                        tmp_aln.flush()
                        
                    for i, (file, seq_count, cluster_i) in enumerate(aligned_ingredients):
                        printv(
                            f"Creating reference subalignment {i+1} of {len(aligned_ingredients)}.",
                            self.verbose,
                            3,
                        )
                        # If frags we want to save the final_sequences from the aligned result
                        final_sequences = create_subalignment(
                            self.align_method,
                            parent_tmpdir,
                            file,
                            tmp_aln.name, #if realign_rec else top_aln_path,
                            cluster_i,
                            seq_count,
                            debug,
                            this_intermediates,
                            self.aligner_threads,
                        )

                    # Otherwise we want to do insertion logic
                    if self.align_method not in {"frags", "famsa"}:
                        candidates = set(trimmed_header_to_full.keys())
                        # Grab insertions in each subalignment
                        alignment_insertion_coords, subalignments, refs = get_insertions(
                            parent_tmpdir, targets, tmp_aln.name, candidates
                        )

                        # Insert into refs
                        final_refs = insert_refs(refs, alignment_insertion_coords)

                        # Insert into each subalignment
                        sequences = insert_sequences(
                            subalignments, alignment_insertion_coords
                        )

                        # Consolidate output
                        final_sequences = final_refs + sequences
                    # if realign_rec:
                    del tmp_aln

            # Reinsert and sort by start position
            to_write = []
            references = []
            inserted = 0
            for header, sequence in final_sequences:
                if not header in trimmed_header_to_full:
                    if header.endswith('.'):
                        references.append((header, sequence))
                        continue
                
                    if header.split(" ")[0] not in targets:
                        continue
                    
                    header = targets[header.split(" ")[0]]
                    references.append((header, sequence))
                    continue
                else:
                    header = trimmed_header_to_full[header]

                if header in reinsertions:
                    for insertion_header in reinsertions[header]:
                        inserted += 1
                        to_write.append((insertion_header, sequence))
                to_write.append((header, sequence))

            if not self.second_run and self.is_genome:
                reordered = []
                group = defaultdict(list)
                for header, seq in to_write:
                    group[int(header.split("|")[3].split("&&")[0].split("_")[1])].append((header, seq))
                    
                for key in sorted(group.keys()):
                    seqs = group[key]
                    
                    if len(seqs) == 1:
                        reordered.append(seqs[0])
                    else:
                        strand = int(seqs[0][0].split("|")[4])
                        if strand < 0:
                            seqs.reverse()
                        
                        reordered.extend(seqs)
                    
                to_write = reordered
            else:
                to_write.sort(key=lambda x: find_index_pair(x[1], "-")[0])
            writeFasta(result_file, references + to_write, compress=self.compress)
            result_path = result_file
            if self.compress:
                result_path += ".gz"
            
            if not self.second_run and (debug or self.aa_pass_path is not None):
                for i, (header, seq) in enumerate(to_write):
                    if i == 0:
                        max_gap_size = round(len(seq) * 3)
                    frame = int(header.split("|")[4])
                    start, end = find_index_pair(seq, "-")
                    ids.append(quick_rec(header, frame, seq, start, end))
                    
                reference_cluster_data = set()
                ref_lengths = []
                for _, seq in references:
                    start, end = find_index_pair(seq, "-")
                    ref_lengths.append(len(seq) - seq.count("-"))
                    for i, let in enumerate(seq[start:end], start):
                        if let != "-":
                            reference_cluster_data.add(i)
        elif not self.second_run and (debug or self.aa_pass_path is not None):
            ref_lengths = []
            reference_cluster_data = set()
            for i, (header, seq) in enumerate(parseFasta(result_path)):
                if i == 0:
                    max_gap_size = round(len(seq) * 0.3)
                start, end = find_index_pair(seq, "-")
                if header.endswith("."):
                    ref_lengths.append(len(seq) - seq.count("-"))
                    for i, let in enumerate(seq[start:end], start):
                        if let != "-":
                            reference_cluster_data.add(i)
                    continue
                frame = int(header.split("|")[4])
                ids.append(quick_rec(header, frame, seq, start, end))
            
                    
        has_passing_cluster = False
        cluster_string = ""
        map_kicks = set()
        if ids:
            median_ref_length = median(ref_lengths)
            if not self.map_mode:
                clusters, _ = cluster_ids(ids, self.cluster_max_distance, max_gap_size, reference_cluster_data, median_ref_length)
                if clusters:
                    cluster_string = ", ".join([f"{cluster[1][0]}-{cluster[1][1]} {(cluster[2]*100):.2f}%" for cluster in clusters])    
                    for cluster in clusters:
                        if cluster[2] > self.coverage_pass:   
                            has_passing_cluster = True
                            break
            else:
                for rec in ids:
                    rec_coverage = (max(rec.seq_data_coords) - min(rec.seq_data_coords)) / median_ref_length
                    if rec_coverage < self.map_coverage:
                        map_kicks.add(rec.header)
                    else:
                        has_passing_cluster = True
        printv(f"Done. Took {keeper.differential():.2f}", self.verbose, 3)  # Debug

        nt_path = result_path.replace(".aa.", ".nt.").replace("/align/", "/nt/")
        nt_out = path.join(self.nt_path, path.basename(nt_path))
        align_nt(result_path, nt_path, nt_out, self.table, self.verbose, self.compress)

        if not path.exists(nt_out):
            if ".gz" in nt_out:
                nt_out = nt_out.replace(".gz", "")
            else:
                nt_out = nt_out + ".gz"
        
        isolate_result = None
        if self.aa_pass_path is not None: # If one path is not None then all should not be None
            aa_seqs = []
            aa_isolate = []
            for header, seq in parseFasta(result_path):
                if header.endswith("."):
                    aa_seqs.append((header, seq))
                    aa_isolate.append((header, seq))
                    continue
                if header in map_kicks:
                    aa_isolate.append((header, seq))
                    continue
                if header.split("|")[3].replace("NODE_", "") in self.parent_length_kick:
                    continue
                elif header.split("|")[3].replace("NODE_", "") in self.mito_kick:
                    continue
                
                if header.split("|")[3].replace("NODE_", "") in self.flag_scaffold:
                    aa_isolate.append((header, seq))
                    continue

                aa_seqs.append((header, seq))
            
            nt_seqs = []
            nt_isolate = []
            for header, seq in parseFasta(nt_out):
                if header.endswith("."):
                    nt_seqs.append((header, seq))
                    nt_isolate.append((header, seq))
                    continue
                if header in map_kicks:
                    nt_isolate.append((header, seq))
                    continue
                if header.split("|")[3].replace("NODE_", "") in self.parent_length_kick:
                    continue
                elif header.split("|")[3].replace("NODE_", "") in self.mito_kick:
                    continue
                
                if header.split("|")[3].replace("NODE_", "") in self.flag_scaffold:
                    nt_isolate.append((header, seq))
                    continue
                    
                nt_seqs.append((header, seq))
            if nt_seqs:
                if has_passing_cluster:
                    writeFasta(path.join(self.aa_pass_path, path.basename(result_path)), aa_seqs, self.compress)
                    writeFasta(path.join(self.nt_pass_path, path.basename(nt_out)), nt_seqs, self.compress)
                else:
                    writeFasta(path.join(self.aa_fail_path, path.basename(result_path)), aa_seqs, self.compress)
                    writeFasta(path.join(self.nt_fail_path, path.basename(nt_out)), nt_seqs, self.compress)
            if nt_isolate:
                isolate_result = gene, nt_isolate[0][0].split("|")[2]
                writeFasta(path.join(self.isolate_aa_path, path.basename(result_path)), aa_isolate, self.compress)
                writeFasta(path.join(self.isolate_nt_path, path.basename(nt_out)), nt_isolate, self.compress)
            

        if not self.is_genome:
            return
        return (gene, f"{gene},{len(ids)},{len(clusters)},{cluster_string}", isolate_result)


def do_folder(folder, args):
    
    #exonfinder folders
    COVERAGE = "coverage"
    AA_PASS_FOLDER = "coverage/pass/aa"
    NT_PSA_FOLDER = "coverage/pass/nt"
    AA_FAIL_FOLDER = "coverage/fail/aa"
    NT_FAIL_FOLDER = "coverage/fail/nt"
    AA_ISOLATE_FOLDER = "coverage/isolate/aa"
    NT_ISOLATE_FOLDER = "coverage/isolate/nt"
    
    
    ISOLATE_LOG = path.join(path.dirname(folder), "isolate.csv")
    
    NT_ALIGN_FOLDER = "nt_aligned"
    ALIGN_FOLDER = "align"
    AA_FOLDER = "aa"

    printv(f"Processing: {path.basename(folder)}", args.verbose, 0)
    time_keeper = TimeKeeper(KeeperMode.DIRECT)
    align_path = path.join(folder, ALIGN_FOLDER)
    nt_aligned_path = path.join(folder, NT_ALIGN_FOLDER)
    aa_path = path.join(folder, AA_FOLDER)
    if not path.exists(aa_path):
        printv(f"ERROR: Can't find aa ({aa_path}) folder. Abort", args.verbose, 0)
        printv("Please make sure Reporter finished succesfully", args.verbose, 0)
        return False
    # Always remove as its quick to generate
    rmtree(nt_aligned_path, ignore_errors=True)
    
    if args.overwrite:
        rmtree(align_path, ignore_errors=True)
    if not path.exists(align_path):
        mkdir(align_path)
    if not path.exists(nt_aligned_path):
        mkdir(nt_aligned_path)
        
    genes = [
        (gene, stat(path.join(aa_path, gene)).st_size)
        for gene in listdir(aa_path)
        if gene.split(".")[-1] in ["fa", "gz", "fq", "fastq", "fasta"]
    ]
    genes.sort(key=lambda x: x[1], reverse=True)
    orthoset_path = path.join(args.orthoset_input, args.orthoset)
    aln_path = get_aln_path(orthoset_path)
    if not path.exists(orthoset_path):
        printv("ERROR: Orthoset path not found.", args.verbose, 0)
        return False
    if not path.exists(aln_path):
        printv("ERROR: Aln folder not found.", args.verbose, 0)
        return False

    top_folder = path.join(folder, "top")

    intermediates = "intermediates"
    if not path.exists(intermediates) and args.debug:
        mkdir(intermediates)

    func_args = []
    printv(
        f"Aligning AA Files. Elapsed time: {time_keeper.differential():.2f}s",
        args.verbose,
    )

    rocks_db_path = path.join(folder, "rocksdb", "sequences", "nt")
    is_genome = False
    if args.second_run:
        pass
    elif not path.exists(rocks_db_path):
        printv(f"WARNING: Can't find rocksdb folder in {folder}. Unable to determine if datsets is genomic", args.verbose, 0)
    else:
        rocksdb_db = RocksDB(str(rocks_db_path))
        is_genome = rocksdb_db.get("get:isgenome")
        is_genome = is_genome == "True"
        del rocksdb_db
        
    length_blacklist = set()
    mitochondria_blacklist = set()
    flag_scaffold = set()
    aa_pass_path = path.join(folder, AA_PASS_FOLDER)
    nt_pass_path = path.join(folder, NT_PSA_FOLDER)
    aa_fail_path = path.join(folder, AA_FAIL_FOLDER)
    nt_fail_path = path.join(folder, NT_FAIL_FOLDER)
    isolate_aa_path = path.join(folder, AA_ISOLATE_FOLDER)
    isolate_nt_path = path.join(folder, NT_ISOLATE_FOLDER)
    
    rmtree(path.join(folder, COVERAGE), ignore_errors=True)
    
    if args.purge:
        makedirs(aa_pass_path)
        makedirs(nt_pass_path)
        makedirs(aa_fail_path)
        makedirs(nt_fail_path)
        makedirs(isolate_aa_path)
        makedirs(isolate_nt_path)
        coordsgff = path.join(folder, "coords", args.orthoset+"_coords.gff")
        with open(coordsgff) as f:
            for line in f:
                if line.startswith("#"):
                    if "sequence-region" in line:
                        current_parent_length = int(line.split("\t")[-1]) - 1
                    continue
                line = line.strip().split("\t")
                letters = 0
                for letter in line[0]:
                    if letter.isalpha():
                        letters += 1
                        if letters > 2:
                            break
                    else:
                        break
                if current_parent_length < 200000:
                    flag_scaffold.add(line[8].split("Name=")[1].split(";")[0])
                elif current_parent_length >= 200000 and current_parent_length < 1000000:
                    flag_scaffold.add(line[8].split("Name=")[1].split(";")[0])
                        
                if "Mitochondrial" in line[8]:
                    mitochondria_blacklist.add(line[8].split("Name=")[1].split(";")[0])
    else:
        aa_pass_path = None
        nt_pass_path = None
        aa_fail_path = None
        nt_fail_path = None
        isolate_aa_path = None
        isolate_nt_path = None
        
    available_processes = args.processes
    aligner_threads = args.aligner_threads
    if aligner_threads > 1:
        triggering_processes = available_processes // aligner_threads
        if triggering_processes < 1:
            printv("WARNING: Aligner threads are set higher than available processes. Setting aligner threads to 1.", args.verbose, 0)
        processes = max(1, available_processes // aligner_threads)
        printv(f"Aligning using {aligner_threads} threads in {processes} processes (Total: {processes*aligner_threads})", args.verbose, 0)
    else:
        processes = available_processes
    aligner = Aligner(
        args.verbose,
        args.compress,
        aligner_threads,
        aln_path,
        args.debug,
        args.align_method.lower(),
        args.second_run,
        top_folder,
        args.cluster_max_distance,
        is_genome,
        nt_aligned_path,
        args.table,
        aa_pass_path,
        nt_pass_path,
        aa_fail_path,
        nt_fail_path,
        isolate_aa_path,
        isolate_nt_path,
        args.gene_finding_mode,
        length_blacklist,
        mitochondria_blacklist,
        flag_scaffold,
        args.gene_finding_mode in {"map", "mapmulti"},
        args.map_coverage,
        args.required_coverage_percent,
    )
        
    if processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()
        
        for file, _ in genes:
            gene = file.split(".")[0]
            gene_file = path.join(aa_path, file)
            compress_result_file = path.join(align_path, file)
            result_file = compress_result_file.rstrip(".gz")
            jobs_queue.put((gene_file, result_file, gene,))
            
        for _ in range(processes + 1):
            jobs_queue.put(None)
        
        aligner.jobs_queue = jobs_queue
        aligner.results_queue = results_queue
        
        process_indices = list(range(processes))
        with Pool(processes) as pool:
            pool.map(aligner.align_jobs, process_indices)
        
        cluster_logs = list(iter_queue(results_queue))
    else:
        cluster_logs = []
        for file, _ in genes:
            gene = file.split(".")[0]
            gene_file = path.join(aa_path, file)
            compress_result_file = path.join(align_path, file)
            result_file = compress_result_file.rstrip(".gz")
            cluster_logs.append(aligner.align(gene_file, result_file, gene))

    
    if any(cluster_logs):
        cluster_logs.sort(key=lambda x: x[0])
        
        isolate_genes = [x[2] for x in cluster_logs if x[2]]

        if args.debug:
            cluster_logs = [x[1] for x in cluster_logs]
                
            with open(path.join(folder, "align_clusters.csv"), "w") as f:
                f.write("Gene,Seq count,Cluster count,Cluster ranges\n")
                f.write("\n".join(cluster_logs))
            
        if isolate_genes:
            if not path.exists(ISOLATE_LOG):
                with open(ISOLATE_LOG, "w") as f:
                    f.write("Gene,Taxa\n")
                    for gene, taxa in isolate_genes:
                        f.write(f"{gene},{taxa}\n")
            else:
                with open(ISOLATE_LOG, "a") as f:
                    for gene, taxa in isolate_genes:
                        f.write(f"{gene},{taxa}\n")

    printv(f"Done! Took {time_keeper.differential():.2f}s overall", args.verbose, 0)
    return True


def main(args):
    if not all(path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exists.", args.verbose, 0)
        return False
    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    if path.exists("intermediates"):
        rmtree("intermediates")
    if args.debug:
        mkdir("intermediates")
    
    if args.INPUT:
        isolate_log = path.join(path.dirname(args.INPUT[0]), "isolate.csv")
        if path.exists(isolate_log):
            remove(isolate_log)
    for folder in args.INPUT:
        success = do_folder(folder, args)
        if not success:
            return False

    if len(args.INPUT) > 1 or not args.verbose:
        printv(f"Took {time_keeper.differential():.2f}s overall.", args.verbose, 0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre align"
    raise Exception(msg)