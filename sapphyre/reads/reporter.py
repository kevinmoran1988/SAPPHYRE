from argparse import Namespace
from collections import Counter, defaultdict
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import makedirs, path
from shutil import rmtree
from msgspec import json
from wrap_rocks import RocksDB
from xxhash import xxh3_64
from .. import rocky
from ..utils.hmmsearch_utils import HmmHit
from ..utils.diamond_utils import ReporterHit
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import iter_queue, printv
from ..utils.parsers import write_fasta
from ..utils.reporter_utils import *
from ..utils.common import hits_db_path, run_root, sequences_db_path
from ..utils.checkpoint import clear_seal, seal_flat

# Extend hit with new functions
class Hit(HmmHit):  # , frozen=True):
    header: str = None
    coords: list[tuple[int, int]] = None
    base_header: str = None
    aa_sequence: str = None


class MapHit(ReporterHit):
    header: str = None
    base_header: str = None
    aa_sequence: str = None


def get_hmmresults(
    rocks_hits_db: RocksDB,
    list_of_wanted_genes: list,
    blacklist: set,
    verbose,
    is_map_or_mapreads,
) -> dict[str, list[Hit]]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
        list_of_wanted_genes (set): Set of genes to filter by
        blacklist (set): Set of genes to exclude
        verbose (int): Verbosity level
        is_map_or_mapreads (bool): Whether the hits are from map or mapreads mode
    Returns:
        dict[str, list[Hit]]: Dictionary of gene to corresponding hits
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        printv("ERROR: No genes found in hits database", verbose, 0)
        printv("Please make sure Hmmsearch completed successfully", verbose, 0)
        return None
    genes_to_process = present_genes.split(",")

    if list_of_wanted_genes:
        genes_to_process = [
            gene for gene in genes_to_process if gene in list_of_wanted_genes
        ]
    if blacklist:
        genes_to_process = [gene for gene in genes_to_process if gene not in blacklist]

    gene_based_results = []
    for gene in genes_to_process:
        if is_map_or_mapreads:
            gene_result = rocks_hits_db.get_bytes(f"gethits:{gene}")
        else:
            gene_result = rocks_hits_db.get_bytes(f"gethmmhits:{gene}")
        if not gene_result:
            printv(
                f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue",
                0,
            )
            continue
        gene_based_results.append((gene, gene_result))

    return gene_based_results


def tag(
    sequences: list[tuple[str, str]],
    prepare_dupes: dict[str, dict[str, int]],
    reporter_dupes: dict[str, list[str]],
) -> list[tuple[str, str]]:
    """Tags the output with the prepare dupes and the dupes.

    Args:
    ----
        sequences (list): List of sequences
        prepare_dupes (dict): Prepare dupes
        dupes (dict): Dupes
    Returns:
        list: Tagged output
    """
    output = []
    for header, sequence in sequences:
        this_node = header.split("|")[3]
        nodes = list(map(lambda x: int(x.split("_")[0]), this_node.split("&&")))
        dupes = (
            1
            + sum(prepare_dupes.get(node, 0) for node in nodes)
            + sum(
                prepare_dupes.get(child, 1)
                for child in reporter_dupes.get(this_node, [])
            )
        )
        header = f"{header}|{dupes}"
        output.append((header, sequence))

    return output


def do_dupe_check(hits, header_template, taxa_id, mapmodes):
    """Run dupe check.

    Args:
    ----
        hits (Any): Collection of hits to process.
        header_template (Any): Value for header template.
        taxa_id (Any): Value for taxa id.
        mapmodes (Any): Value for mapmodes.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    base_header_template = "{}_{}"
    header_mapped_x_times = Counter()
    base_header_mapped_already = {}
    seq_mapped_already = {}
    exact_hit_mapped_already = set()
    dupes = defaultdict(list)

    for i, hit in enumerate(hits):
        base_header = str(hit.node)
        hit.header = header_template.format(
            hit.gene, hit.query, taxa_id, hit.node, hit.frame
        )
        unique_hit = None
        if not mapmodes:
            # Hash the NT sequence and the AA sequence + base header
            unique_hit = xxh3_64(base_header + hit.aa_sequence).hexdigest()
            nt_seq_hash = xxh3_64(hit.seq).hexdigest()
            # Filter and save NT dupes
            if nt_seq_hash in seq_mapped_already:
                mapped_to = seq_mapped_already[nt_seq_hash]
                dupes.setdefault(mapped_to, []).append(base_header)
                hits[i] = None
                continue
            seq_mapped_already[nt_seq_hash] = base_header

        # If the sequence is unique
        if mapmodes or unique_hit not in exact_hit_mapped_already:
            # Remove subsequence dupes from same read
            if base_header in base_header_mapped_already:
                (
                    already_mapped_index,
                    already_mapped_hit,
                ) = base_header_mapped_already[base_header]

                if not mapmodes:
                    already_mapped_sequence = already_mapped_hit.aa_sequence
                    if len(hit.aa_sequence) > len(already_mapped_sequence):
                        if already_mapped_sequence in hit.aa_sequence:
                            hits[already_mapped_index] = None
                            base_header_mapped_already[base_header] = (i, hit)
                            exact_hit_mapped_already.add(unique_hit)
                            continue
                    else:
                        if hit.aa_sequence in already_mapped_sequence:
                            hits[i] = None
                            continue

                if base_header in header_mapped_x_times:
                    # Make header unique
                    current_count = header_mapped_x_times[base_header]
                    header_mapped_x_times[base_header] += 1
                    modified_header = base_header_template.format(
                        base_header, current_count
                    )
                    hit.node = modified_header
                    hit.header = header_template.format(
                        hit.gene, hit.query, taxa_id, hit.node, hit.frame
                    )
            else:
                base_header_mapped_already[base_header] = i, hit

            if base_header not in header_mapped_x_times:
                header_mapped_x_times[base_header] = 1
            exact_hit_mapped_already.add(unique_hit)

    return [i for i in hits if i is not None], dupes


class Reporter:
    def __init__(
        self,
        aa_out_path,
        debug_path,
        taxa_id,
        nt_out_path,
        verbose,
        compress,
        minimum_bp,
        debug,
        table,
        gene_finding_mode,
        map_modes,
        list_of_wanted_genes,
        blacklist,
    ):
        """Initialize a Reporter instance.

        Args:
        ----
            aa_out_path (Any): Path to aa out.
            debug_path (Any): Path to debug.
            taxa_id (Any): Value for taxa id.
            nt_out_path (Any): Path to nt out.
            verbose (Any): Verbosity level.
            compress (Any): Whether to gzip-compress output files.
            minimum_bp (Any): Minimum number of non-gap bases/residues required.
            debug (Any): Debug level.
            table (Any): Value for table.
            gene_finding_mode (Any): Value for gene finding mode.
            map_modes (Any): Value for map modes.
            list_of_wanted_genes (Any): Value for list of wanted genes.
            blacklist (Any): Value for blacklist.
        Returns:
        -------
            None: None.
        """
        self.aa_out_path = aa_out_path
        self.debug_path = debug_path
        self.taxa_id = taxa_id
        self.nt_out_path = nt_out_path
        self.verbose = verbose
        self.compress = compress
        self.minimum_bp = minimum_bp
        self.debug = debug
        self.table = table
        self.gene_finding_mode = gene_finding_mode
        self.map_modes = map_modes

        self.list_of_wanted_genes = list_of_wanted_genes
        self.blacklist = blacklist

        self.jobs_queue = None
        self.results_queue = None

    def report_hits_threads(self, index):
        """Report hits threads.

        Args:
        ----
            index (Any): Worker index used for tracking progress.
        Returns:
        -------
            Any: Computed result for report hits threads.
        """
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            gene, list_of_hits, target_taxon, prepare_dupes, top_refs = queue_entry
            self.results_queue.put(
                self.report_hits(
                    gene, list_of_hits, target_taxon, prepare_dupes, top_refs
                )
            )
        return index

    def report_hits(self, gene, list_of_hits, target_taxon, prepare_dupes, top_refs):
        """Report hits.

        Args:
        ----
            gene (Any): Gene identifier.
            list_of_hits (Any): Value for list of hits.
            target_taxon (Any): Value for target taxon.
            prepare_dupes (Any): Value for prepare dupes.
            top_refs (Any): Value for top refs.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        t_gene_start = TimeKeeper(KeeperMode.DIRECT)
        printv(f"Doing output for: {gene}", self.verbose, 2)

        # Unpack the hits
        if self.gene_finding_mode in {"mapreads", "mapmulti"}:
            this_hits = json.decode(list_of_hits, type=list[MapHit])
        else:
            this_hits = json.decode(list_of_hits, type=list[Hit])

        for hit in this_hits:
            hit.seq = hit.seq.upper()

        gene_nodes = [hit.node for hit in this_hits]

        # Get reference sequences
        core_sequences = get_core_sequences(
            gene,
            rocky.get_rock("rocks_orthoset_db"),
            self.verbose,
        )

        this_aa_path = path.join(self.aa_out_path, gene + ".aa.fa")
        header_template = "{}|{}|{}|{}|{}"

        table = self.table

        translate_sequences(this_hits, table)

        this_hits = check_minimum_bp(this_hits, self.minimum_bp)

        this_hits, this_gene_dupes = do_dupe_check(
            this_hits,
            header_template,
            self.taxa_id,
            self.gene_finding_mode in self.map_modes,
        )

        header_to_score = {}
        if self.gene_finding_mode == "map":
            for hit in this_hits:
                header_to_score[hit.node] = max(
                    header_to_score.get(hit.node, 0), hit.score
                )

        if (
            (self.list_of_wanted_genes and gene in self.list_of_wanted_genes)
            or (self.blacklist and gene not in self.blacklist)
            or (not self.list_of_wanted_genes and not self.blacklist)
        ):
            # Trim and save the sequences
            aa_output, nt_output = print_unmerged_sequences(
                this_hits,
            )

            aa_output = tag(aa_output, prepare_dupes, this_gene_dupes)
            nt_output = tag(nt_output, prepare_dupes, this_gene_dupes)

            if aa_output:
                # If valid sequences were found, insert the present references
                aa_core_sequences = print_core_sequences(
                    gene,
                    core_sequences,
                    target_taxon,
                    top_refs,
                )
                # Write the output
                write_fasta(this_aa_path, aa_core_sequences + aa_output, self.compress)

                this_nt_path = path.join(self.nt_out_path, gene + ".nt.fa")
                write_fasta(this_nt_path, nt_output, self.compress)

            printv(
                f"{gene} took {t_gene_start.differential():.2f}s. Had {len(aa_output)} sequences",
                self.verbose,
                2,
            )

        return (
            gene,
            len(this_hits),
            header_to_score,
            gene_nodes,
        )


def get_prepare_dupes(rocks_hits_db: RocksDB) -> dict[str, dict[str, int]]:
    """Return per-gene prepare dupe counts from the per-orthoset hits DB.

    Args:
    ----
        rocks_hits_db (RocksDB): per-orthoset hits database.
    Returns:
    -------
        dict[str, dict[str, int]]: Computed result for get prepare dupes.
    """
    prepare_dupe_counts = json.decode(
        rocks_hits_db.get("getall:gene_dupes"), type=dict[str, dict[int, int]]
    )
    return prepare_dupe_counts


def main(args: Namespace):
    """Main function for processing a given taxa.

    Args:
    ----
        path (str): Path to the taxa directory
        taxa_id (str): Taxa ID
        args (Namespace): Reporter arguments
    Returns:
        bool: True if the taxa was processed successfully, False otherwise
    """
    taxa_path = args.INPUT
    taxa_id = clean_taxa(path.basename(taxa_path))
    orthoset_root = run_root(taxa_path, args.orthoset)
    # rocks_nt_db is read-only here (created in prepare, only .get() in this
    # module). Mirrors genomic/reporter.py and drops the exclusive lock so
    # parallel jobs against the same taxa don't block on it.
    rocky.create_pointer(
        "rocks_nt_db",
        sequences_db_path(taxa_path),
        read_only=True,
    )

    rocky.create_pointer(
        "rocks_hits_db",
        hits_db_path(taxa_path, args.orthoset),
    )

    printv(f"Processing: {taxa_id}", args.verbose, 0)
    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    num_threads = args.processes

    map_modes = {"map", "mapmulti"}

    # Grab gene list file if present
    if args.whitelist:
        with open(args.whitelist) as fp:
            list_of_wanted_genes = set(fp.read().split("\n"))
    else:
        list_of_wanted_genes = set()

    if args.blacklist:
        with open(args.blacklist) as fp:
            blacklist = set(fp.read().split("\n"))
    else:
        blacklist = set()

    reporter_root = path.join(orthoset_root, "reporter")
    aa_out_path = path.join(reporter_root, "aa")
    nt_out_path = path.join(reporter_root, "nt")

    clear_seal(reporter_root)

    if not args.keep_output:
        if path.exists(aa_out_path):
            rmtree(aa_out_path)
        if path.exists(nt_out_path):
            rmtree(nt_out_path)

    makedirs(aa_out_path, exist_ok=True)
    makedirs(nt_out_path, exist_ok=True)

    printv(
        f"Initialized databases. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Grabbing reciprocal Hmmer hits.",
        args.verbose,
    )

    top_refs = get_toprefs(rocky.get_rock("rocks_hits_db"), args.verbose)

    transcripts_mapped_to = get_hmmresults(
        rocky.get_rock("rocks_hits_db"),
        list_of_wanted_genes,
        blacklist,
        args.verbose,
        args.gene_finding_mode in map_modes or args.gene_finding_mode == "mapreads",
    )

    printv(
        f"Got hits. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Grabbing reference data.",
        args.verbose,
    )

    target_taxon = get_gene_variants(rocky.get_rock("rocks_hits_db"), args.verbose)
    gene_dupes = get_prepare_dupes(rocky.get_rock("rocks_hits_db"))

    debug_path = path.join(orthoset_root, "pairwise_debug")
    if path.exists(debug_path):
        rmtree(debug_path)
    if args.debug:
        makedirs(debug_path, exist_ok=True)

    printv(
        f"Got reference data. Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Writing sequences.",
        args.verbose,
    )

    arguments: list[OutputArgs | None] = []

    reporter = Reporter(
        aa_out_path,
        debug_path,
        taxa_id,
        nt_out_path,
        args.verbose,
        args.compress,
        args.minimum_bp,
        args.debug,
        args.table,
        args.gene_finding_mode,
        map_modes,
        list_of_wanted_genes,
        blacklist,
    )

    manager = None
    if num_threads > 1:
        manager = Manager()
        job_queue = manager.Queue()
        results_queue = manager.Queue()

    for gene, transcript_hits in transcripts_mapped_to:
        if transcript_hits:
            if manager is None:
                arguments.append(
                    (
                        gene,
                        transcript_hits,
                        set(target_taxon.get(gene, [])),
                        gene_dupes.get(gene, {}),
                        top_refs.get(gene, []),
                    ),
                )
            else:
                job_queue.put(
                    (
                        gene,
                        transcript_hits,
                        set(target_taxon.get(gene, [])),
                        gene_dupes.get(gene, {}),
                        top_refs.get(gene, []),
                    ),
                )

    if num_threads > 1:
        reporter.jobs_queue = job_queue
        reporter.results_queue = results_queue

        for _ in range(num_threads + 1):
            job_queue.put(None)

        with Pool(num_threads) as pool:
            pool.map(
                reporter.report_hits_threads, list(range(num_threads)), chunksize=1
            )

        recovered = iter_queue(results_queue)
    else:
        recovered = [reporter.report_hits(*i) for i in arguments]

    printv(
        f"Done! Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Writing coord data.",
        args.verbose,
    )

    final_count = 0
    this_gene_based_scores = {}
    global_out = []

    original_coords = {}
    original_parents = []
    if args.gene_finding_mode in map_modes:
        raw_data = rocky.get_rock("rocks_nt_db").get("getall:original_coords")

        if raw_data:
            original_coords = json.decode(
                raw_data, type=dict[str, tuple[str, int, int, int, int]]
            )

    for gene, amount, scores, nodes in recovered:
        out_data = defaultdict(list)
        if original_coords:
            for node in nodes:
                tup = original_coords.get(str(node), None)
                if tup:
                    parent, chomp_start, chomp_end, input_len, chomp_len = tup
                    original_parents.append(f"{gene},{node},{parent}")
                    out_data[parent].append((node, chomp_start, chomp_end))

            if out_data:
                global_out.append(f"### {gene} ###")
                for og, data in out_data.items():
                    data.sort(key=lambda x: (x[1]))
                    global_out.append(f">{og}\n")
                    for node, start, end in data:
                        global_out.append(f"{node}\t{start}-{end}\n")

        final_count += amount
        this_gene_based_scores[gene] = scores

    if args.debug and global_out:
        with open(path.join(orthoset_root, "coords.txt"), "w") as fp:
            fp.write("\n".join(global_out))
    if args.gene_finding_mode in map_modes:
        with open(path.join(orthoset_root, "original_parents.txt"), "w") as fp:
            fp.write("\n".join(original_parents))

    key = "getall:hmm_gene_scores"
    data = json.encode(this_gene_based_scores)
    rocky.get_rock("rocks_hits_db").put_bytes(key, data)

    rocky.get_rock("rocks_hits_db").flush()
    printv(
        f"Done! Took {time_keeper.differential():.2f}s overall. Found {final_count} sequences.",
        args.verbose,
    )

    rocky.close_pointer("rocks_nt_db")
    rocky.close_pointer("rocks_hits_db")

    seal_flat(path.join(orthoset_root, "hmmsearch"), getattr(args, "archive_checkpoints", True))

    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Reporter"
    raise Exception(
        msg,
    )
