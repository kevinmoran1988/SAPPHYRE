from time import time
from isal import igzip
import traceback
import uuid
import subprocess
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove, system
from multiprocessing import Manager, Pool
from isal import igzip
from wrap_rocks import RocksDB
from msgspec import json
from sapphyre_tools import get_overlap, translate
from ..utils.parsers import write_fasta
from ..utils.common import trim_to_codon
from ..utils.core import printv, get_temp_dir, iter_queue
from ..utils.hmmsearch_utils import *
from ..reads.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode


def _shift_from_parent_frame(parent_frame: int, query_frame: int) -> int:
    """Return frame delta in codons between parent and query frame."""
    if (parent_frame < 0) != (query_frame < 0):
        return 0
    return (abs(query_frame) - abs(parent_frame)) % 3


def _get_query_sequence(query, parents, children, cache):
    """Resolve a query NT sequence lazily from parent/child metadata."""
    if query in cache:
        return cache[query]

    hit = parents.get(query)
    if hit is None:
        hit = children.get(query)
    if hit is None:
        return None

    parent_seq = hit.seq
    if isinstance(parent_seq, bytes):
        parent_seq = parent_seq.decode()

    query_frame = int(query.split("|")[1])
    shift_by = _shift_from_parent_frame(hit.frame, query_frame)
    if shift_by:
        parent_seq = parent_seq[shift_by:]

    cache[query] = parent_seq
    return parent_seq


def shift(frame, by):
    """Shift positions.

    Args:
    ----
        frame (Any): Value for frame.
        by (Any): Value for by.
    Returns:
    -------
        Any: Computed result for shift.
    """
    coeff = 1
    if frame <= 0:
        coeff = -1

    frame = abs(frame) + by

    if frame > 3:
        frame = frame - 3
    if frame < 1:
        frame = frame + 3

    return frame * coeff


def get_overlap_amount(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Get the overlap between two ranges.

    Args:
    ----
        a_start (int): The starting position of range A.
        a_end (int): The ending position of range A.
        b_start (int): The starting position of range B.
        b_end (int): The ending position of range B.

    Returns:
    -------
        int: The amount of overlap between the two ranges.
    """
    overlap_coords = get_overlap(
        a_start,
        a_end,
        b_start,
        b_end,
        1,
    )
    if overlap_coords is None:
        return 0

    return overlap_coords[1] - overlap_coords[0]


def internal_filter_gene(
    this_gene_hits, debug, min_overlap_internal=0.9, score_diff_internal=1.5
):
    """Remove lower-scoring overlapping hits from different nodes.

    Args:
    ----
        this_gene_hits (Any): Value for this gene hits.
        debug (Any): Debug level.
        min_overlap_internal (Any): Value for min overlap internal.
        score_diff_internal (Any): Value for score diff internal.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    this_gene_hits.sort(key=lambda hit: hit[0].score, reverse=True)
    filtered_sequences_log = []

    internal_log_template = (
        "{},{},{},{},{},{},Internal Overlapped with Highest Score,{},{},{},{},{},{}"
    )

    for i, (hit_a, start_a, end_a) in enumerate(this_gene_hits):
        if not hit_a:
            continue
        for j in range(len(this_gene_hits) - 1, i, -1):
            hit_b, start_b, end_b = this_gene_hits[j]
            if hit_b:
                if hit_a.node != hit_b.node:
                    if (
                        (hit_a.score / hit_b.score) if hit_b.score != 0 else 0
                    ) < score_diff_internal:
                        break

                    amount_of_overlap = get_overlap_amount(
                        start_a, end_a, start_b, end_b
                    )
                    distance = (end_b - start_b) + 1  # Inclusive
                    percentage_of_overlap = amount_of_overlap / distance

                    if percentage_of_overlap >= min_overlap_internal:
                        this_gene_hits[j] = None, None, None
                        if debug:
                            filtered_sequences_log.append(
                                internal_log_template.format(
                                    hit_b.gene,
                                    hit_b.node,
                                    hit_b.frame,
                                    hit_b.score,
                                    start_b,
                                    end_b,
                                    hit_a.gene,
                                    hit_a.node,
                                    hit_a.frame,
                                    hit_a.score,
                                    start_a,
                                    end_a,
                                )
                            )

    return [i[0] for i in this_gene_hits if i[0] is not None], filtered_sequences_log


def shift_targets(
    query_template,
    diamond_hits,
    hits_have_frames_already,
    queries_for_search,
    parents,
    children,
):
    """Shift targets.

    Args:
    ----
        query_template (Any): Value for query template.
        diamond_hits (Any): Value for diamond hits.
        hits_have_frames_already (Any): Value for hits have frames already.
        queries_for_search (Any): Ordered query ids to include in HMM input.
        parents (Any): Mapping of query IDs to parent hit objects.
        children (Any): Mapping of synthetic shifted-query IDs to parent hit objects.
    Returns:
    -------
        None: None.
    """
    for hit in diamond_hits:
        raw_sequence = hit.seq
        frame = hit.frame
        query = query_template.format(hit.node, frame)
        queries_for_search.append(query)
        parents[query] = hit

        for shift_by in [1, 2]:
            shifted = shift(frame, shift_by)
            if not shifted in hits_have_frames_already[hit.node]:
                new_query = query_template.format(hit.node, shifted)
                queries_for_search.append(new_query)
                hits_have_frames_already[hit.node].add(shifted)
                children[new_query] = hit


def get_results(hmm_output):
    """Parse hmmsearch output and group hits by query.

    Args:
    ----
        hmm_output (Any): Path to an hmmsearch domtblout file.
    Returns:
    -------
        Any: Computed result for get results.
    """
    data = defaultdict(list)

    is_gz = True
    file_content = None
    if path.exists(hmm_output + ".gz"):
        with igzip.open(hmm_output + ".gz", "rt") as f:
            file_content = f.readlines()
    else:
        if path.exists(hmm_output):
            with open(hmm_output, "r") as f:
                file_content = f.readlines()
            is_gz = False

    if not file_content:
        return None, None

    # Replace with gunzip
    if not is_gz:
        remove(hmm_output)
        with igzip.open(hmm_output + ".gz", "wt") as f:
            f.writelines(file_content)

    for line in file_content:
        if line.startswith("#"):
            continue

        line = line.split()

        query = line[0]

        hmm_start = int(line[15]) - 1
        hmm_end = int(line[16])

        start = int(line[17]) - 1
        end = int(line[18])
        score = float(line[13])

        evalue = float(line[6])

        data[query].append((start, end, score, hmm_start, hmm_end, evalue))

    return data.items()


def add_new_result(
    map_full_sequence,
    query,
    results,
    nt_sequences,
    parents,
    children,
    parents_done,
    passed_ids,
    output,
):
    """Add new result.

    Args:
    ----
        map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
        query (Any): Query identifier from HMM output.
        results (Any): Parsed hit rows for a single query.
        nt_sequences (Any): Callable returning NT sequence by query id.
        parents (Any): Mapping of query IDs to parent hit objects.
        children (Any): Mapping of synthetic shifted-query IDs to parent hit objects.
        parents_done (Any): Set tracking parent/frame pairs already emitted.
        passed_ids (Any): Set of node IDs that produced at least one passing hit.
        output (Any): Output collection populated by this function.
    Returns:
    -------
        None: None.
    """
    node, frame = query.split("|")
    if query in parents or query in children:
        if query in parents:
            hit = parents[query]
            if f"{hit.node}|{hit.frame}" in parents_done:
                return

            frame = hit.frame
        else:
            hit = children[query]
            frame = int(query.split("|")[1])
        query_sequence = nt_sequences(query)
        if query_sequence is None:
            return
        for result in results:
            start, end, score, hmm_start, hmm_end, evalue = result
            start = start * 3
            end = end * 3

            if map_full_sequence:
                sequence = query_sequence
                if len(sequence) % 3 != 0:
                    sequence += "N" * (3 - len(sequence) % 3)
                start = 0
            else:
                sequence = query_sequence[start:end]

            new_qstart = hit.qstart + start
            passed_ids.add(hit.node)
            parents_done.add(f"{hit.node}|{frame}")
            new_hit = HmmHit(
                node=hit.node,
                score=score,
                frame=frame,
                evalue=evalue,
                qstart=new_qstart,
                qend=new_qstart + len(sequence),
                hmm_start=hmm_start,
                hmm_end=hmm_end,
                gene=hit.gene,
                query=hit.query,
                uid=uuid.uuid4().hex,
                seq=sequence,
            )
            output.append(new_hit)


def _iter_translated_queries(query_ids, nt_sequences, table):
    """Yield translated query sequences for hmmsearch input."""
    for query in query_ids:
        nt_sequence = nt_sequences(query)
        if nt_sequence is None:
            continue
        trimmed = trim_to_codon(nt_sequence)
        if not trimmed:
            continue
        yield (query, translate(trimmed, table))


class Hmmsearch:
    def __init__(
        self,
        map_full_sequence,
        hmm_output_folder,
        aln_ref_location,
        overwrite,
        debug,
        verbose,
        evalue_threshold,
        edge_margin,
        force,
        table,
    ):
        """Initialize a Hmmsearch instance.

        Args:
        ----
            map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
            hmm_output_folder (Any): Directory containing hmm output.
            aln_ref_location (Any): Value for aln ref location.
            overwrite (Any): Whether to overwrite existing outputs.
            debug (Any): Debug level.
            verbose (Any): Verbosity level.
            evalue_threshold (Any): Threshold used for evalue threshold.
            edge_margin (Any): Value for edge margin.
            force (Any): Whether to force rerun even when cached output exists.
        Returns:
        -------
            None: None.
        """
        self.map_full_sequence = map_full_sequence
        self.hmm_output_folder = hmm_output_folder
        self.aln_ref_location = aln_ref_location
        self.overwrite = overwrite
        self.debug = debug
        self.verbose = verbose
        self.evalue_threshold = evalue_threshold
        self.edge_margin = edge_margin
        self.force = force
        self.table = table
        self.job_queue = None
        self.results_queue = None

    def search_jobs(self, index):
        """Consume queued jobs and emit per-gene search results.

        Args:
        ----
            index (Any): Worker index used for tracking progress.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        start = time()
        while True:
            queue_entry = self.job_queue.get()
            if queue_entry is None:
                break
            gene, raw_hits = queue_entry

            self.results_queue.put(self.search(gene, raw_hits))
        end = time()
        return index, (end - start)

    def search(self, gene, raw_hits):
        """Run hmmsearch-based rescue for one gene's DIAMOND hits.

        Args:
        ----
            gene (Any): Gene identifier.
            raw_hits (Any): Serialized DIAMOND hit payload for one gene.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
        this_hmm_output = path.join(self.hmm_output_folder, f"{gene}.hmmout")

        hits_have_frames_already = defaultdict(set)
        for hit in diamond_hits:
            hits_have_frames_already[hit.node].add(hit.frame)

        parents = {}

        children = {}
        queries_for_search = []
        query_template = "{}|{}"

        shift_targets(
            query_template,
            diamond_hits,
            hits_have_frames_already,
            queries_for_search,
            parents,
            children,
        )
        del hits_have_frames_already
        nt_sequences_cache = {}
        nt_sequences = lambda query: _get_query_sequence(
            query, parents, children, nt_sequences_cache
        )
        aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa")
        if not path.exists(aln_file):
            aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa.gz")
        output = []
        parents_done = set()
        passed_ids = set()
        hmm_log = []
        hmm_log_template = "{},{},{},{}"
        queries = None
        if (
            self.debug <= 2
            and not self.overwrite
            and (path.exists(this_hmm_output + ".gz") or path.exists(this_hmm_output))
        ):
            queries = get_results(this_hmm_output)

        if queries is None:
            with NamedTemporaryFile(dir=get_temp_dir()) as hmm_temp_file:
                hmmb = ["hmmbuild", hmm_temp_file.name, aln_file]
                result = subprocess.run(
                    hmmb, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
                )
                if result.returncode != 0:
                    print(f"Warning: hmmbuild failed with code {result.returncode} for {gene}")
                # system(f"hmmbuild '{hmm_temp_file.name}' '{aln_file}' > /dev/null")

                if self.debug > 2:
                    this_hmm_in = path.join(self.hmm_output_folder, f"{gene}_input.fa")
                    write_fasta(
                        this_hmm_in,
                        _iter_translated_queries(
                            queries_for_search, nt_sequences, self.table
                        ),
                    )
                    system(
                        f"hmmsearch -o {this_hmm_output} --nobias --domT 20.0 {hmm_temp_file.name} {this_hmm_in} > /dev/null",
                    )
                else:
                    with NamedTemporaryFile(dir=get_temp_dir()) as aligned_files:
                        write_fasta(
                            aligned_files.name,
                            _iter_translated_queries(
                                queries_for_search, nt_sequences, self.table
                            ),
                        )
                        aligned_files.flush()
                        hmms = [
                            "hmmsearch",
                            "--nobias",
                            "--domtblout",
                            this_hmm_output,
                            "--domT",
                            "20.0",
                            hmm_temp_file.name,
                            aligned_files.name,
                        ]
                        result = subprocess.run(hmms, stdout=subprocess.DEVNULL)
                        if result.returncode != 0:
                            print(f"Warning: hmmsearch failed with code {result.returncode} for {gene}")
                        # system(
                        # f"hmmsearch --nobias --domtblout {this_hmm_output} --domT 20.0 {hmm_temp_file.name} {aligned_files.name} > /dev/null",
                        # )

        del queries_for_search
        if self.debug > 2:
            return "", [], [], [], []

        if queries is None:
            queries = get_results(this_hmm_output)

        for query, results in queries:
            add_new_result(
                self.map_full_sequence,
                query,
                results,
                nt_sequences,
                parents,
                children,
                parents_done,
                passed_ids,
                output,
            )
        diamond_kicks = []
        for hit in diamond_hits:
            if not query_template.format(hit.node, hit.frame) in parents_done:
                if self.debug:
                    diamond_kicks.append(
                        hmm_log_template.format(
                            hit.gene,
                            hit.node,
                            hit.frame,
                            f"Kicked. Evalue: {hit.evalue}",
                        )
                    )

        return gene, output, hmm_log, diamond_kicks


def gff_overlap_filter(hits, debug):
    """Filter overlapping neighboring hits from different genes.

    Args:
    ----
        hits (Any): Collection of hits to process.
        debug (Any): Debug level.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    hits.sort(key=lambda hit: hit.node)

    OVERLAP_PERCENT = 0.33

    log = []
    kicked_indices = set()
    kicked_uids = set()
    for i in range(len(hits) - 1):
        if i in kicked_indices:
            continue
        hit_a = hits[i]
        for j in range(i + 1, len(hits)):
            if j in kicked_indices:
                continue
            hit_b = hits[j]

            if hit_a.node == hit_b.node:
                continue

            distance = abs(hit_a.node - hit_b.node)
            if distance > 1:
                break

            if hit_a.gene == hit_b.gene:
                continue

            hit_a_start = hit_a.chomp_start
            hit_a_end = hit_a.chomp_end
            hit_b_start = hit_b.chomp_start
            hit_b_end = hit_b.chomp_end

            amount_of_overlap = get_overlap_amount(
                hit_a_start,
                hit_a_end,
                hit_b_start,
                hit_b_end,
            )
            percentage_of_overlap = amount_of_overlap / min(
                hit_a_end - hit_a_start, hit_b_end - hit_b_start
            )

            if percentage_of_overlap >= OVERLAP_PERCENT:
                kicked_indices.add(j)
                kicked_uids.add(hit_b.uid)
                if debug:
                    log.append(
                        f"{hit_b.gene},{hit_b.node},{hit_b.score},{hit_a_start},{hit_a_end},Kicked By,{hit_a.gene},{hit_a.node},{hit_a.score},{hit_b_start},{hit_b_end}"
                    )
            else:
                break
    return kicked_uids, len(kicked_uids), log


def reads_miniscule_multi_filter(hits, debug, genes_present):
    """Kick weak multi-gene read hits that overlap the master hit.

    Args:
    ----
        hits (Any): Collection of hits to process.
        debug (Any): Debug level.
        genes_present (Any): Value for genes present.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    hits.sort(key=lambda hit: (-hit.score, hit.evalue, hit.gene, hit.qstart))

    MULTI_PERCENTAGE_OF_OVERLAP = 0.3
    MULTI_SCORE_DIFFERENCE = 1.05

    edge_log = []
    log = []
    kicked_indices = set()

    # Assign the highest scoring hit as the 'master'
    master = hits[0]

    # Assign all the lower scoring hits as 'candidates'
    candidates = hits[1:]

    internal_template = "{},{},{},{},{},Kicked due to miniscule score,{},{},{},{},{}"
    internal_template_kick = "{},{},{},{},{},Kicked due to not being in highest scoring gene: {},{},{},{},{},{}"

    for i, candidate in enumerate(candidates, 1):
        # Skip if the candidate has been kicked already or if master and candidate are internal hits:
        if i in kicked_indices or master.gene == candidate.gene:
            continue

        # Get the distance between the master and candidate
        distance = master.qend - master.qstart
        if distance == 0:
            continue

        # Get the amount and percentage overlap between the master and candidate
        amount_of_overlap = get_overlap_amount(
            master.qstart,
            master.qend,
            candidate.qstart,
            candidate.qend,
        )
        percentage_of_overlap = amount_of_overlap / distance

        # If the overlap is greater than 30% and the score difference is greater than 5%
        if percentage_of_overlap >= MULTI_PERCENTAGE_OF_OVERLAP:
            if master.score and candidate.score:
                score_difference = get_score_difference(master.score, candidate.score)
                if score_difference < MULTI_SCORE_DIFFERENCE:
                    # If the score difference is not greater than 10% trigger miniscule score.
                    # Miniscule score means hits map to loosely to multiple genes thus
                    # we can't determine a viable hit on a single gene and must kick all.

                    kicked_hits = [hit for hit in hits if hit]

                    if debug:
                        log = [
                            internal_template.format(
                                hit.gene,
                                hit.node,
                                hit.score,
                                hit.qstart,
                                hit.qend,
                                master.gene,
                                master.node,
                                master.score,
                                master.qstart,
                                master.qend,
                            )
                            for hit in kicked_hits
                        ]

                    return (
                        [hit.uid for hit in kicked_hits],
                        genes_present,
                        len(hits),
                        log,
                        edge_log,
                    )
            else:
                edge_log.append(
                    f"{candidate.gene},{candidate.node},{candidate.frame},{candidate.evalue},{master.gene}"
                )

        # If the score difference is great enough
        # kick the candidate and log the kick.
        if debug:
            log.append(
                internal_template_kick.format(
                    candidate.gene,
                    candidate.node,
                    candidate.score,
                    candidate.qstart,
                    candidate.qend,
                    master.gene,
                    master.gene,
                    master.node,
                    master.score,
                    master.qstart,
                    master.qend,
                )
            )
        kicked_indices.add(i)

    return (
        [hit.uid for i, hit in enumerate(hits) if i in kicked_indices],
        genes_present,
        len(list(kicked_indices)),
        log,
        edge_log,
    )


def main(args):
    """Run the reads entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    input_folder = args.INPUT
    printv(f"Processing {input_folder}", args.verbose, 1)

    hits_db_path = path.join(input_folder, "rocksdb", "hits")

    if not path.exists(hits_db_path):
        printv(
            "Could not find hits database. Either your dataset is corrupt or Diamond has failed to run.",
            args.verbose,
            0,
        )
        raise FileNotFoundError(hits_db_path)

    hits_db = RocksDB(hits_db_path)

    tk = TimeKeeper(KeeperMode.DIRECT)
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)

    if diamond_genes is None:
        return False

    transcripts_mapped_to.reverse()
    map_full_sequence = args.map_full_sequence
    hmm_output_folder = path.join(input_folder, "hmmsearch")

    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        system(f"mkdir {hmm_output_folder}")

    aln_ref_location = path.join(input_folder, "top")
    if not path.exists(aln_ref_location):
        orthoset_path = path.join(args.orthoset_input, args.orthoset)
        aln_ref_location = None
        for ortho_path in ["final", "cleaned", "trimmed", "aln"]:
            if path.exists(path.join(orthoset_path, ortho_path)):
                aln_ref_location = path.join(orthoset_path, ortho_path)
                break
    if aln_ref_location is None:
        printv("ERROR: Could not find alignment reference", args.verbose, 0)
        return False
    hmmsearch_wrapper = Hmmsearch(
        map_full_sequence,
        hmm_output_folder,
        aln_ref_location,
        args.overwrite,
        args.debug,
        args.verbose,
        args.evalue_threshold,
        args.edge_margin,
        args.force_rescue,
        args.table,
    )

    all_hits = []
    if args.processes <= 1:
        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        manager = Manager()
        job_queue = manager.Queue()
        results_queue = manager.Queue()

        hmmsearch_wrapper.job_queue = job_queue
        hmmsearch_wrapper.results_queue = results_queue

        for gene, transcripts in transcripts_mapped_to:
            job_queue.put((gene, transcripts))

        for _ in range(args.processes + 1):
            job_queue.put(None)

        process_index = list(range(args.processes))

        with Pool(args.processes) as p:
            p.map(hmmsearch_wrapper.search_jobs, process_index)

        all_hits = iter_queue(results_queue)

    printv("Running miniscule score filter", args.verbose, 1)

    log = ["Gene,Node,Frame"]
    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    multi_causing_log = ["Gene,Node,Frame,Evalue,Master Gene"]
    header_based_results = defaultdict(list)
    gene_based_results = {gene: [] for gene in diamond_genes}
    # MAX_DISTANCE = 30
    printv("Processing results", args.verbose, 1)
    original_coords = {}

    for gene, hits, klogs, dkicks in all_hits:
        if not gene:
            continue

        for hit in hits:
            gene_based_results[gene].append(hit)
            header_based_results[hit.node].append(hit)

        klog.extend(klogs)
        kick_log.extend(dkicks)

    mlog = ["Gene,Node,Score,Start,End,Reason,Master Gene,Header,Score,Start,End"]
    mkicks = 0

    multi_filter_args = []

    for hits in header_based_results.values():
        genes_present = {hit.gene for hit in hits}
        if len(genes_present) > 1:
            multi_filter_args.append((hits, args.debug, genes_present))

    del header_based_results
    if args.processes <= 1:
        result = []
        for hits, debug, genes_present in multi_filter_args:
            result.append(reads_miniscule_multi_filter(hits, debug, genes_present))
    else:
        with Pool(args.processes) as p:
            result = p.starmap(reads_miniscule_multi_filter, multi_filter_args)

    global_kicked_uids = set()
    global_genes_affected = set()
    for kicked_uids, genes_affected, kicked_count, this_log, edge_log in result:
        mlog.extend(this_log)
        multi_causing_log.extend(edge_log)
        if kicked_count:
            mkicks += kicked_count
            global_genes_affected.update(genes_affected)
            global_kicked_uids.update(kicked_uids)

    for gene in global_genes_affected:
        gene_based_results[gene] = [
            hit for hit in gene_based_results[gene] if hit.uid not in global_kicked_uids
        ]

    printv(f"Kicked {mkicks} hits due to multi-filter.", args.verbose, 1)

    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.flush()
    del hits_db
    if args.debug:
        hmm_log_dir = path.join(input_folder, "logs")
        makedirs(hmm_log_dir, exist_ok=True)
        if klog:
            with open(path.join(hmm_log_dir, "hmmsearch_log.log"), "w") as f:
                f.write("\n".join(klog))
        if kick_log:
            with open(path.join(hmm_log_dir, "hmmsearch_kick.log"), "w") as f:
                f.write("\n".join(kick_log))
        with open(path.join(hmm_log_dir, "hmmsearch_multi.log"), "w") as f:
            f.write("\n".join(mlog))
        with open(path.join(hmm_log_dir, "hmmsearch_zero_multis.log"), "w") as f:
            f.write("\n".join(multi_causing_log))

    printv(f"Done with {input_folder}. Took {tk.lap():.2f}s", args.verbose, 1)
    return True
