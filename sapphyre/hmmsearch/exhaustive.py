"""Genomic hmmsearch in exhaustive mode (full search space)."""

from time import time
import bisect
import math
import uuid
import subprocess
from functools import lru_cache
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove, system
from multiprocessing.pool import ThreadPool
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp, translate
from ..utils.common import trim_to_codon
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import printv, get_temp_dir
from ..utils.common import get_node_to_seq, get_orthoset
from ..utils.hmmsearch_utils import *
from ..genomic.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode
from .windows import _NodeSeqSource


class Cluster(Struct):
    """Container for clustered hits and their inferred direction."""

    hits: list[Hit]
    direction: str
    sign: int


def _build_all_nodes_aa(out_path, seq_source, table):
    """Translate every node in seq_source across all 6 frames and write AA FASTA.

    Args:
    ----
        out_path (str): Path to the output amino-acid FASTA file.
        seq_source (_NodeSeqSource | dict): Mapping of node IDs to NT sequences.
        table (int): NCBI translation table ID.
    """
    with open(out_path, "w") as out_fp:
        for node, raw_seq in seq_source.items():
            if isinstance(raw_seq, bytes):
                raw_seq = raw_seq.decode()
            # Forward frames 1, 2, 3
            for shift_by in range(3):
                frame = shift_by + 1
                trimmed = trim_to_codon(raw_seq[shift_by:])
                if trimmed:
                    aa = translate(trimmed, table)
                    out_fp.write(f">{node}|{frame}\n{aa}\n")
            # Reverse frames -1, -2, -3
            rev_seq = bio_revcomp(raw_seq)
            for shift_by in range(3):
                frame = -(shift_by + 1)
                trimmed = trim_to_codon(rev_seq[shift_by:])
                if trimmed:
                    aa = translate(trimmed, table)
                    out_fp.write(f">{node}|{frame}\n{aa}\n")


def _get_nt_sequence(source_seqs, query):
    """Return frame-shifted NT sequence for a query id."""
    node_str, frame_str = query.split("|")
    node = int(node_str)
    frame = int(frame_str)
    seq = source_seqs.get(node)
    if isinstance(seq, bytes):
        seq = seq.decode()
    if seq is None:
        return None

    if frame < 0:
        seq = bio_revcomp(seq)
        shift_by = abs(frame) - 1
    else:
        shift_by = frame - 1

    if shift_by:
        seq = seq[shift_by:]

    return seq


def add_new_result(
    map_full_sequence,
    gene,
    query,
    results,
    cluster_full,
    cluster_queries,
    source_clusters,
    nt_sequences,
    parents,
    children,
    parents_done,
    passed_ids,
    output,
    hmm_log,
    hmm_log_template,
    debug,
):
    """Convert HMM results into HmmHit records and append them to output.

    Args:
    ----
        map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
        gene (Any): Gene identifier.
        query (Any): Query identifier from HMM output.
        results (Any): Parsed hit rows for a single query.
        cluster_full (Any): Value for cluster full.
        cluster_queries (Any): Value for cluster queries.
        source_clusters (Any): Value for source clusters.
        nt_sequences (Any): Callable returning NT sequence by query id.
        parents (Any): Mapping of query IDs to parent hit objects.
        children (Any): Mapping of synthetic shifted-query IDs to parent hit objects.
        parents_done (Any): Set tracking parent/frame pairs already emitted.
        passed_ids (Any): Set of node IDs that produced at least one passing hit.
        output (Any): Output collection populated by this function.
        hmm_log (Any): Value for hmm log.
        hmm_log_template (Any): Value for hmm log template.
        debug (Any): Debug level.
    Returns:
    -------
        None: None.
    """
    node, frame = query.split("|")
    id = int(node)

    # -------------------------
    # Cluster-full handling
    # -------------------------
    if id in cluster_full:
        if query in parents_done:
            return

        frame = int(frame)
        query_sequence = nt_sequences(query)
        if query_sequence is None:
            return
        for result in results:
            start, end, score, hmm_start, hmm_end, evalue = result
            start *= 3
            end *= 3

            sequence = query_sequence[start:end]

            new_qstart = start
            if frame < 0:
                new_qstart -= 3 - abs(frame)
            else:
                new_qstart += frame

            passed_ids.add(id)
            parents_done.add(query)

            cluster_range = source_clusters[id]
            where_from = "Cluster Full"
            cquery = cluster_queries[cluster_range]

            new_hit = HmmHit(
                node=id,
                score=score,
                frame=frame,
                evalue=evalue,
                qstart=new_qstart,
                qend=new_qstart + len(sequence),
                hmm_start=hmm_start,
                hmm_end=hmm_end,
                gene=gene,
                query=cquery,
                uid=uuid.uuid4().hex,
                seq=sequence,
            )
            if debug:
                hmm_log.append(
                    hmm_log_template.format(
                        new_hit.gene, new_hit.node, new_hit.frame, where_from
                    )
                )
            output.append(new_hit)

        return

    # -------------------------
    # Parents / children handling
    # -------------------------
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
            start *= 3
            end *= 3

            if map_full_sequence:
                # Use full sequence for frame/coordinate remap when requested.
                sequence = query_sequence
                if len(sequence) % 3 != 0:
                    sequence += "N" * (3 - len(sequence) % 3)
                start = 0
            else:
                sequence = query_sequence[start:end]

            new_qstart = start
            if frame < 0:
                new_qstart -= 3 - abs(frame)
            else:
                new_qstart += frame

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

        # IMPORTANT: do not fall through into exhaustive fallback
        return

    # -------------------------
    # Exhaustive fallback
    # -------------------------
    # query not in parents/children/cluster_full, but hmmsearch returned it.
    # We still need to record it. Reporter requires query to be a string.
    try:
        node, frame = query.split("|")
        id = int(node)
        frame = int(frame)
    except Exception:
        return

    query_sequence = nt_sequences(query)
    if query_sequence is None:
        return
    for result in results:
        start, end, score, hmm_start, hmm_end, evalue = result
        start *= 3
        end *= 3

        if map_full_sequence:
            # Preserve full sequence for mapping when requested.
            sequence = query_sequence
            if len(sequence) % 3 != 0:
                sequence += "N" * (3 - len(sequence) % 3)
            start = 0
        else:
            sequence = query_sequence[start:end]

        new_qstart = start
        if frame < 0:
            new_qstart -= 3 - abs(frame)
        else:
            new_qstart += frame

        passed_ids.add(id)
        parents_done.add(query)

        # Use the HMM gene name as the query key (must be str, never None)
        new_hit = HmmHit(
            node=id,
            score=score,
            frame=frame,
            evalue=evalue,
            qstart=new_qstart,
            qend=new_qstart + len(sequence),
            hmm_start=hmm_start,
            hmm_end=hmm_end,
            gene=gene,
            query=gene,
            uid=uuid.uuid4().hex,
            seq=sequence,
        )
        output.append(new_hit)


class Hmmsearch:
    def __init__(
        self,
        source_seqs,
        map_full_sequence,
        hmm_output_folder,
        aln_ref_location,
        overwrite,
        debug,
        verbose,
        evalue_threshold,
        cluster_max_distance,
        force,
        table,
        translated_fasta_path,
    ):
        """Initialize a search runner with configuration and dependencies.

        Args:
        ----
            source_seqs (Any): Value for source seqs.
            map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
            hmm_output_folder (Any): Directory containing hmm output.
            aln_ref_location (Any): Value for aln ref location.
            overwrite (Any): Whether to overwrite existing outputs.
            debug (Any): Debug level.
            verbose (Any): Verbosity level.
            evalue_threshold (Any): Threshold used for evalue threshold.
            cluster_max_distance (Any): Value for cluster max distance.
            force (Any): Whether to force rerun even when cached output exists.
            table (int): NCBI translation table ID.
            translated_fasta_path (str): Path to the pre-translated all-nodes AA FASTA.
        Returns:
        -------
            None: None.
        """
        self.source_seqs = source_seqs
        self.map_full_sequence = map_full_sequence
        self.hmm_output_folder = hmm_output_folder
        self.aln_ref_location = aln_ref_location
        self.overwrite = overwrite
        self.debug = debug
        self.verbose = verbose
        self.evalue_threshold = evalue_threshold
        self.cluster_max_distance = cluster_max_distance
        self.force = force
        self.table = table
        self.job_queue = None
        self.results_queue = None
        self.translated_fasta_path = translated_fasta_path

    def search_jobs(self, index):
        """Worker loop for multiprocessing to consume jobs and emit results.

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
        """Run hmmsearch for one gene against ALL translated nodes.

        This is the exhaustive path: every node in the database is searched
        for every gene.  The pre-built all-nodes AA FASTA is passed directly
        to hmmsearch so nothing can be missed.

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

        @lru_cache(maxsize=16384)
        def nt_sequences(query):
            return _get_nt_sequence(self.source_seqs, query)

        parents = {}
        cluster_full = {}
        cluster_queries = {}
        source_clusters = {}
        children = {}
        query_template = "{}|{}"
        fallback = {}

        # Register diamond hits as parents
        for hit in diamond_hits:
            query = query_template.format(hit.node, hit.frame)
            parents[query] = hit
            if hit.node not in fallback:
                fallback[hit.node] = hit

        aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa")
        if not path.exists(aln_file):
            aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa.gz")
        output = []
        parents_done = set()
        passed_ids = set()
        hmm_log = []
        hmm_log_template = "{},{},{},{}"
        queries = None
        # Reuse prior hmmsearch results when possible.
        if (
            self.debug <= 2
            and not self.overwrite
            and (path.exists(this_hmm_output + ".gz") or path.exists(this_hmm_output))
        ):
            queries = get_results(this_hmm_output)

        # --- Exhaustive: search ALL nodes ---
        aligned_input_path = None
        if queries is None:
            aligned_input_path = self.translated_fasta_path

            with NamedTemporaryFile(dir=get_temp_dir()) as hmm_temp_file:
                hmmb = ["hmmbuild", hmm_temp_file.name, aln_file]
                subprocess.run(
                    hmmb, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
                )

                if self.debug > 2:
                    this_hmm_in = path.join(self.hmm_output_folder, f"{gene}_input.fa")
                    if aligned_input_path:
                        this_hmm_in = aligned_input_path
                    system(
                        f"hmmsearch -o {this_hmm_output} --nobias --domT 10.0 {hmm_temp_file.name} {this_hmm_in} > /dev/null",
                    )
                else:
                    hmms = [
                        "hmmsearch",
                        "--nobias",
                        "--domtblout",
                        this_hmm_output,
                        "--domT",
                        "10.0",
                        hmm_temp_file.name,
                        aligned_input_path,
                    ]
                    subprocess.run(hmms, stdout=subprocess.DEVNULL)

        if self.debug > 2:
            return "", [], [], []

        if queries is None:
            queries = get_results(this_hmm_output)

        for query, results in queries:
            add_new_result(
                self.map_full_sequence,
                gene,
                query,
                results,
                cluster_full,
                cluster_queries,
                source_clusters,
                nt_sequences,
                parents,
                children,
                parents_done,
                passed_ids,
                output,
                hmm_log,
                hmm_log_template,
                self.debug,
            )

        diamond_kicks = []
        sorted_passed_ids = sorted(passed_ids)
        for hit in diamond_hits:
            if not query_template.format(hit.node, hit.frame) in parents_done:
                # Rescue diamond hits when nearby HMM hits suggest a valid region.
                if self.force or (
                    hit.evalue > 0
                    and math.floor(math.log10(abs(hit.evalue)))
                    <= -self.evalue_threshold
                ):
                    this_id = hit.node
                    has_neighbour = False
                    neighbour = None
                    if self.force:
                        has_neighbour = True
                        neighbour = "Exonfinder"
                    else:
                        pos = bisect.bisect_left(sorted_passed_ids, this_id - self.cluster_max_distance)
                        if pos < len(sorted_passed_ids) and sorted_passed_ids[pos] <= this_id + self.cluster_max_distance:
                            neighbour = str(sorted_passed_ids[pos])
                            has_neighbour = True

                    if has_neighbour:
                        printv(f"Rescued {hit.node}", self.verbose, 2)

                        seq = self.source_seqs[hit.node]
                        if isinstance(seq, bytes):
                            seq = seq.decode()

                        if hit.frame < 0:
                            new_start = hit.qend
                            # -1 for len inclusive and -1 for 0 based
                            new_start = len(seq) - 2 - new_start
                            new_end = new_start + len(hit.seq)
                        else:
                            new_start = hit.qstart
                            new_end = new_start + len(hit.seq)

                        new_hit = HmmHit(
                            node=hit.node,
                            score=hit.score,
                            frame=hit.frame,
                            evalue=hit.evalue,
                            qstart=new_start,
                            qend=new_end,
                            hmm_start=None,
                            hmm_end=None,
                            gene=hit.gene,
                            query=hit.query,
                            uid=uuid.uuid4().hex,
                            seq=hit.seq,
                        )
                        output.append(new_hit)
                        parents_done.add(query_template.format(hit.node, hit.frame))
                        if self.debug:
                            hmm_log.append(
                                hmm_log_template.format(
                                    hit.gene,
                                    hit.node,
                                    hit.frame,
                                    f"Rescued by {neighbour}. Evalue: {hit.evalue}",
                                )
                            )
                        continue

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


def main(args):
    """Entry point for HMM-based hit refinement and clustering.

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

    seq_db = RocksDB(
        path.join(input_folder, "rocksdb", "sequences", "nt"), read_only=True
    )
    map_full_sequence = args.map_full_sequence

    # Load original_coords first -- needed for coordinate assignment
    original_coords = {}
    raw_data = seq_db.get("getall:original_coords")
    if raw_data:
        original_coords = json.decode(
            raw_data, type=dict[str, tuple[str, int, int, int, int]]
        )

    # Load filtered sequence dict for backward compat with existing databases.
    # New databases (after prepare re-run) store per-node keys in RocksDB directly.
    fallback_seqs = get_node_to_seq(seq_db)
    seq_source = _NodeSeqSource(seq_db, fallback_seqs)

    hmm_output_folder = path.join(input_folder, "hmmsearch")

    # Reset HMM outputs when forcing overwrite or deep debug output.
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        makedirs(hmm_output_folder, exist_ok=True)

    aln_ref_location = path.join(input_folder, "top")
    if not path.exists(aln_ref_location):
        orthoset_path = get_orthoset(args.orthoset_input, args.orthoset, input_folder)
        aln_ref_location = None
        for ortho_path in ["final", "cleaned", "trimmed", "aln"]:
            if path.exists(path.join(orthoset_path, ortho_path)):
                aln_ref_location = ortho_path
                break
    if aln_ref_location is None:
        printv("ERROR: Could not find alignment reference", args.verbose, 0)
        return False

    # --- Exhaustive: translate ALL nodes once, reuse for every gene ---
    aa_tmp = NamedTemporaryFile(
        dir=get_temp_dir(),
        prefix="hmmsearch_all_nodes_",
        suffix=".aa.fa",
        delete=False,
    )
    aa_tmp_path = aa_tmp.name
    aa_tmp.close()
    try:
        printv("Translating all nodes (exhaustive)", args.verbose, 1)
        _build_all_nodes_aa(aa_tmp_path, fallback_seqs, args.table)

        hmmsearch_wrapper = Hmmsearch(
            seq_source,
            map_full_sequence,
            hmm_output_folder,
            aln_ref_location,
            args.overwrite,
            args.debug,
            args.verbose,
            args.evalue_threshold,
            args.cluster_max_distance,
            args.force_rescue,
            args.table,
            translated_fasta_path=aa_tmp_path,
        )

        printv("Running hmmsearch", args.verbose, 1)
        all_hits = []
        if args.processes <= 1:
            for gene, transcripts in transcripts_mapped_to:
                all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
        else:
            # Keep one in-process seq_source dict shared across workers.
            # Threaded fanout avoids process-level duplication of sequence memory.
            with ThreadPool(args.processes) as p:
                all_hits = p.starmap(hmmsearch_wrapper.search, transcripts_mapped_to)
    finally:
        if path.exists(aa_tmp_path):
            remove(aa_tmp_path)

    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    printv("Assigning genomic coords to hits", args.verbose, 1)

    for gene, hits, klogs, dkicks in all_hits:
        if not gene:
            continue

        for hit in hits:
            parent, chomp_start, chomp_end, _, chomp_len = original_coords.get(
                str(hit.node), (None, None, None, None, None)
            )
            hit.parent = parent
            hit.raw_node = hit.node
            if hit.frame < 0:
                hit.strand = "-"
                hit.chomp_start = (chomp_len - hit.qend) + chomp_start
                hit.chomp_end = (chomp_len - hit.qstart) + chomp_start - 1
            else:
                hit.strand = "+"
                hit.chomp_start = hit.qstart + chomp_start
                hit.chomp_end = hit.qend + chomp_start - 1
            gene_based_results[gene].append(hit)

        klog.extend(klogs)
        kick_log.extend(dkicks)

    seq_db.flush()
    del seq_db

    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.flush()
    del hits_db
    if args.debug:
        if klog:
            with open(path.join(input_folder, "hmmsearch_log.log"), "w") as f:
                f.write("\n".join(klog))
        if kick_log:
            with open(path.join(input_folder, "hmmsearch_kick.log"), "w") as f:
                f.write("\n".join(kick_log))
    printv(f"Done with {input_folder}. Took {tk.lap():.2f}s", args.verbose, 1)
    return True