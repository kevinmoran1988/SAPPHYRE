"""Genomic hmmsearch in exhaustive mode (full search space)."""

from decimal import Decimal
from time import time
import math
import uuid
import subprocess
from collections import Counter, defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import path, system
from multiprocessing import Manager, Pool
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp
from ..utils.parsers import parse_fasta
from ..utils.core import printv, get_temp_dir, iter_queue
from ..utils.common import get_node_to_seq, get_orthoset
from ..utils.hmmsearch_utils import *
from ..genomic.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode


def _write_all_nodes_fasta(out_path, seq_source):
    """Write all nodes FASTA.

    Args:
    ----
        out_path (Any): Path to output file.
        seq_source (Any): Value for seq source.
    Returns:
    -------
        None: None.
    """
    with open(out_path, "wb") as fp:
        for node, seq in seq_source.items():
            if isinstance(seq, bytes):
                seq = seq.decode()
            fp.write(f">{node}\n{seq}\n".encode())


def _build_all_nodes_aa(out_path, seq_source):
    """Build all nodes AA.

    Args:
    ----
        out_path (Any): Path to output file.
        seq_source (Any): Value for seq source.
    Returns:
    -------
        None: None.
    """
    with NamedTemporaryFile(
        dir=get_temp_dir(), prefix="hmmsearch_nodes_", suffix=".fa"
    ) as nt_tmp:
        _write_all_nodes_fasta(nt_tmp.name, seq_source)
        nt_tmp.flush()
        with NamedTemporaryFile(
            dir=get_temp_dir(), prefix="hmmsearch_nodes_", suffix=".aa"
        ) as aa_tmp:
            subprocess.run(["fastatranslate", nt_tmp.name], stdout=aa_tmp)
            aa_tmp.flush()
            with open(out_path, "wb") as out_fp:
                for header, seq in parse_fasta(aa_tmp.name, True):
                    frame = 1
                    if "rev" in header:
                        frame = -frame
                    node = int(header.split(" ", 1)[0])
                    frame = int(header[header.find("slate(") + 6]) * frame
                    out_fp.write(f">{node}|{frame}\n{seq}\n".encode())


def _get_nt_sequence(source_seqs, query, cache):
    """Return NT sequence.

    Args:
    ----
        source_seqs (Any): Value for source seqs.
        query (Any): Query identifier from HMM output.
        cache (Any): Value for cache.
    Returns:
    -------
        Any: Computed result for  get nt sequence.
    """
    if query in cache:
        return cache[query]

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

    cache[query] = seq
    return seq


class Cluster(Struct):
    """Container for clustered hits and their inferred direction."""

    hits: list[Hit]
    direction: str
    sign: int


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
        nt_sequences (Any): Value for nt sequences.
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
        for result in results:
            start, end, score, hmm_start, hmm_end, evalue = result
            start *= 3
            end *= 3

            sequence = nt_sequences(query)
            if sequence is None:
                continue
            sequence = sequence[start:end]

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

        for result in results:
            start, end, score, hmm_start, hmm_end, evalue = result
            start *= 3
            end *= 3

            if map_full_sequence:
                # Use full sequence for frame/coordinate remap when requested.
                sequence = nt_sequences(query)
                if sequence is None:
                    continue
                if len(sequence) % 3 != 0:
                    sequence += "N" * (3 - len(sequence) % 3)
                start = 0
            else:
                sequence = nt_sequences(query)
                if sequence is None:
                    continue
                sequence = sequence[start:end]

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

    for result in results:
        start, end, score, hmm_start, hmm_end, evalue = result
        start *= 3
        end *= 3

        if map_full_sequence:
            # Preserve full sequence for mapping when requested.
            sequence = nt_sequences(query)
            if sequence is None:
                continue
            if len(sequence) % 3 != 0:
                sequence += "N" * (3 - len(sequence) % 3)
            start = 0
        else:
            sequence = nt_sequences(query)
            if sequence is None:
                continue
            sequence = sequence[start:end]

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


def finalize_cluster(idx, cluster, viable_targets, viable_ranges, f, hit_to_genes):
    """Resolve a cluster into a dominant gene, track viable ranges, and log discrepancies.

    Args:
    ----
        idx (Any): Value for idx.
        cluster (Any): Value for cluster.
        viable_targets (Any): Value for viable targets.
        viable_ranges (Any): Value for viable ranges.
        f (Any): Value for f.
        hit_to_genes (Any): Value for hit to genes.
    Returns:
    -------
        None: None.
    """
    hits = cluster.hits
    # Select the most likely gene based on cumulative score across hits.
    genes_present = {hit.gene: 0 for hit in hits}
    for hit in hits:
        genes_present[hit.gene] += hit.score
    most_common_gene = max(genes_present, key=genes_present.get)
    common_count = len([1 for hit in hits if hit.gene == most_common_gene])
    most_common_query = None
    if common_count < 2:
        most_common_gene = None
    else:
        most_common_query = Counter(
            [hit.query for hit in hits if hit.gene == most_common_gene]
        ).most_common(1)[0][0]
    if f:
        f.write(f"Cluster {idx}:\n")
        f.write("Targets, Queries, Scores, and Coordinates:\n")
        for hit in hits:
            f.write(
                f"  - Target Name: {hit.node}|{hit.frame}, Query Name: {hit.gene}, "
                f"Score: {hit.score}, HMM From: {hit.hmm_start}, HMM To: {hit.hmm_end}\n"
            )

    cluster_ids = [hit.node for hit in hits]
    rstart = min(cluster_ids)
    rend = max(cluster_ids) + 1

    viable_ranges.append((rstart, rend, most_common_gene))

    keep_set = set()
    keep_threshold = Decimal("0.1") ** Decimal(10)
    for hit in hits:
        # Preserve ultra-significant hits even if they disagree with the cluster gene.
        if (
            hit.evalue <= keep_threshold
            and most_common_gene not in hit_to_genes[f"{hit.node}|{hit.frame}"]
        ):
            keep_set.add(hit.uid)
            viable_targets[f"{hit.node}|{hit.frame}"] = idx, hit.gene, hit.query
        else:
            viable_targets[f"{hit.node}|{hit.frame}"] = (
                idx,
                most_common_gene,
                most_common_query,
            )

    if f:
        discrepancies = []

        for hit in hits:
            if hit.gene != most_common_gene and most_common_gene is not None:
                if hit.uid in keep_set:
                    continue
                discrepancies.append((f"{hit.node}|{hit.frame}", hit.gene, hit.evalue))

        if discrepancies:
            f.write("Discrepancies:\n")
            for name, query, evalue in discrepancies:
                f.write(
                    f"  - Target Name: {name}, Query Name: {query}, Expected Query Name: {most_common_gene}, Evalue: {evalue}\n"
                )
    if f:
        f.write("\n")


def shift(frame, by):
    """Shift a reading frame by 1 or 2, preserving strand sign.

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


def shift_targets(
    query_template,
    nodes_in_gene,
    cluster_full,
    fallback,
    unaligned_sequences,
    nt_sequences,
    parents,
    children,
    required_frames,
    this_seqs,
    bio_revcomp,
):
    """Populate per-frame sequences and child mappings for HMM search.

    Args:
    ----
        query_template (Any): Value for query template.
        nodes_in_gene (Any): Value for nodes in gene.
        cluster_full (Any): Value for cluster full.
        fallback (Any): Value for fallback.
        unaligned_sequences (Any): Value for unaligned sequences.
        nt_sequences (Any): Value for nt sequences.
        parents (Any): Mapping of query IDs to parent hit objects.
        children (Any): Mapping of synthetic shifted-query IDs to parent hit objects.
        required_frames (Any): Value for required frames.
        this_seqs (Any): Value for this seqs.
        bio_revcomp (Any): Value for bio revcomp.
    Returns:
    -------
        None: None.
    """
    for node in nodes_in_gene:
        parent_seq = this_seqs.get(node)
        if isinstance(parent_seq, bytes):
            parent_seq = parent_seq.decode()

        if parent_seq is None:
            # Full cluster search introduced header not found in db.
            # Quicker to filter after the fact
            continue

        strands_present = cluster_full.get(node, {"+", "-"})

        if unaligned_sequences is not None:
            unaligned_sequences.append((node, parent_seq))

        # Pre-fetch fallback hit if it exists (only true for hit-derived nodes).
        fb = fallback.get(node)

        if "+" in strands_present:
            # Forward frame 1
            query = query_template.format(node, 1)
            nt_sequences[query] = parent_seq
            required_frames[node].add(1)
            if fb is not None and query not in parents and node not in cluster_full:
                children[query] = fb

            # Forward 2 & 3
            for shift_by in [1, 2]:
                shifted = shift(1, shift_by)
                new_query = query_template.format(node, shifted)
                nt_sequences[new_query] = parent_seq[shift_by:]
                if new_query in parents:
                    continue
                if node in cluster_full:
                    continue
                if fb is not None:
                    children[new_query] = fb

        if "-" in strands_present:
            # Reversed frame 1
            bio_revcomp_seq = bio_revcomp(parent_seq)
            query = query_template.format(node, -1)
            nt_sequences[query] = bio_revcomp_seq
            required_frames[node].add(-1)
            if fb is not None and query not in parents and node not in cluster_full:
                children[query] = fb

            # Reversed 2 & 3
            for shift_by in [1, 2]:
                shifted = shift(-1, shift_by)
                new_query = query_template.format(node, shifted)
                nt_sequences[new_query] = bio_revcomp_seq[shift_by:]
                if new_query in parents:
                    continue
                if node in cluster_full:
                    continue
                if fb is not None:
                    children[new_query] = fb


def add_full_cluster_search(
    clusters, edge_margin, source_clusters, cluster_full, nodes_in_gene, cluster_dict
):
    """Expand a cluster's edge margin and include any nodes in the search range.

    Args:
    ----
        clusters (Any): Value for clusters.
        edge_margin (Any): Value for edge margin.
        source_clusters (Any): Value for source clusters.
        cluster_full (Any): Value for cluster full.
        nodes_in_gene (Any): Value for nodes in gene.
        cluster_dict (Any): Value for cluster dict.
    Returns:
    -------
        None: None.
    """
    for cluster in clusters:
        for i in range(cluster[0][0] - edge_margin, cluster[0][1] + edge_margin + 1):
            header = i

            if header in nodes_in_gene:
                continue

            this_crange, strands_present = cluster_dict.get(header, (None, None))

            if this_crange:
                source_clusters[header] = this_crange
                cluster_full[header] = strands_present
                nodes_in_gene.add(header)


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
        edge_margin,
        force,
        translated_fasta_path=None,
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
            edge_margin (Any): Value for edge margin.
            force (Any): Whether to force rerun even when cached output exists.
            translated_fasta_path (Any): Path to translated fasta.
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
        self.edge_margin = edge_margin
        self.force = force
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
        """Run hmmsearch for one gene and return processed HmmHit results.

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
        aligned_sequences = []
        this_hmm_output = path.join(self.hmm_output_folder, f"{gene}.hmmout")

        diamond_ids = []
        for hit in diamond_hits:
            diamond_ids.append((hit.node, hit.frame))

        diamond_ids.sort()
        clusters = []
        current_cluster = []

        strands_present = set()

        for child_index, frame in diamond_ids:
            if not current_cluster:
                current_cluster.append(child_index)
                current_index = child_index
                strand = "+" if frame > 0 else "-"
                strands_present.add(strand)
            else:
                # Group nearby hits into candidate clusters.
                if child_index - current_index <= self.cluster_max_distance:
                    current_cluster.append(child_index)
                    current_index = child_index
                    strand = "+" if frame > 0 else "-"
                    strands_present.add(strand)
                else:
                    if len(current_cluster) > 2:
                        clusters.append(
                            ((current_cluster[0], current_cluster[-1]), strands_present)
                        )
                    current_cluster = [child_index]
                    strand = "+" if frame > 0 else "-"
                    strands_present = {strand}
                    current_index = child_index

        if current_cluster:
            if len(current_cluster) > 2:
                clusters.append(
                    ((current_cluster[0], current_cluster[-1]), strands_present)
                )

        cluster_dict = {}
        for cluster, strands_present in clusters:
            for i in range(
                cluster[0] - self.cluster_max_distance,
                cluster[1] + self.cluster_max_distance + 1,
            ):
                cluster_dict[i] = (cluster, strands_present)

        nt_sequences_cache = {}
        nt_sequences = lambda query: _get_nt_sequence(
            self.source_seqs, query, nt_sequences_cache
        )
        parents = {}

        cluster_full = {}
        cluster_queries = defaultdict(list)
        source_clusters = {}

        children = {}
        required_frames = defaultdict(set)
        query_template = "{}|{}"
        fallback = {}
        nodes_in_gene = set()

        # Pick the best (lowest e-value) query per cluster range.
        cluster_queries = {
            k: min(v, key=lambda x: x[1])[0] for k, v in cluster_queries.items()
        }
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

        aligned_input_path = None
        if queries is None:
            aligned_input_path = self.translated_fasta_path

            with NamedTemporaryFile(dir=get_temp_dir()) as hmm_temp_file:
                hmmb = ["hmmbuild", hmm_temp_file.name, aln_file]
                subprocess.run(
                    hmmb, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
                )
                # system(f"hmmbuild '{hmm_temp_file.name}' '{aln_file}' > /dev/null")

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
                    # system(
                    # f"hmmsearch --nobias --domtblout {this_hmm_output} --domT 10.0 {hmm_temp_file.name} {aligned_files.name} > /dev/null",
                    # )

        del (aligned_sequences, diamond_ids)
        if self.debug > 2:
            return "", [], [], [], []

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
                        for id in passed_ids:
                            if abs(this_id - id) <= self.cluster_max_distance:
                                neighbour = str(id)
                                has_neighbour = True
                                break

                    if has_neighbour:
                        printv(f"Rescued {hit.node}", self.verbose, 2)

                        if hit.frame < 0:
                            new_start = hit.qend
                            # -1 for len inclusive and -1 for 0 based
                            new_start = len(self.source_seqs[hit.node]) - 2 - new_start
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
    seq_source = get_node_to_seq(seq_db)

    hmm_output_folder = path.join(input_folder, "hmmsearch")

    # Reset HMM outputs when forcing overwrite or deep debug output.
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        system(f"mkdir {hmm_output_folder}")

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
    aa_tmp = NamedTemporaryFile(
        dir=get_temp_dir(),
        prefix="hmmsearch_all_nodes_",
        suffix=".aa.fa",
        delete=False,
    )
    aa_tmp_path = aa_tmp.name
    aa_tmp.close()
    try:
        _build_all_nodes_aa(aa_tmp_path, seq_source)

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
            args.edge_margin,
            args.force_rescue,
            translated_fasta_path=aa_tmp_path,
        )

        printv("Running hmmsearch", args.verbose, 1)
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
    finally:
        if path.exists(aa_tmp_path):
            remove(aa_tmp_path)
    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    printv("Assigning genomic coords to hits", args.verbose, 1)
    original_coords = {}
    raw_data = seq_db.get("getall:original_coords")

    if raw_data:
        original_coords = json.decode(
            raw_data, type=dict[str, tuple[str, int, int, int, int]]
        )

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
