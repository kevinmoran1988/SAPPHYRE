"""Genomic hmmsearch in windowed (non-exhaustive) mode."""

from bisect import bisect_left, bisect_right
from decimal import Decimal
from time import time
import math
import subprocess
from collections import Counter, defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, system
from multiprocessing.pool import ThreadPool
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp, translate
from ..utils.parsers import write_fasta
from ..utils.core import printv, get_temp_dir
import wrap_rocks
from ..utils.common import (
    get_orthoset,
    hits_db_path,
    run_root,
    sequences_db_path,
    top_dir,
    trim_to_codon,
)
from ..utils.diamond_utils import get_head_to_seq
from ..utils.hmmsearch_utils import *
from ..genomic.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode




def nodes_within_range(scaffold_index, scaffold_id, start_bp, end_bp):
    """Return all node IDs on scaffold_id whose start_bp falls within [start_bp, end_bp]."""
    nodes = scaffold_index.get(scaffold_id, [])
    lo = bisect_left(nodes, (start_bp,))
    hi = bisect_right(nodes, (end_bp + 1,))
    return [node_id for _, node_id in nodes[lo:hi]]


def _locus_qualifies_for_expansion(locus_hits):
    """Return True if a locus has enough evidence to warrant flanking expansion."""
    # Multiple exons/fragments strongly suggest a real gene locus.
    if len(locus_hits) > 2:
        return True
    for hit in locus_hits:
        # A single very significant hit is sufficient.
        if hit.evalue > 0 and hit.evalue < 1e-20:
            return True
        # A substantial hit covering at least 50% of the reference protein.
        if (
            hit.match is not None
            and hit.match >= 50.0
            and (hit.qend - hit.qstart) * 3 > 500
        ):
            return True
    return False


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
    node, frame_str = query.split("|")
    id = int(node)

    # -------------------------
    # Cluster-full handling
    # -------------------------
    if id in cluster_full:
        try:
            frame = int(frame_str)
        except (ValueError, TypeError):
            return
        if (id, frame) in parents_done:
            return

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
            parents_done.add((id, frame))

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
                uid=None,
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
            if (hit.node, hit.frame) in parents_done:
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
            parents_done.add((hit.node, frame))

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
                uid=None,
                seq=sequence,
            )
            output.append(new_hit)

        # IMPORTANT: do not fall through into exhaustive fallback
        return

    return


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
    parents,
    children,
    required_frames,
    nt_seq_cache,
):
    """Populate per-frame sequences and child mappings for HMM search.

    Args:
    ----
        query_template (Any): Value for query template.
        nodes_in_gene (Any): Value for nodes in gene.
        cluster_full (Any): Value for cluster full.
        fallback (Any): Value for fallback.
        unaligned_sequences (Any): Value for unaligned sequences.
        parents (Any): Mapping of query IDs to parent hit objects.
        children (Any): Mapping of synthetic shifted-query IDs to parent hit objects.
        required_frames (Any): Value for required frames.
        nt_seq_cache (dict): Pre-fetched node sequences keyed by str(node_id).
    Returns:
    -------
        None: None.
    """
    for node in nodes_in_gene:
        parent_seq = nt_seq_cache.get(str(node))
        if parent_seq is None:
            # Full cluster search introduced header not found in db.
            # Quicker to filter after the fact
            continue

        strands_present = cluster_full.get(node, {"+", "-"})

        unaligned_sequences.append((node, parent_seq))

        # Pre-fetch fallback hit if it exists (only true for hit-derived nodes).
        fb = fallback.get(node)

        if "+" in strands_present:
            # Forward frame 1
            query = query_template.format(node, 1)
            required_frames[node].add(1)
            if fb is not None and query not in parents and node not in cluster_full:
                children[query] = fb

            # Forward 2 & 3
            for shift_by in [1, 2]:
                shifted = shift(1, shift_by)
                new_query = query_template.format(node, shifted)
                if new_query in parents:
                    continue
                if node in cluster_full:
                    continue
                if fb is not None:
                    children[new_query] = fb

        if "-" in strands_present:
            # Reversed frame 1
            query = query_template.format(node, -1)
            required_frames[node].add(-1)
            if fb is not None and query not in parents and node not in cluster_full:
                children[query] = fb

            # Reversed 2 & 3
            for shift_by in [1, 2]:
                shifted = shift(-1, shift_by)
                new_query = query_template.format(node, shifted)
                if new_query in parents:
                    continue
                if node in cluster_full:
                    continue
                if fb is not None:
                    children[new_query] = fb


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
        cluster_max_distance,
        force,
        table,
        scaffold_index,
        original_coords,
        max_intron_bp,
        flank_bp,
        max_loci_per_gene,
        seq_source,
    ):
        """Initialize a search runner with configuration and dependencies.

        Args:
        ----
            map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
            hmm_output_folder (Any): Directory containing hmm output.
            aln_ref_location (Any): Value for aln ref location.
            overwrite (Any): Whether to overwrite existing outputs.
            debug (Any): Debug level.
            verbose (Any): Verbosity level.
            evalue_threshold (Any): Threshold used for evalue threshold.
            cluster_max_distance (Any): Node-ID distance used only for hit rescue check.
            force (Any): Whether to force rerun even when cached output exists.
            table (int): NCBI translation table ID.
            scaffold_index (dict): scaffold_id -> sorted list of (start_bp, node_id).
            original_coords (dict): str(node_id) -> (scaffold_id, start_bp, end_bp, parent_len, child_len).
            max_intron_bp (int): Max bp distance to merge hits into one locus.
            flank_bp (int): Bp to extend beyond outermost hits in each direction.
            max_loci_per_gene (int): Cap on candidate loci per gene.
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
        self.cluster_max_distance = cluster_max_distance
        self.force = force
        self.table = table
        self.scaffold_index = scaffold_index
        self.original_coords = original_coords
        self.max_intron_bp = max_intron_bp
        self.flank_bp = flank_bp
        self.max_loci_per_gene = max_loci_per_gene
        self.seq_source = seq_source
        self.temp_dir = get_temp_dir()
        self.job_queue = None
        self.results_queue = None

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

        parents = {}
        cluster_full = {}
        cluster_queries = {}
        source_clusters = {}
        children = {}
        unaligned_sequences = []
        required_frames = defaultdict(set)
        query_template = "{}|{}"
        fallback = {}
        nodes_in_gene = set()

        # Add all diamond hits to nodes_in_gene and parents
        for hit in diamond_hits:
            nodes_in_gene.add(hit.node)
            query = query_template.format(hit.node, hit.frame)
            parents[query] = hit
            if hit.node not in fallback:
                fallback[hit.node] = hit

        # --- Scaffold-aware locus expansion ---
        # Step 1: Group diamond hits by scaffold
        scaffold_hits = defaultdict(list)
        for hit in diamond_hits:
            meta = self.original_coords.get(str(hit.node))
            if meta is None:
                continue
            scaffold_id = meta[0]
            start_bp = meta[1]
            strand = "+" if hit.frame > 0 else "-"
            scaffold_hits[scaffold_id].append((start_bp, hit.node, strand, hit))

        # Step 2: Merge nearby hits within each scaffold into loci
        loci = []
        for scaffold_id, hits_on_scaffold in scaffold_hits.items():
            hits_on_scaffold.sort(key=lambda x: (x[0], x[1]))
            locus_hits = [hits_on_scaffold[0][3]]
            locus_start = hits_on_scaffold[0][0]
            locus_end = hits_on_scaffold[0][0]
            locus_strands = {hits_on_scaffold[0][2]}

            for start_bp, node_id, strand, hit in hits_on_scaffold[1:]:
                if start_bp - locus_end <= self.max_intron_bp:
                    locus_end = max(locus_end, start_bp)
                    locus_hits.append(hit)
                    locus_strands.add(strand)
                else:
                    if _locus_qualifies_for_expansion(locus_hits):
                        loci.append((scaffold_id, locus_start, locus_end, locus_hits, locus_strands))
                    locus_hits = [hit]
                    locus_start = start_bp
                    locus_end = start_bp
                    locus_strands = {strand}

            if _locus_qualifies_for_expansion(locus_hits):
                loci.append((scaffold_id, locus_start, locus_end, locus_hits, locus_strands))

        # Step 3: Rank loci by total Diamond score, keep top max_loci_per_gene
        # Pre-compute scores to avoid recomputing sum() per comparison
        loci_scored = [(sum(h.score for h in locus[3]), locus) for locus in loci]
        loci_scored.sort(key=lambda x: x[0], reverse=True)
        loci = [locus for _score, locus in loci_scored[:self.max_loci_per_gene]]

        # Step 4: Expand each locus by flank_bp and collect nodes
        for locus_idx, (scaffold_id, locus_start, locus_end, locus_hits, locus_strands) in enumerate(loci):
            best_query = min(locus_hits, key=lambda h: h.evalue).query
            cluster_queries[locus_idx] = best_query

            expanded_start = max(0, locus_start - self.flank_bp)
            expanded_end = locus_end + self.flank_bp

            for node_id in nodes_within_range(self.scaffold_index, scaffold_id, expanded_start, expanded_end):
                if node_id in nodes_in_gene:
                    continue
                source_clusters[node_id] = locus_idx
                cluster_full[node_id] = locus_strands
                nodes_in_gene.add(node_id)

        # Look up all node sequences from preloaded seq_source
        nt_seq_cache = {}
        for node in nodes_in_gene:
            seq = self.seq_source.get(node)
            if seq is not None and isinstance(seq, bytes):
                seq = seq.decode()
            nt_seq_cache[str(node)] = seq

        def nt_sequences(query):
            node_str, frame_str = query.split("|")
            seq = nt_seq_cache.get(node_str)
            if seq is None:
                return None
            frame = int(frame_str)
            if frame < 0:
                seq = bio_revcomp(seq)
                shift_by = abs(frame) - 1
            else:
                shift_by = frame - 1
            if shift_by:
                seq = seq[shift_by:]
            return seq

        shift_targets(
            query_template,
            nodes_in_gene,
            cluster_full,
            fallback,
            unaligned_sequences,
            parents,
            children,
            required_frames,
            nt_seq_cache,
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
        # Reuse prior hmmsearch results when possible.
        if (
            self.debug <= 2
            and not self.overwrite
            and (path.exists(this_hmm_output + ".gz") or path.exists(this_hmm_output))
        ):
            queries = get_results(this_hmm_output)

        if queries is None:
            # In-process 6-frame translation via sapphyre_tools.translate.
            # Skips fastatranslate subprocess + temp file roundtrip; only
            # translates the frames actually requested by required_frames.
            for node, parent_seq in unaligned_sequences:
                frames_needed = required_frames[node]
                if not frames_needed:
                    continue
                rc = None
                for frame in frames_needed:
                    if frame > 0:
                        trimmed = trim_to_codon(parent_seq[frame - 1:])
                    else:
                        if rc is None:
                            rc = bio_revcomp(parent_seq)
                        trimmed = trim_to_codon(rc[abs(frame) - 1:])
                    if not trimmed:
                        continue
                    aligned_sequences.append(
                        (query_template.format(node, frame), translate(trimmed, self.table))
                    )

            if not aligned_sequences:
                return gene, [], [], [], set()

            with NamedTemporaryFile(dir=self.temp_dir) as hmm_temp_file:
                hmmb = ["hmmbuild", hmm_temp_file.name, aln_file]
                result = subprocess.run(
                    hmmb, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
                )
                if result.returncode != 0:
                    print(f"Warning: hmmbuild failed with code {result.returncode} for {gene}")

                if self.debug > 2:
                    this_hmm_in = path.join(self.hmm_output_folder, f"{gene}_input.fa")
                    write_fasta(this_hmm_in, aligned_sequences)
                    system(
                        f"hmmsearch -o {this_hmm_output} --nobias --domT 20.0 {hmm_temp_file.name} {this_hmm_in} > /dev/null",
                    )
                else:
                    with NamedTemporaryFile(dir=self.temp_dir) as aligned_files:
                        write_fasta(aligned_files.name, aligned_sequences)
                        aligned_files.flush()
                        hmms = [
                            "hmmsearch",
                            "--cpu",
                            "1",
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

        del (unaligned_sequences, aligned_sequences)
        if self.debug > 2:
            return "", [], [], [], set()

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
        rescued_indices = []
        sorted_passed_ids = sorted(passed_ids)
        for hit in diamond_hits:
            if (hit.node, hit.frame) not in parents_done:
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
                        pos = bisect_left(sorted_passed_ids, this_id - self.cluster_max_distance)
                        if pos < len(sorted_passed_ids) and sorted_passed_ids[pos] <= this_id + self.cluster_max_distance:
                            neighbour = str(sorted_passed_ids[pos])
                            has_neighbour = True

                    if has_neighbour:
                        printv(f"Rescued {hit.node}", self.verbose, 2)

                        seq = nt_seq_cache.get(str(hit.node))
                        if seq is None:
                            continue

                        if hit.frame < 0:
                            new_start = hit.qend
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
                            uid=None,
                            seq=hit.seq,
                        )
                        output.append(new_hit)
                        rescued_indices.append(len(output) - 1)
                        parents_done.add((hit.node, hit.frame))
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

        # Bulk-assign uids once; gene-prefixed counter is unique within the run.
        for i, h in enumerate(output):
            h.uid = f"{gene}:{i}"
        rescued_uids = {f"{gene}:{i}" for i in rescued_indices}

        return gene, output, hmm_log, diamond_kicks, rescued_uids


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
    orthoset_root = run_root(input_folder, args.orthoset)
    hits_db_loc = hits_db_path(input_folder, args.orthoset)

    if not path.exists(hits_db_loc):
        printv(
            "Could not find hits database. Either your dataset is corrupt or Diamond has failed to run.",
            args.verbose,
            0,
        )
        raise FileNotFoundError(hits_db_loc)

    hits_db = wrap_rocks.RocksDB(hits_db_loc)
    nt_db_path = sequences_db_path(input_folder)
    nt_db = wrap_rocks.RocksDB(nt_db_path, read_only=True)

    tk = TimeKeeper(KeeperMode.DIRECT)
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)

    if diamond_genes is None:
        return False

    printv(f"Found {len(diamond_genes)} genes with diamond hits", args.verbose)

    transcripts_mapped_to.reverse()

    map_full_sequence = args.map_full_sequence

    # Load original_coords first — needed for scaffold index and coordinate assignment
    original_coords = {}
    raw_data = nt_db.get("getall:original_coords")
    if raw_data:
        original_coords = json.decode(
            raw_data, type=dict[str, tuple[str, int, int, int, int]]
        )

    # Build scaffold index: scaffold_id -> sorted list of (start_bp, node_id)
    scaffold_index = defaultdict(list)
    for node_str, coords in original_coords.items():
        scaffold_id = coords[0]
        start_bp = coords[1]
        scaffold_index[scaffold_id].append((start_bp, int(node_str)))
    for scaffold_id in scaffold_index:
        scaffold_index[scaffold_id].sort()
    scaffold_index = dict(scaffold_index)

    # Compute the union of node IDs each gene's hmmsearch will need:
    # diamond hit nodes plus every node falling inside any qualifying
    # locus expanded by flank_bp.  This mirrors the per-gene logic in
    # Hmmsearch.search() and lets us pull sequences straight from the NT
    # DB rather than relying on a pre-staged seq map in the hits DB.
    recipe = nt_db.get("getall:batches")
    if not recipe:
        printv(
            "ERROR: NT batches not found in sequences DB. Did Prepare run?",
            args.verbose,
            0,
        )
        return False
    recipe = recipe.split(",")

    needed_nodes = set()
    for _gene, raw_hits in transcripts_mapped_to:
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        for hit in diamond_hits:
            needed_nodes.add(hit.node)

        scaffold_hits = defaultdict(list)
        for hit in diamond_hits:
            meta = original_coords.get(str(hit.node))
            if meta is None:
                continue
            scaffold_hits[meta[0]].append((meta[1], hit.node, hit))

        loci = []
        for scaffold_id, hits_on_scaffold in scaffold_hits.items():
            hits_on_scaffold.sort(key=lambda x: (x[0], x[1]))
            locus_hits = [hits_on_scaffold[0][2]]
            locus_start = hits_on_scaffold[0][0]
            locus_end = hits_on_scaffold[0][0]
            for start_bp, _node_id, hit in hits_on_scaffold[1:]:
                if start_bp - locus_end <= args.max_intron_bp:
                    locus_end = max(locus_end, start_bp)
                    locus_hits.append(hit)
                else:
                    if _locus_qualifies_for_expansion(locus_hits):
                        loci.append((scaffold_id, locus_start, locus_end, locus_hits))
                    locus_hits = [hit]
                    locus_start = start_bp
                    locus_end = start_bp
            if _locus_qualifies_for_expansion(locus_hits):
                loci.append((scaffold_id, locus_start, locus_end, locus_hits))

        loci_scored = [(sum(h.score for h in locus[3]), locus) for locus in loci]
        loci_scored.sort(key=lambda x: x[0], reverse=True)
        loci = [locus for _score, locus in loci_scored[:args.max_loci_per_gene]]

        for scaffold_id, locus_start, locus_end, _locus_hits in loci:
            expanded_start = max(0, locus_start - args.flank_bp)
            expanded_end = locus_end + args.flank_bp
            for node_id in nodes_within_range(
                scaffold_index, scaffold_id, expanded_start, expanded_end,
            ):
                needed_nodes.add(node_id)

    seq_source = get_head_to_seq(nt_db, recipe, needed_nodes)
    del nt_db
    del needed_nodes

    hmm_output_folder = path.join(orthoset_root, "hmmsearch")

    # Reset HMM outputs when forcing overwrite or deep debug output.
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        makedirs(hmm_output_folder, exist_ok=True)

    aln_ref_location = top_dir(input_folder, args.orthoset)
    if not path.exists(aln_ref_location):
        orthoset_path = get_orthoset(args.orthoset_input, args.orthoset, input_folder)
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
        args.cluster_max_distance,
        args.force_rescue,
        args.table,
        scaffold_index,
        original_coords,
        args.max_intron_bp,
        args.flank_bp,
        args.max_loci_per_gene,
        seq_source,
    )

    printv("Running hmmsearch", args.verbose, 1)
    all_hits = []
    if args.processes <= 1:
        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        # Keep one in-process seq_source shared across workers.
        # Threaded fanout avoids process-level duplication of sequence memory.
        with ThreadPool(args.processes) as p:
            all_hits = p.starmap(hmmsearch_wrapper.search, transcripts_mapped_to)
    klog = ["Gene,Node,Frame,Info"]
    kick_log = ["Gene,Node,Frame,Info"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    all_rescued_uids = set()
    printv("Assigning genomic coords to hits", args.verbose, 1)

    for gene, hits, klogs, dkicks, rescued_uids in all_hits:
        if not gene:
            continue

        all_rescued_uids.update(rescued_uids)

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

    total_hmm_hits = sum(len(hits) for hits in gene_based_results.values())
    printv(f"Wrote {total_hmm_hits} hmmsearch hits across {len(diamond_genes)} genes", args.verbose)

    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    hits_db.batch_put_bytes({
        f"gethmmhits:{gene}".encode(): encoder.encode(hits)
        for gene, hits in gene_based_results.items()
    })

    hits_db.flush()

    if args.debug:
        log_dir = path.join(orthoset_root, "logs")
        makedirs(log_dir, exist_ok=True)
        if len(klog) > 1:
            with open(path.join(log_dir, "hmmsearch.log"), "w") as f:
                f.write("\n".join(klog))
        if len(kick_log) > 1:
            with open(path.join(log_dir, "hmmsearch_kick.log"), "w") as f:
                f.write("\n".join(kick_log))

        csv_lines = ["Gene,Node,Frame,Score,Evalue,Qstart,Qend,HmmStart,HmmEnd,Scaffold,GenomicStart,GenomicEnd,Strand,Source"]
        for gene, hits in gene_based_results.items():
            for hit in hits:
                source = "rescued" if hit.uid in all_rescued_uids else "hmm"
                csv_lines.append(
                    f"{hit.gene},{hit.node},{hit.frame},{hit.score},{hit.evalue},"
                    f"{hit.qstart},{hit.qend},{hit.hmm_start},{hit.hmm_end},"
                    f"{hit.parent},{hit.chomp_start},{hit.chomp_end},{hit.strand},{source}"
                )
        with open(path.join(log_dir, "hmmsearch_hits.csv"), "w") as f:
            f.write("\n".join(csv_lines))

    del hits_db
    printv(f"Done with {input_folder}. Took {tk.lap():.2f}s", args.verbose, 1)
    return True
