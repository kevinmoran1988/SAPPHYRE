"""Genomic translated HMM search in windowed (non-exhaustive) mode.

Runs BATH (bathsearch)against the
raw nucleotide sequence of nodes inside per-gene candidate loci. BATH replaces
the prior hmmbuild + hmmsearch pipeline.
"""

from bisect import bisect_left, bisect_right
import math
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove
from msgspec import json
from ..utils.core import logv, logerr, get_temp_dir, log_step, reset_lap
from ..utils.packed_coords import decode_coords
import wrap_rocks
from ..utils.common import (
    HITS_COMPRESSION_DEFAULT,
    decode_db,
    get_orthoset,
    hits_db_path,
    log_worker_errors,
    run_root,
    sequences_db_path,
    top_dir,
)
from ..utils.hmmsearch_utils import *
from ..genomic.diamond import ReporterHit as Hit
from ..utils.bhmm_cache import cache_dir
from ..utils.checkpoint import ensure_flat_available
from .exhaustive import _ScaffoldSeqs, scaffold_neighbour, search_in_processes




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
    return False


def _rank_loci(loci, max_loci):
    """Loci by total Diamond score: the top one always, the rest only if they qualify."""
    loci_scored = sorted(
        ((sum(h.score for h in locus[3]), locus) for locus in loci),
        key=lambda x: x[0], reverse=True,
    )
    return [
        locus for i, (_score, locus) in enumerate(loci_scored)
        if i == 0 or _locus_qualifies_for_expansion(locus[3])
    ][:max_loci]


def node_seq(scaffold_seqs, original_coords, node):
    """One window's own sequence, read from its scaffold."""
    meta = original_coords.get(str(node))
    if meta is None:
        return None
    return scaffold_seqs.get_slice(meta[0], meta[1], meta[2])


def add_new_result(
    map_full_sequence,
    gene,
    target_name,
    results,
    cluster_full,
    cluster_queries,
    source_clusters,
    scaffold_seqs,
    original_coords,
    parents,
    parents_done,
    passed_ids,
    output,
    hmm_log,
    hmm_log_template,
    debug,
    slice_meta=None,
):
    """Convert BATH bathsearch results into HmmHit records (windowed mode).

    BATH ali_from/ali_to are 1-based forward-strand coordinates; ali_from
    greater than ali_to indicates a reverse-strand hit.
    """
    # A locus record carries no node identity: resolve each hit back to the
    # window holding its start so everything below still keys on a node.
    meta = None if slice_meta is None else slice_meta.get(target_name)
    if meta is None:
        try:
            target_node = int(target_name)
        except ValueError:
            return
        raw = node_seq(scaffold_seqs, original_coords, target_node)
        if raw is None:
            return
        chomp_len = len(raw)
        in_cluster_full = target_node in cluster_full
    else:
        raw, coords, win_index = meta
        parent = coords[0]
        rec_start = coords[1]
        chomp_len = coords[4] + 1  # coords[4] is the record's last index
        target_node = None
        in_cluster_full = False

    for ali_from, ali_to, score, hmm_start, hmm_end, evalue in results:
        if meta is None:
            decoded = decode_bath_alignment(ali_from, ali_to, raw, chomp_len)
            if decoded is None:
                continue
            strand_sign, sequence, qstart, qend = decoded
        else:
            # Same arithmetic as decode_bath_alignment, then the record-relative
            # coords are rebased onto the window that owns the hit's start.
            if ali_from > ali_to:
                strand_sign, fwd_lo, fwd_hi = -1, ali_to - 1, ali_from
                qstart = chomp_len - ali_from - 1
                qend = chomp_len - ali_to
            else:
                strand_sign, fwd_lo, fwd_hi = 1, ali_from - 1, ali_to
                qstart = ali_from
                qend = ali_to + 1
            if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
                continue
            sequence = raw[fwd_lo:fwd_hi]
            if not sequence:
                continue
            if strand_sign < 0:
                sequence = bio_revcomp(sequence)
            if strand_sign < 0:
                g_start = (chomp_len - qend) + rec_start
                g_end = (chomp_len - qstart) + rec_start - 1
            else:
                g_start = qstart + rec_start
                g_end = qend + rec_start - 1
            target_node, _kids, win_start, win_len = attribute_to_window(
                win_index, parent, g_start, g_end
            )
            if target_node is None:
                continue
            if strand_sign < 0:
                qend = win_len - (g_start - win_start)
                qstart = win_len - (g_end + 1 - win_start)
            else:
                qstart = g_start - win_start
                qend = g_end + 1 - win_start
            in_cluster_full = target_node in cluster_full

        key = (target_node, strand_sign)

        if in_cluster_full:
            # Locus-expansion node: attribute via the locus's best query.
            strands_present = cluster_full[target_node]
            wanted = "+" if strand_sign > 0 else "-"
            if strands_present and wanted not in strands_present:
                # BATH found this strand but the locus only had diamond
                # evidence for the other strand; skip to mirror the
                # required_frames restriction the old pipeline enforced.
                continue
            cluster_range = source_clusters[target_node]
            cquery = cluster_queries[cluster_range]
            attributed_node = target_node
            out_gene = gene
            out_query = cquery
            where_from = "Cluster Full"
            log_this = True
        else:
            parent_hit = parents.get(key)
            if parent_hit is None:
                # Strand BATH reported wasn't in diamond's parent set for this
                # node. Fall back to attributing under the searched gene with
                # the node as its own query so we don't silently drop the hit
                # (mirrors the old children/shifted-frame rescue path).
                attributed_node = target_node
                out_gene = gene
                out_query = str(target_node)
                where_from = "BATH cross-strand"
                log_this = True
            else:
                attributed_node = parent_hit.node
                out_gene = parent_hit.gene
                out_query = parent_hit.query
                where_from = None
                log_this = False

        if map_full_sequence:
            node_raw = raw if meta is None else node_seq(
                scaffold_seqs, original_coords, target_node
            )
            if node_raw:
                sequence, qstart, qend = full_sequence_override(node_raw, strand_sign)

        passed_ids.add(attributed_node)
        parents_done.add(key)

        new_hit = HmmHit(
            node=attributed_node,
            score=score,
            frame=strand_sign,
            evalue=evalue,
            qstart=qstart,
            qend=qend,
            hmm_start=hmm_start,
            hmm_end=hmm_end,
            gene=out_gene,
            query=out_query,
            uid=None,
            seq=sequence,
        )
        if debug and log_this and where_from:
            hmm_log.append(
                hmm_log_template.format(
                    new_hit.gene, new_hit.node, new_hit.frame, where_from
                )
            )
        output.append(new_hit)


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
        scaffold_seqs=None,
        bhmm_folder=None,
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
            bhmm_folder (Any): bhmm cache folder; the built model is kept there for align to reuse.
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
        self.scaffold_seqs = scaffold_seqs
        self.bhmm_folder = bhmm_folder
        self.temp_dir = get_temp_dir()

    @log_worker_errors
    def search(self, gene, raw_hits):
        """Run bathsearch for one gene against the candidate-locus NT slice.

        BATH performs translated, frameshift-aware HMM search directly against
        raw NT, so we no longer enumerate frames per node or build a per-frame
        translated FASTA. Each candidate node contributes one record to the
        per-gene NT input file; bathsearch handles strand and frame internally.
        """
        diamond_hits = decode_db(raw_hits, list[Hit], f"gethits:{gene}", "Diamond")
        if diamond_hits is None:
            raise ValueError(f"Corrupt hit data for gene {gene!r}")
        logv(f"Processing: {gene}", level=2)
        this_tbl_output = path.join(self.hmm_output_folder, f"{gene}.bathtbl")

        parents = {}
        cluster_full = {}
        cluster_queries = {}
        source_clusters = {}
        nodes_in_gene = set()

        # Register diamond hits as parents keyed by (node, sign(frame)) so
        # BATH's strand-only attribution matches the diamond hits regardless
        # of which exact frame the original alignment used.
        for hit in diamond_hits:
            nodes_in_gene.add(hit.node)
            sign = 1 if hit.frame > 0 else -1
            key = (hit.node, sign)
            if key not in parents:
                parents[key] = hit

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
                    loci.append((scaffold_id, locus_start, locus_end, locus_hits, locus_strands))
                    locus_hits = [hit]
                    locus_start = start_bp
                    locus_end = start_bp
                    locus_strands = {strand}

            loci.append((scaffold_id, locus_start, locus_end, locus_hits, locus_strands))

        # Step 3: Rank loci by total Diamond score and keep the ones to expand
        loci = _rank_loci(loci, self.max_loci_per_gene)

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


        # One record per locus: separate windows cut any alignment longer
        # than the 249bp overlap, leaving merge_hits to rebuild it.
        slice_meta = {}
        for scaffold, runs in merge_node_runs(nodes_in_gene, self.original_coords).items():
            for start, end, spans in runs:
                seq = self.scaffold_seqs.get_slice(scaffold, start, end)
                if not seq:
                    continue
                coords = (scaffold, start, start + len(seq) - 1,
                          self.original_coords[str(spans[0][2])][3], len(seq) - 1)
                slice_meta[f"{scaffold}|{start}"] = (seq, coords, {scaffold: spans})

        aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa")
        if not path.exists(aln_file):
            aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa.gz")
        output = []
        parents_done = set()
        passed_ids = set()
        hmm_log = []
        hmm_log_template = "{},{},{},{}"
        queries = None
        # Reuse prior bathsearch results when possible.
        if (
            self.debug <= 2
            and not self.overwrite
            and (path.exists(this_tbl_output + ".gz") or path.exists(this_tbl_output))
        ):
            queries = get_bath_results(this_tbl_output)
            # A table from another mode names records this search lacks.
            if queries and not all(t in slice_meta for t, _r in queries):
                queries = None

        if queries is None:
            # Build the per-gene NT FASTA: one record per candidate node,
            # named by the bare node id. BATH handles 6-frame translation.
            keep_input = self.debug > 2
            if keep_input:
                nt_in_path = path.join(self.hmm_output_folder, f"{gene}_input.fa")
            else:
                nt_tmp = NamedTemporaryFile(
                    dir=self.temp_dir, suffix=".nt.fa", delete=False
                )
                nt_in_path = nt_tmp.name
                nt_tmp.close()

            wrote_any = False
            try:
                with open(nt_in_path, "wb") as fp:
                    for name, (seq, _coords, _spans) in slice_meta.items():
                        fp.write(f">{name}\n{seq}\n".encode())
                        wrote_any = True

                if not wrote_any:
                    return gene, [], [], [], set()

                run_bath(gene, aln_file, nt_in_path, this_tbl_output, self.table,
                         self.debug, self.hmm_output_folder, self.temp_dir,
                         self.bhmm_folder)
            finally:
                if not keep_input and path.exists(nt_in_path):
                    remove(nt_in_path)

        if self.debug > 2:
            return "", [], [], [], set()

        if queries is None:
            queries = get_bath_results(this_tbl_output)

        for target_name, results in (queries or []):
            add_new_result(
                self.map_full_sequence,
                gene,
                target_name,
                results,
                cluster_full,
                cluster_queries,
                source_clusters,
                self.scaffold_seqs,
                self.original_coords,
                parents,
                parents_done,
                passed_ids,
                output,
                hmm_log,
                hmm_log_template,
                self.debug,
                slice_meta,
            )

        diamond_kicks = []
        rescued_indices = []
        sorted_passed_ids = sorted(passed_ids)
        # the gene's BATH hits: a diamond hit they already cover is the same locus on an overlapping window
        covered = covered_spans(output, self.original_coords)
        for hit in diamond_hits:
            hit_sign = 1 if hit.frame > 0 else -1
            if (hit.node, hit_sign) not in parents_done:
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
                        # Node IDs run on across scaffold ends: the neighbour must share the scaffold.
                        near = scaffold_neighbour(sorted_passed_ids, this_id,
                                                  self.cluster_max_distance, self.original_coords)
                        if near is not None:
                            neighbour = str(near)
                            has_neighbour = True

                    if has_neighbour:
                        logv(f"Rescued {hit.node}", level=2)

                        seq = node_seq(
                            self.scaffold_seqs, self.original_coords, hit.node
                        )
                        if seq is None:
                            continue

                        if hit.frame < 0:
                            new_start = hit.qend
                            new_start = len(seq) - 2 - new_start
                            new_end = new_start + len(hit.seq)
                        else:
                            new_start = hit.qstart
                            new_end = new_start + len(hit.seq)

                        meta = self.original_coords.get(str(hit.node))
                        if meta is not None and rescue_is_covered(meta, hit.frame, new_start, new_end, covered):
                            if self.debug:
                                hmm_log.append(
                                    hmm_log_template.format(
                                        hit.gene,
                                        hit.node,
                                        hit.frame,
                                        f"Not rescued: covered by HMM hits. Evalue: {hit.evalue}",
                                    )
                                )
                            continue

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
                        parents_done.add((hit.node, hit_sign))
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

    logv(f"Processing {input_folder}")
    orthoset_root = run_root(input_folder, args.orthoset)
    hits_db_loc = hits_db_path(input_folder, args.orthoset)

    if not path.exists(hits_db_loc):
        logerr(f"Hits database not found at {hits_db_loc}. Please make sure Diamond has run for this taxa.")
        return False

    hits_db = wrap_rocks.RocksDB(
        hits_db_loc,
        compression=getattr(args, "hits_compression", HITS_COMPRESSION_DEFAULT),
    )
    # Hmmsearch rewrites these hits every run, so skip the WAL (~3x faster
    # writes); close() still flushes the memtable to SST.
    hits_db.disable_wal()
    nt_db_path = sequences_db_path(input_folder)
    nt_db = wrap_rocks.RocksDB(nt_db_path, read_only=True)

    reset_lap()
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)

    if diamond_genes is None:
        return False

    logv(f"Found {len(diamond_genes)} genes with diamond hits")

    transcripts_mapped_to.reverse()

    map_full_sequence = args.map_full_seq

    # Load original_coords first — needed for scaffold index and coordinate assignment
    original_coords = {}
    raw_data = nt_db.get_bytes("getall:original_coords")
    if raw_data:
        original_coords = decode_coords(
            raw_data, dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )
    # Loci are read from the scaffold lazily, so the handle stays open.
    scaffold_seqs = _ScaffoldSeqs(nt_db)

    # Build scaffold index: scaffold_id -> sorted list of (start_bp, node_id)
    scaffold_index = defaultdict(list)
    for node_str, coords in original_coords.items():
        scaffold_id = coords[0]
        start_bp = coords[1]
        scaffold_index[scaffold_id].append((start_bp, int(node_str)))
    for scaffold_id in scaffold_index:
        scaffold_index[scaffold_id].sort()
    scaffold_index = dict(scaffold_index)

    hmm_output_folder = path.join(orthoset_root, "hmmsearch")

    # Reset HMM outputs when forcing overwrite or deep debug output.
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    else:
        ensure_flat_available(hmm_output_folder)
    if not path.exists(hmm_output_folder):
        makedirs(hmm_output_folder, exist_ok=True)
    ensure_flat_available(cache_dir(orthoset_root))

    aln_ref_location = top_dir(input_folder, args.orthoset)
    ensure_flat_available(aln_ref_location)
    if not path.exists(aln_ref_location):
        orthoset_path = get_orthoset(args.orthoset_input, args.orthoset, input_folder)
        aln_ref_location = None
        for ortho_path in ["final", "cleaned", "trimmed", "aln"]:
            if path.exists(path.join(orthoset_path, ortho_path)):
                aln_ref_location = path.join(orthoset_path, ortho_path)
                break
    if aln_ref_location is None:
        logv("ERROR: Could not find alignment reference", level=0)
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
        scaffold_seqs,
        cache_dir(orthoset_root),
    )

    logv("Running bathsearch")
    all_hits = []
    if args.processes <= 1:
        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        def worker_setup(wrapper, db):
            wrapper.scaffold_seqs = _ScaffoldSeqs(db)

        all_hits = search_in_processes(
            hmmsearch_wrapper, nt_db_path, worker_setup,
            transcripts_mapped_to, args.processes,
        )
    nt_db.close()
    klog = ["Gene,Node,Frame,Info"]
    kick_log = ["Gene,Node,Frame,Info"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    all_rescued_uids = set()
    logv("Assigning genomic coords to hits")

    assign_genomic_coords(all_hits, original_coords, gene_based_results, klog, kick_log, all_rescued_uids)

    total_hmm_hits = sum(len(hits) for hits in gene_based_results.values())
    logv(f"Wrote {total_hmm_hits} hmmsearch hits across {len(diamond_genes)} genes")

    logv("Writing results to db")
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    # No flush() here: close() below flushes the memtable to SST, and flush()
    # additionally runs an unbounded wait_for_compact drain for no durability
    # benefit. Compaction never changes key->value, so results are unaffected.
    if args.debug:
        write_hmm_debug_logs(orthoset_root, gene_based_results, klog, kick_log, all_rescued_uids)

    hits_db.close()
    log_step(f"Done with {input_folder}.", lap=True)
    return True
