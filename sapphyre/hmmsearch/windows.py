"""Genomic translated HMM search in windowed (non-exhaustive) mode.

Runs BATH (bathsearch) with frameshift-aware translated alignment against the
raw nucleotide sequence of nodes inside per-gene candidate loci. BATH replaces
the prior hmmbuild + hmmsearch pipeline because hmmsearch on per-frame
translations cannot bridge a real exon that crosses a frame change or a
single-base indel, whereas BATH's translated HMM search models frameshifts
directly.
"""

from bisect import bisect_left, bisect_right
from time import time
import math
import subprocess
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import devnull, makedirs, path, remove
from multiprocessing.pool import ThreadPool
from msgspec import json
from sapphyre_tools import bio_revcomp
from ..utils.core import printv, get_temp_dir
import wrap_rocks
from ..utils.common import (
    get_node_to_seq,
    get_orthoset,
    hits_db_path,
    run_root,
    sequences_db_path,
    top_dir,
)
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
    target_name,
    results,
    cluster_full,
    cluster_queries,
    source_clusters,
    nt_seq_cache,
    parents,
    parents_done,
    passed_ids,
    output,
    hmm_log,
    hmm_log_template,
    debug,
):
    """Convert BATH bathsearch results into HmmHit records (windowed mode).

    BATH abstracts the codon frame internally (it can bridge frameshifts within
    one alignment), so hits are attributed by strand only. The `frame` field on
    HmmHit is collapsed to +1/-1; parent attribution from diamond is matched on
    (node, sign(frame)) instead of the exact signed frame the prior hmmsearch
    pipeline produced. cluster_full nodes still attribute through
    cluster_queries[source_clusters[node]].

    BATH ali_from/ali_to are 1-based forward-strand coordinates; ali_from
    greater than ali_to indicates a reverse-strand hit.
    """
    try:
        target_node = int(target_name)
    except ValueError:
        return

    raw = nt_seq_cache.get(str(target_node))
    if raw is None:
        return
    chomp_len = len(raw)

    in_cluster_full = target_node in cluster_full

    for ali_from, ali_to, score, hmm_start, hmm_end, evalue, cigar in results:
        if ali_from > ali_to:
            strand_sign = -1
            fwd_lo = ali_to - 1
            fwd_hi = ali_from
            if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
                continue
            target_nt = bio_revcomp(raw[fwd_lo:fwd_hi])
            qstart = chomp_len - ali_from
            qend = chomp_len - ali_to + 1
        else:
            strand_sign = 1
            qstart = ali_from - 1
            qend = ali_to
            if qstart < 0 or qend > chomp_len or qstart >= qend:
                continue
            target_nt = raw[qstart:qend]

        if not target_nt:
            continue

        # With --cigar, walk BATH's CIGAR to drop F (spurious frameshift
        # insertion nt) and pad B/D as N so the result is a clean
        # codon-aligned ORF whose naive translation matches BATH's inferred
        # protein. Without CIGAR fall back to a raw slice + trailing trim.
        if cigar:
            sequence = cigar_clean_slice(target_nt, cigar)
        else:
            sequence = target_nt
            extra = len(sequence) % 3
            if extra:
                sequence = sequence[:-extra]
        if not sequence:
            continue
        qend = qstart + len(sequence)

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
            full_seq = raw if strand_sign > 0 else bio_revcomp(raw)
            if len(full_seq) % 3 != 0:
                full_seq += "N" * (3 - len(full_seq) % 3)
            sequence = full_seq
            qstart = 0
            qend = len(full_seq)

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
        """Run bathsearch for one gene against the candidate-locus NT slice.

        BATH performs translated, frameshift-aware HMM search directly against
        raw NT, so we no longer enumerate frames per node or build a per-frame
        translated FASTA. Each candidate node contributes one record to the
        per-gene NT input file; bathsearch handles strand and frame internally.
        """
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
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

        # Look up all node sequences from preloaded seq_source (decoded once).
        nt_seq_cache = {}
        for node in nodes_in_gene:
            seq = self.seq_source.get(node)
            if seq is not None and isinstance(seq, bytes):
                seq = seq.decode()
            nt_seq_cache[str(node)] = seq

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
                    for node in nodes_in_gene:
                        seq = nt_seq_cache.get(str(node))
                        if not seq:
                            continue
                        fp.write(f">{node}\n{seq}\n".encode())
                        wrote_any = True

                if not wrote_any:
                    return gene, [], [], [], set()

                with NamedTemporaryFile(
                    dir=self.temp_dir, suffix=".bhmm", delete=False
                ) as bhmm_temp_file:
                    bhmm_path = bhmm_temp_file.name
                with NamedTemporaryFile(
                    dir=self.temp_dir, suffix=".hmm", delete=False
                ) as hmm_temp_file:
                    hmm_path = hmm_temp_file.name
                try:
                    # bathbuild v2.0.0-rc1 has a parser regression on
                    # aligned-FASTA input (misreads single MSA as multi-MSA).
                    # Workaround: build with HMMER3's hmmbuild then bathconvert
                    # to BATH's .bhmm format. Codon table is applied at convert.
                    hbuild = ["hmmbuild", "--amino", "-n", gene, hmm_path, aln_file]
                    try:
                        subprocess.run(
                            hbuild,
                            stdout=subprocess.DEVNULL,
                            stderr=subprocess.PIPE,
                            check=True,
                        )
                    except subprocess.CalledProcessError as e:
                        stderr_txt = (e.stderr or b"").decode(errors="replace").strip()
                        raise RuntimeError(
                            f"hmmbuild failed with code {e.returncode} for {gene}\n"
                            f"command: {' '.join(hbuild)}\n"
                            f"stderr:\n{stderr_txt}"
                        ) from e

                    bconvert = ["bathconvert"]
                    if self.table and self.table != 1:
                        bconvert += ["--ct", str(self.table)]
                    bconvert += [bhmm_path, hmm_path]
                    try:
                        subprocess.run(
                            bconvert,
                            stdout=subprocess.DEVNULL,
                            stderr=subprocess.PIPE,
                            check=True,
                        )
                    except subprocess.CalledProcessError as e:
                        stderr_txt = (e.stderr or b"").decode(errors="replace").strip()
                        raise RuntimeError(
                            f"bathconvert failed with code {e.returncode} for {gene}\n"
                            f"command: {' '.join(bconvert)}\n"
                            f"stderr:\n{stderr_txt}"
                        ) from e

                    main_out = devnull
                    if self.debug > 2:
                        main_out = path.join(self.hmm_output_folder, f"{gene}.bathout")
                    bsearch = [
                        "bathsearch",
                        "--cpu",
                        "1",
                        "--fs",
                        "--cigar",
                        "--tblout",
                        this_tbl_output,
                        "-o",
                        main_out,
                        bhmm_path,
                        nt_in_path,
                    ]
                    try:
                        subprocess.run(
                            bsearch,
                            stdout=subprocess.DEVNULL,
                            stderr=subprocess.PIPE,
                            check=True,
                        )
                    except subprocess.CalledProcessError as e:
                        stderr_txt = (e.stderr or b"").decode(errors="replace").strip()
                        raise RuntimeError(
                            f"bathsearch failed with code {e.returncode} for {gene}\n"
                            f"command: {' '.join(bsearch)}\n"
                            f"stderr:\n{stderr_txt}"
                        ) from e
                finally:
                    if path.exists(bhmm_path):
                        remove(bhmm_path)
                    if path.exists(hmm_path):
                        remove(hmm_path)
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
                nt_seq_cache,
                parents,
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

    # Preload the filtered sequence map by re-reading nt_db and filtering
    # against the header list persisted by Diamond.
    seq_source = get_node_to_seq(hits_db, nt_db)

    # Load original_coords first — needed for scaffold index and coordinate assignment
    original_coords = {}
    raw_data = nt_db.get("getall:original_coords")
    if raw_data:
        original_coords = json.decode(
            raw_data, type=dict[str, tuple[str, int, int, int, int]]
        )
    del nt_db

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

    printv("Running bathsearch", args.verbose, 1)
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
