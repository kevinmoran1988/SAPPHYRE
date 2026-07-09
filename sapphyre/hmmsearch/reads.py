"""Reads-mode translated HMM search.

Runs BATH (bathsearch) against the raw nucleotide sequence of each
DIAMOND-hit read. BATH replaces the prior hmmbuild + per-frame
translated hmmsearch pipeline. With BATH's internal 6-frame, frameshift-
aware translation, we no longer enumerate per-frame query slices; each
read contributes one NT record and BATH discovers the framing.

Unlike the genomic paths (exhaustive / windows), reads-mode hits carry
no scaffold / chomp metadata — there's no genomic coordinate mapping in
main(). Per-node sequences are sourced from the diamond hit objects
themselves (via ``hit.seq``).
"""
from time import time
import subprocess
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import devnull, makedirs, path, remove, system
from multiprocessing import Manager, Pool
from wrap_rocks import RocksDB
from msgspec import json
from sapphyre_tools import bio_revcomp, get_overlap
from ..utils.common import (
    hits_db_path,
    run_root,
    top_dir,
)
from ..utils.core import printv, get_temp_dir, iter_queue
from ..utils.hmmsearch_utils import *
from ..reads.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode
from ..utils.checkpoint import ensure_flat_available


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


def _canonical_node_seq(hits_for_node):
    """Return one node's read NT in canonical forward orientation.

    Diamond +frame hits' ``seq`` is already in the read's forward direction;
    -frame hits' ``seq`` is the revcomp of the same read. We prefer a
    +frame hit's seq verbatim; failing that, revcomp a -frame hit's seq so
    BATH receives a consistent forward-orientation input per node.
    Returns ``None`` if no usable seq is found.
    """
    pos_seq = None
    neg_seq = None
    fallback = None
    for h in hits_for_node:
        if not h.seq:
            continue
        seq = h.seq.decode() if isinstance(h.seq, bytes) else h.seq
        if h.frame > 0 and pos_seq is None:
            pos_seq = seq
        elif h.frame < 0 and neg_seq is None:
            neg_seq = seq
        elif fallback is None:
            fallback = seq
    if pos_seq is not None:
        return pos_seq
    if neg_seq is not None:
        return bio_revcomp(neg_seq)
    return fallback


def add_new_result(
    map_full_sequence,
    gene,
    target_name,
    results,
    node_to_seq,
    parents,
    parents_done,
    passed_ids,
    output,
):
    """Convert BATH bathsearch results into HmmHit records for reads mode.

    BATH ali_from/ali_to are 1-based forward-strand coordinates relative to
    the canonical forward read NT we provided as input; ali_from greater
    than ali_to indicates a reverse-strand hit. Reads-mode has no chomp
    math, so qstart/qend are just the input-NT positions of the slice.
    """
    try:
        target_node = int(target_name)
    except ValueError:
        return

    raw = node_to_seq.get(target_node)
    if raw is None:
        return
    chomp_len = len(raw)

    for ali_from, ali_to, score, hmm_start, hmm_end, evalue in results:
        if ali_from > ali_to:
            strand_sign = -1
            fwd_lo = ali_to - 1
            fwd_hi = ali_from
            if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
                continue
            sequence = bio_revcomp(raw[fwd_lo:fwd_hi])
        else:
            strand_sign = 1
            fwd_lo = ali_from - 1
            fwd_hi = ali_to
            if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
                continue
            sequence = raw[fwd_lo:fwd_hi]

        if not sequence:
            continue

        parent_hit = parents.get((target_node, strand_sign))
        if parent_hit is not None:
            frame = parent_hit.frame
            out_gene = parent_hit.gene
            out_query = parent_hit.query
        else:
            # BATH reported a strand diamond didn't have a parent for;
            # attribute under the searched gene so the hit isn't silently
            # dropped (mirrors the windows.py cross-strand fallback).
            frame = strand_sign
            out_gene = gene
            out_query = str(target_node)

        if map_full_sequence:
            full_seq = raw if strand_sign > 0 else bio_revcomp(raw)
            if len(full_seq) % 3 != 0:
                full_seq += "N" * (3 - len(full_seq) % 3)
            sequence = full_seq
            qstart = 0
            qend = len(full_seq)
        else:
            qstart = fwd_lo
            qend = fwd_hi

        passed_ids.add(target_node)
        parents_done.add((target_node, strand_sign))

        output.append(HmmHit(
            node=target_node,
            score=score,
            frame=frame,
            evalue=evalue,
            qstart=qstart,
            qend=qend,
            hmm_start=hmm_start,
            hmm_end=hmm_end,
            gene=out_gene,
            query=out_query,
            uid=None,
            seq=sequence,
        ))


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
        force,
        table,
    ):
        """Initialize a search runner with configuration and dependencies.

        Args:
        ----
            map_full_sequence (Any): Whether to emit full NT sequences instead of sliced hit windows.
            hmm_output_folder (Any): Directory containing bathsearch output.
            aln_ref_location (Any): Value for aln ref location.
            overwrite (Any): Whether to overwrite existing outputs.
            debug (Any): Debug level.
            verbose (Any): Verbosity level.
            evalue_threshold (Any): Threshold used for evalue threshold.
            force (Any): Whether to force rerun even when cached output exists.
            table (int): NCBI translation table ID, applied at ``bathconvert``.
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
        """Run bathsearch for one gene's DIAMOND hits.

        BATH does translated, frameshift-aware HMM search directly against
        raw NT, so we no longer enumerate frames per read or build a
        translated FASTA. Each diamond-hit node contributes one NT record
        (in canonical forward orientation); bathsearch handles strand and
        frame internally.

        Args:
        ----
            gene (Any): Gene identifier.
            raw_hits (Any): Serialized DIAMOND hit payload for one gene.
        Returns:
        -------
            Any: (gene, output, hmm_log, diamond_kicks).
        """
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
        this_tbl_output = path.join(self.hmm_output_folder, f"{gene}.bathtbl")

        # Group diamond hits by node so we can pick one canonical forward
        # seq per node, and register (node, sign(frame)) → parent attribution
        # for BATH's strand-keyed output.
        hits_by_node = defaultdict(list)
        for hit in diamond_hits:
            hits_by_node[hit.node].append(hit)

        node_to_seq = {}
        parents = {}
        for node, hit_list in hits_by_node.items():
            canon = _canonical_node_seq(hit_list)
            if canon is None:
                continue
            node_to_seq[node] = canon
            for hit in hit_list:
                sign = 1 if hit.frame > 0 else -1
                key = (node, sign)
                if key not in parents:
                    parents[key] = hit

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
            # Build the per-gene NT FASTA: one record per node, named by
            # the bare node id. BATH handles 6-frame translation.
            keep_input = self.debug > 2
            if keep_input:
                nt_in_path = path.join(self.hmm_output_folder, f"{gene}_input.fa")
            else:
                nt_tmp = NamedTemporaryFile(
                    dir=get_temp_dir(), suffix=".nt.fa", delete=False,
                )
                nt_in_path = nt_tmp.name
                nt_tmp.close()

            wrote_any = False
            try:
                with open(nt_in_path, "wb") as fp:
                    for node, seq in node_to_seq.items():
                        if not seq:
                            continue
                        fp.write(f">{node}\n{seq}\n".encode())
                        wrote_any = True

                if not wrote_any:
                    return gene, [], [], []

                with NamedTemporaryFile(
                    dir=get_temp_dir(), suffix=".bhmm", delete=False
                ) as bhmm_temp_file:
                    bhmm_path = bhmm_temp_file.name
                with NamedTemporaryFile(
                    dir=get_temp_dir(), suffix=".hmm", delete=False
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
            return "", [], [], []

        if queries is None:
            queries = get_bath_results(this_tbl_output)

        for target_name, results in (queries or []):
            add_new_result(
                self.map_full_sequence,
                gene,
                target_name,
                results,
                node_to_seq,
                parents,
                parents_done,
                passed_ids,
                output,
            )

        diamond_kicks = []
        for hit in diamond_hits:
            hit_sign = 1 if hit.frame > 0 else -1
            if (hit.node, hit_sign) not in parents_done:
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

        return gene, output, hmm_log, diamond_kicks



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

    orthoset_root = run_root(input_folder, args.orthoset)
    hits_db_loc = hits_db_path(input_folder, args.orthoset)

    if not path.exists(hits_db_loc):
        printv(
            "Could not find hits database. Either your dataset is corrupt or Diamond has failed to run.",
            args.verbose,
            0,
        )
        raise FileNotFoundError(hits_db_loc)

    hits_db = RocksDB(hits_db_loc)

    tk = TimeKeeper(KeeperMode.DIRECT)
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)

    if diamond_genes is None:
        return False

    transcripts_mapped_to.reverse()
    map_full_sequence = args.map_full_sequence
    hmm_output_folder = path.join(orthoset_root, "hmmsearch")

    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    else:
        ensure_flat_available(hmm_output_folder)
    if not path.exists(hmm_output_folder):
        system(f"mkdir {hmm_output_folder}")

    aln_ref_location = top_dir(input_folder, args.orthoset)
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
        args.force_rescue,
        args.table,
    )

    printv("Running bathsearch", args.verbose, 1)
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

    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    multi_causing_log = ["Gene,Node,Frame,Evalue,Master Gene"]
    header_based_results = defaultdict(list)
    gene_based_results = {gene: [] for gene in diamond_genes}
    printv("Processing results", args.verbose, 1)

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
        hmm_log_dir = path.join(orthoset_root, "logs")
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
