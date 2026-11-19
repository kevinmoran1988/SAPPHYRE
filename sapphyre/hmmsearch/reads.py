"""Reads-mode translated HMM search.

Runs BATH (bathsearch) against the raw nucleotide sequence of each
DIAMOND-hit read. BATH replaces the prior hmmbuild + per-frame
translated hmmsearch pipeline. With BATH's internal 6-frame, frameshift-
aware translation, we no longer enumerate per-frame query slices; each
diamond slice of a read (overlapping slices merged) is one NT record named
``{node}_{offset}``, and BATH discovers the framing.

Unlike the genomic paths (exhaustive / windows), reads-mode hits carry
no scaffold / chomp metadata — there's no genomic coordinate mapping in
main(). Per-node sequences are sourced from the diamond hit objects
themselves (via ``hit.seq``).
"""
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove
from multiprocessing import Pool, get_context
from wrap_rocks import RocksDB
from msgspec import json
from sapphyre_tools import bio_revcomp
from ..utils.common import (
    HITS_COMPRESSION_DEFAULT,
    decode_db,
    hits_db_path,
    log_worker_errors,
    run_root,
    top_dir,
)
from ..utils.core import logv, logerr, get_temp_dir, log_step, reset_lap
from ..utils.hmmsearch_utils import *
from ..utils.common import get_overlap_amount, get_score_difference
from ..reads.diamond import ReporterHit as Hit
from ..utils.bhmm_cache import cache_dir, prepare as prepare_bhmm
from ..utils.checkpoint import ensure_flat_available, seal_flat_folders


def _node_segments(hits_for_node):
    """(read offset, read-forward NT) of each diamond slice of one read, overlapping slices merged."""
    segs = []
    for h in sorted(hits_for_node, key=lambda h: min(h.qstart, h.qend)):
        seq = h.seq.decode() if isinstance(h.seq, bytes) else h.seq
        fwd = seq if h.frame > 0 else bio_revcomp(seq)
        lo = min(h.qstart, h.qend) - 1
        if segs and lo <= segs[-1][0] + len(segs[-1][1]):
            off, s = segs[-1]
            segs[-1] = (off, s + fwd[off + len(s) - lo:])
        else:
            segs.append((lo, fwd))
    return segs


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
    output,
):
    """Convert BATH bathsearch results into HmmHit records for reads mode.

    BATH ali_from/ali_to are 1-based forward-strand coordinates relative to
    the canonical forward read NT we provided as input; ali_from greater
    than ali_to indicates a reverse-strand hit. Reads-mode has no chomp
    math: qstart/qend are read positions, the record's offset plus the
    input-NT positions.
    """
    node_part, _, offset = target_name.partition("_")
    try:
        target_node = int(node_part)
        offset = int(offset) if offset else 0
    except ValueError:
        return

    raw = node_to_seq.get(target_name)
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
            sequence, qstart, qend = full_sequence_override(raw, strand_sign)
        else:
            qstart = offset + fwd_lo
            qend = offset + fwd_hi

        parents_done.add((target_name, strand_sign))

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


_SEARCH_JOBS = None
_SEARCHER = None

MULTI_FILTER_MIN_PARALLEL = 256


@log_worker_errors
def _search_job(index):
    """Run bathsearch for one gene. Runs in a forked search worker."""
    return _SEARCHER.search(*_SEARCH_JOBS[index])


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
        bhmm_folder=None,
        min_orf=None,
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
            table (int): NCBI translation table ID, passed to ``bathbuild`` and ``bathsearch`` as ``--ct``.
            bhmm_folder (Any): bhmm cache folder; the built model is kept there for align to reuse.
            min_orf (int | None): bathsearch ``-l``, shortest ORF in amino acids; None keeps BATH's default.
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
        self.bhmm_folder = bhmm_folder
        self.min_orf = min_orf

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
        diamond_hits = decode_db(raw_hits, list[Hit], f"gethits:{gene}", "Diamond")
        if diamond_hits is None:
            raise ValueError(f"Corrupt hit data for gene {gene!r}")
        logv(f"Processing: {gene}", level=2)
        this_tbl_output = path.join(self.hmm_output_folder, f"{gene}.bathtbl")

        # Group diamond hits by node so we can pick one canonical forward
        # seq per node, and register (node, sign(frame)) → parent attribution
        # for BATH's strand-keyed output.
        hits_by_node = defaultdict(list)
        for hit in diamond_hits:
            hits_by_node[hit.node].append(hit)

        node_to_seq = {}
        record_of = {}
        parents = {}
        for node, hit_list in hits_by_node.items():
            if all(h.seq and len(h.seq) == abs(h.qend - h.qstart) + 1 for h in hit_list):
                # every hit carries its diamond slice: search each slice, in read coordinates
                segs = _node_segments(hit_list)
                for off, seq in segs:
                    node_to_seq[f"{node}_{off}"] = seq
                for hit in hit_list:
                    lo = min(hit.qstart, hit.qend) - 1
                    off = next(o for o, s in segs if o <= lo < o + len(s))
                    record_of[id(hit)] = f"{node}_{off}"
            else:
                # -mfs: the hits carry the whole read
                canon = _canonical_node_seq(hit_list)
                if canon is None:
                    continue
                node_to_seq[str(node)] = canon
                for hit in hit_list:
                    record_of[id(hit)] = str(node)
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
            # a table written before records were per slice names records this search lacks
            if queries and not all(t in node_to_seq for t, _r in queries):
                queries = None

        if queries is None:
            # Build the per-gene NT FASTA: one record per diamond slice,
            # named {node}_{offset}. BATH handles 6-frame translation.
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
                    for name, seq in node_to_seq.items():
                        if not seq:
                            continue
                        fp.write(f">{name}\n{seq}\n".encode())
                        wrote_any = True

                if not wrote_any:
                    return gene, [], [], []

                run_bath(gene, aln_file, nt_in_path, this_tbl_output, self.table,
                         self.debug, self.hmm_output_folder, get_temp_dir(),
                         self.bhmm_folder, min_orf=self.min_orf)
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
                output,
            )

        diamond_kicks = []
        for hit in diamond_hits:
            hit_sign = 1 if hit.frame > 0 else -1
            if (record_of.get(id(hit)), hit_sign) not in parents_done:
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


def _multi_filter_jobs(header_based_results, debug, keep_all_mappings):
    """Reads hitting several genes, for the multi filter; none when every mapping is kept."""
    if keep_all_mappings:
        return []
    jobs = []
    for hits in header_based_results.values():
        genes_present = {hit.gene for hit in hits}
        if len(genes_present) > 1:
            jobs.append((hits, debug, genes_present))
    return jobs


@log_worker_errors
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
        # Skip if master and candidate are internal hits:
        if master.gene == candidate.gene:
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
    """Run the reads entry point, then reseal the flat folders."""
    result = _main(args)
    seal_flat_folders(run_root(args.INPUT, args.orthoset))
    return result


def _main(args):
    """Run the reads entry point.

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

    hits_db = RocksDB(
        hits_db_loc,
        compression=getattr(args, "hits_compression", HITS_COMPRESSION_DEFAULT),
    )
    # Hmmsearch rewrites these hits every run, so skip the WAL (~3x faster
    # writes); close() still flushes the memtable to SST.
    hits_db.disable_wal()

    reset_lap()
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)

    if diamond_genes is None:
        return False

    transcripts_mapped_to.reverse()
    map_full_sequence = args.map_full_seq
    hmm_output_folder = path.join(orthoset_root, "hmmsearch")

    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    else:
        ensure_flat_available(hmm_output_folder)
    if not path.exists(hmm_output_folder):
        makedirs(hmm_output_folder, exist_ok=True)
    prepare_bhmm(cache_dir(orthoset_root), getattr(args, "bhmm_cache", None))

    aln_ref_location = top_dir(input_folder, args.orthoset)
    ensure_flat_available(aln_ref_location)
    if not path.exists(aln_ref_location):
        orthoset_path = path.join(args.orthoset_input, args.orthoset)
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
        args.force_rescue,
        args.table,
        cache_dir(orthoset_root),
        getattr(args, "bath_min_orf", None),
    )

    logv("Running bathsearch")
    all_hits = []
    if args.processes <= 1:
        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        # Forked after the jobs exist, so workers inherit them and the dispatch
        # carries only an index. The manager queue this replaces pushed every job
        # in and every hit back out through a broker process -- two pickle hops
        # each way for 1.4M hits.
        global _SEARCH_JOBS, _SEARCHER
        _SEARCH_JOBS = transcripts_mapped_to
        _SEARCHER = hmmsearch_wrapper
        try:
            with get_context("fork").Pool(args.processes) as p:
                all_hits = list(
                    p.imap(_search_job, range(len(transcripts_mapped_to)), chunksize=1)
                )
        finally:
            _SEARCH_JOBS = None
            _SEARCHER = None

    logv("Running miniscule score filter")

    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    multi_causing_log = ["Gene,Node,Frame,Evalue,Master Gene"]
    header_based_results = defaultdict(list)
    gene_based_results = {gene: [] for gene in diamond_genes}
    logv("Processing results")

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

    multi_filter_args = _multi_filter_jobs(
        header_based_results, args.debug, args.keep_all_mappings,
    )

    del header_based_results
    if args.processes <= 1 or len(multi_filter_args) < MULTI_FILTER_MIN_PARALLEL:
        result = [
            reads_miniscule_multi_filter(hits, debug, genes_present)
            for hits, debug, genes_present in multi_filter_args
        ]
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

    logv(f"Kicked {mkicks} hits due to multi-filter.")

    logv("Writing results to db")
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.close()  # flushes then releases the handle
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

    log_step(f"Done with {input_folder}.", lap=True)
    return True
