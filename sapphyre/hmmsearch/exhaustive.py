"""Genomic hmmsearch in exhaustive mode (full search space)."""

from bisect import bisect_left
from time import time
import math
import subprocess
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove, system
from multiprocessing.pool import ThreadPool
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp, translate
from ..utils.core import printv, get_temp_dir
from ..utils.common import (
    get_orthoset,
    hits_db_path,
    run_root,
    sequences_db_path,
    top_dir,
    trim_to_codon,
)
from ..utils.diamond_utils import NodeWindow, get_head_to_seq
from ..utils.hmmsearch_utils import *
from ..genomic.diamond import ReporterHit as Hit
from ..utils.timekeeper import TimeKeeper, KeeperMode


def _build_all_nodes_aa(out_path, seq_source, table=1):
    """Write 6-frame translated AA FASTA for every node, in-process via sapphyre_tools.translate.

    Replaces the previous fastatranslate subprocess pipeline (write nt fasta →
    fastatranslate → re-parse → rewrite headers) with a single pass that
    translates each frame in Rust and writes directly to the output file.
    """
    with open(out_path, "wb") as out_fp:
        for node, seq in seq_source.items():
            if isinstance(seq, bytes):
                seq = seq.decode()
            for frame in (1, 2, 3):
                trimmed = trim_to_codon(seq[frame - 1:])
                if not trimmed:
                    continue
                out_fp.write(f">{node}|{frame}\n{translate(trimmed, table)}\n".encode())
            rc = bio_revcomp(seq)
            for frame in (1, 2, 3):
                trimmed = trim_to_codon(rc[frame - 1:])
                if not trimmed:
                    continue
                out_fp.write(f">{node}|-{frame}\n{translate(trimmed, table)}\n".encode())


def _full_frame_seq(raw, frame):
    """Return the full frame-shifted, codon-padded sequence as a decoded str.

    Used only on the map_full_sequence path, where the entire query sequence is
    emitted verbatim.
    """
    s = raw.decode() if isinstance(raw, bytes) else raw
    if frame < 0:
        s = bio_revcomp(s)
    shift = abs(frame) - 1 if frame < 0 else frame - 1
    if shift:
        s = s[shift:]
    if len(s) % 3 != 0:
        s += "N" * (3 - len(s) % 3)
    return s


def _slice_seq(raw, frame, start_nt, end_nt):
    """Return the frame-shifted NT slice as a decoded str.

    Slices the raw bytes directly so that only the slice is decoded (and only
    the slice is reverse-complemented for negative frames). Avoids the per-query
    cost of materialising the full contig that the previous _get_nt_sequence
    incurred.
    """
    if isinstance(raw, str):
        raw = raw.encode()
    if frame > 0:
        shift = frame - 1
        return raw[shift + start_nt : shift + end_nt].decode()
    L = len(raw)
    shift = abs(frame) - 1
    a = L - shift - end_nt
    b = L - shift - start_nt
    if a < 0:
        a = 0
    if b > L:
        b = L
    if a >= b:
        return ""
    return bio_revcomp(raw[a:b].decode())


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
    source_seqs,
    parents,
    parents_done,
    passed_ids,
    output,
    hmm_log,
    hmm_log_template,
    debug,
):
    """Convert HMM results into HmmHit records and append them to output.

    If the query matches a known diamond parent hit, the hit's original
    gene/query attribution is preserved. Otherwise the exhaustive fallback
    assigns the HMM gene name as the query key. uid is left None here and
    assigned in bulk by the caller once all hits are collected.
    """
    node_str, frame_str = query.split("|")
    id = int(node_str)

    if query in parents:
        hit = parents[query]
        if (hit.node, hit.frame) in parents_done:
            return
        frame = hit.frame
        target_node = hit.node
        out_gene = hit.gene
        out_query = hit.query
    else:
        # Exhaustive fallback: query not in parents, but hmmsearch returned it.
        try:
            frame = int(frame_str)
        except (ValueError, TypeError):
            return
        target_node = id
        out_gene = gene
        out_query = gene

    raw = source_seqs.get(target_node)
    if raw is None:
        return

    full_seq = _full_frame_seq(raw, frame) if map_full_sequence else None

    for result in results:
        start, end, score, hmm_start, hmm_end, evalue = result
        start *= 3
        end *= 3

        if map_full_sequence:
            sequence = full_seq
            start = 0
        else:
            sequence = _slice_seq(raw, frame, start, end)
            if not sequence:
                continue

        new_qstart = start
        if frame < 0:
            new_qstart -= 3 - abs(frame)
        else:
            new_qstart += frame

        passed_ids.add(target_node)
        parents_done.add((target_node, frame))

        new_hit = HmmHit(
            node=target_node,
            score=score,
            frame=frame,
            evalue=evalue,
            qstart=new_qstart,
            qend=new_qstart + len(sequence),
            hmm_start=hmm_start,
            hmm_end=hmm_end,
            gene=out_gene,
            query=out_query,
            uid=None,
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
        translated_fasta_path=None,
    ):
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
        self.job_queue = None
        self.results_queue = None
        self.translated_fasta_path = translated_fasta_path

    def search_jobs(self, index):
        """Worker loop for multiprocessing to consume jobs and emit results."""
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

        The pre-built all-nodes AA FASTA is passed directly to hmmsearch,
        so every node in the database is searched exhaustively.
        """
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
        this_hmm_output = path.join(self.hmm_output_folder, f"{gene}.hmmout")

        # Register diamond hits as parents so their gene/query attribution
        # is preserved when hmmsearch rediscovers them.
        parents = {}
        query_template = "{}|{}"
        for hit in diamond_hits:
            query = query_template.format(hit.node, hit.frame)
            parents[query] = hit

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
                try:
                    subprocess.run(
                        hmmb,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                        check=True,
                    )
                except subprocess.CalledProcessError as e:
                    raise RuntimeError(
                        f"hmmbuild failed with code {e.returncode} for {gene}"
                    ) from e

                if self.debug > 2:
                    this_hmm_in = path.join(self.hmm_output_folder, f"{gene}_input.fa")
                    if aligned_input_path:
                        this_hmm_in = aligned_input_path
                    system(
                        f"hmmsearch -o {this_hmm_output} --nobias --domT 20.0 {hmm_temp_file.name} {this_hmm_in} > /dev/null",
                    )
                else:
                    hmms = [
                        "hmmsearch",
                        "--cpu",
                        "1",
                        "--nobias",
                        "--domtblout",
                        this_hmm_output,
                        "--domT",
                        "10.0",
                        hmm_temp_file.name,
                        aligned_input_path,
                    ]
                    try:
                        subprocess.run(hmms, stdout=subprocess.DEVNULL, check=True)
                    except subprocess.CalledProcessError as e:
                        raise RuntimeError(
                            f"hmmsearch failed with code {e.returncode} for {gene}"
                        ) from e

        if self.debug > 2:
            return "", [], [], [], set()

        if queries is None:
            queries = get_results(this_hmm_output)

        for query, results in (queries or []):
            add_new_result(
                self.map_full_sequence,
                gene,
                query,
                results,
                self.source_seqs,
                parents,
                parents_done,
                passed_ids,
                output,
                hmm_log,
                hmm_log_template,
                self.debug,
            )

        # Build the sorted view once for the rescue-loop bisect, instead of
        # paying O(N) insort per new node during process_loop.
        passed_ids_sorted = sorted(passed_ids)

        diamond_kicks = []
        rescued_indices = []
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
                        # Bisect to find nearest ids in O(log n) instead of linear scan
                        pos = bisect_left(passed_ids_sorted, this_id)
                        for idx in (pos - 1, pos):
                            if 0 <= idx < len(passed_ids_sorted):
                                if abs(this_id - passed_ids_sorted[idx]) <= self.cluster_max_distance:
                                    neighbour = str(passed_ids_sorted[idx])
                                    has_neighbour = True
                                    break

                    if has_neighbour:
                        printv(f"Rescued {hit.node}", self.verbose, 2)

                        if hit.frame < 0:
                            new_start = hit.qend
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

        # Bulk-assign uids once per hit. Gene-prefixed counter is unique within
        # a run as long as gene names are unique (which they are).
        for i, h in enumerate(output):
            h.uid = f"{gene}:{i}"
        rescued_uids = {f"{gene}:{i}" for i in rescued_indices}

        return gene, output, hmm_log, diamond_kicks, rescued_uids


def main(args):
    """Entry point for HMM-based hit refinement and clustering."""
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

    seq_db = RocksDB(
        sequences_db_path(input_folder), read_only=True
    )
    map_full_sequence = args.map_full_sequence

    # Load NT sequences for the diamond hit nodes plus the +/-cluster_max_distance
    # rescue window (matches what diamond used to pre-stage to the hits DB).
    recipe = seq_db.get("getall:batches")
    if not recipe:
        printv(
            "ERROR: NT batches not found in sequences DB. Did Prepare run?",
            args.verbose,
            0,
        )
        return False
    recipe = recipe.split(",")
    hit_nodes = []
    for _gene, raw_hits in transcripts_mapped_to:
        for hit in json.decode(raw_hits, type=list[Hit]):
            hit_nodes.append(hit.node)
    seq_source = get_head_to_seq(
        seq_db, recipe, NodeWindow(hit_nodes, args.cluster_max_distance)
    )
    del hit_nodes

    hmm_output_folder = path.join(orthoset_root, "hmmsearch")

    # Reset HMM outputs when forcing overwrite or deep debug output.
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        system(f"mkdir {hmm_output_folder}")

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
    aa_tmp = NamedTemporaryFile(
        dir=get_temp_dir(),
        prefix="hmmsearch_all_nodes_",
        suffix=".aa.fa",
        delete=False,
    )
    aa_tmp_path = aa_tmp.name
    aa_tmp.close()
    try:
        _build_all_nodes_aa(aa_tmp_path, seq_source, args.table)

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
            translated_fasta_path=aa_tmp_path,
        )

        printv("Running hmmsearch", args.verbose, 1)
        all_hits = []
        if args.processes <= 1:
            for gene, transcripts in transcripts_mapped_to:
                all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
        else:
            with ThreadPool(args.processes) as p:
                all_hits = p.starmap(hmmsearch_wrapper.search, transcripts_mapped_to)
    finally:
        if path.exists(aa_tmp_path):
            remove(aa_tmp_path)
    klog = ["Gene,Node,Frame,Info"]
    kick_log = ["Gene,Node,Frame,Info"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    all_rescued_uids = set()
    printv("Assigning genomic coords to hits", args.verbose, 1)
    original_coords = {}
    raw_data = seq_db.get("getall:original_coords")

    if raw_data:
        original_coords = json.decode(
            raw_data, type=dict[str, tuple[str, int, int, int, int]]
        )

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

    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.flush()
    del hits_db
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

    printv(f"Done with {input_folder}. Took {tk.lap():.2f}s", args.verbose, 1)
    return True
