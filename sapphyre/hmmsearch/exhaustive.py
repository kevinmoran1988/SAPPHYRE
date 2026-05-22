"""Genomic translated HMM search in exhaustive mode (full search space).

Runs BATH (bathsearch) with frameshift-aware translated alignment against the
raw nucleotide sequence of every node. BATH replaces the prior hmmbuild +
hmmsearch pipeline because hmmsearch on per-frame translations cannot bridge a
real exon that crosses a frame change or a single-base indel, whereas BATH's
translated HMM search models frameshifts directly.
"""

from bisect import bisect_left
from time import time
import math
import subprocess
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import devnull, makedirs, path, remove, system
from multiprocessing.pool import ThreadPool
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp
from ..utils.core import printv, get_temp_dir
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


def _build_all_nodes_nt(out_path, seq_source):
    """Write a single NT FASTA with one record per node, named by node id.

    BATH performs its own 6-frame translation internally, so we no longer
    enumerate frames here. The sequence name is the bare node id; downstream
    we recover the node by parsing that name.
    """
    with open(out_path, "wb") as out_fp:
        for node, seq in seq_source.items():
            if isinstance(seq, bytes):
                seq = seq.decode()
            out_fp.write(f">{node}\n{seq}\n".encode())


class Cluster(Struct):
    """Container for clustered hits and their inferred direction."""

    hits: list[Hit]
    direction: str
    sign: int


def add_new_result(
    map_full_sequence,
    gene,
    target_name,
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
    """Convert BATH bathsearch results into HmmHit records.

    BATH abstracts the codon frame internally (it can bridge frameshifts within
    one alignment), so hits are attributed by strand only. The frame field on
    HmmHit is collapsed to +1/-1; parent attribution from diamond is matched on
    (node, sign(frame)) instead of the exact signed frame the prior hmmsearch
    pipeline produced.

    BATH ali_from/ali_to are 1-based forward-strand coordinates; ali_from
    greater than ali_to indicates a reverse-strand hit.
    """
    try:
        target_node = int(target_name)
    except ValueError:
        return

    raw = source_seqs.get(target_node)
    if raw is None:
        return
    if isinstance(raw, bytes):
        raw = raw.decode()
    chomp_len = len(raw)

    for ali_from, ali_to, score, hmm_start, hmm_end, evalue in results:
        if ali_from > ali_to:
            strand_sign = -1
            fwd_lo = ali_to - 1
            fwd_hi = ali_from
            if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
                continue
            sequence = bio_revcomp(raw[fwd_lo:fwd_hi])
            qstart = chomp_len - ali_from
            qend = chomp_len - ali_to + 1
        else:
            strand_sign = 1
            qstart = ali_from - 1
            qend = ali_to
            if qstart < 0 or qend > chomp_len or qstart >= qend:
                continue
            sequence = raw[qstart:qend]

        if not sequence:
            continue

        # BATH's frameshift-aware pipeline returns ali_from/ali_to spanning the
        # entire NT alignment including 1- or 2-nt indels that shift the frame.
        # That means (ali_to - ali_from + 1) is intentionally not always a
        # multiple of 3. Downstream code translates `seq` directly and assumes
        # clean codons, so trim the dangling 1-2 nt here and shrink qend by the
        # same amount in both strand orientations (verified: qend - qstart ==
        # len(sequence) before trimming, so subtracting extra from qend keeps
        # the invariant in either direction).
        extra = len(sequence) % 3
        if extra:
            sequence = sequence[:-extra]
            qend -= extra
            if not sequence:
                continue

        parent_key = (target_node, strand_sign)
        parent_hit = parents.get(parent_key)
        if parent_hit is not None:
            if parent_key in parents_done:
                continue
            frame = parent_hit.frame
            out_gene = parent_hit.gene
            out_query = parent_hit.query
            attributed_node = parent_hit.node
        else:
            frame = strand_sign
            out_gene = gene
            out_query = gene
            attributed_node = target_node

        if map_full_sequence:
            full_seq = raw if strand_sign > 0 else bio_revcomp(raw)
            if len(full_seq) % 3 != 0:
                full_seq += "N" * (3 - len(full_seq) % 3)
            sequence = full_seq
            qstart = 0
            qend = len(full_seq)

        passed_ids.add(attributed_node)
        parents_done.add((attributed_node, strand_sign))

        new_hit = HmmHit(
            node=attributed_node,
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
        nt_fasta_path=None,
        codon_table=1,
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
        self.nt_fasta_path = nt_fasta_path
        self.codon_table = codon_table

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
        """Run bathsearch for one gene against ALL nodes (raw NT).

        The pre-built all-nodes NT FASTA is passed directly to bathsearch with
        --fs, so frameshifts within an alignment are modelled instead of being
        broken across hmmsearch's per-frame translations.
        """
        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
        this_tbl_output = path.join(self.hmm_output_folder, f"{gene}.bathtbl")

        # Register diamond hits as parents so their gene/query attribution
        # is preserved when BATH rediscovers them. BATH abstracts the codon
        # frame, so we collapse to (node, sign(frame)).
        parents = {}
        for hit in diamond_hits:
            sign = 1 if hit.frame > 0 else -1
            key = (hit.node, sign)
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
            with NamedTemporaryFile(dir=get_temp_dir(), suffix=".bhmm", delete=False) as bhmm_temp_file:
                bhmm_path = bhmm_temp_file.name
            with NamedTemporaryFile(dir=get_temp_dir(), suffix=".hmm", delete=False) as hmm_temp_file:
                hmm_path = hmm_temp_file.name
            try:
                # bathbuild v2.0.0-rc1 has a parser regression on aligned-FASTA
                # input: it misreads a single MSA as a multi-MSA stream and
                # aborts with "I need name annotation on each alignment;
                # failed on #2", even with --informat afa and -n set. Workaround:
                # build with HMMER3's hmmbuild (stable parser, produces a
                # standard HMMER3 .hmm) and then bathconvert that to BATH's
                # .bhmm format. The codon table is applied at the convert
                # step since the .hmm itself is plain protein.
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
                if self.codon_table and self.codon_table != 1:
                    bconvert += ["--ct", str(self.codon_table)]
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
                    "--tblout",
                    this_tbl_output,
                    "-o",
                    main_out,
                    bhmm_path,
                    self.nt_fasta_path,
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
    seq_source = get_node_to_seq(hits_db, seq_db)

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
    nt_tmp = NamedTemporaryFile(
        dir=get_temp_dir(),
        prefix="bathsearch_all_nodes_",
        suffix=".nt.fa",
        delete=False,
    )
    nt_tmp_path = nt_tmp.name
    nt_tmp.close()
    try:
        _build_all_nodes_nt(nt_tmp_path, seq_source)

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
            nt_fasta_path=nt_tmp_path,
            codon_table=args.table,
        )

        printv("Running bathsearch", args.verbose, 1)
        all_hits = []
        if args.processes <= 1:
            for gene, transcripts in transcripts_mapped_to:
                all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
        else:
            with ThreadPool(args.processes) as p:
                all_hits = p.starmap(hmmsearch_wrapper.search, transcripts_mapped_to)
    finally:
        if path.exists(nt_tmp_path):
            remove(nt_tmp_path)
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
