"""Genomic translated HMM search in exhaustive mode (full search space).

Runs BATH (bathsearch) against the raw nucleotide sequence of every node.
BATH replaces the prior hmmbuild + hmmsearch pipeline.
"""

from bisect import bisect_left, bisect_right
import math
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove
from multiprocessing import get_context
from wrap_rocks import RocksDB
from msgspec import json
from ..utils.core import logv, logerr, get_temp_dir, log_step, reset_lap
from ..utils.packed_coords import decode_coords
from ..utils.common import (
    PARENT_CHUNK_SIZE,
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


def _evalue_passes(evalue, threshold):
    """True when a Diamond E-value is at or below 1e-<threshold>; 0 is the strongest."""
    return evalue <= 0 or math.floor(math.log10(evalue)) <= -threshold


def scaffold_neighbour(sorted_ids, node, max_distance, coords):
    """A node of sorted_ids within max_distance node IDs of node and on node's own scaffold, else None."""
    meta = coords.get(str(node))
    if meta is None:
        return None
    lo = bisect_left(sorted_ids, node - max_distance)
    hi = bisect_right(sorted_ids, node + max_distance)
    for other in sorted_ids[lo:hi]:
        other_meta = coords.get(str(other))
        if other_meta is not None and other_meta[0] == meta[0]:
            return other
    return None


class _ScaffoldSeqs:
    """Lazy scaffold lookup holding one scaffold at a time, not the genome."""

    def __init__(self, seq_db):
        from ..utils.diamond_utils import _load_scaffold

        self._db = seq_db
        self._load = _load_scaffold
        self._meta = {}
        for row in (seq_db.get("scaffold_index") or "").splitlines():
            parts = row.split("\t")
            if len(parts) == 4:
                length = int(parts[3])
                self._meta[parts[0]] = (int(parts[1]), -(-length // PARENT_CHUNK_SIZE))
        self._name = None
        self._seq = None

    def get_slice(self, name, start, end):
        """Return scaffold[start:end+1] by loading only the chunks it spans."""
        meta = self._meta.get(name)
        if meta is None:
            return None
        sid, nchunks = meta
        first = max(0, start // PARENT_CHUNK_SIZE)
        last = min(end // PARENT_CHUNK_SIZE, nchunks - 1)
        if first > last:
            return None
        buf = b"".join(
            self._db.get_bytes(f"pseq:{sid}:{b}") or b""
            for b in range(first, last + 1)
        )
        off = start - first * PARENT_CHUNK_SIZE
        out = buf[off:off + (end - start + 1)]
        return out.decode() if isinstance(out, bytes) else out

    def get(self, name):
        if name == self._name:
            return self._seq
        meta = self._meta.get(name)
        if meta is None:
            return None
        seq = self._load(self._db, meta[0], meta[1])
        if isinstance(seq, bytes):
            seq = seq.decode()
        self._name, self._seq = name, seq
        return seq


def build_scaffold_nt(out_path, seq_db, scaffolds=None, coords_only=False):
    """Write one NT FASTA record per scaffold, read straight from the pseq chunks.

    Exhaustive mode searches everything, so the whole scaffold goes to BATH in
    one piece rather than as overlapping windows -- an exon can then never fall
    across a record boundary. Returns the ``original_coords`` entries the
    records need, keyed by scaffold name, so the existing genomic-coord math
    applies unchanged.
    """
    index = seq_db.get("scaffold_index")
    if not index:
        return {}
    coords = {}
    if coords_only:
        for row in index.splitlines():
            parts = row.split("\t")
            if len(parts) != 4:
                continue
            name, length = parts[0], int(parts[3])
            if scaffolds is not None and name not in scaffolds:
                continue
            coords[name] = (name, 0, length - 1, length, length - 1)
        return coords
    with open(out_path, "wb") as out_fp:
        for row in index.splitlines():
            parts = row.split("\t")
            if len(parts) != 4:
                continue
            name, sid, length = parts[0], int(parts[1]), int(parts[3])
            if scaffolds is not None and name not in scaffolds:
                continue
            nchunks = -(-length // PARENT_CHUNK_SIZE)
            out_fp.write(f">{name}\n".encode())
            written = 0
            for b in range(nchunks):
                chunk = seq_db.get_bytes(f"pseq:{sid}:{b}")
                if not chunk:
                    continue
                out_fp.write(chunk)
                written += len(chunk)
            out_fp.write(b"\n")
            if not written:
                continue
            coords[name] = (name, 0, written - 1, length, written - 1)
    return coords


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
    scaffold_coords=None,
    window_index=None,
):
    """Convert BATH bathsearch results into HmmHit records.

    BATH ali_from/ali_to are 1-based forward-strand coordinates; ali_from
    greater than ali_to indicates a reverse-strand hit.
    """
    # A scaffold record carries no node identity: resolve each hit back to the
    # window holding its start, so everything below keys on a node as before.
    scaffold_meta = None
    if scaffold_coords is not None and target_name in scaffold_coords:
        scaffold_meta = scaffold_coords[target_name]
        raw = None
        target_node = None
    else:
        try:
            target_node = int(target_name)
        except ValueError:
            return
        raw = source_seqs.get(target_node)
    if scaffold_meta is None:
        if raw is None:
            return
        if isinstance(raw, bytes):
            raw = raw.decode()
    # scaffold_meta[4] is the record's last index
    chomp_len = len(raw) if scaffold_meta is None else scaffold_meta[4] + 1

    for ali_from, ali_to, score, hmm_start, hmm_end, evalue in results:
        if scaffold_meta is None:
            decoded = decode_bath_alignment(ali_from, ali_to, raw, chomp_len)
            if decoded is None:
                continue
            strand_sign, sequence, qstart, qend = decoded
        else:
            # Same arithmetic as decode_bath_alignment, but the sequence is
            # fetched for the hit alone -- the scaffold is far too large to hold.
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
            sequence = source_seqs.get_slice(
                target_name, scaffold_meta[1] + fwd_lo, scaffold_meta[1] + fwd_hi - 1
            )
            if not sequence:
                continue
            if strand_sign < 0:
                sequence = bio_revcomp(sequence)
        if scaffold_meta is not None:
            parent, rec_start, _rec_end, _plen, _clen = scaffold_meta
            if strand_sign < 0:
                g_start = (chomp_len - qend) + rec_start
                g_end = (chomp_len - qstart) + rec_start - 1
            else:
                g_start = qstart + rec_start
                g_end = qend + rec_start - 1
            target_node, _kids, win_start, win_len = attribute_to_window(
                window_index, parent, g_start, g_end
            )
            if target_node is None:
                continue
            # Rebase onto that window so assign_genomic_coords recovers the
            # same genomic coords it would from a per-window search.
            if strand_sign < 0:
                qend = win_len - (g_start - win_start)
                qstart = win_len - (g_end + 1 - win_start)
            else:
                qstart = g_start - win_start
                qend = g_end + 1 - win_start
        parent_key = (target_node, strand_sign)
        parent_hit = parents.get(parent_key)
        if parent_hit is not None:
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
            sequence, qstart, qend = full_sequence_override(raw, strand_sign)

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
        table=1,
        scaffold_coords=None,
        window_index=None,
        node_coords=None,
        bhmm_folder=None,
    ):
        self._nt_builder = None
        # Shared with forked workers so the input is still written once.
        ctx = get_context("fork")
        self._nt_lock = ctx.Lock()
        self._nt_built = ctx.Value("b", 0, lock=False)
        self.scaffold_coords = scaffold_coords
        self.window_index = window_index
        self.node_coords = node_coords or {}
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
        self.nt_fasta_path = nt_fasta_path
        self.table = table
        self.bhmm_folder = bhmm_folder

    @log_worker_errors
    def _ensure_nt_fasta(self):
        """Write the search input on first use; a fully cached run never pays."""
        if self._nt_built.value or self._nt_builder is None:
            return
        with self._nt_lock:
            if not self._nt_built.value:
                self._nt_builder()
                self._nt_built.value = 1

    def search(self, gene, raw_hits):
        """Run bathsearch for one gene against ALL nodes (raw NT)."""
        diamond_hits = decode_db(raw_hits, list[Hit], f"gethits:{gene}", "Diamond")
        if diamond_hits is None:
            raise ValueError(f"Corrupt hit data for gene {gene!r}")
        logv(f"Processing: {gene}", level=2)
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
            # A table from another mode names records this search lacks.
            # Names collide across modes, so every target must resolve.
            if queries and self.scaffold_coords is not None:
                if not all(t in self.scaffold_coords for t, _r in queries):
                    queries = None

        if queries is None:
            self._ensure_nt_fasta()
            run_bath(gene, aln_file, self.nt_fasta_path, this_tbl_output, self.table,
                     self.debug, self.hmm_output_folder, get_temp_dir(),
                     self.bhmm_folder)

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
                self.scaffold_coords,
                self.window_index,
            )

        # Build the sorted view once for the rescue-loop bisect, instead of
        # paying O(N) insort per new node during process_loop.
        passed_ids_sorted = sorted(passed_ids)

        diamond_kicks = []
        rescued_indices = []
        # the gene's BATH hits: a diamond hit they already cover is the same locus on an overlapping window
        covered = covered_spans(output, self.node_coords)
        for hit in diamond_hits:
            hit_sign = 1 if hit.frame > 0 else -1
            if (hit.node, hit_sign) not in parents_done:
                # Rescue diamond hits when nearby HMM hits suggest a valid region.
                if self.force or _evalue_passes(hit.evalue, self.evalue_threshold):
                    this_id = hit.node
                    has_neighbour = False
                    neighbour = None
                    if self.force:
                        has_neighbour = True
                        neighbour = "Exonfinder"
                    else:
                        # Node IDs run on across scaffold ends: the neighbour must share the scaffold.
                        near = scaffold_neighbour(passed_ids_sorted, this_id,
                                                  self.cluster_max_distance, self.node_coords)
                        if near is not None:
                            neighbour = str(near)
                            has_neighbour = True

                    if has_neighbour:
                        logv(f"Rescued {hit.node}", level=2)

                        if hit.frame < 0:
                            new_start = hit.qend
                            # window length, not the scaffold the search ran on
                            _meta = self.node_coords.get(str(hit.node))
                            if _meta is None:
                                continue
                            new_start = (_meta[4] + 1) - 2 - new_start
                            new_end = new_start + len(hit.seq)
                        else:
                            new_start = hit.qstart
                            new_end = new_start + len(hit.seq)

                        meta = self.node_coords.get(str(hit.node))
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

        # Bulk-assign uids once per hit. Gene-prefixed counter is unique within
        # a run as long as gene names are unique (which they are).
        for i, h in enumerate(output):
            h.uid = f"{gene}:{i}"
        rescued_uids = {f"{gene}:{i}" for i in rescued_indices}

        return gene, output, hmm_log, diamond_kicks, rescued_uids


_WORKER = None
_WORKER_DB_PATH = None
_WORKER_SETUP = None


def _init_worker():
    """Point the forked worker's wrapper at its own read-only NT db handle."""
    _WORKER_SETUP(_WORKER, RocksDB(_WORKER_DB_PATH, read_only=True))


def _search_worker(gene, raw_hits):
    return _WORKER.search(gene, raw_hits)


def search_in_processes(wrapper, db_path, setup, jobs, processes):
    """Run wrapper.search over jobs in a forked pool; memory leaves with the workers."""
    global _WORKER, _WORKER_DB_PATH, _WORKER_SETUP
    _WORKER, _WORKER_DB_PATH, _WORKER_SETUP = wrapper, db_path, setup
    with get_context("fork").Pool(processes, initializer=_init_worker) as p:
        return p.starmap(_search_worker, jobs, chunksize=1)


def main(args):
    """Entry point for HMM-based hit refinement and clustering."""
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

    seq_db = RocksDB(
        sequences_db_path(input_folder), read_only=True
    )
    map_full_sequence = args.map_full_seq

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
        seq_db.close()  # release the read-only handle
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
        # Search whole scaffolds so an exon can never fall across a record
        # boundary; hits are attributed back to their window afterwards.
        scaffold_coords = build_scaffold_nt(nt_tmp_path, seq_db, coords_only=True)
        scaffold_seqs = _ScaffoldSeqs(seq_db)
        node_coords = decode_coords(
            seq_db.get_bytes("getall:original_coords"),
            dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )
        window_index = build_window_index(node_coords)

        hmmsearch_wrapper = Hmmsearch(
            scaffold_seqs,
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
            table=args.table,
            scaffold_coords=scaffold_coords,
            window_index=window_index,
            node_coords=node_coords,
            bhmm_folder=cache_dir(orthoset_root),
        )
        hmmsearch_wrapper._nt_builder = lambda: build_scaffold_nt(
            nt_tmp_path, seq_db
        )

        logv("Running bathsearch")
        all_hits = []
        if args.processes <= 1:
            for gene, transcripts in transcripts_mapped_to:
                all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
        else:
            def worker_setup(wrapper, db):
                wrapper.source_seqs = _ScaffoldSeqs(db)
                wrapper._nt_builder = lambda: build_scaffold_nt(nt_tmp_path, db)

            all_hits = search_in_processes(
                hmmsearch_wrapper, sequences_db_path(input_folder), worker_setup,
                transcripts_mapped_to, args.processes,
            )
    finally:
        if path.exists(nt_tmp_path):
            remove(nt_tmp_path)
    klog = ["Gene,Node,Frame,Info"]
    kick_log = ["Gene,Node,Frame,Info"]
    gene_based_results = {gene: [] for gene in diamond_genes}
    all_rescued_uids = set()
    logv("Assigning genomic coords to hits")
    original_coords = {}
    raw_data = seq_db.get_bytes("getall:original_coords")

    if raw_data:
        original_coords = decode_coords(
            raw_data, dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )

    seq_db.close()  # release the read-only handle

    # scaffold_coords are not merged here: add_new_result already attributed
    # every hit to a window and rebased its coords onto it.
    assign_genomic_coords(all_hits, original_coords, gene_based_results, klog, kick_log, all_rescued_uids)

    logv("Writing results to db")
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.close()  # flushes then releases the handle
    if args.debug:
        write_hmm_debug_logs(orthoset_root, gene_based_results, klog, kick_log, all_rescued_uids)

    log_step(f"Done with {input_folder}.", lap=True)
    return True
