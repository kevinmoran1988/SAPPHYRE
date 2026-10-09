"""Global windowed hmmsearch: search contiguous slices of the diamond region.

Exhaustive searches every scaffold once per gene. This searches the union of
every gene's diamond region instead, as contiguous slices -- one record per
merged run of surviving nodes.
"""
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove
from wrap_rocks import RocksDB
from msgspec import json

from ..utils.core import logv, logerr, get_temp_dir, log_step, reset_lap
from ..utils.packed_coords import decode_coords
from ..utils.common import (
    get_orthoset,
    hits_db_path,
    run_root,
    sequences_db_path,
    top_dir,
    decode_db,
    require_db_bytes,
    HITS_COMPRESSION_DEFAULT,
)
from ..utils.hmmsearch_utils import (
    assign_genomic_coords,
    merge_node_runs,
    get_diamondhits,
    write_hmm_debug_logs,
)
from ..utils.bhmm_cache import cache_dir, clear
from ..utils.checkpoint import ensure_flat_available
from .exhaustive import Hmmsearch, _ScaffoldSeqs, search_in_processes


def _scaffold_lengths(seq_db):
    """Map scaffold name -> length from the prepare-built index."""
    lengths = {}
    for row in (seq_db.get("scaffold_index") or "").splitlines():
        parts = row.split("\t")
        if len(parts) == 4:
            lengths[parts[0]] = int(parts[3])
    return lengths


def build_locus_slices(hits_db, node_coords):
    """Merge the diamond-surviving nodes into contiguous per-scaffold runs.

    ``getall:filtered_headers`` is every node within ``cluster_max_distance``
    of a diamond hit, so the runs already carry that flank.
    """
    raw = require_db_bytes(hits_db, "getall:filtered_headers", "Diamond")
    if raw is None:
        return None
    headers = decode_db(raw, set[int], "getall:filtered_headers", "Diamond")
    if headers is None:
        return None
    return merge_node_runs(headers, node_coords)


def write_slice_nt(out_path, seq_db, slices, coords_only=False):
    """Write one NT FASTA record per slice, named ``<scaffold>|<start>``.

    Returns the ``original_coords``-shaped entry each record needs, keyed by
    record name: ``(parent, rec_start, rec_end, parent_len, chomp_len)``.
    """
    lengths = _scaffold_lengths(seq_db)
    reader = None if coords_only else _ScaffoldSeqs(seq_db)
    out_fp = None if coords_only else open(out_path, "wb")
    coords = {}
    try:
        for scaffold, runs in slices.items():
            plen = lengths.get(scaffold)
            if plen is None:
                continue
            for start, end, _spans in runs:
                end = min(end, plen - 1)
                if end < start:
                    continue
                if coords_only:
                    length = end - start + 1
                else:
                    chunk = reader.get_slice(scaffold, start, end)
                    if not chunk:
                        continue
                    out_fp.write(f">{scaffold}|{start}\n{chunk}\n".encode())
                    length = len(chunk)
                coords[f"{scaffold}|{start}"] = (
                    scaffold, start, start + length - 1, plen, length - 1,
                )
    finally:
        if out_fp is not None:
            out_fp.close()
    return coords


class _SliceSeqs:
    """Scaffold reader keyed by slice record name.

    Coordinates arrive already rebased onto the parent, so the name only has
    to resolve back to its scaffold.
    """

    def __init__(self, seq_db):
        self._inner = _ScaffoldSeqs(seq_db)

    @staticmethod
    def _parent(name):
        return name.rsplit("|", 1)[0]

    def get_slice(self, name, start, end):
        return self._inner.get_slice(self._parent(name), start, end)

    def get(self, name):
        return self._inner.get(self._parent(name))


def main(args):
    """Entry point for slice-based HMM hit refinement."""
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
    hits_db.disable_wal()

    reset_lap()
    diamond_genes, transcripts_mapped_to = get_diamondhits(hits_db)
    if diamond_genes is None:
        return False
    transcripts_mapped_to.reverse()

    seq_db = RocksDB(sequences_db_path(input_folder), read_only=True)
    map_full_sequence = args.map_full_seq

    hmm_output_folder = path.join(orthoset_root, "hmmsearch")
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    else:
        ensure_flat_available(hmm_output_folder)
    if not path.exists(hmm_output_folder):
        makedirs(hmm_output_folder, exist_ok=True)
    if args.overwrite:
        clear(cache_dir(orthoset_root))
    else:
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
        seq_db.close()
        return False

    nt_tmp = NamedTemporaryFile(
        dir=get_temp_dir(),
        prefix="bathsearch_slices_",
        suffix=".nt.fa",
        delete=False,
    )
    nt_tmp_path = nt_tmp.name
    nt_tmp.close()
    try:
        node_coords = decode_coords(
            seq_db.get_bytes("getall:original_coords"),
            dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )
        slices = build_locus_slices(hits_db, node_coords)
        if slices is None:
            seq_db.close()
            return False

        slice_coords = write_slice_nt(nt_tmp_path, seq_db, slices, coords_only=True)
        # Hits only ever resolve inside a slice; skip indexing the genome.
        window_index = {
            scaffold: sorted(sp for _a, _b, spans in runs for sp in spans)
            for scaffold, runs in slices.items()
        }
        genome_mb = sum(_scaffold_lengths(seq_db).values()) / 1e6
        searched_mb = sum(m[4] + 1 for m in slice_coords.values()) / 1e6
        logv(f"Searching {searched_mb:.1f}Mbp in {len(slice_coords)} slices "
             f"({100 * searched_mb / genome_mb:.2f}% of genome)")

        hmmsearch_wrapper = Hmmsearch(
            _SliceSeqs(seq_db),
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
            scaffold_coords=slice_coords,
            window_index=window_index,
            node_coords=node_coords,
            bhmm_folder=cache_dir(orthoset_root),
        )
        hmmsearch_wrapper._nt_builder = lambda: write_slice_nt(
            nt_tmp_path, seq_db, slices
        )

        logv("Running bathsearch")
        all_hits = []
        if args.processes <= 1:
            for gene, transcripts in transcripts_mapped_to:
                all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
        else:
            def worker_setup(wrapper, db):
                wrapper.source_seqs = _SliceSeqs(db)
                wrapper._nt_builder = lambda: write_slice_nt(nt_tmp_path, db, slices)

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
    seq_db.close()

    assign_genomic_coords(all_hits, original_coords, gene_based_results, klog, kick_log, all_rescued_uids)

    logv("Writing results to db")
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    hits_db.close()
    if args.debug:
        write_hmm_debug_logs(orthoset_root, gene_based_results, klog, kick_log, all_rescued_uids)

    log_step(f"Done with {input_folder}.", lap=True)
    return True
