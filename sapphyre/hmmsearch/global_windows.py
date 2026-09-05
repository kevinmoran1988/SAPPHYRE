"""Global windowed hmmsearch: search contiguous slices of the diamond region.

Exhaustive mode hands BATH every scaffold, so a whole genome is rescanned once
per gene. Normal mode hands it the diamond-surviving nodes as separate 1494bp
records, which is cheap but cuts alignments at every record boundary.

This mode takes the region normal mode searches and extracts it as contiguous
slices -- one record per merged run of surviving nodes -- so nothing is cut,
at normal mode's cost.
"""
from collections import defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import makedirs, path, remove
from multiprocessing.pool import ThreadPool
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
    build_window_index,
    get_diamondhits,
    write_hmm_debug_logs,
)
from ..utils.checkpoint import ensure_flat_available
from .exhaustive import Hmmsearch, _ScaffoldSeqs


def _scaffold_lengths(seq_db):
    """Map scaffold name -> length from the prepare-built index."""
    lengths = {}
    for row in (seq_db.get("scaffold_index") or "").splitlines():
        parts = row.split("\t")
        if len(parts) == 4:
            lengths[parts[0]] = int(parts[3])
    return lengths


def build_locus_slices(hits_db, node_coords):
    """Merge the diamond-surviving nodes into contiguous per-scaffold spans.

    ``getall:filtered_headers`` is every node within ``cluster_max_distance`` of
    a diamond hit, so the merged spans already carry that flank; adjacent nodes
    overlap, so merging them yields whole loci rather than window fragments.
    Returns ``{scaffold: [(start, end), ...]}`` with the spans sorted.
    """
    raw = require_db_bytes(hits_db, "getall:filtered_headers", "Diamond")
    if raw is None:
        return None
    headers = decode_db(raw, set[int], "getall:filtered_headers", "Diamond")
    if headers is None:
        return None

    by_scaffold = defaultdict(list)
    for node in headers:
        meta = node_coords.get(str(node)) or node_coords.get(node)
        if meta is not None:
            by_scaffold[meta[0]].append((meta[1], meta[2]))

    merged = {}
    for scaffold, spans in by_scaffold.items():
        runs = []
        for start, end in sorted(spans):
            if runs and start <= runs[-1][1] + 1:
                runs[-1][1] = max(runs[-1][1], end)
            else:
                runs.append([start, end])
        merged[scaffold] = [(a, b) for a, b in runs]
    return merged


def write_slice_nt(out_path, seq_db, slices, coords_only=False):
    """Write one NT FASTA record per slice, named ``<scaffold>|<start>``.

    Returns the ``original_coords``-shaped entry each record needs, keyed by
    record name: ``(parent, rec_start, rec_end, parent_len, chomp_len)``. The
    record name carries its own offset so a hit rebases onto the scaffold
    without a second lookup.
    """
    lengths = _scaffold_lengths(seq_db)
    coords = {}
    if coords_only:
        for scaffold, runs in slices.items():
            plen = lengths.get(scaffold)
            if plen is None:
                continue
            for start, end in runs:
                end = min(end, plen - 1)
                if end < start:
                    continue
                coords[f"{scaffold}|{start}"] = (
                    scaffold, start, end, plen, end - start,
                )
        return coords

    reader = _ScaffoldSeqs(seq_db)
    with open(out_path, "wb") as out_fp:
        for scaffold, runs in slices.items():
            plen = lengths.get(scaffold)
            if plen is None:
                continue
            for start, end in runs:
                end = min(end, plen - 1)
                if end < start:
                    continue
                chunk = reader.get_slice(scaffold, start, end)
                if not chunk:
                    continue
                out_fp.write(f">{scaffold}|{start}\n{chunk}\n".encode())
                coords[f"{scaffold}|{start}"] = (
                    scaffold, start, start + len(chunk) - 1, plen, len(chunk) - 1,
                )
    return coords


class _SliceSeqs:
    """Scaffold reader keyed by slice record name.

    ``add_new_result`` asks for ``get_slice(record_name, ...)`` with coordinates
    already rebased onto the parent, so the name only has to resolve back to its
    scaffold.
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
        window_index = build_window_index(node_coords)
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
            with ThreadPool(args.processes) as p:
                all_hits = p.starmap(hmmsearch_wrapper.search, transcripts_mapped_to, chunksize=1)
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
