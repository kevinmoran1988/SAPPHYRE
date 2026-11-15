"""diamond.py -- Run Diamond blastx, filter and store hits in RocksDB."""

from __future__ import annotations

from argparse import Namespace
from collections import defaultdict
from decimal import Decimal
from os import makedirs, path, stat
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory

from msgspec import DecodeError, ValidationError, json
from struct import error as struct_error
from numpy import flatnonzero, partition
import polars as pl
from wrap_rocks import RocksDB

from ..utils.common import (
    HITS_COMPRESSION_DEFAULT,
    decode_db,
    dupes_db_path,
    get_orthoset,
    hits_db_path,
    require_db_bytes,
    run_root,
    run_tool,
    sequences_db_path,
)
from ..utils.core import get_temp_dir, log_step, logv, logerr, reset_lap
from ..utils.worker_pool import get_shared_pool
from ..utils.packed_dupes import decode_dupes
from ..utils.kraken_filter import DEFAULT_CONFIDENCE, DEFAULT_TAXA, kraken_contaminants
from ..utils.kraken_screen import dropped_taxa
from ..utils.diamond_utils import (
    DIAMOND_EXTENSIONS,
    Hit,
    ReporterHit,
    THREAD_CAP,
    _do_top_reference,
    _extract_hit_sequence,
    f64_le_threshold,
    _run_diamond,
    _run_internal_filters,
    _try_load_existing_results,
    rewrite_legacy_diamond_tsv,
    empty_file,
    get_head_to_seq,
    get_valid_variants,
    ref_taxa_index,
    unknown_target_error,
    count_headers_per_taxon,
    top_ref_row_mask,
    select_hits,
    parse_csv,
)

# ---------------------------------------------------------------------------
# Processing helpers
# ---------------------------------------------------------------------------


def count_taxa(df: pl.DataFrame, taxon_index) -> list[tuple[str, int]]:
    """Return taxa ranked by unique-header frequency in the top 25% by score.

    The cut is taken by partitioning rather than nlargest, which sorts the whole
    frame to keep a quarter of it. Rows at the threshold are admitted in frame
    order up to the same row count, so the selected set matches nlargest's --
    and the dedup below only uses the set, not its order.
    """
    n = int(len(df) * 0.25)
    if n <= 0:
        return []
    scores = df["score"].to_numpy()
    threshold = partition(scores, len(scores) - n)[len(scores) - n]
    selected = scores > threshold
    shortfall = n - int(selected.sum())
    if shortfall > 0:
        selected[flatnonzero(scores == threshold)[:shortfall]] = True

    return count_headers_per_taxon(df, taxon_index, selected)


# ---------------------------------------------------------------------------
# Cluster analysis (debug)
# ---------------------------------------------------------------------------


def _compute_clusters(
    output_items,
    precise_hit_threshold: Decimal,
    cluster_max_distance: int,
) -> list[tuple[str, str]]:
    """Compute hit clusters per gene for debug output."""
    cluster_out = []
    for gene, hits in output_items:
        ids = sorted(h.node for h in hits if h.evalue <= precise_hit_threshold)
        clusters: list[tuple[int, int]] = []
        current: list[int] = []

        for node in ids:
            if not current or node - current[-1] <= cluster_max_distance:
                current.append(node)
            else:
                clusters.append((current[0], current[-1]))
                current = [node]
        if current:
            clusters.append((current[0], current[-1]))

        clusters.sort(key=lambda c: c[1], reverse=True)
        ranges = ", ".join(f"{b - a}" for a, b in clusters)
        cluster_out.append((gene, f"{gene},{len(ids)},{len(clusters)},{ranges}"))

    return cluster_out


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main(args: Namespace) -> bool:
    """Run Diamond blastx, filter hits, and persist results to RocksDB."""
    input_path = args.INPUT
    move_dir = "duds"
    gfm = args.gene_finding_mode
    json_encoder = json.Encoder()

    orthoset = args.orthoset
    orthosets_dir = args.orthoset_input
    orthoset_path = get_orthoset(orthosets_dir, orthoset, input_path)

    sensitivity = args.sensitivity.lower()
    top_amount = args.top
    taxa = path.basename(input_path)

    logv(f"Processing: {taxa}", level=0)
    logv("Grabbing necessary directories.")

    num_threads = args.processes
    post_threads = min(args.processes, THREAD_CAP)
    pool = get_shared_pool(post_threads)  # forked once per run, not per taxa

    orthoset_db_path = path.join(orthoset_path, "rocksdb")
    diamond_db_path = path.join(orthoset_path, "diamond", f"{orthoset}.dmnd")

    # Legacy DB check
    if not path.exists(orthoset_db_path) or not path.exists(diamond_db_path):
        _handle_missing_orthoset(
            orthoset, orthoset_db_path, diamond_db_path, num_threads
        )

    nt_db_path = sequences_db_path(input_path)
    if not path.exists(nt_db_path):
        logerr(f"Sequence database not found at {nt_db_path}. Please make sure Prepare has run for this taxa.")
        return False

    # Per-orthoset output root and directories
    orthoset_root = run_root(input_path, orthoset)
    makedirs(orthoset_root, exist_ok=True)
    diamond_path = path.join(orthoset_root, "diamond")
    if args.overwrite and path.exists(diamond_path):
        rmtree(diamond_path)
    makedirs(diamond_path, exist_ok=True)

    log_step("Done!", "Grabbing reference data from Orthoset DB", lap=True)

    # ---- Load orthoset reference data ----
    orthoset_db = RocksDB(orthoset_db_path, read_only=True)
    target_to_taxon_raw = orthoset_db.get_bytes("getall:targetreference")
    if not target_to_taxon_raw:
        print(
            "Diamond DB is missing data. "
            "Try regenerating your diamond DB using 'Makeref --diamond'."
        )
        return False

    target_to_taxon: dict[str, list] = decode_db(
        target_to_taxon_raw, dict[str, list[str | int]],
        "getall:targetreference", "Makeref --diamond",
    )
    if target_to_taxon is None:
        orthoset_db.close()
        return False
    orthoset_db.close()

    log_step("Got reference data.", "Grabbing NT sequences", lap=True, elapsed=True)

    # ---- Load NT DB and thresholds ----
    # NT DB is created in prepare and never written to from here on, so open
    # read-only — this drops the RocksDB exclusive lock so other tools (and
    # parallel sapphyre invocations against the same taxa) aren't blocked.
    nt_db = RocksDB(nt_db_path, read_only=True)

    hit_evalue_threshold = args.hit_evalue

    precise_hit_threshold = Decimal("0.1") ** Decimal(hit_evalue_threshold)
    precise_diamond_threshold = Decimal("0.1") ** Decimal(args.diamond_evalue)
    # Float thresholds so the evalue filters compare float to float;
    # f64_le_threshold reproduces `col <= <Decimal>` exactly.
    hit_threshold_f = f64_le_threshold(precise_hit_threshold)
    diamond_threshold_f = f64_le_threshold(precise_diamond_threshold)

    recipe = nt_db.get("getall:batches")
    if not recipe:
        raise ValueError(
            "Nucleotide sequences not found in database. "
            "Did Prepare successfully finish?"
        )
    recipe = recipe.split(",")
    # Dupes have their own DB; datasets prepared before that split still
    # carry the blob inside the sequences DB.
    dupes_path = dupes_db_path(input_path)
    if path.exists(dupes_path):
        dupes_db = RocksDB(dupes_path, read_only=True)
        dupes_raw = require_db_bytes(dupes_db, "getall:dupes", "Prepare")
        dupes_db.close()
    else:
        dupes_raw = require_db_bytes(nt_db, "getall:dupes", "Prepare")
    if dupes_raw is None:
        nt_db.close()
        return False
    try:
        dupe_counts = decode_dupes(dupes_raw)
    except (DecodeError, ValidationError, ValueError, struct_error):
        logerr(
            "Database key 'getall:dupes' is corrupt or unreadable. "
            "Try regenerating it by re-running Prepare."
        )
        nt_db.close()
        return False
    del dupes_raw

    # ---- Locate or run Diamond ----
    out_path = path.join(diamond_path, sensitivity)
    extension_found = False
    for ext in DIAMOND_EXTENSIONS:
        candidate = out_path + ext
        if path.exists(candidate):
            out_path = candidate
            extension_found = True
            break

    if extension_found and getattr(args, "trim_diamond_cache", False):
        try:
            rewrite_legacy_diamond_tsv(out_path, args.verbose)
        except EOFError:
            logerr(
                f"Cached Diamond output {out_path} is truncated; the Diamond run "
                "that wrote it was probably interrupted. Re-run with --overwrite "
                "to regenerate it."
            )
            nt_db.close()
            return False

    # Loading a cached TSV can take longer than the Diamond run did; say which
    # one is actually happening.
    log_step(
        "Got NT sequences.",
        "Loading cached Diamond output" if extension_found else "Running Diamond",
        lap=True,
        elapsed=True,
    )

    df = _try_load_existing_results(out_path, args.verbose)

    if df is None:
        out_path, df = _run_and_load_diamond(
            nt_db, recipe, diamond_db_path, out_path, extension_found,
            sensitivity, precise_diamond_threshold, top_amount,
            num_threads, gfm, args.verbose, getattr(args, "table", 1),
            getattr(args, "min_orf", 30),
        )
        if df is None:
            return empty_file(None, nt_db, input_path, move_dir)
    else:
        log_step(
            "Found existing Diamond output.", "Calculating targets.",
            lap=True, elapsed=True,
        )

    # ---- Kraken2 contaminant filter ----
    hit_seqs = None
    kraken_db = getattr(args, "kraken_db", None)
    if kraken_db:
        from ..utils.kraken_screen import screen_status
        status = screen_status(nt_db)
        if status and status.get("status") == "done":
            logv("Kraken2: reads already screened at prepare; Diamond hit filter skipped.")
            kraken_db = None
        elif status:
            logv("WARNING: Kraken2 screen at prepare is pending (interrupted); filtering Diamond hits instead.", level=0)
    if kraken_db:
        hit_seqs, contaminants = kraken_contaminants(
            nt_db, recipe, df["header"].unique().to_list(), nt_db_path,
            kraken_db,
            dropped_taxa(getattr(args, "kraken_taxa", DEFAULT_TAXA), getattr(args, "kraken_vertebrate", False)),
            getattr(args, "kraken_confidence", DEFAULT_CONFIDENCE),
            num_threads, post_threads, orthoset_root,
            getattr(args, "kraken_bin", "kraken2"),
        )
        if contaminants:
            df = df.filter(
                ~pl.col("header").is_in(pl.Series(list(contaminants), dtype=pl.UInt32))
            )
        log_step("Kraken2 filter done.", "Calculating targets.", lap=True, elapsed=True)
        if len(df) == 0:
            logv("No hits left after the Kraken2 filter.", level=0)
            return empty_file(None, nt_db, input_path, move_dir)

    # ---- Taxon counting and variant filtering ----
    db = RocksDB(
        hits_db_path(input_path, orthoset),
        compression=getattr(args, "hits_compression", HITS_COMPRESSION_DEFAULT),
    )
    # Diamond rewrites these hits every run, so skip the WAL (~3x faster
    # writes); close() still flushes the memtable to SST.
    db.disable_wal()
    output: dict[str, list[Hit]] = defaultdict(list)
    multi_kicks = 0
    global_log: list[str] = []
    dupe_divy_headers: dict[str, set] = defaultdict(set)

    taxon_index, target_has_hit, present_genes, missing = ref_taxa_index(
        df, target_to_taxon,
    )

    logv(f"Total hits: {len(df)}")
    most_common = count_taxa(df, taxon_index)

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Global count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    if missing is not None:
        # The per-target orthoset lookup raised here before.
        raise unknown_target_error(missing)
    valid_variants = get_valid_variants(
        df, gfm, target_to_taxon, present_genes, target_has_hit,
    )

    log_step("Got Targets.", "Writing top reference alignment.", lap=True, elapsed=True)

    # ---- Top reference realignment ----
    top_ref_picked, quick_top_ref, _ = _do_top_reference(
        args, orthoset_path, input_path, present_genes,
        target_to_taxon, set(), most_common, valid_variants, pool,
    )
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked))

    log_step("Wrote top refs.", "Processing data.", lap=True, elapsed=True)

    # ---- Evalue + ref_taxa filter ----
    if gfm != "multi":
        df = df.filter(pl.col("evalue") <= hit_threshold_f)
    else:
        df = df.filter(pl.col("evalue") <= diamond_threshold_f)
    df = df.filter(pl.Series(top_ref_row_mask(df, taxon_index, quick_top_ref)))

    if len(df) > 0:
        output, multi_kicks, global_log = _process_hits(
            df, target_to_taxon, top_ref_picked, args,
        )
        # Free the frame before the sequence scan forks its read pool.
        del df

        # ---- Internal filters ----

        internal_kicks, node_list, internal_log = _run_internal_filters(
            output, pool, args.debug,
        )
        if args.debug:
            global_log.extend(internal_log)
        nodes_present = set(node_list)

        log_step("Filtering done.", "Writing to DB", lap=True, elapsed=True)

        output_items = list(output.items())

        db.put_bytes("getall:target_variants", json_encoder.encode(valid_variants))

        if hit_seqs is not None:
            # The Kraken2 filter already read every hit read.
            head_to_seq = {node: hit_seqs[node] for node in nodes_present}
            del hit_seqs
        else:
            head_to_seq = get_head_to_seq(
                nt_db, recipe, nodes_present,
                nt_db_path=nt_db_path, threads=post_threads,
            )

        # ---- Debug cluster output ----
        if args.debug:
            cluster_out = _compute_clusters(
                output_items, precise_hit_threshold, args.cluster_max_distance,
            )
            cluster_out.sort(key=lambda x: x[0])
            with open(path.join(orthoset_root, "diamond_clusters.csv"), "w") as fp:
                fp.write("Gene,Seq count,Cluster count,Cluster ranges\n")
                for _, line in cluster_out:
                    fp.write(line + "\n")

        # ---- Write hits to DB ----
        passes, present_genes_sorted, gene_to_hit_count = _write_hits_to_db(
            output_items, head_to_seq, dupe_divy_headers,
            args, db,
        )

        if global_log:
            with open(path.join(orthoset_root, "multi.log"), "w") as fp:
                fp.write("\n".join(global_log))

        logv(f"{multi_kicks} multi kicks")
        logv(f"{internal_kicks} internal kicks")
        logv(f"Wrote {passes} results after {multi_kicks + internal_kicks} kicks.")

        # ---- Gene dupes ----
        gene_dupe_count: dict[str, dict] = {}
        for gene, node_headers in dupe_divy_headers.items():
            counts = dupe_counts.subset(node_headers)
            if counts:
                gene_dupe_count[gene] = counts

        db.put("getall:presentgenes", ",".join(present_genes_sorted))
        db.put_bytes("getall:gene_counts", json_encoder.encode(gene_to_hit_count))

        db.put_bytes(
            "getall:filtered_headers",
            json_encoder.encode(list(head_to_seq.keys())),
        )
        del head_to_seq

        db.put_bytes(
            "getall:gene_dupes",
            json_encoder.encode(gene_dupe_count),
        )
    else:
        logv("No hits in output.", level=0)
        return empty_file(db, nt_db, input_path, move_dir)

    db.close()  # flushes then releases the handle
    # nt_db opened read_only above; nothing to flush.
    nt_db.close()

    log_step("Done!", "overall.", elapsed=True)
    return True


# ---------------------------------------------------------------------------
# Extracted sub-routines for main()
# ---------------------------------------------------------------------------


def _handle_missing_orthoset(
    orthoset: str,
    orthoset_db_path: str,
    diamond_db_path: str,
    num_threads: int,
):
    """Interactive prompt to regenerate a missing orthoset DB, or raise."""
    generated = False
    print("Could not find orthoset directory or diamond database.")
    if path.exists(f"{orthoset}.sqlite"):
        prompt = (
            f"Could not find orthoset DB at {orthoset_db_path}.\n"
            f"Detected legacy orthoset: {orthoset}.sqlite\n"
            "Would you like to generate new Orthoset DB? Y/N: "
        )
        if input(prompt).lower() == "y":
            print("Attempting to generate DB")
            run_tool(
                [
                    "python3", "-m", "sapphyre",
                    "-p", str(num_threads),
                    "Makeref", f"{orthoset}.sqlite",
                    "-s", orthoset, "-all",
                ],
                "Orthoset regeneration (Makeref)",
            )
            generated = True

    if not generated:
        print("Aborting")
        if not path.exists(orthoset_db_path):
            raise FileNotFoundError(orthoset_db_path)
        raise FileNotFoundError(diamond_db_path)


def _run_and_load_diamond(
    nt_db, recipe, diamond_db_path, out_path, extension_found,
    sensitivity, precise_diamond_threshold, top_amount,
    num_threads, gfm, verbose, table=1, min_orf=30,
) -> tuple[str, pl.DataFrame | None]:
    """Invoke Diamond and load its output. Returns (out_path, df_or_None)."""
    with (
        TemporaryDirectory(dir=get_temp_dir()) as tmp_dir,
        NamedTemporaryFile(dir=tmp_dir) as input_file,
    ):
        for batch_id in recipe:
            input_file.write(nt_db.get_bytes(f"ntbatch:{batch_id}"))
        input_file.flush()

        if not extension_found:
            out_path += ".tsv"

        reset_lap()
        out_path = _run_diamond(
            diamond_db_path, input_file.name, out_path,
            sensitivity, precise_diamond_threshold, top_amount,
            num_threads, gfm, verbose, table, min_orf, dedup_frames=True,
        )

    log_step("Diamond completed successfully.", "Reading file to memory", lap=True, elapsed=True)

    if stat(out_path).st_size == 0:
        logv("Diamond returned zero hits.", level=0)
        return out_path, None

    df = parse_csv(out_path)
    if df is None:
        logv("Diamond returned zero hits.", level=0)
        return out_path, None

    return out_path, df


def _process_hits(
    df, target_to_taxon, top_ref_picked, args,
) -> tuple[dict[str, list[Hit]], int, list[str]]:
    """Run the per-header hit filters over the whole frame.

    Vectorised in polars; the per-chunk process pool this replaced spent more
    time pickling results back than filtering.
    """
    output, multi_kicks, log_lines = select_hits(
        df, target_to_taxon, top_ref_picked, genome=False, debug=args.debug,
    )
    del df

    log_step("Data processed.", "Doing internal filters", lap=True, elapsed=True)
    # multi.log joins these with newlines, as it joined the per-chunk logs.
    global_log = ["\n".join(log_lines)] if args.debug and log_lines else []
    return output, multi_kicks, global_log


def _write_hits_to_db(
    output_items,
    head_to_seq: dict,
    dupe_divy_headers: dict[str, set],
    args,
    db: RocksDB,
) -> tuple[int, list[str], dict[str, int]]:
    """Convert hits to ReporterHit, attach sequences, write to DB.

    Returns (total_passes, sorted_present_genes, gene_to_hit_count).
    """
    encoder = json.Encoder()
    passes = 0
    present_genes: list[tuple[str, int]] = []
    gene_to_hit_count: dict[str, int] = {}

    for gene, hits in output_items:
        out = []
        for hit in hits:
            reporter = ReporterHit(
                hit.node, hit.frame, hit.evalue,
                hit.qstart, hit.qend, hit.gene,
                hit.ref, hit.score, hit.uid, None,
            )
            reporter.seq = _extract_hit_sequence(
                reporter, head_to_seq, args.map_full_seq,
            )
            out.append(reporter)
            dupe_divy_headers[gene].add(hit.node)

        present_genes.append((gene, len(out)))
        passes += len(out)
        gene_to_hit_count[gene] = len(out)
        db.put_bytes(f"gethits:{gene}", encoder.encode(out))

    present_genes.sort(key=lambda x: x[1], reverse=True)
    sorted_names = [name for name, _ in present_genes]
    return passes, sorted_names, gene_to_hit_count
