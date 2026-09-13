"""diamond.py -- Run Diamond blastx, filter and store hits in RocksDB."""

from __future__ import annotations

from argparse import Namespace
from collections import defaultdict
from decimal import Decimal
from math import ceil
from multiprocessing import get_context
from os import makedirs, path, stat
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory

from msgspec import DecodeError, ValidationError, json
from struct import error as struct_error
from numpy import flatnonzero, partition
from pandas import DataFrame
from wrap_rocks import RocksDB

from ..utils.common import (
    HITS_COMPRESSION_DEFAULT,
    decode_db,
    dupes_db_path,
    get_orthoset,
    hits_db_path,
    log_worker_errors,
    require_db_bytes,
    run_root,
    run_tool,
    sequences_db_path,
)
from ..utils.core import get_temp_dir, log_step, logv, logerr, reset_lap
from ..utils.packed_dupes import decode_dupes
from ..utils.diamond_utils import (
    DIAMOND_EXTENSIONS,
    Hit,
    MAP_MODES,
    MINIMUM_CHUNKSIZE,
    MultiArgs,
    ProcessingArgs,
    ReporterHit,
    THREAD_CAP,
    _do_top_reference,
    _extract_hit_sequence,
    f64_le_threshold,
    header_run_bounds,
    _run_diamond,
    _run_internal_filters,
    _try_load_existing_results,
    rewrite_legacy_diamond_tsv,
    empty_file,
    get_head_to_seq,
    get_valid_variants,
    multi_filter,
    ref_taxa_index,
    ref_taxa_of,
    top_ref_row_mask,
    build_target_category_maps,
    drop_unmatchable_rows,
    hit_columns,
    parse_csv,
)

# ---------------------------------------------------------------------------
# Processing helpers
# ---------------------------------------------------------------------------


def count_taxa(df: DataFrame, taxon_index) -> list[tuple[str, int]]:
    """Return taxa ranked by unique-header frequency in the top 25% by score.

    The cut is taken by partitioning rather than nlargest, which sorts the whole
    frame to keep a quarter of it. Rows at the threshold are admitted in frame
    order up to the same row count, so the selected set matches nlargest's --
    and drop_duplicates below only cares about the set, not its order.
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

    # ref_taxa is gathered for the selected quarter only, never the whole frame.
    unique_pairs = DataFrame({
        "header": df["header"].to_numpy()[selected],
        "ref_taxa": ref_taxa_of(df, taxon_index, selected),
    }).drop_duplicates()
    # value_counts is already ordered by descending count; the Counter round
    # trip this replaces re-sorted it to reach the same order.
    return list(unique_pairs["ref_taxa"].value_counts().items())


@log_worker_errors
def process_lines(pargs: ProcessingArgs) -> tuple[str, int, dict[str, list[Hit]]]:
    """Process a chunk of Diamond TSV rows grouped by header.

    Returns (log_csv, multi_kick_count, gene_to_hits).
    """
    output: dict[str, list[Hit]] = defaultdict(list)
    multi_kicks = 0
    this_log: list = []

    df = pargs.grouped_data

    # Header rows are contiguous, so bounds come from one pass, not a groupby.
    # Column slices + .tolist() give the same objects .values did, far cheaper.
    starts, ends = header_run_bounds(df)
    # target/gene/ref and the gene_taxons test depend only on the target, so
    # resolve them per category and index by code inside the loop.
    categories = df["target"].cat.categories
    cat_target, cat_gene, cat_ref, cat_valid = (
        pargs.category_maps
        if pargs.category_maps is not None
        else build_target_category_maps(df, pargs.target_to_taxon, pargs.gene_taxons)
    )
    node_a, code_a, frame_a, evalue_a, score_a, qstart_a, qend_a = hit_columns(df)

    for group_start, group_end in zip(starts, ends):
        stop = group_end + 1
        node_c = node_a[group_start:stop].tolist()
        code_c = code_a[group_start:stop].tolist()
        frame_c = frame_a[group_start:stop].tolist()
        evalue_c = evalue_a[group_start:stop].tolist()
        score_c = score_a[group_start:stop].tolist()
        qstart_c = qstart_a[group_start:stop].tolist()
        qend_c = qend_a[group_start:stop].tolist()

        target_to_hits: dict[str, list[int]] = defaultdict(list)
        pool_scores: dict[str, float] = {}
        hits: list[Hit] = []

        for i in range(len(node_c)):
            code = code_c[i]
            if not cat_valid[code]:
                if cat_gene[code] is None:
                    # Matches the bare lookup this replaced.
                    raise KeyError(categories[code])
                continue

            frame = frame_c[i]
            qstart = qstart_c[i]
            qend = qend_c[i]

            # Negative frames have reversed coords
            if frame < 0:
                qend, qstart = qstart, qend

            target = cat_target[code]
            node = node_c[i]
            this_hit = Hit(
                node,
                target,
                frame,
                evalue_c[i],
                score_c[i],
                qstart,
                qend,
                cat_gene[code],
                f"{node}{target}{qstart}",
                cat_ref[code],
            )

            pool_scores[target] = pool_scores.get(target, 0) + this_hit.score
            target_to_hits[target].append(len(hits))
            hits.append(this_hit)

        # Filter targets whose summed score is < 90% of the best target
        if pool_scores:
            score_threshold = max(pool_scores.values()) * 0.9
            pool_filtered = [
                idx
                for target, indices in target_to_hits.items()
                if pool_scores[target] >= score_threshold
                for idx in indices
            ]
        else:
            pool_filtered = list(range(len(hits)))

        pool_filtered.sort(key=lambda x: hits[x].score, reverse=True)

        # Multi-gene filter
        kicks: set[str] = set()
        genes_present = {hits[i].gene for i in pool_filtered}
        if len(genes_present) > 1:
            result = multi_filter(
                MultiArgs([hits[i] for i in pool_filtered], pargs.debug)
            )
            kicks = result.this_kicks
            multi_kicks += result.kick_count
            if pargs.debug:
                this_log.extend(result.log)

        # Emit one hit per frame, skipping kicked UIDs
        frames_seen: set[int] = set()
        for i in pool_filtered:
            hit = hits[i]
            if hit.uid in kicks or hit.frame in frames_seen:
                continue
            output[hit.gene].append(hit)
            frames_seen.add(hit.frame)

    log_csv = "\n".join(
        ",".join(str(field) for field in line) for line in this_log
    )
    return log_csv, multi_kicks, output


# ---------------------------------------------------------------------------
# Chunking helpers
# ---------------------------------------------------------------------------


def _build_chunk_indices(
    df: DataFrame,
    headers,
    per_thread: int,
    chunks: int,
) -> list[tuple[int, int]]:
    """Compute (start, end) iloc ranges that split *df* by header boundaries.

    Each chunk spans roughly *per_thread* unique headers and must end on a
    header boundary: ``process_lines`` pools scores per header, so a split
    header would have two workers decide on partial data.
    """
    _, ends = header_run_bounds(df)
    indices: list[tuple[int, int]] = []
    end_index = -1

    for x, i in enumerate(range(0, len(headers), per_thread), 1):
        start_index = 0 if x == 1 else end_index + 1

        if x != chunks:
            # Clamp so a chunks/per_thread desync can never index past the end.
            end_index = int(ends[min(i + per_thread - 1, len(ends) - 1)])
        else:
            end_index = len(df) - 1

        indices.append((start_index, end_index))

    return indices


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
    # fork, not 3.14's forkserver default: forkserver workers re-import
    # sapphyre, pandas and pyarrow. Created before the frame exists, so the
    # fork is cheap.
    pool = get_context("fork").Pool(post_threads) if post_threads > 1 else None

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
    if gfm in MAP_MODES:
        hit_evalue_threshold = 15

    precise_hit_threshold = Decimal("0.1") ** Decimal(hit_evalue_threshold)
    precise_diamond_threshold = Decimal("0.1") ** Decimal(args.diamond_evalue)
    # Float equivalents for the vectorised DataFrame filters (float64-vs-Decimal
    # forces a per-element object-dtype loop); reproduces `col <= <Decimal>` exactly.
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
        rewrite_legacy_diamond_tsv(out_path, args.verbose)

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
            num_threads, gfm, args.verbose,
        )
        if df is None:
            return empty_file(None, nt_db, input_path, move_dir)
    else:
        log_step(
            "Found existing Diamond output.", "Calculating targets.",
            lap=True, elapsed=True,
        )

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

    taxon_index = ref_taxa_index(df, target_to_taxon)

    logv(f"Total hits: {len(df)}")
    most_common = count_taxa(df, taxon_index)

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Global count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    # One pass; get_valid_variants would otherwise rescan for the same set.
    target_has_hit = set(df["target"].unique())
    present_genes = {target_to_taxon[t][0] for t in target_has_hit}
    valid_variants = get_valid_variants(
        df, gfm, target_to_taxon, present_genes, target_has_hit,
    )

    log_step("Got Targets.", "Writing top reference alignment.", lap=True, elapsed=True)

    # ---- Top reference realignment ----
    top_ref_picked, quick_top_ref = _do_top_reference(
        args, orthoset_path, input_path, present_genes,
        target_to_taxon, set(), most_common, valid_variants, pool,
    )
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked))

    log_step("Wrote top refs.", "Processing data.", lap=True, elapsed=True)

    # ---- Evalue + ref_taxa filter ----
    if gfm != "multi":
        df = df[df["evalue"] <= hit_threshold_f]
    else:
        df = df[df["evalue"] <= diamond_threshold_f]
    df = df[top_ref_row_mask(df, taxon_index, quick_top_ref)]

    headers = df["header"].unique()

    if len(headers) > 0:
        output, multi_kicks, global_log = _process_all_chunks(
            df, headers, post_threads, target_to_taxon,
            top_ref_picked, args,
        )

        # ---- Internal filters ----
        log_step("Done!", "Doing internal filters", lap=True, elapsed=True)

        internal_kicks, node_list, internal_log = _run_internal_filters(
            output, pool, args.debug,
        )
        if args.debug:
            global_log.extend(internal_log)
        nodes_present = set(node_list)

        log_step("Filtering done.", "Writing to DB", lap=True, elapsed=True)

        output_items = list(output.items())

        db.put_bytes("getall:target_variants", json_encoder.encode(valid_variants))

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

        if pool is not None:
            pool.close()
            pool.join()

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
    num_threads, gfm, verbose,
) -> tuple[str, DataFrame | None]:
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
            num_threads, gfm, verbose,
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


# Set before the chunk pool is forked so workers inherit the frame instead of
# having every chunk pickled across a boundary that already existed.
_CHUNK_FRAME = None
_CHUNK_CONTEXT = None


def _process_range(arg):
    """Run process_lines over one chunk of the inherited frame."""
    index, start, end = arg
    target_to_taxon, gene_taxons, debug, category_maps = _CHUNK_CONTEXT
    return process_lines(ProcessingArgs(
        index, _CHUNK_FRAME.iloc[start: end + 1],
        target_to_taxon, gene_taxons, debug, category_maps,
    ))


def _process_all_chunks(
    df, headers, post_threads,
    target_to_taxon, top_ref_picked, args,
) -> tuple[dict[str, list[Hit]], int, list[str]]:
    """Chunk the DataFrame, run process_lines, merge results.

    Forks its own pool rather than taking main()'s: that one is created before
    the frame exists, so feeding it meant pickling every chunk out and every
    result back. Forked after the frame exists, workers inherit it
    copy-on-write and the dispatch carries two integers.
    """
    global _CHUNK_FRAME, _CHUNK_CONTEXT

    category_maps = build_target_category_maps(df, target_to_taxon, top_ref_picked)
    df = drop_unmatchable_rows(df, category_maps)
    headers = df["header"].unique()

    per_thread = ceil(len(headers) / post_threads)
    if per_thread <= MINIMUM_CHUNKSIZE:
        per_thread = MINIMUM_CHUNKSIZE
        chunks = ceil(len(headers) / per_thread)
    else:
        chunks = post_threads

    indices = _build_chunk_indices(df, headers, per_thread, chunks)
    ranges = [(i, s, e) for i, (s, e) in enumerate(indices)]

    _CHUNK_FRAME = df
    _CHUNK_CONTEXT = (target_to_taxon, top_ref_picked, args.debug, category_maps)
    try:
        if not ranges:
            encoded_data = []
        elif post_threads > 1:
            with get_context("fork").Pool(post_threads) as chunk_pool:
                encoded_data = list(
                    chunk_pool.imap(_process_range, ranges, chunksize=1)
                )
        else:
            encoded_data = [_process_range(r) for r in ranges]
    finally:
        _CHUNK_FRAME = None
        _CHUNK_CONTEXT = None

    del df

    log_step("Data processed.", "Consolidating threads", lap=True, elapsed=True)

    output: dict[str, list[Hit]] = defaultdict(list)
    multi_kicks = 0
    global_log: list[str] = []

    for log_csv, mkicks, this_output in encoded_data:
        for gene, hits in this_output.items():
            output[gene].extend(hits)
        multi_kicks += mkicks
        if args.debug and log_csv:
            global_log.append(log_csv)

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
                reporter, head_to_seq,
                args.map_full_seq, args.gene_finding_mode,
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
