from argparse import Namespace
from collections import Counter, defaultdict
from decimal import Decimal

from math import ceil
from multiprocessing import get_context
from multiprocessing.pool import Pool
from os import makedirs, path, stat
import subprocess
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory
from msgspec import json
from numpy import array
from pandas import Categorical, DataFrame

from ..utils.common import (
    HITS_COMPRESSION_DEFAULT,
    decode_db,
    get_orthoset,
    hits_db_path,
    log_worker_errors,
    run_root,
    run_tool,
    sequences_db_path,
    verify_and_clean_broken_iteration,
)
from wrap_rocks import RocksDB
from ..utils.core import log_step, logv, logerr, get_temp_dir, reset_lap
from ..utils.diamond_utils import (
    ConvertArgs,
    ConvertReturn,
    DIAMOND_EXTENSIONS,
    Hit,
    MAP_MODES,
    MINIMUM_CHUNKSIZE,
    MultiArgs,
    NodeWindow,
    ProcessingArgs,
    ReporterHit,
    THREAD_CAP,
    _do_top_reference,
    _extract_hit_sequence,
    _run_diamond,
    _run_internal_filters,
    _try_load_existing_results,
    empty_file,
    f64_le_threshold,
    get_hit_seqs_and_headers,
    get_valid_variants,
    header_run_bounds,
    iter_reconstructed_windows,
    multi_filter,
    ntbatch_absent,
    parse_csv,
)


@log_worker_errors
def process_lines(pargs: ProcessingArgs) -> tuple[dict[str, Hit], int, list[str]]:
    """Process a subset of lines from the Diamond tsv result.

    Args:
    ----
        pargs (ProcessingArgs): The arguments for processing the lines.

    Returns:
    -------
        tuple[dict[str, Hit], int, list[str]]:
            A tuple containing the dictionary of hits grouped by header,
            the number of hits kicked, and the list of kicked hits.
    """
    output = defaultdict(list)
    multi_kicks = 0
    this_log = []

    df = pargs.grouped_data

    # Hoist hot-loop attribute lookups to local names
    target_to_taxon = pargs.target_to_taxon
    gene_taxons = pargs.gene_taxons

    # Header rows are contiguous, so bounds come from one pass, not a groupby.
    # Column slices + .tolist() give the same objects .values did, far cheaper.
    starts, ends = header_run_bounds(df)
    col = [df[name].to_numpy() for name in df.columns]
    # 10 cols + merged ref_taxa; legacy TSVs lack scovhsp and put ref_taxa at 9.
    has_scovhsp = len(col) >= 11

    for group_start, group_end in zip(starts, ends):
        stop = group_end + 1
        node_c = col[0][group_start:stop].tolist()
        target_c = col[1][group_start:stop].tolist()
        frame_c = col[2][group_start:stop].tolist()
        evalue_c = col[3][group_start:stop].tolist()
        score_c = col[4][group_start:stop].tolist()
        qstart_c = col[5][group_start:stop].tolist()
        qend_c = col[6][group_start:stop].tolist()
        sstart_c = col[7][group_start:stop].tolist()
        send_c = col[8][group_start:stop].tolist()
        if has_scovhsp:
            match_c = col[9][group_start:stop].tolist()
            ref_taxa_c = col[10][group_start:stop].tolist()
        else:
            match_c = [None] * len(node_c)
            ref_taxa_c = col[9][group_start:stop].tolist()

        frame_to_hits = defaultdict(list)
        target_to_hits = defaultdict(list)
        pool_scores = defaultdict(float)

        hits = []
        has_gene_key = False
        for i in range(len(node_c)):
            # These values are referenced multiple times
            key = target_c[i]
            sstart = sstart_c[i]
            send = send_c[i]
            frame = frame_c[i]
            qstart = qstart_c[i]
            qend = qend_c[i]
            ref_taxa = ref_taxa_c[i]
            match = match_c[i]
            if i == 0:
                has_gene_key = "|" in key

            # Negative frames coords are in reverse order.
            if frame < 0:
                qend, qstart = qstart, qend

            # Get the gene and taxon from the target orthoset data
            if has_gene_key:
                target = key.split("|", 1)[1]
            else:
                target = key

            try:
                gene, ref, _ = target_to_taxon[key]
            except KeyError:
                print(
                    f"Diamond hit references unknown target {key!r} (header {node_c[i]!r}). "
                    f"This usually means the cached Diamond output at 'diamond/<sensitivity>.tsv[.gz]' "
                    f"is stale relative to the current orthoset. Delete the cached file and rerun, "
                    f"or regenerate the orthoset with Makeref --diamond."
                )
                raise RuntimeError(
                    f"Diamond hit references unknown target {key!r}"
                ) from None

            if ref_taxa not in gene_taxons[gene]:
                continue

            node = node_c[i]
            this_hit = Hit(
                node,
                target,
                frame,
                evalue_c[i],
                score_c[i],
                qstart,
                qend,
                sstart,
                send,
                gene,
                f"{node}{target}{qstart}",
                ref,
                match,
            )

            # Used to calculate the sum of each targets' individual scores
            pool_scores[target] += this_hit.score

            # Add the hit to a dict based on target
            target_to_hits[target].append(len(hits))
            hits.append(this_hit)

        if pool_scores:
            top_score = max(pool_scores.values())
            top_score *= 0.9

            # Filter hits based on target where the sum of scores is not greater than 90% of
            # the highest targets' sum.
            for target, indices in target_to_hits.items():
                if pool_scores[target] >= top_score:
                    for i in indices:
                        frame_to_hits[hits[i].frame].append(i)

        for indices in frame_to_hits.values():
            indices.sort(key=lambda x: hits[x].score, reverse=True)
            genes_present = {hits[i].gene for i in indices}

            # Run multi filter if hits map to multiple genes
            kicks = set()
            if len(genes_present) > 1:
                result = multi_filter(
                    MultiArgs([hits[i] for i in indices], pargs.debug)
                )
                kicks = result.this_kicks
                multi_kicks += result.kick_count

                if pargs.debug and kicks:
                    # Build a lookup of the top kept hit per gene for logging
                    kept = {}
                    for i in indices:
                        hit = hits[i]
                        if hit.uid not in kicks and hit.gene not in kept:
                            kept[hit.gene] = hit

                    for i in indices:
                        hit = hits[i]
                        if hit.uid not in kicks:
                            continue
                        # Find the top winner from a different gene
                        winner = None
                        for g, k in kept.items():
                            if g != hit.gene:
                                if winner is None or k.score > winner.score:
                                    winner = k
                        if winner:
                            this_log.append(
                                f"{hit.gene}, {hit.node}, {hit.score}, {hit.qstart}, {hit.qend}"
                                f" Multi kicked out by"
                                f" {winner.gene}, {winner.node}, {winner.score}, {winner.qstart}, {winner.qend}"
                            )
                        else:
                            this_log.append(
                                f"{hit.gene}, {hit.node}, {hit.score}, {hit.qstart}, {hit.qend}"
                                f" Multi kicked"
                            )

                gene_done = set()
                for i in indices:
                    hit = hits[i]
                    if hit.uid in kicks:
                        continue
                    if hit.gene in gene_done:
                        continue
                    gene_done.add(hit.gene)
                    output[hit.gene].append(hit)
            else:
                top_hit = hits[indices[0]]
                output[top_hit.gene].append(top_hit)

    return this_log, multi_kicks, output


def count_taxa(df, gfm, genome_score_filter, evalue_thresh):
    """Count unique (header, ref_taxa) pairs after applying score/evalue filters.

    Filters the DataFrame according to the gene-finding-mode:
      - "normal": keep hits where score > genome_score_filter
      - "map"/"mapmulti": keep hits where evalue <= evalue_thresh
      - other: no filter

    Returns:
        list[tuple[str, int]]: (taxon, count) pairs in descending frequency order,
            as produced by Counter.most_common().
    """
    # Initialize structures
    combined_count = Counter()

    # Apply score filters
    if gfm != "normal":
        if gfm in {"mapmulti", "map"}:
            filtered_df = df[df["evalue"] <= evalue_thresh]
        else:
            filtered_df = df
    else:
        filtered_df = df[df["score"] > genome_score_filter]

    logv(f"Hits after filter: {len(filtered_df)}")

    # 2. Drop duplicates to keep only unique (header, ref_taxa) pairs
    unique_pairs = filtered_df[["header", "ref_taxa"]].drop_duplicates()

    # 3. Efficiently count occurrences of each 'ref_taxa'
    ref_taxa_counts = unique_pairs["ref_taxa"].value_counts()

    # 4. Update the combined count dictionary
    combined_count.update(ref_taxa_counts.to_dict())

    # 5. Get the most common taxa
    most_common = combined_count.most_common()
    return most_common


@log_worker_errors
def convert_and_cull(this_args: ConvertArgs) -> ConvertReturn:
    """Converts a list of the larger Hit class to a smaller ReporterHit class and
    applies an evalue filter to the hits.

    Args:
    ----
        this_args (ConvertArgs): The arguments for the convert_and_cull function.
    Returns:
    -------
        ConvertReturn: A struct containing the gene and the list of ReporterHits.
    """
    output = []
    for hit in this_args.hits:
        if this_args.gfm == "multi" and hit.evalue > this_args.evalue:
            continue
        output.append(
            ReporterHit(
                hit.node,
                hit.frame,
                hit.evalue,
                hit.qstart,
                hit.qend,
                hit.gene,
                hit.ref,
                hit.score,
                hit.uid,
                None,
            ),
        )
    return ConvertReturn(this_args.gene, output)


# Set before the chunk pool is forked so workers inherit the frame instead of
# having every chunk pickled across a boundary that already existed.
_CHUNK_FRAME = None
_CHUNK_CONTEXT = None


def _process_range(arg):
    """Run process_lines over one chunk of the inherited frame."""
    index, start, end = arg
    target_to_taxon, gene_taxons, debug = _CHUNK_CONTEXT
    return process_lines(ProcessingArgs(
        index, _CHUNK_FRAME.iloc[start: end + 1],
        target_to_taxon, gene_taxons, debug,
    ))


def _process_all_chunks(
    df,
    headers,
    post_threads,
    target_to_taxon,
    top_ref_picked,
    pool,
    verbose,
    debug,
):
    """Chunk the hits frame by header span and run process_lines in parallel.

    Returns ``(output, multi_kicks, log_lines)`` where ``output`` maps
    gene -> list of hits.
    """
    per_thread = ceil(len(headers) / post_threads)
    if per_thread <= MINIMUM_CHUNKSIZE:
        per_thread = MINIMUM_CHUNKSIZE
        chunks = ceil(len(headers) / per_thread)
    else:
        chunks = post_threads

    # Header runs are contiguous, so the n-th unique header ends at ends[n].
    # Chunks must end on a header boundary: process_lines pools scores per
    # header, so a split header would have two workers decide on partial data.
    _, ends = header_run_bounds(df)

    indices = []
    end_index = 0  # Defensive init so the x>1 branch can never see an unbound name
    for x, i in enumerate(range(0, len(headers), per_thread), 1):
        start_index = 0 if x == 1 else end_index + 1

        if x != chunks:
            # Clamp to avoid IndexError if chunks/per_thread ever
            # desync from the actual loop count in a future refactor.
            end_index = int(ends[min(i + per_thread - 1, len(ends) - 1)])
        else:
            end_index = len(df) - 1

        indices.append((start_index, end_index))

    global _CHUNK_FRAME, _CHUNK_CONTEXT

    ranges = [(i, lo, hi) for i, (lo, hi) in enumerate(indices)]
    _CHUNK_FRAME = df
    _CHUNK_CONTEXT = (target_to_taxon, top_ref_picked, debug)
    try:
        if post_threads > 1:
            # Forked here rather than reusing main()'s pool: that one predates
            # the frame, so feeding it pickled every chunk out and every result
            # back. Workers now inherit the frame copy-on-write and the
            # dispatch carries an index and two offsets.
            with get_context("fork").Pool(post_threads) as chunk_pool:
                encoded_data = list(
                    chunk_pool.imap(_process_range, ranges, chunksize=1)
                )
        else:
            encoded_data = [_process_range(r) for r in ranges]
    finally:
        _CHUNK_FRAME = None
        _CHUNK_CONTEXT = None

    log_step("Data processed.", "Consolidating threads", lap=True, elapsed=True)

    output = defaultdict(list)
    multi_kicks = 0
    log_lines = []
    for this_log, mkicks, this_output in encoded_data:
        for gene, hits in this_output.items():
            output[gene].extend(hits)
        multi_kicks += mkicks
        if debug:
            log_lines.extend(this_log)

    return output, multi_kicks, log_lines


def _run_and_load_diamond(
    nt_db,
    recipe,
    diamond_db_path,
    out_path,
    extension_found,
    sensitivity,
    precise_diamond_threshold,
    top_amount,
    num_threads,
    gfm,
    verbose,
):
    """Load an existing Diamond TSV or run Diamond, returning the hits frame.

    Returns None when Diamond produced zero hits (the caller should then move
    the taxa to ``duds`` via ``empty_file``).
    """
    df = _try_load_existing_results(out_path, verbose)
    if df is not None:
        log_step("Found existing Diamond output.", "Calculating targets.", elapsed=True)
        return df

    with (
        TemporaryDirectory(dir=get_temp_dir()) as tmpdir,
        NamedTemporaryFile(
            dir=tmpdir,
        ) as input_file,
    ):
        if ntbatch_absent(nt_db):
            # Rebuild the window FASTA from pseq+coords (windows aren't stored).
            for node, window in iter_reconstructed_windows(nt_db):
                input_file.write(b">%d\n%b\n" % (node, window))
        else:
            for i in recipe:
                input_file.write(nt_db.get_bytes(f"ntbatch:{i}"))
        input_file.flush()

        if not extension_found:
            out_path += ".tsv"

        reset_lap()  # Reset timer
        out_path = _run_diamond(
            diamond_db_path,
            input_file.name,
            out_path,
            sensitivity,
            precise_diamond_threshold,
            top_amount,
            num_threads,
            gfm,
            verbose,
        )

    log_step("Diamond completed successfully.", "Reading file to memory", lap=True, elapsed=True)

    if stat(out_path).st_size == 0:
        logv("Diamond returned zero hits.", level=0)
        return None

    df = parse_csv(out_path)
    if df is None:
        logv("Diamond returned zero hits.", level=0)
        return None

    return df


def _write_hits_to_db(
    output,
    head_to_seq,
    db,
    gfm,
    precise_hit_threshold,
    post_threads,
    pool,
    args,
):
    """Convert+cull hits, attach NT sequences, and write ``gethits:*``.

    Returns ``(present_genes, passes)`` where ``present_genes`` is a list of
    ``(gene, count)`` pairs and ``passes`` the total hits written.
    """
    arguments = []
    # Convert the Decimal threshold to float once here so convert_and_cull's
    # hot-loop comparison is float-vs-float (hit.evalue is a pandas float).
    # Decimal<->float comparisons go through float conversion per element,
    # which is correct but ~10-100x slower than a native float compare.
    hit_evalue_cutoff = float(precise_hit_threshold)
    for gene, hits in output:
        arguments.append(
            ConvertArgs(
                hits,
                gene,
                hit_evalue_cutoff,
                gfm,
            ),
        )

    if post_threads > 1:
        converted = pool.map(convert_and_cull, arguments)
    else:
        converted = [convert_and_cull(arg) for arg in arguments]

    passes = 0
    encoder = json.Encoder()
    present_genes = []
    gene_to_hit_count = {}
    for result in converted:
        hits, gene = result.hits, result.gene

        if not hits:
            continue

        out = []
        for hit in hits:
            hit.seq = _extract_hit_sequence(
                hit, head_to_seq, args.map_full_seq, args.gene_finding_mode
            )
            out.append(hit)
        present_genes.append((gene, len(out)))

        passes += len(out)
        gene_to_hit_count[gene] = len(out)
        db.put_bytes(f"gethits:{gene}", encoder.encode(out))

    db.put_bytes("getall:gene_counts", encoder.encode(gene_to_hit_count))
    return present_genes, passes


def main(args: Namespace) -> bool:
    """Run the main process on the input path.

    Args:
    ----
        args (Namespace): The arguments for the program.
        input_path (str): The path to the input directory.

    Returns:
    -------
        bool: Whether the process was successful or not.
    """
    input_path = args.INPUT
    move_dir = "duds"  # Subfolder to move taxa to if they have no hits
    gfm = args.gene_finding_mode

    if gfm != "normal":
        print("Gene finding mode is enabled. Skipping top reference filters.")
        if gfm == "exonfinder" or gfm == "multi":
            args.top_ref_max = 200
            args.top_ref_min = -1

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
    post_threads = args.processes if args.processes < THREAD_CAP else THREAD_CAP
    pool = None
    if post_threads > 1:
        pool = Pool(post_threads)
    orthoset_db_path = path.join(orthoset_path, "rocksdb")
    diamond_db_path = path.join(
        orthoset_path,
        "diamond",
        orthoset + ".dmnd",
    )
    # Legacy db check
    if not path.exists(orthoset_db_path) or not path.exists(diamond_db_path):
        gen = False
        print("Could not find orthoset directory or diamond database.")
        if path.exists(f"{orthoset}.sqlite"):
            if (
                input(
                    f"Could not find orthoset DB at {orthoset_db_path}.\nDetected legacy orthoset: {orthoset}.sqlite\nWould you like to generate new Orthoset DB? Y/N: ",
                ).lower()
                == "y"
            ):
                print("Attempting to generate DB")
                run_tool(
                    [
                        "python3",
                        "-m",
                        "sapphyre",
                        "-p",
                        str(num_threads),
                        "Makeref",
                        f"{orthoset}.sqlite",
                        "-s",
                        orthoset,
                        "-all",
                    ],
                    "Orthoset regeneration (Makeref)",
                )
                gen = True
        if not gen:
            print("Aborting")
            return False

    nt_db_path = sequences_db_path(input_path)

    if not path.exists(orthoset_db_path):
        logerr(f"Orthoset database not found at {orthoset_db_path}. Please make sure Makeref has built this orthoset (with --diamond).")
        return False
    if not path.exists(nt_db_path):
        logerr(f"Sequence database not found at {nt_db_path}. Please make sure Prepare has run for this taxa.")
        return False

    # A previous run may have crashed mid-pipeline, leaving this iteration's
    # diamond/rocksdb/... half-written. Clear that partial output (keeping the
    # iterate spec) so we rebuild it cleanly instead of reusing broken state --
    # the manual workaround was deleting the iteration folder by hand.
    verify_and_clean_broken_iteration(input_path, args.orthoset)

    # Per-orthoset output root and directories
    orthoset_root = run_root(input_path, args.orthoset)
    makedirs(orthoset_root, exist_ok=True)
    diamond_path = path.join(orthoset_root, "diamond")
    if args.overwrite and path.exists(diamond_path):
        rmtree(diamond_path)
    makedirs(diamond_path, exist_ok=True)

    log_step("Done!", "Grabbing reference data from Orthoset DB", lap=True)
    orthoset_db = RocksDB(orthoset_db_path, read_only=True)

    target_to_taxon_raw = orthoset_db.get_bytes("getall:targetreference")
    if not target_to_taxon_raw:
        print(
            "Diamond DB is missing data. Try regenerating your diamond DB using 'Makeref --diamond'."
        )
        return False

    exclusive_refs = set()
    exclusive_refs_raw = orthoset_db.get_bytes("getall:exclusive_refs")
    if exclusive_refs_raw:
        exclusive_refs = set(exclusive_refs_raw.decode().split(","))

    target_to_taxon = decode_db(
        target_to_taxon_raw,
        dict[str, list[str | int]],
        "getall:targetreference",
        "Makeref --diamond",
    )
    if target_to_taxon is None:
        orthoset_db.close()
        return False

    orthoset_db.close()

    log_step("Got reference data.", "Grabbing NT sequences", lap=True, elapsed=True)

    # NT DB is created in prepare and never written to from here on, so open
    # read-only — this drops the RocksDB exclusive lock so other tools (and
    # parallel sapphyre invocations against the same taxa) aren't blocked.
    nt_db = RocksDB(nt_db_path, read_only=True)

    hit_evalue_threshold = args.hit_evalue
    if args.gene_finding_mode in MAP_MODES:
        hit_evalue_threshold = 15

    precise_hit_threshold = Decimal("0.1") ** Decimal(
        hit_evalue_threshold,
    )
    precise_diamond_threshold = Decimal("0.1") ** Decimal(
        args.diamond_evalue,
    )
    # Float equivalents for the vectorised DataFrame filters below. Comparing a
    # float64 column against a Decimal forces a per-element object-dtype loop;
    # f64_le_threshold reproduces `col <= <Decimal>` bit-for-bit as float<=float.
    hit_threshold_f = f64_le_threshold(precise_hit_threshold)
    diamond_threshold_f = f64_le_threshold(precise_diamond_threshold)

    if ntbatch_absent(nt_db):
        # Windows are rebuilt from pseq + original_coords; there is no recipe,
        # and the diamond input FASTA is reconstructed (see the builder below).
        recipe = []
    else:
        recipe = nt_db.get("getall:batches")
        if recipe:
            recipe = recipe.split(",")
        else:
            msg = "Nucleotide sequences not found in database. Did Prepare succesfully finish?"
            raise ValueError(
                msg,
            )
    out_path = path.join(diamond_path, sensitivity)
    extension_found = False
    for extension in DIAMOND_EXTENSIONS:
        possible = out_path + extension
        if path.exists(possible):
            out_path = possible
            extension_found = True
            break

    log_step("Got NT sequences.", "Running Diamond", lap=True, elapsed=True)

    df = _run_and_load_diamond(
        nt_db,
        recipe,
        diamond_db_path,
        out_path,
        extension_found,
        sensitivity,
        precise_diamond_threshold,
        top_amount,
        num_threads,
        gfm,
        args.verbose,
    )
    if df is None:
        return empty_file(None, nt_db, input_path, move_dir)

    db = RocksDB(
        hits_db_path(input_path, args.orthoset),
        compression=getattr(args, "hits_compression", HITS_COMPRESSION_DEFAULT),
    )
    # Diamond rewrites these hits every run, so skip the WAL (~3x faster
    # writes); close() still flushes the memtable to SST.
    db.disable_wal()

    global_log = []
    genome_score_filter = 200  # Default value for genome score filter

    # Attach ref_taxa: one lookup per distinct target, no whole-frame copy.
    # Trailing None maps code -1 (absent target) to None, as the merge gave NaN.
    ref_taxa_lookup = array(
        [
            target_to_taxon[t][1] if t in target_to_taxon else None
            for t in df["target"].cat.categories
        ]
        + [None],
        dtype=object,
    )
    df["ref_taxa"] = Categorical(ref_taxa_lookup[df["target"].cat.codes.to_numpy()])

    # Total Hits
    logv(f"Total hits: {len(df)}")
    # Average score
    logv(f"Average score: {df['score'].mean()}")
    # Average evalue
    logv(f"Average evalue: {df['evalue'].mean()}")
    most_common = count_taxa(df, gfm, genome_score_filter, hit_threshold_f)

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Global count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    # DOING VARIANT FILTER
    # One pass; get_valid_variants would otherwise rescan for the same set.
    target_has_hit = set(df["target"].unique())
    present_genes = {target_to_taxon[target][0] for target in target_has_hit}
    valid_variants = get_valid_variants(
        df, gfm, target_to_taxon, present_genes, target_has_hit,
    )

    log_step("Got Targets.", "Writing top reference alignment.", lap=True, elapsed=True)

    top_ref_picked, quick_top_ref = _do_top_reference(
        args,
        orthoset_path,
        input_path,
        present_genes,
        target_to_taxon,
        exclusive_refs,
        most_common,
        valid_variants,
        pool,
    )
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked))

    log_step("Wrote top refs.", "Processing data.", lap=True, elapsed=True)
    if not gfm == "multi":
        df = df[df["evalue"] <= hit_threshold_f]
    else:
        df = df[df["evalue"] <= diamond_threshold_f]
    df = df[
        df["ref_taxa"].isin(quick_top_ref)
    ]  # Quickly filter out hits that are not in the top refs
    headers = df["header"].unique()

    if len(headers) > 0:
        output, multi_kicks, chunk_log = _process_all_chunks(
            df,
            headers,
            post_threads,
            target_to_taxon,
            top_ref_picked,
            pool,
            args.verbose,
            args.debug,
        )
        del df
        if args.debug:
            global_log.extend(chunk_log)

        log_step("Done!", "Doing internal filters", lap=True, elapsed=True)

        internal_kicks, node_list, internal_log = _run_internal_filters(
            output, pool, args.debug
        )
        if args.debug:
            global_log.extend(internal_log)

        log_step("Filtering done.", "Writing to DB", lap=True, elapsed=True)

        output = output.items()

        db.put_bytes(
            "getall:target_variants",
            json_encoder.encode(valid_variants),
        )
        del valid_variants

        # filtered_headers keeps the full +/-window membership set (the reporter
        # re-reads those headers' sequences), but head_to_seq now materialises
        # sequence bytes for the hit nodes only -- the sole thing _write_hits_to_db
        # reads -- instead of the ~200x-larger window neighbourhood.
        hit_nodes = set(node_list)
        head_to_seq, filtered_headers = get_hit_seqs_and_headers(
            nt_db, recipe, NodeWindow(node_list, args.cluster_max_distance), hit_nodes
        )

        present_genes, passes = _write_hits_to_db(
            output,
            head_to_seq,
            db,
            gfm,
            precise_hit_threshold,
            post_threads,
            pool,
            args,
        )
        if post_threads > 1:
            pool.close()
            pool.join()

        if args.debug and global_log:
            log_dir = path.join(orthoset_root, "logs")
            makedirs(log_dir, exist_ok=True)
            with open(path.join(log_dir, "diamond.log"), "w") as fp:
                fp.write("\n".join(global_log))
        logv(f"{multi_kicks} multi kicks")
        logv(f"{internal_kicks} internal kicks")
        logv(f"Wrote {passes} results after {multi_kicks+internal_kicks} kicks.")

        present_genes.sort(key=lambda x: x[1], reverse=True)
        present_genes = [i[0] for i in present_genes]
        db.put("getall:presentgenes", ",".join(present_genes))

        db.put_bytes(
            "getall:filtered_headers",
            json_encoder.encode(filtered_headers),
        )

        del head_to_seq

    else:
        logv("No hits in output.", level=0)
        db.put("getall:presentgenes", "")
        # Move folder to dud
        return empty_file(db, nt_db, input_path, move_dir)

    db.close()  # flushes then releases the handle
    # nt_db opened read_only above; nothing to flush.
    nt_db.close()

    log_step("Done!", "overall.", elapsed=True)

    return True
