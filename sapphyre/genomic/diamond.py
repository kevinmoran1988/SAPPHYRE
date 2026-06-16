from argparse import Namespace
from collections import Counter, defaultdict
from decimal import Decimal

from numpy import where
from math import ceil
from multiprocessing.pool import Pool
from os import listdir, makedirs, path, remove, stat
import subprocess
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory
from msgspec import json
from pandas import DataFrame

from ..utils.common import (
    get_orthoset,
    hits_db_path,
    run_root,
    sequences_db_path,
    top_dir,
)
from wrap_rocks import RocksDB
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import printv, get_temp_dir
from ..utils.diamond_utils import (
    ConvertArgs,
    ConvertReturn,
    DIAMOND_EXTENSIONS,
    Hit,
    InternalArgs,
    MAP_MODES,
    MINIMUM_CHUNKSIZE,
    MINIMUM_HEADERS,
    MultiArgs,
    NodeWindow,
    OVERSHOOT_AMOUNT,
    ProcessingArgs,
    ReporterHit,
    THREAD_CAP,
    _extract_hit_sequence,
    _run_diamond,
    _try_load_existing_results,
    empty_file,
    get_head_to_seq,
    get_valid_variants,
    internal_filter,
    multi_filter,
    parse_csv,
    top_reference_realign,
)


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

    # Grab groups of data based on base header. sort=False since the
    # chunking logic already hands us rows contiguously grouped by header,
    # so pandas re-sorting them is pure overhead.
    for _, header_df in df.groupby("header", sort=False):
        frame_to_hits = defaultdict(list)
        target_to_hits = defaultdict(list)
        pool_scores = defaultdict(float)

        hits = []
        has_gene_key = False
        for i, row in enumerate(header_df.values):
            # These values are referenced multiple times
            key = row[1]
            sstart = row[7]
            send = row[8]
            frame = row[2]
            qstart = row[5]
            qend = row[6]
            # Current Diamond outfmt produces 10 columns (incl. scovhsp at
            # index 9), plus ref_taxa merged as column 10 → 11 total.
            # Legacy cached TSVs may lack scovhsp, giving only 10 columns
            # with ref_taxa at index 9 instead.
            if len(row) < 11:
                ref_taxa = row[9]
                match = None
            else:
                ref_taxa = row[10]
                match = row[9]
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
                    f"Diamond hit references unknown target {key!r} (header {row[0]!r}). "
                    f"This usually means the cached Diamond output at 'diamond/<sensitivity>.tsv[.gz]' "
                    f"is stale relative to the current orthoset. Delete the cached file and rerun, "
                    f"or regenerate the orthoset with Makeref --diamond."
                )
                raise RuntimeError(
                    f"Diamond hit references unknown target {key!r}"
                ) from None

            if ref_taxa not in gene_taxons[gene]:
                continue

            this_hit = Hit(
                row[0],
                target,
                row[2],
                row[3],
                row[4],
                qstart,
                qend,
                sstart,
                send,
                gene,
                f"{row[0]}{target}{qstart}",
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


def count_taxa(df, gfm, genome_score_filter, evalue_thresh, verbose=0):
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

    # Average length abs(qend - qstart)
    average_length = (df["qend"] - df["qstart"]).abs().mean()
    printv(f"Average length: {average_length}", verbose, 1)

    # Apply score filters
    if gfm != "normal":
        if gfm in {"mapmulti", "map"}:
            filtered_df = df[df["evalue"] <= evalue_thresh]
        else:
            filtered_df = df
    else:
        filtered_df = df[df["score"] > genome_score_filter]

    printv(f"Hits after filter: {len(filtered_df)}", verbose, 1)

    # 2. Drop duplicates to keep only unique (header, ref_taxa) pairs
    unique_pairs = filtered_df[["header", "ref_taxa"]].drop_duplicates()

    # 3. Efficiently count occurrences of each 'ref_taxa'
    ref_taxa_counts = unique_pairs["ref_taxa"].value_counts()

    # 4. Update the combined count dictionary
    combined_count.update(ref_taxa_counts.to_dict())

    # 5. Get the most common taxa
    most_common = combined_count.most_common()
    return most_common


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


def _find_header_end_index(
    df: DataFrame,
    start_index: int,
    last_header: str,
    fallback_end: int,
) -> int:
    """Return the row index where ``last_header``'s span ends, for chunking."""
    matches = where(df.iloc[start_index:]["header"].values == last_header)[0]
    if len(matches) > 0:
        return int(matches[-1] + start_index)

    # Fallback: find last occurrence at/after start_index, or advance by fallback_end.
    all_matches = where(df["header"].values == last_header)[0]
    if len(all_matches) > 0:
        after = all_matches[all_matches >= start_index]
        if len(after) > 0:
            return int(after[-1])

    return min(fallback_end, len(df) - 1)


def _process_all_chunks(
    df,
    headers,
    post_threads,
    target_to_taxon,
    top_ref_picked,
    pool,
    time_keeper,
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

    # Large header sets get a safety multiplier on the estimated chunk end
    # to absorb uneven distributions; small sets stay tight.
    overshoot = 1.0 if len(headers) < MINIMUM_HEADERS else OVERSHOOT_AMOUNT
    estimated_end = ceil((len(df) / chunks) * overshoot)

    indices = []
    end_index = 0  # Defensive init so the x>1 branch can never see an unbound name
    for x, i in enumerate(range(0, len(headers), per_thread), 1):
        start_index = 0 if x == 1 else end_index + 1

        if x != chunks:
            # Clamp to avoid IndexError if chunks/per_thread ever
            # desync from the actual loop count in a future refactor.
            last_header = headers[min(i + per_thread - 1, len(headers) - 1)]
            end_index = _find_header_end_index(
                df,
                start_index,
                last_header,
                start_index + estimated_end - 1,
            )
        else:
            end_index = len(df) - 1

        indices.append((start_index, end_index))

    arguments = (
        ProcessingArgs(
            i,
            df.iloc[index[0] : index[1] + 1],
            target_to_taxon,
            top_ref_picked,
            debug,
        )
        for i, index in enumerate(indices)
    )

    if post_threads > 1:
        encoded_data = pool.map(process_lines, arguments)
    else:
        encoded_data = [process_lines(arg) for arg in arguments]

    printv(
        f"Data processed. Took: {time_keeper.lap():.2f}s. Elapsed: {time_keeper.differential():.2f}s. Consolidating threads",
        verbose,
    )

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
    time_keeper,
):
    """Load an existing Diamond TSV or run Diamond, returning the hits frame.

    Returns None when Diamond produced zero hits (the caller should then move
    the taxa to ``duds`` via ``empty_file``).
    """
    df = _try_load_existing_results(out_path, verbose)
    if df is not None:
        printv(
            f"Found existing Diamond output. Elapsed time {time_keeper.differential():.2f}s. Calculating targets.",
            verbose,
        )
        return df

    with (
        TemporaryDirectory(dir=get_temp_dir()) as tmpdir,
        NamedTemporaryFile(
            dir=tmpdir,
        ) as input_file,
    ):
        for i in recipe:
            input_file.write(nt_db.get_bytes(f"ntbatch:{i}"))
        input_file.flush()

        if not extension_found:
            out_path += ".tsv"

        time_keeper.lap()  # Reset timer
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

    printv(
        f"Diamond completed successfully. Took: {time_keeper.lap():.2f}s. Elapsed time {time_keeper.differential():.2f}s. Reading file to memory",
        verbose,
    )

    if stat(out_path).st_size == 0:
        printv("Diamond returned zero hits.", verbose, 0)
        return None

    df = parse_csv(out_path)
    if df is None:
        printv("Diamond returned zero hits.", verbose, 0)
        return None

    return df


def _do_top_reference(
    orthoset_path,
    input_path,
    args,
    gfm,
    present_genes,
    target_to_taxon,
    exclusive_refs,
    most_common,
    valid_variants,
    pool,
    post_threads,
    db,
):
    """Select + realign top references per gene; return (picked, quick lookup).

    ``picked`` maps gene -> chosen reference taxa; ``quick`` is the flat set of
    all picked refs used to filter the hits frame.  Also persists
    ``getall:valid_refs`` to the hits DB.
    """
    orthoset_raw_path = path.join(orthoset_path, "raw")
    orthoset_aln_path = path.join(orthoset_path, "aln")
    orthoset_trimmed_path = path.join(orthoset_path, "trimmed")
    orthoset_clean_path = path.join(orthoset_path, "cleaned")
    orthoset_final_path = path.join(orthoset_path, "final")
    top_path = top_dir(input_path, args.orthoset)

    if args.regen_top and path.exists(top_path):
        rmtree(top_path)
    makedirs(top_path, exist_ok=True)

    gene_target_to_taxa = defaultdict(dict)
    for target, (gene, taxa, _) in target_to_taxon.items():
        if "|" in target:
            target = target.split("|", 1)[1]
        gene_target_to_taxa[gene][target] = taxa

    ortho_path = orthoset_raw_path
    suffix = ".fa"
    for possible_path in [
        orthoset_final_path,
        orthoset_clean_path,
        orthoset_trimmed_path,
        orthoset_aln_path,
    ]:
        if path.exists(possible_path):
            ortho_path = possible_path
            suffix = ".aln.fa"
            break

    arguments = []
    most_common_lookup = dict(most_common)
    for gene in present_genes:
        arguments.append(
            (
                exclusive_refs,
                args.compress,
                gfm,
                ortho_path,
                suffix,
                most_common_lookup,
                gene_target_to_taxa[gene],
                valid_variants[gene],
                top_path,
                gene,
                args.top_ref_min,
                args.top_ref_max,
                args.top_ref_limit,
                args.align_method,
            )
        )

    # Delete any existing files that are not in the present genes
    for item in listdir(top_path):
        if item.split(".", 1)[0] not in present_genes and ".aln.fa" in item:
            remove(path.join(top_path, item))

    if post_threads > 1:
        top_ref_result = pool.starmap(top_reference_realign, arguments)
    else:
        top_ref_result = [top_reference_realign(*arg) for arg in arguments]

    top_ref_picked = dict(top_ref_result)
    quick_top_ref = set()
    for gene in present_genes:
        quick_top_ref.update(top_ref_picked[gene])
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked))

    return top_ref_picked, quick_top_ref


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
                hit, head_to_seq, args.map_full_sequence, args.gene_finding_mode
            )
            out.append(hit)
        present_genes.append((gene, len(out)))

        passes += len(out)
        gene_to_hit_count[gene] = len(out)
        db.put_bytes(f"gethits:{gene}", encoder.encode(out))

    db.put_bytes("getall:gene_counts", encoder.encode(gene_to_hit_count))
    return present_genes, passes


def _run_internal_filters(output, post_threads, pool, debug):
    """Run the per-gene internal-overlap filter, mutating ``output`` in place.

    Returns ``(internal_kicks, hit_nodes, log_lines)``.  ``hit_nodes`` is the
    raw list of all hit node ids (the +/-window is applied lazily later via
    ``NodeWindow``).
    """
    requires_internal = defaultdict(dict)
    internal_order = []
    hit_nodes: list[int] = []
    for gene, hits in output.items():
        this_counter = Counter([i.node for i in hits]).most_common()
        hit_nodes.extend(h.node for h in hits)

        if this_counter[0][1] > 1:
            this_hits = sum(i[1] for i in this_counter if i[1] > 1)
            this_common = {i[0] for i in this_counter if i[1] > 1}
            for hit in [i for i in hits if i.node in this_common]:
                requires_internal[gene].setdefault(hit.node, []).append(hit)

            internal_order.append((gene, this_hits))
    internal_order.sort(key=lambda x: x[1], reverse=True)
    if post_threads > 1:
        internal_results = pool.map(
            internal_filter,
            [
                InternalArgs(
                    gene,
                    list(requires_internal[gene].values()),
                    debug,
                )
                for gene, _ in internal_order
            ],
        )
    else:
        internal_results = [
            internal_filter(
                InternalArgs(
                    gene,
                    list(requires_internal[gene].values()),
                    debug,
                )
            )
            for gene, _ in internal_order
        ]

    internal_kicks = 0
    log_lines = []
    for result in internal_results:
        internal_kicks += result.kick_count
        if debug:
            log_lines.extend(result.log)

        output[result.gene] = [
            i for i in output[result.gene] if i.uid not in result.this_kicks
        ]

    return internal_kicks, hit_nodes, log_lines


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
        args.genome_score_filter = 0.0
        if gfm == "exonfinder" or gfm == "multi":
            args.top_ref_max = 200
            args.top_ref_min = -1

    json_encoder = json.Encoder()

    time_keeper = TimeKeeper(KeeperMode.DIRECT)
    orthoset = args.orthoset
    orthosets_dir = args.orthoset_input

    orthoset_path = get_orthoset(orthosets_dir, orthoset, input_path)

    sensitivity = args.sensitivity.lower()
    top_amount = args.top

    taxa = path.basename(input_path)
    printv(f"Processing: {taxa}", args.verbose, 0)
    printv("Grabbing necessary directories.", args.verbose)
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
                subprocess.run(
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
                    check=True,
                )
                gen = True
        if not gen:
            print("Aborting")
            return False

    nt_db_path = sequences_db_path(input_path)

    if not path.exists(nt_db_path):
        printv(
            "Could not find NT database. Either your dataset is corrupt or Prepare has failed to run.",
            args.verbose,
            0,
        )
        raise FileNotFoundError(nt_db_path)

    # Per-orthoset output root and directories
    orthoset_root = run_root(input_path, args.orthoset)
    makedirs(orthoset_root, exist_ok=True)
    diamond_path = path.join(orthoset_root, "diamond")
    if args.overwrite and path.exists(diamond_path):
        rmtree(diamond_path)
    makedirs(diamond_path, exist_ok=True)

    printv(
        f"Done! Took: {time_keeper.lap():.2f}s. Grabbing reference data from Orthoset DB",
        args.verbose,
    )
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

    target_to_taxon = json.decode(
        target_to_taxon_raw,
        type=dict[str, list[str | int]],
    )

    orthoset_db.close()

    printv(
        f"Got reference data. Took: {time_keeper.lap():.2f}s. Elapsed: {time_keeper.differential():.2f}s. Grabbing NT sequences",
        args.verbose,
    )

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

    printv(
        f"Got NT sequences. Took: {time_keeper.lap():.2f}s. Elapsed: {time_keeper.differential():.2f}s. Running Diamond",
        args.verbose,
    )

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
        time_keeper,
    )
    if df is None:
        return empty_file(None, nt_db, input_path, move_dir)

    db = RocksDB(hits_db_path(input_path, args.orthoset))

    global_log = []
    genome_score_filter = 200  # Default value for genome score filter

    # Assuming df is your DataFrame
    # 1. Create a Series for vectorized mapping from target_to_taxon dictionary
    target_taxon_df = DataFrame.from_dict(
        {k: v[1] for k, v in target_to_taxon.items()},
        orient="index",
        columns=["ref_taxa"],
    )

    # 2. Map 'target' column to 'ref_taxa'
    df = df.merge(target_taxon_df, left_on="target", right_index=True, how="left")

    # Total Hits
    printv(f"Total hits: {len(df)}", args.verbose, 1)
    # Average score
    printv(f"Average score: {df['score'].mean()}", args.verbose, 1)
    # Average evalue
    printv(f"Average evalue: {df['evalue'].mean()}", args.verbose, 1)
    most_common = count_taxa(
        df, gfm, genome_score_filter, precise_hit_threshold, args.verbose
    )

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Global count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    # DOING VARIANT FILTER
    present_genes = {target_to_taxon[target][0] for target in df["target"].unique()}
    valid_variants = get_valid_variants(df, gfm, target_to_taxon, present_genes)

    printv(
        f"Got Targets. Took: {time_keeper.lap():.2f}s. Elapsed: {time_keeper.differential():.2f}s. Writing top reference alignment.",
        args.verbose,
    )

    top_ref_picked, quick_top_ref = _do_top_reference(
        orthoset_path,
        input_path,
        args,
        gfm,
        present_genes,
        target_to_taxon,
        exclusive_refs,
        most_common,
        valid_variants,
        pool,
        post_threads,
        db,
    )

    printv(
        f"Wrote top refs. Took: {time_keeper.lap():.2f}s. Elapsed: {time_keeper.differential():.2f}s. Processing data.",
        args.verbose,
    )
    if not gfm == "multi":
        df = df[df["evalue"] <= precise_hit_threshold]
    else:
        df = df[df["evalue"] <= precise_diamond_threshold]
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
            time_keeper,
            args.verbose,
            args.debug,
        )
        del df
        if args.debug:
            global_log.extend(chunk_log)

        printv(
            f"Done! Took {time_keeper.lap():.2f}s. Elapsed time {time_keeper.differential():.2f}s. Doing internal filters",
            args.verbose,
        )

        internal_kicks, hit_nodes, internal_log = _run_internal_filters(
            output, post_threads, pool, args.debug
        )
        if args.debug:
            global_log.extend(internal_log)

        printv(
            f"Filtering done. Took {time_keeper.lap():.2f}s."
            + f" Elapsed time {time_keeper.differential():.2f}s. Writing to DB",
            args.verbose,
        )

        output = output.items()

        db.put_bytes(
            "getall:target_variants",
            json_encoder.encode(valid_variants),
        )
        del valid_variants

        head_to_seq = get_head_to_seq(
            nt_db, recipe, NodeWindow(hit_nodes, args.cluster_max_distance)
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
        printv(
            f"{multi_kicks} multi kicks",
            args.verbose,
        )
        printv(
            f"{internal_kicks} internal kicks",
            args.verbose,
        )
        printv(
            f"Wrote {passes} results after {multi_kicks+internal_kicks} kicks.",
            args.verbose,
        )

        present_genes.sort(key=lambda x: x[1], reverse=True)
        present_genes = [i[0] for i in present_genes]
        db.put("getall:presentgenes", ",".join(present_genes))

        db.put_bytes(
            "getall:filtered_headers",
            json_encoder.encode(list(head_to_seq.keys())),
        )

        del head_to_seq

    else:
        printv("No hits in output.", args.verbose, 0)
        db.put("getall:presentgenes", "")
        # Move folder to dud
        return empty_file(db, nt_db, input_path, move_dir)

    db.close()  # flushes then releases the handle
    # nt_db opened read_only above; nothing to flush.
    nt_db.close()

    printv(f"Done! Took {time_keeper.differential():.2f}s overall.", args.verbose)

    return True
