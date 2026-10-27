from argparse import Namespace
from collections import Counter, defaultdict
from decimal import Decimal

from os import makedirs, path, stat
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory
from msgspec import json
from msgspec.structs import replace as struct_replace
import polars as pl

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
from ..utils.packed_coords import decode_coords
from ..utils.reporter_utils import normalize_gene_name
from ..utils.worker_pool import get_shared_pool
from ..utils.diamond_utils import (
    ConvertArgs,
    ConvertReturn,
    DIAMOND_EXTENSIONS,
    GROUPED_MODES,
    Hit,
    MAP_MODES,
    NodeWindow,
    coords_scaffold,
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
    ntbatch_absent,
    ref_taxa_index,
    unknown_target_error,
    count_genes_per_taxon,
    gene_index,
    top_ref_row_mask,
    select_hits,
    parse_csv,
    write_reconstructed_windows,
)


def count_taxa(df, taxon_index, gfm, genome_score_filter, evalue_thresh, target_to_taxon):
    """Count the genes each reference taxon hits, after applying score/evalue filters.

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

    # Apply score filters as a row mask; None keeps every row.
    if gfm != "normal":
        if gfm in {"mapmulti", "map"}:
            rows = df["evalue"].to_numpy() <= evalue_thresh
        else:
            rows = None
    else:
        rows = df["score"].to_numpy() > genome_score_filter

    logv(f"Hits after filter: {len(df) if rows is None else int(rows.sum())}")

    # 2. Distinct genes per ref_taxa, by count descending. Capped at one per
    # gene so a repeat-like reference can't out-rank taxa that fit the gene.
    ref_taxa_counts = count_genes_per_taxon(
        df, taxon_index, gene_index(df, target_to_taxon), rows,
    )

    # 3. Update the combined count dictionary
    combined_count.update(dict(ref_taxa_counts))

    # 4. Get the most common taxa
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


def _process_hits(df, target_to_taxon, top_ref_picked, debug):
    """Run the per-header hit filters over the whole frame.

    Vectorised in polars; the per-chunk process pool this replaced spent more
    time pickling results back than filtering.

    Returns ``(output, multi_kicks, log_lines)`` where ``output`` maps
    gene -> list of hits.
    """
    output, multi_kicks, log_lines = select_hits(
        df, target_to_taxon, top_ref_picked, genome=True, debug=debug,
    )
    log_step("Data processed.", "Doing internal filters", lap=True, elapsed=True)
    return output, multi_kicks, log_lines if debug else []


def _group_reference_entries(ref_groups, valid_variants, target_to_taxon):
    """Each group gene's ``valid_refs`` taxa and ``target_variants``, from its base gene's."""
    picked, variants = {}, {}
    for gene, groups in ref_groups.items():
        base_variants = valid_variants.get(gene, [])
        for group_gene, members in groups.items():
            wanted = set(members)
            variants[group_gene] = [
                v for v in base_variants if (v.split("|", 1)[1] if "|" in v else v) in wanted
            ]
            picked[group_gene] = [
                entry[1] for h in members
                if (entry := target_to_taxon.get(f"{gene}|{h}") or target_to_taxon.get(h))
            ]
    return picked, variants


def _split_into_groups(output, ref_groups, original_coords, max_intron_bp):
    """Replace each grouped gene's hits in ``output`` with its group genes' hits.

    Loci are built as hmmsearch builds them: a gene's hits on one scaffold, merged
    while the next start is within ``max_intron_bp`` of the locus end. A group gene
    gets every hit of each locus where one of its own references has a hit.
    """
    for gene, groups in ref_groups.items():
        hits = output.pop(gene, None)
        if not hits:
            continue
        group_of = {h: g for g, members in groups.items() for h in members}
        by_scaffold = defaultdict(list)
        for i, hit in enumerate(hits):
            meta = original_coords.get(str(hit.node))
            by_scaffold[meta[0] if meta else None].append((meta[1] if meta else 0, i))
        locus_of, n_loci = {}, 0
        for scaffold, starts in by_scaffold.items():
            starts.sort()
            end = None
            for start, i in starts:
                if scaffold is None or end is None or start - end > max_intron_bp:
                    n_loci += 1
                    end = start
                end = max(end, start)
                locus_of[i] = n_loci
        locus_groups = defaultdict(set)
        for i, hit in enumerate(hits):
            group_gene = group_of.get(hit.target)
            if group_gene is not None:
                locus_groups[locus_of[i]].add(group_gene)
        first_group = next(iter(groups))
        for i, hit in enumerate(hits):
            # A locus hit only through references left out of every top file goes to the first group.
            for group_gene in sorted(locus_groups.get(locus_of[i]) or (first_group,)):
                output.setdefault(group_gene, []).append(struct_replace(hit, gene=group_gene))


def _run_and_load_diamond(
    nt_db,
    nt_db_path,
    recipe,
    diamond_db_path,
    out_path,
    extension_found,
    sensitivity,
    precise_diamond_threshold,
    top_amount,
    num_threads,
    pool,
    post_threads,
    gfm,
    verbose,
    table=1,
    min_orf=30,
):
    """Load an existing Diamond TSV or run Diamond, returning the hits frame.

    Returns None when Diamond produced zero hits (the caller should then move
    the taxa to ``duds`` via ``empty_file``).
    """
    df = _try_load_existing_results(out_path, verbose)
    if df is not None:
        log_step(
            "Found existing Diamond output.", "Calculating targets.",
            lap=True, elapsed=True,
        )
        return df

    with (
        TemporaryDirectory(dir=get_temp_dir()) as tmpdir,
        NamedTemporaryFile(
            dir=tmpdir,
        ) as input_file,
    ):
        if ntbatch_absent(nt_db):
            # Rebuild the window FASTA from pseq+coords (windows aren't stored).
            write_reconstructed_windows(
                nt_db, nt_db_path, input_file, pool, post_threads
            )
            log_step(
                "Rebuilt Diamond input windows.", "Running Diamond",
                lap=True, elapsed=True,
            )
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
            table,
            min_orf,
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
    # hot-loop comparison is float-vs-float (hit.evalue is a Python float).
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

    if pool is not None:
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
            # Group size: a gene with more hit references is split into groups of similar ones.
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
    pool = get_shared_pool(post_threads)  # forked once per run, not per taxa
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

    ref_orders = {}
    if gfm in GROUPED_MODES:
        raw_orders = orthoset_db.get_bytes("getall:reforder")
        if raw_orders:
            ref_orders = json.decode(raw_orders, type=dict[str, list[str]])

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
    # Float thresholds so the evalue filters below compare float to float;
    # f64_le_threshold reproduces `col <= <Decimal>` bit-for-bit.
    hit_threshold_f = f64_le_threshold(precise_hit_threshold)
    diamond_threshold_f = f64_le_threshold(precise_diamond_threshold)

    rebuild_windows = ntbatch_absent(nt_db)
    if rebuild_windows:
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

    # Say what actually runs next; both can take longer than Diamond.
    if extension_found:
        next_step = "Loading cached Diamond output"
    elif rebuild_windows:
        next_step = "Rebuilding Diamond input windows"
    else:
        next_step = "Running Diamond"
    log_step("Got NT sequences.", next_step, lap=True, elapsed=True)

    df = _run_and_load_diamond(
        nt_db,
        nt_db_path,
        recipe,
        diamond_db_path,
        out_path,
        extension_found,
        sensitivity,
        precise_diamond_threshold,
        top_amount,
        num_threads,
        pool,
        post_threads,
        gfm,
        args.verbose,
        getattr(args, "table", 1),
        getattr(args, "min_orf", 30),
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

    taxon_index, target_has_hit, present_genes, missing = ref_taxa_index(
        df, target_to_taxon,
    )

    # Total Hits
    logv(f"Total hits: {len(df)}")
    # Average score
    logv(f"Average score: {df['score'].mean()}")
    # Average evalue
    logv(f"Average evalue: {df['evalue'].mean()}")
    most_common = count_taxa(
        df, taxon_index, gfm, genome_score_filter, hit_threshold_f, target_to_taxon,
    )

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Gene count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    # DOING VARIANT FILTER
    if missing is not None:
        # The per-target orthoset lookup raised here before.
        raise unknown_target_error(missing)
    valid_variants = get_valid_variants(
        df, gfm, target_to_taxon, present_genes, target_has_hit,
    )

    log_step("Got Targets.", "Writing top reference alignment.", lap=True, elapsed=True)

    # The reporter files a group's hits under its base gene, so the base
    # gene needs a top file even when no hit landed on it.
    base_genes = {normalize_gene_name(gene) for gene in present_genes} - present_genes
    top_ref_picked, quick_top_ref, ref_groups = _do_top_reference(
        args,
        orthoset_path,
        input_path,
        present_genes,
        target_to_taxon,
        exclusive_refs,
        most_common,
        valid_variants,
        pool,
        base_genes,
        ref_orders,
    )
    if ref_groups:
        logv(f"{len(ref_groups)} genes split into reference groups")
    group_entries = _group_reference_entries(ref_groups, valid_variants, target_to_taxon)
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked | group_entries[0]))

    log_step("Wrote top refs.", "Processing data.", lap=True, elapsed=True)
    if not gfm == "multi":
        df = df.filter(pl.col("evalue") <= hit_threshold_f)
    else:
        df = df.filter(pl.col("evalue") <= diamond_threshold_f)
    # Quickly filter out hits that are not in the top refs
    df = df.filter(pl.Series(top_ref_row_mask(df, taxon_index, quick_top_ref)))
    if len(df) > 0:
        output, multi_kicks, chunk_log = _process_hits(
            df,
            target_to_taxon,
            top_ref_picked,
            args.debug,
        )
        del df
        if args.debug:
            global_log.extend(chunk_log)

        internal_kicks, node_list, internal_log = _run_internal_filters(
            output, pool, args.debug
        )
        if args.debug:
            global_log.extend(internal_log)

        log_step("Filtering done.", "Writing to DB", lap=True, elapsed=True)

        original_coords = decode_coords(
            nt_db.get_bytes("getall:original_coords"),
            dict[str, tuple[str, int, int, int, int]],
            "getall:original_coords",
        )
        if ref_groups:
            _split_into_groups(
                output, ref_groups, original_coords, getattr(args, "max_intron_bp", 50000),
            )
            valid_variants |= group_entries[1]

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
            nt_db, recipe,
            NodeWindow(node_list, args.cluster_max_distance,
                       coords_scaffold(original_coords) if original_coords else None),
            hit_nodes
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
