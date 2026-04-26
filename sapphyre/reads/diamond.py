"""diamond.py -- Run Diamond blastx, filter and store hits in RocksDB."""

from __future__ import annotations

import subprocess
from argparse import Namespace
from collections import Counter, defaultdict
from decimal import Decimal
from math import ceil
from multiprocessing.pool import Pool
from os import listdir, makedirs, path, remove, stat
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory

from msgspec import Struct, json
from numpy import where
from pandas import DataFrame
from sapphyre_tools import bio_revcomp
from wrap_rocks import RocksDB

from ..utils.common import (
    get_orthoset,
    hits_db_path,
    orthoset_dir,
    sequences_db_path,
    top_dir,
)
from ..utils.core import get_temp_dir, printv
from ..utils.diamond_utils import (
    Hit,
    InternalArgs,
    MultiArgs,
    ReporterHit,
    empty_file,
    get_head_to_seq,
    get_valid_variants,
    internal_filter,
    multi_filter,
    parse_csv,
    top_reference_realign,
)
from ..utils.timekeeper import KeeperMode, TimeKeeper

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

THREAD_CAP = 32
OVERSHOOT_AMOUNT = 1.5
MINIMUM_HEADERS = 32000
MINIMUM_CHUNKSIZE = 5000
MAP_MODES = frozenset({"map", "mapmulti"})
BATCH_SIZE = 500_000
DIAMOND_EXTENSIONS = [".tsv.gz", ".tsv.tar.gz", ".tsv"]


# ---------------------------------------------------------------------------
# Processing helpers
# ---------------------------------------------------------------------------


class ProcessingArgs(Struct, frozen=True):
    i: int
    grouped_data: DataFrame
    target_to_taxon: dict[str, tuple[str, str, int]]
    gene_taxons: dict[str, set[str]]
    debug: bool


def count_taxa(df: DataFrame) -> list[tuple[str, int]]:
    """Return taxa ranked by unique-header frequency in the top 25% by score."""
    top_25 = df.nlargest(int(len(df) * 0.25), "score")
    unique_pairs = top_25[["header", "ref_taxa"]].drop_duplicates()
    counts = unique_pairs["ref_taxa"].value_counts()
    return Counter(counts.to_dict()).most_common()


def process_lines(pargs: ProcessingArgs) -> tuple[str, int, dict[str, list[Hit]]]:
    """Process a chunk of Diamond TSV rows grouped by header.

    Returns (log_csv, multi_kick_count, gene_to_hits).
    """
    output: dict[str, list[Hit]] = defaultdict(list)
    multi_kicks = 0
    this_log: list = []

    df = pargs.grouped_data

    for _, header_df in df.groupby("header"):
        target_to_hits: dict[str, list[int]] = defaultdict(list)
        pool_scores: dict[str, float] = {}
        hits: list[Hit] = []

        has_gene_key = False
        for i, row in enumerate(header_df.values):
            key = row[1]
            sstart = row[7]
            send = row[8]
            frame = row[2]
            qstart = row[5]
            qend = row[6]

            if len(row) < 11:
                ref_taxa = row[9]
                match = None
            else:
                ref_taxa = row[10]
                match = row[9]

            if i == 0:
                has_gene_key = "|" in key

            # Negative frames have reversed coords
            if frame < 0:
                qend, qstart = qstart, qend

            target = key.split("|", 1)[1] if has_gene_key else key
            gene, ref, _ = pargs.target_to_taxon[key]

            if ref_taxa not in pargs.gene_taxons[gene]:
                continue

            this_hit = Hit(
                row[0],       # header/node
                target,
                row[2],       # frame
                row[3],       # evalue
                row[4],       # score
                qstart,
                qend,
                sstart,
                send,
                gene,
                f"{row[0]}{target}{qstart}",
                ref,
                match,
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


def _find_header_end_index(
    df: DataFrame,
    start_index: int,
    last_header: str,
    fallback_end: int,
) -> int:
    """Find the last row index for *last_header* at or after *start_index*."""
    matches = where(df.iloc[start_index:]["header"].values == last_header)[0]
    if len(matches) > 0:
        return int(matches[-1]) + start_index

    # Fallback: search the entire frame from start_index onward
    all_matches = where(df["header"].values == last_header)[0]
    if len(all_matches) > 0:
        after = all_matches[all_matches >= start_index]
        if len(after) > 0:
            return int(after[-1])

    return min(fallback_end, len(df) - 1)


def _build_chunk_indices(
    df: DataFrame,
    headers,
    per_thread: int,
    chunks: int,
    overshoot: float = 1.0,
) -> list[tuple[int, int]]:
    """Compute (start, end) iloc ranges that split *df* by header boundaries.

    Each chunk spans roughly *per_thread* unique headers. The *overshoot*
    multiplier inflates the estimated row-range so the binary probe has
    room to find the true boundary.
    """
    estimated_end = ceil((len(df) / chunks) * overshoot)
    indices: list[tuple[int, int]] = []
    end_index = -1

    for x, i in enumerate(range(0, len(headers), per_thread), 1):
        start_index = 0 if x == 1 else end_index + 1

        if x != chunks:
            last_header = headers[i + per_thread - 1]
            end_index = _find_header_end_index(
                df, start_index, last_header,
                start_index + estimated_end - 1,
            )
        else:
            end_index = len(df) - 1

        indices.append((start_index, end_index))

    return indices


# ---------------------------------------------------------------------------
# Diamond invocation
# ---------------------------------------------------------------------------


def _run_diamond(
    diamond_db_path: str,
    input_file_name: str,
    out_path: str,
    sensitivity: str,
    precise_diamond_threshold: Decimal,
    top_amount: int,
    num_threads: int,
    gfm: str,
    verbose: int,
) -> str:
    """Run diamond blastx and return the (possibly .gz) output path."""
    quiet_flag = ["--quiet"] if verbose == 0 else []

    if sensitivity in {"more", "very", "mid", "ultra"}:
        sensitivity += "-sensitive"

    top_args = [] if gfm != "normal" else ["--top", str(top_amount)]

    cmd = [
        "diamond", "blastx",
        "-d", diamond_db_path,
        "-q", input_file_name,
        "-o", out_path,
        f"--{sensitivity}",
        "--masking", "0",
        "-e", str(precise_diamond_threshold),
        "--compress", "1",
        "--outfmt", "6",
        "qseqid", "sseqid", "qframe", "evalue", "bitscore",
        "qstart", "qend", "sstart", "send", "scovhsp",
        *quiet_flag,
        *top_args,
        "--min-orf", "15",
        "--max-hsps", "0",
        "-p", str(num_threads),
    ]

    subprocess.run(cmd, check=True)

    # Diamond --compress 1 may append .gz
    if not path.exists(out_path) and path.exists(out_path + ".gz"):
        out_path += ".gz"

    return out_path


# ---------------------------------------------------------------------------
# Sequence extraction
# ---------------------------------------------------------------------------


def _extract_hit_sequence(
    hit: ReporterHit,
    head_to_seq: dict,
    map_full_sequence: bool,
    gfm: str,
) -> str:
    """Extract and orient the NT sequence for a single hit."""
    raw = head_to_seq[hit.node]

    if map_full_sequence or gfm == "mapreads":
        seq = raw.decode()
        if hit.frame < 0:
            seq = bio_revcomp(seq)
        seq = seq[abs(hit.frame) - 1:]
        remainder = len(seq) % 3
        if remainder:
            seq = seq[:-remainder]
        return seq

    seq = raw[hit.qstart - 1: hit.qend].decode()
    if hit.frame < 0:
        seq = bio_revcomp(seq)
    return seq


# ---------------------------------------------------------------------------
# DB write helpers
# ---------------------------------------------------------------------------


def _write_head_to_seq(hits_db: RocksDB, head_to_seq: dict, encoder):
    """Write head_to_seq to the per-orthoset hits DB, batching if over BATCH_SIZE entries."""
    if len(head_to_seq) > BATCH_SIZE:
        items = list(head_to_seq.items())
        batches: list[str] = []
        for batch_start in range(0, len(items), BATCH_SIZE):
            chunk = dict(items[batch_start: batch_start + BATCH_SIZE])
            batch_id = str(len(batches))
            hits_db.put_bytes(
                f"getall:nodetoseq:{batch_id}",
                encoder.encode(chunk),
            )
            batches.append(batch_id)
        hits_db.put("getall:filtered_batches", ",".join(batches))
    else:
        hits_db.put("getall:filtered_batches", "0")
        hits_db.put_bytes("getall:nodetoseq:0", encoder.encode(head_to_seq))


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
        ranges = ", ".join(f"{a - b}" for a, b in clusters)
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
    post_threads = min(args.processes, THREAD_CAP)
    pool = Pool(post_threads) if post_threads > 1 else None

    orthoset_db_path = path.join(orthoset_path, "rocksdb")
    diamond_db_path = path.join(orthoset_path, "diamond", f"{orthoset}.dmnd")

    # Legacy DB check
    if not path.exists(orthoset_db_path) or not path.exists(diamond_db_path):
        _handle_missing_orthoset(
            orthoset, orthoset_db_path, diamond_db_path, num_threads
        )

    nt_db_path = sequences_db_path(input_path)
    if not path.exists(nt_db_path):
        printv(
            "Could not find NT database. Either your dataset is corrupt "
            "or Prepare has failed to run.",
            args.verbose, 0,
        )
        raise FileNotFoundError(nt_db_path)

    # Per-orthoset output root and directories
    orthoset_root = orthoset_dir(input_path, orthoset)
    makedirs(orthoset_root, exist_ok=True)
    diamond_path = path.join(orthoset_root, "diamond")
    if args.overwrite and path.exists(diamond_path):
        rmtree(diamond_path)
    makedirs(diamond_path, exist_ok=True)

    printv(
        f"Done! Took: {time_keeper.lap():.2f}s. Grabbing reference data from Orthoset DB",
        args.verbose,
    )

    # ---- Load orthoset reference data ----
    orthoset_db = RocksDB(orthoset_db_path, read_only=True)
    target_to_taxon_raw = orthoset_db.get_bytes("getall:targetreference")
    if not target_to_taxon_raw:
        print(
            "Diamond DB is missing data. "
            "Try regenerating your diamond DB using 'Makeref --diamond'."
        )
        return False

    target_to_taxon: dict[str, list] = json.decode(
        target_to_taxon_raw, type=dict[str, list[str | int]],
    )
    del orthoset_db

    printv(
        f"Got reference data. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed: {time_keeper.differential():.2f}s. Grabbing NT sequences",
        args.verbose,
    )

    # ---- Load NT DB and thresholds ----
    nt_db = RocksDB(nt_db_path)

    hit_evalue_threshold = args.hit_evalue
    if gfm in MAP_MODES:
        hit_evalue_threshold = 15

    precise_hit_threshold = Decimal("0.1") ** Decimal(hit_evalue_threshold)
    precise_diamond_threshold = Decimal("0.1") ** Decimal(args.diamond_evalue)

    recipe = nt_db.get("getall:batches")
    if not recipe:
        raise ValueError(
            "Nucleotide sequences not found in database. "
            "Did Prepare successfully finish?"
        )
    recipe = recipe.split(",")
    dupe_counts = json.decode(
        nt_db.get_bytes("getall:dupes"), type=dict[int, int],
    )

    # ---- Locate or run Diamond ----
    out_path = path.join(diamond_path, sensitivity)
    extension_found = False
    for ext in DIAMOND_EXTENSIONS:
        candidate = out_path + ext
        if path.exists(candidate):
            out_path = candidate
            extension_found = True
            break

    printv(
        f"Got NT sequences. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed: {time_keeper.differential():.2f}s. Running Diamond",
        args.verbose,
    )

    df = _try_load_existing_results(out_path, args.verbose)

    if df is None:
        out_path, df = _run_and_load_diamond(
            nt_db, recipe, diamond_db_path, out_path, extension_found,
            sensitivity, precise_diamond_threshold, top_amount,
            num_threads, gfm, args.verbose, time_keeper,
            input_path, move_dir,
        )
        if df is None:
            return False
    else:
        printv(
            f"Found existing Diamond output. "
            f"Elapsed time {time_keeper.differential():.2f}s. Calculating targets.",
            args.verbose,
        )

    # ---- Taxon counting and variant filtering ----
    db = RocksDB(hits_db_path(input_path, orthoset))
    output: dict[str, list[Hit]] = defaultdict(list)
    multi_kicks = 0
    global_log: list[str] = []
    dupe_divy_headers: dict[str, set] = defaultdict(set)

    # Map targets to their reference taxa
    target_taxon_df = DataFrame.from_dict(
        {k: v[1] for k, v in target_to_taxon.items()},
        orient="index",
        columns=["ref_taxa"],
    )
    df = df.merge(target_taxon_df, left_on="target", right_index=True, how="left")

    printv(f"Total hits: {len(df)}", args.verbose)
    most_common = count_taxa(df)

    with open(path.join(orthoset_root, "diamond_top_ref.csv"), "w") as fp:
        fp.write("Global count\n")
        for k, v in most_common:
            fp.write(f"{k},{v}\n")

    present_genes = {target_to_taxon[t][0] for t in df["target"].unique()}
    valid_variants = get_valid_variants(df, gfm, target_to_taxon, present_genes)

    printv(
        f"Got Targets. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed: {time_keeper.differential():.2f}s. Writing top reference alignment.",
        args.verbose,
    )

    # ---- Top reference realignment ----
    top_ref_picked, quick_top_ref = _do_top_reference(
        args, orthoset_path, input_path, present_genes,
        target_to_taxon, most_common, valid_variants, pool, post_threads,
    )
    db.put_bytes("getall:valid_refs", json.encode(top_ref_picked))

    printv(
        f"Wrote top refs. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed: {time_keeper.differential():.2f}s. Processing data.",
        args.verbose,
    )

    # ---- Evalue + ref_taxa filter ----
    if gfm != "multi":
        df = df[df["evalue"] <= precise_hit_threshold]
    else:
        df = df[df["evalue"] <= precise_diamond_threshold]
    df = df[df["ref_taxa"].isin(quick_top_ref)]

    headers = df["header"].unique()

    if len(headers) > 0:
        output, multi_kicks, global_log = _process_all_chunks(
            df, headers, post_threads, pool, target_to_taxon,
            top_ref_picked, args, time_keeper,
        )

        # ---- Internal filters ----
        printv(
            f"Done! Took {time_keeper.lap():.2f}s. "
            f"Elapsed time {time_keeper.differential():.2f}s. Doing internal filters",
            args.verbose,
        )

        internal_kicks, nodes_present = _run_internal_filters(
            output, pool, post_threads, args, global_log,
        )

        printv(
            f"Filtering done. Took {time_keeper.lap():.2f}s. "
            f"Elapsed time {time_keeper.differential():.2f}s. Writing to DB",
            args.verbose,
        )

        output_items = list(output.items())

        db.put_bytes("getall:target_variants", json_encoder.encode(valid_variants))

        head_to_seq = get_head_to_seq(nt_db, recipe, nodes_present)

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
            pool.terminate()

        if global_log:
            with open(path.join(orthoset_root, "multi.log"), "w") as fp:
                fp.write("\n".join(global_log))

        printv(f"{multi_kicks} multi kicks", args.verbose)
        printv(f"{internal_kicks} internal kicks", args.verbose)
        printv(
            f"Wrote {passes} results after {multi_kicks + internal_kicks} kicks.",
            args.verbose,
        )

        # ---- Gene dupes ----
        gene_dupe_count: dict[str, dict] = defaultdict(dict)
        for gene, node_headers in dupe_divy_headers.items():
            for base_header in node_headers:
                header_int = int(base_header)
                if header_int in dupe_counts:
                    gene_dupe_count[gene][header_int] = dupe_counts[header_int]

        db.put("getall:presentgenes", ",".join(present_genes_sorted))
        db.put_bytes("getall:gene_counts", json_encoder.encode(gene_to_hit_count))

        _write_head_to_seq(db, head_to_seq, json_encoder)
        del head_to_seq

        db.put_bytes(
            "getall:gene_dupes",
            json_encoder.encode(gene_dupe_count),
        )
    else:
        printv("No hits in output.", args.verbose, 0)
        db.put("getall:presentgenes", "")
        return empty_file(db, nt_db, input_path, move_dir)

    db.flush()
    nt_db.flush()
    del db, nt_db

    printv(f"Done! Took {time_keeper.differential():.2f}s overall.", args.verbose)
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
            subprocess.run(
                [
                    "python3", "-m", "sapphyre",
                    "-p", str(num_threads),
                    "Makeref", f"{orthoset}.sqlite",
                    "-s", orthoset, "-all",
                ],
                check=True,
            )
            generated = True

    if not generated:
        print("Aborting")
        if not path.exists(orthoset_db_path):
            raise FileNotFoundError(orthoset_db_path)
        raise FileNotFoundError(diamond_db_path)


def _try_load_existing_results(out_path: str, verbose: int) -> DataFrame | None:
    """Try to load a pre-existing Diamond TSV; return None on failure."""
    if not path.exists(out_path) or stat(out_path).st_size == 0:
        return None
    try:
        return parse_csv(out_path)
    except EOFError as e:
        printv(
            "Failed to read CSV due to EOFError. Diamond will now regenerate.",
            verbose, 0,
        )
        if verbose > 1:
            print(e)
        return None


def _run_and_load_diamond(
    nt_db, recipe, diamond_db_path, out_path, extension_found,
    sensitivity, precise_diamond_threshold, top_amount,
    num_threads, gfm, verbose, time_keeper,
    input_path, move_dir,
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

        time_keeper.lap()
        out_path = _run_diamond(
            diamond_db_path, input_file.name, out_path,
            sensitivity, precise_diamond_threshold, top_amount,
            num_threads, gfm, verbose,
        )

    printv(
        f"Diamond completed successfully. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed time {time_keeper.differential():.2f}s. Reading file to memory",
        verbose,
    )

    if stat(out_path).st_size == 0:
        printv("Diamond returned zero hits.", verbose, 0)
        return out_path, None

    df = parse_csv(out_path)
    if df is None:
        printv("Diamond returned zero hits.", verbose, 0)
        empty_file(None, nt_db, input_path, move_dir)
        return out_path, None

    return out_path, df


def _do_top_reference(
    args, orthoset_path, input_path, present_genes,
    target_to_taxon, most_common, valid_variants, pool, post_threads,
) -> tuple[dict, set]:
    """Build top-reference alignments and return (top_ref_picked, quick_top_ref)."""
    orthoset_raw_path = path.join(orthoset_path, "raw")
    top_path = top_dir(input_path, args.orthoset)

    if args.regen_top and path.exists(top_path):
        rmtree(top_path)
    makedirs(top_path, exist_ok=True)

    # Build per-gene target-to-taxa lookup
    gene_target_to_taxa: dict[str, dict] = defaultdict(dict)
    for target, (gene, taxa, _) in target_to_taxon.items():
        clean_target = target.split("|", 1)[1] if "|" in target else target
        gene_target_to_taxa[gene][clean_target] = taxa

    # Find best available orthoset alignment path
    ortho_path = orthoset_raw_path
    suffix = ".fa"
    for candidate in [
        path.join(orthoset_path, d)
        for d in ("final", "cleaned", "trimmed", "aln")
    ]:
        if path.exists(candidate):
            ortho_path = candidate
            suffix = ".aln.fa"
            break

    most_common_lookup = dict(most_common)
    arguments = [
        (
            set(),
            args.compress,
            args.gene_finding_mode,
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
        for gene in present_genes
    ]

    # Clean stale files
    for item in listdir(top_path):
        if item.split(".", 1)[0] not in present_genes and ".aln.fa" in item:
            remove(path.join(top_path, item))

    if pool is not None:
        top_ref_result = pool.starmap(top_reference_realign, arguments)
    else:
        top_ref_result = [top_reference_realign(*a) for a in arguments]

    top_ref_picked = dict(top_ref_result)
    quick_top_ref: set[str] = set()
    for gene in present_genes:
        quick_top_ref.update(top_ref_picked[gene])

    return top_ref_picked, quick_top_ref


def _process_all_chunks(
    df, headers, post_threads, pool,
    target_to_taxon, top_ref_picked, args, time_keeper,
) -> tuple[dict[str, list[Hit]], int, list[str]]:
    """Chunk the DataFrame, run process_lines, merge results."""
    per_thread = ceil(len(headers) / post_threads)
    if per_thread <= MINIMUM_CHUNKSIZE:
        per_thread = MINIMUM_CHUNKSIZE
        chunks = ceil(len(headers) / per_thread)
    else:
        chunks = post_threads

    overshoot = 1.0 if len(headers) < MINIMUM_HEADERS else OVERSHOOT_AMOUNT
    indices = _build_chunk_indices(df, headers, per_thread, chunks, overshoot)

    proc_args = (
        ProcessingArgs(
            i, df.iloc[s: e + 1],
            target_to_taxon, top_ref_picked, args.debug,
        )
        for i, (s, e) in enumerate(indices)
    )

    if pool is not None:
        encoded_data = pool.map(process_lines, proc_args)
    else:
        encoded_data = [process_lines(a) for a in proc_args]

    del df

    printv(
        f"Data processed. Took: {time_keeper.lap():.2f}s. "
        f"Elapsed: {time_keeper.differential():.2f}s. Consolidating threads",
        args.verbose,
    )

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


def _run_internal_filters(
    output: dict[str, list[Hit]],
    pool,
    post_threads: int,
    args,
    global_log: list[str],
) -> tuple[int, set]:
    """Run internal (within-gene) overlap filters. Mutates *output* in place."""
    requires_internal: dict[str, dict] = defaultdict(dict)
    internal_order: list[tuple[str, int]] = []
    nodes_present: set = set()

    for gene, hits in output.items():
        counter = Counter(h.node for h in hits).most_common()
        nodes_present.update(h.node for h in hits)

        multi_nodes = {node for node, count in counter if count > 1}
        if not multi_nodes:
            continue
        total_multi = sum(c for _, c in counter if c > 1)
        for hit in hits:
            if hit.node in multi_nodes:
                requires_internal[gene].setdefault(hit.node, []).append(hit)
        internal_order.append((gene, total_multi))

    internal_order.sort(key=lambda x: x[1], reverse=True)

    internal_args = [
        InternalArgs(gene, list(requires_internal[gene].values()), args.debug)
        for gene, _ in internal_order
    ]

    if pool is not None:
        internal_results = pool.map(internal_filter, internal_args)
    else:
        internal_results = [internal_filter(a) for a in internal_args]

    internal_kicks = 0
    for result in internal_results:
        internal_kicks += result.kick_count
        if args.debug:
            global_log.extend(result.log)
        output[result.gene] = [
            h for h in output[result.gene] if h.uid not in result.this_kicks
        ]

    return internal_kicks, nodes_present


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
                args.map_full_sequence, args.gene_finding_mode,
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
