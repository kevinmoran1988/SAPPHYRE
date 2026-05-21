import bisect
import math
from collections import defaultdict
import json
import os
import argparse
import re
import subprocess
import traceback
from shutil import rmtree
import shutil
from tempfile import NamedTemporaryFile
from isal import igzip

from .utils.core import printv
from .utils.common import (
    current_iteration_index,
    is_genome_by_flag,
    iteration_dir,
    orthoset_dir,
    run_root,
)
from .utils.parsers import parse_fasta
from .utils.timekeeper import KeeperMode, TimeKeeper
from . import makeref


def clean(string):
    """Return the prefix before the first underscore.

    Args:
    ----
        string (Any): Value for string.
    Returns:
    -------
        Any: Computed result for clean.
    """
    return string.split("_")[0]



def resolve_top_path(folder, gene_filename, orthoset):
    """Return the path to the top alignment file for a gene, or None if not found.

    Args:
    ----
        folder (str): The run folder.
        gene_filename (str): Gene filename from merge cluster CSV (e.g. 'HEX.aa' or 'HEX.aa.gz').
        orthoset (str): Active orthoset name.
    Returns:
    -------
        str | None: Path to the .aln file if it exists, else None.
    """
    base = gene_filename.split(".")[0] + ".aln.fa"

    if not os.path.exists(base):
        base += ".gz"

    candidate = os.path.join(run_root(folder, orthoset), "top", base)
    if os.path.exists(candidate):
        return candidate

    if candidate.endswith(".gz"):
        toggled = candidate.removesuffix(".gz")
    else:
        toggled = candidate + ".gz"

    if os.path.exists(toggled):
        return toggled

    return None


def read_top_refs(top_path):
    """Read a FASTA alignment file and return degapped sequences.

    Args:
    ----
        top_path (str): Path to the alignment file (plain or .gz).
    Returns:
    -------
        list[tuple[str, str]]: List of (header, degapped_sequence) tuples.
    """
    if not top_path or not os.path.exists(top_path):
        return []

    results = []
    for header, seq in parse_fasta(top_path):
        degapped = seq.replace("-", "")
        if degapped:
            results.append((header, degapped))
    return results


def group_balanced_mix(clusters, target):
    # Sort Largest -> Smallest ("big rocks first")
    """Group balanced mix.

    Args:
    ----
        clusters (Any): Value for clusters.
        target (Any): Value for target.
    Returns:
    -------
        Any: Computed result for group balanced mix.
    """
    sorted_clusters = sorted(clusters, key=len, reverse=True)

    total = sum(len(c) for c in sorted_clusters)
    if total == 0:
        return []

    # Decide how many groups we want up front
    n_groups = max(1, math.ceil(total / target))

    # Start with n empty groups
    groups = [[] for _ in range(n_groups)]
    tracker = [(0, i) for i in range(n_groups)]  # (size, idx)
    tracker.sort()

    # Always place next cluster into currently smallest group
    for cluster in sorted_clusters:
        smallest_size, group_idx = tracker.pop(0)

        groups[group_idx].extend(cluster)
        new_size = smallest_size + len(cluster)

        bisect.insort(tracker, (new_size, group_idx))

    return groups


def iterate(folder, args):
    """Iterate through iterations.

    Args:
    ----
        folder (Any): Value for folder.
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    printv(f"Processing: {folder}", args.verbose, 0)
    is_genome = is_genome_by_flag(folder)
    # Extract and score existing.  Pipeline output for the just-finished
    # cycle lives under ``orthoset_root`` (= iteration<N>/ for genomes,
    # the flat orthoset root for reads).  Iterate produces the *next*
    # iteration's spec, which now lands in iteration<N+1>/iterate so the
    # iteration that consumes it owns its own spec folder.
    orthoset_root = run_root(folder, args.orthoset)
    if is_genome:
        # Genomes: write directly into iteration<N+1>/iterate so the spec
        # is co-located with the iteration that will consume it.
        next_iteration = current_iteration_index(folder, args.orthoset) + 1
        output_folder = os.path.join(
            iteration_dir(folder, args.orthoset, next_iteration), "iterate"
        )
    else:
        # Reads still produce a flat ``<orthoset>/iterate`` output that the
        # archival step at the bottom of this function relocates into
        # iteration<this_index>/iterate (iteration that will consume it).
        output_folder = os.path.join(orthoset_root, "iterate")
    os.makedirs(output_folder, exist_ok=True)

    aa_out = os.path.join(output_folder, "aa")
    hmm_out = os.path.join(output_folder, "hmmout")

    if os.path.exists(aa_out):
        rmtree(aa_out)

    if not args.read_existing:
        if os.path.exists(hmm_out):
            rmtree(hmm_out)

    os.makedirs(aa_out, exist_ok=True)
    os.makedirs(hmm_out, exist_ok=True)

    iter_num = os.path.basename(orthoset_root).removeprefix("iteration")
    merge_cluster_expected = os.path.join(orthoset_root, "merge", f"{args.orthoset}_cluster_iter{iter_num}.csv")

    diamond_cluster_path = os.path.join(output_folder, "diamond_cluster.csv")

    if not os.path.exists(merge_cluster_expected):
        printv(
            f"WARNING: Can't find merge cluster was looking at {merge_cluster_expected}",
            args.verbose,
            0,
        )

    printv("Extracting Clusters...", args.verbose, 1)

    with open(merge_cluster_expected) as csv:
        clusters = defaultdict(dict)
        gene_name_to_filename = {}
        next(csv)
        for line in csv:
            fields = line.strip().split(",")
            gene = fields[0]
            nodes_in_cluster = "+".join(
                map(clean, sorted(fields[6].replace("&&", "; ").split("; ")))
            )
            cluster_coverage = float(fields[3])
            ambiguous_fraction = float(fields[5])

            rank = "subpar"
            if cluster_coverage >= 0.7 and ambiguous_fraction <= 0.025:
                rank = "gold"
            elif cluster_coverage >= 0.33 and ambiguous_fraction <= 0.05:
                rank = "silver"

            clusters[gene][nodes_in_cluster] = rank
            gene_name_to_filename.setdefault(gene.split(".")[0], gene)

    out = defaultdict(list)
    seq_groups = defaultdict(list)
    top_ref_groups = defaultdict(list)
    
    merge_gene_paths = {}
    merge_path = os.path.join(orthoset_root, "merge", "aa")
    for file in os.listdir(merge_path):
        if ".fa" in file:
            merge_gene_paths[file.split(".")[0]] = os.path.join(merge_path, file)
    
    printv("Generating HMM Scores...", args.verbose, 1)
    genes_processed = 0
    genes_skipped_no_merge = 0
    genes_skipped_no_seqs = 0
    genes_with_hmm_hits = 0
    total_seqs_passed_hmm = 0
    with (
        NamedTemporaryFile() as temp_to_diamond,
        NamedTemporaryFile() as temp_db_path,
        open(temp_to_diamond.name, "w") as temp_fp,
    ):
        for gene, cluster_sets in clusters.items():
            gene_name = gene.split(".")[0]
            expected_merge_gene = merge_gene_paths.get(gene_name)
            if expected_merge_gene is None or not os.path.exists(expected_merge_gene):
                genes_skipped_no_merge += 1
                printv(f"Skipping {gene}, unable to find merged alignment.", args.verbose, 1)
                continue

            this_seqs = {}

            for this_header, seq in parse_fasta(expected_merge_gene):
                if this_header.endswith("."):
                    continue

                this_nodes = "+".join(
                    sorted(
                        clean(node)
                        for node in this_header.split("|")[3]
                                                .split("&&")
                    )
                )

                if this_nodes == ".":
                    continue

                rank = cluster_sets.get(this_nodes, "UNKNOWN_CLUSTER")
                if rank == "UNKNOWN_CLUSTER":
                    printv(f"DEBUG: {gene} node key '{this_nodes}' not found in cluster_sets. Available keys: {list(cluster_sets.keys())[:5]}", args.verbose, 3)
                if rank in ("subpar", "UNKNOWN_CLUSTER"):
                    continue

                this_seq = seq.upper().replace("-", "").replace("X", "N")
                this_seqs[len(this_seqs)] = (rank, this_header + "|" + rank, this_seq)

            if not this_seqs:
                genes_skipped_no_seqs += 1
                printv(f"DEBUG: {gene} had no qualifying sequences after cluster filtering.", args.verbose, 1)
                continue

            genes_processed += 1
            printv(f"DEBUG: {gene} has {len(this_seqs)} candidate sequences.", args.verbose, 2)

            top_path = os.path.join(orthoset_root, "top", gene.replace(".aa", ".aln"))
            if not os.path.exists(top_path):
                if top_path.endswith(".gz"):
                    top_path = top_path.removesuffix(".gz")
                else:
                    top_path += ".gz"

            hmm_result = os.path.join(hmm_out, gene_name + ".hmmout")
            if not args.read_existing or (
                args.read_existing and not os.path.exists(hmm_result)
            ):
                with (
                    NamedTemporaryFile() as temp_hmm,
                    NamedTemporaryFile() as temp_to_hmm,
                ):
                    subprocess.run(
                        ["hmmbuild", temp_hmm.name, top_path],
                        check=True,
                        stdout=subprocess.DEVNULL,
                    )

                    with open(temp_to_hmm.name, "w") as seq_fp:
                        for id, (_, _, seq) in this_seqs.items():
                            seq_fp.write(f">{id}\n{seq}\n")

                    subprocess.run(
                        [
                            "hmmsearch",
                            "--nobias",
                            "--domtblout",
                            hmm_result,
                            "--domT",
                            "10.0",
                            temp_hmm.name,
                            temp_to_hmm.name,
                        ],
                        check=True,
                        stdout=subprocess.DEVNULL,
                    )

            scores = {}
            with open(hmm_result) as result_fp:
                for line in result_fp:
                    if line.strip() and not line.strip().startswith("#"):
                        fields = line.split()
                        id = int(fields[0])
                        evalue = float(fields[6])
                        full_score = float(fields[7])
                        dom_score = float(fields[13])

                        if id not in scores:
                            scores[id] = evalue, full_score, dom_score
                        else:
                            if dom_score > scores[id][-1]:
                                scores[id] = evalue, full_score, dom_score

            printv(f"DEBUG: {gene} hmmsearch returned {len(scores)} hits from {len(this_seqs)} queries.", args.verbose, 2)
            if scores:
                genes_with_hmm_hits += 1

            seqs_passed = 0
            for id in this_seqs:
                evalue, full_score, dom_score = scores.get(
                    id, ("NaN", "NaN", "NaN")
                )

                if args.filter_hmm_misses:
                    if any(x == "NaN" for x in [evalue, full_score, dom_score]):
                        continue

                if args.minimum_domain_score and dom_score != "NaN":
                    if dom_score < args.minimum_domain_score:
                        continue

                if args.minimum_full_score and full_score != "NaN":
                    if full_score < args.minimum_full_score:
                        continue

                if args.max_evalue and evalue != "NaN":
                    if evalue > args.max_evalue:
                        continue

                rank, header, seq = this_seqs[id]
                final = (
                    re.sub(r"iteration\d+_", "", header)
                    + f"|evalue={evalue};full_score={full_score};dom_score={dom_score}"
                )

                out[final] = seq, rank
                temp_fp.write(f">{final}\n{seq}\n")
                seqs_passed += 1

            total_seqs_passed_hmm += seqs_passed
            if seqs_passed == 0:
                printv(f"DEBUG: {gene} - all {len(this_seqs)} sequences filtered out by HMM scoring.", args.verbose, 1)

        printv(
            f"DEBUG: HMM summary - {genes_processed} genes processed, "
            f"{genes_skipped_no_merge} skipped (no merge), "
            f"{genes_skipped_no_seqs} skipped (no seqs), "
            f"{genes_with_hmm_hits} had HMM hits, "
            f"{total_seqs_passed_hmm} total sequences passed filtering, "
            f"{len(out)} sequences for diamond clustering.",
            args.verbose, 0,
        )

        if not out:
            printv("WARNING: No sequences passed HMM filtering. Nothing to iterate.", args.verbose, 0)
            return False

        subprocess.run(
            [
                "diamond",
                "makedb",
                "--in",
                temp_to_diamond.name,
                "-d",
                temp_db_path.name,
            ],
            check=True,
        )
        subprocess.run(
            [
                "diamond",
                "cluster",
                "--db",
                temp_db_path.name,
                "--approx-id",
                "30",
                "--member-cover",
                "70",
                "--out",
                diamond_cluster_path,
                "--threads",
                str(args.processes),
            ],
            check=True,
        )

        clusters = defaultdict(lambda: defaultdict(list))
        with open(diamond_cluster_path) as fp:
            for line in fp:
                line = line.strip()
                if not line:
                    continue

                fields = line.split("\t")
                gene = fields[0].split("|")[0]
                clusters[gene][fields[0]].append(fields[1])

        for gene in clusters.keys():
            groups = group_balanced_mix(
                clusters[gene].values(),
                args.max_refs_per_gene,
            )
            n_groups = len(groups)
            base_gene = re.sub(r"(_group\d+)+$", "", gene)

            # Load top-ref anchors and distribute round-robin across groups (gfm only)
            top_refs_per_group = [[] for _ in range(n_groups)]
            gene_filename = gene_name_to_filename.get(base_gene)
            if gene_filename:
                top_path = resolve_top_path(folder, gene_filename, args.orthoset)
                top_refs = [
                    (h, s) for h, s in read_top_refs(top_path)
                    if not h.split()[0].endswith("_seed")
                ]
                if args.candidates_per_seed_ref > 0:
                    total_candidates = sum(len(c) for c in clusters[gene].values())
                    max_seeds = total_candidates // args.candidates_per_seed_ref
                    top_refs = top_refs[:max_seeds]
                for ref_idx, ref in enumerate(top_refs):
                    top_refs_per_group[ref_idx % n_groups].append(ref)

            for i, group in enumerate(groups):
                group_name = base_gene + f"_group{i}"
                output_gene = os.path.join(aa_out, group_name + ".fa")
                with open(output_gene, "w") as gene_fp:
                    for ref_header, ref_seq in top_refs_per_group[i]:
                        ref_id = ref_header.split()[0]
                        top_ref_groups[group_name].append((ref_id, ref_seq))
                    for header in group:
                        seq, rank = out[header]
                        gene_fp.write(f">{header}\n{seq}\n")
                        seq_groups[group_name].append((header, seq, rank))

    printv("Grabbing existing orthoset", args.verbose, 1)

    # ``this_index`` = iteration number whose pipeline run will *consume*
    # the spec we are about to build (one past the iteration that just
    # finished).  This drives both the spec's filesystem location and the
    # ``iteration<N>_<group>`` labels stamped onto generated genes.
    if is_genome:
        # The run that just finished lives at iteration<current>; the spec
        # we are producing feeds iteration<current+1>.
        this_index = current_iteration_index(folder, args.orthoset) + 1
    else:
        # Reads: the highest iteration<M>/iterate/<orthoset> on disk is the
        # spec the just-finished pipeline run consumed (M is the iteration
        # that just ran).  The new spec is for iteration<M+1>.  When no
        # iteration<M>/iterate exists yet, the just-finished run was the
        # iteration1 base (library spec); the new spec we built is for
        # iteration2.
        max_consumed = 0
        for item in os.listdir(orthoset_root):
            if not item.startswith("iteration"):
                continue
            if not os.path.exists(
                os.path.join(orthoset_root, item, "iterate", args.orthoset)
            ):
                continue
            suffix = item[len("iteration"):]
            if suffix.isdigit():
                max_consumed = max(int(suffix), max_consumed)
        just_ran = max_consumed if max_consumed > 0 else 1
        this_index = just_ran + 1

    printv(f"Creating iteration {this_index} spec", args.verbose, 1)
    orthoset_raw_path = os.path.join("orthosets", args.orthoset, "raw")

    if not os.path.exists(orthoset_raw_path):
        printv(
            f"WARNING: Orthoset input not found looked at: {orthoset_raw_path}",
            args.verbose,
            0,
        )

    new_orthoset_input = os.path.join(output_folder, "new")

    if os.path.exists(new_orthoset_input):
        rmtree(new_orthoset_input)
    os.makedirs(new_orthoset_input, exist_ok=True)

    printv("Creating new genes...", args.verbose, 1)

    for gene in os.listdir(orthoset_raw_path):
        gene_path = os.path.join(orthoset_raw_path, gene)
        try:
            shutil.copy(gene_path, os.path.join(new_orthoset_input, gene))
        except OSError as e:
            print(f"Warning: Failed to copy {gene}: {e}")
            traceback.print_exc()

    SMALL_GROUP_THRESHOLD = 10

    for group, sequences in seq_groups.items():
        # group looks like "HEX_group0" -> base_gene "HEX"
        base_gene = re.sub(r"_group\d+$", "", group)
        group_top_refs = top_ref_groups.get(group, [])

        small_group = len(sequences) <= SMALL_GROUP_THRESHOLD

        if small_group:
            candidates = [
                os.path.join(new_orthoset_input, base_gene + ".fa"),
                os.path.join(new_orthoset_input, base_gene + ".fa.gz"),
                os.path.join(new_orthoset_input, base_gene + ".faa"),
                os.path.join(new_orthoset_input, base_gene + ".faa.gz"),
            ]
            new_file = next((p for p in candidates if os.path.exists(p)), None)

            write_mode = "a"
            pub_og_id_value = base_gene

            if new_file is None:
                printv(
                    f"WARNING: no base file found for {base_gene} (tried .fa/.faa and .gz), "
                    f"falling back to separate aux file",
                    args.verbose,
                    0,
                )
                small_group = False

        if not small_group:
            # original behavior: create separate aux file
            new_gene_name = f"iteration{this_index}_{group}"
            new_file = os.path.join(new_orthoset_input, new_gene_name + ".fa")
            write_mode = "w"
            pub_og_id_value = new_gene_name

        new_sequences = []
        current_headers = set()
        existing_organism_names = set()

        # If appending, preload current_headers so we don't reuse organism_name values
        if write_mode == "a":
            opener = igzip.open if new_file.endswith(".gz") else open
            mode = "rt" if new_file.endswith(".gz") else "r"
            with opener(new_file, mode) as fp:
                for line in fp:
                    if line.startswith(">"):
                        parts = line[1:].strip().split(" ", 1)
                        if len(parts) == 2:
                            try:
                                meta = json.loads(parts[1])
                                if "organism_name" in meta:
                                    organism_name = meta["organism_name"]
                                    current_headers.add(organism_name)
                                    existing_organism_names.add(organism_name)
                                    existing_organism_names.add(
                                        re.sub(r"_\d+$", "", organism_name)
                                    )
                            except (ValueError, KeyError):
                                pass

        prefix = base_gene if write_mode == "a" else f"iteration{this_index}_{group}"

        if write_mode != "a":
            for ref_id, ref_seq in group_top_refs:
                organism_name = f"{ref_id}_seed"
                if organism_name in current_headers:
                    continue

                data = {
                    "organism_name": organism_name,
                    "exclusive": False,
                    "pub_og_id": pub_og_id_value,
                    "is_top_ref_seed": True,
                }
                new_header = f"{prefix}_{organism_name} " + json.dumps(data)

                current_headers.add(organism_name)
                new_sequences.append((new_header, ref_seq))

        this_id = 1
        for header, seq, rank in sequences:
            fields = header.split("|")
            taxa = fields[2]
            cluster_id = fields[6]
            exclusive = rank == "silver"

            if write_mode == "a":
                organism_name = f"{taxa}_{cluster_id}"
                if organism_name in existing_organism_names:
                    continue
            else:
                organism_name = f"{taxa}_{this_id}"
                while organism_name in current_headers:
                    this_id += 1
                    organism_name = f"{taxa}_{this_id}"

            data = {
                "organism_name": organism_name,
                "exclusive": exclusive,
                "pub_og_id": pub_og_id_value,
            }
            data_str = json.dumps(data)

            new_header = f"{prefix}_{organism_name} " + data_str

            current_headers.add(organism_name)
            if write_mode == "a":
                existing_organism_names.add(organism_name)
            new_sequences.append((new_header, seq))

        if new_sequences:
            if new_file.endswith(".gz"):
                opener = igzip.open
                mode = "at" if write_mode == "a" else "wt"
            else:
                opener = open
                mode = write_mode

            with opener(new_file, mode) as fp:
                for h, s in new_sequences:
                    if s == "":
                        continue
                    fp.write(f">{h}\n{s}\n")

    printv(f"Moving current run to iteration{this_index}", args.verbose, 1)

    # Run orthoset
    current_orthoset = args.orthoset

    makeref_args = {
        "compress": args.compress,
        "gene_finding_mode": "normal",
        "table": args.table,
        "verbose": args.verbose,
        "debug": args.debug,
        "processes": args.processes,
        "orthoset_input": args.orthoset_input,
        "orthoset": args.orthoset,
        "map_full_sequence": args.map_full_sequence,
        "cluster_max_distance": args.cluster_max_distance,
        "overlap_length": args.overlap_length,
        "INPUT": new_orthoset_input,
        "realign": False,
        "skip_splice": False,
        "skip_multi_headers": False,
        "no_halves": False,
        "skip_deviation_filter": False,
        "skip_violation_filter": False,
        "nt_input": None,
        "align": False,
        "count": False,
        "kick_genes": 0.5,
        "cull_percent": 0,
        "cull_internal": 100,
        "non_coding_genes": None,
        "kick": None,
        "diamond": True,
        "all": False,
        "align_method": "famsa",
        "align_threads": 1,
        "set": current_orthoset,
        "orthoset_dir": output_folder,
        "overwrite": False,
    }

    makeref.main(argparse.Namespace(**makeref_args))

    if is_genome:
        # Genomes: each run lives in its own iteration<N>/ folder, so
        # there is nothing to archive.  The next pipeline invocation
        # detects the new iterate/<orthoset> spec and starts in
        # iteration<N+1>/ automatically.
        return True

    # Reads archival (spec lives with its consumer):
    #   <orthoset>/iterate/      -> iteration<this_index>/iterate
    #     (the spec we just built is what iteration<this_index> will consume)
    #   <orthoset>/<other stuff>  -> iteration<just_ran>/...
    #     (just_ran is the iteration the pipeline just produced; iteration1
    #     is the base run, and every later iteration<N> consumes
    #     iteration<N>/iterate as its spec)
    #   <taxa>/sequences/         stays in place (taxa-shared, outside orthoset)
    pipeline_folder = os.path.join(orthoset_root, f"iteration{just_ran}")
    os.makedirs(pipeline_folder, exist_ok=True)

    spec_folder = os.path.join(orthoset_root, f"iteration{this_index}")
    os.makedirs(spec_folder, exist_ok=True)

    iterate_src = os.path.join(orthoset_root, "iterate")
    iterate_dst = os.path.join(spec_folder, "iterate")
    if os.path.exists(iterate_src):
        try:
            shutil.move(iterate_src, iterate_dst)
        except OSError as e:
            print(f"Warning: Failed to move {iterate_src} -> {iterate_dst}: {e}")
            traceback.print_exc()

    for item in os.listdir(orthoset_root):
        if item.startswith("iteration"):
            continue  # leave existing archives in place
        src = os.path.join(orthoset_root, item)
        dst = os.path.join(pipeline_folder, item)
        try:
            shutil.move(src, dst)
        except OSError as e:
            print(f"Warning: Failed to move {src} -> {dst}: {e}")
            traceback.print_exc()

    return True


def main(args):
    """Run the iterate entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    global_time = TimeKeeper(KeeperMode.DIRECT)
    if not all(os.path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exists.", args.verbose, 0)
        return False
    if args.max_refs_per_gene < 1:
        printv("ERROR: max_refs_per_gene must be at least 1.", args.verbose, 0)
        return False
    if args.candidates_per_seed_ref < 0:
        printv("ERROR: candidates_per_seed_ref must be 0 (disabled) or a positive integer.", args.verbose, 0)
        return False

    results = [iterate(folder, args) for folder in args.INPUT]

    printv(f"Took {global_time.differential():.2f}s overall.", args.verbose, 0)
    return all(results)
