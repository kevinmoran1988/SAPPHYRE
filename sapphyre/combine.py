from __future__ import annotations

import os
import shutil
import traceback
from collections import defaultdict
from math import ceil
from multiprocessing.pool import Pool
from pathlib import Path
import re

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.parsers import parse_fasta, write_fasta
from .utils.core import printv
from .utils.common import is_genome_by_flag, latest_iteration_with_data, run_root

_GENE_NAME_RE = re.compile(r"^iteration\d+_(.+?)_group\d+$")


def delete_all_files(path: str) -> None:
    """Delete all files.

    Args:
    ----
        path (str): Filesystem path.
    Returns:
    -------
        None: None.
    """
    fastas = [
        os.path.join(path, x)
        for x in os.listdir(path)
        if x.endswith((".fa", ".fa.gz"))
    ]
    for fasta in fastas:
        try:
            os.remove(fasta)
        except OSError as e:
            print(f"Warning: Failed to remove {fasta}: {e}")
            traceback.print_exc()


def _rewrite_candidate_header(header):
    """Collapse a genome-mode header down to a unique cluster-id identifier.

    Consensus-merge emits candidates as
    ``gene|ref|taxa|node|coords|strand|clus_N[_M]``.  Across reconcile the
    per-node id, coords, and strand are redundant: ``gene|ref|taxa|clus_N``
    already uniquely identifies the sequence, and putting the cluster id
    in the node slot lets rename/stats distinguish isoforms from copies
    without relying on the trailing suffix field.

    Non-genome headers (no ``clus_`` field) are returned unchanged.
    """
    fields = header.split("|")
    if len(fields) >= 7 and fields[6].startswith("clus_"):
        return "|".join([fields[0], fields[1], fields[2], fields[6]])
    return header


def _resolve_taxa_root(taxa, orthoset, requested_iteration, verbose):
    """Return the per-run output root for this taxa, or None to skip.

    Reads live flat under ``<taxa>/<orthoset>/`` (same root merge writes
    to via run_root); genomes nest each run in
    ``<taxa>/<orthoset>/iteration<N>/`` (``requested_iteration`` pins
    ``N``, else the highest iteration with data).
    """
    if not orthoset:
        printv(
            f"WARNING: {taxa.name} has no --orthoset to resolve its output "
            f"path. Skipping.",
            verbose,
            0,
        )
        return None
    if not is_genome_by_flag(str(taxa)):
        return Path(run_root(str(taxa), orthoset))
    iteration_n = requested_iteration
    if iteration_n is None:
        # ``latest_iteration_with_data`` skips iteration<N>/ folders that
        # only carry an iterate spec (no pipeline output yet), so combine
        # never tries to merge from a still-incomplete iteration.
        iteration_n = latest_iteration_with_data(str(taxa), orthoset)
    if iteration_n <= 0:
        printv(
            f"WARNING: No iteration<N> folders found under "
            f"{taxa.name}/{orthoset}/. Skipping.",
            verbose,
            0,
        )
        return None
    iteration_root = Path(taxa, orthoset, f"iteration{iteration_n}")
    if not iteration_root.is_dir():
        printv(
            f"WARNING: Requested iteration {iteration_n} not found at "
            f"{iteration_root}. Skipping.",
            verbose,
            0,
        )
        return None
    return iteration_root


def parse_gene(path):
    """Parse gene.

    Args:
    ----
        path (Any): Filesystem path.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    this_out = []
    this_refs = {}
    already_grabbed_references = set()
    taxon_to_target = defaultdict(list)
    malformed_count = 0
    for header, sequence in parse_fasta(str(path), True):
        if header.endswith("."):
            fields = header.split("|")
            if len(fields) < 3:
                malformed_count += 1
                print(f"Warning: Malformed reference header in {path}: {header!r}")
                continue
            if fields[2] not in already_grabbed_references:
                taxon_to_target[fields[1]].append(fields[2])
                already_grabbed_references.add(fields[2])
                this_refs[fields[2]] = header, sequence.replace("-", "")
        else:
            this_out.append((_rewrite_candidate_header(header), sequence.replace("-", "")))
    if malformed_count >= 5:
        raise ValueError(
            f"{malformed_count} malformed reference headers in {path}; "
            "refusing to continue with corrupt input."
        )
    return path, (this_out, taxon_to_target, this_refs)


def write_gene(path, gene_sequences, extension, compress):
    """Write gene.

    Args:
    ----
        path (Any): Filesystem path.
        gene_sequences (Any): Value for gene sequences.
        extension (Any): Value for extension.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        None: None.
    """
    for gene, sequences in gene_sequences:
        gene_out = Path(path, gene + extension)
        write_fasta(gene_out, sequences, compress)


def main(args):
    """Run the combine entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    main_keeper = TimeKeeper(KeeperMode.DIRECT)
    inputs = [Path(i) for i in args.INPUT]

    blacklist = set()
    if args.blacklist:
        with open(args.blacklist) as f:
            for line in f:
                blacklist.add(line.strip().lower().replace(".fa", ""))

    aa_out = {}
    nt_out = {}
    grabbed_aa_references = defaultdict(set)
    grabbed_nt_references = defaultdict(set)

    all_aa_paths = []
    all_nt_paths = []
    cluster_csv_entries = []  # (taxa_name, csv_path) for genome-mode taxa
    gff_entries = []  # (taxa_name, gff_path) for taxa that produced a coords GFF

    # Single iteration shared across all INPUTs.  None means "auto-pick the
    # highest iteration found inside each genome's folder".
    requested_iteration = getattr(args, "iteration", None)
    orthoset = getattr(args, "orthoset", None)

    # Collect all paths to process
    for item in inputs:
        printv(f"Merging directory: {item}", args.verbose, 0)
        for taxa in item.iterdir():
            taxa_name_trimmed = taxa.name.lower().replace(".fa", "")
            if taxa_name_trimmed in blacklist:
                printv(f"Skipping {taxa.name} due to blacklist.", args.verbose, 0)
                continue
            elif taxa_name_trimmed.startswith(("gca_", "gcf_")):
                trimmed_id = "_".join(
                    taxa_name_trimmed.split("_")[:2]
                )  # Extract ID before the second '_'
                if trimmed_id in blacklist:
                    printv(
                        f"Skipping {taxa.name} due to blacklist (matched ID: {trimmed_id}).",
                        args.verbose,
                        0,
                    )
                    continue
            if not taxa.is_dir():
                continue
            taxa_root = _resolve_taxa_root(
                taxa, orthoset, requested_iteration, args.verbose
            )
            if taxa_root is None:
                continue
            if args.gene_finding_mode in {"map", "mapmulti"}:
                aa_path = Path(taxa_root, "outlier", "blosum", "aa")
                nt_path = Path(taxa_root, "outlier", "blosum", "nt")
            else:
                aa_path = Path(taxa_root, "merge", "aa")
                nt_path = Path(taxa_root, "merge", "nt")
                # Genome mode: collect per-taxa cluster CSV for combined output.
                iter_num = taxa_root.name.removeprefix("iteration")
                csv_path = Path(taxa_root, "merge", f"{orthoset}_cluster_iter{iter_num}.csv")
                if csv_path.exists():
                    cluster_csv_entries.append((taxa.name, csv_path))
                # Grab the per-taxa coords GFF from the same merge folder.
                # Short-read taxa don't emit one, so only take it if present.
                for gff_path in sorted(Path(taxa_root, "merge").glob("*.gff")):
                    gff_entries.append((taxa.name, gff_path))
            if not aa_path.exists() or not nt_path.exists():
                printv(
                    f"WARNING: Either {aa_path} or {nt_path} doesn't exist. Skipping.",
                    args.verbose,
                    0,
                )
                continue
            all_aa_paths.extend(aa_path.iterdir())
            all_nt_paths.extend(nt_path.iterdir())

    # Process all AA and NT paths (avoid a pool when processes <= 1)
    if args.processes <= 1:
        aa_result = list(map(parse_gene, all_aa_paths))
        nt_result = list(map(parse_gene, all_nt_paths))
    else:
        aa_chunksize = max(1, len(all_aa_paths) // (args.processes * 4))
        nt_chunksize = max(1, len(all_nt_paths) // (args.processes * 4))
        with Pool(args.processes) as pool:
            aa_result = pool.map(parse_gene, all_aa_paths, chunksize=aa_chunksize)
            nt_result = pool.map(parse_gene, all_nt_paths, chunksize=nt_chunksize)

    def _merge_parsed_results(results, grabbed_map, out_dict):
        """Merge parse_gene results into out_dict, tracking already-grabbed refs."""
        for path, out_tuple in results:
            out_candidates, taxon_to_target, ref_sequences = out_tuple
            gene_name = path.name.split(".")[0]
            gene_name = _GENE_NAME_RE.sub(r"\1", gene_name)

            already_grabbed = grabbed_map[gene_name]

            # Stream targets directly: skip ones already grabbed and collect
            # new references in the same pass. Avoids building two intermediate
            # sets (all_targets and new_targets) per gene.
            references = []
            for targets in taxon_to_target.values():
                for target in targets:
                    if target in already_grabbed:
                        continue
                    already_grabbed.add(target)
                    references.append(ref_sequences[target])

            # Extend the output
            out_dict.setdefault(gene_name, []).extend(references + out_candidates)

    # Process AA and NT results with optimized 'already_grabbed' checks
    _merge_parsed_results(aa_result, grabbed_aa_references, aa_out)
    _merge_parsed_results(nt_result, grabbed_nt_references, nt_out)

    # Combine output is flat: <output>/aa, <output>/nt.  The downstream
    # align+merge in the reconcile path consume this layout directly
    # (they bypass run_root in second_run mode); only combine's *input*
    # discovery had to learn the new genomic iteration<N>/ layout.
    aa_out_path = Path(args.output_directory, "aa")
    nt_out_path = Path(args.output_directory, "nt")
    aa_out_path.mkdir(parents=True, exist_ok=True)
    nt_out_path.mkdir(parents=True, exist_ok=True)
    # Clear output directories to make reconcile safe
    delete_all_files(aa_out_path)
    delete_all_files(nt_out_path)

    aa_sequences = list(aa_out.items())
    nt_sequences = list(nt_out.items())

    if aa_sequences:
        per_thread = ceil(len(aa_sequences) / args.processes)

        aa_arguments = [
            (
                aa_out_path,
                aa_sequences[i : i + per_thread],
                ".aa.fa",
                args.compress,
            )
            for i in range(0, len(aa_sequences), per_thread)
        ]

        if args.processes <= 1:
            for aa_arg in aa_arguments:
                write_gene(*aa_arg)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(write_gene, aa_arguments)

        nt_per_thread = ceil(len(nt_sequences) / args.processes) if nt_sequences else per_thread
        nt_arguments = [
            (
                nt_out_path,
                nt_sequences[i : i + nt_per_thread],
                ".nt.fa",
                args.compress,
            )
            for i in range(0, len(nt_sequences), nt_per_thread)
        ]

        if args.processes <= 1:
            for nt_arg in nt_arguments:
                write_gene(*nt_arg)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(write_gene, nt_arguments)

    # Copy each per-taxa coords GFF into <output>/gff/. Named after the taxon
    # so copies from different taxa (same orthoset/iteration filename) don't collide.
    if gff_entries:
        gff_out_path = Path(args.output_directory, "gff")
        gff_out_path.mkdir(parents=True, exist_ok=True)
        for taxa_name, gff_path in gff_entries:
            taxa_stem = taxa_name[:-3] if taxa_name.endswith(".fa") else taxa_name
            shutil.copy2(gff_path, gff_out_path / f"{taxa_stem}.gff")
        printv(
            f"Copied {len(gff_entries)} GFF file(s) to: {gff_out_path}",
            args.verbose,
            0,
        )

    # Combined cluster CSV (genome mode only). One header at top, taxa column prepended.
    if cluster_csv_entries:
        combined_csv_path = Path(args.output_directory, f"{orthoset}_combined_cluster.csv")
        header_written = False
        with open(combined_csv_path, "w") as out_fp:
            for taxa_name, csv_path in cluster_csv_entries:
                with open(csv_path) as in_fp:
                    header = in_fp.readline().rstrip("\n")
                    if not header_written:
                        out_fp.write(f"taxa,{header}\n")
                        header_written = True
                    for line in in_fp:
                        line = line.rstrip("\n")
                        if not line.strip():
                            continue
                        out_fp.write(f"{taxa_name},{line}\n")
        printv(
            f"Wrote combined cluster CSV: {combined_csv_path}",
            args.verbose,
            0,
        )

    printv(
        f"Finished took {main_keeper.differential():.2f}s overall.",
        args.verbose,
        0,
    )
    return True
