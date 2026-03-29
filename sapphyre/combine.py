from __future__ import annotations

import os
import traceback
from collections import defaultdict
from math import ceil
from multiprocessing.pool import Pool
from pathlib import Path
import re

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.parsers import parse_fasta, write_fasta
from .utils.core import printv


def delete_all_files(path: str) -> None:
    """Delete all files.

    Args:
    ----
        path (str): Filesystem path.
    Returns:
    -------
        None: None.
    """
    fastas = [os.path.join(path, x) for x in os.listdir(path) if ".fa" in x]
    for fasta in fastas:
        try:
            os.remove(fasta)
        except OSError as e:
            print(f"Warning: Failed to remove {fasta}: {e}")
            traceback.print_exc()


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
    for header, sequence in parse_fasta(str(path), True):
        if header.endswith("."):
            fields = header.split("|")
            if len(fields) < 3:
                print(f"Warning: Malformed reference header in {path}: {header!r}")
                continue
            if fields[2] not in already_grabbed_references:
                taxon_to_target[fields[1]].append(fields[2])
                already_grabbed_references.add(fields[2])
                this_refs[fields[2]] = header, sequence.replace("-", "")
        else:
            if "NODE_11685&&NODE_11686_1&&NODE_11686&&11687" in header:
                print(path)
                print(sequence)
            this_out.append((header, sequence.replace("-", "")))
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
            if args.gene_finding_mode in {"map", "mapmulti"}:
                aa_path = Path(taxa, "outlier", "blosum", "aa")
                nt_path = Path(taxa, "outlier", "blosum", "nt")
            else:
                aa_path = Path(taxa, "merge", "aa")
                nt_path = Path(taxa, "merge", "nt")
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
        with Pool(args.processes) as pool:
            aa_result = pool.map(parse_gene, all_aa_paths, chunksize=8)
            nt_result = pool.map(parse_gene, all_nt_paths, chunksize=8)

    # Process AA results with optimized 'already_grabbed' checks
    for path, out_tuple in aa_result:
        out_candidates, taxon_to_target, ref_sequences = out_tuple
        gene_name = path.name.split(".")[0]
        gene_name = re.sub(r"^iteration\d+_(.+?)_group\d+$", r"\1", gene_name)

        already_grabbed = grabbed_aa_references[gene_name]

        # Collect all targets into a set
        all_targets = set()
        for targets in taxon_to_target.values():
            all_targets.update(targets)

        # Compute new targets
        new_targets = all_targets - already_grabbed

        # Retrieve reference sequences
        references = [ref_sequences[target] for target in new_targets]

        # Update already grabbed targets
        already_grabbed.update(new_targets)

        # Extend the output
        aa_out.setdefault(gene_name, []).extend(references + out_candidates)

    # Process NT results with optimized 'already_grabbed' checks
    for path, out_tuple in nt_result:
        out_candidates, taxon_to_target, ref_sequences = out_tuple
        gene_name = path.name.split(".")[0]
        gene_name = re.sub(r"^iteration\d+_(.+?)_group\d+$", r"\1", gene_name)
        already_grabbed = grabbed_nt_references[gene_name]

        # Collect all targets into a set
        all_targets = set()
        for targets in taxon_to_target.values():
            all_targets.update(targets)

        # Compute new targets
        new_targets = all_targets - already_grabbed

        # Retrieve reference sequences
        references = [ref_sequences[target] for target in new_targets]

        # Update already grabbed targets
        already_grabbed.update(new_targets)

        # Extend the output
        nt_out.setdefault(gene_name, []).extend(references + out_candidates)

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

        nt_arguments = [
            (
                nt_out_path,
                nt_sequences[i : i + per_thread],
                ".nt.fa",
                args.compress,
            )
            for i in range(0, len(nt_sequences), per_thread)
        ]

        if args.processes <= 1:
            for nt_arg in nt_arguments:
                write_gene(*nt_arg)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(write_gene, nt_arguments)

    printv(
        f"Finished took {main_keeper.differential():.2f}s overall.",
        args.verbose,
        0,
    )
    return True
