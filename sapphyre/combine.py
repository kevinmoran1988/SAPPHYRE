from __future__ import annotations

import os
import shutil
from collections import defaultdict
from math import ceil
from multiprocessing import get_context
from multiprocessing.pool import Pool
from pathlib import Path
import re

from .utils.parsers import parse_fasta, write_fasta
from .utils.core import log_step, logerr, logv
from .utils.checkpoint import ensure_available, is_sealed, seal
from .utils.common import is_genome_by_flag, latest_iteration_with_data, log_worker_errors, run_root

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
        except OSError:
            logerr(f"Warning: Failed to remove {fasta}")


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
        logv(f"WARNING: {taxa.name} has no --orthoset to resolve its output "
            f"path. Skipping.", level=0)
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
        logv(f"WARNING: No iteration<N> folders found under "
            f"{taxa.name}/{orthoset}/. Skipping.", level=0)
        return None
    iteration_root = Path(taxa, orthoset, f"iteration{iteration_n}")
    if not iteration_root.is_dir():
        logv(f"WARNING: Requested iteration {iteration_n} not found at "
            f"{iteration_root}. Skipping.", level=0)
        return None
    return iteration_root


@log_worker_errors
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
    for header, sequence in parse_fasta(path, True):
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


# Set before the writer pool is forked so workers inherit the sequence list
# instead of receiving pickled slices of it. The slices are the combined
# output of every taxa, so shipping them scaled with the run.
_WRITE_SEQS = None


def _write_gene_slice(job):
    """Write one slice of the inherited sequence list. Runs in a forked worker."""
    out_path, start, end, extension, compress = job
    write_gene(out_path, _WRITE_SEQS[start:end], extension, compress)


def _write_all(sequences, out_path, extension, processes, compress):
    """Fan fasta writing out over slices of `sequences`."""
    if not sequences:
        return
    per_thread = max(1, ceil(len(sequences) / processes)) if processes > 1 else len(sequences)
    jobs = [
        (out_path, i, min(i + per_thread, len(sequences)), extension, compress)
        for i in range(0, len(sequences), per_thread)
    ]
    global _WRITE_SEQS
    _WRITE_SEQS = sequences
    try:
        if processes <= 1:
            for job in jobs:
                _write_gene_slice(job)
        else:
            with get_context("fork").Pool(processes) as pool:
                pool.map(_write_gene_slice, jobs, chunksize=1)
    finally:
        _WRITE_SEQS = None


@log_worker_errors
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
    inputs = [Path(i) for i in args.INPUT]

    missing = [str(p) for p in inputs if not p.exists()]
    if missing:
        logerr(f"Combine input folder(s) not found: {', '.join(missing)}. Please check the paths passed to Combine.")
        return False

    blacklist = set()
    if args.blacklist:
        if not os.path.exists(args.blacklist):
            logerr(f"Blacklist file not found at {args.blacklist}. Please check the --blacklist path.")
            return False
        with open(args.blacklist) as f:
            for line in f:
                blacklist.add(line.strip().lower().replace(".fa", ""))

    aa_out = {}
    nt_out = {}
    grabbed_aa_references = defaultdict(set)
    grabbed_nt_references = defaultdict(set)

    all_aa_paths = []
    all_nt_paths = []
    unpacked = []
    cluster_csv_entries = []  # (taxa_name, csv_path) for genome-mode taxa
    gff_entries = []  # (taxa_name, gff_path) for taxa that produced a coords GFF

    # Single iteration shared across all INPUTs.  None means "auto-pick the
    # highest iteration found inside each genome's folder".
    requested_iteration = getattr(args, "iteration", None)
    orthoset = getattr(args, "orthoset", None)

    # Collect all paths to process
    for item in inputs:
        logv(f"Merging directory: {item}", level=0)
        for taxa in item.iterdir():
            taxa_name_trimmed = taxa.name.lower().replace(".fa", "")
            if taxa_name_trimmed in blacklist:
                logv(f"Skipping {taxa.name} due to blacklist.", level=0)
                continue
            elif taxa_name_trimmed.startswith(("gca_", "gcf_")):
                trimmed_id = "_".join(
                    taxa_name_trimmed.split("_")[:2]
                )  # Extract ID before the second '_'
                if trimmed_id in blacklist:
                    logv(f"Skipping {taxa.name} due to blacklist (matched ID: {trimmed_id}).", level=0)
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
            if is_sealed(aa_path.parent):
                unpacked.append(aa_path.parent)
            ensure_available(aa_path.parent)
            if not aa_path.exists() or not nt_path.exists():
                logv(f"WARNING: Either {aa_path} or {nt_path} doesn't exist. Skipping.", level=0)
                continue
            # iterdir() is listdir() plus a Path built per entry; the
            # consumers below only need the string, so skip building 755k of
            # them. listdir order matches iterdir's, which the reference
            # de-duplication in _merge_parsed_results depends on.
            all_aa_paths.extend(os.path.join(aa_path, n) for n in os.listdir(aa_path))
            all_nt_paths.extend(os.path.join(nt_path, n) for n in os.listdir(nt_path))

    if not all_aa_paths and not all_nt_paths:
        logerr("No taxa produced merge/blosum output under the given input(s); nothing to combine. Please make sure the pipeline (through Merge) ran for these taxa.")
        return False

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

    # Inputs are in memory now; put back the ones that arrived sealed.
    for stage_root in unpacked:
        seal(stage_root, True)

    def _merge_parsed_results(results, grabbed_map, out_dict):
        """Merge parse_gene results into out_dict, tracking already-grabbed refs."""
        for path, out_tuple in results:
            out_candidates, taxon_to_target, ref_sequences = out_tuple
            gene_name = os.path.basename(path).split(".")[0]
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
        _write_all(aa_sequences, aa_out_path, ".aa.fa", args.processes, args.compress)
        _write_all(nt_sequences, nt_out_path, ".nt.fa", args.processes, args.compress)

    # Copy each per-taxa coords GFF into <output>/gff/. Named after the taxon
    # so copies from different taxa (same orthoset/iteration filename) don't collide.
    if gff_entries:
        gff_out_path = Path(args.output_directory, "gff")
        gff_out_path.mkdir(parents=True, exist_ok=True)
        for taxa_name, gff_path in gff_entries:
            taxa_stem = taxa_name[:-3] if taxa_name.endswith(".fa") else taxa_name
            shutil.copy2(gff_path, gff_out_path / f"{taxa_stem}.gff")
        logv(f"Copied {len(gff_entries)} GFF file(s) to: {gff_out_path}", level=0)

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
        logv(f"Wrote combined cluster CSV: {combined_csv_path}", level=0)

    log_step("Finished", "overall.", elapsed=True, level=0)
    return True
