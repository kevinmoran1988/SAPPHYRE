from __future__ import annotations

import csv
import os
import shutil
from collections import defaultdict
from math import ceil
from multiprocessing.pool import Pool
from pathlib import Path
import re

from .utils.parsers import parse_fasta, write_fasta
from .utils.core import log_step, logerr, logv
from .utils.common import is_genome_by_flag, latest_iteration_with_data, log_worker_errors, run_root
from .utils.reporter_utils import clean_taxa

_GENE_NAME_RE = re.compile(r"^iteration\d+_(.+?)_group\d+$")

# When True, reconcile (combine) drops isoforms tagged isoform_type="truncated"
# by pseudogene_detect: they are excluded from the reconciled AA/NT output and
# the combined cluster CSV. Truncated isoforms are still kept in the per-taxa
# consensus_merge output. Set to False to carry them through into reconcile.
SKIP_TRUNCATED_ISOFORMS = True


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


def _candidate_cluster_key(header):
    """(taxa, gene, cluster_index) for a rewritten candidate header, else None.

    Rewritten genome headers look like ``gene|ref|taxa|clus_N[_M]``; the key is
    used to match the truncated-cluster set built from the per-taxa cluster CSVs.
    Non-genome (no ``clus_`` node) headers return None so they are never skipped.
    """
    fields = header.split("|")
    if len(fields) >= 4 and fields[3].startswith("clus_"):
        return (fields[2], fields[0].split(".")[0], fields[3][len("clus_"):])
    return None


def _load_truncated_clusters(cluster_csv_entries):
    """Set of ``(taxa_id, gene, cluster_index)`` whose isoform_type is "truncated".

    Reads each per-taxa cluster CSV (which carries pseudogene_detect's isoform
    tag). ``taxa_id`` uses ``clean_taxa(taxa folder name)`` to match a candidate
    header's field-2, mirroring finalize's cluster-CSV join. Columns are located
    by name, so the join is robust to column-order changes.
    """
    truncated = set()
    for taxa_name, csv_path in cluster_csv_entries:
        taxa_id = clean_taxa(taxa_name)
        try:
            with open(csv_path, newline="") as fp:
                reader = csv.reader(fp)
                try:
                    header = next(reader)
                except StopIteration:
                    continue
                try:
                    iso_col = header.index("isoform_type")
                    gene_col = header.index("gene")
                    idx_col = header.index("cluster_index")
                except ValueError:
                    continue
                need = max(iso_col, gene_col, idx_col)
                for row in reader:
                    if len(row) > need and row[iso_col].strip().lower() == "truncated":
                        truncated.add(
                            (taxa_id, row[gene_col].split(".")[0], row[idx_col].strip())
                        )
        except OSError:
            continue
    return truncated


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
            if not aa_path.exists() or not nt_path.exists():
                logv(f"WARNING: Either {aa_path} or {nt_path} doesn't exist. Skipping.", level=0)
                continue
            all_aa_paths.extend(aa_path.iterdir())
            all_nt_paths.extend(nt_path.iterdir())

    if not all_aa_paths and not all_nt_paths:
        logerr("No taxa produced merge/blosum output under the given input(s); nothing to combine. Please make sure the pipeline (through Merge) ran for these taxa.")
        return False

    # Truncated isoforms are kept in the per-taxa consensus_merge output but
    # dropped from the reconciled output here. Empty when the flag is off.
    truncated_clusters = (
        _load_truncated_clusters(cluster_csv_entries) if SKIP_TRUNCATED_ISOFORMS else set()
    )
    truncated_dropped = [0]  # sequence records actually filtered (aa + nt)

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

            # Drop truncated isoforms from the reconciled output (references are
            # never keyed, so only candidate sequences are affected).
            if truncated_clusters:
                kept = []
                for cand in out_candidates:
                    if _candidate_cluster_key(cand[0]) in truncated_clusters:
                        truncated_dropped[0] += 1
                        continue
                    kept.append(cand)
                out_candidates = kept

            # Extend the output
            out_dict.setdefault(gene_name, []).extend(references + out_candidates)

    # Process AA and NT results with optimized 'already_grabbed' checks
    _merge_parsed_results(aa_result, grabbed_aa_references, aa_out)
    _merge_parsed_results(nt_result, grabbed_nt_references, nt_out)

    if truncated_clusters:
        logv(
            f"Combine: {len(truncated_clusters)} truncated isoform cluster(s) "
            f"identified; dropped {truncated_dropped[0]} sequence record(s) "
            f"from the reconciled output.",
            level=0,
        )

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
        logv(f"Copied {len(gff_entries)} GFF file(s) to: {gff_out_path}", level=0)

    # Combined cluster CSV (genome mode only). One header at top, taxa column prepended.
    if cluster_csv_entries:
        combined_csv_path = Path(args.output_directory, f"{orthoset}_combined_cluster.csv")
        header_written = False
        with open(combined_csv_path, "w") as out_fp:
            for taxa_name, csv_path in cluster_csv_entries:
                with open(csv_path) as in_fp:
                    header = in_fp.readline().rstrip("\n")
                    # Locate isoform_type so truncated rows can be dropped to
                    # stay consistent with the skipped sequences (see above).
                    header_cols = header.split(",")
                    iso_col = header_cols.index("isoform_type") if "isoform_type" in header_cols else None
                    if not header_written:
                        out_fp.write(f"taxa,{header}\n")
                        header_written = True
                    for line in in_fp:
                        line = line.rstrip("\n")
                        if not line.strip():
                            continue
                        if SKIP_TRUNCATED_ISOFORMS and iso_col is not None:
                            row_cols = line.split(",")
                            if len(row_cols) > iso_col and row_cols[iso_col].strip().lower() == "truncated":
                                continue
                        out_fp.write(f"{taxa_name},{line}\n")
        logv(f"Wrote combined cluster CSV: {combined_csv_path}", level=0)

    log_step("Finished", "overall.", elapsed=True, level=0)
    return True
