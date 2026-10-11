from __future__ import annotations

import os
import shutil
from collections import defaultdict
from multiprocessing.pool import Pool
from pathlib import Path
import re

from isal import igzip as isal_gzip
from needletail import parse_fastx_string

from .utils.parsers import parse_fasta, write_fasta
from .utils.core import log_step, logerr, logv
from .utils.checkpoint import sealed_members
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


def _records(source):
    """Fasta records of a per-taxa file, read from disk or from its byte range in a tar."""
    if isinstance(source, str):
        yield from parse_fasta(source, True)
        return
    tar_path, name, offset, size = source
    with open(tar_path, "rb") as fp:
        fp.seek(offset)
        data = fp.read(size)
    if name.endswith(".gz"):
        data = isal_gzip.decompress(data)
    for record in parse_fastx_string(data.decode()):
        yield record.id, record.seq


@log_worker_errors
def parse_gene(source):
    """Parse one per-taxa fasta, loose on disk or stored in a checkpoint tar."""
    path = source if isinstance(source, str) else f"{source[0]}:{source[1]}"
    this_out = []
    this_refs = {}
    already_grabbed_references = set()
    taxon_to_target = defaultdict(list)
    malformed_count = 0
    for header, sequence in _records(source):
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


def _gene_of(source):
    """Gene a per-taxa fasta belongs to, subgroup files folded into their gene."""
    name = os.path.basename(source) if isinstance(source, str) else source[1]
    return _GENE_NAME_RE.sub(r"\1", name.split(".")[0])


@log_worker_errors
def combine_gene(job):
    """Merge one gene's per-taxa files, keeping each reference once, and write it."""
    gene, paths, out_path, extension, compress = job
    grabbed = set()
    out = []
    for path in paths:
        _, (candidates, taxon_to_target, ref_sequences) = parse_gene(path)
        for targets in taxon_to_target.values():
            for target in targets:
                if target not in grabbed:
                    grabbed.add(target)
                    out.append(ref_sequences[target])
        out.extend(candidates)
    write_fasta(Path(out_path, gene + extension), out, compress)


def _stage_files(folder):
    """Files of an aa/nt folder: paths when loose, tar byte ranges when sealed, None when absent."""
    folder = str(folder)
    if os.path.isdir(folder):
        return [os.path.join(folder, name) for name in os.listdir(folder)]
    return sealed_members(*os.path.split(folder))


def _taxon_files(taxon_dirs):
    """The aa and nt file lists of one taxon."""
    aa_path, nt_path = taxon_dirs
    return _stage_files(aa_path), _stage_files(nt_path)


def _map(pool, worker, jobs, chunksize=None):
    """Map worker over jobs in order, on the pool or inline when there is none."""
    if pool is None:
        return [worker(job) for job in jobs]
    return pool.map(worker, jobs, chunksize)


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

    if args.processes <= 1:
        return _combine(args, inputs, blacklist, None)
    with Pool(args.processes) as pool:
        return _combine(args, inputs, blacklist, pool)


def _combine(args, inputs, blacklist, pool):
    """Combine the checked inputs; pool is None when running in one process."""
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
        taxa_dirs = []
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
            taxa_dirs.append((aa_path, nt_path))

        # Sealed inputs are read from their tars in place, never unpacked.
        taxa_files = _map(pool, _taxon_files, taxa_dirs)
        for (aa_path, nt_path), (aa_files, nt_files) in zip(taxa_dirs, taxa_files):
            if aa_files is None or nt_files is None:
                logv(f"WARNING: Either {aa_path} or {nt_path} doesn't exist. Skipping.", level=0)
                continue
            # Taxa stay in listing order; combine_gene's reference de-duplication depends on it.
            all_aa_paths.extend(aa_files)
            all_nt_paths.extend(nt_files)

    if not all_aa_paths and not all_nt_paths:
        logerr("No taxa produced merge/blosum output under the given input(s); nothing to combine. Please make sure the pipeline (through Merge) ran for these taxa.")
        return False

    # One job per gene and molecule, so sequences never pass through this process.
    aa_by_gene = defaultdict(list)
    nt_by_gene = defaultdict(list)
    for gene_path in all_aa_paths:
        aa_by_gene[_gene_of(gene_path)].append(gene_path)
    for gene_path in all_nt_paths:
        nt_by_gene[_gene_of(gene_path)].append(gene_path)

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

    if aa_by_gene:
        jobs = [
            (gene, paths, aa_out_path, ".aa.fa", args.compress)
            for gene, paths in aa_by_gene.items()
        ]
        jobs += [
            (gene, paths, nt_out_path, ".nt.fa", args.compress)
            for gene, paths in nt_by_gene.items()
        ]
        _map(pool, combine_gene, jobs, 1)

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
