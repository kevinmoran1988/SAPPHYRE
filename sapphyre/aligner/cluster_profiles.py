from collections import defaultdict
import os
from subprocess import Popen, TimeoutExpired
from time import time
from math import ceil

from psutil import NoSuchProcess, Process
from ..utils.parsers import write_fasta
from sapphyre_tools import sigclust  # or wherever sigclust is defined

# Kmer length passed to sigclust for signature-based subclustering.
SIGCLUST_KMER_LENGTH = 8


def _run_diamond_with_zombie_detect(terminal_args: list[str]) -> int:
    """Run DIAMOND under Popen with cpu-based zombie detection.

    Returns the process returncode. If the process appears stuck (cpu=0
    for longer than the wait window), terminates it and returns the
    resulting non-zero signal code so callers can decide whether to retry.
    """
    DIAMOND_WAIT = 10
    with Popen(terminal_args) as diamond_run:
        try:
            diamond_process = Process(diamond_run.pid)
            # Prime cpu_percent so the next read is measured over a real interval.
            diamond_process.cpu_percent(interval=None)
        except NoSuchProcess:
            # DIAMOND already exited; just reap and return its code.
            diamond_run.wait()
            return diamond_run.returncode
        first_zero_time = None
        while True:
            try:
                # Block for DIAMOND_WAIT seconds instead of tight polling.
                diamond_run.wait(timeout=DIAMOND_WAIT)
                break
            except TimeoutExpired:
                try:
                    cpu_percent = diamond_process.cpu_percent(interval=None)
                except NoSuchProcess:
                    # Process exited between polls; loop back to wait().
                    continue
                if cpu_percent == 0.0:
                    if first_zero_time is None:
                        first_zero_time = time()
                    elif time() - first_zero_time > DIAMOND_WAIT:
                        print(
                            f"Zombie diamond process {diamond_run.pid} found. Terminating."
                        )
                        diamond_process.terminate()
                        # Reap the terminated process so it doesn't linger as
                        # a zombie. Also ensures returncode is set to a
                        # non-zero signal value so callers see the failure.
                        try:
                            diamond_run.wait(timeout=5)
                        except TimeoutExpired:
                            diamond_run.kill()
                            diamond_run.wait()
                        break
                else:
                    first_zero_time = None
        return diamond_run.returncode


def _parse_diamond_output(cluster_file: str) -> list[list[str]]:
    """Parses output from diamond cluster into a list of sequence header lists.

    DIAMOND's `cluster` subcommand emits one `representative<TAB>member` line
    per sequence, including a self-mapping line where representative == member.
    This means every representative appears in its own cluster's member list,
    so we don't need to add it explicitly.

    Args:
    ----
        cluster_file (str): File path for cluster.
    Returns:
    -------
        list[list[str]]: Computed result for  parse diamond output.
    """
    cluster_children = defaultdict(list)
    with open(cluster_file) as f:
        for line in f:
            master, child = line.strip().split("\t", 1)
            cluster_children[master].append(child)
    return list(cluster_children.values())


def _split_large_clusters(
    clusters: list[list[str]],
    sequence_data: dict[str, str],
    subcluster_threshold: int,
    target_subcluster_size: int,
) -> list[list[str]]:
    """Subdivides clusters using sigclust if they exceed a size threshold.

    Args:
    ----
        clusters (list[list[str]]): list[list[str]] value for clusters.
        sequence_data (dict[str, str]): dict[str, str] value for sequence data.
        subcluster_threshold (int): Threshold used for subcluster threshold.
        target_subcluster_size (int): int value for target subcluster size.
    Returns:
    -------
        list[list[str]]: Computed result for  split large clusters.
    """
    output_clusters = []

    for group in clusters:
        if len(group) > subcluster_threshold:
            clusters_to_create = ceil(len(group) / target_subcluster_size)
            records = [(header, sequence_data[header]) for header in group]
            subclustered = sigclust(records, SIGCLUST_KMER_LENGTH, clusters_to_create)
            output_clusters.extend(subclustered)
        elif group:
            output_clusters.append(group)

    return output_clusters


def generate_clusters(
    sequences: list[tuple[str, str]],
    tmpdir: str,
    approx_identity: float = 87.5,
    minimum_member_coverage: float = 75.0,
    subcluster_threshold: int = 1000,
    target_subcluster_size: int = 500,
    threads: int = 1,
) -> dict[int, list[tuple[str, str]]]:
    """Generates clusters of sequences using DIAMOND and optional subclustering using sigclust.

    This function first runs DIAMOND to cluster sequences based on their similarity.
    If any clusters exceed a specified size, it further subdivides them using sigclust.

    Args:
        sequences (list[tuple[str, str]]): List of tuples containing sequence headers and sequences.
        tmpdir (str): Temporary directory for intermediate files.
        approx_identity (float, optional): The identity cutoff argument passed to diamond cluster binary. Defaults to 87.5.
        minimum_member_coverage (optional): The minimum coverage of the cluster member argument passed to diamond cluster binary. Defaults to 75.0.
        subcluster_threshold (int, optional): Threshold to trigger subcluster. Defaults to 1000.
        target_subcluster_size (int, optional): Size sigclust should attempt to subcluster to. Defaults to 500.
        threads (int, optional): Threads to pass to diamond cluster. Defaults to 1.

    Returns:
        dict[int, list[tuple[str, str]]]: Dictionary where keys are cluster IDs and values are lists of tuples containing sequence headers and sequences.
    """
    # For very small inputs, skip DIAMOND (its startup overhead dwarfs any
    # clustering benefit) and return each sequence as its own singleton cluster.
    if len(sequences) <= 5:
        return {i: [rec] for i, rec in enumerate(sequences)}
    # Convert input list to a lookup dict for fast access
    sequence_dict = dict(sequences)

    # Paths for DIAMOND I/O
    input_fasta = os.path.join(tmpdir, "input.fa")
    cluster_output = os.path.join(tmpdir, "clusters.clu")
    write_fasta(input_fasta, sequences)

    # Run DIAMOND clustering
    terminal_args = [
        "diamond",
        "cluster",
        "-d",
        input_fasta,
        "-o",
        cluster_output,
        "--approx-id",
        str(approx_identity),
        "--member-cover",
        str(minimum_member_coverage),
        "--threads",
        str(threads),
        "--ignore-warnings",
        "--quiet",
    ]
    returncode = _run_diamond_with_zombie_detect(terminal_args)
    if returncode != 0:
        print(
            f"Non-zero exit code ({returncode}) for diamond on {input_fasta}; retrying once."
        )
        returncode = _run_diamond_with_zombie_detect(terminal_args)
        if returncode != 0:
            raise RuntimeError(
                f"diamond cluster failed twice on {input_fasta} "
                f"(final exit code {returncode})"
            )

    # Parse clustering results and apply optional subclustering
    raw_clusters = _parse_diamond_output(cluster_output)

    cluster_header_lists = _split_large_clusters(
        raw_clusters, sequence_dict, subcluster_threshold, target_subcluster_size
    )

    # Convert header groups into (header, seq) format
    return {
        i: [(header, sequence_dict[header]) for header in group]
        for i, group in enumerate(cluster_header_lists)
    }
