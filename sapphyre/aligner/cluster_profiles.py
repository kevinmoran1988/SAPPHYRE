from collections import defaultdict
import os
from subprocess import Popen, run, TimeoutExpired
from time import time
from typing import List, Dict, Tuple
from math import ceil

from psutil import Process
from ..utils.parsers import write_fasta
from sapphyre_tools import sigclust  # or wherever sigclust is defined


def _parse_diamond_output(cluster_file: str) -> List[List[str]]:
    """Parses output from diamond cluster into a list of sequence header lists.

    Args:
    ----
        cluster_file (str): File path for cluster.
    Returns:
    -------
        List[List[str]]: Computed result for  parse diamond output.
    """
    cluster_children = defaultdict(list)
    with open(cluster_file) as f:
        for line in f:
            master, child = line.strip().split("\t", 1)
            cluster_children[master].append(child)
    return list(cluster_children.values())


def _split_large_clusters(
    clusters: List[List[str]],
    sequence_data: Dict[str, str],
    subcluster_threshold: int,
    target_subcluster_size: int,
) -> List[List[str]]:
    """Subdivides clusters using sigclust if they exceed a size threshold.

    Args:
    ----
        clusters (List[List[str]]): List[List[str]] value for clusters.
        sequence_data (Dict[str, str]): Dict[str, str] value for sequence data.
        subcluster_threshold (int): Threshold used for subcluster threshold.
        target_subcluster_size (int): int value for target subcluster size.
    Returns:
    -------
        List[List[str]]: Computed result for  split large clusters.
    """
    output_clusters = []

    for group in clusters:
        if not group:
            continue

        if len(group) > subcluster_threshold:
            clusters_to_create = ceil(len(group) / target_subcluster_size)
            records = [(header, sequence_data[header]) for header in group]
            subclustered = sigclust(records, 8, clusters_to_create)
            output_clusters.extend(subclustered)
        else:
            output_clusters.append(group)

    return output_clusters


def generate_clusters(
    sequences: List[Tuple[str, str]],
    tmpdir: str,
    approx_identity: float = 87.5,
    minimum_member_coverage: float = 75.0,
    subcluster_threshold: int = 1000,
    target_subcluster_size: int = 500,
    threads: int = 1,
) -> Dict[int, List[Tuple[str, str]]]:
    """Generates clusters of sequences using DIAMOND and optional subclustering using sigclust.

    This function first runs DIAMOND to cluster sequences based on their similarity.
    If any clusters exceed a specified size, it further subdivides them using sigclust.

    Args:
        sequences (List[Tuple[str, str]]): List of tuples containing sequence headers and sequences.
        tmpdir (str): Temporary directory for intermediate files.
        debug (bool, optional): Enable debug. Defaults to False.
        approx_identity (float, optional): The identity cutoff argument passed to diamond cluster binary. Defaults to 87.5.
        minimum_member_coverage (optional): The minimum coverage of the cluster member argument passed to diamond cluster binary. Defaults to 75.0.
        subcluster_threshold (int, optional): Threshold to trigger subcluster. Defaults to 1000.
        target_subcluster_size (int, optional): Size sigclust should attempt to subcluster to. Defaults to 500.
        threads (int, optional): Threads to pass to diamond cluster. Defaults to 1.

    Returns:
        Dict[int, List[Tuple[str, str]]]: Dictionary where keys are cluster IDs and values are lists of tuples containing sequence headers and sequences.
    """
    if len(sequences) <= 5:
        # Return each seq as a cluster
        return {i: [rec] for i, rec in enumerate(sequences)}
    # Convert input list to a lookup dict for fast access
    sequence_dict = {header: seq for header, seq in sequences}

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
    with Popen(terminal_args) as diamond_run:
        diamond_process = Process(diamond_run.pid)
        first_zero_time = None
        DIAMOND_WAIT = 10
        # Prime cpu_percent so the next read is measured over a real interval.
        diamond_process.cpu_percent(interval=None)
        while True:
            try:
                # Block for DIAMOND_WAIT seconds instead of tight polling.
                diamond_run.wait(timeout=DIAMOND_WAIT)
                break
            except TimeoutExpired:
                cpu_percent = diamond_process.cpu_percent(interval=None)
                if cpu_percent == 0.0:
                    if first_zero_time is None:
                        first_zero_time = time()
                    elif time() - first_zero_time > DIAMOND_WAIT:
                        print(
                            f"Zombie diamond process {diamond_run.pid} found. Breaking and rerunning"
                        )
                        diamond_process.terminate()
                        break
                else:
                    first_zero_time = None

        if diamond_run.returncode != 0:
            print(
                f"Non-zero exit code for diamond, rerunning process {diamond_run.pid} on {input_fasta}"
            )
            run(terminal_args, check=False)

    # Parse clustering results and apply optional subclustering
    raw_clusters = _parse_diamond_output(cluster_output)

    cluster_header_lists = _split_large_clusters(
        raw_clusters, sequence_dict, subcluster_threshold, target_subcluster_size
    )

    # Convert header groups into (header, seq) format
    final_clusters = {
        i: [(header, sequence_dict[header]) for header in group]
        for i, group in enumerate(cluster_header_lists)
    }

    # Write debug output if requested
    # TODO Improve debug output to include more information
    # if debug:
    #     debug_dir = os.path.join(tmpdir, "debug_clusters")
    #     os.makedirs(debug_dir, exist_ok=True)
    #     for idx, records in final_clusters.items():
    #         write_fasta(os.path.join(debug_dir, f"cluster_{idx}.fa"), records)

    return final_clusters
