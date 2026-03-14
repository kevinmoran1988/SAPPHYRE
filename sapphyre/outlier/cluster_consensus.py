from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path
from statistics import median
from msgspec import Struct
from sapphyre_tools import (
    find_index_pair,
)
from ..utils.directional_cluster import cluster_ids, quick_rec
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.cluster_consensus_report import render_cluster_analysis_report
from ..utils.core import printv


class cluster_obj(Struct):
    cluster_set: set
    start: int
    end: int
    coverage: float
    seq_data: list
    seq_data_coords: set


def format_cluster_range(cluster: cluster_obj) -> str:
    """Return a compact range label for cluster logs."""
    return f"{cluster.start}-{cluster.end}"


def within_highest_coverage(
    gene, events, clusters, overlap_perc, within=0.1
):  # kick 10% less coverage
    """Keep clusters that stay near the highest observed coverage.

    Args:
    ----
        gene (Any): Value for gene.
        events (Any): Value for events.
        clusters (Any): Value for clusters.
        overlap_perc (Any): Value for overlap perc.
        within (Any): Value for within.
    Returns:
    -------
        Any: Computed result for within highest coverage.
    """
    highest_cluster = max(clusters, key=lambda x: x.coverage)
    highest_coverage_cluster = highest_cluster.coverage

    highest_data_coords = highest_cluster.seq_data_coords

    req_coverage = highest_coverage_cluster - within

    within = []
    for cluster in clusters:

        cluster_data_coords = cluster.seq_data_coords
        overlap = highest_data_coords.intersection(cluster_data_coords)

        percent = 0
        if overlap:
            amount = len(overlap)
            start, end = min(cluster_data_coords), max(cluster_data_coords)
            highest_start, highest_end = min(highest_data_coords), max(
                highest_data_coords
            )
            percent = amount / (min((end - start), (highest_end - highest_start)) + 1)

        if percent >= overlap_perc:
            if cluster.coverage < req_coverage:
                events.append(
                    {
                        "gene": gene,
                        "kind": "coverage",
                        "range": format_cluster_range(cluster),
                        "overlap": percent,
                        "coverage": cluster.coverage,
                        "highest": highest_coverage_cluster,
                        "ratio": (
                            cluster.coverage / highest_coverage_cluster
                            if highest_coverage_cluster
                            else 0
                        ),
                    }
                )
                continue

        within.append(cluster)

    return within


def do_gene(
    gene: str,
    aa_gene_input_path: str,
    nt_gene_input_path: str,
    aa_gene_output_path: str,
    nt_gene_output_path: str,
    compress: bool,
    verbose: int,
    cluster_overlap_requirement: float,
    cluster_max_distance: int,
):
    """Run gene.

    Args:
    ----
        gene (str): Gene identifier.
        aa_gene_input_path (str): Path to aa gene input.
        nt_gene_input_path (str): Path to nt gene input.
        aa_gene_output_path (str): Path to aa gene output.
        nt_gene_output_path (str): Path to nt gene output.
        compress (bool): Whether to gzip-compress output files.
        verbose (int): Verbosity level.
        cluster_overlap_requirement (float): float value for cluster overlap requirement.
        cluster_max_distance (int): int value for cluster max distance.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    printv(f"Processing {gene}", verbose, 2)
    reference_data_cols = set()
    ids = []
    events = []
    cluster_consensi = {}

    ref_consensus = defaultdict(set)
    sequences = []
    ref_lengths = []

    for header, seq in parse_fasta(path.join(aa_gene_input_path, gene)):
        start, end = find_index_pair(seq, "-")
        if header.endswith("."):
            ref_lengths.append(len(seq) - seq.count("-"))
            for i, let in enumerate(seq[start:end], start):
                if let != "-":
                    ref_consensus[i].add(let)
                    reference_data_cols.add(i)

            continue

        frame = int(header.split("|")[4])
        ids.append(quick_rec(header, frame, seq, start, end))
        sequences.append((header, seq))
        msa_length = len(seq)

    max_gap_size = round(msa_length * 0.3)
    clusters, _, this_csv_data = cluster_ids(
        gene,
        ids,
        cluster_max_distance,
        max_gap_size,
        reference_data_cols,
        median(ref_lengths),
        output_csv=True,
        req_seq_coverage=0,
    )

    final_clusters = []
    for cluster_set, cluster_range, cluster_coverage in clusters:
        this_cluster_seq = []

        cluster_min_start = None
        cluster_min_end = None
        for header, seq in sequences:
            if header.split("|")[3] in cluster_set:
                start, end = find_index_pair(seq, "-")
                this_cluster_seq.append((header, seq, start, end))

                if cluster_min_start is None:
                    cluster_min_start = start
                    cluster_min_end = end
                else:
                    cluster_min_start = min(cluster_min_start, start)
                    cluster_min_end = max(cluster_min_end, end)

        this_cluster_coords = set(range(cluster_min_start, cluster_min_end))

        final_clusters.append(
            cluster_obj(
                cluster_set,
                cluster_range[0],
                cluster_range[1],
                cluster_coverage,
                this_cluster_seq,
                this_cluster_coords,
            )
        )

    if not clusters:
        return events, this_csv_data

    final_clusters = within_highest_coverage(
        gene, events, final_clusters, cluster_overlap_requirement
    )

    for i, cluster in enumerate(final_clusters):
        cluster_consensi[i] = None

    if len(final_clusters) >= 2:
        cluster_percents = []

        for x, cluster in enumerate(final_clusters):
            cluster_consensus = defaultdict(set)
            for _, seq, start, end in cluster.seq_data:
                for i, let in enumerate(seq[start:end], start):
                    if let != "-":
                        cluster_consensus[i].add(let)

            cluster_match = 0
            cluster_cols = 0
            for i, clets in cluster_consensus.items():
                cluster_cols += 1
                if clets.intersection(ref_consensus[i]):
                    cluster_match += 1

            cluster_consensi[x] = cluster_consensus
            percent = 0 if cluster_cols == 0 else cluster_match / cluster_cols
            cluster_percents.append((x, cluster, percent))

        max_cluster = max(cluster_percents, key=lambda x: x[2])
        max_percent = max_cluster[2]
        max_data_coords = max_cluster[1].seq_data_coords
        max_end = max(max_data_coords)
        max_start = min(max_data_coords)

        for i, cluster, cluster_percent in cluster_percents:
            data_coords = cluster.seq_data_coords
            cluster_overlap = max_data_coords.intersection(data_coords)
            if not cluster_overlap:
                continue

            amount = len(cluster_overlap)
            cluster_start = min(data_coords)
            cluster_end = max(data_coords)
            percent = amount / (
                min((cluster_end - cluster_start), (max_end - max_start)) + 1
            )

            if percent < cluster_overlap_requirement:
                continue

            if (
                abs(cluster_percent - max_percent) > 0.1
            ):  # 10% difference to reference matching percent
                events.append(
                    {
                        "gene": gene,
                        "kind": "ref_match",
                        "range": format_cluster_range(cluster),
                        "coverage": cluster.coverage,
                        "max_ref": max_percent,
                        "this_ref": cluster_percent,
                        "ref_drop": max_percent - cluster_percent,
                    }
                )
                cluster_consensi.pop(i)

        cluster_percents = [i for i in cluster_percents if i[0] in cluster_consensi]
        cluster_percents.sort(key=lambda x: (x[1].start, x[1].end), reverse=True)

        if len(cluster_percents) > 1:
            kicked = True
            while kicked:
                kicked = False
                cluster_percents = [
                    i for i in cluster_percents if i[0] in cluster_consensi
                ]
                for cluster_a, cluster_b in combinations(cluster_percents, 2):
                    consensus_a = cluster_consensi[cluster_a[0]]
                    consensus_b = cluster_consensi[cluster_b[0]]

                    data_cols_a = cluster_a[1].seq_data_coords
                    data_cols_b = cluster_b[1].seq_data_coords

                    match_ref_a = cluster_a[2]
                    match_ref_b = cluster_b[2]

                    clusters_overlap = data_cols_a.intersection(data_cols_b)
                    if not clusters_overlap:
                        continue

                    start_a = min(data_cols_a)
                    end_a = max(data_cols_a)

                    start_b = min(data_cols_b)
                    end_b = max(data_cols_b)

                    amount_overlap = len(clusters_overlap)
                    cluster_overlap_percent = amount_overlap / min(
                        (end_a - start_a), (end_b - start_b)
                    )

                    if cluster_overlap_percent < cluster_overlap_requirement:
                        continue

                    end_start = max(start_a, start_b)
                    first_end = min(end_a, end_b)

                    matching = 0
                    checked = 0
                    for i in range(end_start, first_end + 1):
                        checked += 1

                        if consensus_a[i].intersection(consensus_b[i]):
                            matching += 1

                    matching_percent = matching / checked

                    if matching_percent <= (1 - 0.1):  # Matching percent
                        events.append(
                            {
                                "gene": gene,
                                "kind": "compare",
                                "kicked_range": format_cluster_range(cluster_b[1]),
                                "kicked_cov": cluster_b[1].coverage,
                                "kicked_ref": match_ref_b,
                                "kicker_range": format_cluster_range(cluster_a[1]),
                                "kicker_cov": cluster_a[1].coverage,
                                "kicker_ref": match_ref_a,
                                "match_pct": matching_percent,
                            }
                        )
                        cluster_consensi.pop(cluster_b[0])

                        kicked = True
                        break
    allowed = set()
    for i in cluster_consensi:
        cluster = final_clusters[i]
        for header, _, _, _ in cluster.seq_data:
            allowed.add(header)

    aa_out = []
    nt_out = []

    for header, seq in parse_fasta(path.join(aa_gene_input_path, gene)):
        if header.endswith("."):
            aa_out.append((header, seq))
            continue

        if header in allowed:
            aa_out.append((header, seq))

    for header, seq in parse_fasta(
        path.join(nt_gene_input_path, gene.replace(".aa.", ".nt."))
    ):
        if header.endswith("."):
            nt_out.append((header, seq))
            continue

        if header in allowed:
            nt_out.append((header, seq))

    write_fasta(path.join(aa_gene_output_path, gene), aa_out, compress=compress)
    write_fasta(
        path.join(nt_gene_output_path, gene.replace(".aa.", ".nt.")),
        nt_out,
        compress=compress,
    )

    return events, this_csv_data


def do_folder(args, folder: str, from_folder: str):
    """Run folder.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        folder (str): str value for folder.
        from_folder (str): Directory containing from.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    arguments = []

    if from_folder == "align":
        aa_gene_input_path = path.join(folder, "align")
        nt_gene_input_path = path.join(folder, "nt_aligned")
    else:
        if from_folder == "trimmed":
            gene_input_path = path.join(folder, from_folder)
        else:
            gene_input_path = path.join(folder, "outlier", from_folder)
        aa_gene_input_path = path.join(gene_input_path, "aa")
        nt_gene_input_path = path.join(gene_input_path, "nt")

    gene_output_path = path.join(folder, "outlier", "clusters")

    aa_gene_output_path = path.join(gene_output_path, "aa")
    nt_gene_output_path = path.join(gene_output_path, "nt")

    makedirs(aa_gene_output_path, exist_ok=True)
    makedirs(nt_gene_output_path, exist_ok=True)

    for gene in listdir(aa_gene_input_path):
        arguments.append(
            (
                gene,
                aa_gene_input_path,
                nt_gene_input_path,
                aa_gene_output_path,
                nt_gene_output_path,
                args.compress,
                args.verbose,
                args.cluster_overlap_requirement,
                args.cluster_max_distance,
            )
        )

    if args.processes > 1:
        with Pool(args.processes) as p:
            logs = p.starmap(do_gene, arguments)
    else:
        logs = []
        for arg in arguments:
            logs.append(do_gene(*arg))

    final_events = []
    final_cluster_csv = []
    for events, cluster_csv in logs:
        if events:
            final_events.extend(events)
        if cluster_csv:
            final_cluster_csv.extend(cluster_csv)
    report_text = render_cluster_analysis_report(final_events)

    log_output = path.join(gene_output_path, "Cluster_log_analysis.txt")
    with open(log_output, "w") as f:
        f.write(report_text + "\n")
    csv_output = path.join(gene_output_path, "cluster_consensus_clusters.csv")
    if final_cluster_csv:
        with open(csv_output, "w") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,nodes_in_cluster\n"
            )
            csv_fp.write("\n".join(final_cluster_csv))

    return True


def main(args, from_folder):
    """Run the cluster consensus entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        from_folder (Any): Directory containing from.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    global_time = TimeKeeper(KeeperMode.DIRECT)
    # print(f"Processing: {path.basename(args.INPUT)}")
    success = do_folder(args, args.INPUT, from_folder)
    printv(f"Done! Took {global_time.differential():.2f} seconds", args.verbose, 0)
    return success


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Outlier"
    raise Exception(
        msg,
    )
