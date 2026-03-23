from collections import defaultdict
from glob import glob
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path
from statistics import median

from msgspec import Struct
from sapphyre_tools import find_index_pair

from ..utils.directional_cluster import cluster_ids, quick_rec
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.cluster_consensus_report import render_cluster_analysis_report
from ..utils.core import printv


class ClusterObj(Struct):
    cluster_set: set
    start: int
    end: int
    coverage: float
    seq_data: list
    seq_data_coords: set


def format_cluster_range(cluster: ClusterObj) -> str:
    """Return a compact range label for cluster logs."""
    return f"{cluster.start}-{cluster.end}"


def _overlap_percent(coords_a, coords_b):
    """Return the overlap fraction between two coordinate sets relative to the smaller span."""
    overlap = coords_a.intersection(coords_b)
    if not overlap:
        return 0
    span_a = max(coords_a) - min(coords_a)
    span_b = max(coords_b) - min(coords_b)
    return len(overlap) / (min(span_a, span_b) + 1)


def within_highest_coverage(gene, events, clusters, overlap_perc, within=0.1):
    """Keep clusters whose coverage stays near the highest observed coverage."""
    highest_cluster = max(clusters, key=lambda x: x.coverage)
    highest_coverage = highest_cluster.coverage
    highest_coords = highest_cluster.seq_data_coords
    req_coverage = highest_coverage - within

    kept = []
    for cluster in clusters:
        percent = _overlap_percent(highest_coords, cluster.seq_data_coords)
        if percent >= overlap_perc and cluster.coverage < req_coverage:
            events.append({
                "gene": gene,
                "kind": "coverage",
                "range": format_cluster_range(cluster),
                "overlap": percent,
                "coverage": cluster.coverage,
                "highest": highest_coverage,
                "ratio": cluster.coverage / highest_coverage if highest_coverage else 0,
            })
            continue
        kept.append(cluster)

    return kept


def _build_consensus(seq_data):
    """Build a per-column consensus set from sequence data tuples."""
    consensus = defaultdict(set)
    for _, seq, start, end in seq_data:
        for i, let in enumerate(seq[start:end], start):
            if let != "-":
                consensus[i].add(let)
    return consensus


def _consensus_ref_match(consensus, ref_consensus):
    """Return fraction of consensus columns that intersect with reference consensus."""
    if not consensus:
        return 0
    matches = sum(1 for i, clets in consensus.items() if clets.intersection(ref_consensus[i]))
    return matches / len(consensus)


def do_gene(
    gene, aa_gene_input_path, nt_gene_input_path,
    aa_gene_output_path, nt_gene_output_path,
    compress, verbose, cluster_overlap_requirement, cluster_max_distance,
):
    """Run cluster consensus filtering for a single gene."""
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
        gene, ids, cluster_max_distance, max_gap_size,
        reference_data_cols, median(ref_lengths),
        output_csv=True, req_seq_coverage=0,
    )

    # Build ClusterObj instances with sequence data and coordinate spans
    final_clusters = []
    for cluster_set, cluster_range, cluster_coverage in clusters:
        cluster_seqs = []
        starts = []
        ends = []
        for header, seq in sequences:
            if header.split("|")[3] in cluster_set:
                start, end = find_index_pair(seq, "-")
                cluster_seqs.append((header, seq, start, end))
                starts.append(start)
                ends.append(end)

        final_clusters.append(ClusterObj(
            cluster_set, cluster_range[0], cluster_range[1],
            cluster_coverage, cluster_seqs,
            set(range(min(starts), max(ends))) if starts else set(),
        ))

    if not clusters:
        return events, this_csv_data

    final_clusters = within_highest_coverage(
        gene, events, final_clusters, cluster_overlap_requirement
    )

    cluster_consensi = {i: None for i in range(len(final_clusters))}

    if len(final_clusters) >= 2:
        # Compute per-cluster consensus and reference match percent
        cluster_percents = []
        for x, cluster in enumerate(final_clusters):
            consensus = _build_consensus(cluster.seq_data)
            cluster_consensi[x] = consensus
            percent = _consensus_ref_match(consensus, ref_consensus)
            cluster_percents.append((x, cluster, percent))

        # Kick clusters with significantly lower reference match
        max_cluster = max(cluster_percents, key=lambda x: x[2])
        max_percent = max_cluster[2]
        max_coords = max_cluster[1].seq_data_coords

        for i, cluster, cluster_percent in cluster_percents:
            overlap_pct = _overlap_percent(max_coords, cluster.seq_data_coords)
            if overlap_pct < cluster_overlap_requirement:
                continue
            if abs(cluster_percent - max_percent) > 0.1:
                events.append({
                    "gene": gene,
                    "kind": "ref_match",
                    "range": format_cluster_range(cluster),
                    "coverage": cluster.coverage,
                    "max_ref": max_percent,
                    "this_ref": cluster_percent,
                    "ref_drop": max_percent - cluster_percent,
                })
                cluster_consensi.pop(i)

        # Pairwise comparison: kick clusters with low inter-cluster consensus match
        cluster_percents = [cp for cp in cluster_percents if cp[0] in cluster_consensi]
        cluster_percents.sort(key=lambda x: (x[1].start, x[1].end), reverse=True)

        if len(cluster_percents) > 1:
            kicked = True
            while kicked:
                kicked = False
                cluster_percents = [cp for cp in cluster_percents if cp[0] in cluster_consensi]
                for cluster_a, cluster_b in combinations(cluster_percents, 2):
                    consensus_a = cluster_consensi[cluster_a[0]]
                    consensus_b = cluster_consensi[cluster_b[0]]
                    coords_a = cluster_a[1].seq_data_coords
                    coords_b = cluster_b[1].seq_data_coords

                    clusters_overlap = coords_a.intersection(coords_b)
                    if not clusters_overlap:
                        continue

                    overlap_pct = len(clusters_overlap) / min(
                        max(coords_a) - min(coords_a),
                        max(coords_b) - min(coords_b),
                    )
                    if overlap_pct < cluster_overlap_requirement:
                        continue

                    overlap_start = max(min(coords_a), min(coords_b))
                    overlap_end = min(max(coords_a), max(coords_b))

                    checked = overlap_end - overlap_start + 1
                    matching = sum(
                        1 for i in range(overlap_start, overlap_end + 1)
                        if consensus_a[i].intersection(consensus_b[i])
                    )

                    if matching / checked <= 0.9:
                        events.append({
                            "gene": gene,
                            "kind": "compare",
                            "kicked_range": format_cluster_range(cluster_b[1]),
                            "kicked_cov": cluster_b[1].coverage,
                            "kicked_ref": cluster_b[2],
                            "kicker_range": format_cluster_range(cluster_a[1]),
                            "kicker_cov": cluster_a[1].coverage,
                            "kicker_ref": cluster_a[2],
                            "match_pct": matching / checked,
                        })
                        cluster_consensi.pop(cluster_b[0])
                        kicked = True
                        break

    # Collect allowed headers from surviving clusters
    allowed = set()
    for i in cluster_consensi:
        for header, _, _, _ in final_clusters[i].seq_data:
            allowed.add(header)

    # Write filtered output
    aa_out = [
        (header, seq)
        for header, seq in parse_fasta(path.join(aa_gene_input_path, gene))
        if header.endswith(".") or header in allowed
    ]
    nt_out = [
        (header, seq)
        for header, seq in parse_fasta(path.join(nt_gene_input_path, gene.replace(".aa.", ".nt.")))
        if header.endswith(".") or header in allowed
    ]

    write_fasta(path.join(aa_gene_output_path, gene), aa_out, compress=compress)
    write_fasta(
        path.join(nt_gene_output_path, gene.replace(".aa.", ".nt.")),
        nt_out, compress=compress,
    )

    return events, this_csv_data


def _find_source_gff(folder):
    """Find the best upstream GFF: blosum filtered > column_cull > base coords."""
    blosum_dir = path.join(folder, "outlier", "blosum")
    coords_dir = path.join(folder, "coords")

    if path.isdir(blosum_dir):
        matches = glob(path.join(blosum_dir, "*_coords.gff"))
        if matches:
            return matches[0]

    if path.isdir(coords_dir):
        col_cull = glob(path.join(coords_dir, "*_column_cull_coords.gff"))
        if col_cull:
            return col_cull[0]
        base = glob(path.join(coords_dir, "*_coords.gff"))
        if base:
            return base[0]

    return None


def _extract_gff_name(attrs):
    """Extract the Name value from a GFF attributes string."""
    name_start = attrs.find("Name=")
    if name_start == -1:
        return None
    name_start += 5
    name_end = attrs.find(";", name_start)
    return attrs[name_start:name_end] if name_end != -1 else attrs[name_start:].strip()


def _write_filtered_gff(source_gff, output_dir, surviving_nodes):
    """Write a filtered copy of source_gff keeping only surviving nodes."""
    gff_out = path.join(output_dir, path.basename(source_gff))
    with open(source_gff) as fp_in, open(gff_out, "w") as fp_out:
        for line in fp_in:
            if line.startswith("#"):
                fp_out.write(line)
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            name = _extract_gff_name(fields[8])
            if name and name in surviving_nodes:
                fp_out.write(line)


def do_folder(args, folder: str, from_folder: str):
    """Run cluster consensus filtering for all genes in a taxa folder."""
    if from_folder == "align":
        aa_gene_input_path = path.join(folder, "align", "aa")
        nt_gene_input_path = path.join(folder, "align", "nt")
    elif from_folder == "trimmed":
        aa_gene_input_path = path.join(folder, "trimmed", "aa")
        nt_gene_input_path = path.join(folder, "trimmed", "nt")
    else:
        gene_input_path = path.join(folder, "outlier", from_folder)
        aa_gene_input_path = path.join(gene_input_path, "aa")
        nt_gene_input_path = path.join(gene_input_path, "nt")

    gene_output_path = path.join(folder, "outlier", "clusters")
    aa_gene_output_path = path.join(gene_output_path, "aa")
    nt_gene_output_path = path.join(gene_output_path, "nt")

    makedirs(aa_gene_output_path, exist_ok=True)
    makedirs(nt_gene_output_path, exist_ok=True)

    arguments = [
        (
            gene, aa_gene_input_path, nt_gene_input_path,
            aa_gene_output_path, nt_gene_output_path,
            args.compress, args.verbose,
            args.cluster_overlap_requirement, args.cluster_max_distance,
        )
        for gene in listdir(aa_gene_input_path)
    ]

    if args.processes > 1:
        with Pool(args.processes) as p:
            logs = p.starmap(do_gene, arguments)
    else:
        logs = [do_gene(*arg) for arg in arguments]

    final_events = []
    final_cluster_csv = []
    for events, cluster_csv in logs:
        if events:
            final_events.extend(events)
        if cluster_csv:
            final_cluster_csv.extend(cluster_csv)

    report_text = render_cluster_analysis_report(final_events)
    with open(path.join(gene_output_path, "Cluster_log_analysis.txt"), "w") as f:
        f.write(report_text + "\n")

    if final_cluster_csv:
        with open(path.join(gene_output_path, "cluster_consensus_clusters.csv"), "w") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,nodes_in_cluster\n"
            )
            csv_fp.write("\n".join(final_cluster_csv))

    # Write a filtered GFF containing only nodes that survived clustering.
    source_gff = _find_source_gff(folder)
    if source_gff is not None:
        surviving_nodes = set()
        for gene_file in listdir(aa_gene_output_path):
            if ".fa" in gene_file:
                for header, _ in parse_fasta(path.join(aa_gene_output_path, gene_file)):
                    if not header.endswith("."):
                        surviving_nodes.add(header.split("|")[3].replace("NODE_", ""))
        _write_filtered_gff(source_gff, gene_output_path, surviving_nodes)

    return True


def main(args, from_folder):
    """Run the cluster consensus entry point."""
    global_time = TimeKeeper(KeeperMode.DIRECT)
    success = do_folder(args, args.INPUT, from_folder)
    printv(f"Done! Took {global_time.differential():.2f} seconds", args.verbose, 0)
    return success


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre Outlier")
