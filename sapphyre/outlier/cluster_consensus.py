"""Paralog filter: eliminates clusters with poor coverage, reference match, or inter-cluster consensus."""

from collections import defaultdict
from csv import reader as csv_reader
from glob import glob
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path

from numpy import flatnonzero, frombuffer, uint8, uint32, zeros
from msgspec import Struct
from sapphyre_tools import find_index_pair

from ..utils.parsers import parse_fasta, write_fasta
from ..utils.cluster_consensus_report import render_cluster_analysis_report
from ..utils.core import log_step, logv, reset_lap
from ..utils.common import _write_filtered_gff, log_worker_errors, run_root


# cluster_consensus-only kick, independent of the paralog filters below:
#   * drop isoform rows whose coverage is far below the best sibling in their
#     base cluster. _ISOFORM_MIN_COVERAGE_RATIO is the "significantly worse"
#     knob: an isoform is kicked when cov < ratio * best-sibling cov.
# (Truncated tandem copies are no longer kicked here -- pseudogene_detect's
# truncated tag is dropped downstream in finalize._drop_truncated_isoforms.)
# Kick an isoform whose coverage is < 80% of its best sibling's.
_ISOFORM_MIN_COVERAGE_RATIO = 0.8


class ClusterObj(Struct):
    cluster_set: set
    start: int
    end: int
    coverage: float
    seq_data: list
    seq_data_coords: set
    cluster_index: str = ""
    isoform_type: str = ""


def format_cluster_range(cluster):
    """Return a compact range label for cluster logs."""
    return f"{cluster.start}-{cluster.end}"


def _overlap_percent(coords_a, coords_b):
    """Return the overlap fraction relative to the smaller coordinate set."""
    overlap = coords_a.intersection(coords_b)
    if not overlap:
        return 0
    return len(overlap) / min(len(coords_a), len(coords_b))


def within_highest_coverage(gene, events, clusters, overlap_perc, within=0.1):
    """Keep clusters whose coverage stays near the highest observed coverage.

    Isoforms of the same cluster (same base index) are never kicked.
    """
    highest = max(clusters, key=lambda x: x.coverage)
    req_coverage = highest.coverage - within
    highest_base_index = highest.cluster_index.split("_")[0]

    kept = []
    for cluster in clusters:
        # Never kick isoforms of the highest cluster
        if cluster.cluster_index.split("_")[0] == highest_base_index:
            kept.append(cluster)
            continue
        pct = _overlap_percent(highest.seq_data_coords, cluster.seq_data_coords)
        if pct >= overlap_perc and cluster.coverage < req_coverage:
            events.append({
                "gene": gene,
                "kind": "coverage",
                "range": format_cluster_range(cluster),
                "overlap": pct,
                "coverage": cluster.coverage,
                "highest": highest.coverage,
                "ratio": cluster.coverage / highest.coverage if highest.coverage else 0,
            })
            continue
        kept.append(cluster)
    return kept




# One bit per residue, indexed by byte value. A column's residue set becomes a
# single int, so "do these columns share a residue" is an AND instead of a set
# intersection, and a whole column vector ANDs at once.
_RESIDUE_BITS = zeros(256, dtype=uint32)
for _i, _res in enumerate("ACDEFGHIKLMNPQRSTVWXYZ*BJOU"):
    _RESIDUE_BITS[ord(_res)] = uint32(1) << _i
    _RESIDUE_BITS[ord(_res.lower())] = uint32(1) << _i


def _restore_group_bases(final_clusters, kept, clusters_in):
    """The filters judge rows one at a time, so a group's base row can fall while its
    alternative survives; a group with any surviving row keeps its base row. Adds the
    base back to final_clusters (if filter 1 removed it) and to kept; returns their indices."""
    surviving = {final_clusters[i].cluster_index.split("_")[0] for i in kept}
    present = {final_clusters[i].cluster_index for i in kept}
    restored = []
    for cluster in clusters_in:
        ci = cluster.cluster_index
        if "_" in ci or ci not in surviving or ci in present:
            continue
        idx = next((i for i, c in enumerate(final_clusters) if c is cluster), None)
        if idx is None:
            final_clusters.append(cluster)
            idx = len(final_clusters) - 1
        kept[idx] = None
        restored.append(ci)
    return restored


def _mask_columns(seq, start, end, out):
    """OR one sequence's residues into the per-column mask ``out``."""
    out[start:end] |= _RESIDUE_BITS[frombuffer(seq[start:end].encode(), dtype=uint8)]


def _shared_data_cols(consensus_a, consensus_b):
    """Return columns where both clusters have at least one residue."""
    return flatnonzero((consensus_a != 0) & (consensus_b != 0))


def _build_consensus(seq_data, columns):
    """Build a per-column residue mask from sequence data tuples.

    Each sequence touches every column at most once, so a plain in-place OR
    over the slice is safe -- no scatter-add is needed.
    """
    consensus = zeros(columns, dtype=uint32)
    for _, seq, start, end in seq_data:
        _mask_columns(seq, start, end, consensus)
    return consensus


def _consensus_ref_match(consensus, ref_consensus):
    """Return fraction of consensus columns that intersect with reference consensus."""
    total = int((consensus != 0).sum())
    if not total:
        return 0
    return int(((consensus & ref_consensus) != 0).sum()) / total


def _load_resolve_clusters(resolve_csv_path):
    """Load cluster assignments from genome_resolve's CSV output.

    Returns dict mapping gene filename to list of (node_set, coverage) tuples.
    """
    clusters = defaultdict(list)
    if not path.exists(resolve_csv_path):
        return clusters
    with open(resolve_csv_path) as fp:
        reader = csv_reader(fp)
        header = next(reader, None)  # header row
        iso_col = (
            header.index("isoform_type")
            if header and "isoform_type" in header else None
        )
        for row in reader:
            gene_file = row[0].split(".")[0]
            cluster_index = row[1]
            coverage = float(row[3])
            node_set = {n.strip() for n in row[5].split("; ") if n.strip()}
            isoform_type = (
                row[iso_col].strip()
                if iso_col is not None and len(row) > iso_col else ""
            )
            clusters[gene_file].append(
                (node_set, coverage, cluster_index, isoform_type)
            )
    return clusters


def _find_cluster_csv(orthoset_root):
    """Find the upstream cluster CSV: exonfill > resolve."""
    for sub, name in (
        ("exonfill", "exonfill_clusters.csv"),
        ("resolve", "resolve_clusters.csv"),
    ):
        candidate = path.join(orthoset_root, "outlier", sub, name)
        if path.exists(candidate):
            return candidate
    return None


def _write_surviving_clusters_csv(source_csv, output_csv, surviving_by_gene):
    """Re-emit source_csv with only rows whose (gene_key, cluster_index) survived."""
    with open(source_csv) as fp_in:
        lines = fp_in.readlines()
    if not lines:
        return
    with open(output_csv, "w") as fp_out:
        fp_out.write(lines[0])
        for line in lines[1:]:
            stripped = line.rstrip("\n")
            if not stripped:
                continue
            fields = stripped.split(",")
            if len(fields) < 2:
                continue
            gene_key = fields[0].split(".")[0]
            cluster_index = fields[1]
            if cluster_index in surviving_by_gene.get(gene_key, set()):
                fp_out.write(line if line.endswith("\n") else line + "\n")


@log_worker_errors
def do_gene(
    gene, aa_gene_input_path, nt_gene_input_path,
    aa_gene_output_path, nt_gene_output_path,
    compress, verbose, cluster_overlap_requirement,
    gene_clusters,
):
    """Run paralog filtering for a single gene using pre-computed clusters."""
    logv(f"Processing {gene}", level=2)
    events = []

    # Parse FASTA files once and reuse
    aa_parsed = list(parse_fasta(path.join(aa_gene_input_path, gene)))
    nt_gene_name = gene.replace(".aa.", ".nt.")

    # Build reference consensus from cached parse
    msa_columns = len(aa_parsed[0][1]) if aa_parsed else 0
    ref_consensus = zeros(msa_columns, dtype=uint32)
    sequences = {}  # header -> (seq, start, end)

    for header, seq in aa_parsed:
        start, end = find_index_pair(seq, "-")
        if header.endswith("."):
            _mask_columns(seq, start, end, ref_consensus)
        else:
            node_name = header.split("|")[3]
            sequences[node_name] = (header, seq, start, end)

    if not gene_clusters:
        # No clusters for this gene, pass everything through
        nt_out = list(parse_fasta(path.join(nt_gene_input_path, nt_gene_name)))
        write_fasta(path.join(aa_gene_output_path, gene), aa_parsed, compress=compress)
        write_fasta(path.join(nt_gene_output_path, nt_gene_name), nt_out, compress=compress)
        return events, set()

    # Build ClusterObj instances from resolve CSV data
    final_clusters = []
    for node_set, coverage, cluster_index, isoform_type in gene_clusters:
        cluster_seqs = []
        starts = []
        ends = []
        for node_name in node_set:
            seq_data = sequences.get(node_name)
            if seq_data is None:
                continue
            header, seq, start, end = seq_data
            cluster_seqs.append((header, seq, start, end))
            starts.append(start)
            ends.append(end)

        if not cluster_seqs:
            continue

        final_clusters.append(ClusterObj(
            node_set, min(starts), max(ends),
            coverage, cluster_seqs,
            set(range(min(starts), max(ends))),
            cluster_index,
            isoform_type,
        ))

    if not final_clusters:
        nt_out = list(parse_fasta(path.join(nt_gene_input_path, nt_gene_name)))
        write_fasta(path.join(aa_gene_output_path, gene), aa_parsed, compress=compress)
        write_fasta(path.join(nt_gene_output_path, nt_gene_name), nt_out, compress=compress)
        return events, set()

    clusters_in = list(final_clusters)

    # Filter 1: Coverage
    final_clusters = within_highest_coverage(
        gene, events, final_clusters, cluster_overlap_requirement
    )

    cluster_consensi = {i: None for i in range(len(final_clusters))}

    if len(final_clusters) >= 2:
        # Compute per-cluster consensus and reference match percent
        cluster_percents = []
        for x, cluster in enumerate(final_clusters):
            consensus = _build_consensus(cluster.seq_data, msa_columns)
            cluster_consensi[x] = consensus
            percent = _consensus_ref_match(consensus, ref_consensus)
            cluster_percents.append((x, cluster, percent))

        # Filter 2: Kick clusters with significantly lower reference match
        # Skip isoforms of the same cluster (same base index)
        max_cluster = max(cluster_percents, key=lambda x: x[2])
        max_percent = max_cluster[2]
        max_coords = max_cluster[1].seq_data_coords
        max_base_index = max_cluster[1].cluster_index.split("_")[0]

        for i, cluster, cluster_percent in cluster_percents:
            if cluster.cluster_index.split("_")[0] == max_base_index:
                continue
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

        # Filter 3: Pairwise consensus comparison
        # Compare only columns where both clusters have residue data.
        # When clusters disagree enough to warrant a kick, remove the
        # one with the worse reference match (ties broken by coverage).
        # Skip pairs that are isoforms of the same cluster.
        cluster_percents = [cp for cp in cluster_percents if cp[0] in cluster_consensi]

        if len(cluster_percents) > 1:
            kicked = True
            while kicked:
                kicked = False
                cluster_percents = [cp for cp in cluster_percents if cp[0] in cluster_consensi]
                for cluster_a, cluster_b in combinations(cluster_percents, 2):
                    # Isoforms of the same cluster should not be compared
                    if (cluster_a[1].cluster_index.split("_")[0]
                            == cluster_b[1].cluster_index.split("_")[0]):
                        continue

                    consensus_a = cluster_consensi[cluster_a[0]]
                    consensus_b = cluster_consensi[cluster_b[0]]
                    coords_a = cluster_a[1].seq_data_coords
                    coords_b = cluster_b[1].seq_data_coords

                    clusters_overlap = coords_a.intersection(coords_b)
                    if not clusters_overlap:
                        continue

                    overlap_pct = _overlap_percent(coords_a, coords_b)
                    if overlap_pct < cluster_overlap_requirement:
                        continue

                    # Only compare columns where both clusters have data
                    shared = _shared_data_cols(consensus_a, consensus_b)
                    if not shared.size:
                        continue

                    matching = int(
                        ((consensus_a & consensus_b) != 0).sum()
                    )

                    match_ratio = matching / shared.size
                    if match_ratio < 0.95:
                        # Kick the cluster with worse ref match; break
                        # ties with coverage (lower coverage loses)
                        if (cluster_a[2], cluster_a[1].coverage) < (cluster_b[2], cluster_b[1].coverage):
                            loser, winner = cluster_a, cluster_b
                        else:
                            loser, winner = cluster_b, cluster_a

                        events.append({
                            "gene": gene,
                            "kind": "compare",
                            "kicked_range": format_cluster_range(loser[1]),
                            "kicked_cov": loser[1].coverage,
                            "kicked_ref": loser[2],
                            "kicker_range": format_cluster_range(winner[1]),
                            "kicker_cov": winner[1].coverage,
                            "kicker_ref": winner[2],
                            "match_pct": match_ratio,
                        })
                        cluster_consensi.pop(loser[0])
                        kicked = True
                        break

    for ci in _restore_group_bases(final_clusters, cluster_consensi, clusters_in):
        logv(f"{gene}: keep base {ci} (a row of its group survived the filters)", level=2)

    # Significantly-worse isoform kick: within each base cluster, drop any
    # surviving isoform row (has an "_N" suffix) whose coverage is below
    # _ISOFORM_MIN_COVERAGE_RATIO * the best sibling's coverage. The base row
    # (no suffix) is never kicked here.
    _by_base = defaultdict(list)
    for i in cluster_consensi:
        _by_base[final_clusters[i].cluster_index.split("_")[0]].append(i)
    for _idxs in _by_base.values():
        if len(_idxs) < 2:
            continue
        _best_cov = max(final_clusters[i].coverage for i in _idxs)
        if _best_cov <= 0:
            continue
        for i in _idxs:
            _ci = final_clusters[i].cluster_index
            if "_" not in _ci:
                continue
            _cov = final_clusters[i].coverage
            if _cov < _best_cov * _ISOFORM_MIN_COVERAGE_RATIO:
                logv(
                    f"{gene}: kick worse isoform {_ci} "
                    f"(cov={_cov:.2f} < {_ISOFORM_MIN_COVERAGE_RATIO:.2f} * "
                    f"best {_best_cov:.2f})",
                    level=2,
                )
                cluster_consensi.pop(i)

    # Collect allowed headers from surviving clusters
    allowed = set()
    for i in cluster_consensi:
        for header, _, _, _ in final_clusters[i].seq_data:
            allowed.add(header)

    # Write filtered output using cached parses
    aa_out = [
        (h, s) for h, s in aa_parsed
        if h.endswith(".") or h in allowed
    ]
    nt_out = [
        (h, s) for h, s in parse_fasta(path.join(nt_gene_input_path, nt_gene_name))
        if h.endswith(".") or h in allowed
    ]

    write_fasta(path.join(aa_gene_output_path, gene), aa_out, compress=compress)
    write_fasta(path.join(nt_gene_output_path, nt_gene_name), nt_out, compress=compress)

    surviving_cluster_indices = {
        final_clusters[i].cluster_index for i in cluster_consensi
    }
    return events, surviving_cluster_indices


def _find_source_gff(folder):
    """Find the best upstream GFF: exonfill > resolve > blosum > flexcull > column_cull > base coords."""
    for search_dir, pattern in [
        (path.join(folder, "outlier", "exonfill"), "*_coords.gff"),
        (path.join(folder, "outlier", "resolve"), "*_coords.gff"),
        (path.join(folder, "outlier", "blosum"), "*_coords.gff"),
    ]:
        if path.isdir(search_dir):
            matches = glob(path.join(search_dir, pattern))
            if matches:
                return matches[0]

    coords_dir = path.join(folder, "coords")
    if path.isdir(coords_dir):
        for tag in ("flexcull", "column_cull"):
            found = glob(path.join(coords_dir, f"*_{tag}_coords.gff"))
            if found:
                return found[0]
        base = glob(path.join(coords_dir, "*_coords.gff"))
        if base:
            return base[0]

    return None


def do_folder(args, folder, from_folder):
    """Run cluster consensus filtering for all genes in a taxa folder."""
    orthoset_root = run_root(folder, args.orthoset)
    if from_folder in ("align", "trimmed"):
        aa_gene_input_path = path.join(orthoset_root, from_folder, "aa")
        nt_gene_input_path = path.join(orthoset_root, from_folder, "nt")
    else:
        gene_input_path = path.join(orthoset_root, "outlier", from_folder)
        aa_gene_input_path = path.join(gene_input_path, "aa")
        nt_gene_input_path = path.join(gene_input_path, "nt")

    gene_output_path = path.join(orthoset_root, "outlier", "clusters")
    aa_gene_output_path = path.join(gene_output_path, "aa")
    nt_gene_output_path = path.join(gene_output_path, "nt")

    makedirs(aa_gene_output_path, exist_ok=True)
    makedirs(nt_gene_output_path, exist_ok=True)

    # Load cluster assignments from the most up-to-date upstream CSV
    # (exonfill > resolve), matching consensus_merge's lookup.
    source_csv_path = _find_cluster_csv(orthoset_root)
    all_clusters = _load_resolve_clusters(source_csv_path) if source_csv_path else {}

    genes = listdir(aa_gene_input_path)

    arguments = [
        (
            gene, aa_gene_input_path, nt_gene_input_path,
            aa_gene_output_path, nt_gene_output_path,
            args.compress, args.verbose,
            args.cluster_overlap_requirement,
            all_clusters.get(gene.split(".")[0], []),
        )
        for gene in genes
    ]

    if args.processes > 1:
        with Pool(args.processes) as p:
            logs = p.starmap(do_gene, arguments)
    else:
        logs = [do_gene(*arg) for arg in arguments]

    final_events = []
    surviving_by_gene = {}
    for (events, surviving), arg in zip(logs, arguments):
        if events:
            final_events.extend(events)
        gene_key = arg[0].split(".")[0]
        surviving_by_gene[gene_key] = surviving

    report_text = render_cluster_analysis_report(final_events, recovered_genes=len(genes))
    with open(path.join(gene_output_path, "Cluster_log_analysis.txt"), "w") as f:
        f.write(report_text + "\n")

    # Emit a filtered cluster CSV so downstream (consensus_merge) doesn't see
    # rows whose nodes we just dropped from the FASTAs.
    if source_csv_path is not None:
        _write_surviving_clusters_csv(
            source_csv_path,
            path.join(gene_output_path, "cluster_clusters.csv"),
            surviving_by_gene,
        )

    # Write a filtered GFF containing only nodes that survived clustering.
    source_gff = _find_source_gff(orthoset_root)
    if source_gff is not None:
        surviving_nodes = set()
        for gene_file in listdir(aa_gene_output_path):
            if ".fa" in gene_file:
                for header, _ in parse_fasta(path.join(aa_gene_output_path, gene_file)):
                    if not header.endswith("."):
                        surviving_nodes.add(header.split("|")[3])
        _write_filtered_gff(source_gff, gene_output_path, surviving_nodes)

    return True


def main(args, from_folder):
    """Run the cluster consensus entry point."""
    reset_lap()
    success = do_folder(args, args.INPUT, from_folder)
    log_step("Done!", lap=True, level=0)
    return success


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre Outlier")
