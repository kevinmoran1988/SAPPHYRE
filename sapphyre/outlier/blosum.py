"""Outlier Check."""

from __future__ import annotations

import re
import traceback
from collections import defaultdict
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import mkdir, path, remove
from pathlib import Path
from statistics import median

from msgspec import Struct
from numpy import float16, isnan, nan, nanpercentile, nanmedian
from sapphyre_tools import (
    blosum62_candidate_to_reference,
    blosum62_distance,
    find_index_pair,
)
from wrap_rocks import RocksDB

from ..utils.common import hits_db_path, run_root, to_percent
from ..utils.directional_cluster import cluster_gene
from ..utils.split_calc import build_ref_columns, conserved_ref_columns
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import iter_queue, printv
from ..utils.parsers import parse_fasta, write_two_line_fasta


class Record(Struct):
    id: str
    raw: str
    start: int
    end: int
    sequence: str = None
    upper_bound: float16 = None
    iqr: float16 = None
    mean_distance: float16 = None
    grade: str = None

    def __str__(self) -> str:
        return self.sequence

    def get_result(self):
        """Return a CSV line of this record's outlier results."""
        return f"{self.id}, {self.mean_distance}, {self.upper_bound}, {self.grade}, {self.iqr}\n"


def nan_check(iterable) -> bool:
    """Return True if any element in iterable is not NaN."""
    return any(not isnan(element) for element in iterable)


def folder_check(taxa_path: Path, debug: bool) -> None:
    """Create aa, nt, and optionally logs subfolders."""
    Path(taxa_path, "aa").mkdir(parents=True, exist_ok=True)
    Path(taxa_path, "nt").mkdir(parents=True, exist_ok=True)
    if debug:
        Path(taxa_path, "logs").mkdir(parents=True, exist_ok=True)


def split_sequences(gene_path: str) -> tuple:
    """Split a fasta file into reference and candidate records.

    References end with '.', candidates follow after the first non-reference.
    Returns (references, candidates, ref_check) where ref_check is the set
    of unique reference variant prefixes.
    """
    references = []
    candidates = []
    end_of_references = False
    ref_check = set()
    try:
        for header, sequence in parse_fasta(gene_path):
            header = ">" + header
            start, end = find_index_pair(sequence, "-")
            if not end_of_references:
                if header[-1] == ".":
                    if header[-9] == ":":
                        ref_check.add(header[:-9])
                    references.append(Record(header, sequence, start, end))
                else:
                    end_of_references = True

            if end_of_references:
                candidates.append(Record(header, sequence, start, end))
    except ValueError as e:
        print(f"Error in {gene_path}, sequence {header}:\n{e}\n{traceback.format_exc()}")
        return references, candidates, ref_check
    except TypeError as e:
        print(f"Wrong IO type in {gene_path}:\n{e}\n{traceback.format_exc()}")
        return references, candidates, ref_check
    return references, candidates, ref_check


def find_index_groups(candidates: list) -> dict:
    """Group candidates by their (start, stop) index pair."""
    candidate_dict = defaultdict(list)
    for candidate in candidates:
        start, stop = find_index_pair(candidate.raw, "-")
        candidate.sequence = candidate.raw[start:stop]
        candidate_dict[(start, stop)].append(candidate)
    return candidate_dict


def candidate_pairwise_calls(candidate: Record, refs: list) -> list:
    """Compute BLOSUM62 distances between a candidate and each reference."""
    return [
        blosum62_candidate_to_reference(candidate.sequence, ref.sequence)
        for ref in refs
    ]


def has_minimum_data(seq, cand_rejected_indices, min_data, start_offset, gap="-"):
    """Return True if the sequence has enough non-gap data after column culling."""
    total = 0
    non_gap = 0
    for raw_i, character in enumerate(seq):
        if (raw_i + start_offset) in cand_rejected_indices:
            continue
        total += 1
        if character != gap:
            non_gap += 1
    if total == 0:
        return False
    return non_gap / total >= min_data


def is_same_variant(header1, header2) -> bool:
    """Return True if two headers belong to the same reference variant."""
    return header1[:-8] == header2[:-8]


def calc_ref_distance(ref1, ref2, start, stop) -> float:
    """Compute constrained BLOSUM distance between two references."""
    start = max(start, ref1.start, ref2.start)
    stop = min(stop, ref1.end, ref2.end)
    return blosum62_distance(ref1.raw[start:stop], ref2.raw[start:stop])


def compare_means(
    references, regulars, candidates_dict, threshold, refs_in_file,
    rejected_indices, index_group_min_bp, ref_gap_percent, ref_min_percent,
    top_refs, filename, debug,
) -> tuple:
    """Score each candidate against references using BLOSUM62 IQR thresholding.

    Returns (regulars, passing, failing).
    """
    dist_dir_path = None
    dist_log = None
    if debug > 1:
        dist_dir_path = Path("distance_logs", filename)
        dist_dir_path.mkdir(parents=True, exist_ok=True)

    passing = []
    failing = []
    for index_pair, candidates_at_index in candidates_dict.items():
        if dist_dir_path:
            dist_log_path = Path(dist_dir_path, f"{index_pair[0]}-{index_pair[1]}.csv")
            dist_log = open(dist_log_path, "w")

        # Constrain refs to this index range (avoids deepcopy)
        for ref in references:
            ref.sequence = ref.raw[index_pair[0]:index_pair[1]]

        # Check bp count after column cull
        first_candidate = str(candidates_at_index[0])
        bp_count = 0
        for raw_i, _ in enumerate(first_candidate):
            i = raw_i + index_pair[0]
            if i in rejected_indices:
                continue
            if first_candidate[raw_i] != "-":
                bp_count += 1
            if bp_count >= index_group_min_bp:
                break

        if bp_count < index_group_min_bp:
            for candidate in candidates_at_index:
                candidate.mean_distance = "No refs"
                candidate.upper_bound = "N/A"
                candidate.grade = "Fail"
                candidate.iqr = "min_candidate_bp"
                failing.append(candidate)
            continue

        # Filter refs by minimum data requirement
        ref_alignments = [
            ref for ref in references
            if has_minimum_data(ref.sequence, rejected_indices, ref_gap_percent, index_pair[0])
        ]
        if dist_log:
            dist_log.write(f"index, header, {','.join(ref.id for ref in ref_alignments)}\n")

        # Count unique ref variants remaining
        colon_pos = references[0].id.rfind(":")
        if colon_pos != -1 and len(references[0].id) - colon_pos == 9:
            found = len({ref.id[:ref.id.rfind(":")] for ref in references})
        else:
            found = len(references)

        refs_needed = max(2, refs_in_file * ref_min_percent)
        if found < refs_needed:
            has_ref_distances = False
        else:
            # Pairwise distance matrix.  blosum62_distance is symmetric,
            # so the previous code computed each pair twice -- once as
            # (i, j) and again as (j, i).  Build the matrix once for j > i
            # and read both directions from it.
            n_refs_local = len(ref_alignments)
            dist_matrix = [[None] * n_refs_local for _ in range(n_refs_local)]
            for i in range(n_refs_local):
                ref1 = ref_alignments[i]
                for j in range(i + 1, n_refs_local):
                    ref2 = ref_alignments[j]
                    if is_same_variant(ref1.id, ref2.id):
                        continue
                    d = calc_ref_distance(ref1, ref2, index_pair[0], index_pair[1])
                    dist_matrix[i][j] = d
                    dist_matrix[j][i] = d

            ref_distances = [0] * n_refs_local
            for i, ref1 in enumerate(ref_alignments):
                rd = [
                    dist_matrix[i][j]
                    for j, ref2 in enumerate(ref_alignments)
                    if j != i and not is_same_variant(ref1.id, ref2.id)
                ]
                ref_distances[i] = nanmedian(rd) if rd else nan
                if dist_log:
                    rd_copy = list(rd)
                    rd_copy.insert(i, "Self")
                    dist_log.write(f"{i}, {ref1.id}, {','.join(str(d) for d in rd_copy)}\n")
            has_ref_distances = nan_check(ref_distances)

        if dist_log:
            dist_log.close()

        if has_ref_distances:
            gene_label = ref_alignments[0].id.split("|")[0]
            try:
                Q1 = nanpercentile(ref_distances, 25, method="midpoint")
            except (IndexError, RuntimeError):
                Q1 = 0.0
                print(f"Q1 error caused by references in {gene_label}")
            try:
                Q3 = nanpercentile(ref_distances, 75, method="midpoint")
            except (IndexError, RuntimeError):
                Q3 = 0.0
                print(f"Q3 error caused by references in {gene_label}")

            IQR = max(Q3 - Q1, 0.02)
            upper_bound = Q3 + (threshold * IQR)
        else:
            upper_bound = "N/A"
            IQR = "N/A"

        for candidate in candidates_at_index:
            candidate.grade = "Ref Fail"
            candidate.iqr = IQR
            candidate.upper_bound = upper_bound

            if has_ref_distances:
                candidate_distances = candidate_pairwise_calls(candidate, ref_alignments)
                if not candidate_distances:
                    print("Cand")
                candidate.mean_distance = nanmedian(candidate_distances)
                if candidate.mean_distance <= upper_bound:
                    candidate.grade = "Pass"
                    passing.append(candidate)
                else:
                    failing.append(candidate)
            else:
                candidate.mean_distance = "No refs"
                failing.append(candidate)

    return regulars, passing, failing


def remove_excluded_sequences(lines: list, excluded: set) -> list:
    """Filter fasta lines, removing headers present in the excluded set."""
    output = []
    for i in range(0, len(lines), 2):
        if lines[i].strip() not in excluded:
            output.append(lines[i])
            output.append(lines[i + 1])
    return output


def original_order_sort(original: list, candidate_records: list) -> list:
    """Return candidate records sorted by their original header order."""
    candidates = {cand.id: cand for cand in candidate_records}
    return [candidates[h] for h in original if h in candidates]


def cull_reference_outliers(reference_records: list) -> list:
    """Remove reference sequences with unusually large mean distance.

    Returns (kept_records, filtered_records_with_means, total_mean).
    """
    distances_by_index = defaultdict(list)
    all_distances = []
    indices = {
        i: find_index_pair(ref.raw, "-")
        for i, ref in enumerate(reference_records)
    }

    for i, ref1 in enumerate(reference_records[:-1]):
        start1, stop1 = indices[i]
        for j, ref2 in enumerate(reference_records[i + 1:], i + 1):
            start2, stop2 = indices[j]
            start = max(start1, start2)
            stop = min(stop1, stop2)
            if start >= stop:
                distances_by_index[i].append(1)
                distances_by_index[j].append(1)
                continue
            dist = blosum62_distance(ref1.raw[start:stop], ref2.raw[start:stop])
            distances_by_index[i].append(dist)
            distances_by_index[j].append(dist)
            all_distances.append(dist)

    total_mean = sum(all_distances) / len(all_distances)
    allowable = max(total_mean * 2, 0.3)

    filtered = []
    for index, distances in distances_by_index.items():
        mean = sum(distances) / len(distances)
        if mean > allowable:
            distances_by_index[index] = None
            filtered.append((reference_records[index], mean))

    output = [
        reference_records[i]
        for i in range(len(reference_records))
        if distances_by_index[i] is not None
    ]
    return output, filtered, total_mean


def _parse_gff(gff_path):
    """Parse a GFF file into a {node_name: (parent, genomic_start)} dict."""
    node_to_gff_data = {}
    with open(gff_path) as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            parent = fields[0]
            start = int(fields[3])
            strand = fields[6]
            match = re.search(r"Name=([^;]+);", fields[8])
            if match:
                node_to_gff_data[match.group(1)] = parent, start, strand
    return node_to_gff_data


class Blosum:
    def __init__(
        self, nt_input, output, threshold, nt_output, debug, verbose,
        compress, true_cluster_threshold, col_cull_percent, index_group_min_bp,
        ref_gap_percent, ref_min_percent, is_genome, top_refs,
        passing_rescue_percent, node_to_gff_data=None,
    ):
        self.nt_input = nt_input
        self.output = output
        self.threshold = threshold
        self.nt_output_folder = nt_output
        self.debug = debug
        self.verbose = verbose
        self.compress = compress
        self.true_cluster_threshold = true_cluster_threshold
        self.col_cull_percent = col_cull_percent
        self.index_group_min_bp = index_group_min_bp
        self.ref_gap_percent = ref_gap_percent
        self.ref_min_percent = ref_min_percent
        self.is_genome = is_genome
        self.top_refs = top_refs
        self.passing_rescue_percent = passing_rescue_percent
        self.node_to_gff_data = node_to_gff_data or {}
        self.jobs_queue = None
        self.results_queue = None

    def process_threaded(self, _):
        """Pull genes from the jobs queue and process them."""
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            self.results_queue.put(self.main_process(queue_entry))

    def main_process(self, args_input):
        """Run BLOSUM outlier filtering for one gene file."""
        file_input = args_input
        filename = path.basename(file_input)
        printv(f"Doing: {filename}", self.verbose, 2)

        aa_output = path.join(self.output, "aa", filename.rstrip(".gz"))
        reference_records, candidate_records, ref_check = split_sequences(file_input)
        original_order = [candidate.id for candidate in candidate_records]
        candidates_dict = find_index_groups(candidate_records)

        # Calculate rejected column indices
        rejected_indices = set()
        ref_seqs = [ref.raw for ref in reference_records]
        n_refs = len(ref_seqs)
        for i in range(len(ref_seqs[0])):
            non_dash = sum(1 for ref in ref_seqs if ref[i] != "-")
            if non_dash / n_refs <= self.col_cull_percent:
                rejected_indices.add(i)

        refs_in_file = len(ref_check) if ref_check else len(ref_seqs)
        regulars = []
        for ref in reference_records:
            regulars.append(ref.id)
            regulars.append(ref.raw)

        raw_regulars, passing, failing = compare_means(
            reference_records, regulars, candidates_dict, self.threshold,
            refs_in_file, rejected_indices, self.index_group_min_bp,
            self.ref_gap_percent, self.ref_min_percent, self.top_refs,
            filename, self.debug,
        )

        logs = []
        cluster_out = None
        saved_fails = set()

        if self.is_genome:
            # Rescue: save failing candidates that fall in passing clusters
            passed = {candidate.id for candidate in passing}
            ref_only_seqs = [ref.raw for ref in reference_records]
            ref_lens = []
            for seq in ref_only_seqs:
                start, end = find_index_pair(seq, "-")
                ref_lens.append(sum(1 for let in seq[start:end] if let != "-"))
            median_ref_len = median(ref_lens)
            ref_coords = conserved_ref_columns(build_ref_columns(ref_only_seqs))

            # Split candidate ids once for reuse across multiple passes
            cand_id_parts = [candidate.id.split("|") for candidate in candidate_records]

            candidates = [
                (candidate.id, int(parts[4]), candidate.raw)
                for candidate, parts in zip(candidate_records, cand_id_parts)
            ]
            alignment_len = len(candidate_records[0].raw) if candidate_records else 0
            gene_name = filename.split(".")[0]
            cluster_results, kicks, cluster_csv_data = cluster_gene(
                gene_name, candidates, self.node_to_gff_data,
                ref_coords, median_ref_len, alignment_len,
                output_csv=True,
            ) if candidates else ([], set(), [])

            # Rescue: compute coverage from the union of PASSED members'
            # data columns. If that coverage alone exceeds the threshold,
            # the cluster is trustworthy and we rescue all kicked members.
            #
            # candidate_records carry full ``NODE_...`` ids in field [3],
            # which is the same form ClusterResult.node_set uses, so
            # equality lookups are direct.
            passing_node_ids = {
                parts[3]
                for c, parts in zip(candidate_records, cand_id_parts)
                if c.id in passed
            }
            cand_data_cols = {}
            for candidate, parts in zip(candidate_records, cand_id_parts):
                node = parts[3]
                cols = set()
                for i, let in enumerate(
                    candidate.raw[candidate.start:candidate.end], candidate.start
                ):
                    if let != "-":
                        cols.add(i)
                cand_data_cols[node] = cols

            rescue_clusters = []
            for cr in cluster_results:
                node_set = cr.node_set
                passed_in_cluster = node_set & passing_node_ids
                if not passed_in_cluster:
                    continue
                passed_cols = set()
                for node in passed_in_cluster:
                    passed_cols.update(cand_data_cols.get(node, set()))
                passed_coverage = len(passed_cols.intersection(ref_coords)) / median_ref_len
                if passed_coverage > self.passing_rescue_percent:
                    rescue_clusters.append(node_set)

            if rescue_clusters:
                rescue_nodes = set.union(*rescue_clusters) - kicks
                for i, candidate in enumerate(failing):
                    cand_node = candidate.id.split("|")[3]
                    if cand_node not in rescue_nodes:
                        continue
                    candidate.grade = "Saved By Cluster / " + candidate.grade
                    passing.append(candidate)
                    saved_fails.add(i)

            # Build the set of all nodes that belong to qualifying clusters.
            # Candidates in non-qualifying clusters are removed even if
            # they originally passed BLOSUM -- if the cluster doesn't meet
            # the rescue coverage threshold, its members aren't trustworthy.
            all_cluster_nodes = set()
            for cr in cluster_results:
                all_cluster_nodes.update(cr.node_set)

            if rescue_clusters:
                valid_nodes = (set.union(*rescue_clusters) - kicks)
            else:
                valid_nodes = set()

            passing = [
                c for c in passing
                if c.id.endswith(".")
                or (_node := c.id.split("|")[3]) not in all_cluster_nodes
                or _node in valid_nodes
            ]

        passing = original_order_sort(original_order, passing)
        for candidate in passing:
            raw_regulars.extend([candidate.id, candidate.raw])

        if self.debug:
            logs = [candidate.get_result() for candidate in failing]

        if saved_fails:
            failing = [c for i, c in enumerate(failing) if i not in saved_fails]

        # Filter cluster CSV to only include surviving nodes
        if self.is_genome and cluster_csv_data:
            surviving_nodes = {
                c.id.split("|")[3]                for c in passing
                if not c.id.endswith(".")
            }
            filtered_csv = []
            for csv_line in cluster_csv_data:
                fields = csv_line.split(",", 7)
                raw_nodes = [n.strip() for n in fields[6].split("; ") if n.strip()]
                surviving = [n for n in raw_nodes if n in surviving_nodes]
                if not surviving:
                    continue
                fields[2] = str(len(surviving))
                fields[6] = "; ".join(surviving)
                filtered_csv.append(",".join(fields))
            cluster_out = filtered_csv

        passing_ids = {c.id for c in passing}
        to_be_excluded = {
            c.id for c in candidate_records
            if c.id not in passing_ids
        }

        if passing:
            write_two_line_fasta(aa_output, raw_regulars, self.compress)

            nt_file = filename.replace(".aa.", ".nt.")
            nt_input_path = path.join(self.nt_input, nt_file)
            if not path.exists(self.nt_output_folder):
                mkdir(self.nt_output_folder)
            nt_output_path = path.join(self.nt_output_folder, nt_file.rstrip(".gz"))

            lines = []
            try:
                for header, sequence in parse_fasta(nt_input_path):
                    lines.append(">" + header)
                    lines.append(sequence)
            except (ValueError, OSError):
                print(f"[blosum] Failed to parse NT fasta '{nt_input_path}' for gene '{filename}': {traceback.format_exc()}")
                return logs, cluster_out

            non_empty_lines = remove_excluded_sequences(lines, to_be_excluded)
            write_two_line_fasta(nt_output_path, non_empty_lines, self.compress)

        return logs, cluster_out




def _find_source_gff(coords_dir):
    """Find the best upstream GFF in the coords directory.

    Prefers column_cull variant over the base coords GFF.
    """
    if not coords_dir.exists():
        return None
    gff_candidates = sorted(coords_dir.glob("*_coords.gff"))
    for gff in gff_candidates:
        if "column_cull" in gff.name:
            return gff
    return gff_candidates[0] if gff_candidates else None


def _extract_gff_name(attrs):
    """Extract the Name value from a GFF attributes string."""
    name_start = attrs.find("Name=")
    if name_start == -1:
        return None
    name_start += 5
    name_end = attrs.find(";", name_start)
    return attrs[name_start:name_end] if name_end != -1 else attrs[name_start:].strip()


def _write_filtered_gff(source_gff, output_path, surviving_nodes):
    """Write a filtered copy of source_gff keeping only surviving nodes."""
    gff_out = Path(output_path, source_gff.name)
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


def do_folder(folder, args, is_genome, gene_source):
    """Run BLOSUM outlier filtering for all genes in a taxa folder."""
    ALLOWED_EXTENSIONS = {".fa", ".fas", ".fasta", ".gz", ".fq", ".fastq"}
    orthoset_root = Path(run_root(str(folder), args.orthoset))
    reference_kick_path = Path(orthoset_root, "reference_kicks.log")
    if path.exists(reference_kick_path):
        remove(reference_kick_path)

    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    # Build a priority list of (aa, nt) folder pairs to try.
    search_paths = [
        (Path(orthoset_root, "outlier", gene_source, "aa"), Path(orthoset_root, "outlier", gene_source, "nt")),
    ]
    if gene_source == "trimmed":
        search_paths.append((Path(orthoset_root, "trimmed", "aa"), Path(orthoset_root, "trimmed", "nt")))
    search_paths.append((Path(orthoset_root, "align", "aa"), Path(orthoset_root, "align", "nt")))

    aa_input = None
    nt_input = None
    for aa_candidate, nt_candidate in search_paths:
        if aa_candidate.exists():
            aa_input = aa_candidate
            nt_input = nt_candidate
            break

    rocks_db_path = Path(hits_db_path(str(folder), args.orthoset))
    if not rocks_db_path.exists():
        raise FileNotFoundError(f"cannot find hits database for {folder}/{args.orthoset}")
    rocksdb_db = RocksDB(str(rocks_db_path), read_only=True)
    top_refs = set(rocksdb_db.get("getall:valid_refs").split(",")[:1])
    del rocksdb_db

    if aa_input is None:
        printv(f"WARNING: Can't find aa folder for taxa {folder}. Aborting", args.verbose, 0)
        return True

    file_inputs = [
        gene for gene in aa_input.iterdir()
        if ".aa" in gene.suffixes and gene.suffix in ALLOWED_EXTENSIONS
    ]
    output_path = Path(orthoset_root, "outlier", "blosum")
    nt_output_path = path.join(output_path, "nt")
    folder_check(output_path, args.debug)

    upper_threshold = to_percent(args.threshold, "upper bound iqr threshold")
    col_cull_percent = to_percent(args.col_cull_percent, "column cull percent")
    ref_gap_percent = to_percent(args.ref_gap_percent, "ref gap percent")
    ref_min_percent = to_percent(args.ref_min_percent, "ref min percent")

    # Parse GFF for directional clustering (genome mode only)
    node_to_gff_data = {}
    if is_genome:
        source_gff = _find_source_gff(Path(orthoset_root, "coords"))
        if source_gff is not None:
            node_to_gff_data = _parse_gff(str(source_gff))

    blosum = Blosum(
        nt_input, output_path, upper_threshold, nt_output_path,
        args.debug, args.verbose, args.compress, args.true_cluster_threshold,
        col_cull_percent, args.index_group_min_bp, ref_gap_percent,
        ref_min_percent, is_genome, top_refs, args.rescue_passing_cluster,
        node_to_gff_data,
    )

    file_inputs.sort(key=lambda x: x.stat().st_size, reverse=True)
    if args.processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()
        blosum.jobs_queue = jobs_queue
        blosum.results_queue = results_queue
        for gene in file_inputs:
            jobs_queue.put(gene)
        for _ in range(args.processes):
            jobs_queue.put(None)
        with Pool(args.processes) as pool:
            pool.starmap(blosum.process_threaded, [(i,) for i in range(args.processes)])
        process_data = iter_queue(results_queue)
    else:
        process_data = [blosum.main_process(gene) for gene in file_inputs]

    if args.debug:
        log_folder_path = path.join(output_path, "logs")
        global_csv_path = path.join(log_folder_path, "outliers_global.csv")
        with open(global_csv_path, "w", encoding="UTF-8") as global_csv:
            global_csv.write("Header,Candidate_Median,Upper_Bound, Grade, IQR\n")
            cluster_data = []
            for log_data, cluster_line in process_data:
                cluster_data.append(cluster_line)
                for line in log_data:
                    if line.split(",")[-2] != "Pass":
                        if line[-1] != "\n":
                            line = f"{line}\n"
                        global_csv.write(line)
    else:
        cluster_data = []
        for log_data, cluster_line in process_data:
            cluster_data.append(cluster_line)

    cluster_data = [x for x in cluster_data if x]
    if cluster_data:
        csv_lines = []
        for gene_csv_lines in cluster_data:
            csv_lines.extend(gene_csv_lines)
        if csv_lines:
            with open(path.join(orthoset_root, "blosum_clusters.csv"), "w") as f:
                f.write(
                    "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
                    "ambiguous_positions,ambiguous_fraction,nodes_in_cluster,pseudogenic\n"
                )
                f.write("\n".join(csv_lines))

    # Write a filtered GFF containing only nodes that survived blosum.
    # Downstream steps (genome_resolve) use the GFF for wall computation,
    # so kicked sequences must be removed to avoid phantom walls.
    source_gff = _find_source_gff(Path(orthoset_root, "coords"))
    if source_gff is not None:
        aa_output_dir = Path(output_path, "aa")
        surviving_nodes = set()
        if aa_output_dir.exists():
            for gene_file in aa_output_dir.iterdir():
                if gene_file.suffix in ALLOWED_EXTENSIONS or ".fa" in gene_file.name:
                    try:
                        for header, _ in parse_fasta(str(gene_file)):
                            if not header.endswith("."):
                                surviving_nodes.add(header.split("|")[3])
                    except (ValueError, OSError):
                        print(f"[blosum] Failed to parse fasta '{gene_file}': {traceback.format_exc()}")
        _write_filtered_gff(source_gff, output_path, surviving_nodes)

    printv(f"Done! Took {time_keeper.differential():.2f} seconds", args.verbose)
    return True


def main(args, is_genome=False, gene_source="trimmed"):
    """Run the blosum entry point."""
    if isinstance(args.INPUT, list):
        return all(
            do_folder(Path(folder), args, is_genome, gene_source)
            for folder in args.INPUT
        )
    if isinstance(args.INPUT, str):
        return do_folder(Path(args.INPUT), args, is_genome, gene_source)
    return False


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre OutlierCheck")
