"""Merges all sequences per taxa into single sequence in each gene."""

from __future__ import annotations

from collections import Counter, defaultdict
from csv import reader as csv_reader
from itertools import combinations
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import makedirs, path, listdir
from shutil import copyfile, rmtree

from msgspec import Struct
from sapphyre_tools import find_index_pair, get_overlap
from .utils.common import is_genome_by_flag, log_worker_errors, run_root, expand_input_taxa
from .utils.checkpoint import ensure_available, seal

from .utils.core import iter_queue, log_step, logerr, logv, reset_elapsed
from .utils.parsers import make_nt_name, parse_fasta, write_fasta

IUPAC_COMBINATIONS = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "AG": "R", "CT": "Y", "CG": "S", "AT": "W", "GT": "K", "AC": "M",
    "CGT": "B", "AGT": "D", "ACT": "H", "ACG": "V", "ACGT": "N",
}
NT_FILTER_ORDER = ('A','C','G','T','R','Y','K','M','S','W','B','D','H','V','N')
NT_ALLOWED = frozenset((*NT_FILTER_ORDER, "-"))


def get_IUPAC(combination_set):
    """Return the IUPAC ambiguity code for a set of nucleotides."""
    return IUPAC_COMBINATIONS.get(
        "".join(sorted(c for c in combination_set if c != "-")), "N"
    )


def build_weighted_columns(nodes, start=0, end=None):
    """Aggregate weighted per-column character counts over active node spans."""
    if not nodes:
        return [], []

    if end is None:
        end = len(nodes[0].sequence)

    span = end - start
    counts_by_col = [{} for _ in range(span)]
    totals = [0] * span

    for node in nodes:
        node_start = max(start, node.start)
        node_end = min(end, node.end)
        if node_start >= node_end:
            continue

        sequence = node.sequence
        count = node.count
        offset = node_start - start
        for i in range(node_start, node_end):
            nt = sequence[i]
            column_counts = counts_by_col[offset]
            column_counts[nt] = column_counts.get(nt, 0) + count
            totals[offset] += count
            offset += 1

    return counts_by_col, totals




def expand_region(original, expansion):
    """Return the union of two (start, end) spans."""
    return min(original[0], expansion[0]), max(original[1], expansion[1])


def disperse_into_overlap_groups(taxa_pair, min_overlap=3):
    """Split sorted nodes into groups that share MSA overlap."""
    result = []
    current_group = []
    current_region = None

    for sequence in taxa_pair:
        if (
            current_region is None
            or get_overlap(
                sequence.start, sequence.end,
                current_region[0], current_region[1], min_overlap,
            ) is None
        ):
            if current_group:
                result.append(current_group)
            current_region = (sequence.start, sequence.end)
            current_group = [sequence]
        else:
            current_group.append(sequence)
            current_region = expand_region(current_region, (sequence.start, sequence.end))

    if current_group:
        result.append(current_group)
    return result


class Node(Struct):
    header: str
    node: str
    sequence: str
    count: int
    start: int
    end: int


def get_header_parts(nodes):
    """Return (node_part, ref_part, taxa) from a list of nodes."""
    node_part = "&&".join(node.node for node in nodes)
    ref_part = Counter(node.header.split("|")[1] for node in nodes).most_common(1)[0][0]
    return node_part, ref_part, nodes[0].header.split("|")[2]


def get_node_gff_info(node, node_to_gff_data):
    """Return (parent, start, end, strand) for a node, with fallbacks."""
    normalized = node.strip()
    lookup_keys = [normalized]
    if "&&" in normalized:
        lookup_keys.extend(part.strip() for part in normalized.split("&&") if part.strip())

    seen = set()
    for key in lookup_keys:
        if key in seen:
            continue
        seen.add(key)
        gff_data = node_to_gff_data.get(key)
        if gff_data is None and "_" in key:
            gff_data = node_to_gff_data.get(key.split("_", 1)[0])
        if gff_data is None:
            continue
        parent = gff_data[0]
        start = int(gff_data[1])
        end = int(gff_data[2]) if len(gff_data) >= 3 else None
        strand = gff_data[3] if len(gff_data) >= 4 else None
        return parent, start, end, strand

    return None, None, None, None


def get_group_gff_coords_and_strand(nodes, node_to_gff_data):
    """Compute merged genomic coordinate span and strand from grouped nodes."""
    starts = []
    ends = []
    strands = Counter()

    for node in nodes:
        _, start, end, strand = get_node_gff_info(node.node, node_to_gff_data)
        if start is None:
            continue
        starts.append(start)
        if end is not None:
            ends.append(end)
        if strand in {"+", "-"}:
            strands[strand] += 1

    if not starts:
        return "0-0", "+"

    gff_start = min(starts)
    gff_end = max(ends) if ends else max(starts)
    gff_strand = "+" if strands["+"] >= strands["-"] else "-"
    return f"{gff_start}-{gff_end}", gff_strand


def do_consensus(nodes, threshold):
    """Build AA consensus sequence from overlapping nodes."""
    if not nodes:
        return ""

    length = len(nodes[0].sequence)
    consensus = []
    counts_by_col, totals = build_weighted_columns(nodes, 0, length)

    for counts, total in zip(counts_by_col, totals):
        if total == 0:
            consensus.append("-")
            continue

        if counts.get("-", 0) / total > 0.5:
            consensus.append("-")
            continue

        filtered = {nt: c for nt, c in counts.items() if nt != "-"}
        if not filtered:
            consensus.append("-")
            continue

        max_nt, max_count = max(filtered.items(), key=lambda item: item[1])

        if max_count / total > threshold:
            consensus.append(max_nt)
        elif len(filtered) == 1:
            consensus.append(next(iter(filtered)))
        else:
            consensus.append("X")

    return "".join(consensus)


def detect_ambig_with_gaps(nodes, gap_percentage=0.25):
    """Identify contiguous ambiguous regions where gap-heavy columns cluster."""
    if not nodes:
        return []

    length = len(nodes[0].sequence)
    indices = []
    prev_target = False
    counts_by_col, totals = build_weighted_columns(nodes, 0, length)

    for i, (counts, total) in enumerate(zip(counts_by_col, totals)):
        if total == 0:
            continue

        if prev_target and "-" in counts and len(counts) == 1:
            indices.append((i, False))
            prev_target = True
            continue

        prev_target = False

        if "-" in counts and len(counts) > 1:
            if counts["-"] / total >= gap_percentage:
                indices.append((i, True))
                prev_target = True

    if not indices:
        return []

    flag_start = flag_end = None
    flag_regions = []
    start = end = None
    regions = []

    for index, flag in indices:
        if flag:
            if flag_start is None:
                flag_start = flag_end = index
            elif flag_end + 1 == index:
                flag_end = index
            else:
                flag_regions.append((flag_start, flag_end))
                flag_start = flag_end = index
        elif flag_end is not None:
            flag_regions.append((flag_start, flag_end))
            flag_start = flag_end = None

        if start is None:
            start = end = index
        elif end + 1 == index:
            end = index
        else:
            regions.append(((start, end), flag_regions))
            start = end = None
            flag_regions = []

    if start is not None:
        if flag_start is not None:
            flag_regions.append((flag_start, flag_end))
        regions.append(((start, end), flag_regions))

    return regions


def _build_merge_header(raw_gene, merge_nodes, is_genome, is_gfm, cluster_index, node_to_gff_data, threshold_group=None):
    """Build the merged FASTA header for AA or NT output."""
    new_node, new_ref, old_taxa = get_header_parts(merge_nodes)
    if is_genome:
        coords, strand = get_group_gff_coords_and_strand(merge_nodes, node_to_gff_data)
        cluster_suffix = f"|clus_{cluster_index}" if (is_gfm or is_genome) and cluster_index is not None else ""
        return new_node, f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}|{coords}|{strand}{cluster_suffix}"
    total = sum(node.count for node in (threshold_group or merge_nodes))
    return new_node, f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}|{total}"


class ConsensusMerge:
    def __init__(
        self, aa_gene_input, nt_gene_input, aa_gene_output, nt_gene_output,
        is_genome, is_gfm, compress, debug, threshold, req_seq_coverage,
        node_to_gff_data, resolve_clusters,
    ):
        self.aa_gene_input = aa_gene_input
        self.nt_gene_input = nt_gene_input
        self.aa_gene_output = aa_gene_output
        self.nt_gene_output = nt_gene_output
        self.compress = compress
        self.debug = debug
        self.threshold = threshold
        self.is_gfm = is_gfm
        self.is_genome = is_genome
        self.req_seq_coverage = req_seq_coverage
        self.node_to_gff_data = node_to_gff_data
        self.resolve_clusters = resolve_clusters
        self.jobs_queue = None
        self.results_queue = None

    @log_worker_errors
    def do_threaded(self, index):
        """Worker loop: pull jobs from queue until sentinel."""
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            self.results_queue.put(self.do_gene(*queue_entry))
        return index

    def do_gene(self, aa_gene, nt_gene, consecutive_nodes):
        """Process a single gene: cluster, consensus-merge, and output."""
        raw_gene = aa_gene.split(".")[0]

        aa_gene_path = path.join(self.aa_gene_input, aa_gene)
        nt_gene_path = path.join(self.nt_gene_input, nt_gene)

        aa_out = []
        aa_candidates = []
        try:
            for header, seq in parse_fasta(aa_gene_path):
                if header.endswith("."):
                    aa_out.append((header, seq))
                else:
                    fields = header.split("|")
                    if len(fields) < 6:
                        print(f"Warning: Malformed header in {raw_gene}: {header}. Skipping sequence.")
                        continue
                    try:
                        count = int(fields[5])
                    except (ValueError, IndexError):
                        print(f"Warning: Bad header format in {raw_gene}, sequence {header}. Defaulting count to 1.")
                        count = 1
                    aa_candidates.append(
                        Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                    )
        except (ValueError, OSError) as e:
            logerr(f"Error parsing AA FASTA for {raw_gene} ({aa_gene_path})")
            return raw_gene, [], [], [], set(), []

        nt_out = []
        candidates = []
        move_log = []
        cluster_coords = []
        merged_aa_nodes = set()
        module_positions = []
        try:
            for header, seq in parse_fasta(nt_gene_path):
                if header.endswith("."):
                    nt_out.append((header, seq))
                else:
                    fields = header.split("|")
                    if len(fields) < 6:
                        print(f"Warning: Malformed header in {raw_gene}: {header}. Skipping sequence.")
                        continue
                    try:
                        count = int(fields[5])
                    except (ValueError, IndexError):
                        print(f"Warning: Bad header format in {raw_gene}, sequence {header}. Defaulting count to 1.")
                        count = 1
                    candidates.append(
                        Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                    )
        except (ValueError, OSError) as e:
            logerr(f"Error parsing NT FASTA for {raw_gene} ({nt_gene_path})")
            return raw_gene, [], [], [], set(), []

        this_cluster_csv = []
        module_node_ids = set()
        use_cluster_iter = self.is_gfm or self.is_genome
        if not use_cluster_iter:
            final_clusters = [(None, None)]
        else:
            resolve_entries = self.resolve_clusters.get(aa_gene, [])
            if not resolve_entries:
                alt_key = aa_gene + ".gz" if not aa_gene.endswith(".gz") else aa_gene.removesuffix(".gz")
                resolve_entries = self.resolve_clusters.get(alt_key, [])

            final_clusters = []
            for cluster_index, coverage, node_set, pseudo_tag, raw_line in resolve_entries:
                if coverage < self.req_seq_coverage:
                    continue

                cluster_nodes = {f"{n}" for n in node_set}
                if cluster_nodes:
                    final_clusters.append((cluster_nodes, cluster_index))

            for _cluster_index, _coverage, _node_set, _pseudo_tag, raw_line in resolve_entries:
                this_cluster_csv.append(raw_line)

            iso_sets_by_base = defaultdict(dict)
            for c_nodes, c_index in final_clusters:
                iso_sets_by_base[str(c_index).split("_", 1)[0]][c_index] = c_nodes
            for isos in iso_sets_by_base.values():
                if len(isos) < 2:
                    continue
                shared = set.intersection(*(set(s) for s in isos.values()))
                module_node_ids |= set().union(*isos.values()) - shared

            if not final_clusters:
                return raw_gene, [], cluster_coords, this_cluster_csv, set(), []

        for cluster_set, cluster_index in final_clusters:
            aa_subset = [n for n in aa_candidates if cluster_set is None or n.node in cluster_set]
            if not aa_subset:
                continue
            aa_subset.sort(key=lambda x: x.start)

            if use_cluster_iter:
                aa_overlap_groups = [aa_subset]
            else:
                aa_overlap_groups = disperse_into_overlap_groups(
                    aa_subset, 0 if self.is_genome else 3
                )

            final_aa_overlap_groups = [(group, "") for group in aa_overlap_groups]
            move_record = defaultdict(list)

            for group in aa_overlap_groups:
                gap_regions = detect_ambig_with_gaps(group)
                for gap_region, kmers in gap_regions:
                    for ki in range(len(kmers) - 1, 0, -1):
                        kmer_right_start, kmer_right_end = kmers[ki]
                        kmer_left_start, kmer_left_end = kmers[ki - 1]

                        if (kmer_left_end - kmer_left_start) != (kmer_right_end - kmer_right_start):
                            continue

                        left_consensus = set()
                        check_again = []
                        for ni, node in enumerate(group):
                            if get_overlap(node.start, node.end, gap_region[0], gap_region[1], 0) is not None:
                                kmer = "".join(
                                    c for c in node.sequence[kmer_left_start:kmer_left_end + 1] if c != "-"
                                )
                                if kmer:
                                    left_consensus.add(kmer)
                                else:
                                    check_again.append(ni)

                        for ni in check_again:
                            node = group[ni]
                            right_kmer = node.sequence[kmer_right_start:kmer_right_end + 1].replace("-", "")
                            if right_kmer in left_consensus:
                                this_seq = list(node.sequence)
                                for x, j in zip(
                                    range(kmer_right_start, kmer_right_end + 1),
                                    range(kmer_left_start, kmer_left_end + 1),
                                ):
                                    this_seq[j] = this_seq[x]
                                    this_seq[x] = "-"
                                    move_record[node.header].append((j, x))
                                node.sequence = "".join(this_seq)
                                node.start, node.end = find_index_pair(node.sequence, "-")

            # Apply moves to NT candidates
            candidates_subset = [n for n in candidates if cluster_set is None or n.node in cluster_set]
            for node in candidates_subset:
                moves = move_record[node.header]
                if moves:
                    triplets = [node.sequence[i:i + 3] for i in range(0, len(node.sequence), 3)]
                    for j, x in moves:
                        triplets[j] = triplets[x]
                        triplets[x] = "---"
                    if self.debug:
                        move_log.append((node.header + "_Before", node.sequence))
                        move_log.append((node.header + "_After", "".join(triplets)))
                    node.sequence = "".join(triplets)
                    node.start, node.end = find_index_pair(node.sequence, "-")

            candidates_subset.sort(key=lambda x: x.start)

            if use_cluster_iter:
                nt_overlap_groups = [candidates_subset]
            else:
                nt_overlap_groups = disperse_into_overlap_groups(
                    candidates_subset, 0 if self.is_genome else 9
                )

            final_nt_overlap_groups = [(group, "") for group in nt_overlap_groups]

            # AA consensus merge
            AMBIG_PERC = 0.15
            ambig_fails = set()
            for group, tag in final_aa_overlap_groups:
                merge_nodes = list(group)
                if not use_cluster_iter:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_header = _build_merge_header(
                    raw_gene, merge_nodes, self.is_genome, self.is_gfm,
                    cluster_index, self.node_to_gff_data, group,
                )

                cand_seq = do_consensus(group, self.threshold)
                non_gap = len(cand_seq) - cand_seq.count("-")
                ambig_percent = cand_seq.count("X") / non_gap if non_gap else 0

                if ambig_percent > AMBIG_PERC:
                    if self.debug == 1:
                        print(f"Gene {raw_gene}: {new_node} failed with {ambig_percent:.2%} ambig percent")
                    ambig_fails.add(new_node)
                    for n in group:
                        aa_out.append((n.header.rsplit("|", 2)[0], n.sequence))
                    continue

                aa_out.append((new_header, cand_seq))
                for node in group:
                    if node.node in module_node_ids:
                        r_start = node.start - cand_seq[:node.start].count("-")
                        r_end = node.end - cand_seq[:node.end].count("-")
                        module_positions.append((cluster_index, node.node, r_start + 1, r_end))
                for n in group:
                    merged_aa_nodes.add(n.node.strip())
                if self.debug > 1:
                    for node in group:
                        aa_out.append((node.node, node.sequence))

            # NT consensus merge
            for group, tag in final_nt_overlap_groups:
                merge_nodes = list(group)
                if not use_cluster_iter:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_header = _build_merge_header(
                    raw_gene, merge_nodes, self.is_genome, self.is_gfm,
                    cluster_index, self.node_to_gff_data, group,
                )

                if new_node in ambig_fails:
                    for n in group:
                        nt_out.append((n.header.rsplit("|", 2)[0], n.sequence))
                    continue

                min_start = min(n.start for n in group)
                msa_end = len(group[0].sequence)
                node_max_end = max(n.end for n in group)
                counts_by_col, totals = build_weighted_columns(group, min_start, node_max_end)

                out_seq = []
                for column_counts, total in zip(counts_by_col, totals):
                    if total == 0 or column_counts.get("-", 0) / total > 0.5:
                        out_seq.append("-")
                        continue

                    unexpected = next((nt for nt in column_counts if nt not in NT_ALLOWED), None)
                    if unexpected is not None:
                        seq_headers = [n.header for n in group]
                        raise ValueError(
                            f"Unexpected nucleotide '{unexpected}' in NT consensus merge.\n"
                            f"  Gene: {raw_gene} ({nt_gene})\n"
                            f"  Sequences in group:\n"
                            + "\n".join(f"    {h}" for h in seq_headers)
                        )

                    filtered_keys = []
                    filtered_total = 0
                    most_common_nt = None
                    most_common_count = 0

                    for nt in NT_FILTER_ORDER:
                        count = column_counts.get(nt, 0)
                        if count and count / total >= 0.1:
                            filtered_keys.append(nt)
                            filtered_total += count
                            if count > most_common_count:
                                most_common_nt = nt
                                most_common_count = count

                    if not filtered_keys:
                        out_seq.append("-")
                    elif most_common_count / filtered_total > self.threshold:
                        out_seq.append(most_common_nt)
                    elif len(filtered_keys) == 1:
                        out_seq.append(filtered_keys[0])
                    else:
                        out_seq.append(get_IUPAC(filtered_keys))

                new_seq = ("-" * min_start) + "".join(out_seq)
                new_seq += "-" * (msa_end - len(new_seq))
                nt_out.append((new_header, new_seq))

        if nt_out:
            write_fasta(path.join(self.nt_gene_output, nt_gene), nt_out, self.compress)
            write_fasta(path.join(self.aa_gene_output, aa_gene), aa_out, self.compress)

        return raw_gene, move_log, cluster_coords, this_cluster_csv, merged_aa_nodes, module_positions


def do_folder(input_folder, args):
    """Run the merge pipeline on a single input folder."""
    alternative_gene_finding_mode = args.gene_finding_mode not in {"normal", "map", "mapreads"}
    print("Processing:", input_folder)

    orthoset_root = run_root(input_folder, args.orthoset)
    iter_num = path.basename(orthoset_root).removeprefix("iteration")

    consumed_outlier = None
    if args.gene_finding_mode == "prokka":
        aa_gene_input = path.join(orthoset_root, "coverage", "pass", "aa")
        nt_gene_input = path.join(orthoset_root, "coverage", "pass", "nt")
        if not path.exists(aa_gene_input):
            aa_gene_input = path.join(orthoset_root, "align")
            nt_gene_input = path.join(orthoset_root, "nt_aligned")
    else:
        p_path = None
        for p_folder in [
            "recovered", "internal", "clusters", "exonfinder", "excise",
            "resolve", "hmmfilter", "blosum",
        ]:
            candidate = path.join(orthoset_root, "outlier", p_folder)
            if path.exists(candidate):
                p_path = candidate
                break

        if p_path is None:
            logerr(f"Outlier output not found under {path.join(orthoset_root, 'outlier')}. Please make sure Outlier has run for this taxa.")
            return False

        ensure_available(p_path)
        consumed_outlier = p_path
        aa_gene_input = path.join(p_path, "aa")
        nt_gene_input = path.join(p_path, "nt")

    is_genome = is_genome_by_flag(input_folder)

    if not path.exists(aa_gene_input) or not path.exists(nt_gene_input):
        logerr(f"Merge input (aa/nt) not found at {aa_gene_input}. Please make sure the previous stage has run for this taxa.")
        return False

    aa_gene_output = path.join(orthoset_root, "merge", "aa")
    nt_gene_output = path.join(orthoset_root, "merge", "nt")
    merge_root = path.join(orthoset_root, "merge")
    if path.exists(merge_root):
        rmtree(merge_root)
    for d in (aa_gene_output, nt_gene_output):
        makedirs(d)

    gff_consecutive_genes = defaultdict(dict)
    expected_gff_path = path.join(orthoset_root, "coords", args.orthoset + "_coords.gff")
    column_cull_gff = path.join(orthoset_root, "coords", args.orthoset + "_column_cull_coords.gff")
    if path.exists(column_cull_gff):
        expected_gff_path = column_cull_gff
    for gff_candidate in [
        path.join(orthoset_root, "outlier", "exonfinder", f"{args.orthoset}_exonfinder_coords.gff"),
        path.join(orthoset_root, "outlier", "resolve", f"{args.orthoset}_resolve_coords.gff"),
        path.join(orthoset_root, "outlier", "excise", f"{args.orthoset}_splice_coords.gff"),
    ]:
        if path.exists(gff_candidate):
            expected_gff_path = gff_candidate
            break

    gff_data = {}
    gff_parents = {}
    gff_result = defaultdict(list)
    node_to_gff_data = {}

    if is_genome:
        if alternative_gene_finding_mode:
            current_group_index = 0
            current_gene = ""

        with open(expected_gff_path) as fp:
            for line in fp:
                fields = line.strip().split("\t")
                if line.startswith("#"):
                    if line.startswith("##sequence-region"):
                        gff_parents[fields[1]] = line
                    continue
                if len(fields) < 9:
                    continue

                attributes = fields[8]
                strand = fields[6]
                name = attributes.split("Name=")[1].split(";")[0]
                gene = attributes.split("Parent=")[1].split(";")[0]
                parent = fields[0]
                start = fields[3]
                end = fields[4]

                node_to_gff_data[name] = parent, int(start), int(end), strand
                gff_data[name] = parent, int(start), int(end), strand
                gff_result[parent].append((int(start), line.strip()))

                if alternative_gene_finding_mode:
                    if gene != current_gene:
                        current_gene = gene
                        current_group_index += 1
                    gff_consecutive_genes[gene][name] = current_group_index

    # Load resolve cluster assignments (also exists in normal genome mode: exonfinder always runs).
    resolve_clusters = defaultdict(list)
    resolve_csv_path = path.join(orthoset_root, "outlier", "clusters", "cluster_clusters.csv")
    if not path.exists(resolve_csv_path):
        resolve_csv_path = path.join(orthoset_root, "outlier", "exonfinder", "exonfinder_clusters.csv")
    if not path.exists(resolve_csv_path):
        resolve_csv_path = path.join(orthoset_root, "outlier", "resolve", "resolve_clusters.csv")
    if not path.exists(resolve_csv_path):
        resolve_csv_path = path.join(orthoset_root, "outlier", "excise", "resolve_clusters.csv")

    # Pseudogene tagging + multi-exon labelling (moved out of the exonfinder
    # stage): copy the chosen cluster CSV into the merge folder and annotate the
    # copy (multi_exon, pseudogenic/truncated), reading the exonfinder gff + aa
    # as read-only inputs -- merge never writes into the exonfinder folder. Runs
    # only for genome/exonfinder output (the exonfinder gff exists). The modules
    # read by column name, so this works whether the source is
    # exonfinder_clusters.csv or the row-filtered cluster_clusters.csv.
    # pseudogene_results.csv and the mxm debug log also land in the merge folder.
    _exon_dir = path.join(orthoset_root, "outlier", "exonfinder")
    _exon_gff = path.join(_exon_dir, f"{args.orthoset}_exonfinder_coords.gff")
    if path.exists(resolve_csv_path) and path.exists(_exon_gff):
        from .outlier import mxm_label, pseudogene_detect
        _exon_aa = path.join(_exon_dir, "aa")
        _merge_csv = path.join(orthoset_root, "merge", path.basename(resolve_csv_path))
        copyfile(resolve_csv_path, _merge_csv)
        resolve_csv_path = _merge_csv
        pseudogene_detect.run(
            gff_path=_exon_gff, csv_path=resolve_csv_path, aa_dir=_exon_aa,
            output_path=path.join(orthoset_root, "merge", "pseudogene_results.csv"),
            verbose=getattr(args, "verbose", 1),
        )
        mxm_label.run(
            gff_path=_exon_gff, csv_path=resolve_csv_path, aa_dir=_exon_aa,
            log_path=path.join(orthoset_root, "merge", "mxm_label_debug.log"),
            verbose=getattr(args, "verbose", 1),
        )

    resolve_header = []
    if path.exists(resolve_csv_path):
        with open(resolve_csv_path) as csv_fp:
            reader = csv_reader(csv_fp)
            resolve_header = next(reader)
            for row in reader:
                node_set = [n.strip() for n in row[6].split("; ") if n.strip()]
                pseudo_tag = row[7].strip() if len(row) > 7 else ""
                raw_line = ",".join(row)
                resolve_clusters[row[0]].append(
                    (row[1], float(row[3]), node_set, pseudo_tag, raw_line)
                )
    # multi_exon (exonfinder input, trails at [9]) and pass2_group (directional/
    # resolve input, at [9]) sit at input-specific indices -- resolve by header
    # name, never by fixed position, or one gets read as the other.
    multi_exon_col = resolve_header.index("multi_exon") if "multi_exon" in resolve_header else None
    pass2_group_col = resolve_header.index("pass2_group") if "pass2_group" in resolve_header else None

    # Load disablement flags from pseudogene_results.csv. merge now writes it to
    # the merge folder (the exonfinder/resolve/excise paths remain as fallbacks
    # for output produced by older runs).
    cluster_disablement_flags = {}
    pseudogene_csv_candidates = [
        path.join(orthoset_root, "merge", "pseudogene_results.csv"),
        path.join(orthoset_root, "outlier", "exonfinder", "pseudogene_results.csv"),
        path.join(orthoset_root, "outlier", "resolve", "pseudogene_results.csv"),
        path.join(orthoset_root, "outlier", "excise", "pseudogene_results.csv"),
    ]
    for pseudo_csv_path in pseudogene_csv_candidates:
        if path.exists(pseudo_csv_path):
            with open(pseudo_csv_path) as pseudo_fp:
                pseudo_reader = csv_reader(pseudo_fp)
                pseudo_header = next(pseudo_reader)
                try:
                    flags_col = pseudo_header.index("disablement_flags")
                    id_col = pseudo_header.index("cluster_id")
                except ValueError:
                    break
                for pseudo_row in pseudo_reader:
                    if len(pseudo_row) > max(flags_col, id_col):
                        flags = pseudo_row[flags_col].strip()
                        if flags and flags.lower() != "none":
                            cluster_disablement_flags[pseudo_row[id_col].strip()] = flags
            break

    consensus_merge = ConsensusMerge(
        aa_gene_input, nt_gene_input, aa_gene_output, nt_gene_output,
        is_genome, alternative_gene_finding_mode, args.compress, args.debug,
        args.consensus_threshold, args.cluster_min_coverage,
        node_to_gff_data, resolve_clusters,
    )

    logs = []
    if args.processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()
        for aa_gene in listdir(aa_gene_input):
            gene_name = aa_gene.split(".")[0]
            jobs_queue.put((aa_gene, make_nt_name(aa_gene), gff_consecutive_genes.get(gene_name, {})))
        for _ in range(args.processes):
            jobs_queue.put(None)
        consensus_merge.jobs_queue = jobs_queue
        consensus_merge.results_queue = results_queue
        with Pool(args.processes) as pool:
            pool.map(consensus_merge.do_threaded, range(args.processes), chunksize=1)
        logs = iter_queue(results_queue)
    else:
        for aa_gene in listdir(aa_gene_input):
            gene_name = aa_gene.split(".")[0]
            logs.append(consensus_merge.do_gene(
                aa_gene, make_nt_name(aa_gene), gff_consecutive_genes.get(gene_name, {}),
            ))

    taxa = path.basename(input_folder)
    gene_to_cluster_coords = defaultdict(list)
    log_distances = []
    this_cluster_csv = []
    log_output = []
    gene_to_merged_aa_nodes = defaultdict(set)
    module_by_row = defaultdict(list)

    for gene, log, clusters, cluster_csv, merged_aa_nodes, module_positions in logs:
        gene_to_cluster_coords[gene].extend(clusters)
        for ci, c_node, c_start, c_end in module_positions:
            module_by_row[(gene, ci)].append(f"{c_node}:{c_start}-{c_end}")
        if merged_aa_nodes:
            gene_to_merged_aa_nodes[gene].update(merged_aa_nodes)
        if cluster_csv:
            this_cluster_csv.extend(cluster_csv)
        if args.debug and log:
            log_output.extend(log)

    # In normal mode, do_gene doesn't iterate resolve_clusters, so the cluster CSV is empty.
    # Synthesize it from the loaded resolve_clusters so gene/pseudogene features still get emitted.
    if not this_cluster_csv and resolve_clusters:
        for gene_entries in resolve_clusters.values():
            for _idx, _cov, _nodes, _pseudo, raw_line in gene_entries:
                this_cluster_csv.append(raw_line)

    csv_log_output = path.join(orthoset_root, "merge", f"{args.orthoset}_cluster_iter{iter_num}.csv")
    all_clustered_nodes = set()
    if this_cluster_csv:
        group_exon_counts = defaultdict(set)
        group_sizes = defaultdict(int)
        for line in this_cluster_csv:
            as_fields = line.split(",")
            # Truncated tandem copies (pseudogene_detect, pseudogenic column)
            # must not count toward their cluster's asymmetric determination.
            if len(as_fields) > 7 and as_fields[7].strip().lower() == "truncated":
                continue
            try:
                cov = float(as_fields[3])
            except (ValueError, TypeError, IndexError):
                cov = 0.0
            if cov < args.cluster_min_coverage:
                continue
            gene = as_fields[0].split(".")[0]
            base = as_fields[1].split("_", 1)[0]
            exon_count = len([n for n in as_fields[6].split("; ") if n.strip()])
            key = (gene, base)
            group_exon_counts[key].add(exon_count)
            group_sizes[key] += 1
        asymmetric_groups = {
            key
            for key, counts in group_exon_counts.items()
            if group_sizes[key] > 1 and len(counts) > 1
        }

        # newline="\r\n" forces CRLF on every '\n' written below, matching the
        # csv.DictWriter output of the exonfinder CSV (RFC-4180). Without it this
        # file lands LF-only on Linux and CSV editors don't engage grid mode.
        with open(csv_log_output, "w", newline="\r\n") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
                "ambiguous_positions,ambiguous_fraction,nodes_in_cluster,sequence,cluster_gff_start,cluster_gff_end,pseudogenic,disablement_flags,isoform_type,Asymmetric,module_aa_positions,multi_exon,pass2_group\n"
            )
            for line in this_cluster_csv:
                as_fields = line.split(",")
                try:
                    cov = float(as_fields[3])
                except (ValueError, TypeError, IndexError):
                    cov = 0.0
                if cov < args.cluster_min_coverage:
                    continue

                nodes = [n.strip() for n in as_fields[6].split("; ") if n.strip()]
                gene = as_fields[0].split(".")[0]
                cluster_index = as_fields[1]
                module_field = "; ".join(module_by_row.get((gene, cluster_index), []))
                cluster_name = f"{gene}_clus_{cluster_index}"

                isoform_type = as_fields[8].strip() if len(as_fields) > 8 else ""
                pseudo_tag = as_fields[7].strip() if len(as_fields) > 7 else ""
                # Resolve both by header-derived index (set above): blank when
                # the input type doesn't carry that column.
                pass2_group = (as_fields[pass2_group_col].strip()
                               if pass2_group_col is not None and len(as_fields) > pass2_group_col
                               else "")
                multi_exon = (as_fields[multi_exon_col].strip()
                              if multi_exon_col is not None and len(as_fields) > multi_exon_col
                              else "")
                base_line = ",".join(as_fields[:7])
                disable_flags = cluster_disablement_flags.get(cluster_name, "")
                asymmetric = (
                    "True"
                    if (gene, cluster_index.split("_", 1)[0]) in asymmetric_groups
                    else ""
                )

                all_clustered_nodes.update(nodes)

                if not any(n in gene_to_merged_aa_nodes.get(gene, set()) for n in nodes):
                    lowest_start = highest_end = None
                    this_parent = None
                    for node in nodes:
                        gff_parent, gff_start, gff_end, _ = gff_data[node]
                        this_parent = this_parent or gff_parent
                        lowest_start = gff_start if lowest_start is None else min(lowest_start, gff_start)
                        highest_end = gff_end if highest_end is None else max(highest_end, gff_end)
                    csv_fp.write(f"{base_line},{this_parent},{lowest_start},{highest_end},{pseudo_tag},{disable_flags},{isoform_type},{asymmetric},{module_field},{multi_exon},{pass2_group}\n")
                    continue

                lowest_start = highest_end = None
                this_parent = None
                feature_type = "pseudogene" if pseudo_tag == "Pseudogenic" else "gene"

                note_attr = f"Note={disable_flags};" if disable_flags else ""

                for node in nodes:
                    gff_parent, gff_start, gff_end, gff_frame = gff_data[node]
                    gff_result[gff_parent].append((
                        gff_start,
                        f"{gff_parent}\tSapphyre\t{feature_type}\t{gff_start}\t{gff_end}\t.\t{gff_frame}\t.\tID={cluster_name};Name={cluster_name};{note_attr}",
                    ))
                    this_parent = this_parent or gff_parent
                    lowest_start = gff_start if lowest_start is None else min(lowest_start, gff_start)
                    highest_end = gff_end if highest_end is None else max(highest_end, gff_end)

                csv_fp.write(f"{base_line},{this_parent},{lowest_start},{highest_end},{pseudo_tag},{disable_flags},{isoform_type},{asymmetric},{module_field},{multi_exon},{pass2_group}\n")

    # Emit unclustered nodes as pseudogenic_exon fragments
    if gff_data and resolve_clusters:
        unclustered_nodes = set(gff_data.keys()) - all_clustered_nodes
        for node_name in unclustered_nodes:
            gff_parent, gff_start, gff_end, gff_frame = gff_data[node_name]
            fragment_id = f"fragment_{node_name}"
            gff_result[gff_parent].append((
                gff_start,
                f"{gff_parent}\tSapphyre\tpseudogenic_exon\t{gff_start}\t{gff_end}\t.\t{gff_frame}\t.\tID={fragment_id};Name={fragment_id};Note=unclustered_gene_fragment;",
            ))

    new_gff_output = path.join(orthoset_root, "merge", f"{args.orthoset}_coords_iter{iter_num}.gff")
    with open(new_gff_output, "w") as gff_fp:
        gff_fp.write("##gff-version\t3\n")
        for parent, lines in gff_result.items():
            gff_fp.write(gff_parents[parent])
            lines.sort(key=lambda x: x[0])
            gff_fp.write("\n".join(i[1] for i in lines))

    if args.cluster_log_output is not None:
        for gene_a, gene_b in combinations(gene_to_cluster_coords.keys(), 2):
            for cluster_a in gene_to_cluster_coords[gene_a]:
                for cluster_b in gene_to_cluster_coords[gene_b]:
                    overlap = get_overlap(cluster_a[0], cluster_a[1], cluster_b[0], cluster_b[1], 1)
                    if overlap is None:
                        continue
                    overlap_amount = overlap[1] - overlap[0]
                    log_distances.append((
                        f"{taxa},{gene_a},{cluster_a[0]}-{cluster_a[1]},{gene_b},{cluster_b[0]}-{cluster_b[1]},{overlap_amount}\n",
                        overlap_amount,
                    ))

        if not path.exists(args.cluster_log_output):
            with open(args.cluster_log_output, "w") as f:
                f.write("Taxa,GeneA,RegionA,GeneB,RegionB,Overlap\n")

        with open(args.cluster_log_output, "a") as f:
            if log_distances:
                log_distances.sort(key=lambda x: x[1], reverse=True)
                for log_line, _ in log_distances:
                    f.write(log_line)

    if consumed_outlier is not None:
        seal(consumed_outlier, args.archive_checkpoints)


def main(args):
    """Entry point for consensus merge."""
    inputs = expand_input_taxa(args.INPUT)
    if not all(path.exists(i) for i in inputs):
        logv("ERROR: All folders passed as argument must exists.", level=0)
        return False
    for folder in inputs:
        reset_elapsed()  # taxa boundary
        do_folder(folder, args)
    log_step("", "overall.", module=True, level=0)
    return True


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre MergeOverlap")
