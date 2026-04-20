import traceback
import time
from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
import os
import re
from statistics import median

from msgspec import Struct
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    get_overlap,
    find_index_pair,
    is_same_kmer,
)
from ..utils.directional_cluster import (
    cluster_gene,
    enable_cluster_debug,
    take_cluster_debug_log,
    _MIN_CASSETTE_OVERLAP,
    _MIN_INTRON_BP,
)

from ..utils.common import to_percent
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import printv

# ---- Debug logging for genome_resolve ----
_log_file = None


def _dbg(msg, *args):
    if _log_file is not None:
        if args:
            msg = msg % args
        _log_file.write(msg + "\n")
        _log_file.flush()


def check_covered_bad_regions(
    consensus, min_ambiguous, ambig_char="X", max_distance=18
):
    """Return (start, end) of the first ambiguous region, or (None, None)."""
    x_indices = []
    current_group = []

    start, stop = find_index_pair(consensus, "X")

    for i, base in enumerate(consensus[start:stop], start):
        if base == ambig_char:
            x_indices.append(i)

    for num in x_indices:
        if not current_group:
            current_group.append(num)
        elif num - current_group[-1] <= max_distance:
            current_group.append(num)
        else:
            if len(current_group) >= min_ambiguous:
                return (current_group[0], current_group[-1] + 1)
            current_group = [num]

    if current_group and len(current_group) >= min_ambiguous:
        return (current_group[0], current_group[-1] + 1)

    return None, None


class NODE(Struct):
    header: str
    frame: int
    sequence: str
    nt_sequence: str
    start: int
    end: int
    children: list


def del_cols(sequence, columns, nt=False):
    """Mask specified columns with gap characters. NT mode masks codons."""
    if not columns:
        return sequence

    cols = columns if isinstance(columns, (set, frozenset)) else set(columns)

    if nt:
        n_codons = len(sequence) // 3
        cols = [i for i in cols if 0 <= i < n_codons]
        if not cols:
            return sequence
        codons = [sequence[i:i + 3] for i in range(0, len(sequence), 3)]
        for i in cols:
            codons[i] = "---"
        return "".join(codons)

    n = len(sequence)
    cols = [i for i in cols if 0 <= i < n]
    if not cols:
        return sequence
    seq = list(sequence)
    for i in cols:
        seq[i] = "-"
    return "".join(seq)


def get_coverage(aa_seqs, ref_avg_len):
    """Return fraction of MSA columns with data relative to ref_avg_len."""
    data_cols = sum(
        1 for i in range(len(aa_seqs[0]))
        if any(seq[i] != "-" for seq in aa_seqs)
    )
    return data_cols / ref_avg_len


def count_trimmed_codons(raw_seq, final_seq):
    """Return (left_trim, right_trim) codon counts, or None if fully gapped."""
    raw_codons = [raw_seq[i:i + 3] for i in range(0, len(raw_seq), 3)]
    final_codons = [final_seq[i:i + 3] for i in range(0, len(final_seq), 3)]

    first_kept = next(
        (i for i, codon in enumerate(final_codons) if codon != "---"), None
    )
    if first_kept is None:
        return None
    last_kept = len(final_codons) - 1 - next(
        i for i, codon in enumerate(reversed(final_codons)) if codon != "---"
    )

    left_trim = sum(1 for i in range(first_kept) if raw_codons[i] != "---")
    right_trim = sum(
        1 for i in range(last_kept + 1, len(raw_codons))
        if raw_codons[i] != "---"
    )
    return left_trim, right_trim


def calculate_split(node_a, node_b, overlapping_coords, ref_consensus):
    """Find the optimal split point between two overlapping nodes using prefix sums."""
    overlap_start, overlap_end = overlapping_coords
    L = overlap_end - overlap_start

    if L <= 0:
        return overlap_start

    def _score(letter, ref_col):
        score = ref_col.count(letter) if letter in ref_col else -1
        if letter == "-":
            score -= 1
        return score

    seq_a = node_a.sequence
    seq_b = node_b.sequence

    contrib_a = [0] * L
    contrib_b = [0] * L
    for j, x in enumerate(range(overlap_start, overlap_end)):
        ra = ref_consensus[x]
        contrib_a[j] = _score(seq_a[x], ra)
        contrib_b[j] = _score(seq_b[x], ra)

    # Prefix sums
    pref_a = [0] * (L + 1)
    pref_b = [0] * (L + 1)
    for i in range(L):
        pref_a[i + 1] = pref_a[i] + contrib_a[i]
        pref_b[i + 1] = pref_b[i] + contrib_b[i]

    total_b = pref_b[L]

    # Scan for best split: tie-breaking picks later position (>=)
    highest_score = -1
    highest_scoring_pos = overlap_start
    for i in range(overlap_start, overlap_end + 1):
        j = i - overlap_start
        score = pref_a[j] + (total_b - pref_b[j])
        if score >= highest_score:
            highest_score = score
            highest_scoring_pos = i

    return highest_scoring_pos


def _is_cassette_pair(node_a, node_b, node_to_gff_data, min_size_ratio=0.75):
    """Return True if two nodes are cassette exons (alt-splice variants).

    Cassette exons occupy the same MSA footprint (high reciprocal overlap
    in aligned data columns) but sit at distinct genomic positions on the
    same parent contig, separated by at least one intron length.

    Both nodes must have comparable data content (within min_size_ratio of
    each other). A tiny fragment overlapping a much larger node is not a
    legitimate isoform -- it will have been skipped as a speedbump during
    clustering.
    """
    name_a = node_a.header.split("|")[3]
    name_b = node_b.header.split("|")[3]
    gff_a = node_to_gff_data.get(name_a)
    gff_b = node_to_gff_data.get(name_b)
    if gff_a is None or gff_b is None:
        return False

    parent_a, gpos_a, _strand_a = gff_a
    parent_b, gpos_b, _strand_b = gff_b

    if parent_a != parent_b:
        return False
    if abs(gpos_a - gpos_b) < _MIN_INTRON_BP:
        return False

    coords_a = {
        i for i, c in enumerate(node_a.sequence[node_a.start:node_a.end], node_a.start)
        if c != "-"
    }
    coords_b = {
        i for i, c in enumerate(node_b.sequence[node_b.start:node_b.end], node_b.start)
        if c != "-"
    }

    if not coords_a or not coords_b:
        return False

    # Nodes must be comparable in size to be real cassette exons
    smaller = min(len(coords_a), len(coords_b))
    larger = max(len(coords_a), len(coords_b))
    if smaller / larger < min_size_ratio:
        return False

    overlap = len(coords_a & coords_b)
    return (overlap / smaller) >= _MIN_CASSETTE_OVERLAP


def log_resolved_consensus(
    gene, input_path, output_path, compress,
    resolve_region_overlap, resolve_consensus,
    resolve_maximum_depth, resolve_minimum_ambig,
    node_to_gff_data, debug=False, log_dir=None,
):
    """Resolve ambiguous regions using consensus over cluster members."""
    global _log_file
    if debug and _log_file is None:
        if log_dir is None:
            log_dir = os.getcwd()
        _log_file = open(
            os.path.join(log_dir, "resolve_debug.log"), "a",
        )
    elif not debug:
        _log_file = None

    # Enable in-memory cluster debug buffering in this worker so that
    # concurrent workers don't interleave writes to cluster_debug.log.
    # The buffered lines are drained at the end of this function and
    # returned to the parent for grouped output.
    if debug:
        enable_cluster_debug()

    log_output = []
    trim_info = {}
    kept_nodes = set()

    aa_in = input_path.joinpath("aa", gene)
    aa_out = output_path.joinpath("aa", gene)
    nt_in = input_path.joinpath("nt", gene.replace(".aa.", ".nt."))
    nt_out = output_path.joinpath("nt", gene.replace(".aa.", ".nt."))

    x_positions = defaultdict(set)
    bp_count = lambda x: len(x) - x.count("-")

    try:
        raw_aa = list(parse_fasta(str(aa_in)))
    except (ValueError, OSError):
        print(f"[genome_resolve] Failed to parse AA fasta for gene '{gene}': {traceback.format_exc()}")
        return ([], False, gene, False, None, 0, [], {}, set(), take_cluster_debug_log())

    ref_lens = []
    aa_nodes = []
    reference_cluster_data = set()
    ref_consensus = defaultdict(list)
    for header, seq in raw_aa:
        if header.endswith("."):
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq[start:end], start):
                if bp != "-":
                    reference_cluster_data.add(i)
                ref_consensus[i].append(bp)
            ref_lens.append(bp_count(seq))
            continue

        try:
            frame = int(header.split("|")[4])
        except (ValueError, IndexError):
            print(f"[genome_resolve] Could not parse frame from header '{header}' in gene '{gene}': {traceback.format_exc()}")
            continue
        aa_nodes.append(NODE(
            header, frame,
            seq, None, *find_index_pair(seq, "-"), [],
        ))

    ref_avg_len = sum(ref_lens) / len(ref_lens)
    kicked_headers = set()

    try:
        raw_sequences = {
            header: del_cols(seq, x_positions[header], True)
            for header, seq in parse_fasta(str(nt_in))
        }
    except (ValueError, OSError):
        print(f"[genome_resolve] Failed to parse NT fasta for gene '{gene}': {traceback.format_exc()}")
        return ([], False, gene, False, None, 0, [], {}, set(), take_cluster_debug_log())
    for node in aa_nodes:
        node.nt_sequence = raw_sequences[node.header]

    candidates = [
        (node.header, node.frame, node.sequence)
        for node in aa_nodes
        if node.header not in kicked_headers
    ]

    alignment_len = len(aa_nodes[0].sequence) if aa_nodes else 0
    _t_cluster_gene = time.perf_counter()
    clusters, _, cluster_csv_data, cassette_group_data = cluster_gene(
        gene.removesuffix(".gz"), candidates, node_to_gff_data, reference_cluster_data,
        median(ref_lens), alignment_len, output_csv=True,
    )
    _dt_cluster_gene = time.perf_counter() - _t_cluster_gene
    cluster_sets = [i[0] for i in clusters] if clusters else []

    _dbg("[%s] cluster_gene took %.4fs (%d candidates -> %d clusters)",
         gene, _dt_cluster_gene, len(candidates), len(cluster_sets))
    for ci, cs in enumerate(cluster_sets):
        node_names = sorted(n for n in cs)
        _dbg("  cluster %d: %d nodes: %s", ci, len(cs), "; ".join(node_names))

    for node in aa_nodes:
        node.start, node.end = find_index_pair(node.sequence, "-")

    # Pre-build lookup: cluster node name -> node object.
    # cluster_set keys are header.split("|")[3] (e.g. "12345").
    _node_by_cluster_name = {}
    for node in aa_nodes:
        _node_by_cluster_name[node.header.split("|")[3]] = node


    # Build set of non-representative cassette members so the resolve
    # loop only processes shared exons + one rep per cassette group.
    # The rep's trim window is propagated to other members afterward
    # (see cassette trim propagation below).  Without this exclusion,
    # all N cassette variants end up in aa_subset and the shared exon
    # gets resolved against each one individually, stripping columns
    # until the cassette members are destroyed.
    _cassette_non_reps = set()  # node names to exclude
    if cassette_group_data:
        for _cluster_ns, groups in cassette_group_data:
            for group_node_names in groups:
                # First member in each group (by insertion order from
                # directional_cluster, which sorts by genomic position)
                # is the representative.  All others are excluded from
                # resolve pairwise comparisons.
                for nn in group_node_names[1:]:
                    _cassette_non_reps.add(nn)

    # Single pass over all clusters.  Genome mode does not need
    # iterative resolution: each pairwise overlap has a deterministic
    # split based on BLOSUM score against the reference consensus.
    had_region = False
    consensus_seq = ""
    _t_resolve_start = time.perf_counter()

    for cluster_i, cluster_set in enumerate(cluster_sets):
        # Exclude non-representative cassette members; only the
        # rep participates in resolve pairwise comparisons.
        # Sort cluster_set before iteration: it's a Python set, whose
        # iteration order is hash-randomized per process.  The resulting
        # sequence order is fed into dumb_consensus, which is
        # order-sensitive at ambiguous positions -- so unsorted
        # iteration produces run-to-run heisenbug changes in consensus
        # and therefore in kicked_headers / cluster membership / FLANKs.
        aa_subset = [
            _node_by_cluster_name[name]
            for name in sorted(cluster_set)
            if name in _node_by_cluster_name
            and _node_by_cluster_name[name].header not in kicked_headers
            and name not in _cassette_non_reps
        ]

        sequences = [node.nt_sequence for node in aa_subset]
        if not sequences:
            break

        consensus_seq = dumb_consensus(sequences, resolve_consensus, 0)
        consensus_seq = convert_consensus(sequences, consensus_seq)
        region_start, region_end = check_covered_bad_regions(
            consensus_seq, resolve_minimum_ambig
        )

        if region_start is None:
            continue

        had_region = True
        sequences_in_region = []

        for i, node in enumerate(aa_subset):
            if node.header in kicked_headers:
                continue
            overlap_coords = get_overlap(
                region_start, region_end, node.start * 3, node.end * 3, 1
            )
            if overlap_coords:
                overlap_amount = overlap_coords[1] - overlap_coords[0]
                overlap_percent = overlap_amount / ((node.end - node.start) * 3)
                if overlap_percent >= resolve_region_overlap:
                    sequences_in_region.append(aa_subset[i])

        if len(sequences_in_region) > resolve_maximum_depth:
            continue

        log_output.append(
            f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}"
        )

        aa_subset.sort(key=lambda node: node.start)
        for (_, prev_node), (i, node) in combinations(enumerate(aa_subset), 2):
            if prev_node.header in kicked_headers or node.header in kicked_headers:
                continue

            overlapping_coords = get_overlap(
                node.start, node.end, prev_node.start, prev_node.end, 1
            )
            if not overlapping_coords:
                continue

            prev_name = prev_node.header.split("|")[3]
            node_name = node.header.split("|")[3]
            kmer = node.sequence[overlapping_coords[0]:overlapping_coords[1]]
            prev_kmer = prev_node.sequence[overlapping_coords[0]:overlapping_coords[1]]

            if is_same_kmer(kmer, prev_kmer):
                continue

            # Skip cassette exon pairs; their ambiguity is real isoform variation
            if _is_cassette_pair(prev_node, node, node_to_gff_data):
                _dbg("[%s] cassette_pair SKIP: %s vs %s", gene, prev_name, node_name)
                continue

            prev_data = len([c for c in prev_node.sequence if c != "-"])
            node_data = len([c for c in node.sequence if c != "-"])
            _dbg("[%s] RESOLVE: %s (%d cols, MSA %d-%d) vs %s (%d cols, MSA %d-%d) "
                 "overlap=(%d-%d)",
                 gene, prev_name, prev_data, prev_node.start, prev_node.end,
                 node_name, node_data, node.start, node.end,
                 overlapping_coords[0], overlapping_coords[1])

            # Log why _is_cassette_pair failed
            gff_prev = node_to_gff_data.get(prev_name)
            gff_node = node_to_gff_data.get(node_name)
            if gff_prev and gff_node:
                coords_a = {
                    ix for ix, c in enumerate(prev_node.sequence[prev_node.start:prev_node.end], prev_node.start)
                    if c != "-"
                }
                coords_b = {
                    ix for ix, c in enumerate(node.sequence[node.start:node.end], node.start)
                    if c != "-"
                }
                if coords_a and coords_b:
                    sr = min(len(coords_a), len(coords_b)) / max(len(coords_a), len(coords_b))
                    ov = len(coords_a & coords_b)
                    smaller = min(len(coords_a), len(coords_b))
                    ov_ratio = ov / smaller if smaller > 0 else 0
                    _dbg("  cassette_pair FAILED: parent=%s/%s gdist=%d size_ratio=%.3f "
                         "ov/smaller=%.3f (need size>=0.8 and ov>=0.8)",
                         gff_prev[0], gff_node[0],
                         abs(gff_prev[1] - gff_node[1]),
                         sr, ov_ratio)

            resolve_index = calculate_split(
                prev_node, node, overlapping_coords, ref_consensus
            )
            prev_positions = set()
            node_positions = set()

            for x in range(resolve_index - 1, node.start - 1, -1):
                node_positions.add(x)

            for x in range(resolve_index, prev_node.end):
                prev_positions.add(x)

            _dbg("  split_at=%d, trimming %s by %d cols, %s by %d cols",
                 resolve_index, prev_name, len(prev_positions),
                 node_name, len(node_positions))

            log_output.append(f">{prev_node.header} vs {node.header}")
            log_output.append(f"Split at {resolve_index}")

            prev_node.sequence = del_cols(prev_node.sequence, prev_positions)
            node.sequence = del_cols(node.sequence, node_positions)

            for n, positions in [(prev_node, prev_positions), (node, node_positions)]:
                n_name = n.header.split("|")[3]
                remaining = len(n.sequence) - n.sequence.count("-")
                if remaining < 10:
                    _dbg("  KICKED %s: only %d AA remaining after resolve", n_name, remaining)
                    log_output.append(f"Kicking {n.header} due to < 10 AA after resolve")
                    kicked_headers.add(n.header)
                else:
                    _dbg("  %s now has %d AA remaining", n_name, remaining)

            prev_node.nt_sequence = del_cols(prev_node.nt_sequence, prev_positions, True)
            node.nt_sequence = del_cols(node.nt_sequence, node_positions, True)

            node.start, node.end = find_index_pair(node.sequence, "-")
            prev_node.start, prev_node.end = find_index_pair(prev_node.sequence, "-")

            x_positions[node.header].update(node_positions)
            x_positions[prev_node.header].update(prev_positions)

        if sequences_in_region:
            log_output.append(
                f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}"
            )
            log_output.extend(
                f">{node.header}_{'kept' if node.header not in kicked_headers else 'kicked'}\n{node.nt_sequence}"
                for node in sequences_in_region
            )
            log_output.append("\n")

    _t_resolve_total = time.perf_counter() - _t_resolve_start
    _dbg("[%s] resolve: %.4fs (single pass, %d clusters)",
         gene, _t_resolve_total, len(cluster_sets))

    # ---- Cassette trim propagation ----
    # The resolve loop only processes nodes in cluster_sets (post-eviction).
    # Evicted cassette members pass through untrimmed. Propagate the
    # representative's trim window to all cassette group members.
    if cassette_group_data:
        # Build a lookup from node name to aa_node object.
        node_lookup = {
            node.header.split("|")[3]: node
            for node in aa_nodes
            if node.header not in kicked_headers
        }

        # Build set of all nodes in any cluster_set for quick membership check.
        all_clustered_nodes = set()
        for cs in cluster_sets:
            all_clustered_nodes.update(cs)

        for cluster_node_set, groups in cassette_group_data:
            for group_node_names in groups:
                # The representative is the first member of each group
                # (sorted by genomic position in directional_cluster).
                # With cassette eviction protection, all members survive
                # into the cluster, so we cannot use cluster_node_set
                # membership to distinguish rep from non-rep.
                if not group_node_names:
                    continue
                rep_name = group_node_names[0]
                rep_node = node_lookup.get(rep_name)
                other_nodes = group_node_names[1:]

                if rep_node is None or not other_nodes:
                    continue

                rep_start = rep_node.start
                rep_end = rep_node.end
                _dbg("[%s] cassette_trim: rep=%s window=%d-%d, propagating to %d members",
                     gene, rep_node.header.split("|")[3],
                     rep_start, rep_end, len(other_nodes))

                for other_name in other_nodes:
                    other_node = node_lookup.get(other_name)
                    if other_node is None or other_node.header in kicked_headers:
                        continue

                    # Compute columns to trim: anything outside the rep's window.
                    trim_positions = set()
                    for col in range(other_node.start, min(other_node.end, rep_start)):
                        trim_positions.add(col)
                    for col in range(max(other_node.start, rep_end), other_node.end):
                        trim_positions.add(col)

                    if not trim_positions:
                        continue

                    o_name = other_name
                    _dbg("  cassette_trim %s: trimming %d cols outside [%d,%d)",
                         o_name, len(trim_positions), rep_start, rep_end)

                    other_node.sequence = del_cols(other_node.sequence, trim_positions)
                    other_node.nt_sequence = del_cols(other_node.nt_sequence, trim_positions, True)
                    other_node.start, other_node.end = find_index_pair(other_node.sequence, "-")
                    x_positions[other_node.header].update(trim_positions)

                    remaining = len(other_node.sequence) - other_node.sequence.count("-")
                    if remaining < 10:
                        _dbg("  KICKED %s: only %d AA remaining after cassette trim", o_name, remaining)
                        kicked_headers.add(other_node.header)
    # ---- end cassette trim propagation ----

    # Remove kicked nodes from cluster CSV data
    if kicked_headers:
        kicked_node_names = sorted(
            h.split("|")[3] for h in kicked_headers
        )
        _dbg("[%s] total kicked headers: %d: %s", gene, len(kicked_headers),
             "; ".join(kicked_node_names))
    else:
        _dbg("[%s] no kicked headers", gene)

    if cluster_csv_data and kicked_headers:
        kicked_nodes = {
            h.split("|")[3] for h in kicked_headers
        }
        filtered_csv_data = []
        for csv_line in cluster_csv_data:
            fields = csv_line.split(",", 7)
            raw_nodes = [n.strip() for n in fields[6].split("; ") if n.strip()]
            surviving = [n for n in raw_nodes if n not in kicked_nodes]
            if not surviving:
                _dbg("  CSV row %s: ALL nodes kicked, dropping row", fields[1])
                continue
            removed = [n for n in raw_nodes if n in kicked_nodes]
            if removed:
                _dbg("  CSV row %s: removed %s, kept %d/%d",
                     fields[1], "; ".join(removed), len(surviving), len(raw_nodes))
            fields[2] = str(len(surviving))
            fields[6] = "; ".join(surviving)
            filtered_csv_data.append(",".join(fields))
        cluster_csv_data = filtered_csv_data

    aa_output = [
        (header, del_cols(seq, x_positions[header]))
        for header, seq in raw_aa
        if header not in kicked_headers
    ]

    aa_has_candidate = any(not header.endswith(".") for header, _ in aa_output)

    if aa_has_candidate:
        gene_coverage = get_coverage(
            [seq for header, seq in aa_output if not header.endswith(".")], ref_avg_len
        )
        if gene_coverage < 0.4:
            log_output.append(
                f">{gene}_kicked_coverage_{gene_coverage}_of_0.4\n{consensus_seq}"
            )
            return (
                log_output, False, False, gene, False,
                len(aa_nodes), cluster_csv_data,
                trim_info, kept_nodes, take_cluster_debug_log(),
            )

        write_fasta(aa_out, aa_output, compress)
        nt_output = [
            (header, del_cols(seq, x_positions[header], True))
            for header, seq in raw_sequences.items()
            if header not in kicked_headers
        ]
        write_fasta(nt_out, nt_output, compress)

        for header, final_seq in nt_output:
            if header.endswith("."):
                continue
            raw_seq = raw_sequences[header]
            trims = count_trimmed_codons(raw_seq, final_seq)
            if trims is None:
                continue
            node_name = header.split("|")[3]
            trim_info[node_name] = trims
            kept_nodes.add(node_name)

        return (
            log_output, had_region, False, False, gene,
            len(kicked_headers), cluster_csv_data,
            trim_info, kept_nodes, take_cluster_debug_log(),
        )

    return (
        log_output, had_region, gene, False, None,
        len(kicked_headers), cluster_csv_data,
        trim_info, kept_nodes, take_cluster_debug_log(),
    )


def main(args, sub_dir):
    """Run the genome resolve entry point."""
    timer = TimeKeeper(KeeperMode.DIRECT)

    resolve_consensus = to_percent(args.resolve_consensus, "resolve_consensus")
    resolve_region_overlap = to_percent(args.resolve_region_overlap, "resolve_region_overlap")

    folder = args.INPUT
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    output_folder = Path(folder, "outlier", "resolve")
    output_aa_folder = output_folder / "aa"
    output_nt_folder = output_folder / "nt"

    makedirs(str(output_aa_folder), exist_ok=True)
    makedirs(str(output_nt_folder), exist_ok=True)

    aa_input = input_folder / "aa"
    compress = args.compress

    # Find the best upstream GFF: input folder > blosum > column_cull > base coords
    node_to_gff_data = {}
    coords_dir = Path(folder, "coords")
    expected_gff_path = None
    for search_dir, pattern in [
        (input_folder, "*_coords.gff"),
        (Path(folder, "outlier", "blosum"), "*_coords.gff"),
        (coords_dir, f"{args.orthoset}_column_cull_coords.gff"),
        (coords_dir, f"{args.orthoset}_coords.gff"),
    ]:
        if search_dir.exists():
            matches = sorted(search_dir.glob(pattern))
            if matches:
                expected_gff_path = str(matches[0])
                break

    if expected_gff_path and path.exists(expected_gff_path):
        with open(expected_gff_path) as fp:
            for line in fp:
                if line.startswith("#"):
                    continue
                fields = line.split("\t")
                parent = fields[0]
                start = int(fields[3])
                strand = fields[6]
                name = re.search(r"Name=([^;]+);", fields[8]).group(1)
                node_to_gff_data[name] = parent, start, strand

    genes = [fasta for fasta in listdir(aa_input) if ".fa" in fasta]

    _debug = getattr(args, "debug", False)
    log_dir = path.join(folder, "logs")
    if _debug:
        makedirs(log_dir, exist_ok=True)
        # Truncate the log files at start of run
        with open(path.join(log_dir, "resolve_debug.log"), "w"):
            pass
        with open(path.join(log_dir, "cluster_debug.log"), "w"):
            pass
        try:
            from ..utils.alt_splice_cluster import enable_alt_splice_debug
            enable_alt_splice_debug(log_dir)
        except ImportError:
            pass

    arguments = [
        (
            gene, input_folder, output_folder, compress,
            resolve_region_overlap, resolve_consensus,
            args.resolve_maximum_depth, args.resolve_minimum_ambig,
            node_to_gff_data, _debug, log_dir,
        )
        for gene in genes
    ]

    if args.processes > 1:
        with Pool(args.processes) as pool:
            results = pool.starmap(log_resolved_consensus, arguments)
    else:
        results = [log_resolved_consensus(*arg) for arg in arguments]

    kicked_sequences = 0
    log_output = []
    loci_containing_bad_regions = 0
    kicked_no_resolve = []
    kicked_coverage = []
    has_resolution = []
    no_ambig = []
    csv_log = []
    trim_info = {}
    kept_nodes = set()
    # Per-gene cluster_debug buffers, collected in the order genes were
    # submitted so the final log is deterministic regardless of worker
    # scheduling.
    cluster_debug_by_gene = []

    for gene_arg, result in zip(arguments, results):
        gene_name = gene_arg[0]
        (
            gene_log, gene_has_ambig, gene_has_no_resolution,
            gene_coverage_kick, gene_has_resolution, gene_kicked_seq,
            gene_csv_data, gene_trim_info, gene_kept_nodes,
            gene_cluster_debug,
        ) = result
        log_output.extend(gene_log)
        if gene_trim_info:
            trim_info.update(gene_trim_info)
        if gene_kept_nodes:
            kept_nodes.update(gene_kept_nodes)
        if gene_has_ambig:
            loci_containing_bad_regions += 1
        kicked_sequences += gene_kicked_seq
        if gene_has_no_resolution:
            kicked_no_resolve.append(gene_has_no_resolution)
        if gene_coverage_kick:
            kicked_coverage.append(gene_coverage_kick)
        if gene_has_resolution:
            (has_resolution if gene_has_ambig else no_ambig).append(gene_has_resolution)
        if gene_csv_data:
            csv_log.extend(gene_csv_data)
        if gene_cluster_debug:
            cluster_debug_by_gene.append((gene_name, gene_cluster_debug))

    if csv_log:
        with output_folder.joinpath("resolve_clusters.csv").open("w") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
                "ambiguous_positions,ambiguous_fraction,nodes_in_cluster,pseudogenic,isoform_type\n"
            )
            csv_fp.write("\n".join(csv_log))

    if expected_gff_path and path.exists(expected_gff_path) and kept_nodes:
        resolve_gff_path = output_folder / f"{args.orthoset}_resolve_coords.gff"
        gff_lines = []
        with open(expected_gff_path) as fp:
            for line in fp:
                if line.startswith("#"):
                    gff_lines.append(line.rstrip("\n"))
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9:
                    continue
                name_match = re.search(r"Name=([^;]+)", fields[8])
                if not name_match:
                    continue
                name = name_match.group(1)
                if name not in kept_nodes:
                    continue
                trims = trim_info.get(name)
                if trims:
                    left_trim, right_trim = trims
                    start = int(fields[3])
                    end = int(fields[4])
                    strand = fields[6]
                    trim_left_bp = left_trim * 3
                    trim_right_bp = right_trim * 3

                    if strand == "-":
                        new_start = start + trim_right_bp
                        new_end = end - trim_left_bp
                    else:
                        new_start = start + trim_left_bp
                        new_end = end - trim_right_bp

                    if new_start > new_end:
                        continue
                    fields[3] = str(new_start)
                    fields[4] = str(new_end)

                gff_lines.append("\t".join(fields))

        if gff_lines:
            with resolve_gff_path.open("w") as fp:
                fp.write("\n".join(gff_lines))

    if _debug and cluster_debug_by_gene:
        # Workers buffered their cluster_debug output in memory so parallel
        # runs don't produce interleaved log lines.  Flush all of them
        # now, grouped by gene, in the same order genes were submitted.
        with open(path.join(log_dir, "cluster_debug.log"), "w") as fp:
            for gene_name, lines in cluster_debug_by_gene:
                fp.write(f"===== {gene_name} =====\n")
                fp.write("\n".join(lines))
                fp.write("\n\n")

    printv(
        f"{input_folder}: {loci_containing_bad_regions} ambiguous loci found. "
        f"{len(kicked_coverage)} genes kicked due to low coverage. "
        f"Kicked {kicked_sequences} sequences total.",
        args.verbose,
    )

    if args.debug:
        makedirs(log_dir, exist_ok=True)
        with open(path.join(log_dir, "resolve_regions.txt"), "w") as f:
            f.write("Gene,Cut-Indices,Consensus Sequence\n")
            f.write("\n".join(log_output))
        with open(path.join(log_dir, "resolve_genes.txt"), "w") as f:
            f.write(f"{len(kicked_no_resolve)} gene(s) kicked due to no seqs with resolution:\n")
            f.write("\n".join(kicked_no_resolve))
            f.write("\n\n")
            f.write(f"{len(kicked_coverage)} gene(s) kicked due to low coverage:\n")
            f.write("\n".join(kicked_coverage))
            f.write("\n\n")
            f.write(f"{len(has_resolution)} gene(s) with resolution and ambig:\n")
            f.write("\n".join(has_resolution))
            f.write("\n\n")
            f.write(f"{len(no_ambig)} gene(s) resolve with no ambig:\n")
            f.write("\n".join(no_ambig))
            f.write("\n\n")

    printv(f"Done! Took {timer.differential():.2f} seconds", args.verbose)
    if not genes:
        printv("WARNING: No genes in output.", args.verbose, 0)
        return True, True
    return True


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre resolve")
