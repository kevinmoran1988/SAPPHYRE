from isal import igzip as isal_gzip
import time
from collections import defaultdict
from functools import partial
from itertools import combinations
from multiprocessing import get_context
from os import listdir, makedirs, path
from pathlib import Path
from shutil import rmtree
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
from ..utils.directional_cluster.core import set_wall_info
from ..utils.directional_cluster import (
    cluster_gene,
    enable_cluster_debug,
    take_cluster_debug_log,
)
# After directional_cluster, whose Pass 2 swap imports alt_splice_cluster.
from ..utils.alt_splice_cluster import (
    enable_alt_splice_debug, set_approved_joins, set_read_through_context, take_alt_splice_log, take_deferred_joins,
)

from ..utils.common import log_worker_errors, run_root, to_percent
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import log_step, logerr, logv, reset_lap
from ..utils.split_calc import build_ref_columns, calculate_split, cluster_row_metrics, conserved_ref_columns, is_module_pair, residue_runs

# ---- Debug logging for genome_resolve ----
_log_file = None

# Genome-wide GFF map, shared with resolve workers via the Pool initializer
# instead of being pickled into every per-gene task tuple. It can hold 1e5-1e6
# entries; starmap would otherwise re-serialise the whole map once per gene.
_RESOLVE_GFF_DATA = None
# genome and record spans (name -> scaffold, start, end, strand) for Pass 2's read-through check
_RESOLVE_GENOME = None
_RESOLVE_LOCS = None
_RESOLVE_LAST = (None, {})   # (input folder, {gene file: result}) of the last run, for a run on some genes only
_RESOLVE_APPROVED = frozenset()   # (gene, candidate node, kept node) joins from scaffold_recheck


def _resolve_pool_init(node_to_gff_data):
    """Pool initializer: publish the shared GFF map to each worker once."""
    global _RESOLVE_GFF_DATA
    _RESOLVE_GFF_DATA = node_to_gff_data


def _close_debug_log():
    """Close this process's resolve_debug.log handle, if open."""
    global _log_file
    if _log_file is not None:
        _log_file.close()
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
    start, stop = find_index_pair(consensus, "X")
    i = consensus.find(ambig_char, start, stop)
    while i >= 0:
        x_indices.append(i)
        i = consensus.find(ambig_char, i + 1, stop)
    return _first_group(x_indices, min_ambiguous, max_distance)


def _first_group(x_indices, min_ambiguous, max_distance=18):
    """(start, end) of the first run of min_ambiguous or more columns, each within max_distance of the one before,
    or (None, None)."""
    current_group = []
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


def _may_have_region(sequences, spans, threshold, min_ambiguous):
    """False when the consensus of sequences cannot hold an ambiguous region (check_covered_bad_regions), told from the
    columns two or more of them span (spans: first and past-last data column of each): only there can no letter pass
    threshold. True: build the consensus and look."""
    unsettled = []
    edges = sorted({e for span in spans for e in span})
    for a, b in zip(edges, edges[1:]):
        rows = [seq[a:b] for seq, (start, end) in zip(sequences, spans) if start <= a and b <= end]
        if len(rows) < 2 or rows.count(rows[0]) == len(rows):
            continue
        most = threshold * len(rows)
        for i, chars in enumerate(zip(*rows), a):
            n = chars.count(chars[0])
            if n < len(chars) and max(n, *map(chars.count, chars[1:])) <= most:
                unsettled.append(i)
    return _first_group(unsettled, min_ambiguous)[0] is not None


class NODE(Struct):
    header: str
    frame: int
    sequence: str
    nt_sequence: str
    start: int
    end: int
    children: list


def drop_duplicate_rows(csv_rows):
    """Rows of one group holding the same records after resolve: keep the unsuffixed row, else
    the lowest suffix; a group's BASE left alone loses its label. Returns (rows, [(dropped, kept)])."""
    def rank(ci):
        suffix = ci.split("_", 1)[1] if "_" in ci else ""
        return (0, 0) if not suffix else (1, int(suffix)) if suffix.isdigit() else (2, 0)

    parsed = [line.split(",") for line in csv_rows]
    keep_for = {}
    for fields in sorted((f for f in parsed if len(f) > 5), key=lambda f: rank(f[1])):
        key = (fields[0], fields[1].split("_")[0],
               frozenset(n.strip() for n in fields[5].split(";") if n.strip()))
        keep_for.setdefault(key, fields[1])
    out, dropped, left = [], [], {}
    for fields in parsed:
        if len(fields) > 5:
            key = (fields[0], fields[1].split("_")[0],
                   frozenset(n.strip() for n in fields[5].split(";") if n.strip()))
            if keep_for[key] != fields[1]:
                dropped.append((fields[1], keep_for[key]))
                continue
            left.setdefault((fields[0], fields[1].split("_")[0]), []).append(fields)
        out.append(fields)
    for rows in left.values():
        if len(rows) == 1 and len(rows[0]) > 7 and rows[0][7] == "BASE":
            rows[0][7] = ""
    return [",".join(f) for f in out], dropped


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
        out = bytearray(sequence, "latin-1")
        for i in cols:
            out[3 * i:3 * i + 3] = b"---"
        return out.decode("latin-1")

    n = len(sequence)
    cols = [i for i in cols if 0 <= i < n]
    if not cols:
        return sequence
    out = bytearray(sequence, "latin-1")
    for i in cols:
        out[i] = 45  # "-"
    return out.decode("latin-1")


# byte -> 1 for data, 0 for a gap; and byte -> 1 for a gap, 0 for data
_DATA_BYTE = bytes(0 if c == ord("-") else 1 for c in range(256))
_GAP_BYTE = bytes(1 if c == ord("-") else 0 for c in range(256))


def get_coverage(aa_seqs, ref_avg_len):
    """Return fraction of MSA columns with data relative to ref_avg_len."""
    # one byte per column, 1 where the row has data; OR the rows and count the set bits
    n = len(aa_seqs[0])
    mask = 0
    for seq in aa_seqs:
        mask |= int.from_bytes(seq[:n].encode("latin-1").translate(_DATA_BYTE), "big")
    return mask.bit_count() / ref_avg_len


def _non_gap_codons(seq):
    """Codons of seq (a partial last one included) that are not '---'."""
    if not seq:
        return 0
    b = seq.encode("latin-1").translate(_GAP_BYTE)
    phases = [b[p::3] for p in range(3)]
    n = len(phases[0])
    gap_codons = (int.from_bytes(phases[0], "big") & int.from_bytes(phases[1].ljust(n, b"\0"), "big")
                  & int.from_bytes(phases[2].ljust(n, b"\0"), "big"))
    return n - gap_codons.bit_count()


def count_trimmed_codons(raw_seq, final_seq):
    """Return (left_trim, right_trim) codon counts, or None if fully gapped.

    A codon is "---" exactly when all three of its characters are gaps, so the
    first non-gap character sits in codon ``pos // 3``. That lets lstrip/rstrip
    locate the kept range in C instead of materialising a codon list for the
    whole sequence -- only the trimmed head and tail are ever sliced.
    """
    kept = final_seq.lstrip("-")
    if not kept:
        return None
    first_kept = (len(final_seq) - len(kept)) // 3
    last_kept = (len(final_seq.rstrip("-")) - 1) // 3

    left_trim = _non_gap_codons(raw_seq[: 3 * first_kept])
    right_trim = _non_gap_codons(raw_seq[3 * (last_kept + 1):])
    return left_trim, right_trim


def _split_trims(prev_node, node, overlap, ref_consensus):
    """(split column, prev columns to cut, node columns to cut) for one overlapping pair."""
    # Roles from the current spans (an earlier split can reorder them); a shared
    # start keeps the pair's order.
    ov_start, ov_end = overlap
    node_left = node.start < prev_node.start
    left, right = (node, prev_node) if node_left else (prev_node, node)
    k = calculate_split(left.sequence, right.sequence, ov_start, ov_end, ref_consensus)
    # Trim inside the overlap only: a record containing the other keeps its flanks.
    left_cut, right_cut = set(range(k, ov_end)), set(range(ov_start, k))
    return (k, right_cut, left_cut) if node_left else (k, left_cut, right_cut)


def _is_module_pair(node_a, node_b, node_to_gff_data, min_size_ratio=0.75):
    """Thin wrapper around the shared ``is_module_pair`` util."""
    name_a = node_a.header.split("|")[3]
    name_b = node_b.header.split("|")[3]
    gff_a = node_to_gff_data.get(name_a)
    gff_b = node_to_gff_data.get(name_b)
    if gff_a is None or gff_b is None:
        return False
    parent_a, gpos_a, _strand_a = gff_a
    parent_b, gpos_b, _strand_b = gff_b
    return is_module_pair(
        node_a.sequence, node_b.sequence,
        parent_a, gpos_a, parent_b, gpos_b,
        min_size_ratio=min_size_ratio,
    )


@log_worker_errors
def log_resolved_consensus(*args, debug=False, log_dir=None):
    """Resolve one gene; at -dd also return its buffered alt-splice log (per-host rejections at -ddd)."""
    enable_alt_splice_debug(debug)
    gene = args[0].split(".aa.fa")[0]
    set_approved_joins((c, k) for g, c, k in _RESOLVE_APPROVED if g == gene)
    try:
        result = _resolve_gene(*args, debug=debug, log_dir=log_dir)
    finally:
        alt_log = take_alt_splice_log()
        enable_alt_splice_debug(0)
    return (*result, alt_log, take_deferred_joins())


def _resolve_gene(
    gene, input_path, output_path, compress,
    resolve_region_overlap, resolve_consensus,
    resolve_minimum_ambig,
    debug=False, log_dir=None,
):
    """Resolve ambiguous regions using consensus over cluster members."""
    global _log_file
    # Shared genome-wide GFF map, published once via the Pool initializer
    # (or set directly on the serial path) rather than pickled per task.
    node_to_gff_data = _RESOLVE_GFF_DATA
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
        logerr(f"[genome_resolve] Failed to parse AA fasta for gene '{gene}'")
        return ([], False, gene, False, None, 0, [], {}, set(), take_cluster_debug_log())

    ref_lens = []
    aa_nodes = []
    ref_only_seqs: list = []
    for header, seq in raw_aa:
        if header.endswith("."):
            ref_lens.append(bp_count(seq))
            ref_only_seqs.append(seq)
            continue

        try:
            frame = int(header.split("|")[4])
        except (ValueError, IndexError):
            logerr(f"[genome_resolve] Could not parse frame from header '{header}' in gene '{gene}'")
            continue
        aa_nodes.append(NODE(
            header, frame,
            seq, None, *find_index_pair(seq, "-"), [],
        ))

    ref_avg_len = sum(ref_lens) / len(ref_lens)
    ref_consensus = build_ref_columns(ref_only_seqs)
    reference_cluster_data = conserved_ref_columns(ref_consensus)
    kicked_headers = set()

    try:
        raw_sequences = {
            header: seq
            for header, seq in parse_fasta(str(nt_in))
        }
    except (ValueError, OSError):
        logerr(f"[genome_resolve] Failed to parse NT fasta for gene '{gene}'")
        return ([], False, gene, False, None, 0, [], {}, set(), take_cluster_debug_log())
    for node in aa_nodes:
        node.nt_sequence = raw_sequences[node.header]

    candidates = [
        (node.header, node.frame, node.sequence)
        for node in aa_nodes
        if node.header not in kicked_headers
    ]

    alignment_len = len(aa_nodes[0].sequence) if aa_nodes else 0
    if _RESOLVE_GENOME is not None:
        rt = {}
        for node in aa_nodes:
            name = node.header.split("|")[3]
            loc = _RESOLVE_LOCS.get(name.replace("NODE_", ""))
            if loc is not None:
                runs = residue_runs(node.sequence)
                rt[name] = ([i for a, b in runs for i in range(a, b)],
                            "".join(node.nt_sequence[3 * a:3 * b] for a, b in runs).upper(), loc)
        set_read_through_context(rt, _RESOLVE_GENOME)
    _t_cluster_gene = time.perf_counter()
    try:
        cluster_results, _, cluster_csv_data = cluster_gene(
            gene.removesuffix(".gz"), candidates, node_to_gff_data, reference_cluster_data,
            median(ref_lens), alignment_len, output_csv=True,
            ref_columns=ref_consensus,
            # final walk only: the BLOSUM filter's walk (blosum.py) keeps the old rewind
            jump_rewind=True,
        )
    finally:
        set_read_through_context(None, None)
    _dt_cluster_gene = time.perf_counter() - _t_cluster_gene
    cluster_sets = [cr.node_set for cr in cluster_results]

    _dbg("[%s] cluster_gene took %.4fs (%d candidates -> %d clusters)",
         gene, _dt_cluster_gene, len(candidates), len(cluster_sets))
    for ci, cs in enumerate(cluster_sets):
        node_names = sorted(n for n in cs)
        _dbg("  cluster %d: %d nodes: %s", ci, len(cs), "; ".join(node_names))

    # Two halves of one module that were found reading through the intron between them: cut the intron columns, so the
    # halves meet at the splice sites instead of overlapping
    read_through = {n: cols for cr in cluster_results for n, cols in cr.read_through.items()}
    for node in aa_nodes:
        cols = read_through.get(node.header.split("|")[3])
        if cols:
            _dbg("[%s] read_through_trim %s: %d cols", gene, node.header.split("|")[3], len(cols))
            node.sequence = del_cols(node.sequence, cols)
            node.nt_sequence = del_cols(node.nt_sequence, cols, True)
            x_positions[node.header].update(cols)

    for node in aa_nodes:
        node.start, node.end = find_index_pair(node.sequence, "-")

    # Pre-build lookup: cluster node name -> node object.
    # cluster_set keys are header.split("|")[3] (e.g. "12345").
    _node_by_cluster_name = {}
    for node in aa_nodes:
        _node_by_cluster_name[node.header.split("|")[3]] = node



    # Build set of non-representative module members so the resolve
    # loop only processes shared exons + one rep per module slot.
    # The rep's trim window is propagated to other members afterward
    # (see module trim propagation below).  Without this exclusion,
    # all N module variants end up in aa_subset and the shared exon
    # gets resolved against each one individually, stripping columns
    # until the module members are destroyed.
    #
    # Slot ordering is gpos-driven (see _build_module_slots in
    # directional_cluster), so element [0] is the representative.
    _module_non_reps = set()  # full NODE_... names to exclude
    for cr in cluster_results:
        for slot_node_names in cr.module_slots:
            for nn in slot_node_names[1:]:
                _module_non_reps.add(nn)

    # Single pass over all clusters.  Genome mode does not need
    # iterative resolution: each pairwise overlap has a deterministic
    # split based on BLOSUM score against the reference consensus.
    had_region = False
    last_sequences = []
    nt_spans = {}  # header -> (nt sequence, its data span), good while the node keeps that sequence

    def nt_span(node):
        known = nt_spans.get(node.header)
        if known is None or known[0] is not node.nt_sequence:
            known = nt_spans[node.header] = node.nt_sequence, find_index_pair(node.nt_sequence, "-")
        return known[1]

    def consensus_of(sequences):
        return convert_consensus(sequences, dumb_consensus(sequences, resolve_consensus, 0)) if sequences else ""

    _t_resolve_start = time.perf_counter()

    for cluster_set in cluster_sets:
        # Exclude non-representative module members; only the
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
            and name not in _module_non_reps
        ]

        sequences = [node.nt_sequence for node in aa_subset]
        if not sequences:
            continue

        last_sequences = sequences
        if not _may_have_region(sequences, [nt_span(node) for node in aa_subset], resolve_consensus, resolve_minimum_ambig):
            continue

        consensus_seq = consensus_of(sequences)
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

        log_output.append(
            f">{gene}_ambig_{region_start}:{region_end}\n{consensus_seq}"
        )

        aa_subset.sort(key=lambda node: node.start)
        for prev_node, node in combinations(aa_subset, 2):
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

            # Skip module exon pairs; their ambiguity is real isoform variation
            if _is_module_pair(prev_node, node, node_to_gff_data):
                _dbg("[%s] module_pair SKIP: %s vs %s", gene, prev_name, node_name)
                continue

            # Diagnostic data feeds _dbg only; skip the O(L) builds when
            # the log is disabled.
            if _log_file is not None:
                prev_data = len([c for c in prev_node.sequence if c != "-"])
                node_data = len([c for c in node.sequence if c != "-"])
                _dbg("[%s] RESOLVE: %s (%d cols, MSA %d-%d) vs %s (%d cols, MSA %d-%d) "
                     "overlap=(%d-%d)",
                     gene, prev_name, prev_data, prev_node.start, prev_node.end,
                     node_name, node_data, node.start, node.end,
                     overlapping_coords[0], overlapping_coords[1])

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
                        _dbg("  module_pair FAILED: parent=%s/%s gdist=%d size_ratio=%.3f "
                             "ov/smaller=%.3f (need size>=0.8 and ov>=0.8)",
                             gff_prev[0], gff_node[0],
                             abs(gff_prev[1] - gff_node[1]),
                             sr, ov_ratio)

            resolve_index, prev_positions, node_positions = _split_trims(
                prev_node, node, overlapping_coords, ref_consensus,
            )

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

    # ---- Module trim propagation ----
    # The resolve loop only processes nodes in cluster_sets (post-eviction).
    # Evicted module members pass through untrimmed. Propagate the
    # representative's trim window to all module slot members.
    has_modules = any(cr.module_slots for cr in cluster_results)
    if has_modules:
        node_lookup = {
            node.header.split("|")[3]: node
            for node in aa_nodes
            if node.header not in kicked_headers
        }

        for cr in cluster_results:
            for slot_node_names in cr.module_slots:
                if not slot_node_names:
                    continue
                rep_name = slot_node_names[0]
                rep_node = node_lookup.get(rep_name)
                other_nodes = slot_node_names[1:]

                if rep_node is None or not other_nodes:
                    continue

                # The representative variant may be split into tile-records --
                # one exon aligned across an internal gap (e.g. 852-903 + 918-969
                # for the same variant). Taking the window from a single tile
                # trims every alternative down to that half-exon and kicks the
                # partner tile. Widen the window to the union of the rep and its
                # tile-partners: slot members whose columns are (near-)disjoint
                # from the rep -- each keeps more unique columns than they share
                # (the _tiling_pair relation) -- versus a competing alternative
                # whose columns mostly overlap the rep's.
                rep_cols = {i for a, b in residue_runs(rep_node.sequence) for i in range(a, b)}
                rep_start, rep_end = rep_node.start, rep_node.end
                n_tiles = 0
                for other_name in other_nodes:
                    tile = node_lookup.get(other_name)
                    if tile is None or tile.header in kicked_headers:
                        continue
                    oc = {i for a, b in residue_runs(tile.sequence) for i in range(a, b)}
                    if not oc:
                        continue
                    ov = len(rep_cols & oc)
                    if min(len(rep_cols) - ov, len(oc) - ov) > ov:
                        rep_start = min(rep_start, tile.start)
                        rep_end = max(rep_end, tile.end)
                        n_tiles += 1
                _dbg("[%s] module_trim: rep=%s window=%d-%d (rep + %d tile-partner(s)), "
                     "propagating to %d members",
                     gene, rep_node.header.split("|")[3],
                     rep_start, rep_end, n_tiles, len(other_nodes))

                for other_name in other_nodes:
                    other_node = node_lookup.get(other_name)
                    if other_node is None or other_node.header in kicked_headers:
                        continue

                    # Trim columns outside the rep's window.
                    trim_positions = set()
                    for col in range(other_node.start, min(other_node.end, rep_start)):
                        trim_positions.add(col)
                    for col in range(max(other_node.start, rep_end), other_node.end):
                        trim_positions.add(col)

                    if not trim_positions:
                        continue

                    _dbg("  module_trim %s: trimming %d cols outside [%d,%d)",
                         other_name, len(trim_positions), rep_start, rep_end)

                    other_node.sequence = del_cols(other_node.sequence, trim_positions)
                    other_node.nt_sequence = del_cols(other_node.nt_sequence, trim_positions, True)
                    other_node.start, other_node.end = find_index_pair(other_node.sequence, "-")
                    x_positions[other_node.header].update(trim_positions)

                    remaining = len(other_node.sequence) - other_node.sequence.count("-")
                    if remaining < 10:
                        _dbg("  KICKED %s: only %d AA remaining after module trim",
                             other_name, remaining)
                        kicked_headers.add(other_node.header)
    # ---- end module trim propagation ----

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
            fields = csv_line.split(",", 6)
            raw_nodes = [n.strip() for n in fields[5].split("; ") if n.strip()]
            surviving = [n for n in raw_nodes if n not in kicked_nodes]
            if not surviving:
                _dbg("  CSV row %s: ALL nodes kicked, dropping row", fields[1])
                continue
            removed = [n for n in raw_nodes if n in kicked_nodes]
            if removed:
                _dbg("  CSV row %s: removed %s, kept %d/%d",
                     fields[1], "; ".join(removed), len(surviving), len(raw_nodes))
            fields[2] = str(len(surviving))
            fields[5] = "; ".join(surviving)
            filtered_csv_data.append(",".join(fields))
        cluster_csv_data = filtered_csv_data

    if cluster_csv_data:
        cluster_csv_data, dropped = drop_duplicate_rows(cluster_csv_data)
        for row, kept in dropped:
            _dbg("  CSV row %s duplicates %s after resolve, dropped", row, kept)

    # cluster_gene stamps one whole-cluster coverage/ambiguity onto every
    # isoform row; recompute fields[3] (coverage) and fields[4] (ambiguity
    # fraction) per row from each row's own surviving nodes, using the
    # POST-split AA (seam columns the split trimmed are masked, so the metrics
    # reflect the resolved boundaries, not the pre-split overlaps).
    if cluster_csv_data:
        _med_ref = median(ref_lens)
        # Post-split AA per cluster name: same seam masking the output applies.
        _post_aa_by_name = {
            header.split("|")[3]: del_cols(seq, x_positions[header])
            for header, seq in raw_aa
            if not header.endswith(".")
        }
        recomputed_csv = []
        for csv_line in cluster_csv_data:
            fields = csv_line.split(",", 6)
            if len(fields) < 6:
                recomputed_csv.append(csv_line)
                continue
            names = [n.strip() for n in fields[5].split("; ") if n.strip()]
            subset = [_post_aa_by_name[n] for n in names if n in _post_aa_by_name]
            metrics = cluster_row_metrics(subset, reference_cluster_data, _med_ref)
            if metrics is not None:
                cov, _amb_pos, amb_frac = metrics
                fields[3] = "0" if round(cov, 4) == 0 else f"{cov:.4f}"
                fields[4] = "0" if round(amb_frac, 4) == 0 else f"{amb_frac:.4f}"
            recomputed_csv.append(",".join(fields))
        cluster_csv_data = recomputed_csv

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
                f">{gene}_kicked_coverage_{gene_coverage}_of_0.4\n{consensus_of(last_sequences)}"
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


def main(args, sub_dir, approved=frozenset()):
    """Run the genome resolve entry point. approved: joins scaffold_recheck lets past the kept-share rule; only their
    genes are resolved again, the other genes keep the last run's result and files."""
    global _RESOLVE_APPROVED, _RESOLVE_LAST
    _RESOLVE_APPROVED = frozenset(approved)
    reset_lap()

    resolve_consensus = to_percent(args.resolve_consensus, "resolve_consensus")
    resolve_region_overlap = to_percent(args.resolve_region_overlap, "resolve_region_overlap")

    folder = args.INPUT
    orthoset_root = Path(run_root(folder, args.orthoset))
    input_folder = Path(orthoset_root, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(orthoset_root, sub_dir)

    output_folder = Path(orthoset_root, "outlier", "resolve")
    output_aa_folder = output_folder / "aa"
    output_nt_folder = output_folder / "nt"

    makedirs(str(output_aa_folder), exist_ok=True)
    makedirs(str(output_nt_folder), exist_ok=True)

    aa_input = input_folder / "aa"
    compress = args.compress

    # Find the best upstream GFF: input folder > blosum > column_cull > base coords
    node_to_gff_data = {}
    locs = {}
    wall_info = {}
    coords_dir = Path(orthoset_root, "coords")
    expected_gff_path = None
    for search_dir, pattern in [
        (input_folder, "*_coords.gff"),
        (Path(orthoset_root, "outlier", "blosum"), "*_coords.gff"),
        (coords_dir, f"{args.orthoset}_flexcull_coords.gff"),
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
                locs[name] = parent, start, int(fields[4]), strand
                g = re.search(r"Parent=([^;]+)", fields[8])
                try:
                    sc = float(fields[5])
                except ValueError:
                    sc = None
                wall_info[name] = (g.group(1) if g else None, sc)

    set_wall_info(wall_info)
    global _RESOLVE_GENOME, _RESOLVE_LOCS
    if path.isdir(path.join(folder, "sequences", "nt")):
        from .exonfill_stage import DbGenome
        _RESOLVE_GENOME, _RESOLVE_LOCS = DbGenome(folder), locs
    genes = [fasta for fasta in listdir(aa_input) if ".fa" in fasta]

    _debug = getattr(args, "debug", False)
    log_dir = path.join(str(orthoset_root), "logs")
    if _debug:
        makedirs(log_dir, exist_ok=True)
        # Truncate the log files at start of run
        if not approved:
            with open(path.join(log_dir, "resolve_debug.log"), "w"):
                pass
        with open(path.join(log_dir, "cluster_debug.log"), "w"):
            pass
    # Per-gene files from the old global alt-splice log, which later stages overwrote.
    rmtree(path.join(log_dir, "alt_splice"), ignore_errors=True)

    arguments = [
        (
            gene, input_folder, output_folder, compress,
            resolve_region_overlap, resolve_consensus,
            args.resolve_min_ambig,
        )
        for gene in genes
    ]
    known = _RESOLVE_LAST[1] if approved and _RESOLVE_LAST[0] == str(input_folder) else {}
    again = {g for g, _, _ in _RESOLVE_APPROVED}
    known = {gene: r for gene, r in known.items() if gene.split(".aa.fa")[0] not in again}
    todo = [arg for arg in arguments if arg[0] not in known]
    if known:
        # nothing of a gene's first result may stay
        for gene, *_ in todo:
            for old in (output_aa_folder / gene, output_nt_folder / gene.replace(".aa.", ".nt.")):
                for p in (old, old.with_name(old.name.removesuffix(".gz")), old.with_name(old.name + ".gz")):
                    p.unlink(missing_ok=True)
    worker = partial(log_resolved_consensus, debug=_debug, log_dir=log_dir)

    # Publish the shared GFF map once: the serial path reads this global, and
    # forked workers inherit it through the initializer rather than pickling a
    # copy per job. Pinned to fork -- the bare constructor is forkserver from
    # Python 3.14 on, which would pickle the map into every worker.
    _resolve_pool_init(node_to_gff_data)
    try:
        if args.processes > 1:
            with get_context("fork").Pool(
                args.processes,
                initializer=_resolve_pool_init,
                initargs=(node_to_gff_data,),
            ) as pool:
                results = pool.starmap(worker, todo)
        else:
            results = [worker(*arg) for arg in todo]
    finally:
        # The serial path opened it in this process; the next taxon logs to its own folder.
        _close_debug_log()

    known.update((arg[0], r) for arg, r in zip(todo, results))
    results = [known[arg[0]] for arg in arguments]
    _RESOLVE_LAST = (str(input_folder), known)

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
    alt_splice_by_gene = []
    deferred = []

    for gene_arg, result in zip(arguments, results):
        gene_name = gene_arg[0]
        (
            gene_log, gene_has_ambig, gene_has_no_resolution,
            gene_coverage_kick, gene_has_resolution, gene_kicked_seq,
            gene_csv_data, gene_trim_info, gene_kept_nodes,
            gene_cluster_debug, gene_alt_splice, gene_deferred,
        ) = result
        deferred.extend((gene_name.split(".aa.fa")[0], *d) for d in gene_deferred)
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
        if gene_alt_splice:
            alt_splice_by_gene.append((gene_name, gene_alt_splice))

    # Build GFF first so we know which nodes get dropped by trim collapse;
    # those nodes must also be stripped from the CSV to keep them in sync.
    gff_lines = []
    trim_dropped = set()
    have_gff = bool(expected_gff_path and path.exists(expected_gff_path) and kept_nodes)
    if have_gff:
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
                        trim_dropped.add(name)
                        continue
                    fields[3] = str(new_start)
                    fields[4] = str(new_end)

                gff_lines.append("\t".join(fields))

    if csv_log and trim_dropped:
        filtered = []
        for row in csv_log:
            fields = row.split(",")
            if len(fields) < 6:
                filtered.append(row)
                continue
            node_tokens = [t.strip() for t in fields[5].split("; ") if t.strip()]
            kept_tokens = [t for t in node_tokens if t not in trim_dropped]
            if not kept_tokens:
                continue
            if len(kept_tokens) != len(node_tokens):
                fields[5] = "; ".join(kept_tokens)
                fields[2] = str(len(kept_tokens))
                filtered.append(",".join(fields))
            else:
                filtered.append(row)
        csv_log = filtered

    # written even with no cluster left, as the later steps open it
    with output_folder.joinpath("resolve_clusters.csv").open("w") as csv_fp:
        csv_fp.write(
            "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
            "ambiguous_fraction,nodes_in_cluster,pseudogenic,isoform_type,pass2_group,group_primary,start_block,nested_imx\n"
        )
        csv_fp.write("\n".join(csv_log))

    if have_gff and gff_lines:
        resolve_gff_path = output_folder / f"{args.orthoset}_resolve_coords.gff"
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

    with open(output_folder / "resolve_deferred.tsv", "w") as fp:
        fp.writelines("%s\t%s\t%s\t%d\t%.3f\n" % d for d in deferred)

    if alt_splice_by_gene:
        with isal_gzip.open(path.join(log_dir, "alt_splice_resolve.log.gz"), "wt") as fp:
            for gene_name, lines in alt_splice_by_gene:
                fp.write(f"### {gene_name}\n")
                fp.write("\n".join(lines))
                fp.write("\n\n")

    logv(f"{input_folder}: {loci_containing_bad_regions} ambiguous loci found. "
        f"{len(kicked_coverage)} genes kicked due to low coverage. "
        f"Kicked {kicked_sequences} sequences total.")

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

    log_step("Done!", lap=True)
    if not genes:
        logv("WARNING: No genes in output.", level=0)
        return True, True
    return True


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre resolve")
