"""FlexCull: Trim and filter aligned sequences based on reference matching."""

from __future__ import annotations

from collections import Counter, defaultdict
from operator import itemgetter
import os
import re
from multiprocessing import get_context
from os import makedirs, path
from shutil import rmtree

from numpy import flatnonzero, frombuffer, uint8
from sapphyre_tools import (
    CullTables,
    find_index_pair,
    join_triplets_with_exclusions_many,
    join_with_exclusions,
)
from .utils.blosum62 import BLOSUM62
from .utils.common import get_orthoset, log_worker_errors, run_root
from .utils.checkpoint import clear_seal, ensure_available, seal
from wrap_rocks import RocksDB

from .utils.split_calc import build_ref_columns, conserved_ref_columns
from .utils.core import log_step, logerr, logv
from .utils.parsers import parse_fasta_file, write_fasta

FASTA_EXTENSIONS = {"fa", "gz", "fq", "fastq", "fasta"}


def _write_lines(out_path, lines):
    """Write a list of strings to a file."""
    with open(out_path, "w") as handle:
        handle.writelines(lines)


def _sorted_gene_inputs(aa_path):
    """Return gene input filenames sorted by descending file size."""
    file_inputs = []
    with os.scandir(aa_path) as entries:
        for entry in entries:
            if entry.is_file() and entry.name.split(".")[-1] in FASTA_EXTENSIONS:
                file_inputs.append((entry.name, entry.stat().st_size))
    file_inputs.sort(key=lambda x: x[1], reverse=True)
    return [name for name, _ in file_inputs]


def _blosum_mode_threshold(strictness):
    """Translate BLOSUM strictness mode to a score threshold."""
    if strictness == "lax":
        return -1
    if strictness == "strict":
        return 0
    return 999999


def _extract_node_id(header):
    """Extract the numeric node identifier from a FASTA header."""
    return header.split("|")[3]

def align_col_removal(raw_fed_sequences, positions_to_keep):
    """Remove columns from NT sequences based on AA positions to keep."""
    # Kept columns come in long consecutive runs (only all-gap columns are
    # dropped), so each row is a few slices rather than a join per position.
    slices = []
    for position in positions_to_keep:
        start = position * 3
        if slices and slices[-1][1] == start:
            slices[-1][1] = start + 3
        else:
            slices.append([start, start + 3])
    slices = [slice(start, end) for start, end in slices]
    return [
        (header, "".join([sequence[part] for part in slices]))
        for header, sequence in raw_fed_sequences
    ]


DASH_ORD = ord("-")


def delete_empty_columns(raw_fed_sequences, verbose):
    """Remove columns that are 100% gaps. Returns (filtered_seqs, positions_to_keep)."""
    result = []
    positions_to_keep = []
    sequences = [x[1] for x in raw_fed_sequences]
    if sequences:
        sequence_length = len(sequences[0])

        # A rectangular block transposes into uint8, so occupancy is one
        # column-wise any() and the rebuild a column slice. Ragged input keeps
        # the original path, which reports per-record length mismatches.
        if len({len(seq) for seq in sequences}) == 1:
            block = frombuffer("".join(sequences).encode(), dtype=uint8).reshape(
                len(sequences), sequence_length,
            )
            occupied = (block != DASH_ORD).any(axis=0)
            positions_to_keep = flatnonzero(occupied).tolist()
            if len(positions_to_keep) == sequence_length:
                return list(raw_fed_sequences), positions_to_keep
            return [
                (header, row.tobytes().decode())
                for (header, _), row in zip(raw_fed_sequences, block[:, occupied])
            ], positions_to_keep

        for i in range(sequence_length):
            if any(seq[i] != "-" for seq in sequences):
                positions_to_keep.append(i)

        if len(positions_to_keep) == sequence_length:
            # No columns removed: filtered == seq for any full-length sequence.
            for header, seq in raw_fed_sequences:
                if len(seq) == sequence_length:
                    result.append((header, seq))
                    continue
                try:
                    filtered = "".join([seq[x] for x in positions_to_keep])
                except IndexError:
                    if verbose:
                        print(f"WARNING: Sequence length mismatch: {header}")
                    continue
                result.append((header, filtered))
        elif positions_to_keep:
            getter = itemgetter(*positions_to_keep)
            single = len(positions_to_keep) == 1
            for header, seq in raw_fed_sequences:
                try:
                    picked = getter(seq)
                    filtered = picked if single else "".join(picked)
                except IndexError:
                    if verbose:
                        print(f"WARNING: Sequence length mismatch: {header}")
                    continue
                result.append((header, filtered))
        else:
            for header, seq in raw_fed_sequences:
                result.append((header, ""))

    return result, positions_to_keep


def folder_check(output_target_path):
    """Reset and create aa/nt output subdirectories."""
    for sub in ("aa", "nt"):
        p = path.join(output_target_path, sub)
        rmtree(p, ignore_errors=True)
        makedirs(p, exist_ok=True)


def trim_around(
    starting_index, lower_limit, upper_limit, sequence,
    amt_matches, mismatches, all_dashes_by_index,
    character_at_each_pos, gap_present_threshold,
):
    """Trim from starting index outward, returning the range of the kept slice.

    Scans right then left from starting_index, stopping once amt_matches
    consecutive reference-matching positions are found.
    """
    offset = amt_matches + 1
    cull_end = upper_limit
    seq = sequence
    all_dashes = all_dashes_by_index
    char_at = character_at_each_pos
    gap_thresh = gap_present_threshold

    # Trim to the right
    for i in range(starting_index, len(seq) - 1):
        skip_first = 0
        char = seq[i]
        mismatch = mismatches

        if i == upper_limit - offset:
            break
        if char == "-" or all_dashes[i]:
            continue

        if char not in char_at[i]:
            skip_first = 1
            mismatch -= 1
        if mismatch < 0:
            continue

        pass_all = True
        checks = amt_matches - 1
        match_i = 1

        while checks > 0:
            if i + match_i >= upper_limit:
                pass_all = False
                break
            next_char = seq[i + match_i]
            if next_char == "-":
                if gap_thresh[i + match_i]:
                    pass_all = False
                    break
                match_i += 1
            elif next_char not in char_at[i + match_i]:
                mismatch -= 1
                if mismatch < 0:
                    pass_all = False
                    break
                match_i += 1
                checks -= 1
            else:
                match_i += 1
                checks -= 1

        if pass_all:
            cull_end = i + skip_first
            break

    cull_start = starting_index

    # Trim to the left
    for i in range(starting_index - 1, -1, -1):
        mismatch = mismatches
        skip_last = 0
        char = seq[i]

        if i < lower_limit + offset:
            break
        if char == "-" or all_dashes[i]:
            continue

        if char not in char_at[i]:
            skip_last += 1
            mismatch -= 1
        if mismatch < 0:
            continue

        pass_all = True
        checks = amt_matches - 1
        match_i = 1

        while checks > 0:
            if i - match_i < lower_limit:
                pass_all = False
                break
            prev_char = seq[i - match_i]
            if prev_char == "-":
                if gap_thresh[i - match_i]:
                    pass_all = False
                    break
                match_i += 1
            elif prev_char not in char_at[i - match_i]:
                mismatch -= 1
                if mismatch < 0:
                    pass_all = False
                    break
                match_i += 1
                checks -= 1
            else:
                match_i += 1
                checks -= 1

        if pass_all:
            cull_start = i - skip_last + 1
            break

    return range(cull_start, cull_end)


def get_data_difference(trim, ref):
    """Return the ratio trim/ref, handling zero edge cases."""
    if trim == 0:
        return 0.0
    if ref == 0:
        return 1.0
    return trim / ref


def process_refs(references, gap_threshold, column_cull_percent, mat):
    """Process references to build per-column lookup tables.

    Returns (blosum_at_each_pos, character_at_each_pos, gap_present_threshold,
    all_dashes_by_index, column_cull).
    """
    character_at_each_pos = defaultdict(list)
    blosum_at_each_pos = defaultdict(set)
    gap_present_threshold = {}
    column_cull = set()

    max_ref_length = max(len(seq) for _, seq in references)
    all_dashes_by_index = {i: True for i in range(max_ref_length)}

    for _, sequence in references:
        start, end = find_index_pair(sequence, "-")
        replaced = sequence.replace("*", "-")
        masked = "#" * start + replaced[start:end] + "#" * (len(replaced) - end)
        for i, char in enumerate(masked):
            character_at_each_pos[i].append(char)

    mat_get = mat.get
    blosum_cache = {}
    for i, chars in list(character_at_each_pos.items()):
        n = len(chars)
        dash_count = chars.count("-")
        hash_count = chars.count("#")
        gap_present = (dash_count + hash_count) / n
        internal_count = n - hash_count
        data_present = (1 - (dash_count / internal_count)) if internal_count > 0 else 0

        all_dashes_by_index[i] = gap_present >= 0.85
        gap_present_threshold[i] = data_present >= gap_threshold
        if data_present < column_cull_percent:
            column_cull.add(i * 3)

        char_set = set(chars)
        blosum_chars = set()
        for c in char_set:
            sub = blosum_cache.get(c)
            if sub is None:
                sub = frozenset(mat_get(c, {}))
                blosum_cache[c] = sub
            blosum_chars.update(sub)

        character_at_each_pos[i] = char_set | blosum_chars
        blosum_at_each_pos[i] = blosum_chars - char_set

    return blosum_at_each_pos, character_at_each_pos, gap_present_threshold, all_dashes_by_index, column_cull


def column_cull_seqs(this_seqs, column_cull, minimum_bp):
    """Cull weak columns and kick sequences below minimum bp.

    Returns (aa_out, kicks, this_column_cull).
    """
    aa_out = []
    kicks = []
    this_column_cull = set()

    for nt_i in column_cull:
        i = nt_i // 3
        this_sequence = Counter()
        internal_count = 0
        for _, seq, start, end in this_seqs:
            if start <= i <= end:
                internal_count += 1
                if seq[i] != "-":
                    this_sequence[seq[i]] += 1

        if sum(this_sequence.values()) >= 5:
            if this_sequence.most_common()[0][1] > internal_count / 3:
                continue
        this_column_cull.add(i * 3)

    if this_column_cull:
        for header, seq, _, _ in this_seqs:
            new_seq = join_with_exclusions(seq, this_column_cull)
            if len(new_seq) - new_seq.count("-") < minimum_bp:
                kicks.append(header)
                continue
            aa_out.append((header, new_seq))
    else:
        aa_out.extend((header, seq) for header, seq, _, _ in this_seqs)

    return aa_out, kicks, this_column_cull


def cull_codons(
    out_line, cull_start, cull_end, amt_matches, mismatches,
    all_dashes_by_index, character_at_each_pos, gap_present_threshold,
    gpt_prefix,
):
    """Trim around stop codons within the culled region.

    gpt_prefix is the per-gene prefix sum over gap_present_threshold, built
    once by the caller. Past its last column the sum stops growing, so indices
    beyond it clamp to the final entry.

    Returns (out_line, positions_to_trim, kick).
    """
    _gpt_limit = len(gpt_prefix) - 1

    positions_to_trim = set()
    codons = [i for i in range(cull_start, cull_end) if out_line[i] == "*"]
    kick = False

    non_trimmed_codons = [c for c in codons if c * 3 not in positions_to_trim]
    while non_trimmed_codons:
        i = non_trimmed_codons[len(non_trimmed_codons) // 2]

        positions = trim_around(
            i, cull_start, cull_end, out_line, amt_matches, mismatches,
            all_dashes_by_index, character_at_each_pos, gap_present_threshold,
        )
        for x in positions:
            positions_to_trim.add(x * 3)
            out_line[x] = "-"

        left_after = out_line[cull_start:i]
        right_after = out_line[i:cull_end]

        _at_i = gpt_prefix[i if i < _gpt_limit else _gpt_limit]
        left_ref_data = _at_i - gpt_prefix[
            cull_start if cull_start < _gpt_limit else _gpt_limit
        ]
        left_data = len(left_after) - left_after.count("-")
        right_ref_data = gpt_prefix[
            cull_end if cull_end < _gpt_limit else _gpt_limit
        ] - _at_i
        right_data = len(right_after) - right_after.count("-")

        def _highest_consecutive(segment, start_idx):
            highest = 0
            current = 0
            for ix, let in enumerate(segment, start_idx):
                if let == "-":
                    if not gap_present_threshold[ix]:
                        continue
                    highest = max(highest, current)
                    current = 0
                elif let in character_at_each_pos[ix]:
                    current += 1
            return max(highest, current)

        left_consec = _highest_consecutive(left_after, cull_start)
        right_consec = _highest_consecutive(right_after, i)

        if left_consec < 30 and get_data_difference(left_data, left_ref_data) < 0.55:
            for x in range(cull_start, i):
                positions_to_trim.add(x * 3)
                out_line[x] = "-"

        if right_consec < 30 and get_data_difference(right_data, right_ref_data) < 0.55:
            for x in range(i, cull_end):
                positions_to_trim.add(x * 3)
                out_line[x] = "-"

        non_trimmed_codons.remove(i)

    return out_line, positions_to_trim, kick




def align_to_aa_order(nt_out, aa_content):
    """Yield NT records in AA header order."""
    nt_out_map = dict(nt_out)
    for header, _ in aa_content:
        if header in nt_out_map:
            yield header, nt_out_map[header]


def _node_scaffolds(gff_path):
    """Node id -> scaffold from a coords GFF's Name= fields."""
    out = {}
    with open(gff_path) as fp:
        for line in fp:
            f = line.split("\t")
            if len(f) < 9 or line.startswith("#"):
                continue
            m = re.search(r"Name=([^;]+)", f[8])
            if m:
                for part in m.group(1).replace("%26%26", "&&").split("&&"):
                    if part.split("_")[0].isdigit():
                        out[int(part.split("_")[0])] = f[0]
    return out


def do_cluster(ids, ref_coords, id_chomp_distance=100, node_scaffold=None):
    """Cluster candidate IDs by genomic proximity with directional constraints.

    node_scaffold: node id -> scaffold; a cluster never crosses a scaffold end.
    Returns list of (start, end) tuples.
    """
    REQ_SEQ_COVERAGE = 0.5
    clusters = []
    ids.sort(key=lambda x: x[0])

    grouped_ids = defaultdict(list)
    for i, (child_index, seq_coords, start, end) in enumerate(ids):
        node_id = int(child_index.split("&&")[0].split("_")[0])
        grouped_ids[node_id].append((i, child_index, seq_coords, start, end))

    ids_ascending = sorted(grouped_ids.keys())

    def _make_entries(node_id, seq_list):
        return [
            (node_id, len(sc.intersection(ref_coords)) / len(ref_coords), idx)
            for idx, _, sc, _, _ in seq_list
        ]

    def _flush_cluster(cluster):
        if not cluster:
            return
        if len(cluster) >= 2:
            clusters.append((cluster[0][0], cluster[-1][0]))
        elif cluster[0][1] > REQ_SEQ_COVERAGE:
            clusters.append((cluster[0][0], cluster[0][0]))

    current_cluster = []
    current_index = None
    current_seqs = None
    current_direction = "bi"

    for node_id in ids_ascending:
        seq_list = grouped_ids[node_id]
        if not current_cluster:
            current_cluster = _make_entries(node_id, seq_list)
            current_index = node_id
            current_seqs = seq_list
            current_direction = "bi"
            continue

        passed = False
        passing_direction = None

        same_scaffold = (node_scaffold is None
                         or node_scaffold.get(node_id) == node_scaffold.get(current_index))
        if node_id - current_index <= id_chomp_distance and same_scaffold:
            for _, _, _, start, end in seq_list:
                for _, _, _, cs, ce in current_seqs:
                    if start == cs and end == ce:
                        this_dir = "bi"
                    elif start == cs:
                        this_dir = "forward" if end >= ce else "reverse"
                    else:
                        this_dir = "forward" if start >= cs else "reverse"

                    if current_direction == "bi" or this_dir == "bi" or this_dir == current_direction:
                        passing_direction = this_dir
                        passed = True
                        break
                if passed:
                    break

        if passed:
            current_cluster.extend(_make_entries(node_id, seq_list))
            current_index = node_id
            current_seqs = seq_list
            if passing_direction != "bi":
                current_direction = passing_direction
        else:
            _flush_cluster(current_cluster)
            current_cluster = _make_entries(node_id, seq_list)
            current_index = node_id
            current_seqs = seq_list
            current_direction = "bi"

    _flush_cluster(current_cluster)
    return clusters



# Set before the flexcull pool is forked so workers inherit the jobs rather
# than pulling every one through a manager process.
_FLEXCULL_JOBS = None
_FLEXCULL = None


def _flexcull_job(index):
    """Cull one gene. Runs in a forked flexcull worker."""
    return _FLEXCULL.do_gene(*_FLEXCULL_JOBS[index])


class Flexcull:
    def __init__(
        self, aa_path, nt_path, output_path, amt_matches, debug, bp,
        verbose, compress, gap_threshold, mismatches, column_cull_percent,
        filtered_mat, is_genome, keep_codons, blosum_max_percent, node_scaffold=None,
    ):
        self.aa_input = aa_path
        self.nt_input = nt_path
        self.output = output_path
        self.amt_matches = amt_matches
        self.debug = debug
        self.bp = bp
        self.verbosity = verbose
        self.compress = compress
        self.gap_threshold = gap_threshold
        self.mismatches = mismatches
        self.column_cull_percent = column_cull_percent
        self.filtered_mat = filtered_mat
        self.is_genome = is_genome
        self.keep_codons = keep_codons
        self.blosum_max_percent = blosum_max_percent
        self.node_scaffold = node_scaffold

    @log_worker_errors
    def do_gene(self, aa_file, is_ncg):
        """Run FlexCull on a single gene file."""
        gene_path = path.join(self.aa_input, aa_file)
        this_gene = aa_file.split(".")[0]

        logv(f"Doing: {this_gene}", level=2)
        references, candidates = parse_fasta_file(gene_path)

        culled_references = []

        if not references:
            logv(f"No references for {this_gene} after cull")
            return [], culled_references, [], {}

        (
            blosum_at_each_pos, character_at_each_pos,
            gap_present_threshold, all_dashes_by_index, column_cull,
        ) = process_refs(
            references, self.gap_threshold, self.column_cull_percent, self.filtered_mat
        )

        # Prefix sum over gap_present_threshold. It is fixed for the gene, so
        # build it here rather than rebuilding it inside every cull_codons call.
        gpt_limit = max(gap_present_threshold) + 1 if gap_present_threshold else 0
        gpt_prefix = [0] * (gpt_limit + 1)
        running_gpt = 0
        for _i in range(gpt_limit):
            running_gpt += 1 if gap_present_threshold.get(_i, False) else 0
            gpt_prefix[_i + 1] = running_gpt

        log = []
        codon_log = []
        ends = {}
        follow_through = {}
        offset = self.amt_matches + 1

        aa_out_path = path.join(self.output, "aa", aa_file.rstrip(".gz"))
        aa_out = references.copy()
        this_seqs = []
        kicks = []

        # Build cluster set for genome rescue
        flattened_set = set()
        if self.is_genome:
            ids = []
            for header, raw_sequence in candidates:
                start, end = find_index_pair(raw_sequence, "-")
                data_cols = {
                    i for i, let in enumerate(raw_sequence[start:end], start)
                    if let != "-"
                }
                ids.append((_extract_node_id(header), data_cols, start, end))

            ref_coords = conserved_ref_columns(
                build_ref_columns([sequence for _, sequence in references])
            )

            clusters = do_cluster(ids, ref_coords, node_scaffold=self.node_scaffold)
            if clusters:
                cluster_sets = [set(range(s, e + 1)) for s, e in clusters]
                flattened_set = set.union(*cluster_sets) if cluster_sets else set()

        culls = CullTables(
            character_at_each_pos, blosum_at_each_pos,
            all_dashes_by_index, gap_present_threshold,
        ).cull_many(
            [raw_sequence for _, raw_sequence in candidates], offset,
            self.amt_matches, self.mismatches, self.blosum_max_percent,
        )

        codon_cull = not self.is_genome and not is_ncg and not self.keep_codons

        for (header, raw_sequence), (cull_start, cull_end, kick) in zip(candidates, culls):
            node_id = _extract_node_id(header)
            if self.is_genome:
                # Match do_cluster's parse so the flattened_set membership test
                # below compares int-to-int. Genome-only: do_cluster already
                # int-parsed this same field for every candidate, so it cannot
                # raise here; in reads mode flattened_set is empty and node_id
                # is only used in that membership test, so leave it untouched.
                node_id = int(node_id.split("&&")[0].split("_")[0])
            sequence_length = len(raw_sequence)

            if not kick:
                out_line = "-" * cull_start + raw_sequence[cull_start:cull_end]
                out_line += "-" * (sequence_length - len(out_line))

                positions_to_trim = set()
                # cull_codons only changes a line with a stop inside the cull,
                # so the rest skip its list round trip.
                if codon_cull and "*" in raw_sequence[cull_start:cull_end]:
                    out_line, positions_to_trim, kick = cull_codons(
                        list(out_line), cull_start, cull_end, self.amt_matches,
                        self.mismatches, all_dashes_by_index,
                        character_at_each_pos, gap_present_threshold,
                        gpt_prefix,
                    )
                    out_line = "".join(out_line)
                data_length = cull_end - cull_start
                bp_after_cull = len(out_line) - out_line.count("-")

                if node_id in flattened_set or bp_after_cull >= self.bp:
                    follow_through[header] = (False, cull_start, cull_end, positions_to_trim)
                    this_seqs.append((header, out_line, *find_index_pair(out_line, "-")))

                    if self.debug:
                        rescued = " - Rescued" if node_id in flattened_set and bp_after_cull < self.bp else ""
                        removed_section = raw_sequence[:cull_start] + raw_sequence[cull_end:]
                        data_removed = len(removed_section) - removed_section.count("-")
                        log.append(
                            f"{this_gene},{header}{rescued},{cull_start},{cull_end},{data_length},{data_removed}\n"
                        )
                else:
                    follow_through[header] = True, 0, 0, []
                    if self.debug:
                        log.append(f"{this_gene},{header},Kicked,Minimum BP Not Met,{bp_after_cull},\n")

            if kick:
                follow_through[header] = True, 0, 0, []
                if self.debug:
                    log.append(f"{this_gene},{header},Kicked,Zero Data After Cull,0,\n")

        # Column cull and empty column removal
        if this_seqs:
            this_seqs, col_kicks, this_column_cull = column_cull_seqs(
                this_seqs, column_cull, self.bp
            )
            for header in col_kicks:
                follow_through[header] = True, 0, 0, []

            aa_out, aa_positions_to_keep = delete_empty_columns(aa_out + this_seqs, False)
            if len(aa_out) == len(references):
                return log, culled_references, codon_log, {}

            for kick_header in kicks:
                follow_through[kick_header] = True, 0, 0, []

            write_fasta(aa_out_path, aa_out, self.compress)

            nt_file_name = aa_file.replace(".aa.", ".nt.")
            gene_path = path.join(self.nt_input, nt_file_name)
            references_nt, candidates_nt = parse_fasta_file(gene_path)

            nt_out_path = path.join(self.output, "nt", nt_file_name.rstrip(".gz"))
            nt_out = references_nt.copy()

            kept_headers, kept_lines, kept_trims = [], [], []
            for header, sequence in candidates_nt:
                kick, cull_start, cull_end, positions_to_trim = follow_through[header]
                if not kick:
                    cull_start_adj = cull_start * 3
                    cull_end_adj = cull_end * 3
                    out_line = ("-" * cull_start_adj) + sequence[cull_start_adj:cull_end_adj]
                    out_line += "-" * (len(sequence) - len(out_line))
                    kept_headers.append(header)
                    kept_lines.append(out_line)
                    kept_trims.append(positions_to_trim)
            joined = join_triplets_with_exclusions_many(kept_lines, kept_trims, this_column_cull)
            nt_out.extend(zip(kept_headers, joined))

            nt_out = align_col_removal(nt_out, aa_positions_to_keep)
            out_nt = list(align_to_aa_order(nt_out, aa_out))
            write_fasta(nt_out_path, out_nt, self.compress)
            if self.is_genome:
                ends = _trimmed_ends(candidates_nt, zip(kept_headers, joined), this_gene)

        return log, culled_references, codon_log, ends


def _trimmed_ends(before, after, gene):
    """{(gene, node): (nt cut from the 5' end, nt cut from the 3' end)} of each
    candidate whose row lost bases at its ends."""
    ends = {}
    old = {h: s for h, s in before if not h.endswith(".")}
    for h, s in after:
        a = old.get(h)
        if a is None or s.count("-") == len(s):
            continue
        # after rows keep the before rows' columns: the trims are the before row's bases outside
        # the after row's first..last data column, so codons blanked inside the row don't matter
        start, end = find_index_pair(s, "-")
        lead = start - a.count("-", 0, start)
        trail = len(a) - end - a.count("-", end)
        if lead or trail:
            ends[(gene, h.split("|")[3])] = (lead, trail)
    return ends


def write_trimmed_gff(source, dest, ends):
    """source GFF with each trimmed exon's span shrunk by the bases its row lost."""
    with open(source) as fin, open(dest, "w") as fout:
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "exon":
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                cut = ends.get((a.get("Parent"), a.get("Name", "").replace("%26%26", "&&")))
                if cut:
                    lead, trail = cut
                    s, e = int(f[3]), int(f[4])
                    s, e = (s + trail, e - lead) if f[6] == "-" else (s + lead, e - trail)
                    if s <= e:
                        f[3], f[4] = str(s), str(e)
                        line = "\t".join(f) + "\n"
            fout.write(line)


def main(args, is_genome):
    """Run the flexcull entry point."""
    folder = args.INPUT
    logv(f"Processing: {folder}", level=0)

    orthoset_path = get_orthoset(args.orthoset_input, args.orthoset, folder)
    orthoset_root = run_root(folder, args.orthoset)
    orthoset_db = RocksDB(path.join(orthoset_path, "rocksdb"), read_only=True)
    orthoset_non_coding_genes = orthoset_db.get("getall:nc_genes")
    non_coding_gene = set(orthoset_non_coding_genes.split(",")) if orthoset_non_coding_genes else set()

    if args.gene_finding_mode in {"map", "mapmulti"}:
        input_seq_root = path.join(orthoset_root, "coverage", "pass")
        seal_input = False
    else:
        input_seq_root = path.join(orthoset_root, "align")
        seal_input = True
    aa_path = path.join(input_seq_root, "aa")
    nt_path = path.join(input_seq_root, "nt")

    ensure_available(input_seq_root)

    output_path = path.join(orthoset_root, args.output)
    if not path.exists(aa_path) or not path.exists(nt_path):
        logerr(f"Align output (aa/nt) not found at {aa_path} / {nt_path}. Please make sure Align has run for this taxa.")
        return False

    folder_check(output_path)
    clear_seal(output_path)
    file_inputs = _sorted_gene_inputs(aa_path)

    blosum_mode_lower_threshold = _blosum_mode_threshold(args.blosum_strictness)
    filtered_mat = {
        key: {sub_key: value for sub_key, value in sub_dict.items() if value > blosum_mode_lower_threshold}
        for key, sub_dict in BLOSUM62.items()
    }

    node_scaffold = None
    if is_genome:
        coords = path.join(orthoset_root, "coords")
        source = path.join(coords, f"{args.orthoset}_column_cull_coords.gff")
        if not path.exists(source):
            source = path.join(coords, f"{args.orthoset}_coords.gff")
        if path.exists(source):
            node_scaffold = _node_scaffolds(source)

    flexcull = Flexcull(
        aa_path, nt_path, output_path, args.matches, args.debug,
        args.base_pair, args.verbose, args.compress, args.gap_threshold,
        args.mismatches, args.column_cull, filtered_mat, is_genome,
        args.keep_codons, args.blosum_max_percent, node_scaffold,
    )

    if args.processes > 1:
        # Forked after the jobs exist, so workers inherit them and the dispatch
        # carries only an index. imap returns in file_inputs order, matching the
        # single-process branch; the manager queue this replaces returned results
        # in completion order.
        global _FLEXCULL_JOBS, _FLEXCULL
        _FLEXCULL_JOBS = [(g, g in non_coding_gene) for g in file_inputs]
        _FLEXCULL = flexcull
        try:
            with get_context("fork").Pool(args.processes) as pool:
                log_components = list(
                    pool.imap(_flexcull_job, range(len(_FLEXCULL_JOBS)), chunksize=1)
                )
        finally:
            _FLEXCULL_JOBS = None
            _FLEXCULL = None
    else:
        log_components = [
            flexcull.do_gene(gene, gene in non_coding_gene) for gene in file_inputs
        ]

    if is_genome:
        # coordinates follow the trimmed rows
        coords = path.join(orthoset_root, "coords")
        source = path.join(coords, f"{args.orthoset}_column_cull_coords.gff")
        if not path.exists(source):
            source = path.join(coords, f"{args.orthoset}_coords.gff")
        if path.exists(source):
            ends = {}
            for *_, e in log_components:
                ends.update(e)
            write_trimmed_gff(source, path.join(coords, f"{args.orthoset}_flexcull_coords.gff"), ends)

    if args.debug:
        log_global = []
        ref_log_global = []
        codon_log_global = []
        for component, ref_kicks, codon_kicks, _ in log_components:
            log_global.extend(component)
            ref_log_global.extend(ref_kicks)
            codon_log_global.extend(codon_kicks)

        log_global.sort()
        log_global.insert(0, "Gene,Header,Cull To Start,Cull To End,Data Length,Data Removed\n")
        _write_lines(path.join(output_path, "Culls.csv"), log_global)

        ref_log_global.insert(0, "Header,Median\n")
        _write_lines(path.join(output_path, "Reference_culls.csv"), ref_log_global)

        codon_log_global.insert(0, "Header,Index\n")
        _write_lines(path.join(output_path, "Codon_culls.csv"), codon_log_global)

    if seal_input:
        seal(input_seq_root, args.archive_checkpoints)

    log_step("Done!", elapsed=True)
    return True


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre FlexCull")
