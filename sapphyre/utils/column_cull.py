from os import path
import re

# from sapphyre_tools import find_index_pair


def _normalize_records(records):
    """Normalize records.

    Args:
    ----
        records (Any): Sequence records to process.
    Returns:
    -------
        Any: Computed result for  normalize records.
    """
    return [(h, s.replace(".", "-").replace(" ", "").upper()) for h, s in records]


def _mask_columns(seq, columns):
    """Mask selected alignment columns with gap characters.

    Args:
    ----
        seq (Any): Value for seq.
        columns (Any): Value for columns.
    Returns:
    -------
        Any: Computed result for  mask columns.
    """
    if not columns:
        return seq
    seq_list = list(seq)
    for i in columns:
        if 0 <= i < len(seq_list):
            seq_list[i] = "-"
    return "".join(seq_list)


def _scan_gap_run(seq: str, ref_has_data: list, i: int) -> tuple:
    """Scan gap run.

    Args:
    ----
        seq (str): str value for seq.
        ref_has_data (list): list value for ref has data.
        i (int): Index/value used in _scan_gap_run.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    n = len(seq)
    j = i
    ref_supported = 0
    while j < n and seq[j] == "-":
        if ref_has_data[j]:
            ref_supported += 1
        j += 1
    return j, ref_supported


def _block_is_real(
    total_res: int, best_contig: int, anchor_run: int, tail_max_data: int
) -> bool:
    """Return whether a block meets residue and contiguity thresholds.

    Args:
    ----
        total_res (int): int value for total res.
        best_contig (int): int value for best contig.
        anchor_run (int): int value for anchor run.
        tail_max_data (int): int value for tail max data.
    Returns:
    -------
        bool: Computed result for  block is real.
    """
    return best_contig >= anchor_run or total_res > tail_max_data


def pick_final_block_start(
    seq: str,
    ref_has_data: list,
    min_ref_supported_gap: int,
    anchor_run: int,
    tail_max_data: int,
    max_gap_search: int | None = None,  # unused now, kept for API compatibility
) -> int:
    """Find the start of the first 'real' block of sequence data.

    Args:
    ----
        seq (str): str value for seq.
        ref_has_data (list): list value for ref has data.
        min_ref_supported_gap (int): int value for min ref supported gap.
        anchor_run (int): int value for anchor run.
        tail_max_data (int): int value for tail max data.
        max_gap_search (int | None): int | None value for max gap search.
    Returns:
    -------
        int: Computed result for pick final block start.
    """
    n = len(seq)
    block_start = 0
    total_res = 0
    contig = 0
    best_contig = 0

    # Track best non-real block in case we never find a real one
    best_nonempty_start = None
    best_nonempty_res = -1

    i = 0
    while i < n:
        c = seq[i]
        if c == "-":
            contig = 0
            j, ref_supported = _scan_gap_run(seq, ref_has_data, i)

            if ref_supported >= min_ref_supported_gap:
                # This gap is a block boundary
                if total_res > 0:
                    if _block_is_real(
                        total_res, best_contig, anchor_run, tail_max_data
                    ):
                        # Found first real block - return its start
                        return block_start
                    # Not real, but track it as fallback
                    if total_res > best_nonempty_res:
                        best_nonempty_res = total_res
                        best_nonempty_start = block_start

                # Start new block after gap
                block_start = j
                total_res = 0
                best_contig = 0

            i = j
            continue

        total_res += 1
        contig += 1
        if contig > best_contig:
            best_contig = contig
        i += 1

    # Check final block
    if total_res > 0:
        if _block_is_real(total_res, best_contig, anchor_run, tail_max_data):
            return block_start
        if total_res > best_nonempty_res:
            best_nonempty_start = block_start

    # No real block found - return best non-empty, or 0
    if best_nonempty_start is not None:
        return best_nonempty_start
    return 0


def trim_sparse_tail_end(
    seq: str,
    ref_has_data: list,
    start: int,
    min_ref_supported_gap: int,
    anchor_run: int,
    tail_max_data: int,
) -> int:
    """Trim sparse tail end.

    Args:
    ----
        seq (str): str value for seq.
        ref_has_data (list): list value for ref has data.
        start (int): int value for start.
        min_ref_supported_gap (int): int value for min ref supported gap.
        anchor_run (int): int value for anchor run.
        tail_max_data (int): int value for tail max data.
    Returns:
    -------
        int: Computed result for trim sparse tail end.
    """
    n = len(seq)
    end = n
    total_res = 0
    contig = 0
    best_contig = 0

    i = n - 1
    while i >= start:
        if i >= end:
            i = end - 1
            continue

        c = seq[i]
        if c == "-":
            contig = 0
            j = i
            ref_supported = 0
            while j >= start and seq[j] == "-":
                if ref_has_data[j]:
                    ref_supported += 1
                j -= 1
            gap_start = j + 1

            if ref_supported >= min_ref_supported_gap:
                if total_res <= tail_max_data:
                    end = gap_start
                    total_res = 0
                    best_contig = 0
                    contig = 0
                    i = j
                    continue
                break

            i = j
            continue

        total_res += 1
        contig += 1
        if contig > best_contig:
            best_contig = contig
        i -= 1

    return end


def _count_edge_residue_trims(orig_seq: str, final_seq: str):
    """Count edge residue trims.

    Args:
    ----
        orig_seq (str): str value for orig seq.
        final_seq (str): str value for final seq.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    first_kept = next((i for i, c in enumerate(final_seq) if c != "-"), None)
    if first_kept is None:
        return None
    last_kept = (
        len(final_seq)
        - 1
        - next((i for i, c in enumerate(reversed(final_seq)) if c != "-"), None)
    )

    left_trim = sum(1 for i in range(0, first_kept) if orig_seq[i] != "-")
    right_trim = sum(
        1 for i in range(last_kept + 1, len(orig_seq)) if orig_seq[i] != "-"
    )
    return left_trim, right_trim


def _codon_drops_from_mask(orig_seq: str, masked_columns: set[int]) -> set[int]:
    """Map masked AA columns to codon indices to drop.

    Args:
    ----
        orig_seq (str): str value for orig seq.
        masked_columns (set[int]): set[int] value for masked columns.
    Returns:
    -------
        set[int]: Computed result for  codon drops from mask.
    """
    drops = set()
    res_idx = 0
    for col, aa in enumerate(orig_seq):
        if aa != "-":
            if col in masked_columns:
                drops.add(res_idx)
            res_idx += 1
    return drops


def _count_edge_residue_trims_from_removed(orig_seq: str, removed_columns: set[int]):
    """Count edge residue trims from removed.

    Args:
    ----
        orig_seq (str): str value for orig seq.
        removed_columns (set[int]): set[int] value for removed columns.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    kept_indices = [
        i for i, c in enumerate(orig_seq) if i not in removed_columns and c != "-"
    ]
    if not kept_indices:
        return None
    first_kept = kept_indices[0]
    last_kept = kept_indices[-1]
    left_trim = sum(
        1 for i in range(0, first_kept) if orig_seq[i] != "-" and i in removed_columns
    )
    right_trim = sum(
        1
        for i in range(last_kept + 1, len(orig_seq))
        if orig_seq[i] != "-" and i in removed_columns
    )
    return left_trim, right_trim


def cull_columns(
    records: list[tuple[str, str]],
    ref_suffix: str = ".",
    max_allowed_gaps_in_ref: float = 0.33,
    min_ref_supported_gap: int = 10,
    anchor_run: int = 12,
    tail_max_data: int = 25,
    include_edge: bool = True,
    edge_ref_data_fraction: float = 0.5,
    min_seq_len: int = 15,
    gap_cull_threshold: float = 1.0,
    debug: int = 0,
    log_dir: str | None = None,
):
    """Cull columns.

    Args:
    ----
        records (list[tuple[str, str]]): Sequence records to process.
        ref_suffix (str): str value for ref suffix.
        max_allowed_gaps_in_ref (float): float value for max allowed gaps in ref.
        min_ref_supported_gap (int): int value for min ref supported gap.
        anchor_run (int): int value for anchor run.
        tail_max_data (int): int value for tail max data.
        include_edge (bool): bool value for include edge.
        edge_ref_data_fraction (float): float value for edge ref data fraction.
        min_seq_len (int): int value for min seq len.
        gap_cull_threshold (float): Threshold used for gap cull threshold.
        debug (int): Debug level.
        log_dir (str | None): Directory containing log.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    if not records:
        return [], {}, {}

    # Collect gap cull debug info
    gap_cull_log = []

    normalized = _normalize_records(records)
    normalized_original = normalized
    orig_seq_map = {header: seq for header, seq in normalized_original}
    orig_aln_len = len(normalized[0][1])
    aln_len = orig_aln_len
    if any(len(seq) != aln_len for _, seq in normalized):
        raise SystemExit("ERROR: alignment records not the same length")

    gap_cull_columns = set()
    if gap_cull_threshold is not None:
        col_non_gap = [0] * aln_len
        for _, seq in normalized:
            for i, ch in enumerate(seq):
                if ch != "-":
                    col_non_gap[i] += 1
        gap_cull_columns = {i for i, cnt in enumerate(col_non_gap) if cnt == 0}

    orig_index_map = None
    if gap_cull_columns:
        orig_index_map = [i for i in range(aln_len) if i not in gap_cull_columns]
        normalized = [
            (header, "".join(seq[i] for i in orig_index_map))
            for header, seq in normalized
        ]
        aln_len = len(normalized[0][1])

    current_to_orig = (
        orig_index_map if orig_index_map is not None else list(range(aln_len))
    )

    ref_seqs = [seq for header, seq in normalized if header.endswith(ref_suffix)]
    edge_columns = set()
    if include_edge and ref_seqs:
        ref_non_gap = [0] * aln_len
        for seq in ref_seqs:
            for i, ch in enumerate(seq):
                if ch != "-":
                    ref_non_gap[i] += 1
        # Trim alignment columns on both ends until at least a given fraction
        # of reference sequences have non-gap data in the column.
        # Example: edge_ref_data_fraction=0.5 means stop trimming once >=50% of refs are not "-".
        left = 0
        while left < aln_len:
            if (ref_non_gap[left] / len(ref_seqs)) >= edge_ref_data_fraction:
                break
            left += 1

        right = aln_len - 1
        while right >= 0:
            if (ref_non_gap[right] / len(ref_seqs)) >= edge_ref_data_fraction:
                break
            right -= 1

        if left <= right:
            edge_columns.update(range(0, left))
            edge_columns.update(range(right + 1, aln_len))

    if ref_seqs:
        ref_non_gap = [0] * aln_len
        for seq in ref_seqs:
            for i, ch in enumerate(seq):
                if ch != "-":
                    ref_non_gap[i] += 1
        ref_has_data = [
            (1.0 - (ref_non_gap[i] / len(ref_seqs))) < max_allowed_gaps_in_ref
            for i in range(aln_len)
        ]
    else:
        ref_has_data = [False] * aln_len

    masked_records = []
    trim_sets = {}
    nt_trim_map = {}
    gff_trim_map = {}

    for (header, _), (_, seq) in zip(records, normalized):
        edge_masked = _mask_columns(seq, edge_columns)
        to_trim = set(edge_columns)

        if not header.endswith(ref_suffix) and ref_seqs:
            first_data = next((i for i, c in enumerate(edge_masked) if c != "-"), None)
            if first_data is None:
                # sequence is all gaps; keep behavior simple (it will likely be filtered by min_seq_len anyway)
                start, end_data = 0, 0
            else:
                last_data = (
                    len(edge_masked)
                    - 1
                    - next(i for i, c in enumerate(reversed(edge_masked)) if c != "-")
                )
                start, end_data = first_data, last_data + 1  # end of data region

            # ALWAYS trim outside the data region (this is the "force" behavior)
            to_trim.update(range(0, start))
            to_trim.update(range(end_data, len(edge_masked)))

            # keep effective_len based on data span (not including trailing gaps)
            effective_len = max(0, end_data - start)
            limit_len = min(int(effective_len * 0.15), 40)
            max_gap_search = min(len(edge_masked), start + limit_len)

            left_trim_point = pick_final_block_start(
                edge_masked,
                ref_has_data=ref_has_data,
                min_ref_supported_gap=min_ref_supported_gap,
                anchor_run=anchor_run,
                tail_max_data=tail_max_data,
                max_gap_search=max_gap_search,
            )

            right_trim_point = trim_sparse_tail_end(
                edge_masked,
                ref_has_data=ref_has_data,
                start=left_trim_point,
                min_ref_supported_gap=min_ref_supported_gap,
                anchor_run=anchor_run,
                tail_max_data=tail_max_data,
            )

            # Count AA trimmed by gap cull (left and right sparse trimming)
            left_aa_trimmed = (
                sum(1 for i in range(start, left_trim_point) if edge_masked[i] != "-")
                if left_trim_point
                else 0
            )
            right_aa_trimmed = (
                sum(
                    1
                    for i in range(right_trim_point, end_data)
                    if edge_masked[i] != "-"
                )
                if right_trim_point
                else 0
            )
            if left_aa_trimmed or right_aa_trimmed:
                gap_cull_log.append((header, left_aa_trimmed, right_aa_trimmed))

            if left_trim_point is not None:
                to_trim.update(range(start, left_trim_point))

            # IMPORTANT: trim tail relative to full seq length, not "end_data"
            if right_trim_point is not None:
                to_trim.update(range(right_trim_point, len(edge_masked)))

        masked_seq = _mask_columns(edge_masked, to_trim)

        if not header.endswith(ref_suffix) and min_seq_len:
            if (len(masked_seq) - masked_seq.count("-")) < min_seq_len:
                continue

        masked_records.append((header, masked_seq))
        trim_sets[header] = set(to_trim)

    if not masked_records:
        return [], {}, {}

    global_empty_columns = set()
    masked_len = len(masked_records[0][1])
    masked_non_gap = [0] * masked_len
    for _, seq in masked_records:
        for i, ch in enumerate(seq):
            if ch != "-":
                masked_non_gap[i] += 1
    global_empty_columns = {i for i, cnt in enumerate(masked_non_gap) if cnt == 0}

    trimmed_records = []
    if global_empty_columns:
        keep_indices = [i for i in range(masked_len) if i not in global_empty_columns]
        for header, seq in masked_records:
            trimmed_records.append((header, "".join(seq[i] for i in keep_indices)))
    else:
        trimmed_records = list(masked_records)

    global_empty_original = set()
    if global_empty_columns:
        global_empty_original.update(
            current_to_orig[i] for i in global_empty_columns if i < len(current_to_orig)
        )

    for header, seq in masked_records:
        if header.endswith(ref_suffix):
            continue

        to_trim = trim_sets.get(header, set())
        to_trim_original = set()
        to_trim_original.update(
            current_to_orig[i] for i in to_trim if i < len(current_to_orig)
        )

        removed_original = set(gap_cull_columns)
        removed_original.update(to_trim_original)
        removed_original.update(global_empty_original)

        drops = _codon_drops_from_mask(orig_seq_map.get(header, seq), removed_original)
        if drops:
            nt_trim_map[header] = drops

        orig_seq = orig_seq_map.get(header, seq)
        trims = _count_edge_residue_trims_from_removed(orig_seq, removed_original)
        if trims is not None and (trims[0] or trims[1]):
            gff_trim_map[header] = trims

    # Write gap cull debug CSV
    if gap_cull_log and debug >= 1:
        log_path = (
            path.join(log_dir, "gap_cull_debug.csv")
            if log_dir
            else "gap_cull_debug.csv"
        )
        write_header = not path.exists(log_path)
        with open(log_path, "a") as f:
            if write_header:
                f.write("header,left_aa_trimmed,right_aa_trimmed\n")
            for header, left, right in gap_cull_log:
                # Escape commas in header by quoting
                safe_header = f'"{header}"' if "," in header else header
                f.write(f"{safe_header},{left},{right}\n")

    return trimmed_records, nt_trim_map, gff_trim_map


def apply_gff_culls(source_gff_path: str, output_gff_path: str, culls: dict) -> bool:
    """Apply GFF culls.

    Args:
    ----
        source_gff_path (str): Path to source gff.
        output_gff_path (str): Path to output gff.
        culls (dict): dict value for culls.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    if not culls:
        return False

    gff_lines = []
    with open(source_gff_path) as fp:
        for line in fp:
            if line.startswith("#"):
                gff_lines.append(line.rstrip("\n"))
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attributes = fields[8]
            name_match = re.search(r"Name=([^; ]+)", attributes)
            parent_match = re.search(r"Parent=([^;]+)", attributes)
            note_match = re.search(r"Note=([^;]+)", attributes)

            if not name_match or not parent_match:
                gff_lines.append("\t".join(fields))
                continue

            name = name_match.group(1)
            gene = parent_match.group(1)
            frame = None
            if note_match:
                frame = note_match.group(1).split(",")[0]

            trim_key = (gene, name, frame)
            cull_vals = culls.get(trim_key)
            if cull_vals:
                left_trim, right_trim = cull_vals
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
        with open(output_gff_path, "w") as fp:
            fp.write("\n".join(gff_lines))
        return True
    return False
