from os import path
import re


# ---------------------------------------------------------------------------
# Splice-site dinucleotides used by _mask_retained_introns to detect intron
# boundaries on the underlying nucleotide sequence.  Canonical GT-AG is the
# most common; GC-AG is the minor spliceosomal variant.
# ---------------------------------------------------------------------------
_DONOR_DINUCS = {"GT", "GC"}
_ACCEPTOR_DINUCS = {"AG"}
_MIN_INTRON_NT = 30  # minimum intron length in nucleotides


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


def _has_splice_sites(
    nt_seq: str,
    block_first_residue: int,
    block_residue_count: int,
    min_intron_nt: int = _MIN_INTRON_NT,
) -> bool:
    """Check whether an insertion block has canonical splice sites in the NT.

    Given the candidate's full nucleotide sequence and the residue-space
    coordinates of an insertion block (from the AA alignment), convert to
    codon/nucleotide positions and look for a donor dinucleotide (GT or GC)
    and an acceptor dinucleotide (AG) flanking the block.

    Because introns can occur in any reading-frame phase, the splice sites
    may not sit exactly on codon boundaries.  A phase-0 intron has its
    donor at the start of the first codon and acceptor at the end of the
    last codon.  A phase-1 or phase-2 intron has its splice sites offset
    1 or 2 nucleotides into the terminal codons of the block.  In all
    cases the intron length (in nucleotides) equals
    ``block_residue_count * 3``, preserving the reading frame.

    This function checks all three phases and returns True if any of them
    yields canonical donor + acceptor signals.

    Args:
    ----
        nt_seq: The candidate's full (ungapped) nucleotide sequence.
        block_first_residue: 0-based residue index of the first residue in
            the insertion block.
        block_residue_count: Number of residues in the insertion block.
        min_intron_nt: Minimum intron length in nucleotides.

    Returns:
    -------
        True if canonical donor and acceptor dinucleotides flank the block
        at any phase offset.
    """
    base_start = block_first_residue * 3
    base_end = (block_first_residue + block_residue_count) * 3

    intron_len = base_end - base_start
    if intron_len < min_intron_nt:
        return False

    # Try all three phases.  A phase-1 or phase-2 intron has its splice
    # sites offset 1 or 2 nt into the terminal codons of the block.
    for phase in range(3):
        d_start = base_start + phase
        a_end = base_end + phase
        if d_start + 1 >= len(nt_seq) or a_end > len(nt_seq):
            continue
        donor = nt_seq[d_start:d_start + 2].upper()
        acceptor = nt_seq[a_end - 2:a_end].upper()
        if donor in _DONOR_DINUCS and acceptor in _ACCEPTOR_DINUCS:
            return True

    return False


def _mask_retained_introns(
    normalized: list[tuple[str, str]],
    ref_suffix: str = ".",
    min_intron_aa: int = 3,
    ref_gap_threshold: float = 0.95,
    max_bridge_residues: int = 8,
    nt_seqs: dict[str, str] | None = None,
    debug: int = 0,
    log_dir: str | None = None,
) -> list[tuple[str, str]]:
    """Detect and mask retained same-frame introns in candidate sequences.

    A retained intron appears as a contiguous block of residues in a candidate
    sequence at alignment positions where (nearly) all reference sequences are
    gapped.  Because the intron length is a multiple of 3 the reading frame is
    preserved and diamond/hmmsearch reports it as part of the hit.

    Detection uses a union of two criteria (either is sufficient):

    1. **Stop codon**: the translated insertion block contains at least one
       stop codon ('*'), which is unlikely in a legitimate protein insertion.
    2. **Splice sites**: the nucleotide sequence flanking the insertion block
       has canonical donor (GT/GC) and acceptor (AG) dinucleotides.  This
       requires the caller to supply *nt_seqs*.

    When *nt_seqs* is ``None`` or a candidate header is not found in it, the
    function falls back to stop-codon-only detection (the original behaviour).

    Args:
    ----
        normalized (list[tuple[str, str]]): Normalized alignment records.
        ref_suffix (str): Suffix that identifies reference headers.
        min_intron_aa (int): Minimum residue count in an insertion block for it
            to be considered a possible retained intron.
        ref_gap_threshold (float): Fraction of reference sequences that must be
            gapped at a position for it to count as a reference-gap column.
        max_bridge_residues (int): Maximum number of candidate residues between
            two ref-gap blocks for them to be merged into one.
        nt_seqs (dict[str, str] | None): Optional mapping of candidate header
            to ungapped nucleotide sequence.  When provided, splice-site
            boundary detection is enabled for candidates present in the dict.
        debug (int): Debug level.
        log_dir (str | None): Directory for debug log output.
    Returns:
    -------
        tuple: A pair of (records, intron_columns) where records is the list
            with retained-intron columns masked to gaps and intron_columns is a
            dict mapping each affected header to the set of alignment columns
            that were masked.
    """
    if not normalized:
        return normalized, {}

    aln_len = len(normalized[0][1])
    ref_seqs = [seq for header, seq in normalized if header.endswith(ref_suffix)]
    if not ref_seqs:
        return normalized, {}

    n_refs = len(ref_seqs)

    # Pre-compute which columns are reference-gap columns (nearly all refs gapped).
    ref_gap_col = [False] * aln_len
    for i in range(aln_len):
        gap_count = sum(1 for s in ref_seqs if s[i] == "-")
        ref_gap_col[i] = (gap_count / n_refs) >= ref_gap_threshold

    intron_log = []
    result = []
    intron_columns = {}

    for header, seq in normalized:
        if header.endswith(ref_suffix):
            result.append((header, seq))
            continue

        # Find contiguous insertion blocks: runs of non-gap residues in the
        # candidate at positions where refs are (nearly) all gapped.
        blocks = []
        block_start = None
        for i in range(aln_len):
            in_insertion = ref_gap_col[i] and seq[i] not in ("-",)
            if in_insertion:
                if block_start is None:
                    block_start = i
            else:
                if block_start is not None:
                    blocks.append((block_start, i))
                    block_start = None
        if block_start is not None:
            blocks.append((block_start, aln_len))

        # Merge nearby blocks.  When the aligner places intron residues at
        # reference-data columns, the intron appears as multiple ref-gap
        # blocks separated by short non-ref-gap stretches.  Merge blocks
        # that are within max_bridge_residues candidate residues of each
        # other so the combined block can be checked for stop codons.
        if len(blocks) > 1:
            merged = [list(blocks[0])]
            for bs, be in blocks[1:]:
                prev_bs, prev_be = merged[-1]
                gap_residues = sum(
                    1 for c in seq[prev_be:bs] if c != "-"
                )
                if gap_residues <= max_bridge_residues:
                    merged[-1][1] = be
                else:
                    merged.append([bs, be])
            blocks = [tuple(b) for b in merged]

        # Check each block for intron evidence: stop codons and/or splice
        # sites.  A block is masked if EITHER criterion is met (union).
        cols_to_mask = set()
        candidate_nt = nt_seqs.get(header) if nt_seqs else None
        for bs, be in blocks:
            block_residues = seq[bs:be].replace("-", "")
            if len(block_residues) < min_intron_aa:
                continue

            has_stop = "*" in block_residues

            # Splice-site check: map the block's alignment columns back
            # to residue indices in the original (ungapped) sequence, then
            # check flanking dinucleotides in the nucleotide sequence.
            has_splice = False
            if candidate_nt is not None:
                # Residue index of the first non-gap character in this block.
                block_first_residue = sum(
                    1 for i in range(0, bs) if seq[i] != "-"
                )
                has_splice = _has_splice_sites(
                    candidate_nt,
                    block_first_residue,
                    len(block_residues),
                )

            if not has_stop and not has_splice:
                continue

            # A real retained intron should look like an insertion:
            # the candidate's residues should mostly sit at ref-gap
            # columns.  If most residues align against ref data the
            # block is more likely a pseudogene with in-frame stops.
            ref_gap_residues = sum(
                1 for i in range(bs, be) if seq[i] != "-" and ref_gap_col[i]
            )
            total_block_residues = sum(1 for i in range(bs, be) if seq[i] != "-")
            if total_block_residues > 0 and ref_gap_residues / total_block_residues < 0.5:
                continue
            # This block looks like a retained intron. Mask it.
            cols_to_mask.update(range(bs, be))
            if debug >= 1:
                reason = []
                if has_stop:
                    reason.append("stop")
                if has_splice:
                    reason.append("splice")
                intron_log.append(
                    (header, bs, be, len(block_residues), block_residues,
                     "+".join(reason))
                )

        if cols_to_mask:
            seq = _mask_columns(seq, cols_to_mask)
            intron_columns[header] = cols_to_mask

        result.append((header, seq))

    # Write debug log if requested.
    if intron_log and debug >= 1 and log_dir:
        log_path = path.join(log_dir, "retained_intron_debug.csv")
        write_header = not path.exists(log_path)
        with open(log_path, "a") as f:
            if write_header:
                f.write("header,block_start,block_end,residue_count,block_content,reason\n")
            for header, bs, be, rc, content, reason in intron_log:
                safe_header = f'"{header}"' if "," in header else header
                f.write(f"{safe_header},{bs},{be},{rc},{content},{reason}\n")

    return result, intron_columns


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


def _classify_intron_splits(
    orig_seq: str, intron_cols: set[int]
) -> list[tuple[int, int]]:
    """Classify intron blocks and return exon segments in residue coordinates.

    An intron is *edge* if no non-gap residues exist on one (or both) sides
    of it in the original aligned sequence.  Edge introns are simply trimmed.
    An intron is *internal* if non-gap residues exist on both sides.  Internal
    introns cause the sequence to be split into separate exon entries.

    Returns a list of ``(residue_start, residue_count)`` tuples describing
    the exon segments that remain after all introns are removed.  If every
    intron is on an edge the list has exactly one element (the whole kept
    region).  If there are *N* internal introns the list has *N + 1* elements
    (possibly fewer if an edge intron is also present).

    Coordinates are in the **original residue space** (0-based residue index
    before any column culling).
    """
    if not intron_cols:
        total_res = sum(1 for c in orig_seq if c != "-")
        return [(0, total_res)] if total_res else []

    # Build residue index for every non-gap position.
    res_positions = [i for i, c in enumerate(orig_seq) if c != "-"]
    if not res_positions:
        return []
    total_res = len(res_positions)

    # Prefix-count of non-gap characters: res_prefix[i] = number of non-gap chars in orig_seq[:i]
    res_prefix = [0] * (len(orig_seq) + 1)
    for i, c in enumerate(orig_seq):
        res_prefix[i + 1] = res_prefix[i] + (1 if c != "-" else 0)

    # Group contiguous intron columns into blocks.
    sorted_cols = sorted(intron_cols)
    blocks: list[tuple[int, int]] = []
    bs = sorted_cols[0]
    be = bs
    for c in sorted_cols[1:]:
        if c == be + 1:
            be = c
        else:
            blocks.append((bs, be + 1))
            bs = c
            be = c
    blocks.append((bs, be + 1))

    # Convert each block to residue-space intervals and classify as edge/internal.
    intron_intervals: list[tuple[int, int]] = []  # (res_start, res_end_exclusive)
    for block_start, block_end in blocks:
        # Residues consumed by this intron block.
        intron_residues = [
            i for i in range(block_start, block_end) if orig_seq[i] != "-"
        ]
        if not intron_residues:
            continue
        # Map alignment columns to residue indices.
        first_res_col = intron_residues[0]
        last_res_col = intron_residues[-1]
        res_start = res_prefix[first_res_col]
        res_end = res_start + len(intron_residues)

        # Determine if edge: are there kept residues on both sides?
        has_left = res_start > 0
        has_right = res_end < total_res
        if has_left and has_right:
            # Internal intron — causes a split.
            intron_intervals.append((res_start, res_end))
        # Edge introns are not added; they are handled by normal edge trimming.

    if not intron_intervals:
        # All introns were on edges.  One contiguous exon remains.
        # Find the kept residue range (excluding edge intron residues).
        kept_residues = set(range(total_res))
        for block_start, block_end in blocks:
            for i in range(block_start, block_end):
                if orig_seq[i] != "-":
                    kept_residues.discard(res_prefix[i])
        if not kept_residues:
            return []
        first = min(kept_residues)
        last = max(kept_residues)
        return [(first, last - first + 1)]

    # Build exon segments from internal intron boundaries.
    # First, determine the full kept range after removing edge introns.
    all_intron_residues = set()
    for block_start, block_end in blocks:
        for i in range(block_start, block_end):
            if orig_seq[i] != "-":
                all_intron_residues.add(res_prefix[i])

    kept_residues = sorted(set(range(total_res)) - all_intron_residues)
    if not kept_residues:
        return []

    seq_start = kept_residues[0]
    seq_end = kept_residues[-1] + 1  # exclusive

    # Sort internal introns by position and carve exon segments.
    intron_intervals.sort()
    exons: list[tuple[int, int]] = []
    cursor = seq_start
    for intron_start, intron_end in intron_intervals:
        if intron_start > cursor:
            exons.append((cursor, intron_start - cursor))
        cursor = intron_end
    if cursor < seq_end:
        exons.append((cursor, seq_end - cursor))

    return exons


def cull_columns(
    records: list[tuple[str, str]],
    ref_suffix: str = ".",
    max_allowed_gaps_in_ref: float = 0.33,
    min_ref_supported_gap: int = 10,
    anchor_run: int = 12,
    tail_max_data: int = 25,
    include_edge: bool = True,
    edge_ref_data_fraction: float = 0.5,
    min_seq_len: int = 10,
    gap_cull_threshold: float = 1.0,
    nt_seqs: dict[str, str] | None = None,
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
        nt_seqs (dict[str, str] | None): Optional mapping of candidate header
            to ungapped nucleotide sequence.  Enables splice-site-based intron
            detection in addition to stop-codon detection.
        debug (int): Debug level.
        log_dir (str | None): Directory containing log.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    if not records:
        return [], {}, {}, {}, {}

    # Collect gap cull debug info
    gap_cull_log = []

    normalized = _normalize_records(records)
    normalized_original = normalized
    orig_seq_map = {header: seq for header, seq in normalized_original}
    orig_aln_len = len(normalized[0][1])
    aln_len = orig_aln_len
    if any(len(seq) != aln_len for _, seq in normalized):
        raise SystemExit("ERROR: alignment records not the same length")

    # Detect and mask retained same-frame introns.  Uses a union of
    # stop-codon and splice-site criteria when nt_seqs is provided.
    # This converts intron residues to gaps so the subsequent gap-cull
    # step can remove the resulting empty columns.  intron_masked_cols
    # tracks per-header which original columns were masked so those can
    # be fed into codon drop accounting for the NT file.
    normalized, intron_masked_cols = _mask_retained_introns(
        normalized,
        ref_suffix=ref_suffix,
        nt_seqs=nt_seqs,
        debug=debug,
        log_dir=log_dir,
    )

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

    # Compute ref_non_gap once — used for both edge trimming and ref_has_data
    if ref_seqs:
        ref_non_gap = [0] * aln_len
        for seq in ref_seqs:
            for i, ch in enumerate(seq):
                if ch != "-":
                    ref_non_gap[i] += 1
    else:
        ref_non_gap = None

    if include_edge and ref_non_gap:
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

    if ref_non_gap:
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
        return [], {}, {}, {}, {}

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

        # Include columns masked by retained-intron removal.  These are
        # already in original (pre-gap-cull) coordinate space.
        intron_cols = intron_masked_cols.get(header)
        if intron_cols:
            removed_original.update(intron_cols)

        drops = _codon_drops_from_mask(orig_seq_map.get(header, seq), removed_original)
        if drops:
            nt_trim_map[header] = drops

        orig_seq = orig_seq_map.get(header, seq)
        # Exclude intron-masked columns from the edge trim count.
        # Intron regions are handled separately by apply_gff_culls via
        # gff_intron_map; including them here would inflate the edge
        # trim and cause a coordinate double-subtraction.
        edge_removed = removed_original - (intron_cols or set())
        trims = _count_edge_residue_trims_from_removed(orig_seq, edge_removed)
        if trims is not None and (trims[0] or trims[1]):
            gff_trim_map[header] = trims

    # Build per-header intron split info for GFF rewriting.  Each entry is a
    # list of (residue_offset, intron_residue_count) tuples describing where
    # an exon must be split.  Offsets are in the original (pre-cull) residue
    # coordinate system of the sequence.
    gff_intron_map = {}
    for header, cols in intron_masked_cols.items():
        orig_seq = orig_seq_map.get(header)
        if orig_seq is None:
            continue
        # Group contiguous column ranges into individual intron blocks.
        sorted_cols = sorted(cols)
        blocks = []
        bs = sorted_cols[0]
        be = bs
        for c in sorted_cols[1:]:
            if c == be + 1:
                be = c
            else:
                blocks.append((bs, be + 1))
                bs = c
                be = c
        blocks.append((bs, be + 1))

        splits = []
        for block_start, block_end in blocks:
            # Count non-gap residues before the block to get residue offset.
            res_offset = sum(1 for c in orig_seq[:block_start] if c != "-")
            intron_res = sum(
                1 for i in range(block_start, block_end) if orig_seq[i] != "-"
            )
            if intron_res > 0:
                splits.append((res_offset, intron_res))
        if splits:
            gff_intron_map[header] = splits

    # Build per-header exon segment info for AA/NT splitting.  Each entry is
    # a list of (residue_start, residue_count) tuples describing the exon
    # segments that remain after internal introns are removed.  Only headers
    # with multiple segments are included; edge-only introns are handled by
    # normal edge trimming and do not appear here.
    exon_split_map = {}
    for header, cols in intron_masked_cols.items():
        orig_seq = orig_seq_map.get(header)
        if orig_seq is None:
            continue
        exons = _classify_intron_splits(orig_seq, cols)
        if len(exons) > 1:
            exon_split_map[header] = exons

    # Write gap cull debug CSV
    if gap_cull_log and debug >= 1 and log_dir:
        log_path = path.join(log_dir, "gap_cull_debug.csv")
        write_header = not path.exists(log_path)
        with open(log_path, "a") as f:
            if write_header:
                f.write("header,left_aa_trimmed,right_aa_trimmed\n")
            for header, left, right in gap_cull_log:
                # Escape commas in header by quoting
                safe_header = f'"{header}"' if "," in header else header
                f.write(f"{safe_header},{left},{right}\n")

    return trimmed_records, nt_trim_map, gff_trim_map, gff_intron_map, exon_split_map


def apply_gff_culls(
    source_gff_path: str, output_gff_path: str, culls: dict, intron_splits: dict | None = None
) -> bool:
    """Apply edge trims and intron-split edits to a GFF file.

    Edge trims adjust the start/end coordinates of an existing feature row.
    Intron splits break a single feature row into two (or more) rows by
    excising the genomic region that corresponds to a retained intron.

    Args:
    ----
        source_gff_path (str): Path to source GFF.
        output_gff_path (str): Path to output GFF.
        culls (dict): Mapping of (gene, name, frame) to (left_trim, right_trim).
        intron_splits (dict | None): Mapping of (gene, name, frame) to a list of
            (residue_offset, intron_residue_count) tuples.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    if not culls and not intron_splits:
        return False
    if intron_splits is None:
        intron_splits = {}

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

            # A value of None means the sequence was kicked entirely
            # (e.g. failed min_seq_len).  Drop the GFF row.
            if trim_key in culls and culls[trim_key] is None:
                continue

            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]

            # Apply edge trims first.
            cull_vals = culls.get(trim_key)
            if cull_vals:
                left_trim, right_trim = cull_vals
                trim_left_bp = left_trim * 3
                trim_right_bp = right_trim * 3

                if strand == "-":
                    start = start + trim_right_bp
                    end = end - trim_left_bp
                else:
                    start = start + trim_left_bp
                    end = end - trim_right_bp

                if start > end:
                    continue

            # Apply intron splits.  Each split removes a block of codons from
            # the interior of the feature and produces two (or more) rows.
            splits = intron_splits.get(trim_key)
            if splits:
                # Edge trims have already been applied to start/end.  The
                # residue offsets in splits are relative to the original
                # (pre-edge-trim) sequence, so we adjust by subtracting the
                # left edge trim to get offsets relative to the trimmed start.
                left_trim_residues = cull_vals[0] if cull_vals else 0

                sorted_splits = sorted(splits, key=lambda x: x[0])
                segments = []

                if strand == "-":
                    # Minus strand: residue 0 is at the high (end) coordinate.
                    # Map each intron directly to genomic coords:
                    #   intron_top    = end - adjusted_offset * 3
                    #   intron_bottom = intron_top - intron_res * 3 + 1
                    cursor = end
                    for res_offset, intron_res in sorted_splits:
                        adjusted_offset = res_offset - left_trim_residues
                        if adjusted_offset < 0:
                            intron_res = intron_res + adjusted_offset
                            adjusted_offset = 0
                        if intron_res <= 0:
                            continue
                        intron_top = end - adjusted_offset * 3
                        intron_bottom = intron_top - intron_res * 3 + 1
                        # Exon segment before this intron (higher genomic coords).
                        if cursor > intron_top:
                            segments.append((intron_top + 1, cursor))
                        cursor = intron_bottom - 1
                    # Final segment after last intron (lower genomic coords).
                    if cursor >= start:
                        segments.append((start, cursor))
                else:
                    # Plus strand: residue 0 is at the low (start) coordinate.
                    # Map each intron directly to genomic coords:
                    #   intron_start = start + adjusted_offset * 3
                    #   intron_end   = intron_start + intron_res * 3 - 1
                    cursor = start
                    for res_offset, intron_res in sorted_splits:
                        adjusted_offset = res_offset - left_trim_residues
                        if adjusted_offset < 0:
                            intron_res = intron_res + adjusted_offset
                            adjusted_offset = 0
                        if intron_res <= 0:
                            continue
                        intron_start_coord = start + adjusted_offset * 3
                        intron_end_coord = intron_start_coord + intron_res * 3 - 1
                        # Exon segment before this intron.
                        if intron_start_coord > cursor:
                            segments.append((cursor, intron_start_coord - 1))
                        cursor = intron_end_coord + 1
                    # Final segment after last intron.
                    if cursor <= end:
                        segments.append((cursor, end))

                # Only add _E{n} suffixes when the GFF coordinate
                # math actually produces multiple valid segments.  The
                # FASTA may have split but edge trims can collapse a
                # segment to invalid coords (start > end), leaving
                # fewer GFF segments than FASTA entries.  In that case
                # emit a single unsuffixed row to avoid orphan _E1.
                valid_segments = [
                    (s, e) for s, e in segments if s <= e
                ]
                multi = len(valid_segments) > 1
                # For minus-strand genes the FASTA exon labels are
                # emitted in reversed residue order (low-coord first),
                # so reverse the GFF segment labeling to match.
                if strand == "-" and multi:
                    valid_segments = valid_segments[::-1]
                for seg_i, (seg_start, seg_end) in enumerate(valid_segments):
                    row = list(fields)
                    row[3] = str(seg_start)
                    row[4] = str(seg_end)
                    if multi:
                        row[8] = re.sub(
                            r"(Name=)([^;]+)",
                            rf"\g<1>\g<2>_E{seg_i + 1}",
                            row[8],
                        )
                    gff_lines.append("\t".join(row))
            else:
                # No intron splits; emit the (possibly edge-trimmed) row.
                fields[3] = str(start)
                fields[4] = str(end)
                gff_lines.append("\t".join(fields))

    # ---- Genomic containment post-pass ----
    # After intron splits, a node may be genomically contained within
    # another node of the same gene on the same contig/strand.
    # Same-frame merging has already happened upstream in reporter,
    # so any remaining containment is an artifact (frameshift
    # recovery, pseudogenic fragment, etc.).  Drop the contained
    # row and report its Name so the caller can mirror the kick
    # to the AA and NT FASTA files.
    contained_kicked_names = set()
    parsed_rows = []  # (line_index, contig, start, end, strand, gene, name)
    for li, line in enumerate(gff_lines):
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        nm = re.search(r"Name=([^; ]+)", parts[8])
        pm = re.search(r"Parent=([^;]+)", parts[8])
        if not nm or not pm:
            continue
        parsed_rows.append((
            li, parts[0], int(parts[3]), int(parts[4]),
            parts[6], pm.group(1), nm.group(1),
        ))

    # Group by (gene, contig, strand) and check for containment.
    from collections import defaultdict as _defaultdict
    _cg = _defaultdict(list)
    for row in parsed_rows:
        _cg[(row[5], row[1], row[4])].append(row)

    drop_indices = set()
    for members in _cg.values():
        if len(members) < 2:
            continue
        for a in members:
            for b in members:
                if a is b:
                    continue
                # a genomically contained in b
                if a[2] >= b[2] and a[3] <= b[3]:
                    drop_indices.add(a[0])
                    contained_kicked_names.add(a[6])

    if drop_indices:
        gff_lines = [
            line for li, line in enumerate(gff_lines)
            if li not in drop_indices
        ]
    # ---- end genomic containment post-pass ----

    if gff_lines:
        with open(output_gff_path, "w") as fp:
            fp.write("\n".join(gff_lines))
        return True, contained_kicked_names
    return False, contained_kicked_names
