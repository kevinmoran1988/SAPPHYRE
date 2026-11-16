from collections import Counter, defaultdict
from itertools import combinations
from math import ceil, floor
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
import copy
from difflib import SequenceMatcher
from msgspec import Struct
from sapphyre_tools import (
    convert_consensus,
    dumb_consensus,
    find_index_pair,
    get_overlap,
    is_same_kmer,
    constrained_distance,
)
from ..utils.parsers import parse_fasta, write_fasta
from ._report import HETEROZYGOUS_IDENTITY, MIN_COMPARABLE_OVERLAP_NT, summary_list, table, write_html, write_json
from ..utils.core import log_step, logv, reset_lap
from ..utils.common import (
    _overlap_identity,
    get_score_difference,
    log_worker_errors,
    make_duped_consensus,
    run_root,
    to_percent,
)


# Mismatches tolerated when joining two overlapping reads, as a fraction of the
# overlap. A flat budget held long overlaps to a far stricter standard than short
# ones; 2 stays the floor so short overlaps behave as before.
MERGE_MISMATCH_RATE = 0.03

# Not MERGE_MISMATCH_RATE: that asks if two reads are the same molecule, this
# asks if a read belongs to the winning contig. Shared, tuning either moved both.
READ_KICK_MISMATCH_RATE = 0.02

# Contigs are only alternatives if they cover the same ground. Scoring is against
# the reference, so one sitting elsewhere loses on extent alone and is kicked.
MIN_RIVAL_OVERLAP = 0.25

# A rival takes the lead when it matches the references this much better on the
# columns both contigs share; the summed score favours the longer contig.
CHALLENGE_MARGIN = 1.1
CHALLENGE_MIN_COLS = 60

# Above this many reads, sweep instead of restarting the scan per merge. The
# restart earns its keep (see sweep_extend) but is quadratic at this depth.
ASSEMBLY_SWEEP_READS = 4000

# Contigs this alike, as sequence rather than by column, are one molecule.
# NODE.extend splices rather than votes, so one bad read is one mismatch in the
# contig -- exact containment is too strict. Absorbing only keeps the reads;
# the depth checks downstream still apply.
CONTIG_ALIGN_IDENTITY = 0.95


class NODE(Struct):
    header: str
    sequence: str
    count: int
    nt_sequence: str
    start: int
    end: int
    children: list
    codename: str
    is_contig: bool

    def extend(self, node_2, overlap_coord):
        """
        Merges two nodes together, extending the current node to include the other node.
        Merges only occur if the overlapping kmer is a perfect match.

        Args:
        ----
            node_2 (NODE): The node to be merged into the current node
            overlap_coord (int): The index of the first matching character in the overlapping kmer
        Returns:
        -------
            None
        """
        before = len(self.sequence) - self.sequence.count("-")
        # If node_2 is contained inside self
        if node_2.start >= self.start and node_2.end <= self.end:
            self.sequence = (
                self.sequence[: overlap_coord // 3]
                + node_2.sequence[overlap_coord // 3 : node_2.end]
                + self.sequence[node_2.end :]
            )

            self.nt_sequence = (
                self.nt_sequence[:overlap_coord]
                + node_2.nt_sequence[overlap_coord : node_2.end * 3]
                + self.nt_sequence[node_2.end * 3 :]
            )

        # If node_2 contains self
        elif self.start >= node_2.start and self.end <= node_2.end:
            self.sequence = (
                node_2.sequence[: overlap_coord // 3]
                + self.sequence[overlap_coord // 3 : self.end]
                + node_2.sequence[self.end :]
            )

            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord]
                + self.nt_sequence[overlap_coord : self.end * 3]
                + node_2.nt_sequence[self.end * 3 :]
            )

            self.start = node_2.start
            self.end = node_2.end
        # If node_2 is to the right of self
        elif node_2.start >= self.start:
            self.sequence = (
                self.sequence[: overlap_coord // 3]
                + node_2.sequence[overlap_coord // 3 :]
            )

            self.nt_sequence = (
                self.nt_sequence[:overlap_coord] + node_2.nt_sequence[overlap_coord:]
            )

            self.end = node_2.end
        # If node_2 is to the left of self
        else:
            self.sequence = (
                node_2.sequence[: overlap_coord // 3]
                + self.sequence[overlap_coord // 3 :]
            )

            self.nt_sequence = (
                node_2.nt_sequence[:overlap_coord] + self.nt_sequence[overlap_coord:]
            )

            self.start = node_2.start

        # Save node_2 and the children of node_2 to self
        self.children.append(node_2.header)
        self.children.extend(node_2.children)
        if (len(self.sequence) - self.sequence.count("-")) > before:
            self.is_contig = True

    def get_children(self):
        """Returns the children of the current node.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for get children.
        """
        return [self.header.split("|")[3]] + [i.split("|")[3] for i in self.children]


def extend_contigs_with_flanks(contigs, flanking_reads, log_output=None, debug=0):
    """For each contig, greedily merge LEFT flanks first, then RIGHT flanks, using.

    Args:
    ----
        contigs (Any): Value for contigs.
        flanking_reads (Any): Value for flanking reads.
        log_output (Any): Value for log output.
        debug (Any): Debug level.
    Returns:
    -------
        Any: Computed result for extend contigs with flanks.
    """
    for contig in contigs:
        if contig is None:
            continue

        for side in ("left", "right"):
            used_local = set()  # indices of flanks merged for THIS contig on THIS side
            merged_count = 0
            local_logs = []

            changed = True
            while changed:
                changed = False

                for idx, r in enumerate(flanking_reads):
                    if idx in used_local or r is None:
                        continue

                    # Keep flanks that extend the contig outward on this side.
                    # They must still overlap it: can_merge needs shared nt.
                    if side == "left":
                        if r.start >= contig.start:
                            continue
                    else:  # "right"
                        if r.end <= contig.end:
                            continue

                    # same nt-overlap convention as scan_extend()
                    ov = get_overlap(
                        contig.start * 3, contig.end * 3, r.start * 3, r.end * 3, 1
                    )
                    if not ov:
                        continue

                    ov0, ov1 = ov
                    overlap_nt = ov1 - ov0
                    kmer_a = contig.nt_sequence[ov0:ov1]
                    kmer_b = r.nt_sequence[ov0:ov1]

                    ok_merge, _, _ = can_merge(overlap_nt, kmer_a, kmer_b)
                    if not ok_merge:
                        continue

                    # merge and restart
                    contig.extend(r, ov0)
                    used_local.add(idx)
                    merged_count += 1
                    changed = True

                    if log_output is not None:
                        tag = getattr(contig, "codename", None) or contig.header
                        local_logs.append(
                            f"   - merged {r.header} into {tag} ({side}, overlap {overlap_nt} nt)"
                        )
                    break  # restart scan from the first flank with updated contig

            if merged_count > 0 and debug and log_output is not None:
                tag = getattr(contig, "codename", None) or contig.header
                log_output.append(
                    f"extend_contigs_with_flanks(): {tag} grew by {merged_count} flank read(s) on {side}"
                )
                for line in local_logs:
                    log_output.append(line)

    return contigs


def check_covered_bad_regions(
    nodes, consensus, min_ambiguous, max_distance, ambig_char
):
    """Check covered bad regions.

    Args:
    ----
        nodes (Any): Value for nodes.
        consensus (Any): Value for consensus.
        min_ambiguous (Any): Value for min ambiguous.
        max_distance (Any): Value for max distance.
        ambig_char (Any): Value for ambig char.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    x_indices = []
    current_group = []
    regions = []

    start, stop = find_index_pair(consensus, ambig_char)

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
                regions.append((current_group[0], current_group[-1] + 1))
            current_group = [num]

    if current_group:
        if len(current_group) >= min_ambiguous:
            regions.append((current_group[0], current_group[-1] + 1))

    # MERGE
    merge_occured = True
    while merge_occured:
        merge_occured = False
        for (i, region_a), (j, region_b) in combinations(enumerate(regions), 2):
            # gap_between = region_a[1], region_b[0]
            aa_gap_region = floor(region_a[1] / 3), ceil(region_b[0] / 3)
            seqs_in_gap = [
                (node.start, node.end)
                for node in nodes
                if get_overlap(
                    node.start, node.end, aa_gap_region[0], aa_gap_region[1], 1
                )
            ]
            if seqs_in_gap:
                all_overlap = True
                cr_start, cr_end = seqs_in_gap[0]
                for start, end in seqs_in_gap[1:]:
                    if get_overlap(cr_start, cr_end, start, end, 1) is None:
                        all_overlap = False
                        break
                    else:
                        cr_start, cr_end = min(cr_start, start), max(cr_end, end)

                if all_overlap:
                    regions[i] = (region_a[0], region_b[1])
                    regions[j] = None
                    merge_occured = True
                    break

        regions = [i for i in regions if i]

    if regions:
        return regions, consensus

    return [(None, None)], consensus


def can_merge(overlap_nt: int, a: str, b: str) -> tuple[bool, int, int]:
    """Returns (ok, distance, allowed). Distance is 0 for perfect case.

    Args:
    ----
        overlap_nt (int): int value for overlap nt.
        a (str): str value for a.
        b (str): str value for b.
    Returns:
    -------
        tuple[bool, int, int]: True when the operation succeeds or condition is met; otherwise False.
    """
    # Case 1: perfect match with >=10 nt
    if overlap_nt >= 10 and is_same_kmer(a, b):
        return True, 0, 0

    # Case 2: overlap > 15 nt with limited mismatches
    if overlap_nt > 15:
        # Compute Hamming-like constrained distance already used elsewhere
        dist = constrained_distance(a, b)
        # Floored, not max(2, ...): that floor let a 16nt overlap carry 12.5%.
        allowed = int(MERGE_MISMATCH_RATE * overlap_nt)
        if dist <= allowed:
            return True, dist, allowed

    return False, 0, 0


def scan_extend(node, nodes, i, merged, log_output=None, debug=0, record_merges=False):
    """Scan extend.

    Args:
    ----
        node (Any): Value for node.
        nodes (Any): Value for nodes.
        i (Any): Index/value used in scan_extend.
        merged (Any): Value for merged.
        log_output (Any): Value for log output.
        debug (Any): Debug level.
        record_merges (Any): Value for record merges.
    Returns:
    -------
        Any: Computed result for scan extend.
    """
    merge_occured = True
    merged_count = 0

    # Reads already rejected against this contig. The restart re-tests them all,
    # but a rejection only stops holding where the contig changed -- and it
    # changes only over the merged read's span. Scan order is unaffected.
    rejected = set()

    # To avoid noisy logs, collect a few lines then dump once per call
    local_logs = []
    while merge_occured:
        merge_occured = False
        # Constant across the pass: the contig only changes as the pass ends.
        node_seq = node.nt_sequence
        node_start, node_end = node.start * 3, node.end * 3

        for j, node_b in enumerate(
            nodes
        ):  # When merge occurs start again at the beginning with highest count
            if j in merged or j in rejected:
                continue
            if i == j:
                continue
            overlap_coords = get_overlap(
                node_start, node_end, node_b.start * 3, node_b.end * 3, 1
            )

            if overlap_coords:
                start, stop = overlap_coords
                overlap_amount = stop - start

                kmer_a = node_seq[start:stop]
                kmer_b = node_b.nt_sequence[start:stop]

                ok_merge, _, _ = can_merge(overlap_amount, kmer_a, kmer_b)
                if not ok_merge:
                    rejected.add(j)
                    continue
            else:
                rejected.add(j)
                continue

            merged.add(j)
            merged_count += 1

            overlap_coord = overlap_coords[0]
            merge_occured = True
            node.extend(node_b, overlap_coord)

            nodes[j] = None
            # Contig changed over this span; overlapping rejections are stale.
            if rejected:
                b_start, b_end = node_b.start, node_b.end
                rejected.difference_update({
                    k for k in rejected
                    if nodes[k] is not None
                    and nodes[k].start < b_end and nodes[k].end > b_start
                })
            if record_merges and log_output is not None:
                tag = (
                    node.codename
                    if getattr(node, "codename", None)
                    else node.header
                )
                local_logs.append(
                    f"   - merged {node_b.header} into {tag} "
                    f"(overlap {overlap_amount} nt; perfect k-mer)"
                )
            break  # restart scanning from beginning after a merge

    # Emit a compact summary for this scan
    if record_merges and log_output is not None and merged_count > 0 and debug:
        tag = node.codename if getattr(node, "codename", None) else node.header
        log_output.append(f"scan_extend(): {tag} grew by {merged_count} read(s)")
        for line in local_logs:
            log_output.append(line)

    return node


def sweep_extend(node, nodes, i, merged, log_output=None, debug=0, record_merges=False):
    """Assemble by sweeping: merge as the scan finds, without restarting.

    scan_extend restarts after every merge so the contig can reach back for
    reads it could not take before. That reach-back is real -- it produces
    larger contigs -- but it costs a pass over the gene per merge. Where a gene
    holds tens of thousands of reads that is quadratic and the stage stops
    finishing, so above ASSEMBLY_SWEEP_READS this trades those joins for one
    pass per round: merge what fits as the scan reaches it, then rescan until a
    pass merges nothing.
    """
    merged_count = 0
    local_logs = []

    merge_occured = True
    while merge_occured:
        merge_occured = False
        node_seq = node.nt_sequence
        node_start, node_end = node.start * 3, node.end * 3

        for j, node_b in enumerate(nodes):
            if j in merged or i == j or node_b is None:
                continue
            coords = get_overlap(
                node_start, node_end, node_b.start * 3, node_b.end * 3, 1
            )
            if not coords:
                continue
            begin, stop = coords
            overlap_amount = stop - begin
            if not can_merge(overlap_amount, node_seq[begin:stop],
                             node_b.nt_sequence[begin:stop])[0]:
                continue

            merged.add(j)
            merged_count += 1
            merge_occured = True
            node.extend(node_b, begin)
            nodes[j] = None
            # Contig grew; compare the rest of the pass against what it is now.
            node_seq = node.nt_sequence
            node_start, node_end = node.start * 3, node.end * 3
            if record_merges and log_output is not None:
                tag = node.codename if getattr(node, "codename", None) else node.header
                local_logs.append(
                    f"   - merged {node_b.header} into {tag} "
                    f"(overlap {overlap_amount} nt; perfect k-mer)"
                )

    if record_merges and log_output is not None and merged_count > 0 and debug:
        tag = node.codename if getattr(node, "codename", None) else node.header
        log_output.append(f"sweep_extend(): {tag} grew by {merged_count} read(s)")
        for line in local_logs:
            log_output.append(line)

    return node


def _kick_contributors(
    contigs,
    protected_headers,
    kicked_nodes,
    changes_made_ref,
    log_output=None,
    debug=0,
    reason="",
    tally=None,
):
    """Remove contributors.

    Args:
    ----
        contigs (Any): Value for contigs.
        protected_headers (Any): Value for protected headers.
        kicked_nodes (Any): Value for kicked nodes.
        changes_made_ref (Any): Value for changes made ref.
        log_output (Any): Value for log output.
        debug (Any): Debug level.
        reason (Any): Value for reason.
    Returns:
    -------
        None: None.
    """
    kicked_any = False
    for c in contigs:
        for h in [c.header, *c.children]:
            if h in protected_headers or h in kicked_nodes:
                continue
            kicked_nodes.add(h)
            kicked_any = True
            if tally is not None:
                tally[reason] += 1
            if log_output is not None and debug:
                log_output.append(f"Kicked >{h} ({reason})")
    if kicked_any:
        changes_made_ref[0] = True


def simple_assembly(nodes):
    """Greedily merge contigs by extending high-count seed nodes.

    Args:
    ----
        nodes (Any): Value for nodes.
    Returns:
    -------
        Any: Computed result for simple assembly.
    """
    nodes.sort(key=lambda x: x.count, reverse=True)
    extend = sweep_extend if len(nodes) > ASSEMBLY_SWEEP_READS else scan_extend
    merged = set()
    for i, node in enumerate(nodes):
        if i in merged:
            continue
        nodes[i] = extend(node, nodes, i, merged)

    nodes = [node for node in nodes if node is not None]

    return nodes


def _same_molecule(a, b, threshold=CONTIG_ALIGN_IDENTITY):
    """Do these two contigs carry the same sequence, wherever the MSA put it?

    The contest compares contigs column by column, which measures layout, not
    sequence: a rival whose residues ARE the winner's can score as low as 0.50
    simply for sitting in different columns. Comparing the gap-collapsed
    sequences answers the question actually being asked.
    """
    if not a or not b:
        return False
    if a in b or b in a:
        return True
    matcher = SequenceMatcher(None, a, b, autojunk=False)
    matched = sum(block.size for block in matcher.get_matching_blocks())
    return matched / min(len(a), len(b)) >= threshold


def _column_map(winner, rival):
    """Map the rival contig's columns onto the winner's, residue by residue.

    _same_molecule already aligns the two gap-collapsed contigs to decide they
    are one molecule; its matching blocks ARE the correspondence. The winner is
    already placed, so mapping rival column to winner column needs nothing more
    than reading that alignment back out.

    Only matched residues get a target. An unmatched one has no column anyone
    has vouched for, so the read carrying it is left where it is rather than
    guessed at.
    """
    win_res = winner.sequence.replace("-", "")
    riv_res = rival.sequence.replace("-", "")
    win_cols = [c for c, ch in enumerate(winner.sequence) if ch != "-"]
    riv_cols = [c for c, ch in enumerate(rival.sequence) if ch != "-"]
    mapping = {}
    for tag, i1, i2, j1, j2 in SequenceMatcher(None, win_res, riv_res,
                                               autojunk=False).get_opcodes():
        # A substitution is still a correspondence -- the residue differs, the
        # position does not. Exact matches only would refuse a read over one.
        if tag == "equal" or (tag == "replace" and i2 - i1 == j2 - j1):
            for k in range(j2 - j1):
                mapping[riv_cols[j1 + k]] = win_cols[i1 + k]
        # insert / unequal replace: no winner column exists, so nothing to map.
    return mapping


def _remap(aa_seq, nt_seq, mapping):
    """Move a read onto the winner's columns. Returns None if it cannot be.

    A pure column permutation: residue order and count never change, and the
    codon moves with its residue, so the AA-to-NT correspondence is preserved by
    construction. Refuses rather than approximates: a residue the winner has no
    column for leaves its read where it was, which is what happened before.
    """
    aa_out = ["-"] * len(aa_seq)
    nt_out = ["-"] * len(nt_seq)
    for col, char in enumerate(aa_seq):
        if char == "-":
            continue
        target = mapping.get(col)
        if target is None:
            return None
        aa_out[target] = char
        codon = nt_seq[col * 3:col * 3 + 3]
        if len(codon) != 3:
            return None
        nt_out[target * 3:target * 3 + 3] = codon
    aa_new, nt_new = "".join(aa_out), "".join(nt_out)
    if aa_new.replace("-", "") != aa_seq.replace("-", ""):
        return None
    if nt_new.replace("-", "") != nt_seq.replace("-", ""):
        return None
    return aa_new, nt_new


def contigs_that_resolve(possible_contigs, nodes_out_of_region, min_overlap=0.25):
    """Select contigs that can resolve out-of-region nodes.

    Args:
    ----
        possible_contigs (Any): Value for possible contigs.
        nodes_out_of_region (Any): Value for nodes out of region.
        min_overlap (Any): Value for min overlap.
    Returns:
    -------
        Any: Computed result for contigs that resolve.
    """
    contigs = []
    for contig in possible_contigs:
        # Check if contig is longer than 200bp and immediately pass it if so
        if (contig.end - contig.start) * 3 > 200:
            contigs.append(contig)
            continue
        for node in nodes_out_of_region:
            overlap_coords = get_overlap(
                contig.start, contig.end, node.start, node.end, 1
            )
            if overlap_coords is None:
                continue

            percent = (overlap_coords[1] - overlap_coords[0]) / min(
                contig.end - contig.start, node.end - node.start
            )
            if percent < min_overlap:
                continue

            contigs.append(contig)
            break

    return contigs


def _region_consensus(pairs, threshold, use_dupes):
    """NT consensus of ``(header, sequence)`` pairs, as get_regions scans it."""
    sequences = [x[1] for x in pairs]
    if use_dupes:
        consensus_seq = make_duped_consensus(pairs, threshold)
    else:
        consensus_seq = dumb_consensus(sequences, threshold, 0)
    return convert_consensus(sequences, consensus_seq)


def get_regions(
    seqeunces,
    nodes,
    threshold,
    use_dupes,
    minimum_ambig,
    minimum_distance=15,
    ambig_char="X",
):
    """Return regions.

    Args:
    ----
        seqeunces (Any): Value for seqeunces.
        nodes (Any): Value for nodes.
        threshold (Any): Threshold used for threshold.
        use_dupes (Any): Boolean flag controlling whether to use duplicate counts.
        minimum_ambig (Any): Value for minimum ambig.
        minimum_distance (Any): Value for minimum distance.
        ambig_char (Any): Value for ambig char.
    Returns:
    -------
        Any: Computed result for get regions.
    """
    consensus_seq = _region_consensus(seqeunces, threshold, use_dupes)
    return check_covered_bad_regions(
        nodes, consensus_seq, minimum_ambig, minimum_distance, ambig_char
    )


def get_score(
    contigs, flex_consensus_counts, nodes, max_score, contig_depth_reward, log_output, debug
):
    """Return score.

    Args:
    ----
        contigs (Any): Value for contigs.
        flex_consensus_counts (Dict[int, Counter]): Per-column ref-char
            counts; lookup is O(1) vs the previous list .count() per char.
        nodes (Any): Value for nodes.
        max_score (Any): Value for max score.
        contig_depth_reward (Any): Value for contig depth reward.
        log_output (Any): Value for log output.
        debug (Any): Debug level.
    Returns:
    -------
        Any: Computed result for get score.
    """
    if debug > 1:
        _header_to_node = {n.header: n for n in nodes}

    with_identity = []
    for node in contigs:
        matches = 0
        for i in range(node.start, node.end):
            col_counts = flex_consensus_counts.get(i)
            if col_counts is None:
                continue
            matches += min(col_counts[node.sequence[i]], max_score)

        score = matches * (1 + (len(node.children) * contig_depth_reward))

        length = node.end - node.start
        children = node.get_children()
        if debug:
            log_output.append(
                f"{node.codename} with ({len(children)}: {', '.join(children)})\nhas a score of {score} over {length} AA\n{node.nt_sequence}\n"
            )

        consists_of = []
        if debug > 1:
            for header in node.children:
                child = _header_to_node.get(header)
                if child is not None:
                    consists_of.append(child)

        consists_of.sort(key=lambda x: x.start)
        for child_node in consists_of:
            log_output.append(f">{child_node.header}\n{child_node.nt_sequence}")

        with_identity.append((node, score, length))

    return with_identity


def _shared_score(node, lo, hi, flex_consensus_counts, max_score):
    """Reference-match score of one contig over columns lo..hi."""
    total = 0
    for i in range(lo, hi):
        col_counts = flex_consensus_counts.get(i)
        if col_counts is not None:
            total += min(col_counts[node.sequence[i]], max_score)
    return total


def _shared_column_challenge(ranked, flex_consensus_counts, max_score):
    """Return the leading (contig, score, length) entry and the headers it beat.

    Starts from the top summed score; any contig contesting the leader with at
    least CHALLENGE_MIN_COLS shared columns, and scoring CHALLENGE_MARGIN times
    better against the references on those columns, takes the lead.
    """
    def shared_score(node, lo, hi):
        return _shared_score(node, lo, hi, flex_consensus_counts, max_score)

    best = ranked[0]
    beaten = set()
    changed = True
    while changed:
        changed = False
        lead = best[0]
        for entry in ranked:
            other = entry[0]
            if other is lead or other.header in beaten:
                continue
            lo, hi = max(lead.start, other.start), min(lead.end, other.end)
            shorter = min(lead.end - lead.start, other.end - other.start)
            if hi - lo < CHALLENGE_MIN_COLS or (hi - lo) / shorter < MIN_RIVAL_OVERLAP:
                continue
            if shared_score(other, lo, hi) >= CHALLENGE_MARGIN * shared_score(lead, lo, hi):
                beaten.add(lead.header)
                best = entry
                changed = True
                break
    return best, beaten


def do_gene(
    gene,
    aa_input,
    nt_input,
    use_dupes,
    resolve_consensus,
    region_min_ambig,
    debug,
):
    # --- Tunables / constants (kept same as existing defaults) ---
    """Run gene.

    Args:
    ----
        gene (Any): Gene identifier.
        aa_input (Any): Value for aa input.
        nt_input (Any): Value for nt input.
        use_dupes (Any): Boolean flag controlling whether to use duplicate counts.
        resolve_consensus (Any): Value for resolve consensus.
        region_min_ambig (Any): Value for region min ambig.
        debug (Any): Debug level.
    Returns:
    -------
        Any: (aa_out, nt_out, log_output, had_region, kicks, unresolved,
            contig_records) -- surviving (header, seq) pairs plus per-gene stats.
    """
    kicks = 0
    max_score = 8  # scoring cap per column
    min_children = 4  # minimum children for a contig to be considered
    contig_depth_reward = 0.001  # score bonus per child
    tie_breaker_percent = 1.10  # 1.10x window for tiebreak decisions
    min_contig_bp = 100  # minimum contig length in bp
    tiebreak_min_score = (
        150  # Only keep best-set contigs if the top post-tiebreak score >= this
    )
    contig_read_overlap = 0.1  # min contig/read overlap to judge a read
    min_ambig_overlap_chars = 10  # min overlap chars into ambiguous regions
    region_overlap = 0.15  # min overlap percent into ambiguous regions

    # --- State / outputs ---
    kicked_nodes = set()
    protected_headers = (
        set()
    )  # anything added here will never be kicked later (throughout recursion)
    unresolved = []
    log_output = []
    # What resolve did, so the report can say it rather than infer it.
    stats = Counter()
    kick_reasons = Counter()
    # Contig competition per resolve pass: the winner and every alternative it
    # beat. A long loser is a paralog; a short one is a fragment.
    contig_records = []

    # --- Load inputs ---
    aa_gene = path.join(aa_input, gene)
    nt_gene = gene.replace(".aa.", ".nt.")
    raw_nodes = list(parse_fasta(path.join(nt_input, nt_gene)))

    # --- Early exit if no ambiguous region in consensus ---
    # Kept for the region scan below, which usually runs on the same input.
    raw_consensus = _region_consensus(raw_nodes, resolve_consensus, use_dupes)
    rstart, rend = find_index_pair(raw_consensus, "X")
    gene_has_mismatch = raw_consensus[rstart:rend].find("X") != -1
    if not gene_has_mismatch:
        return (list(parse_fasta(aa_gene)), raw_nodes, log_output, False,
                kicks, unresolved, contig_records, {})

    if debug:
        log_output.append(f"Log output for {gene}\n")

    # --- Build NODEs map (header->NODE) ---
    nodes = {
        header: NODE(
            header, "", int(header.split("|")[5]), sequence, None, None, [], None, False
        )
        for header, sequence in raw_nodes
    }

    # --- Build flexible consensus from AA reads ---
    # Per-column Counter map; replaces prior defaultdict(list) so get_score
    # can do O(1) lookups instead of list.count() per character.
    # One vote per reference taxon: a taxon with n variants gives each 1/n.
    flex_consensus_counts: dict = defaultdict(Counter)
    raw_aa = list(parse_fasta(aa_gene))
    ref_taxon_variants = Counter(
        header.split("|")[1] for header, _ in raw_aa if header.endswith(".")
    )
    # The floor was set when every reference row voted. Scale it by what a
    # column matching every reference scores now against then (both capped),
    # so it asks for the same agreement; one row per taxon leaves it as is.
    if ref_taxon_variants:
        tiebreak_min_score = round(
            tiebreak_min_score
            * min(len(ref_taxon_variants), max_score)
            / min(sum(ref_taxon_variants.values()), max_score),
            1,
        )
    for header, sequence in raw_aa:
        if header.endswith("."):
            weight = 1 / ref_taxon_variants[header.split("|")[1]]
            start, end = find_index_pair(sequence, "-")
            for i, bp in enumerate(sequence[start:end], start):
                flex_consensus_counts[i][bp] += weight
            continue

        if header in nodes:
            parent = nodes[header]
            parent.sequence = sequence
            parent.start, parent.end = find_index_pair(sequence, "-")

    nodes = list(nodes.values())
    header_to_node = {node.header: node for node in nodes}
    # Reads re-placed onto a winner's columns, applied to the output at the end.
    remapped = {}

    # --- Recursive ambiguous-region resolution ---
    recursion_limit = 5
    region_pairs = [(i.header, i.nt_sequence) for i in nodes]
    if region_pairs == raw_nodes:
        # Same headers and sequences in the same order: reuse the consensus.
        regions, consensus_seq = check_covered_bad_regions(
            nodes, raw_consensus, region_min_ambig, 15, "X"
        )
    else:
        regions, consensus_seq = get_regions(
            region_pairs,
            nodes,
            resolve_consensus,
            use_dupes,
            region_min_ambig,
        )
    changes_made = True
    had_region = False

    while regions[0][0] is not None and changes_made and recursion_limit >= 0:
        had_region = True
        recursion_limit -= 1
        changes_made = False

        for start, end in regions:
            nodes = [node for node in nodes if node.header not in kicked_nodes]
            if debug:
                log_output.append(f"Found region between {start} - {end}")
                log_output.append(f"{consensus_seq}\n")

            # Partition reads by whether they overlap the ambiguous region
            nodes_in_region, nodes_out_of_region = [], []
            for node in nodes:
                coords = get_overlap(node.start * 3, node.end * 3, start, end, 1)
                overlap_amount = 0 if coords is None else coords[1] - coords[0]
                percent = (
                    0
                    if coords is None
                    else overlap_amount / ((node.end - node.start) * 3)
                )
                if (
                    percent < region_overlap
                    and overlap_amount < min_ambig_overlap_chars
                ):
                    nodes_out_of_region.append(node)
                else:
                    nodes_in_region.append(node)

            # Try to assemble contigs inside the region
            merged_nodes = simple_assembly(copy.deepcopy(nodes_in_region))
            possible_contigs = [node for node in merged_nodes if node.is_contig]

            # Keep only contigs that can help resolve (overlap outside region)
            contigs = contigs_that_resolve(possible_contigs, nodes_out_of_region)
            for i, node in enumerate(contigs):
                node.codename = f"Contig{i}"

            # If we couldn’t resolve this region at all: mass-kick UNLESS protected
            # >>> NEW: extend kept contigs into the flanks BEFORE scoring <<<
            contigs = extend_contigs_with_flanks(
                contigs, nodes_out_of_region, log_output=log_output, debug=debug
            )
            # Candidate contigs that actually look like contigs
            contigs = [
                contig
                for contig in contigs
                if (
                    len(contig.children) >= min_children
                    and (
                        len(contig.nt_sequence) - contig.nt_sequence.count("-")
                        >= min_contig_bp
                    )
                )
            ]

            if not contigs:
                for read in nodes_in_region:
                    if read.header in protected_headers:
                        if debug:
                            log_output.append(
                                f"Skipped kick of >{read.header} (protected; no-contig resolution)"
                            )
                        continue
                    kicked_nodes.add(read.header)
                    changes_made = True
                    kick_reasons["no contig resolved the region"] += 1
                    if debug:
                        log_output.append(
                            f"Kicked >{read.header} due to no contig resolution in gene\n"
                        )
                        if debug > 1:
                            log_output.append(f"{read.nt_sequence}\n")
                continue

            # Score contigs (tie-aware: only apply floor if there’s a real tie)
            with_identity = get_score(
                contigs,
                flex_consensus_counts,
                nodes,
                max_score,
                contig_depth_reward,
                log_output,
                debug,
            )
            with_identity.sort(key=lambda x: x[1], reverse=True)
            lead, beaten = _shared_column_challenge(
                with_identity, flex_consensus_counts, max_score
            )
            if beaten:
                stats["contigs_beaten_on_shared_columns"] += len(beaten)
                with_identity = [lead] + [e for e in with_identity if e is not lead]
            best_contig, best_score, _ = with_identity[0]
            import os as _os
            if _os.environ.get("DUMP_CONTIGS") and gene.startswith(_os.environ["DUMP_CONTIGS"]):
                import json as _j
                with open("/tmp/contigs.json", "a") as _f:
                    _f.write(_j.dumps([
                        {"header": c.header, "score": sc, "start": c.start,
                         "end": c.end, "children": len(c.children),
                         "aa": c.sequence, "nt": c.nt_sequence}
                        for c, sc, _m in with_identity]) + "\n")

            # Only contigs contesting the winner's territory may be judged
            # against it; the rest are different parts of the gene, not rivals.
            win_span = best_contig.end - best_contig.start
            rivals = [with_identity[0]]
            for entry in with_identity[1:]:
                other = entry[0]
                shared = min(best_contig.end, other.end) - max(
                    best_contig.start, other.start
                )
                shorter = min(win_span, other.end - other.start)
                if shorter > 0 and shared / shorter >= MIN_RIVAL_OVERLAP:
                    rivals.append(entry)

            # A rival carrying the winner's sequence conflicts in nothing: the
            # split was MSA layout. Absorb it and keep its reads.
            if len(rivals) > 1:
                win_res = best_contig.sequence.replace("-", "")
                keep, absorbed = [rivals[0]], []
                for entry in rivals[1:]:
                    oth = entry[0].sequence.replace("-", "")
                    if _same_molecule(oth, win_res):
                        absorbed.append(entry)
                    else:
                        keep.append(entry)
                stats["contigs_absorbed"] += len(absorbed)
                for contig, _s, _m in absorbed:
                    # Keeping a read is not placing it: left where it is, it
                    # still carries the disagreement. Move it onto the winner.
                    mapping = _column_map(best_contig, contig)
                    moved = 0
                    for child in [contig.header, *contig.children]:
                        node = header_to_node.get(child)
                        result = None
                        if node is not None and node.sequence is not None:
                            result = _remap(node.sequence, node.nt_sequence, mapping)
                        if result is None:
                            # No winner column for some residue, so it cannot
                            # be put right. Drop it rather than keep it wrong.
                            if child not in protected_headers:
                                kicked_nodes.add(child)
                                kick_reasons["not placed and dropped"] += 1
                                stats["reads_not_placed_and_dropped"] += 1
                                changes_made = True
                            continue
                        node.sequence, node.nt_sequence = result
                        node.start, node.end = find_index_pair(node.sequence, "-")
                        remapped[child] = result
                        protected_headers.add(child)
                        moved += 1
                        stats["reads_replaced"] += 1
                        stats["reads_kept_by_absorption"] += 1
                    if debug:
                        log_output.append(
                            f"Absorbed >{contig.header} into the winner "
                            f"({len(contig.children)} reads retained, {moved} re-placed)"
                        )
                rivals = keep

            win_len = best_contig.end - best_contig.start
            if win_len > 0 and len(rivals) > 1:
                for contig, score, _meta in rivals[1:]:
                    alt_len = contig.end - contig.start
                    # Identity over the shared columns. Score is against the
                    # REFERENCE, so a tie says nothing about how alike two
                    # contigs are: allele-like, or a collapsed paralog.
                    ov_start = max(best_contig.start, contig.start)
                    ov_end = min(best_contig.end, contig.end)
                    identity = (
                        round(_overlap_identity(
                            best_contig.sequence, contig.sequence, ov_start, ov_end
                        ), 4)
                        if ov_end > ov_start else None
                    )
                    # can_merge works on nucleotides, so AA-identical contigs can
                    # still be too divergent to join. Record both to tell an
                    # assembly failure apart from a real difference.
                    nt_identity = (
                        round(_overlap_identity(
                            best_contig.nt_sequence, contig.nt_sequence,
                            ov_start * 3, ov_end * 3,
                        ), 4)
                        if ov_end > ov_start else None
                    )
                    overlap_cols = max(0, ov_end - ov_start)
                    gap_frac = would_merge = None
                    if ov_end > ov_start:
                        ka = best_contig.nt_sequence[ov_start * 3:ov_end * 3]
                        kb = contig.nt_sequence[ov_start * 3:ov_end * 3]
                        gaps = sum(1 for x, y in zip(ka, kb) if x == "-" or y == "-")
                        gap_frac = round(gaps / max(1, len(ka)), 4)
                        would_merge = can_merge(len(ka), ka, kb)[0]
                    contig_records.append({
                        "identity": identity,
                        "nt_identity": nt_identity,
                        # Gaps aside, is this rival literally the winner's
                        # residues? Then it is one molecule the MSA laid out
                        # two ways, not a competitor.
                        "contained": (
                            contig.sequence.replace("-", "")
                            in best_contig.sequence.replace("-", "")
                        ),
                        "gap_frac": gap_frac,
                        "would_merge": would_merge,
                        "overlap_cols": overlap_cols,
                        "score_ratio": round(best_score / score, 3) if score else None,
                        # Below can_merge's minimum the two never had a chance to
                        # join, so this is fragmentation, not a rival sequence.
                        "comparable": overlap_cols * 3 > MIN_COMPARABLE_OVERLAP_NT,
                        "winner_len": win_len,
                        "winner_score": round(best_score, 3),
                        "winner_reads": len(best_contig.children),
                        "alt_len": alt_len,
                        "alt_score": round(score, 3),
                        "alt_reads": len(contig.children),
                        "length_ratio": round(alt_len / win_len, 3),
                        "tied": get_score_difference(best_score, score) < tie_breaker_percent,
                    })

            # 1) Build the tie cohort by PERCENT ONLY (no floor yet)
            tiebreak_cohort = [
                (contig, score, meta)
                for (contig, score, meta) in rivals
                if get_score_difference(best_score, score) < tie_breaker_percent
                and contig.header not in beaten
            ]

            if len(tiebreak_cohort) >= 2:
                # -- Real tie detected --

                # (B) Apply the FLOOR within the tied cohort
                best_set = [
                    contig
                    for (contig, score, _) in tiebreak_cohort
                    if score >= tiebreak_min_score
                ]

                if not best_set:
                    # Best < floor ⇒ everyone < floor → kick all unprotected contig contributors for this region
                    already_kicked = len(kicked_nodes)
                    changes_made_box = [changes_made]
                    _kick_contributors(
                        [c for (c, _, _) in rivals],
                        protected_headers,
                        kicked_nodes,
                        changes_made_box,
                        reason="every contig below the score floor",
                        tally=kick_reasons,
                    )
                    changes_made = changes_made_box[0]

                    if debug:
                        log_output.append(
                            f"[POST-TIEBREAK] best={best_score:.1f} < {tiebreak_min_score}; "
                            f"all {len(kicked_nodes) - already_kicked} contig reads kicked due to failing the floor."
                        )
                        log_output.append(
                            f"[DETAIL] Tie detected (n={len(tiebreak_cohort)}), but none met the minimum score threshold "
                            f"({tiebreak_min_score}). All reads associated with tied contigs removed."
                        )
                    # Skip the rest of this region (do not run the per-read loop)
                    continue

                # (C) Protect contributors to the winners within the tied cohort
                retain_headers = set()
                for contig in best_set:
                    retain_headers.add(contig.header)
                    retain_headers.update(contig.children)
                protected_headers.update(retain_headers)

                # (A) Kick rivals outside the tie window; a flank read they share
                # with a winner is protected above.
                inside_headers = {c.header for (c, _, _) in tiebreak_cohort}
                changes_made_box = [changes_made]
                _kick_contributors(
                    [c for (c, _, _) in rivals if c.header not in inside_headers],
                    protected_headers,
                    kicked_nodes,
                    changes_made_box,
                    log_output=log_output,
                    debug=debug,
                    reason="outside the tie window",
                    tally=kick_reasons,
                )
                changes_made = changes_made_box[0]

                # Log the losers that failed the floor individually
                losers = [
                    (contig, score)
                    for (contig, score, _) in tiebreak_cohort
                    if score < tiebreak_min_score
                ]
                if debug and losers:
                    log_output.append(
                        f"[TIEBREAK] {len(losers)} contigs in tie group failed floor (<{tiebreak_min_score}) "
                        f"and were kicked. Survivors: {len(best_set)}"
                    )
                    for contig, score in losers:
                        log_output.append(
                            f" - Contig >{contig.header} kicked (score={score:.1f}) < floor={tiebreak_min_score}"
                        )
                # Actually kick losers that failed the floor (inside the tie cohort)
                if losers:
                    changes_made_box = [changes_made]
                    _kick_contributors(
                        [c for c, _ in losers],
                        protected_headers,
                        kicked_nodes,
                        changes_made_box,
                        log_output=log_output,
                        debug=debug,
                        reason=f"failed tiebreak floor < {tiebreak_min_score}",
                        tally=kick_reasons,
                    )
                    changes_made = changes_made_box[0]
                # Choose representative = highest-scoring among winners
                best_headers = {c.header for c in best_set}
                best_contig = max(
                    (
                        (c, s)
                        for (c, s, _) in tiebreak_cohort
                        if c.header in best_headers
                    ),
                    key=lambda x: x[1],
                )[0]

            else:
                # -- No tie --
                # Keep the sole top contig; do NOT apply the floor
                best_set = [best_contig]
                protected_headers.add(best_contig.header)
                protected_headers.update(best_contig.children)
                # Kick contributors to non-winning contigs (so merged flanks don’t survive)
                other_contigs = [c for (c, _, _) in rivals[1:]]
                if other_contigs:
                    changes_made_box = [changes_made]
                    _kick_contributors(
                        other_contigs,
                        protected_headers,
                        kicked_nodes,
                        changes_made_box,
                        log_output=log_output,
                        debug=debug,
                        reason="non-winning contig (no-tie)",
                        tally=kick_reasons,
                    )
                    changes_made = changes_made_box[0]

            if debug:
                log_output.append(
                    f"\nBest contig: {best_contig.codename}\n\nComparing against reads"
                )

            # Compare reads in-region against the chosen best contig
            for i, read in enumerate(nodes_in_region):
                # Never kick protected reads (e.g., best-set contributors)
                if read.header in protected_headers:
                    if debug > 1:
                        log_output.append(
                            f"Kept >{read.header} (protected from distance-kick)"
                        )
                    continue

                # Compute overlap coords safely before use (avoids NameError)
                overlap_coords = get_overlap(
                    best_contig.start * 3,
                    best_contig.end * 3,
                    read.start * 3,
                    read.end * 3,
                    1,
                )
                if overlap_coords is None:
                    continue

                overlap_amount = overlap_coords[1] - overlap_coords[0]
                overlap_percent = overlap_amount / (
                    min(best_contig.end - best_contig.start, read.end - read.start) * 3
                )
                if overlap_percent < contig_read_overlap:
                    continue

                kmer_node = read.nt_sequence[overlap_coords[0] : overlap_coords[1]]
                kmer_best = best_contig.nt_sequence[
                    overlap_coords[0] : overlap_coords[1]
                ]
                distance = constrained_distance(kmer_node, kmer_best)

                allowed = (
                    max(2, round(READ_KICK_MISMATCH_RATE * overlap_amount))
                    if overlap_amount > 15
                    else 0
                )
                if distance <= allowed:
                    if debug > 1:
                        log_output.append(
                            f"Kept >{read.header} due to matching the best contig "
                            f"({distance} mismatches <= {allowed} over {overlap_amount} overlap)\n{read.nt_sequence}\n"
                        )
                    continue

                # Protected reads already skipped at the top of the loop.
                changes_made = True
                kicked_nodes.add(read.header)
                kick_reasons["too far from the winning contig"] += 1
                if debug:
                    log_output.append(
                        f"Kicked >{read.header} due to distance from best contig "
                        f"({distance} mismatches > {allowed} over {overlap_amount} overlap)\n"
                    )
                if debug > 1:
                    log_output.append(f"{read.nt_sequence}\n")

            # Refresh nodes/regions for next recursion pass
        nodes = [node for node in nodes if node.header not in kicked_nodes]
        if not nodes:
            regions = [(None, None)]
            break
        regions, consensus_seq = get_regions(
            [(i.header, i.nt_sequence) for i in nodes],
            nodes,
            resolve_consensus,
            use_dupes,
            region_min_ambig,
        )
    if regions[0][0] is not None:
        unresolved.append(f"Unresolved region in {gene} - {regions}")

    # --- Collect surviving reads, excluding kicked; return for the fold ---
    nt_out = [(header, remapped[header][1] if header in remapped else seq)
              for header, seq in raw_nodes if header not in kicked_nodes]

    aa_out = []
    for header, seq in raw_aa:
        if header in kicked_nodes:
            kicks += 1
            continue
        aa_out.append((header, remapped[header][0] if header in remapped else seq))
    if not nt_out:
        aa_out = []

    stats.update({f"kick: {reason}": n for reason, n in kick_reasons.items()})
    return aa_out, nt_out, log_output, had_region, kicks, unresolved, contig_records, dict(stats)


@log_worker_errors
def _output_regions(aa_pairs, nt_pairs, threshold, use_dupes, min_ambig):
    """Ambiguous regions left in the sequences actually written out."""
    if not aa_pairs or not nt_pairs:
        return 0
    aa_by_header = {h: s for h, s in aa_pairs if not h.endswith(".")}
    nodes = []
    for header, nt_seq in nt_pairs:
        seq = aa_by_header.get(header)
        if seq is None:
            continue
        node = NODE(header, seq, 0, nt_seq, 0, 0, [], None, False)
        node.start, node.end = find_index_pair(seq, "-")
        nodes.append(node)
    if len(nodes) < 2:
        return 0
    regions, _consensus = get_regions(
        [(n.header, n.nt_sequence) for n in nodes], nodes,
        threshold, use_dupes, min_ambig,
    )
    return sum(1 for start, _end in regions if start is not None)


def process_gene(
    gene,
    aa_input,
    nt_input,
    aa_output,
    nt_output,
    blosum_nt_folder,
    trimmed_folder,
    use_dupes,
    resolve_consensus,
    region_min_ambig,
    internal_consensus_threshold,
    internal_distance_threshold,
    internal_consensus_threshold_nt,
    internal_distance_threshold_nt,
    no_dupes,
    min_depth,
    min_candidate_length,
    min_candidate_overlap,
    verbose,
    compress,
    debug,
):
    """Fold resolve -> internal -> recover for one gene in memory, then write the
    final aa/nt once into the resolve output folder. internal/ and recovered/ are
    never produced; threading the records is equivalent to running the three
    stages on disk. ``trimmed_folder`` is None whenever recovery is not to run
    -- recover is off by default, and it also soft-fails when the trimmed
    inputs are missing (matching recover.main)."""
    # Lazy import: sibling outlier stages, imported here to avoid any
    # package-init import-order cycle with outlier/__init__.
    from . import internal, recover

    # 1. Resolve: assemble contigs, cull disagreeing reads.
    (aa_out, nt_out, log_output, had_region, kicks, unresolved, contig_records,
     stats) = do_gene(
        gene, aa_input, nt_input, use_dupes, resolve_consensus, region_min_ambig, debug,
    )
    recovered = 0
    if nt_out:
        # 2. Internal: kick reads too distant from the gene consensus.
        aa_out, nt_out, _aa_fd, _nt_fd, _aa_c, _nt_c = internal.run_internal_records(
            aa_out, nt_out,
            internal_consensus_threshold, internal_distance_threshold,
            internal_consensus_threshold_nt, internal_distance_threshold_nt,
            no_dupes, min_depth, min_candidate_length, min_candidate_overlap,
        )
        # 3. Recover: re-admit gap-filling kicked reads from trimmed/.
        if aa_out and trimmed_folder is not None:
            nt_gene = gene.replace(".aa.", ".nt.")
            aa_out, nt_out, rec_headers = recover.do_gene(
                nt_gene, blosum_nt_folder, trimmed_folder, aa_input, nt_input,
                aa_output, nt_output, verbose, compress,
                internal_nt_pairs=nt_out, internal_aa_pairs=aa_out,
                return_records=True,
            )
            recovered = len(rec_headers)

    if aa_out and nt_out:
        write_fasta(path.join(aa_output, gene), aa_out, compress)
        write_fasta(path.join(nt_output, gene.replace(".aa.", ".nt.")), nt_out, compress)

    # Ask the detector about what is actually written out. do_gene's own count
    # is its view of its own loop, and says nothing about internal or recover.
    stats["output_regions"] = _output_regions(aa_out, nt_out, resolve_consensus,
                                              use_dupes, region_min_ambig)

    return (log_output, had_region, kicks, unresolved, recovered, contig_records,
            stats)


def main(args, sub_dir):
    """Run the reads resolve entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        sub_dir (Any): Directory containing sub.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    reset_lap()

    folder = args.INPUT
    orthoset_root = Path(run_root(folder, args.orthoset))

    if sub_dir == "trimmed":
        input_folder = Path(orthoset_root, sub_dir)
    else:
        input_folder = Path(orthoset_root, "outlier", sub_dir)
    aa_input = input_folder.joinpath("aa")
    nt_input = input_folder.joinpath("nt")

    logv(f"Processing: {folder}")

    output_folder = Path(orthoset_root, "outlier", "resolve")

    aa_output = output_folder.joinpath("aa")
    nt_output = output_folder.joinpath("nt")

    if not path.exists(aa_output):
        makedirs(str(aa_output), exist_ok=True)
        makedirs(str(nt_output), exist_ok=True)

    # Folded internal + recover inputs. Recover is off unless --enable-recover
    # is passed; when on it pulls kicked reads from trimmed/ against the
    # blosum-surviving header set, and a missing trimmed/ skips it anyway.
    blosum_nt_folder = Path(orthoset_root, "outlier", "blosum", "nt")
    trimmed_folder = Path(orthoset_root, "trimmed")
    if not getattr(args, "enable_recover", False):
        # Off by default, so this is the normal path and says nothing.
        trimmed_folder = None
    elif not trimmed_folder.exists():
        logv(f"WARNING: trimmed folder not found at {trimmed_folder} -- "
             "skipping the recovery step of the reads outlier fold.", level=0)
        trimmed_folder = None
    elif sub_dir != "blosum":
        # Blosum was skipped, so there are no blosum-kicked reads to recover.
        logv(f"WARNING: resolve input is {input_folder}, not blosum output -- "
             "skipping the recovery step of the reads outlier fold.", level=0)
        trimmed_folder = None

    # Internal thresholds, normalized the same way internal.main does.
    internal_consensus_threshold = to_percent(args.internal_consensus_threshold, "internal_consensus_threshold")
    internal_distance_threshold = to_percent(args.internal_distance_threshold, "internal_distance_threshold")
    internal_consensus_threshold_nt = to_percent(args.internal_consensus_threshold_nt, "internal_consensus_threshold_nt")
    internal_distance_threshold_nt = to_percent(args.internal_distance_threshold_nt, "internal_distance_threshold_nt")

    genes = [fasta for fasta in listdir(aa_input) if ".fa" in fasta]

    arguments = [
        (
            gene,
            aa_input,
            nt_input,
            aa_output,
            nt_output,
            blosum_nt_folder,
            trimmed_folder,
            args.use_dupes,
            args.resolve_consensus,
            args.resolve_min_ambig,
            internal_consensus_threshold,
            internal_distance_threshold,
            internal_consensus_threshold_nt,
            internal_distance_threshold_nt,
            args.no_dupes,
            args.min_depth,
            args.min_candidate_length,
            args.min_candidate_overlap,
            args.verbose,
            args.compress,
            args.debug,
        )
        for gene in genes
    ]
    if args.processes > 1:
        with Pool(args.processes) as pool:
            results = pool.starmap(process_gene, arguments)
    else:
        results = [process_gene(*arg) for arg in arguments]

    log_final = []
    ambig_count = 0
    total_kicks = 0
    total_recovered = 0
    total_unresolved = []
    per_gene = []
    totals = Counter()
    for (log, has_ambig, kicks, unresolved, recovered, contigs, stats), arg in zip(
        results, arguments
    ):
        total_unresolved.extend(unresolved)
        ambig_count += 1 if has_ambig else 0
        total_kicks += kicks
        total_recovered += recovered
        totals.update(stats)
        if len(log) > 1:
            log_final.extend(log)
        per_gene.append({
            "gene": arg[0].split(".")[0],
            "ambiguous": bool(has_ambig),
            "kicks": kicks,
            "recovered": recovered,
            "unresolved": len(unresolved),
            "output_regions": stats.get("output_regions", 0),
            "contests": contigs,
        })

    recovered_msg = (
        f" Recovered {total_recovered} reads." if trimmed_folder is not None else ""
    )
    logv(f"{folder}: {ambig_count} ambiguous loci found. Kicked {total_kicks} "
         f"reads total. {len(total_unresolved)} loci left ambiguous."
         f"{recovered_msg}")

    _write_reads_report(per_gene, ambig_count, total_kicks, total_recovered,
                        len(total_unresolved), Path(orthoset_root, "logs"),
                        dict(totals), bool(args.debug))

    if args.debug:
        resolve_log_dir = Path(orthoset_root, "logs")
        resolve_log_dir.mkdir(parents=True, exist_ok=True)
        with open(resolve_log_dir / "resolve.log", "w") as log_file:
            for line in log_final:
                log_file.write(line + "\n")
        with open(resolve_log_dir / "unresolved.log", "w") as log_file:
            for line in total_unresolved:
                log_file.write(line + "\n")

    log_step("Done!", lap=True)

    return True


def _classify(contest):
    """What kind of alternative is this: artifact, allele, or another copy?"""
    if not contest.get("comparable"):
        return "too little overlap to judge"
    identity = contest.get("identity")
    if identity is None:
        return "too little overlap to judge"
    if contest.get("contained") or identity >= HETEROZYGOUS_IDENTITY:
        return "same sequence, laid out differently"
    return "conflicting sequence"


def _write_reads_report(per_gene, ambig_count, kicks, recovered, unresolved, log_dir,
                        totals=None, advanced=False):
    """Write the resolve report: a short account by default, the workings under -d.

    Two audiences. Someone judging whether a taxon's data can be trusted wants a
    handful of numbers and the genes worth a second look. Someone changing this
    code wants to know which of six kick paths fired, and how much of the
    ambiguity resolve removed as opposed to stopped counting. The second is a
    superset, so it is the same report with more sections rather than a
    different one.
    """
    totals = totals or {}
    contested = [(e["gene"], e["contests"]) for e in per_gene if e["contests"]]

    # Alternatives that conflict by SEQUENCE are the ones a human should see.
    # Column identity cannot tell them from an alternative that merely sits in
    # different columns, and those are an alignment artifact, not a second copy.
    candidates = []
    for gene, contests in contested:
        conflicting = [c for c in contests if _classify(c) == "conflicting sequence"]
        if conflicting:
            worst = min(conflicting, key=lambda c: c["identity"])
            candidates.append((gene, worst, len(conflicting)))
    candidates.sort(key=lambda r: r[1]["identity"])

    output_regions = sum(e.get("output_regions", 0) for e in per_gene)
    genes_left_ambiguous = sum(1 for e in per_gene if e.get("output_regions", 0))

    summary = {
        "genes_examined": len(per_gene),
        "genes_with_ambiguous_region": ambig_count,
        # Measured on the sequences actually written out, not on resolve's own
        # view of its loop -- those disagree whenever resolve stops short.
        "genes_still_ambiguous_in_output": genes_left_ambiguous,
        "ambiguous_regions_in_output": output_regions,
        "reads_kicked": kicks,
        "reads_recovered": recovered,
        "reads_kept_by_absorption": totals.get("reads_kept_by_absorption", 0),
        "reads_moved_onto_the_winner": totals.get("reads_replaced", 0),
        "reads_not_placed_and_dropped": totals.get("reads_not_placed_and_dropped", 0),
        "genes_with_a_second_copy_candidate": len(candidates),
    }

    report = {
        "tool": "sapphyre outlier (reads)",
        "heterozygous_identity": HETEROZYGOUS_IDENTITY,
        "contig_align_identity": CONTIG_ALIGN_IDENTITY,
        "summary": summary,
        "second_copy_candidates": [
            {"gene": g, "alternatives": n, **c} for g, c, n in candidates
        ],
    }

    sections = [
        ("Summary", summary_list(list(summary.items()))),
        ("Genes with a second-copy candidate -- an alternative that conflicts by "
         "sequence, not just by placement",
         table(
             ["gene", "alternatives", "identity", "winner len", "winner reads",
              "alt len", "alt reads"],
             [[g, n, f"{c['identity']:.3f}", c["winner_len"], c["winner_reads"],
               c["alt_len"], c["alt_reads"]] for g, c, n in candidates[:200]],
         )),
    ]

    if advanced:
        kick_rows = sorted(
            ((k[len("kick: "):], v) for k, v in totals.items() if k.startswith("kick: ")),
            key=lambda kv: -kv[1],
        )
        shapes = Counter()
        for _gene, contests in contested:
            for contest in contests:
                shapes[_classify(contest)] += 1
        still = [(e["gene"], e["output_regions"]) for e in per_gene
                 if e.get("output_regions", 0)]
        still.sort(key=lambda r: -r[1])

        report["kicks_by_reason"] = dict(kick_rows)
        report["alternative_shapes"] = dict(shapes)
        report["genes_still_ambiguous"] = [
            {"gene": g, "regions": n} for g, n in still
        ]
        sections += [
            ("Why reads were kicked", table(
                ["reason", "reads"], [[r, n] for r, n in kick_rows])),
            ("What the alternatives were", table(
                ["shape", "contests"],
                [[k, v] for k, v in shapes.most_common()])),
            ("Absorption", summary_list([
                ("contigs absorbed into the winner", totals.get("contigs_absorbed", 0)),
                ("their reads, kept instead of kicked",
                 totals.get("reads_kept_by_absorption", 0)),
                ("moved onto the winner's columns", totals.get("reads_replaced", 0)),
                ("not placed and dropped",
                 totals.get("reads_not_placed_and_dropped", 0)),
                ("regions examined", totals.get("regions_examined", 0)),
            ])),
            ("Genes still ambiguous in the output", table(
                ["gene", "regions"], [[g, n] for g, n in still[:200]])),
        ]

    log_dir.mkdir(parents=True, exist_ok=True)
    write_json(report, log_dir / "outlier_report.json")
    write_html(report, log_dir / "outlier_report.html",
               "sapphyre outlier (reads)", sections)



if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre resolve"
    raise RuntimeError(
        MSG,
    )
