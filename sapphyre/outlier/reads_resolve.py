from collections import Counter, defaultdict
from itertools import combinations
from math import ceil, floor
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
import copy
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
from ..utils.core import log_step, logv
from ..utils.common import get_score_difference, log_worker_errors, make_duped_consensus, run_root, to_percent


# Mismatches tolerated when joining two overlapping reads, as a fraction of the
# overlap. A flat budget held long overlaps to a far stricter standard than short
# ones; 2 stays the floor so short overlaps behave as before.
MERGE_MISMATCH_RATE = 0.02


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
        allowed = max(2, round(MERGE_MISMATCH_RATE * overlap_nt))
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

    # To avoid noisy logs, collect a few lines then dump once per call
    local_logs = []
    while merge_occured:
        merge_occured = False

        for j, node_b in enumerate(
            nodes
        ):  # When merge occurs start again at the beginning with highest count
            if j in merged:
                continue
            if i == j:
                continue
            overlap_coords = get_overlap(
                node.start * 3, node.end * 3, node_b.start * 3, node_b.end * 3, 1
            )

            if overlap_coords:
                overlap_amount = overlap_coords[1] - overlap_coords[0]

                kmer_a = node.nt_sequence[overlap_coords[0] : overlap_coords[1]]
                kmer_b = node_b.nt_sequence[overlap_coords[0] : overlap_coords[1]]

                ok_merge, _, _ = can_merge(overlap_amount, kmer_a, kmer_b)
                if not ok_merge:
                    continue

                merged.add(j)
                merged_count += 1

                overlap_coord = overlap_coords[0]
                merge_occured = True
                node.extend(node_b, overlap_coord)

                nodes[j] = None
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


def _kick_contributors(
    contigs,
    protected_headers,
    kicked_nodes,
    changes_made_ref,
    log_output=None,
    debug=0,
    reason="",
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
    merged = set()
    for i, node in enumerate(nodes):
        if i in merged:
            continue
        nodes[i] = scan_extend(node, nodes, i, merged)

    nodes = [node for node in nodes if node is not None]

    return nodes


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


def get_regions(
    seqeunces,
    nodes,
    threshold,
    use_dupes,
    minimum_ambig,
    return_regions,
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
        return_regions (Any): Value for return regions.
        minimum_distance (Any): Value for minimum distance.
        ambig_char (Any): Value for ambig char.
    Returns:
    -------
        Any: Computed result for get regions.
    """
    sequences = [x[1] for x in seqeunces]
    if use_dupes:
        consensus_seq = make_duped_consensus(seqeunces, threshold)
    else:
        consensus_seq = dumb_consensus(sequences, threshold, 0)

    consensus_seq = convert_consensus(sequences, consensus_seq)
    if return_regions:
        return check_covered_bad_regions(
            nodes, consensus_seq, minimum_ambig, minimum_distance, ambig_char
        )
    else:
        rstart, rend = find_index_pair(consensus_seq, ambig_char)
        return consensus_seq[rstart:rend].find(ambig_char) != -1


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
        Any: (aa_out, nt_out, log_output, had_region, kicks, unresolved) -- the
            surviving (header, seq) pairs plus per-gene stats; no longer writes.
    """
    kicks = 0
    max_score = 8  # scoring cap per column
    min_children = 4  # minimum children for a contig to be considered
    contig_depth_reward = 0.001  # score bonus per child
    tie_breaker_percent = 1.10  # 1.15x window for tiebreak decisions :contentReference[oaicite:2]{index=2}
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

    # --- Load inputs ---
    aa_gene = path.join(aa_input, gene)
    nt_gene = gene.replace(".aa.", ".nt.")
    raw_nodes = list(parse_fasta(path.join(nt_input, nt_gene)))

    # --- Early exit if no ambiguous region in consensus ---
    gene_has_mismatch = get_regions(
        raw_nodes, None, resolve_consensus, use_dupes, region_min_ambig, False
    )
    if not gene_has_mismatch:
        return list(parse_fasta(aa_gene)), raw_nodes, log_output, False, kicks, unresolved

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
    flex_consensus_counts: dict = defaultdict(Counter)
    raw_aa = list(parse_fasta(aa_gene))
    for header, sequence in raw_aa:
        if header.endswith("."):
            start, end = find_index_pair(sequence, "-")
            for i, bp in enumerate(sequence[start:end], start):
                flex_consensus_counts[i][bp] += 1
            continue

        if header in nodes:
            parent = nodes[header]
            parent.sequence = sequence
            parent.start, parent.end = find_index_pair(sequence, "-")

    nodes = list(nodes.values())

    # --- Recursive ambiguous-region resolution ---
    recursion_limit = 5
    regions, consensus_seq = get_regions(
        [(i.header, i.nt_sequence) for i in nodes],
        nodes,
        resolve_consensus,
        use_dupes,
        region_min_ambig,
        True,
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
                changes_made = True
                for read in nodes_in_region:
                    if read.header in protected_headers:
                        if debug:
                            log_output.append(
                                f"Skipped kick of >{read.header} (protected; no-contig resolution)"
                            )
                        continue
                    kicked_nodes.add(read.header)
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
            )  # :contentReference[oaicite:2]{index=2}
            with_identity.sort(key=lambda x: x[1], reverse=True)
            best_contig, best_score, _ = with_identity[0]

            # 1) Build the tie cohort by PERCENT ONLY (no floor yet)
            tiebreak_cohort = [
                (contig, score, meta)
                for (contig, score, meta) in with_identity
                if get_score_difference(best_score, score) < tie_breaker_percent
            ]

            if len(tiebreak_cohort) >= 2:
                # -- Real tie detected --

                # (A) Kick anything outside the tie window immediately
                inside_headers = {c.header for (c, _, _) in tiebreak_cohort}
                outside_headers = set()
                for contig, _, _ in with_identity:
                    if contig.header not in inside_headers:
                        outside_headers.add(contig.header)
                        outside_headers.update(contig.children)

                for h in outside_headers:
                    if h not in protected_headers:
                        kicked_nodes.add(h)
                        changes_made = True
                        if debug:
                            log_output.append(
                                f"Kicked >{h} (outside tie window {tie_breaker_percent}x of best)"
                            )

                # (B) Apply the FLOOR within the tied cohort
                best_set = [
                    contig
                    for (contig, score, _) in tiebreak_cohort
                    if score >= tiebreak_min_score
                ]

                if not best_set:
                    # Best < floor ⇒ everyone < floor → nuke all contig contributors for this region
                    contributed_headers = set()
                    for contig, _, _ in with_identity:
                        contributed_headers.add(contig.header)
                        contributed_headers.update(contig.children)

                    for h in contributed_headers:
                        kicked_nodes.add(h)
                    changes_made = True

                    if debug:
                        log_output.append(
                            f"[POST-TIEBREAK] best={best_score:.1f} < {tiebreak_min_score}; "
                            f"all {len(contributed_headers)} contig reads kicked due to failing the floor."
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
                other_contigs = [c for (c, _, _) in with_identity[1:]]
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

                # Compute overlap coords safely before use (avoids NameError) :contentReference[oaicite:4]{index=4}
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
                    max(2, round(MERGE_MISMATCH_RATE * overlap_amount))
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

                # Kick only if not protected
                if read.header in protected_headers:
                    if debug:
                        log_output.append(
                            f"Skipped kick of >{read.header} (protected; would have kicked on distance)"
                        )
                else:
                    changes_made = True
                    kicked_nodes.add(read.header)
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
            True,
        )

    if regions[0][0] is not None:
        unresolved.append(f"Unresolved region in {gene} - {regions}")

    # --- Collect surviving reads, excluding kicked; return for the fold ---
    nt_out = [(header, seq) for header, seq in raw_nodes if header not in kicked_nodes]

    aa_out = []
    for header, seq in raw_aa:
        if header in kicked_nodes:
            kicks += 1
            continue
        aa_out.append((header, seq))
    if not nt_out:
        aa_out = []

    return aa_out, nt_out, log_output, had_region, kicks, unresolved


@log_worker_errors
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
    aa_out, nt_out, log_output, had_region, kicks, unresolved = do_gene(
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

    return log_output, had_region, kicks, unresolved, recovered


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
    for log, has_ambig, kicks, unresolved, recovered in results:
        total_unresolved.extend(unresolved)
        ambig_count += 1 if has_ambig else 0
        total_kicks += kicks
        total_recovered += recovered
        if len(log) > 1:
            log_final.extend(log)

    recovered_msg = (
        f" Recovered {total_recovered} sequences." if trimmed_folder is not None else ""
    )
    logv(f"{folder}: {ambig_count} ambiguous loci found. Kicked {total_kicks} "
         f"sequences total. {len(total_unresolved)} unresolved ambiguous."
         f"{recovered_msg}")

    if args.debug:
        resolve_log_dir = Path(orthoset_root, "logs")
        resolve_log_dir.mkdir(parents=True, exist_ok=True)
        with open(resolve_log_dir / "resolve.log", "w") as log_file:
            for line in log_final:
                log_file.write(line + "\n")
        with open(resolve_log_dir / "unresolved.log", "w") as log_file:
            for line in total_unresolved:
                log_file.write(line + "\n")

    log_step("Done!", elapsed=True)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre resolve"
    raise RuntimeError(
        MSG,
    )
