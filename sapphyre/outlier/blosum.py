"""Outlier Check."""

from __future__ import annotations

import re
from collections import defaultdict
from multiprocessing import get_context
from os import mkdir, path, remove
from pathlib import Path
from statistics import median

from msgspec import Struct
from math import isnan as scalar_isnan
from random import Random
from numpy import float16, isnan, nan, quantile
from sapphyre_tools import (
    blosum62_candidate_to_reference,
    blosum62_distance,
    find_index_pair,
)

from ..utils.directional_cluster.core import set_wall_info
from ..utils.common import _write_filtered_gff, log_worker_errors, run_root, to_percent
from ..utils.directional_cluster import cluster_gene
from ..utils.split_calc import build_ref_columns, cluster_row_metrics, conserved_ref_columns
from ..utils.core import log_step, logerr, logv, reset_lap
from ..utils.parsers import parse_fasta, write_two_line_fasta


# A cloud estimate from one or two pairs is not an estimate. Three pairs is
# the fewest that can disagree, so it is the floor for trusting the fence.
MIN_REF_PAIRS = 3

# Fewest windows a taxon calibration may be fitted on; below it the Tukey fence runs.
MIN_CALIBRATION_WINDOWS = 50

# Scales a median absolute deviation to a normal standard deviation.
MAD_TO_SIGMA = 1.4826

# A clean spread of fence residuals has (median - q25) / (q25 - q05) near 0.7. Above SKEW_LIMIT the median has been
# pulled up by junk (most of the library far from its own references), and the fence is anchored on the lower quartile:
# q25 + LOWER_ANCHOR * (q25 - q05), which equals median + 3 sigma on a normal spread. Needs SKEW_MIN_WINDOWS windows.
SKEW_LIMIT = 2.0
SKEW_MIN_WINDOWS = 500
LOWER_ANCHOR = (0.6745 + 3.0) / (1.6449 - 0.6745)


class Record(Struct):
    id: str
    raw: str
    start: int
    end: int
    sequence: str = None
    upper_bound: float16 = None
    fence_width: float16 = None
    mean_distance: float16 = None
    grade: str = None

    def __str__(self) -> str:
        return self.sequence

    def get_result(self):
        """Return a CSV line of this record's outlier results."""
        return f"{self.id}, {self.mean_distance}, {self.upper_bound}, {self.grade}, {self.fence_width}\n"


def _midpoint_percentile(values, q) -> float:
    """nanpercentile(values, q, method="midpoint") for a small Python list.

    numpy's dispatch dominates at these sizes -- the arrays here hold one entry
    per reference. Bit-exact against numpy over randomised inputs.
    """
    clean = sorted(value for value in values if not scalar_isnan(value))
    length = len(clean)
    if length == 0:
        return nan
    if length == 1:
        return clean[0]
    virtual_index = (q / 100.0) * (length - 1)
    lower = int(virtual_index)
    if lower >= length - 1:
        return clean[-1]
    if virtual_index == lower:
        return clean[lower]
    return (clean[lower] + clean[lower + 1]) / 2.0


def _median_ignoring_nan(values) -> float:
    """nanmedian for a small Python list."""
    clean = sorted(value for value in values if not scalar_isnan(value))
    length = len(clean)
    if length == 0:
        return nan
    middle = length // 2
    if length % 2:
        return clean[middle]
    return (clean[middle - 1] + clean[middle]) / 2.0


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
    except ValueError:
        logerr(f"Error in {gene_path}, sequence {header}")
        return references, candidates, ref_check
    except TypeError:
        logerr(f"Wrong IO type in {gene_path}")
        return references, candidates, ref_check
    return references, candidates, ref_check


def find_index_groups(candidates: list) -> dict:
    """Group candidates by their (start, stop) index pair."""
    candidate_dict = defaultdict(list)
    for candidate in candidates:
        start, stop = candidate.start, candidate.end
        candidate.sequence = candidate.raw[start:stop]
        candidate_dict[(start, stop)].append(candidate)
    return candidate_dict


def candidate_pairwise_calls(candidate: Record, refs: list, start: int, stop: int) -> list:
    """Compute BLOSUM62 distances between a candidate and each reference.

    Clamped to each reference's own occupied range exactly as calc_ref_distance
    is. Both sides of the fence must be measured over the same columns or the
    candidate's distance is not comparable to the reference distances it is
    scored against.
    """
    out = []
    for ref in refs:
        lo = max(start, ref.start, candidate.start)
        hi = min(stop, ref.end, candidate.end)
        if hi - lo < 1:
            out.append(nan)
            continue
        out.append(blosum62_candidate_to_reference(candidate.raw[lo:hi], ref.raw[lo:hi]))
    return out


def is_same_variant(header1, header2) -> bool:
    """Return True if two headers belong to the same reference variant."""
    return header1[:-8] == header2[:-8]


def calc_ref_distance(ref1, ref2, start, stop) -> float:
    """Compute constrained BLOSUM distance between two references."""
    start = max(start, ref1.start, ref2.start)
    stop = min(stop, ref1.end, ref2.end)
    return blosum62_distance(ref1.raw[start:stop], ref2.raw[start:stop])


def _column_prefixes(references, rejected_indices) -> tuple:
    """Prefix sums of kept columns, and of each reference's data within them.

    Reduces the per-(reference, window) data check to O(1); the aligned columns
    and rejected_indices are fixed for the gene, so they are counted once.
    """
    aln_len = len(references[0].raw) if references else 0
    kept_prefix = [0] * (aln_len + 1)
    for j in range(aln_len):
        kept_prefix[j + 1] = kept_prefix[j] + (0 if j in rejected_indices else 1)
    ref_nz_prefix = []
    for ref in references:
        raw = ref.raw
        pnz = [0] * (aln_len + 1)
        acc = 0
        for j in range(aln_len):
            if j not in rejected_indices and raw[j] != "-":
                acc += 1
            pnz[j + 1] = acc
        ref_nz_prefix.append(pnz)
    return aln_len, kept_prefix, ref_nz_prefix


def _iter_windows(
    references, candidates_dict, rejected_indices, index_group_min_bp,
    ref_gap_percent, ref_min_percent, refs_in_file,
):
    """Yield (index_pair, candidates, ref_alignments) for each candidate window.

    ref_alignments is None when the window holds too little candidate data, and
    empty when too few references carry data in it to score against.
    """
    aln_len, kept_prefix, ref_nz_prefix = _column_prefixes(references, rejected_indices)
    colon_pos = references[0].id.rfind(":") if references else -1
    variant_ids = colon_pos != -1 and len(references[0].id) - colon_pos == 9
    refs_needed = max(2, refs_in_file * ref_min_percent)

    for index_pair, candidates_at_index in candidates_dict.items():
        # Check bp count after column cull
        first_candidate = str(candidates_at_index[0])
        bp_count = 0
        for raw_i, letter in enumerate(first_candidate):
            if raw_i + index_pair[0] in rejected_indices:
                continue
            if letter != "-":
                bp_count += 1
            if bp_count >= index_group_min_bp:
                break
        if bp_count < index_group_min_bp:
            yield index_pair, candidates_at_index, None
            continue

        lo = min(index_pair[0], aln_len)
        hi = min(index_pair[1], aln_len)
        kept = kept_prefix[hi] - kept_prefix[lo]
        ref_alignments = [
            ref for ref, pnz in zip(references, ref_nz_prefix)
            if kept > 0 and (pnz[hi] - pnz[lo]) / kept >= ref_gap_percent
        ]

        # Count unique ref variants remaining. Counts ref_alignments, not
        # references: the gap filter above decides which refs actually carry
        # data in this window, and those are the ones the distances use.
        if variant_ids:
            found = len({ref.id[:ref.id.rfind(":")] for ref in ref_alignments})
        else:
            found = len(ref_alignments)

        yield index_pair, candidates_at_index, ref_alignments if found >= refs_needed else []


def _reference_cloud(ref_alignments, start, stop, with_members) -> tuple:
    """Describe one window's reference cloud.

    Returns the pairwise distances, the matrix they came from, and -- when
    with_members is set -- each reference's median distance to the others scored
    exactly as a candidate is, i.e. what a member of this cloud looks like.
    """
    n_refs_local = len(ref_alignments)
    dist_matrix = [[None] * n_refs_local for _ in range(n_refs_local)]
    all_pairs = []
    for i in range(n_refs_local):
        ref1 = ref_alignments[i]
        for j in range(i + 1, n_refs_local):
            ref2 = ref_alignments[j]
            if is_same_variant(ref1.id, ref2.id):
                continue
            d = calc_ref_distance(ref1, ref2, start, stop)
            dist_matrix[i][j] = d
            dist_matrix[j][i] = d
            all_pairs.append(d)

    members = []
    if with_members:
        for i, ref1 in enumerate(ref_alignments):
            others = [
                ref2 for j, ref2 in enumerate(ref_alignments)
                if i != j and not is_same_variant(ref1.id, ref2.id)
            ]
            if others:
                members.append(_median_ignoring_nan(
                    candidate_pairwise_calls(ref1, others, start, stop)
                ))
    return all_pairs, dist_matrix, members


def _theil_sen(xs, ys, samples=4000) -> tuple:
    """Median-of-slopes fit. Sampled pairs keep it linear in the window count."""
    rnd = Random(0)
    n = len(xs)
    slopes = []
    for _ in range(samples):
        i, j = rnd.randrange(n), rnd.randrange(n)
        if abs(xs[i] - xs[j]) < 1e-9:
            continue
        slopes.append((ys[i] - ys[j]) / (xs[i] - xs[j]))
    if not slopes:
        return None
    slope = median(slopes)
    return median([ys[i] - slope * xs[i] for i in range(n)]), slope


def calibrate_fence(samples, k, skew_anchor=True):
    """Fit how far this taxon sits from its own reference clouds.

    A reference cloud tells you what one of its members looks like, not what a
    sequence from outside it looks like, so a taxon the references don't bracket
    fails a fence built from within-cloud distances however wide it is drawn.
    That offset is measurable: most candidates are real, so a robust fit of
    candidate distance on member distance recovers it. Returns the fitted
    (intercept, slope, slack), or None if there is too little to fit.

    skew_anchor enables the lower-quartile anchor for junk-heavy read libraries.
    Genome runs pass False: their candidates sit so close to the references that
    the lower tail piles up against a floor (q05 ~ q25), which reads as skew and
    drives the anchored slack to about zero (vertebrate ODB12: ~440 real genes
    lost per genome in 14 of 30 genomes).
    """
    usable = [(m, d) for m, d in samples if not scalar_isnan(m) and not scalar_isnan(d)]
    if len(usable) < MIN_CALIBRATION_WINDOWS:
        return None
    xs = [m for m, _ in usable]
    ys = [d for _, d in usable]
    fit = _theil_sen(xs, ys)
    if fit is None:
        return None
    intercept, slope = fit
    residuals = [y - (intercept + slope * x) for x, y in usable]
    centre = median(residuals)
    spread = median([abs(residual - centre) for residual in residuals])
    if skew_anchor and len(residuals) >= SKEW_MIN_WINDOWS:
        q05, q25 = quantile(residuals, [0.05, 0.25])
        if q25 > q05 and (centre - q25) / (q25 - q05) > SKEW_LIMIT:
            # Junk is past half the windows, so the median sits in it: anchor on the lower quartile instead.
            return intercept, slope, float(q25 + LOWER_ANCHOR * (q25 - q05))
    return intercept, slope, centre + k * MAD_TO_SIGMA * spread


def compare_means(
    references, regulars, candidates_dict, refs_in_file,
    rejected_indices, index_group_min_bp, ref_gap_percent, ref_min_percent,
    filename, debug, threshold, calibration=None,
) -> tuple:
    """Score each candidate against the reference cloud of its own window.

    With a calibration the bound is what this taxon is expected to score against
    a cloud this tight, plus its slack. Without one it is a Tukey fence over the
    reference pairwise distances.

    Returns (regulars, passing, failing).
    """
    dist_dir_path = None
    if debug > 1:
        dist_dir_path = Path("distance_logs", filename)
        dist_dir_path.mkdir(parents=True, exist_ok=True)

    passing = []
    failing = []

    for index_pair, candidates_at_index, ref_alignments in _iter_windows(
        references, candidates_dict, rejected_indices, index_group_min_bp,
        ref_gap_percent, ref_min_percent, refs_in_file,
    ):
        if ref_alignments is None:
            for candidate in candidates_at_index:
                candidate.mean_distance = "No refs"
                candidate.upper_bound = "N/A"
                candidate.grade = "Fail"
                candidate.fence_width = "min_candidate_bp"
                failing.append(candidate)
            continue

        dist_log = None
        if dist_dir_path:
            dist_log_path = Path(dist_dir_path, f"{index_pair[0]}-{index_pair[1]}.csv")
            dist_log = open(dist_log_path, "w")
            dist_log.write(f"index, header, {','.join(ref.id for ref in ref_alignments)}\n")

        all_pairs, dist_matrix, members = _reference_cloud(
            ref_alignments, index_pair[0], index_pair[1], calibration is not None
        )
        has_ref_distances = len(all_pairs) >= MIN_REF_PAIRS and nan_check(all_pairs)

        if dist_log:
            for i, ref1 in enumerate(ref_alignments):
                rd = [
                    dist_matrix[i][j]
                    for j, ref2 in enumerate(ref_alignments)
                    if j != i and not is_same_variant(ref1.id, ref2.id)
                ]
                rd.insert(i, "Self")
                dist_log.write(f"{i}, {ref1.id}, {','.join(str(d) for d in rd)}\n")
            dist_log.close()

        upper_bound = "N/A"
        fence_width = "N/A"
        if has_ref_distances and calibration is None:
            gene_label = ref_alignments[0].id.split("|")[0]
            try:
                Q1 = _midpoint_percentile(all_pairs, 25)
            except (IndexError, RuntimeError):
                Q1 = 0.0
                print(f"Q1 error caused by references in {gene_label}")
            try:
                Q3 = _midpoint_percentile(all_pairs, 75)
            except (IndexError, RuntimeError):
                Q3 = 0.0
                print(f"Q3 error caused by references in {gene_label}")

            fence_width = threshold * max(Q3 - Q1, 0.02)
            upper_bound = Q3 + fence_width
        elif has_ref_distances:
            member_distance = _median_ignoring_nan(members) if members else nan
            if scalar_isnan(member_distance):
                has_ref_distances = False
            else:
                intercept, slope, slack = calibration
                upper_bound = intercept + slope * member_distance + slack
                fence_width = upper_bound - member_distance

        for candidate in candidates_at_index:
            candidate.grade = "Ref Fail"
            candidate.fence_width = fence_width
            candidate.upper_bound = upper_bound

            if has_ref_distances:
                candidate_distances = candidate_pairwise_calls(
                    candidate, ref_alignments, index_pair[0], index_pair[1]
                )
                if not candidate_distances:
                    print("Cand")
                candidate.mean_distance = _median_ignoring_nan(candidate_distances)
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




def _parse_gff(gff_path):
    """Parse a GFF file into a {node_name: (parent, genomic_start)} dict; also
    publishes node -> (gene, score) for cluster walls."""
    node_to_gff_data = {}
    _wall_info = {}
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
                g = re.search(r"Parent=([^;]+)", fields[8])
                try:
                    sc = float(fields[5])
                except ValueError:
                    sc = None
                _wall_info[match.group(1)] = (g.group(1) if g else None, sc)
    set_wall_info(_wall_info)
    return node_to_gff_data


# Set before the blosum pool is forked so workers inherit the gene list rather
# than pulling every job through a manager process.
_BLOSUM_JOBS = None
_BLOSUM = None


def _blosum_job(index):
    """Filter one gene file. Runs in a forked blosum worker."""
    return _BLOSUM.main_process(_BLOSUM_JOBS[index])


def _blosum_stats_job(index):
    """Measure one gene file for the fence calibration. Runs in a forked worker."""
    return _BLOSUM.collect_stats(_BLOSUM_JOBS[index])


def _run_blosum_pool(job, method, blosum, file_inputs, processes):
    """Map one pass over the gene list.

    Forked after the jobs exist, so workers inherit the gene list and the
    dispatch carries only an index. imap keeps the largest-first ordering of
    file_inputs, matching the single-process branch.
    """
    if processes <= 1:
        return [method(gene) for gene in file_inputs]

    global _BLOSUM_JOBS, _BLOSUM
    _BLOSUM_JOBS = file_inputs
    _BLOSUM = blosum
    try:
        with get_context("fork").Pool(processes) as pool:
            return list(pool.imap(job, range(len(file_inputs)), chunksize=1))
    finally:
        _BLOSUM_JOBS = None
        _BLOSUM = None


class Blosum:
    def __init__(
        self, nt_input, output, nt_output, debug, verbose,
        compress, true_cluster_threshold, col_cull_percent, index_group_min_bp,
        ref_gap_percent, ref_min_percent, is_genome, threshold,
        calibration_k, passing_rescue_percent, node_to_gff_data=None,
    ):
        self.nt_input = nt_input
        self.output = output
        self.nt_output_folder = nt_output
        self.debug = debug
        self.verbose = verbose
        self.compress = compress
        self.true_cluster_threshold = true_cluster_threshold
        self.col_cull_percent = col_cull_percent
        self.index_group_min_bp = index_group_min_bp
        self.ref_gap_percent = ref_gap_percent
        self.ref_min_percent = ref_min_percent
        self.threshold = threshold
        self.calibration_k = calibration_k
        self.calibration = None          # fitted by do_folder between the two passes
        self.is_genome = is_genome
        self.passing_rescue_percent = passing_rescue_percent
        self.node_to_gff_data = node_to_gff_data or {}

    def _rejected_columns(self, reference_records):
        """Columns culled for carrying data in too few references."""
        ref_seqs = [ref.raw for ref in reference_records]
        n_refs = len(ref_seqs)
        return {
            i for i in range(len(ref_seqs[0]))
            if sum(1 for ref in ref_seqs if ref[i] != "-") / n_refs <= self.col_cull_percent
        }

    @log_worker_errors
    def collect_stats(self, args_input):
        """Gather (member distance, candidate distance) per candidate for one gene.

        First of the two passes: the fence is a property of the taxon, so every
        gene has to be measured before any of them can be scored.
        """
        reference_records, candidate_records, ref_check = split_sequences(args_input)
        if not reference_records or not candidate_records:
            return []

        rejected_indices = self._rejected_columns(reference_records)
        refs_in_file = len(ref_check) if ref_check else len(reference_records)
        samples = []
        for index_pair, candidates_at_index, ref_alignments in _iter_windows(
            reference_records, find_index_groups(candidate_records), rejected_indices,
            self.index_group_min_bp, self.ref_gap_percent, self.ref_min_percent,
            refs_in_file,
        ):
            if not ref_alignments:
                continue
            all_pairs, _dist_matrix, members = _reference_cloud(
                ref_alignments, index_pair[0], index_pair[1], True
            )
            if len(all_pairs) < MIN_REF_PAIRS or not nan_check(all_pairs) or not members:
                continue
            member_distance = _median_ignoring_nan(members)
            if scalar_isnan(member_distance):
                continue
            for candidate in candidates_at_index:
                distance = _median_ignoring_nan(candidate_pairwise_calls(
                    candidate, ref_alignments, index_pair[0], index_pair[1]
                ))
                if not scalar_isnan(distance):
                    samples.append((member_distance, distance))
        return samples

    @log_worker_errors
    def main_process(self, args_input):
        """Run BLOSUM outlier filtering for one gene file."""
        file_input = args_input
        filename = path.basename(file_input)
        logv(f"Doing: {filename}", level=2)

        aa_output = path.join(self.output, "aa", filename.rstrip(".gz"))
        reference_records, candidate_records, ref_check = split_sequences(file_input)
        original_order = [candidate.id for candidate in candidate_records]
        candidates_dict = find_index_groups(candidate_records)

        rejected_indices = self._rejected_columns(reference_records)
        refs_in_file = len(ref_check) if ref_check else len(reference_records)
        regulars = []
        for ref in reference_records:
            regulars.append(ref.id)
            regulars.append(ref.raw)

        raw_regulars, passing, failing = compare_means(
            reference_records, regulars, candidates_dict,
            refs_in_file, rejected_indices, self.index_group_min_bp,
            self.ref_gap_percent, self.ref_min_percent,
            filename, self.debug, self.threshold, self.calibration,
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

            n_clusters = len(cluster_results)
            cc_parent = list(range(n_clusters))

            def _find(i):
                while cc_parent[i] != i:
                    cc_parent[i] = cc_parent[cc_parent[i]]
                    i = cc_parent[i]
                return i

            def _union(i, j):
                ri, rj = _find(i), _find(j)
                if ri != rj:
                    cc_parent[ri] = rj

            node_first_cluster = {}
            for _ci, _cr in enumerate(cluster_results):
                for _n in _cr.node_set:
                    if _n in node_first_cluster:
                        _union(node_first_cluster[_n], _ci)
                    else:
                        node_first_cluster[_n] = _ci

            components = defaultdict(list)
            for _ci in range(n_clusters):
                components[_find(_ci)].append(_ci)

            rescue_clusters = []
            # Cached per-component qualification, reused by the debug log
            # below so we don't re-derive the same coverage numbers.
            component_info = {}  # root -> (member_clusters, pooled_members,
                                 #          pooled_passing, pooled_cov, verdict)
            for _root, _member_cis in components.items():
                _pooled_members = set()
                for _ci in _member_cis:
                    _pooled_members.update(cluster_results[_ci].node_set)
                _pooled_passing = _pooled_members & passing_node_ids
                if not _pooled_passing:
                    component_info[_root] = (
                        _member_cis, _pooled_members, _pooled_passing,
                        0.0, "REJECTED_NO_PASSING_MEMBERS",
                    )
                    continue
                _pooled_cols = set()
                for _n in _pooled_passing:
                    _pooled_cols.update(cand_data_cols.get(_n, set()))
                _pooled_cov = (
                    len(_pooled_cols & ref_coords) / median_ref_len
                )
                if _pooled_cov > self.passing_rescue_percent:
                    for _ci in _member_cis:
                        rescue_clusters.append(cluster_results[_ci].node_set)
                    _verdict = "QUALIFIED"
                else:
                    _verdict = "REJECTED_LOW_PASSED_COVERAGE"
                component_info[_root] = (
                    _member_cis, _pooled_members, _pooled_passing,
                    _pooled_cov, _verdict,
                )

            if rescue_clusters:
                # Cluster membership is authoritative: if a node is a member
                # of a cluster in a qualified component, it belongs. Earlier
                # pass-1 kick history is irrelevant here because the
                # two-pass alt-splice path can promote a kicked singleton
                # into a valid alt cluster -- subtracting `kicks` here would
                # silently override that promotion.
                rescue_nodes = set.union(*rescue_clusters)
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
                valid_nodes = set.union(*rescue_clusters)
            else:
                valid_nodes = set()

            # Nodes evicted here passed the fence but lost their component, so
            # they must land in `failing` to appear in the outlier log. Dropping
            # them from `passing` alone removed them from the output silently.
            kept = []
            for c in passing:
                if (
                    c.id.endswith(".")
                    or (_node := c.id.split("|")[3]) not in all_cluster_nodes
                    or _node in valid_nodes
                ):
                    kept.append(c)
                else:
                    c.grade = "Reverse Kicked"
                    failing.append(c)
            passing = kept

        rescue_log: list = []
        if self.is_genome and self.debug:
            # Per-gene rescue decision trace. Aggregated and written to
            # logs/blosum_rescue.log by do_folder. Answers:
            #   * which clusters are linked into the same shared-member
            #     component (i.e. isoforms of one module)?
            #   * what's each component's pooled passed coverage and
            #     verdict?
            #   * was each failing node rescued? If not, was the cause
            #     subset_fragment_eviction, cluster_failed_threshold, or
            #     orphan_no_cluster?
            #   * which initially-passing nodes were reverse-kicked
            #     because their component didn't qualify?
            node_to_cluster_idx = {}
            for _ci, _cr in enumerate(cluster_results):
                for _node in _cr.node_set:
                    node_to_cluster_idx[_node] = _ci

            cluster_to_component = {}
            for _root, _member_cis in components.items():
                for _ci in _member_cis:
                    cluster_to_component[_ci] = _root

            rescue_node_set = (
                set.union(*rescue_clusters) if rescue_clusters else set()
            )

            rescue_log.append(f"=== gene={filename} ===")
            rescue_log.append(
                f"clusters={len(cluster_results)} "
                f"components={len(components)} kicks={len(kicks)} "
                f"initial_passing={len(passing_node_ids)} "
                f"initial_failing={len(failing)} "
                f"rescue_threshold={self.passing_rescue_percent}"
            )

            for _root in sorted(components):
                (_member_cis, _pooled_members, _pooled_passing,
                 _pooled_cov, _verdict) = component_info[_root]
                rescue_log.append(
                    f"  component[{_root}] clusters={sorted(_member_cis)} "
                    f"pooled_members={len(_pooled_members)} "
                    f"pooled_passing={len(_pooled_passing)} "
                    f"pooled_cov={_pooled_cov:.3f} "
                    f"thr={self.passing_rescue_percent} -> {_verdict}"
                )
                for _ci in sorted(_member_cis):
                    _members = cluster_results[_ci].node_set
                    _passed_in = _members & passing_node_ids
                    _failed_in = _members - passing_node_ids
                    rescue_log.append(
                        f"    cluster[{_ci}] members={len(_members)} "
                        f"passing={len(_passed_in)} failing={len(_failed_in)}"
                    )
                    if _passed_in:
                        rescue_log.append(
                            f"      passing_members: {sorted(_passed_in)}"
                        )
                    if _failed_in:
                        rescue_log.append(
                            f"      failing_members: {sorted(_failed_in)}"
                        )

            failing_ids_seen = {
                c.id.split("|")[3] for c in failing
            }
            for _fid in sorted(failing_ids_seen):
                _ci = node_to_cluster_idx.get(_fid)
                _comp = cluster_to_component.get(_ci) if _ci is not None else None
                if _fid in rescue_node_set and _fid not in kicks:
                    _out = f"RESCUED (cluster={_ci}, component={_comp})"
                elif _fid in kicks:
                    _out = (
                        f"NOT_RESCUED reason=subset_fragment_eviction "
                        f"(cluster={_ci}, component={_comp})"
                    )
                elif _ci is not None:
                    _out = (
                        f"NOT_RESCUED reason=component_failed_threshold "
                        f"(cluster={_ci}, component={_comp})"
                    )
                else:
                    _out = "NOT_RESCUED reason=orphan_no_cluster"
                rescue_log.append(f"  failing_node {_fid}: {_out}")

            for _nid in sorted(passing_node_ids):
                if _nid in all_cluster_nodes and _nid not in valid_nodes:
                    _ci = node_to_cluster_idx.get(_nid)
                    _comp = cluster_to_component.get(_ci) if _ci is not None else None
                    rescue_log.append(
                        f"  passing_node {_nid}: REVERSE_KICKED "
                        f"reason=component_failed_threshold "
                        f"(cluster={_ci}, component={_comp})"
                    )

            rescue_log.append("")

        passing = original_order_sort(original_order, passing)
        for candidate in passing:
            raw_regulars.extend([candidate.id, candidate.raw])

        if saved_fails:
            failing = [c for i, c in enumerate(failing) if i not in saved_fails]

        if self.debug:
            logs = [candidate.get_result() for candidate in failing]

        # Filter cluster CSV to only include surviving nodes
        if self.is_genome and cluster_csv_data:
            surviving_nodes = {
                c.id.split("|")[3]                for c in passing
                if not c.id.endswith(".")
            }
            # Aligned AA seq per node, so coverage/ambiguity are recomputed
            # from each isoform row's OWN surviving nodes rather than
            # inheriting cluster_gene's whole-cluster stamp.
            _aa_by_name = {
                parts[3]: c.raw
                for c, parts in zip(candidate_records, cand_id_parts)
                if not c.id.endswith(".")
            }
            filtered_csv = []
            for csv_line in cluster_csv_data:
                fields = csv_line.split(",", 6)
                raw_nodes = [n.strip() for n in fields[5].split("; ") if n.strip()]
                surviving = [n for n in raw_nodes if n in surviving_nodes]
                if not surviving:
                    continue
                fields[2] = str(len(surviving))
                fields[5] = "; ".join(surviving)
                subset = [_aa_by_name[n] for n in surviving if n in _aa_by_name]
                metrics = cluster_row_metrics(subset, ref_coords, median_ref_len)
                if metrics is not None:
                    cov, _amb_pos, amb_frac = metrics
                    fields[3] = "0" if round(cov, 4) == 0 else f"{cov:.4f}"
                    fields[4] = "0" if round(amb_frac, 4) == 0 else f"{amb_frac:.4f}"
                filtered_csv.append(",".join(fields))
            cluster_out = filtered_csv

        passing_ids = {c.id for c in passing}
        to_be_excluded = {
            c.id for c in candidate_records
            if c.id not in passing_ids
        }

        if passing:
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
                logerr(f"[blosum] Failed to parse NT fasta '{nt_input_path}' for gene '{filename}'")
                raise

            write_two_line_fasta(aa_output, raw_regulars, self.compress)
            non_empty_lines = remove_excluded_sequences(lines, to_be_excluded)
            write_two_line_fasta(nt_output_path, non_empty_lines, self.compress)

        return logs, cluster_out, rescue_log




def _find_source_gff(coords_dir):
    """Find the best upstream GFF in the coords directory.

    Prefers the flexcull variant (spans of the trimmed rows), then column_cull,
    over the base coords GFF.
    """
    if not coords_dir.exists():
        return None
    gff_candidates = sorted(coords_dir.glob("*_coords.gff"))
    for tag in ("flexcull", "column_cull"):
        for gff in gff_candidates:
            if tag in gff.name:
                return gff
    return gff_candidates[0] if gff_candidates else None


def do_folder(folder, args, is_genome, gene_source):
    """Run BLOSUM outlier filtering for all genes in a taxa folder."""
    reset_lap()
    ALLOWED_EXTENSIONS = {".fa", ".fas", ".fasta", ".gz", ".fq", ".fastq"}
    orthoset_root = Path(run_root(str(folder), args.orthoset))
    reference_kick_path = Path(orthoset_root, "reference_kicks.log")
    if path.exists(reference_kick_path):
        remove(reference_kick_path)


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

    if aa_input is None:
        logv(f"WARNING: Can't find aa folder for taxa {folder}. Aborting", level=0)
        return True

    file_inputs = [
        gene for gene in aa_input.iterdir()
        if ".aa" in gene.suffixes and gene.suffix in ALLOWED_EXTENSIONS
    ]
    output_path = Path(orthoset_root, "outlier", "blosum")
    nt_output_path = path.join(output_path, "nt")
    folder_check(output_path, args.debug)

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
        nt_input, output_path, nt_output_path,
        args.debug, args.verbose, args.compress, args.true_cluster_threshold,
        col_cull_percent, args.index_group_min_bp, ref_gap_percent,
        ref_min_percent, is_genome, args.threshold / 100,
        args.calibration_k, args.rescue_passing_cluster,
        node_to_gff_data,
    )

    file_inputs.sort(key=lambda x: x.stat().st_size, reverse=True)

    samples = []
    for gene_samples in _run_blosum_pool(
        _blosum_stats_job, blosum.collect_stats, blosum, file_inputs, args.processes
    ):
        if gene_samples:
            samples.extend(gene_samples)
    # The junk-skew anchor is for read libraries; genome runs keep median + k sigma.
    blosum.calibration = calibrate_fence(samples, args.calibration_k, skew_anchor=not is_genome)
    if blosum.calibration is None:
        logv(
            f"Fence calibration: {len(samples)} windows is under "
            f"{MIN_CALIBRATION_WINDOWS}; scoring against the Tukey fence instead.",
            level=1,
        )
    else:
        intercept, slope, slack = blosum.calibration
        logv(
            f"Fence calibration from {len(samples)} windows: bound = {intercept:.4f} + "
            f"{slope:.4f} * member distance + {slack:.4f}",
            level=1,
        )

    process_data = _run_blosum_pool(
        _blosum_job, blosum.main_process, blosum, file_inputs, args.processes
    )

    if args.debug:
        log_folder_path = path.join(output_path, "logs")
        global_csv_path = path.join(log_folder_path, "outliers_global.csv")
        rescue_log_path = path.join(log_folder_path, "blosum_rescue.log")
        rescue_lines_all: list = []
        with open(global_csv_path, "w", encoding="UTF-8") as global_csv:
            global_csv.write("Header,Candidate_Median,Upper_Bound, Grade, Fence_Width\n")
            cluster_data = []
            for log_data, cluster_line, rescue_lines in process_data:
                cluster_data.append(cluster_line)
                if rescue_lines:
                    rescue_lines_all.extend(rescue_lines)
                for line in log_data:
                    if line.split(",")[-2] != "Pass":
                        if line[-1] != "\n":
                            line = f"{line}\n"
                        global_csv.write(line)
        if rescue_lines_all:
            with open(rescue_log_path, "w", encoding="UTF-8") as fp:
                fp.write(
                    "# BLOSUM cluster-rescue decisions (genome mode).\n"
                    "# Per gene: cluster verdicts (QUALIFIED / REJECTED_*),\n"
                    "# per-failing-node outcome (RESCUED / NOT_RESCUED reason=...),\n"
                    "# and reverse-kicks (passing dropped because cluster didn't qualify).\n\n"
                )
                fp.write("\n".join(rescue_lines_all))
                fp.write("\n")
    else:
        cluster_data = []
        for log_data, cluster_line, _rescue_lines in process_data:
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
                    "ambiguous_fraction,nodes_in_cluster,pseudogenic\n"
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
                        logerr(f"[blosum] Failed to parse fasta '{gene_file}'")
        _write_filtered_gff(source_gff, output_path, surviving_nodes)

    log_step("Done!", lap=True)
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
