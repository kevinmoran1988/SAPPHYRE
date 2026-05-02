"""Exon recovery via PSSM-to-genome DP alignment.
Thin Python wrapper around the Rust exon_dp binary. Python handles
subprocess calls, post-processing (hmm_align, column_cull, codon_map_nt),
and writing output files (FASTA, GFF, CSV, logs)."""
from __future__ import annotations

import re
from multiprocessing import Pool
from time import time
import traceback
from collections import defaultdict
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy, rmtree
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from sapphyre_tools import exon_dp, hmm_align, cull_columns, apply_gff_culls, is_low_complexity_nt, is_same_kmer

from ..utils.codon_map_nt import align_nt as codon_map_align_nt
from ..utils.common import is_genome_by_flag, run_root
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.split_calc import (
    build_ref_columns,
    calculate_split,
    detect_cassette_groups,
    is_cassette_pair,
)
from ..utils.timekeeper import KeeperMode, TimeKeeper
from . import pseudogene_detect

# BLOSUM62 scoring matrix for flank candidate evaluation.
# Score a candidate residue against the consensus of reference residues
# at each alignment column.
_BLOSUM62 = {
    'A': {'A': 4,'R':-1,'N':-2,'D':-2,'C': 0,'Q':-1,'E':-1,'G': 0,'H':-2,'I':-1,'L':-1,'K':-1,'M':-1,'F':-2,'P':-1,'S': 1,'T': 0,'W':-3,'Y':-2,'V': 0},
    'R': {'A':-1,'R': 5,'N': 0,'D':-2,'C':-3,'Q': 1,'E': 0,'G':-2,'H': 0,'I':-3,'L':-2,'K': 2,'M':-1,'F':-3,'P':-2,'S':-1,'T':-1,'W':-3,'Y':-2,'V':-3},
    'N': {'A':-2,'R': 0,'N': 6,'D': 1,'C':-3,'Q': 0,'E': 0,'G': 0,'H': 1,'I':-3,'L':-3,'K': 0,'M':-2,'F':-3,'P':-2,'S': 1,'T': 0,'W':-4,'Y':-2,'V':-3},
    'D': {'A':-2,'R':-2,'N': 1,'D': 6,'C':-3,'Q': 0,'E': 2,'G':-1,'H':-1,'I':-3,'L':-4,'K':-1,'M':-3,'F':-3,'P':-1,'S': 0,'T':-1,'W':-4,'Y':-3,'V':-3},
    'C': {'A': 0,'R':-3,'N':-3,'D':-3,'C': 9,'Q':-3,'E':-4,'G':-3,'H':-3,'I':-1,'L':-1,'K':-3,'M':-1,'F':-2,'P':-3,'S':-1,'T':-1,'W':-2,'Y':-2,'V':-1},
    'Q': {'A':-1,'R': 1,'N': 0,'D': 0,'C':-3,'Q': 5,'E': 2,'G':-2,'H': 0,'I':-3,'L':-2,'K': 1,'M': 0,'F':-3,'P':-1,'S': 0,'T':-1,'W':-2,'Y':-1,'V':-2},
    'E': {'A':-1,'R': 0,'N': 0,'D': 2,'C':-4,'Q': 2,'E': 5,'G':-2,'H': 0,'I':-3,'L':-3,'K': 1,'M':-2,'F':-3,'P':-1,'S': 0,'T':-1,'W':-3,'Y':-2,'V':-2},
    'G': {'A': 0,'R':-2,'N': 0,'D':-1,'C':-3,'Q':-2,'E':-2,'G': 6,'H':-2,'I':-4,'L':-4,'K':-2,'M':-3,'F':-3,'P':-2,'S': 0,'T':-2,'W':-2,'Y':-3,'V':-3},
    'H': {'A':-2,'R': 0,'N': 1,'D':-1,'C':-3,'Q': 0,'E': 0,'G':-2,'H': 8,'I':-3,'L':-3,'K':-1,'M':-2,'F':-1,'P':-2,'S':-1,'T':-2,'W':-2,'Y': 2,'V':-3},
    'I': {'A':-1,'R':-3,'N':-3,'D':-3,'C':-1,'Q':-3,'E':-3,'G':-4,'H':-3,'I': 4,'L': 2,'K':-3,'M': 1,'F': 0,'P':-3,'S':-2,'T':-1,'W':-3,'Y':-1,'V': 3},
    'L': {'A':-1,'R':-2,'N':-3,'D':-4,'C':-1,'Q':-2,'E':-3,'G':-4,'H':-3,'I': 2,'L': 4,'K':-2,'M': 2,'F': 0,'P':-3,'S':-2,'T':-1,'W':-2,'Y':-1,'V': 1},
    'K': {'A':-1,'R': 2,'N': 0,'D':-1,'C':-3,'Q': 1,'E': 1,'G':-2,'H':-1,'I':-3,'L':-2,'K': 5,'M':-1,'F':-3,'P':-1,'S': 0,'T':-1,'W':-3,'Y':-2,'V':-2},
    'M': {'A':-1,'R':-1,'N':-2,'D':-3,'C':-1,'Q': 0,'E':-2,'G':-3,'H':-2,'I': 1,'L': 2,'K':-1,'M': 5,'F': 0,'P':-2,'S':-1,'T':-1,'W':-1,'Y':-1,'V': 1},
    'F': {'A':-2,'R':-3,'N':-3,'D':-3,'C':-2,'Q':-3,'E':-3,'G':-3,'H':-1,'I': 0,'L': 0,'K':-3,'M': 0,'F': 6,'P':-4,'S':-2,'T':-2,'W': 1,'Y': 3,'V':-1},
    'P': {'A':-1,'R':-2,'N':-2,'D':-1,'C':-3,'Q':-1,'E':-1,'G':-2,'H':-2,'I':-3,'L':-3,'K':-1,'M':-2,'F':-4,'P': 7,'S':-1,'T':-1,'W':-4,'Y':-3,'V':-2},
    'S': {'A': 1,'R':-1,'N': 1,'D': 0,'C':-1,'Q': 0,'E': 0,'G': 0,'H':-1,'I':-2,'L':-2,'K': 0,'M':-1,'F':-2,'P':-1,'S': 4,'T': 1,'W':-3,'Y':-2,'V':-2},
    'T': {'A': 0,'R':-1,'N': 0,'D':-1,'C':-1,'Q':-1,'E':-1,'G':-2,'H':-2,'I':-1,'L':-1,'K':-1,'M':-1,'F':-2,'P':-1,'S': 1,'T': 5,'W':-2,'Y':-2,'V': 0},
    'W': {'A':-3,'R':-3,'N':-4,'D':-4,'C':-2,'Q':-2,'E':-3,'G':-2,'H':-2,'I':-3,'L':-2,'K':-3,'M':-1,'F': 1,'P':-4,'S':-3,'T':-2,'W':11,'Y': 2,'V':-3},
    'Y': {'A':-2,'R':-2,'N':-2,'D':-3,'C':-2,'Q':-1,'E':-2,'G':-3,'H': 2,'I':-1,'L':-1,'K':-2,'M':-1,'F': 3,'P':-3,'S':-2,'T':-2,'W': 2,'Y': 7,'V':-1},
    'V': {'A': 0,'R':-3,'N':-3,'D':-3,'C':-1,'Q':-2,'E':-2,'G':-3,'H':-3,'I': 3,'L': 1,'K':-2,'M': 1,'F':-1,'P':-2,'S':-2,'T': 0,'W':-3,'Y':-1,'V': 4},
}


# Fraction of a GAP's aligned columns that must be UNFILLED in an isoform
# row's current node set for the GAP to propagate to that isoform. Paired
# with the shared-flank topology gate.
_GAP_ISOFORM_UNFILLED_THRESHOLD = 0.75


def _precompute_pssm(
    ref_seqs: List[str],
    data_cols: set,
) -> Dict[int, Tuple[Dict[str, float], float]]:
    """Precompute BLOSUM62 PSSM for each ref-data column.

    Returns {col: (score_dict, max_score)}, score_dict maps AA -> score.
    """
    pssm = {}
    for col in data_cols:
        ref_aas = [s[col] for s in ref_seqs if col < len(s) and s[col] not in "-."]
        if not ref_aas:
            continue
        counts: Dict[str, int] = {}
        for r in ref_aas:
            ru = r.upper()
            if ru in _BLOSUM62:
                counts[ru] = counts.get(ru, 0) + 1
        total = sum(counts.values())
        if total == 0:
            continue
        scores: Dict[str, float] = {}
        for query_aa in _BLOSUM62:
            row = _BLOSUM62[query_aa]
            s = sum(row.get(ref_aa, -4.0) * cnt for ref_aa, cnt in counts.items())
            scores[query_aa] = s / total
        col_max = max(scores.values()) if scores else 0.0
        if col_max > 0:
            pssm[col] = (scores, col_max)
    return pssm


def _score_candidate(
    seq: str,
    pssm: Dict[int, Tuple[Dict[str, float], float]],
) -> Tuple[float, float, int]:
    """Score a candidate against a precomputed PSSM.

    Returns (cand_total, max_total, scored_cols).
    """
    cand_total = 0.0
    max_total = 0.0
    scored_cols = 0
    for col, (scores, col_max) in pssm.items():
        if col >= len(seq) or seq[col] in "-.":
            continue
        cand_total += scores.get(seq[col].upper(), -4.0)
        max_total += col_max
        scored_cols += 1
    return cand_total, max_total, scored_cols


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

def _find_node_seq(name: str, node_map: Dict[str, str]) -> Optional[str]:
    """Find a node's aligned sequence by exact name match."""
    return node_map.get(name)


def _seq_residue_bounds(seq: str) -> Tuple[int, int]:
    """Return (first_residue_col, last_residue_col) or (-1, -1) if all gaps."""
    first = last = -1
    for col in range(len(seq)):
        if seq[col] not in "-.":
            if first == -1:
                first = col
            last = col
    return first, last


def _compute_ref_data_cols(
    ref_seqs: List[str], n_refs: int, win_start: int, win_end: int,
) -> Set[int]:
    """Find columns in [win_start, win_end) where >=30% of refs have a residue."""
    if n_refs == 0:
        return set()
    cols = set()
    for col in range(win_start, win_end):
        data_count = sum(1 for s in ref_seqs if col < len(s) and s[col] not in "-.")
        if data_count / n_refs >= 0.3:
            cols.add(col)
    return cols


def _parse_resolve_clusters(path_str: str) -> Dict[str, Dict[str, List[str]]]:
    """Parse resolve_clusters.csv -> {gene: {cluster_key: [node_tokens]}}.

    Tokens preserve CSV form (e.g. "16860&&16861", "16861_1").
    """
    result: Dict[str, Dict[str, List[str]]] = {}
    try:
        with open(path_str, "r") as f:
            header = f.readline()
            if not header:
                return result
            for line in f:
                line = line.rstrip("\n")
                if not line:
                    continue
                # CSV with commas; nodes_in_cluster is a single field with
                # "; " as the internal separator.
                parts = line.split(",")
                if len(parts) < 7:
                    continue
                gene = parts[0]
                cluster_key = parts[1]
                nodes_field = parts[6]
                tokens = [t.strip() for t in nodes_field.split(";") if t.strip()]
                result.setdefault(gene, {})[cluster_key] = tokens
    except (OSError, ValueError):
        pass
    return result


def _build_gene_metrics_ctx(
    aa_path: str,
) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
    """Build per-node MSA data and reference geometry from an AA MSA.

    Mirrors `directional_cluster.cluster_gene` formulas:
        cluster_coverage = |union(member_data_cols) & ref_coords| / median_ref_len
        ambiguous_positions = |{col in union(member_data_cols) :
                               support(col) >= 2 and residues(col) disagree}|
        ambiguous_fraction = ambiguous_positions / |union(member_data_cols)|

    ``ref_coords`` is the union of MSA columns occupied by any reference
    row (header endswith "."), ``median_ref_len`` is the median ungapped
    residue count across reference rows, and per-token entries hold both
    the column-occupancy set and the raw aligned sequence (for residue
    lookup during ambiguity scoring).

    Returns ``({node_token: (data_cols, seq)}, ref_coords, median_ref_len)``.
    """
    node_data: Dict[str, Tuple[set, str]] = {}
    ref_coords: set = set()
    ref_lens: List[int] = []

    for header, seq in parse_fasta(aa_path):
        if header.endswith("."):
            ref_lens.append(sum(1 for c in seq if c != "-"))
            for i, c in enumerate(seq):
                if c != "-":
                    ref_coords.add(i)
            continue

        parts = header.split("|")
        token = parts[3]
        data_cols = {i for i, c in enumerate(seq) if c != "-"}
        node_data[token] = (data_cols, seq)

    ref_lens.sort()
    n = len(ref_lens)
    median_ref_len = (
        ref_lens[n // 2] if n % 2 == 1
        else (ref_lens[n // 2 - 1] + ref_lens[n // 2]) / 2
    )

    return node_data, ref_coords, float(median_ref_len)


def _recompute_cluster_metrics(
    tokens: List[str],
    node_data: Dict[str, Tuple[set, str]],
    ref_coords: set,
    median_ref_len: float,
) -> Tuple[float, int, float]:
    """Recompute (coverage, ambiguous_positions, ambiguous_fraction)."""
    member_seqs: List[str] = []
    cluster_data_cols: set = set()
    for tok in tokens:
        cols, seq = node_data[tok]
        cluster_data_cols.update(cols)
        member_seqs.append(seq)

    coverage = len(cluster_data_cols & ref_coords) / median_ref_len

    total = len(cluster_data_cols)
    if total == 0:
        return coverage, 0, 0.0

    ambig = 0
    for col in cluster_data_cols:
        residues = set()
        support = 0
        for seq in member_seqs:
            if col < len(seq):
                aa = seq[col]
                if aa != "-":
                    residues.add(aa)
                    support += 1
        if support >= 2 and len(residues) > 1:
            ambig += 1

    return coverage, ambig, ambig / total


def _collect_mxe_slot_siblings(
    gene: str,
    candidate_cluster_key: str,
    left_flank: str,
    right_flank: str,
    mxe_slot_node: str,
    clusters: Dict[str, Dict[str, List[str]]],
) -> Set[str]:
    """Return sibling tokens occupying the MXE slot defined by left_flank
    and right_flank, across same-base_key clusters. Excludes the
    candidate's own mxe_slot_node.
    """
    gene_clusters = clusters.get(gene, {})
    if not gene_clusters:
        return set()

    base_key = candidate_cluster_key.rsplit("_", 1)[0]

    siblings: Set[str] = set()
    for ck, tokens in gene_clusters.items():
        other_base = ck.rsplit("_", 1)[0]
        if other_base != base_key:
            continue
        try:
            lp = tokens.index(left_flank)
            rp = tokens.index(right_flank)
        except ValueError:
            continue
        lo, hi = (lp, rp) if lp < rp else (rp, lp)
        for t in tokens[lo + 1:hi]:
            if t != mxe_slot_node:
                siblings.add(t)
    return siblings


def _blosum_identity(seq_a: str, seq_b: str) -> float:
    """BLOSUM62-weighted percent similarity between two AA strings.

    Skips gap/non-standard positions. Numerator: cols where BLOSUM62>0;
    denominator: scored cols. Returns 0.0 if nothing scorable."""
    if not seq_a or not seq_b:
        return 0.0
    n = min(len(seq_a), len(seq_b))
    scored = 0
    matched = 0
    for i in range(n):
        a = seq_a[i]
        b = seq_b[i]
        if a in "-." or b in "-.":
            continue
        row = _BLOSUM62.get(a)
        if row is None:
            continue
        score = row.get(b)
        if score is None:
            continue
        scored += 1
        if score > 0:
            matched += 1
    if scored == 0:
        return 0.0
    return matched / scored


def _check_monotonicity(
    cand_genomic_start: int, cand_msa_min: int, cand_msa_max: int,
    cand_strand: str, cand_scaffold: str,
    accepted_meta: list,
    cassette_overlap_frac: float = 0.5,
) -> Optional[str]:
    """MSA-start order must agree with genomic reading order. Pairs
    with MSA overlap >= cassette_overlap_frac of the shorter range are
    tolerated (cassette check handles them).
    """
    cand_span = max(1, cand_msa_max - cand_msa_min + 1)
    for acc_data_cols, _acc_gap_res, acc_cand in accepted_meta:
        if acc_cand.get("scaffold") != cand_scaffold:
            continue
        if acc_cand.get("strand") != cand_strand:
            continue
        acc_genomic_start = acc_cand.get("hit_start", 0)
        acc_msa_min = min(acc_data_cols) if acc_data_cols else 0
        acc_msa_max = max(acc_data_cols) if acc_data_cols else 0
        acc_span = max(1, acc_msa_max - acc_msa_min + 1)

        overlap_min = max(cand_msa_min, acc_msa_min)
        overlap_max = min(cand_msa_max, acc_msa_max)
        overlap_len = max(0, overlap_max - overlap_min + 1) if overlap_max >= overlap_min else 0
        shorter_span = min(cand_span, acc_span)
        if shorter_span > 0 and overlap_len / shorter_span >= cassette_overlap_frac:
            continue

        if cand_strand == "+":
            if cand_genomic_start > acc_genomic_start and cand_msa_min < acc_msa_min:
                return acc_cand.get("_dedup_tag", "?")
            if cand_genomic_start < acc_genomic_start and cand_msa_min > acc_msa_min:
                return acc_cand.get("_dedup_tag", "?")
        else:
            if cand_genomic_start > acc_genomic_start and cand_msa_min > acc_msa_min:
                return acc_cand.get("_dedup_tag", "?")
            if cand_genomic_start < acc_genomic_start and cand_msa_min < acc_msa_min:
                return acc_cand.get("_dedup_tag", "?")
    return None


def _check_genomic_overlap(
    cand_start: int, cand_end: int,
    cand_strand: str, cand_scaffold: str,
    accepted_meta: list,
) -> Optional[str]:
    """Check whether cand's genomic interval overlaps any accepted sibling.
    Returns the tag of the first overlapping sibling, or None.
    """
    # Two distinct exons of the same gene on the same strand can't
    # occupy overlapping genomic coords. Overlapping recoveries are
    # almost always frame- or boundary-shifted re-recoveries of the
    # same locus, which MSA-column dedup misses when the two land in
    # different reference columns.
    for _acc_data_cols, _acc_gap_res, acc_cand in accepted_meta:
        if acc_cand.get("scaffold") != cand_scaffold:
            continue
        if acc_cand.get("strand") != cand_strand:
            continue
        acc_start = acc_cand.get("hit_start", 0)
        acc_end = acc_cand.get("hit_end", 0)
        # Inclusive-coord overlap: intervals [cand_start,cand_end] and
        # [acc_start,acc_end] overlap iff start_max <= end_min.
        if max(cand_start, acc_start) <= min(cand_end, acc_end):
            return acc_cand.get("_dedup_tag", "?")
    return None


def _check_cassette(
    data_cols: set, gap_residues: int, cand_info: dict,
    accepted_meta: list, max_overlap: int,
    min_size_ratio: float, min_col_overlap: float, min_intron_bp: int,
    cand_covered_blosum: float = 0.0,
    min_cassette_ratio: float = 0.85,
    min_col_overlap_larger: float = 0.75,
    cand_tag: str = "?",
    trace_sink: Optional[List[str]] = None,
) -> Optional[Tuple[str, str]]:
    """Check if candidate is a cassette exon of any accepted sibling.
    Returns (acc_tag, cassette_type_suggestion) if cassette, else None.
    Caller assigns the cassette_type label.
    """
    # Score gate: cand's covered_blosum must be >= min_cassette_ratio
    # of the sibling's, to keep low-quality ORFs out of cassette groups
    # on geometry alone. If trace_sink is provided, one line per
    # compared sibling is appended showing each gate's outcome.
    for acc_data_cols, acc_gap_res, acc_cand in accepted_meta:
        acc_tag = acc_cand.get("_dedup_tag", "?")
        acc_overlap = len(data_cols & acc_data_cols)
        smaller = min(gap_residues, acc_gap_res)
        larger = max(gap_residues, acc_gap_res)
        size_ratio = (smaller / larger) if larger > 0 else 0.0
        col_overlap_ratio = (acc_overlap / smaller) if smaller > 0 else 0.0
        col_overlap_ratio_larger = (acc_overlap / larger) if larger > 0 else 0.0
        cand_scaf = cand_info.get("scaffold")
        acc_scaf = acc_cand.get("scaffold")
        cand_strand = cand_info.get("strand")
        acc_strand = acc_cand.get("strand")
        same_scaf = cand_scaf == acc_scaf
        same_strand = cand_strand == acc_strand
        cand_start = cand_info.get("hit_start", 0)
        acc_start = acc_cand.get("hit_start", 0)
        genomic_dist = abs(cand_start - acc_start)
        acc_covered = acc_cand.get("_covered_blosum", 0.0)
        score_ratio = (
            (cand_covered_blosum / acc_covered) if acc_covered > 0 else float("inf")
        )

        # Evaluate gates in order.  The first failing gate sets outcome;
        # all gate values are recorded regardless so the trace captures
        # the full picture per sibling.
        if acc_overlap <= max_overlap:
            outcome = f"FAIL_max_overlap(acc_overlap={acc_overlap}<={max_overlap})"
        elif larger == 0:
            outcome = "FAIL_zero_size"
        elif size_ratio < min_size_ratio:
            outcome = f"FAIL_size_ratio({size_ratio:.3f}<{min_size_ratio})"
        elif smaller > 0 and col_overlap_ratio < min_col_overlap:
            outcome = f"FAIL_col_overlap({col_overlap_ratio:.3f}<{min_col_overlap})"
        elif larger > 0 and col_overlap_ratio_larger < min_col_overlap_larger:
            outcome = (
                f"FAIL_col_overlap_larger("
                f"{col_overlap_ratio_larger:.3f}<{min_col_overlap_larger})"
            )
        elif not same_scaf:
            outcome = f"FAIL_scaffold(cand={cand_scaf!r}!=acc={acc_scaf!r})"
        elif not same_strand:
            outcome = f"FAIL_strand(cand={cand_strand!r}!=acc={acc_strand!r})"
        elif genomic_dist < min_intron_bp:
            outcome = f"FAIL_min_intron(dist={genomic_dist}<{min_intron_bp})"
        elif acc_covered > 0 and cand_covered_blosum < acc_covered * min_cassette_ratio:
            outcome = (
                f"FAIL_score_ratio(cand_cov={cand_covered_blosum:.1f}% "
                f"< acc_cov={acc_covered:.1f}% * {min_cassette_ratio}"
                f"={acc_covered * min_cassette_ratio:.1f}%, ratio={score_ratio:.3f})"
            )
        else:
            outcome = f"ACCEPT(dist={genomic_dist})"

        if trace_sink is not None:
            trace_sink.append(
                f"CASSETTE_GATE cand={cand_tag} acc={acc_tag} -> {outcome} | "
                f"acc_overlap={acc_overlap} max_overlap={max_overlap} | "
                f"gap_residues={gap_residues} acc_gap_res={acc_gap_res} "
                f"size_ratio={size_ratio:.3f} (min={min_size_ratio}) | "
                f"col_overlap_ratio={col_overlap_ratio:.3f} (min={min_col_overlap}) | "
                f"col_overlap_ratio_larger={col_overlap_ratio_larger:.3f} "
                f"(min={min_col_overlap_larger}) | "
                f"scaf=({cand_scaf},{acc_scaf}) strand=({cand_strand},{acc_strand}) | "
                f"genomic_dist={genomic_dist} (min={min_intron_bp}) | "
                f"cand_covered={cand_covered_blosum:.1f}% "
                f"acc_covered={acc_covered:.1f}% score_ratio={score_ratio:.3f} "
                f"(min={min_cassette_ratio})"
            )

        if outcome.startswith("ACCEPT"):
            return acc_tag, str(genomic_dist)
    return None


def _apply_cull_drops(
    seq: str, full_tuple: tuple, nt_cull_map: dict, header: str,
) -> Tuple[str, str, int, int]:
    """Apply column_cull drops to produce culled AA and NT.
    Returns (culled_aa, culled_nt, culled_start, culled_end). Genomic
    coords are already refined upstream after cull_columns(); only AA
    and NT need per-call derivation here."""
    culled_aa = seq.replace("-", "").replace(".", "")
    cand = full_tuple[7]
    orig_nt = cand["nt_seq"]
    drops = nt_cull_map.get(header, set())
    if drops:
        codons = [orig_nt[i:i + 3] for i in range(0, len(orig_nt), 3)]
        for idx in sorted(drops, reverse=True):
            if 0 <= idx < len(codons):
                codons.pop(idx)
        culled_nt = "".join(codons)
    else:
        culled_nt = orig_nt

    return culled_aa, culled_nt, cand["hit_start"], cand["hit_end"]


def _build_survivor_tuple(
    header: str, seq: str, full_tuple: tuple,
    nt_cull_map: dict, blosum_pct: float, gap_residues: int,
    win_start: int = -1, win_end: int = -1,
    covered_blosum: float = 0.0,
) -> tuple:
    """Build an updated survivor tuple with culled coords and scores."""
    culled_aa, culled_nt, culled_start, culled_end = _apply_cull_drops(
        seq, full_tuple, nt_cull_map, header,
    )
    cand = full_tuple[7]
    updated_cand = dict(cand)
    updated_cand["hit_start"] = culled_start
    updated_cand["hit_end"] = culled_end
    updated_cand["blosum_score"] = blosum_pct
    updated_cand["covered_blosum"] = covered_blosum
    updated_cand["gap_residues"] = gap_residues
    updated_cand["win_start"] = win_start
    updated_cand["win_end"] = win_end
    return (
        full_tuple[0], culled_aa, culled_nt,
        win_start, win_end, full_tuple[5],
        full_tuple[6], updated_cand,
    )


# Minimum AA residues remaining after the final split pass. Anything
# below this gets kicked. Mirrors the 15-residue floor already used by
# the gap/flank scorer and the _MIN_INTRON_BP intuitive scale.
_MIN_AA_AFTER_SPLIT = 15


class SplitPayload(NamedTuple):
    """Per-gene state threaded from process_gene to do_folder's final
    split pass.  All string keys are the pre-rename (tmp-tag) headers;
    do_folder applies the tmp->final substitution before run_final_split.
    """
    aa_records: List[Tuple[str, str]]
    cull_nt_seqs: Dict[str, str]
    nt_cull_map: Dict[str, Set[int]]
    cluster_by_header: Dict[str, str]
    orig_aa_len_by_header: Dict[str, int]
    dst_aa: str
    dst_nt: str
    tmpdir: str
    aa_file: str
    table: int
    verbose: int
    compress: str
    skip_exon_split: bool
    gene_tag: str


class GeneJob(NamedTuple):
    aa_file: str
    input_aa_path: str
    input_nt_path: str
    out_aa_path: str
    out_nt_path: str
    recovered: Optional[List[Tuple]]
    flank_hits: Optional[List[Tuple]]
    gap_hits: Optional[List[Tuple]]
    compress: str
    table: int
    verbose: int
    debug_level: int
    log_dir: Optional[str]
    skip_exon_split: bool = False
    disable_column_cull: bool = False


# Module-level globals set by init_pool_worker for multiprocessing Pool
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""
pool_clusters: Dict[str, Dict[str, List[str]]] = {}


def _first_res_col(seq: str) -> int:
    for idx, ch in enumerate(seq):
        if ch not in "-.":
            return idx
    return len(seq)


def _last_res_col(seq: str) -> int:
    for idx in range(len(seq) - 1, -1, -1):
        if seq[idx] not in "-.":
            return idx
    return -1


def _tag_from_header(hdr: str) -> str:
    parts = hdr.split("|")
    return parts[3] if len(parts) > 3 else hdr


def _apply_drop(
    hdr: str,
    drop_cols: Set[int],
    records_map: Dict[str, str],
    nt_cull_map: Dict[str, Set[int]],
    orig_aa_len_by_header: Dict[str, int],
) -> int:
    """Gap out ``drop_cols`` in records_map[hdr] and project those
    residue columns onto nt_cull_map.  Returns the number of residue
    columns actually dropped (not counting cols that were already gaps).
    """
    if not drop_cols:
        return 0
    seq = records_map[hdr]
    residue_cols = [c for c in drop_cols if 0 <= c < len(seq) and seq[c] not in "-."]
    chars = list(seq)
    for c in drop_cols:
        if 0 <= c < len(chars):
            chars[c] = "-"
    records_map[hdr] = "".join(chars)
    if not residue_cols:
        return 0
    orig_len = orig_aa_len_by_header.get(hdr, 0)
    if orig_len > 0:
        existing = nt_cull_map.get(hdr, set())
        kept_sorted = sorted(set(range(orig_len)) - existing)
        residue_col_set = set(residue_cols)
        aligned_idx = 0
        new_drops: List[int] = []
        for col, ch in enumerate(seq):
            if ch in "-.":
                continue
            if col in residue_col_set and aligned_idx < len(kept_sorted):
                new_drops.append(kept_sorted[aligned_idx])
            aligned_idx += 1
        if new_drops:
            nt_cull_map.setdefault(hdr, set()).update(new_drops)
    return len(residue_cols)


def run_final_split(
    gene_tag: str,
    records: List[Tuple[str, str]],
    cluster_by_header: Dict[str, str],
    orig_aa_len_by_header: Dict[str, int],
    nt_cull_map: Dict[str, Set[int]],
    gff_nodes: Dict[str, Tuple[str, int, int, str]],
    skip_exon_split: bool,
) -> Tuple[
    List[Tuple[str, str]],
    Set[str],
    Dict[str, Tuple[int, int]],
    List[str],
]:
    """Final per-cluster split pass, mirroring genome_resolve. Inputs
    keyed by final (post-rename) headers. Returns (new_records,
    kicked_headers, split_trim_by_node_name, split_calc_log).
    """
    # Cassette detection: same geometric gates as genome_resolve's
    # _is_cassette_pair (via split_calc.detect_cassette_groups). Sibling
    # groups built by union-find; genomic-first member is the rep.
    # Non-reps sit out the pairwise split and get rep-window propagation.
    split_kicked: Set[str] = set()
    split_calc_log: List[str] = []
    split_trim: Dict[str, List[int]] = defaultdict(lambda: [0, 0])  # node -> [left, right]

    split_calc_log.append(
        f"# gene={gene_tag} candidates_with_cluster={len(cluster_by_header)}"
        + (" split_calc=skipped (--skip-exon-split)" if skip_exon_split else "")
    )

    if skip_exon_split or not cluster_by_header or not records:
        return records, split_kicked, {}, split_calc_log

    records_map: Dict[str, str] = {h: s for h, s in records}
    ref_only_seqs = [s for h, s in records if h.endswith(".")]
    ref_columns = build_ref_columns(ref_only_seqs)

    # Build per-cluster membership from the final-tag header map.
    cluster_members: Dict[str, List[str]] = defaultdict(list)
    for hdr, ck in cluster_by_header.items():
        if hdr in records_map:
            cluster_members[ck].append(hdr)

    # Header -> (parent_scaffold, genomic_start, strand).  gff_nodes
    # stores (scaffold, start, end, strand); strand and start are the
    # fields needed by the cassette-pair gates (same semantics as
    # resolve's node_to_gff_data).
    def _header_to_gff(hdr: str) -> Optional[Tuple[str, int, str]]:
        tag = _tag_from_header(hdr)
        entry = gff_nodes.get(tag)
        if entry is None:
            return None
        scaffold, start, _end, strand = entry
        return scaffold, start, strand

    gene_cluster_sections: List[str] = []
    for ck in sorted(cluster_members.keys()):
        cluster_all = cluster_members[ck]

        # Geometric cassette detection: same gates as resolve's
        # _is_cassette_pair (now in shared util), union-find grouped.
        groups = detect_cassette_groups(
            cluster_all, records_map, _header_to_gff,
        )
        cassette_non_reps: Set[str] = set()
        for group in groups:
            for sib in group[1:]:
                cassette_non_reps.add(sib)

        members = [m for m in cluster_all if m not in cassette_non_reps]
        if len(members) < 2 and not groups:
            continue

        members.sort(key=lambda h: (_first_res_col(records_map[h]), h))
        cluster_block: List[str] = []

        for i in range(len(members)):
            a_hdr = members[i]
            if a_hdr in split_kicked:
                continue
            for j in range(i + 1, len(members)):
                b_hdr = members[j]
                if b_hdr in split_kicked:
                    continue
                seq_a = records_map[a_hdr]
                seq_b = records_map[b_hdr]
                data_cols_a = {c for c, ch in enumerate(seq_a) if ch not in "-."}
                data_cols_b = {c for c, ch in enumerate(seq_b) if ch not in "-."}
                if not (data_cols_a & data_cols_b):
                    continue
                a_first = _first_res_col(seq_a)
                a_last = _last_res_col(seq_a)
                b_first = _first_res_col(seq_b)
                b_last = _last_res_col(seq_b)
                overlap_start = max(a_first, b_first)
                overlap_end = min(a_last, b_last) + 1
                if overlap_end <= overlap_start:
                    continue

                # Belt-and-suspenders: runtime cassette-pair skip, same
                # as resolve's split loop.  A pair can pass the gates
                # here even if it wasn't union-grouped (e.g. because
                # the rep got trimmed by an earlier pair, shifting its
                # data cols below the overlap floor).
                gff_a = _header_to_gff(a_hdr)
                gff_b = _header_to_gff(b_hdr)
                if gff_a is not None and gff_b is not None:
                    if is_cassette_pair(
                        seq_a, seq_b,
                        gff_a[0], gff_a[1],
                        gff_b[0], gff_b[1],
                    ):
                        cluster_block.append(
                            f"# cassette_pair SKIP: {_tag_from_header(a_hdr)} "
                            f"vs {_tag_from_header(b_hdr)}"
                        )
                        continue

                kmer_a = seq_a[overlap_start:overlap_end]
                kmer_b = seq_b[overlap_start:overlap_end]
                if is_same_kmer(kmer_a, kmer_b):
                    continue

                split_k = calculate_split(
                    seq_a, seq_b, overlap_start, overlap_end, ref_columns,
                )
                before_a = seq_a
                before_b = seq_b
                a_drop_cols = set(range(split_k, a_last + 1))
                b_drop_cols = set(range(b_first, split_k))
                a_dropped = _apply_drop(
                    a_hdr, a_drop_cols, records_map, nt_cull_map, orig_aa_len_by_header,
                )
                b_dropped = _apply_drop(
                    b_hdr, b_drop_cols, records_map, nt_cull_map, orig_aa_len_by_header,
                )
                if a_dropped:
                    split_trim[_tag_from_header(a_hdr)][1] += a_dropped
                if b_dropped:
                    split_trim[_tag_from_header(b_hdr)][0] += b_dropped

                a_after = records_map[a_hdr]
                b_after = records_map[b_hdr]
                a_remaining = sum(1 for ch in a_after if ch not in "-.")
                b_remaining = sum(1 for ch in b_after if ch not in "-.")

                cluster_block.append(f">{a_hdr} vs {b_hdr}")
                cluster_block.append(f">{a_hdr} (before)")
                cluster_block.append(before_a)
                cluster_block.append(f">{b_hdr} (before)")
                cluster_block.append(before_b)
                cluster_block.append(f"Split at {split_k}")
                cluster_block.append(
                    f"Trimmed {_tag_from_header(a_hdr)} by {a_dropped} AA, "
                    f"{_tag_from_header(b_hdr)} by {b_dropped} AA"
                )
                cluster_block.append(f">{a_hdr} (after)")
                cluster_block.append(a_after)
                cluster_block.append(f">{b_hdr} (after)")
                cluster_block.append(b_after)

                if a_remaining < _MIN_AA_AFTER_SPLIT:
                    split_kicked.add(a_hdr)
                    cluster_block.append(
                        f"Kicking {a_hdr} due to < {_MIN_AA_AFTER_SPLIT} AA after split"
                    )
                    cluster_block.append("")
                    break
                if b_remaining < _MIN_AA_AFTER_SPLIT:
                    split_kicked.add(b_hdr)
                    cluster_block.append(
                        f"Kicking {b_hdr} due to < {_MIN_AA_AFTER_SPLIT} AA after split"
                    )
                    cluster_block.append("")
                    continue
                cluster_block.append("")

        # Cassette propagation: propagate each rep's post-split window
        # to its non-rep siblings.  Mirrors genome_resolve cassette
        # trim propagation -- rep getting kicked means siblings get
        # trimmed against an empty window and also get kicked.
        for group in groups:
            rep_hdr = group[0]
            siblings = group[1:]
            if rep_hdr not in records_map:
                continue
            rep_seq = records_map[rep_hdr]
            rep_start = _first_res_col(rep_seq)
            rep_last = _last_res_col(rep_seq)
            rep_end = rep_last + 1 if rep_last >= 0 else rep_start

            cluster_block.append(
                f"# cassette_trim rep={_tag_from_header(rep_hdr)} "
                f"window=[{rep_start},{rep_end}) siblings={len(siblings)}"
            )
            if rep_hdr in split_kicked:
                cluster_block.append(
                    f"# cassette rep {_tag_from_header(rep_hdr)} is kicked; "
                    f"siblings will be trimmed against empty window"
                )

            for sib_hdr in siblings:
                if sib_hdr in split_kicked or sib_hdr not in records_map:
                    continue
                sib_seq = records_map[sib_hdr]
                sib_first = _first_res_col(sib_seq)
                sib_last = _last_res_col(sib_seq)
                sib_end = sib_last + 1 if sib_last >= 0 else sib_first

                trim_cols: Set[int] = set()
                for c in range(sib_first, min(sib_end, rep_start)):
                    trim_cols.add(c)
                for c in range(max(sib_first, rep_end), sib_end):
                    trim_cols.add(c)

                if not trim_cols:
                    continue

                before_sib = sib_seq
                dropped = _apply_drop(
                    sib_hdr, trim_cols, records_map, nt_cull_map, orig_aa_len_by_header,
                )
                sib_after = records_map[sib_hdr]
                remaining = sum(1 for ch in sib_after if ch not in "-.")

                # Cassette trim is window-bounded, so we allocate to
                # the side that was trimmed: left-of-rep_start -> left,
                # right-of-rep_end -> right.  split_trim uses AA coords
                # per side so the GFF patch can convert back to bp.
                left_trim = sum(
                    1 for c in trim_cols
                    if c < rep_start and 0 <= c < len(before_sib) and before_sib[c] not in "-."
                )
                right_trim = dropped - left_trim
                tag = _tag_from_header(sib_hdr)
                if left_trim:
                    split_trim[tag][0] += left_trim
                if right_trim:
                    split_trim[tag][1] += right_trim

                cluster_block.append(
                    f"cassette_trim {tag} dropped {dropped} AA outside "
                    f"rep window [{rep_start},{rep_end})"
                )
                cluster_block.append(f">{sib_hdr} (before)")
                cluster_block.append(before_sib)
                cluster_block.append(f">{sib_hdr} (after)")
                cluster_block.append(sib_after)

                if remaining < _MIN_AA_AFTER_SPLIT:
                    split_kicked.add(sib_hdr)
                    cluster_block.append(
                        f"Kicking {sib_hdr} due to < {_MIN_AA_AFTER_SPLIT} "
                        f"AA after cassette trim"
                    )
                cluster_block.append("")

        if cluster_block:
            cluster_data_cols: Set[int] = set()
            for hdr in cluster_all:
                s = records_map[hdr]
                for c, ch in enumerate(s):
                    if ch not in "-.":
                        cluster_data_cols.add(c)
            if cluster_data_cols:
                c_start = min(cluster_data_cols)
                c_end = max(cluster_data_cols) + 1
            else:
                c_start, c_end = 0, 0
            gene_cluster_sections.append(
                f">{gene_tag}_cluster_{ck}_{c_start}:{c_end} "
                f"members={len(cluster_all)}"
            )
            gene_cluster_sections.extend(cluster_block)

    if gene_cluster_sections:
        split_calc_log.extend(gene_cluster_sections)

    new_records: List[Tuple[str, str]] = []
    for h, s in records:
        if h in split_kicked:
            continue
        new_records.append((h, records_map.get(h, s)))

    return (
        new_records,
        split_kicked,
        {k: (v[0], v[1]) for k, v in split_trim.items() if v[0] or v[1]},
        split_calc_log,
    )


def init_pool_worker(gff_nodes, tmpdir, clusters=None):
    global pool_gff_nodes, pool_tmpdir, pool_clusters
    pool_gff_nodes = gff_nodes
    pool_tmpdir = tmpdir
    pool_clusters = clusters if clusters is not None else {}


def genomic_sort_key(record, gff_nodes):
    header = record[0]
    fields = header.split("|")
    node_field = fields[3] if len(fields) > 3 else ""
    node_name = node_field
    gff_entry = gff_nodes.get(node_name)
    if gff_entry:
        parent, start, end, _ = gff_entry
    else:
        parent = ""
        start = end = 0
    primary = node_name.split("&&")[0].split("_")[0]
    try:
        node_int = int(primary)
    except (ValueError, TypeError):
        node_int = 0
    return (parent, start, end, node_int, node_field)


def parse_fasta_str(filepath):
    """Wrap parse_fasta, normalising any int headers to str."""
    for header, seq in parse_fasta(filepath):
        yield (str(header) if isinstance(header, int) else header), seq


def post_process_gene(job: GeneJob) -> Tuple[Set[str], Set[str], List[Tuple], List[Tuple], List[str], Tuple[float, float, float], Optional[SplitPayload]]:
    """Process a single gene: hmm_align, column_cull, codon_map_nt.
    Returns (kicked_headers, kicked_nodes, surviving_flank_hits,
    surviving_gap_hits, rejection_log, timings, split_payload).
    """
    # split_payload is None for genes that short-circuit via file copy
    # (no recovered/flank/gap hits); otherwise carries records and
    # keymaps for do_folder's final split pass. FASTA write and
    # codon-map NT alignment deferred to do_folder so files on disk
    # reflect the post-split alignment.
    gff_nodes = pool_gff_nodes
    tmpdir = pool_tmpdir
    clusters_by_gene = pool_clusters

    aa_file = job.aa_file
    nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
    src_aa = path.join(job.input_aa_path, aa_file)
    dst_aa = path.join(job.out_aa_path, aa_file)
    src_nt = path.join(job.input_nt_path, nt_file)
    dst_nt = path.join(job.out_nt_path, nt_file)

    def _empty():
        # Fresh mutable containers each call; caller may mutate.
        return set(), set(), [], [], [], (0.0, 0.0, 0.0), None

    # No recovered exons, flank hits, or gap hits -- just copy
    if job.recovered is None and job.flank_hits is None and job.gap_hits is None:
        copy(src_aa, dst_aa)
        if path.exists(src_nt):
            copy(src_nt, dst_nt)
        return _empty()

    recovered = job.recovered or []
    flank_hits = job.flank_hits or []
    gap_hits = job.gap_hits or []
    rejection_log: List[str] = []

    try:
        existing = list(parse_fasta_str(src_aa))
    except (ValueError, OSError):
        print(f"[exonfinder] Failed to parse fasta '{src_aa}': {traceback.format_exc()}")
        return _empty()

    refs_aa = []
    cands_aa = []
    for header, seq in existing:
        if header.endswith("."):
            refs_aa.append((header, seq))
        else:
            cands_aa.append((header, seq.replace("-", "").replace(".", "")))

    for _gene, exon_header, aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
        cands_aa.append((exon_header, aa_seq))

    # Build a map from flank header -> (gap_start, gap_end, full_tuple)
    flank_gap_map = {}
    for ft in flank_hits:
        flank_header, flank_aa, flank_nt = ft[0], ft[1], ft[2]
        gap_start, gap_end = ft[3], ft[4]
        cands_aa.append((flank_header, flank_aa))
        flank_gap_map[flank_header] = (gap_start, gap_end, ft)

    # Build a map from gap header -> list of (gap_start, gap_end, full_tuple).
    # The same ORF can be a candidate for multiple gaps (e.g. different clusters
    # sharing the same genomic search region).
    gap_gap_map: Dict[str, List] = defaultdict(list)
    gap_seen_headers: Set[str] = set()
    for gt in gap_hits:
        gap_header, gap_aa, gap_nt = gt[0], gt[1], gt[2]
        gap_start, gap_end = gt[3], gt[4]
        if gap_header not in gap_seen_headers:
            cands_aa.append((gap_header, gap_aa))
            gap_seen_headers.add(gap_header)
        gap_gap_map[gap_header].append((gap_start, gap_end, gt))

    t_hmm = time()
    # Pass the pool's tmpdir so the four scratch files (aln, hmm, cand, result)
    # land on tmpfs (e.g. /dev/shm) instead of disk.  Coerce empty/None to
    # None so hmm_align falls back to the system default cleanly.  gene_name
    # is threaded through so concurrent workers don't clash on HMMER scratch.
    gene_name = aa_file.split(".", 1)[0]
    aligned = list(hmm_align(cands_aa, refs_aa, tmpdir or None, gene_name))
    t_hmm = time() - t_hmm

    cull_nt_seqs = {}
    if path.exists(src_nt):
        try:
            for header, seq in parse_fasta_str(src_nt):
                cull_nt_seqs[header] = seq.replace("-", "").replace(".", "")
        except (ValueError, OSError):
            print(f"[exonfinder] Failed to parse NT fasta '{src_nt}': {traceback.format_exc()}")

    for _gene, exon_header, _aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
        cull_nt_seqs[exon_header] = nt_seq

    for ft in flank_hits:
        cull_nt_seqs[ft[0]] = ft[2]

    for gt in gap_hits:
        cull_nt_seqs[gt[0]] = gt[2]

    t_cull = time()
    if job.disable_column_cull:
        culled_records = list(aligned)
        nt_cull_map = {}
    else:
        culled_records, nt_cull_map, _gff_cull_map, _gff_intron_map, _exon_split_map = (
            cull_columns(
                aligned,
                nt_seqs=cull_nt_seqs,
                debug=job.debug_level,
                log_dir=job.log_dir,
            )
        )
    t_cull = time() - t_cull

    # every downstream dedup check (monotonicity, genomic-overlap, cassette)
    # reads refined genomic coords, not raw ORF extraction spans.  Without
    # this, a frame-shifted re-extraction's raw span can overlap an accepted
    # sibling's raw span even when the refined spans don't touch, producing
    # Low-complexity nucleotide scan.
    culled_headers = {h for h, _ in culled_records if not h.endswith(".")}
    if culled_headers and cull_nt_seqs:
        lc_kicked = set()
        for header in culled_headers:
            nt_seq = cull_nt_seqs.get(header)
            if nt_seq and is_low_complexity_nt(nt_seq):
                lc_kicked.add(header)
        if lc_kicked:
            for h in lc_kicked:
                rejection_log.append(f"REJECTED {h}: low-complexity nucleotide sequence")
            culled_records = [(h, s) for h, s in culled_records if h not in lc_kicked]
            for h in lc_kicked:
                cull_nt_seqs.pop(h, None)

    # Project column_cull drops onto each candidate's hit_start/hit_end
    _updated_cand_ids = set()
    for header, seq in culled_records:
        if header.endswith("."):
            continue
        full_tuple = None
        if header in flank_gap_map:
            full_tuple = flank_gap_map[header][2]
        elif header in gap_gap_map:
            # All entries for one header share the same full_tuple / cand_info.
            full_tuple = gap_gap_map[header][0][2]
        if full_tuple is None:
            continue
        cand = full_tuple[7]
        cand_id = id(cand)
        if cand_id in _updated_cand_ids:
            continue
        _updated_cand_ids.add(cand_id)

        drops = nt_cull_map.get(header, set())
        orig_aa_len = len(cand["aa_seq"])
        # Two-pointer scans for the first/last kept index. Avoids the
        # full-range set-diff + sort the previous code did per candidate.
        left_trim = 0
        while left_trim < orig_aa_len and left_trim in drops:
            left_trim += 1
        if left_trim == orig_aa_len:
            continue
        right_trim = 0
        while right_trim < orig_aa_len and (orig_aa_len - 1 - right_trim) in drops:
            right_trim += 1
        if left_trim == 0 and right_trim == 0:
            continue
        strand = cand["strand"]
        orig_start = cand["hit_start"]
        orig_end = cand["hit_end"]
        if strand == "-":
            culled_start = orig_start + right_trim * 3
            culled_end = orig_end - left_trim * 3
        else:
            culled_start = orig_start + left_trim * 3
            culled_end = orig_end - right_trim * 3
        if culled_start > culled_end:
            continue
        cand["hit_start"] = culled_start
        cand["hit_end"] = culled_end

    # Shared constants for flank and gap dedup
    _MIN_CASSETTE_SIZE_RATIO = 0.75
    _MIN_CASSETTE_COL_OVERLAP = 0.80
    # Symmetric overlap floor: acc_overlap / larger.  Catches the case
    # where a short fragment is nested inside a longer sibling.  The
    # asymmetric _MIN_CASSETTE_COL_OVERLAP gate (acc_overlap / smaller)
    # passes containment because the denominator is the nested one; this
    # gate rejects it by requiring the longer sibling's columns to also
    # be mostly shared.  Real duplicated-module cassette partners occupy
    # the same reference slot and pass both gates.
    _MIN_CASSETTE_COL_OVERLAP_LARGER = 0.75
    _MIN_INTRON_BP = 30

    # Filter FLANK_ candidates: use the adjacent node's post-hmmalign
    # position to define the gap window, then check which columns in that
    # window have expected ref data (>=30% of refs have a residue).
    # The candidate must place residues at those ref-data columns.
    surviving_flanks = []
    if flank_gap_map:
        aln_len = len(culled_records[0][1]) if culled_records else 0

        # Ref sequences for column classification
        ref_seqs_culled = [s for h, s in culled_records if h.endswith(".")]
        n_refs = len(ref_seqs_culled)

        # Build node_name -> aligned sequence lookup
        node_to_seq = {}
        for h, s in culled_records:
            if h.endswith(".") or h in flank_gap_map:
                continue
            fields = h.split("|")
            if len(fields) > 3:
                nf = fields[3]
                node_to_seq[nf] = s

        filtered_culled = []
        pending_flanks = []  # (blosum_pct, header, seq, data_cols, full_tuple, gap_residues, win_start, win_end, covered_pct, is_leading_cand, adj_node_name)
        # Cache ref_data_cols and (pssm, full_max) by (win_start, win_end).
        # Both depend only on the window and ref_seqs_culled (stable across
        # this loop), so identical windows produce identical results.  Avoids
        # rebuilding the PSSM per candidate.
        _window_cache: Dict[Tuple[int, int], Tuple[Set[int], Dict[int, Tuple[Dict[str, float], float]], float]] = {}
        for header, seq in culled_records:
            if header not in flank_gap_map:
                filtered_culled.append((header, seq))
                continue
            _gap_start, _gap_end, full_tuple = flank_gap_map[header]
            is_leading_cand = full_tuple[5]
            adj_node_name = full_tuple[6]

            adj_seq = node_to_seq.get(adj_node_name)
            if adj_seq is None:
                continue

            adj_first, adj_last = _seq_residue_bounds(adj_seq)
            if adj_first == -1:
                continue

            if is_leading_cand:
                win_start, win_end = 0, adj_first
            else:
                win_start, win_end = adj_last + 1, aln_len
            if win_end <= win_start:
                continue

            _wkey = (win_start, win_end)
            cached = _window_cache.get(_wkey)
            if cached is None:
                ref_data_cols = _compute_ref_data_cols(ref_seqs_culled, n_refs, win_start, win_end)
                pssm = _precompute_pssm(ref_seqs_culled, ref_data_cols)
                full_max = sum(cm for _, cm in pssm.values())
                _window_cache[_wkey] = (ref_data_cols, pssm, full_max)
            else:
                ref_data_cols, pssm, full_max = cached

            gap_residues = sum(1 for col in ref_data_cols if col < len(seq) and seq[col] not in "-.")
            if gap_residues < 15:
                continue

            cand_total, max_total, scored_cols = _score_candidate(seq, pssm)
            blosum_pct = (cand_total / full_max * 100.0) if full_max > 0 else 0.0
            covered_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

            tag = _tag_from_header(header)
            cand_info = full_tuple[7]
            region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
            direction = "leading" if is_leading_cand else "trailing"

            if job.debug_level:
                pssm_total_cols = len(pssm)
                missed_cols = pssm_total_cols - scored_cols
                rejection_log.append(
                    f"DEBUG_SCORE {tag}: full_blosum={blosum_pct:.1f}% covered_blosum={covered_pct:.1f}% "
                    f"scored_cols={scored_cols}/{pssm_total_cols} missed={missed_cols} "
                    f"gap_residues={gap_residues} {direction} adj_node={adj_node_name} region={region}"
                )

            if covered_pct < 20.0:
                aa_len = sum(1 for ch in seq if ch not in "-.")
                rejection_log.append(
                    f"REJECTED {tag}: covered_blosum={covered_pct:.1f}% < 20% "
                    f"(full_blosum={blosum_pct:.1f}%, gap_residues={gap_residues}, "
                    f"scored_cols={scored_cols}/{len(pssm)}, aa_len={aa_len}, "
                    f"{direction}, region={region})"
                )
                continue

            data_cols = {i for i, ch in enumerate(seq) if ch not in "-."}
            pending_flanks.append(
                (blosum_pct, header, seq, data_cols, full_tuple, gap_residues,
                 win_start, win_end, covered_pct, is_leading_cand, adj_node_name)
            )

        # Flank dedup: group by (adj_node_name, is_leading) so only flanks
        # competing for the same node's flank position are deduped against
        # each other.  Different gene copies (different scaffolds, different
        # adj nodes) must not compete.
        _FLANK_DEDUP_MAX_OVERLAP = 8
        flank_groups: Dict[Tuple, List] = defaultdict(list)
        flank_deferred = []  # deferred _build_survivor_tuple args
        for entry in pending_flanks:
            adj_node_name = entry[10]
            is_leading_cand = entry[9]
            flank_groups[(adj_node_name, is_leading_cand)].append(entry)

        for group_key, group_cands in flank_groups.items():
            group_cands.sort(key=lambda c: -c[0])  # descending full_blosum
            flank_accepted_meta = []  # (data_cols, gap_residues, cand_info_dict)
            # Maintained incrementally on each acceptance below; mirrors the
            # gap-dedup pattern at line 1719 to avoid an O(K^2 * M) rebuild.
            flank_claimed_cols: Set[int] = set()
            # _dedup_tag -> _orig_cand_info, for O(1) cassette-partner lookup.
            dedup_tag_to_orig: Dict[str, dict] = {}
            # Per-group counters for post-group summary.
            _grp_adj_node, _grp_is_leading = group_key
            _grp_in = len(group_cands)
            _grp_accepted = 0
            _grp_cassette = 0
            _grp_monotonic_rej = 0
            _grp_overlap_rej = 0
            for blosum_pct, header, seq, data_cols, full_tuple, gap_residues, win_start, win_end, covered_pct, is_leading_cand, adj_node_name in group_cands:
                tag = _tag_from_header(header)
                cand_info = full_tuple[7]
                region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
                direction = "leading" if is_leading_cand else "trailing"

                # Monotonicity check against accepted flank siblings
                cand_strand = cand_info.get("strand", "+")
                cand_scaffold = cand_info.get("scaffold", "")
                cand_genomic_start = cand_info.get("hit_start", 0)
                cand_genomic_end = cand_info.get("hit_end", 0)
                cand_msa_min = min(data_cols) if data_cols else 0
                cand_msa_max = max(data_cols) if data_cols else 0
                violator = _check_monotonicity(
                    cand_genomic_start, cand_msa_min, cand_msa_max,
                    cand_strand, cand_scaffold, flank_accepted_meta,
                )
                if violator:
                    rejection_log.append(
                        f"REJECTED {tag}: monotonic_violation with {violator} "
                        f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                        f"{direction}, region={region})"
                    )
                    _grp_monotonic_rej += 1
                    continue

                # Genomic-overlap check (see gap path for rationale).
                genomic_violator = _check_genomic_overlap(
                    cand_genomic_start, cand_genomic_end,
                    cand_strand, cand_scaffold, flank_accepted_meta,
                )
                if genomic_violator:
                    rejection_log.append(
                        f"REJECTED {tag}: genomic_overlap with {genomic_violator} "
                        f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                        f"frame={cand_info.get('frame', '?')}, "
                        f"{direction}, region={region})"
                    )
                    _grp_monotonic_rej += 1
                    continue

                # Overlap dedup with cassette escape
                overlap = len(data_cols & flank_claimed_cols)
                overlap_thr = min(_FLANK_DEDUP_MAX_OVERLAP, len(data_cols) * 0.5)

                if job.debug_level:
                    rejection_log.append(
                        f"DEBUG_DEDUP {tag}: flank "
                        f"data_cols={len(data_cols)} overlap={overlap} "
                        f"overlap_thr={overlap_thr:.0f} "
                        f"claimed={len(flank_claimed_cols)} "
                        f"full_blosum={blosum_pct:.1f}% covered_blosum={covered_pct:.1f}% "
                        f"gap_residues={gap_residues} {direction} region={region}"
                    )

                if overlap > overlap_thr:
                    cassette_type = "N-terminal" if is_leading_cand else "C-terminal"
                    cassette_trace: List[str] = []
                    result = _check_cassette(
                        data_cols, gap_residues, cand_info, flank_accepted_meta,
                        _FLANK_DEDUP_MAX_OVERLAP, _MIN_CASSETTE_SIZE_RATIO,
                        _MIN_CASSETTE_COL_OVERLAP, _MIN_INTRON_BP,
                        cand_covered_blosum=covered_pct,
                        min_col_overlap_larger=_MIN_CASSETTE_COL_OVERLAP_LARGER,
                        cand_tag=tag,
                        trace_sink=cassette_trace,
                    )
                    if job.debug_level and cassette_trace:
                        rejection_log.extend(cassette_trace)
                    if result:
                        acc_tag, gdist = result
                        rejection_log.append(
                            f"CASSETTE_DETECTED {tag}: flank cassette_pair with {acc_tag} "
                            f"(type={cassette_type}, genomic_dist={gdist}bp, "
                            f"direction={direction}, adj_node={adj_node_name}, "
                            f"cand_region={region}, "
                            f"cand_covered_blosum={covered_pct:.1f}%) -> accepted"
                        )
                        _grp_cassette += 1
                        cand_info["_cassette_sibling_tmp"] = acc_tag
                        cand_info["_cassette_type"] = cassette_type
                        partner_orig = dedup_tag_to_orig.get(acc_tag)
                        if partner_orig is not None:
                            partner_orig["_cassette_sibling_tmp"] = tag
                            partner_orig["_cassette_type"] = cassette_type
                        else:
                            # acc_tag was returned by _check_cassette which
                            # pulls it from _dedup_tag of a meta entry, so
                            # missing _orig_cand_info is a structural bug.
                            raise RuntimeError(
                                f"cassette partner {acc_tag} returned by _check_cassette "
                                f"for cand {tag} has no _orig_cand_info in "
                                f"flank_accepted_meta; metadata propagation broken"
                            )
                    else:
                        rejection_log.append(
                            f"REJECTED {tag}: flank dedup_overlap ({overlap} cols) "
                            f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                            f"full_blosum={blosum_pct:.1f}%, covered_blosum={covered_pct:.1f}%, "
                            f"gap_residues={gap_residues}, {direction}, region={region})"
                        )
                        _grp_overlap_rej += 1
                        continue

                # Accepted - defer survivor tuple building until after dedup
                # so cassette tags can propagate to both siblings.
                cand_info_copy = dict(cand_info)
                cand_info_copy["_dedup_tag"] = tag
                cand_info_copy["_covered_blosum"] = covered_pct
                cand_info_copy["_orig_cand_info"] = cand_info
                flank_accepted_meta.append((data_cols, gap_residues, cand_info_copy))
                flank_claimed_cols.update(data_cols)
                dedup_tag_to_orig[tag] = cand_info
                filtered_culled.append((header, seq))
                _grp_accepted += 1
                # Store args for deferred _build_survivor_tuple call
                flank_deferred.append(
                    (header, seq, full_tuple, nt_cull_map, blosum_pct, gap_residues, win_start, win_end, covered_pct)
                )

            # Per-group summary: emit always so group-level patterns are
            # visible without --debug-level.  Clean groups (1 in, 1
            # accepted, no rejections) are noisy -- suppress those.
            if _grp_in > 1 or _grp_cassette > 0 or _grp_monotonic_rej > 0 or _grp_overlap_rej > 0:
                rejection_log.append(
                    f"FLANK_GROUP_SUMMARY adj_node={_grp_adj_node} "
                    f"direction={'leading' if _grp_is_leading else 'trailing'} "
                    f"in={_grp_in} accepted={_grp_accepted} "
                    f"cassette={_grp_cassette} "
                    f"rej_monotonic={_grp_monotonic_rej} "
                    f"rej_overlap={_grp_overlap_rej}"
                )

        # Build survivor tuples after all cassette tagging is complete.
        for args_tuple in flank_deferred:
            surviving_flanks.append(_build_survivor_tuple(*args_tuple))
        culled_records = filtered_culled

    # Filter GAP candidates: find the gap window from the adjacent nodes'
    # positions in the culled alignment, then score candidates by coverage
    # of ref-data columns in that window.
    surviving_gaps = []
    if gap_gap_map:
        aln_len = len(culled_records[0][1]) if culled_records else 0
        ref_seqs_culled = [s for h, s in culled_records if h.endswith(".")]
        n_refs = len(ref_seqs_culled)

        # Build node_name -> aligned sequence lookup for gap window detection
        gap_node_to_seq = {}
        for h, s in culled_records:
            if h.endswith(".") or h in gap_gap_map:
                continue
            fields = h.split("|")
            if len(fields) > 3:
                gap_node_to_seq[fields[3]] = s

        # Phase 1: score all gap candidates, collect passing ones per cluster.
        # The same ORF can be a candidate for multiple gaps (different clusters
        # sharing the same genomic search region).  We try each gap entry and
        # accept under the best-scoring one.
        filtered_culled = []
        # pending_by_cluster: {cluster_key: [(blosum_pct, header, seq, data_cols, full_tuple, gap_residues)]}
        pending_by_cluster = defaultdict(list)
        # Cache ref_data_cols and (pssm, full_max) by (win_start, win_end).
        # Both depend only on the window and ref_seqs_culled (stable across
        # this loop), so identical windows produce identical results.  Avoids
        # rebuilding the PSSM per (candidate, gap_entry) pair.
        _window_cache: Dict[Tuple[int, int], Tuple[Set[int], Dict[int, Tuple[Dict[str, float], float]], float]] = {}
        for header, seq in culled_records:
            if header not in gap_gap_map:
                filtered_culled.append((header, seq))
                continue

            best_result = None  # (blosum_pct, gap_residues, full_tuple, data_cols, cluster_key)
            all_rejected_reasons = []

            for gap_start, gap_end, full_tuple in gap_gap_map[header]:
                node_a_name = full_tuple[5]
                node_b_name = full_tuple[6]

                seq_a = _find_node_seq(node_a_name, gap_node_to_seq)
                seq_b = _find_node_seq(node_b_name, gap_node_to_seq)

                tag = _tag_from_header(header)
                cand_info = full_tuple[7]
                region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
                cluster = cand_info.get("cluster_key", "?")
                strand = cand_info.get("strand", "+")

                # Window recalculation: strand-aware.
                # Plus: node_a left, node_b right. Minus: reversed.
                if seq_a is None or seq_b is None:
                    win_start = gap_start
                    win_end = min(gap_end, aln_len)
                else:
                    a_first, a_last = _seq_residue_bounds(seq_a)
                    b_first, b_last = _seq_residue_bounds(seq_b)
                    if a_first == -1 or b_first == -1:
                        win_start = gap_start
                        win_end = min(gap_end, aln_len)
                    elif strand == "-":
                        win_start = b_last + 1
                        win_end = a_first
                    else:
                        win_start = a_last + 1
                        win_end = b_first

                if win_end <= win_start:
                    continue

                _wkey = (win_start, win_end)
                cached = _window_cache.get(_wkey)
                if cached is None:
                    ref_data_cols = _compute_ref_data_cols(ref_seqs_culled, n_refs, win_start, win_end)
                    pssm = _precompute_pssm(ref_seqs_culled, ref_data_cols)
                    full_max = sum(cm for _, cm in pssm.values())
                    _window_cache[_wkey] = (ref_data_cols, pssm, full_max)
                else:
                    ref_data_cols, pssm, full_max = cached

                gap_residues = sum(1 for col in ref_data_cols if col < len(seq) and seq[col] not in "-.")
                if gap_residues < 15:
                    continue

                cand_total, max_total, scored_cols = _score_candidate(seq, pssm)

                # Full-window BLOSUM: score against ALL pssm columns in the
                # window, not just those the candidate covers.  This penalizes
                # short fragments that only hit a few columns.
                blosum_pct = (cand_total / full_max * 100.0) if full_max > 0 else 0.0
                covered_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

                if job.debug_level:
                    pssm_total_cols = len(pssm)
                    missed_cols = pssm_total_cols - scored_cols
                    rejection_log.append(
                        f"DEBUG_SCORE {tag}: full_blosum={blosum_pct:.1f}% covered_blosum={covered_pct:.1f}% "
                        f"scored_cols={scored_cols}/{pssm_total_cols} missed={missed_cols} "
                        f"gap_residues={gap_residues} cluster={cluster} region={region}"
                    )

                if covered_pct < 20.0:
                    aa_len = sum(1 for ch in seq if ch not in "-.")
                    all_rejected_reasons.append(
                        f"REJECTED {tag}: covered_blosum={covered_pct:.1f}% < 20% "
                        f"(full_blosum={blosum_pct:.1f}%, gap_residues={gap_residues}, "
                        f"scored_cols={scored_cols}/{len(pssm)}, aa_len={aa_len}, "
                        f"cluster={cluster}, region={region})"
                    )
                    continue

                # MXE tandem-scan validation: a candidate emitted from the
                # MXE tandem scan claims to be a new member of an existing
                # cassette family. Validate that claim against the siblings
                # already in that slot. A real tandem variant matches its
                # siblings in length (cassettes of the same MXE family are
                # near-identical length) and similarity (they descend from
                # the same ancestral duplication).
                mxe_slot = cand_info.get("mxe_slot_node", "")
                if mxe_slot:
                    cand_cluster_key = cand_info.get("cluster_key", "?")
                    sibling_tokens = _collect_mxe_slot_siblings(
                        gene=aa_file.removesuffix(".gz"),
                        candidate_cluster_key=cand_cluster_key,
                        left_flank=cand_info.get("node_a_name", ""),
                        right_flank=cand_info.get("node_b_name", ""),
                        mxe_slot_node=mxe_slot,
                        clusters=clusters_by_gene,
                    )
                    # Pull each sibling's MSA row and slice to the slot window.
                    sibling_slices: List[Tuple[str, str]] = []
                    for sib in sibling_tokens:
                        sib_row = gap_node_to_seq.get(sib)
                        if sib_row is None:
                            continue
                        sib_slice = sib_row[win_start:win_end]
                        if any(c not in "-." for c in sib_slice):
                            sibling_slices.append((sib, sib_slice))

                    if sibling_slices:
                        cand_slice = seq[win_start:win_end]
                        cand_len = sum(1 for c in cand_slice if c not in "-.")
                        sib_lens = [
                            sum(1 for c in s if c not in "-.")
                            for _, s in sibling_slices
                        ]
                        min_len = min(sib_lens)
                        max_len = max(sib_lens)
                        # Length gate: within +/- 20% of the sibling range.
                        if cand_len < min_len * 0.8 or cand_len > max_len * 1.2:
                            all_rejected_reasons.append(
                                f"REJECTED {tag}: mxe_slot={mxe_slot} "
                                f"length_fail cand_len={cand_len} "
                                f"sibling_range=[{min_len},{max_len}] "
                                f"siblings={sorted(s for s, _ in sibling_slices)} "
                                f"cluster={cluster}, region={region}"
                            )
                            continue
                        # Similarity gate: BLOSUM62 identity against best sibling.
                        sim_scores = [
                            (sib, _blosum_identity(cand_slice, sib_slice))
                            for sib, sib_slice in sibling_slices
                        ]
                        best_sib, best_sim = max(sim_scores, key=lambda x: x[1])
                        if best_sim < 0.25:
                            sim_report = ", ".join(
                                f"{s}={v:.1%}" for s, v in sim_scores
                            )
                            all_rejected_reasons.append(
                                f"REJECTED {tag}: mxe_slot={mxe_slot} "
                                f"similarity_fail best_sim={best_sim:.1%} < 25% "
                                f"against={best_sib} all_sims=[{sim_report}] "
                                f"cluster={cluster}, region={region}"
                            )
                            continue
                        if job.debug_level:
                            rejection_log.append(
                                f"DEBUG_MXE_SIB {tag}: slot={mxe_slot} "
                                f"cand_len={cand_len} "
                                f"sibling_range=[{min_len},{max_len}] "
                                f"best_sim={best_sim:.1%} against={best_sib}"
                            )

                # This gap entry passed.  Keep the best-scoring one by full_blosum
                # (used for dedup ranking where overlapping candidates compete).
                data_cols = {i for i, ch in enumerate(seq) if ch not in "-."}
                cluster_key = cand_info.get("cluster_key", "?")
                if best_result is None or blosum_pct > best_result[0]:
                    best_result = (blosum_pct, gap_residues, full_tuple, data_cols, cluster_key, win_start, win_end, covered_pct)

            if best_result is not None:
                blosum_pct, gap_residues, full_tuple, data_cols, cluster_key, win_start, win_end, covered_pct = best_result
                pending_by_cluster[cluster_key].append(
                    (blosum_pct, header, seq, data_cols, full_tuple, gap_residues, win_start, win_end, covered_pct)
                )
            else:
                # All gap entries rejected; log all reasons
                rejection_log.extend(all_rejected_reasons)

        # Phase 2: per-cluster greedy dedup on MSA data columns.
        # Sort by full_blosum (descending) so the candidate with best
        # window coverage wins.  Non-overlapping candidates in large
        # multi-exon gaps pass through since they don't share columns.
        #
        # Cassette-aware: when two candidates overlap heavily, check if
        # they resemble an MXE cassette pair (similar size, high
        # reciprocal column overlap, different genomic positions on the
        # same scaffold/strand).  If so, both survive.
        _GAP_DEDUP_MAX_OVERLAP = 8
        accepted_candidates = []
        for cluster_key, cands in pending_by_cluster.items():
            cands.sort(key=lambda c: -c[0])  # descending full_blosum
            claimed_cols = set()
            # Track accepted entries per-cluster for cassette comparison.
            accepted_meta = []
            # _dedup_tag -> _orig_cand_info, for O(1) cassette-partner lookup.
            dedup_tag_to_orig: Dict[str, dict] = {}
            # Per-cluster counters for post-cluster summary.
            _grp_in = len(cands)
            _grp_accepted = 0
            _grp_cassette = 0
            _grp_monotonic_rej = 0
            _grp_overlap_rej = 0
            for blosum_pct, header, seq, data_cols, full_tuple, gap_residues, win_start, win_end, covered_pct in cands:
                overlap = len(data_cols & claimed_cols)
                tag = _tag_from_header(header)
                cand_info = full_tuple[7]
                region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"

                if job.debug_level:
                    rejection_log.append(
                        f"DEBUG_DEDUP {tag}: cluster={cluster_key} "
                        f"data_cols={len(data_cols)} overlap={overlap} "
                        f"overlap_thr={min(_GAP_DEDUP_MAX_OVERLAP, len(data_cols) * 0.5):.0f} "
                        f"claimed={len(claimed_cols)} "
                        f"full_blosum={blosum_pct:.1f}% covered_blosum={covered_pct:.1f}% "
                        f"gap_residues={gap_residues} region={region}"
                    )

                # MXE-scan candidates are exempt: already validated by
                # length/similarity gates above.
                cand_strand = cand_info.get("strand", "+")
                cand_scaffold = cand_info.get("scaffold", "")
                cand_genomic_start = cand_info.get("hit_start", 0)
                cand_genomic_end = cand_info.get("hit_end", 0)
                cand_msa_min = min(data_cols) if data_cols else 0
                cand_msa_max = max(data_cols) if data_cols else 0
                is_mxe_scan_cand = bool(cand_info.get("mxe_slot_node", ""))
                violator = None if is_mxe_scan_cand else _check_monotonicity(
                    cand_genomic_start, cand_msa_min, cand_msa_max,
                    cand_strand, cand_scaffold, accepted_meta,
                )
                if violator:
                    rejection_log.append(
                        f"REJECTED {tag}: monotonic_violation with {violator} "
                        f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                        f"cluster={cluster_key}, region={region})"
                    )
                    _grp_monotonic_rej += 1
                    continue

                # Genomic-overlap check against accepted siblings.  Catches
                # frame-shifted / boundary-shifted re-recoveries of the same
                # locus that the MSA-column dedup misses when the two
                # recoveries land in different reference columns.
                genomic_violator = _check_genomic_overlap(
                    cand_genomic_start, cand_genomic_end,
                    cand_strand, cand_scaffold, accepted_meta,
                )
                if genomic_violator:
                    rejection_log.append(
                        f"REJECTED {tag}: genomic_overlap with {genomic_violator} "
                        f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                        f"frame={cand_info.get('frame', '?')}, "
                        f"cluster={cluster_key}, region={region})"
                    )
                    _grp_monotonic_rej += 1
                    continue

                overlap_thr = min(_GAP_DEDUP_MAX_OVERLAP, len(data_cols) * 0.5)
                if overlap > overlap_thr:
                    cassette_trace: List[str] = []
                    result = _check_cassette(
                        data_cols, gap_residues, cand_info, accepted_meta,
                        _GAP_DEDUP_MAX_OVERLAP, _MIN_CASSETTE_SIZE_RATIO,
                        _MIN_CASSETTE_COL_OVERLAP, _MIN_INTRON_BP,
                        cand_covered_blosum=covered_pct,
                        min_col_overlap_larger=_MIN_CASSETTE_COL_OVERLAP_LARGER,
                        cand_tag=tag,
                        trace_sink=cassette_trace,
                    )
                    if job.debug_level and cassette_trace:
                        rejection_log.extend(cassette_trace)
                    if result:
                        acc_tag, gdist = result
                        rejection_log.append(
                            f"CASSETTE_DETECTED {tag}: cassette_pair with {acc_tag} "
                            f"(cluster={cluster_key}, genomic_dist={gdist}bp, "
                            f"cand_region={region}, "
                            f"cand_covered_blosum={covered_pct:.1f}%) -> accepted"
                        )
                        _grp_cassette += 1
                        cand_info["_cassette_sibling_tmp"] = acc_tag
                        cand_info["_cassette_type"] = "MXE"
                        partner_orig = dedup_tag_to_orig.get(acc_tag)
                        if partner_orig is not None:
                            partner_orig["_cassette_sibling_tmp"] = tag
                            partner_orig["_cassette_type"] = "MXE"
                        else:
                            raise RuntimeError(
                                f"cassette partner {acc_tag} returned by _check_cassette "
                                f"for cand {tag} has no _orig_cand_info in "
                                f"accepted_meta; metadata propagation broken"
                            )
                    else:
                        rejection_log.append(
                            f"REJECTED {tag}: dedup_overlap ({overlap} cols) "
                            f"(data_cols={len(data_cols)}, aa_len={sum(1 for ch in seq if ch not in '-.')}, "
                            f"full_blosum={blosum_pct:.1f}%, covered_blosum={covered_pct:.1f}%, "
                            f"gap_residues={gap_residues}, cluster={cluster_key}, region={region})"
                        )
                        _grp_overlap_rej += 1
                        continue

                cand_info_copy = dict(cand_info)
                cand_info_copy["_dedup_tag"] = tag
                cand_info_copy["_covered_blosum"] = covered_pct
                cand_info_copy["_orig_cand_info"] = cand_info  # reference to original for cassette tagging
                cand_info_copy["_data_cols"] = frozenset(data_cols)
                # Also stamp _data_cols onto the original cand_info dict.
                # _build_survivor_tuple() reads full_tuple[7] (this same
                # dict) and does `dict(cand)`, so annotations we want to
                # propagate to the survivor tuple must live here, not on
                # cand_info_copy.  Without this, the per-isoform GAP
                # propagation gate (_gap_applies_to_isoform) sees an
                # empty _data_cols and short-circuits every GAP through
                # the `accepted(no_data_cols)` branch, bypassing the
                # _GAP_ISOFORM_UNFILLED_THRESHOLD check entirely.
                cand_info["_data_cols"] = frozenset(data_cols)
                claimed_cols.update(data_cols)
                accepted_meta.append((data_cols, gap_residues, cand_info_copy))
                dedup_tag_to_orig[tag] = cand_info
                _grp_accepted += 1
                accepted_candidates.append(
                    (header, seq, full_tuple, blosum_pct, gap_residues, win_start, win_end, covered_pct)
                )

            # Per-cluster summary: suppress trivial single-candidate
            # clusters with no rejections.
            if _grp_in > 1 or _grp_cassette > 0 or _grp_monotonic_rej > 0 or _grp_overlap_rej > 0:
                rejection_log.append(
                    f"GAP_GROUP_SUMMARY cluster={cluster_key} "
                    f"in={_grp_in} accepted={_grp_accepted} "
                    f"cassette={_grp_cassette} "
                    f"rej_monotonic={_grp_monotonic_rej} "
                    f"rej_overlap={_grp_overlap_rej}"
                )

        # Phase 3: build culled outputs and surviving_gaps from accepted candidates.
        for header, seq, full_tuple, blosum_pct, gap_residues, win_start, win_end, covered_pct in accepted_candidates:
            filtered_culled.append((header, seq))
            surviving_gaps.append(
                _build_survivor_tuple(header, seq, full_tuple, nt_cull_map, blosum_pct, gap_residues, win_start, win_end, covered_pct)
            )
        culled_records = filtered_culled

    # The final per-cluster split pass has been moved to do_folder so
    # it runs after tmp->final rename and cassette_groups assembly.
    # Here we just collect the per-header metadata it needs.
    cluster_by_header: Dict[str, str] = {}
    orig_aa_len_by_header: Dict[str, int] = {}
    for _gn, exon_hdr, rec_aa, _rec_nt, _region, _score, _ckey, _na, _nb in recovered:
        if _ckey:
            cluster_by_header[exon_hdr] = _ckey
            orig_aa_len_by_header[exon_hdr] = len(rec_aa)
    for ft in surviving_flanks:
        ck = ft[7].get("cluster_key", "")
        if ck:
            cluster_by_header[ft[0]] = ck
            orig_aa_len_by_header[ft[0]] = len(ft[7].get("aa_seq", ""))
    for gt in surviving_gaps:
        ck = gt[7].get("cluster_key", "")
        if ck:
            cluster_by_header[gt[0]] = ck
            orig_aa_len_by_header[gt[0]] = len(gt[7].get("aa_seq", ""))

    kicked_headers: Set[str] = set()
    kicked_nodes: Set[str] = set()

    culled_header_set = {h for h, _ in culled_records}
    for rec in recovered:
        if rec[1] not in culled_header_set:
            kicked_headers.add(rec[1])

    for header, _seq in existing:
        if not header.endswith(".") and header not in culled_header_set:
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            node_name = node_field
            if node_name:
                kicked_nodes.add(node_name)

    refs_out = [(h, s.upper()) for h, s in culled_records if h.endswith(".")]
    cands_out = [(h, s.upper()) for h, s in culled_records if not h.endswith(".")]
    cands_out.sort(key=lambda r: genomic_sort_key(r, gff_nodes))
    culled_records = refs_out + cands_out

    # Final split pass + FASTA/NT write are deferred to do_folder so
    # they run on the renamed, cassette-aware alignment.  Bundle every
    # per-gene input that do_folder's run_final_split needs.
    split_payload = SplitPayload(
        aa_records=culled_records,
        cull_nt_seqs=cull_nt_seqs,
        nt_cull_map=nt_cull_map,
        cluster_by_header=cluster_by_header,
        orig_aa_len_by_header=orig_aa_len_by_header,
        dst_aa=dst_aa,
        dst_nt=dst_nt,
        tmpdir=tmpdir,
        aa_file=aa_file,
        table=job.table,
        verbose=job.verbose,
        compress=job.compress,
        skip_exon_split=bool(getattr(job, "skip_exon_split", False)),
        gene_tag=job.aa_file.removesuffix(".gz"),
    )

    return (
        kicked_headers, kicked_nodes, surviving_flanks, surviving_gaps,
        rejection_log, (t_hmm, t_cull, 0.0), split_payload,
    )


def do_folder(folder: str, args, sub_dir: str) -> bool:
    tk = TimeKeeper(KeeperMode.DIRECT)

    is_genome = is_genome_by_flag(folder)
    if not is_genome:
        printv(f"Skipping {folder}: not a genome assembly.", args.verbose)
        return True

    printv(f"ExonFinder processing: {folder}", args.verbose)

    # Resolve input paths
    orthoset_root = Path(run_root(folder, args.orthoset))
    input_folder = Path(orthoset_root, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(orthoset_root, sub_dir)

    input_aa_path = str(input_folder / "aa")

    # Output directory
    output_folder = path.join(str(orthoset_root), "outlier", "exonfinder")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    # Find GFF path (needed for post-processing GFF merge)
    resolve_gff_path = None
    for search_dir in [input_folder, Path(orthoset_root, "outlier", "resolve")]:
        if search_dir.exists():
            matches = sorted(search_dir.glob("*_coords.gff"))
            if matches:
                resolve_gff_path = str(matches[0])
                break

    # Cluster CSV path (needed for post-processing CSV update)
    cluster_csv_path = str(input_folder / "resolve_clusters.csv")

    # Call Rust via pyo3 — reads RocksDB, GFF, clusters, FASTAs directly
    printv("Running exon_dp...", args.verbose)
    start = time()
    rust_output = exon_dp(str(orthoset_root), sub_dir, str(folder))
    print(f"Rust took {time()-start:.2f}s")

    gff_nodes: Dict[str, Tuple[str, int, int, str]] = {
        name: (e["scaffold"], e["start"], e["end"], e["strand"])
        for name, e in rust_output["gff_nodes"].items()
    }
    genes = rust_output["genes"]
    genome_count = rust_output["genome_count"]
    all_genes = [i for i in listdir(input_aa_path) if i.endswith(".fa") or ".fa." in i]

    all_log: List[str] = []
    all_gff_lines: List[str] = []
    all_recovered: List[Tuple] = []
    gene_to_recovered: Dict[str, List[Tuple]] = defaultdict(list)
    gene_to_gap: Dict[str, List[Tuple]] = defaultdict(list)
    # (final_tag, node_a, node_b, cluster_key, gap_data_cols)
    gap_insertions: Dict[str, List[Tuple[str, str, str, str, frozenset]]] = defaultdict(list)
    # MXE scan replacements: {gene_key: [(final_tag, slot_node, cluster_key)]}
    # Each entry means "create isoform rows where slot_node is replaced by final_tag"
    mxe_replacements: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)
    node_occupancy_by_gene: Dict[str, Dict[str, Set[int]]] = {}
    gap_total_hits = 0
    total_gaps = 0
    total_hits = 0

    for gi, result in enumerate(rust_output["results"]):
        gene_name = genes[gi] if gi < len(genes) else "?"
        gaps = result["gaps"]
        hits = result["hits"]
        all_log.extend(result["log"])
        all_gff_lines.extend(result["gff_lines"])
        total_gaps += gaps
        total_hits += hits

        # Process gap candidates from this gene's result
        gap_cands = result.get("gap_candidates", [])
        if not gap_cands:
            continue

        gene = gene_name.rstrip(".gz") if gene_name.endswith(".gz") else gene_name
        gene_aa_file = gene_name
        if gene_aa_file not in all_genes:
            gene_aa_file_gz = gene_name + ".gz" if not gene_name.endswith(".gz") else gene_name
            if gene_aa_file_gz in all_genes:
                gene_aa_file = gene_aa_file_gz
            else:
                continue

        src_aa = path.join(input_aa_path, gene_aa_file)
        try:
            gene_records = list(parse_fasta(src_aa))
        except (ValueError, OSError):
            continue

        template_header = None
        for h, _s in gene_records:
            if not h.endswith("."):
                template_header = h
                break
        if template_header is None:
            continue

        gene_base = gene.split(".")[0]

        for ci, cand in enumerate(gap_cands):
            # Deterministic ID from genomic coordinates
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            gap_tag = f"_TMPGAP_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            header_fields = template_header.split("|")
            if len(header_fields) > 5:
                header_fields[3] = gap_tag
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            gap_header = "|".join(header_fields)

            cand["_gene_key"] = gene_aa_file.removesuffix(".gz")
            cand["_is_gap"] = True

            gff_nodes[gap_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            # Tuple: (header, aa, nt, gap_start, gap_end, node_a_name, node_b_name, cand_dict)
            # Key by the actual filename (same as gene_to_flank uses gene from Rust)
            gene_to_gap[gene_aa_file].append((
                gap_header, cand["aa_seq"], cand["nt_seq"],
                cand["gap_start"], cand["gap_end"],
                cand["node_a_name"], cand["node_b_name"], cand,
            ))
            gap_total_hits += 1

    print(f"  Gap candidate insertion: {gap_total_hits} candidates across {len(gene_to_gap)} genes")

    # Process flank candidate results: pass ALL candidates through to
    # post_process_gene.  hmm_align + column_cull will handle alignment.
    # Candidates that don't place residues in their gap columns get booted.
    t_flank_start = time()
    tmpdir = get_temp_dir()
    flank_log: List[str] = rust_output.get("flank_log", [])
    flank_candidates_raw = rust_output.get("flank_candidates", [])
    gene_to_flank: Dict[str, List[Tuple]] = defaultdict(list)
    flank_insertions: Dict[str, List[Tuple[str, str, bool]]] = defaultdict(list)
    flank_total_hits = 0

    for fc in flank_candidates_raw:
        gene = fc["gene"]
        candidates = fc["candidates"]
        if not candidates:
            continue

        # Find a template header
        gene_aa_file = gene
        if gene_aa_file not in all_genes:
            gene_aa_file_gz = gene + ".gz"
            if gene_aa_file_gz in all_genes:
                gene_aa_file = gene_aa_file_gz
            else:
                continue

        src_aa = path.join(input_aa_path, gene_aa_file)
        try:
            gene_records = list(parse_fasta_str(src_aa))
        except (ValueError, OSError):
            continue

        # Get a template header for building new headers
        template_header = None
        for h, _s in gene_records:
            if not h.endswith("."):
                template_header = h
                break
        if template_header is None:
            continue

        gene_base = gene.split(".")[0]

        # Deduplicate candidates by genomic coordinates.
        # The same node can appear as last/first in multiple clusters,
        # producing identical ORF searches.
        seen_coords = set()
        deduped = []
        for cand in candidates:
            key = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])
            if key not in seen_coords:
                seen_coords.add(key)
                deduped.append(cand)
        candidates = deduped

        for ci, cand in enumerate(candidates):
            # Deterministic ID from genomic coordinates
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            flank_tag = f"_TMPFLANK_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            # Build header from template
            header_fields = template_header.split("|")
            if len(header_fields) > 5:
                header_fields[3] = flank_tag
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            flank_header = "|".join(header_fields)

            # Stash gene key for later GFF/CSV registration
            cand["_gene_key"] = gene

            # Pre-register in gff_nodes so genomic_sort_key works in post_process_gene.
            # GFF lines and CSV insertions are only created for survivors later.
            gff_nodes[flank_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            # Tuple: (header, aa, nt, gap_start, gap_end, is_leading, node_name, cand_dict)
            gene_to_flank[gene_aa_file].append((
                flank_header, cand["aa_seq"], cand["nt_seq"],
                cand["gap_start"], cand["gap_end"],
                cand["is_leading"], cand["node_name"], cand,
            ))
            flank_total_hits += 1

    # Register recovered DP nodes in gff_nodes for genomic sort
    for _gene, exon_header, _aa, _nt, region_str, _score, _ckey, _na, _nb in all_recovered:
        dp_name = exon_header.split("|")[3]
        try:
            colon = region_str.index(":")
            paren = region_str.index("(")
        except ValueError:
            print(f"[exonfinder] Malformed region_str '{region_str}' for {exon_header}, skipping GFF registration")
            continue
        scaffold = region_str[:colon]
        coords = region_str[colon + 1:paren]
        strand = region_str[paren + 1:paren + 2]
        r_start, r_end = coords.split("-")
        gff_nodes[dp_name] = (scaffold, int(r_start), int(r_end), strand)

    t_flank_insert = time()
    print(f"  Flank candidate insertion: {t_flank_insert - t_flank_start:.2f}s ({flank_total_hits} candidates across {len(gene_to_flank)} genes)")

    # Post-processing: hmm_align, column_cull, codon_map_nt
    kicked_headers: set = set()
    all_kicked_nodes: set = set()
    compress = args.compress
    input_nt_path = str(input_folder / "nt")
    table = args.table

    _debug_level = args.debug
    _log_dir = path.join(str(orthoset_root), "logs") if _debug_level else None

    jobs = []
    for aa_file in all_genes:
        gene_key = aa_file.removesuffix(".gz")
        recovered = gene_to_recovered.get(gene_key)
        flank = gene_to_flank.get(aa_file)
        gap = gene_to_gap.get(aa_file)
        jobs.append(GeneJob(
            aa_file=aa_file,
            input_aa_path=input_aa_path,
            input_nt_path=input_nt_path,
            out_aa_path=out_aa_path,
            out_nt_path=out_nt_path,
            recovered=recovered,
            flank_hits=flank,
            gap_hits=gap,
            compress=compress,
            table=table,
            verbose=args.verbose,
            debug_level=_debug_level,
            log_dir=_log_dir,
            skip_exon_split=getattr(args, "skip_exon_split", False),
            disable_column_cull=args.disable_column_cull,
        ))

    t_post_start = time()
    # Parse resolve_clusters.csv once so workers can validate MXE tandem-scan
    # candidates against their slot's sibling cassettes.
    clusters_by_gene = _parse_resolve_clusters(cluster_csv_path)
    if args.processes <= 1:
        init_pool_worker(gff_nodes, tmpdir, clusters_by_gene)
        results = [post_process_gene(job) for job in jobs]
    else:
        chunksize = max(1, len(jobs) // (args.processes * 4))
        with Pool(
            args.processes,
            initializer=init_pool_worker,
            initargs=(gff_nodes, tmpdir, clusters_by_gene),
        ) as pool:
            results = pool.map(post_process_gene, jobs, chunksize=chunksize)
    t_post_end = time()
    total_hmm = total_cull = total_nt = 0.0

    t_kick_start = time()
    flank_survived = 0
    gap_survived = 0
    flank_recovered_log: List[str] = []
    gap_recovered_log: List[str] = []
    # Track final name counters per gene and temp->final renames for FASTA fixup
    flank_name_counters: Dict[str, int] = defaultdict(int)
    gap_name_counters: Dict[str, int] = defaultdict(int)
    all_renames: Dict[str, Dict[str, str]] = defaultdict(dict)  # gene -> {old_tag: new_tag}
    all_rejections: List[str] = []
    all_split_calc_log: List[str] = []
    all_split_trim: Dict[str, Tuple[int, int]] = {}
    # Cassette groups: {(gene_key, cluster_key): [(final_tag, cassette_type)]}
    # Each group contains all cassette siblings that should become separate isoform rows.
    cassette_groups: Dict[Tuple, List[Tuple[str, str]]] = defaultdict(list)

    # Cassette survival tracking: for every surviving candidate that was
    # flagged as a cassette member during dedup, record its final tag and
    # the partner's tmp tag.  After all survivors are registered, we can
    # cross-check whether each claimed pair actually has both members
    # present in the final output (single-survivor "cassettes" indicate
    # the cassette decision was wrong).
    # Structure: list of (gene_key, final_tag, kind, cassette_type,
    #                     partner_tmp_tag, cluster, scaffold, strand,
    #                     hit_start, hit_end, covered_blosum)
    cassette_pairs_audit: List[Tuple] = []

    # CSV-emission consumption set; drives emission-orphan detection.
    cassette_emitted_keys: Set[Tuple[str, str]] = set()

    # Payload threading: process_gene defers the split pass + FASTA/NT
    # write to us.  Collect payloads keyed by gene so run_final_split
    # can be invoked per gene after the rename + cassette_groups are
    # assembled.
    payloads_by_gene: Dict[str, SplitPayload] = {}

    for gene_kicked, gene_nodes, surviving_flanks, surviving_gaps, gene_rejections, gene_timings, gene_split_payload in results:
        kicked_headers.update(gene_kicked)
        all_kicked_nodes.update(gene_nodes)
        all_rejections.extend(gene_rejections)
        total_hmm += gene_timings[0]
        total_cull += gene_timings[1]
        total_nt += gene_timings[2]

        if gene_split_payload is not None:
            # Keyed by gene_tag (aa_file without .gz) to match _gene_key
            # so all_renames / cassette_groups lookups line up.
            payloads_by_gene[gene_split_payload.gene_tag] = gene_split_payload

        # Register GFF nodes and lines only for FLANK candidates that survived.
        # Sort by stable genomic coordinates before naming so FLANK_*_idx is
        # deterministic across runs regardless of upstream processing order
        # (set/dict iteration, Pool worker scheduling, etc).  The final_tag
        # index is just an enumeration counter; without a stable sort the
        # same locus can receive a different FLANK_*_N label on each run.
        surviving_flanks_sorted = sorted(
            surviving_flanks,
            key=lambda ft: (
                ft[7].get("scaffold", ""),
                ft[7].get("strand", ""),
                ft[7].get("hit_start", 0),
                ft[7].get("hit_end", 0),
                ft[7].get("frame", 0),
            ),
        )
        for ft in surviving_flanks_sorted:
            flank_survived += 1
            flank_header = ft[0]
            flank_aa = ft[1]
            flank_nt = ft[2]
            win_start_col = ft[3]
            win_end_col = ft[4]
            is_leading = ft[5]
            node_name = ft[6]
            cand = ft[7]

            gene_key = cand.get("_gene_key", "")
            direction = "leading" if is_leading else "trailing"

            _flank_header_parts = flank_header.split("|")
            tmp_tag = _flank_header_parts[3] if len(_flank_header_parts) > 3 else ""
            parts = tmp_tag.split("_")
            gene_base = parts[2] if len(parts) > 2 else ""

            idx = flank_name_counters[gene_key]
            flank_name_counters[gene_key] = idx + 1
            final_tag = f"FLANK_{gene_base}_{idx}"

            all_renames[gene_key][tmp_tag] = final_tag

            header_fields = flank_header.split("|")
            if len(header_fields) > 3:
                header_fields[3] = final_tag
            final_header = "|".join(header_fields)

            gff_nodes[final_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            culled_aa_len = (cand["hit_end"] - cand["hit_start"]) // 3
            attrs = (
                f"ID={final_tag};Name={final_tag};Parent={gene_base};"
                f"Note=flank_recovered,frame={cand['frame']},aa_len={culled_aa_len}"
            )
            all_gff_lines.append(
                f"{cand['scaffold']}\tFlankScan\texon\t{cand['hit_start']}\t{cand['hit_end']}"
                f"\t.\t{cand['strand']}\t.\t{attrs}"
            )

            # Cassette-tagged flanks go into cassette_groups.
            cassette_type = cand.get("_cassette_type")
            if cassette_type:
                cluster = cand.get("cluster_key", "?")
                cassette_groups[(gene_key, cluster)].append(
                    (final_tag, cassette_type, node_name, None,
                     cand["strand"], cand["hit_start"], is_leading, None)
                )
                # Audit entry so we can later verify the claimed partner
                # also survived to this point.
                cassette_pairs_audit.append((
                    gene_key, final_tag, "FLANK", cassette_type,
                    cand.get("_cassette_sibling_tmp", ""),
                    cluster, cand["scaffold"], cand["strand"],
                    cand["hit_start"], cand["hit_end"],
                    cand.get("gap_residues", 0),
                    cand.get("blosum_score", 0.0),
                    cand.get("covered_blosum", 0.0),
                ))
            else:
                flank_insertions[gene_key].append((final_tag, node_name, is_leading))

            region = f"{cand['scaffold']}:{cand['hit_start']}-{cand['hit_end']}({cand['strand']})"
            cluster = cand.get("cluster_key", "?")
            bscore = cand.get("blosum_score", 0.0)
            cbscore = cand.get("covered_blosum", 0.0)
            gres = cand.get("gap_residues", 0)
            cassette_label = f" CASSETTE={cassette_type}" if cassette_type else ""
            flank_recovered_log.append(
                f"RECOVERED {final_tag} ({direction}) gene={gene_key} "
                f"cluster={cluster} win_cols={win_start_col}-{win_end_col} frame={cand['frame']}{cassette_label}\n"
                f"  region={region}\n"
                f"  adj_node={node_name}\n"
                f"  full_blosum={bscore:.1f}% covered_blosum={cbscore:.1f}% gap_residues={gres}\n"
                f"  aa={flank_aa}\n"
                f"  nt={flank_nt}"
            )

        # Register GAP candidates that survived.  Same deterministic-naming
        # rationale as the FLANK block above: sort by genomic coordinates
        # so GAP_*_idx is stable across runs.
        surviving_gaps_sorted = sorted(
            surviving_gaps,
            key=lambda gt: (
                gt[7].get("scaffold", ""),
                gt[7].get("strand", ""),
                gt[7].get("hit_start", 0),
                gt[7].get("hit_end", 0),
                gt[7].get("frame", 0),
            ),
        )
        for gt in surviving_gaps_sorted:
            gap_survived += 1
            gap_header = gt[0]
            gap_aa = gt[1]
            gap_nt = gt[2]
            win_start_col = gt[3]
            win_end_col = gt[4]
            node_a_name = gt[5]
            node_b_name = gt[6]
            cand = gt[7]

            gene_key = cand.get("_gene_key", "")

            _gap_header_parts = gap_header.split("|")
            tmp_tag = _gap_header_parts[3] if len(_gap_header_parts) > 3 else ""
            parts = tmp_tag.split("_")
            gene_base = parts[2] if len(parts) > 2 else ""

            idx = gap_name_counters[gene_key]
            gap_name_counters[gene_key] = idx + 1
            final_tag = f"GAP_{gene_base}_{idx}"

            all_renames[gene_key][tmp_tag] = final_tag

            gff_nodes[final_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            culled_aa_len = (cand["hit_end"] - cand["hit_start"]) // 3
            cluster = cand.get("cluster_key", "?")
            attrs = (
                f"ID={final_tag};Name={final_tag};Parent={gene_base};"
                f"Note=gap_recovered,frame={cand['frame']},aa_len={culled_aa_len},"
                f"between={node_a_name}+{node_b_name},cluster={cluster}"
            )
            all_gff_lines.append(
                f"{cand['scaffold']}\tExonFinder\texon\t{cand['hit_start']}\t{cand['hit_end']}"
                f"\t.\t{cand['strand']}\t.\t{attrs}"
            )

            # CSV insertion: gap exons go between node_a and node_b.
            # Cassette-tagged candidates go into cassette_groups for
            # separate isoform row handling instead of regular insertion.
            # MXE scan candidates go into mxe_replacements: they replace
            # the slot_node in existing isoform rows.
            mxe_slot = cand.get("mxe_slot_node", "")
            cassette_type = cand.get("_cassette_type")
            if mxe_slot:
                mxe_replacements[gene_key].append(
                    (final_tag, mxe_slot, cluster)
                )
            elif cassette_type:
                gap_data_cols = cand.get("_data_cols", frozenset())
                cassette_groups[(gene_key, cluster)].append(
                    (final_tag, cassette_type, node_a_name, node_b_name,
                     cand["strand"], cand["hit_start"], None, gap_data_cols)
                )
                cassette_pairs_audit.append((
                    gene_key, final_tag, "GAP", cassette_type,
                    cand.get("_cassette_sibling_tmp", ""),
                    cluster, cand["scaffold"], cand["strand"],
                    cand["hit_start"], cand["hit_end"],
                    cand.get("gap_residues", 0),
                    cand.get("blosum_score", 0.0),
                    cand.get("covered_blosum", 0.0),
                ))
            else:
                gap_data_cols = cand.get("_data_cols", frozenset())
                gap_insertions[gene_key].append(
                    (final_tag, node_a_name, node_b_name, cluster, gap_data_cols)
                )

            region = f"{cand['scaffold']}:{cand['hit_start']}-{cand['hit_end']}({cand['strand']})"
            bscore = cand.get("blosum_score", 0.0)
            cbscore = cand.get("covered_blosum", 0.0)
            gres = cand.get("gap_residues", 0)
            cassette_label = f" CASSETTE={cassette_type}" if cassette_type else ""
            gap_recovered_log.append(
                f"RECOVERED {final_tag} gene={gene_key} "
                f"cluster={cluster} win_cols={win_start_col}-{win_end_col} frame={cand['frame']}{cassette_label}\n"
                f"  region={region}\n"
                f"  between={node_a_name}+{node_b_name}\n"
                f"  full_blosum={bscore:.1f}% covered_blosum={cbscore:.1f}% gap_residues={gres}\n"
                f"  aa={gap_aa}\n"
                f"  nt={gap_nt}"
            )

    # Apply tmp->final rename in memory and run the final split pass
    # per gene.  Split runs now that cassette_groups is fully populated,
    # so it can exclude non-rep cassette members from pairwise compares
    # and propagate each rep's post-split window to its siblings.  FASTA
    # writes are deferred to here so the files on disk reflect the
    # post-split alignment.
    split_kicked_final_tags: Set[str] = set()
    t_nt_total = 0.0
    for gene_key, payload in payloads_by_gene.items():
        rename_map = all_renames.get(gene_key, {})

        def _rename_header(hdr: str) -> str:
            if not rename_map:
                return hdr
            parts = hdr.split("|")
            if len(parts) <= 3:
                return hdr
            new_tag = rename_map.get(parts[3])
            if new_tag is None:
                return hdr
            parts[3] = new_tag
            return "|".join(parts)

        # Cache renames once across the union of headers; the previous
        # code recomputed split+join per record per comprehension.
        if rename_map:
            _renamed: Dict[str, str] = {}
            for h, _ in payload.aa_records:
                if h not in _renamed:
                    _renamed[h] = _rename_header(h)
            for src in (
                payload.cluster_by_header,
                payload.orig_aa_len_by_header,
                payload.nt_cull_map,
                payload.cull_nt_seqs,
            ):
                for h in src:
                    if h not in _renamed:
                        _renamed[h] = _rename_header(h)
            _rh = _renamed.__getitem__
        else:
            def _rh(h):
                return h

        renamed_records: List[Tuple[str, str]] = [
            (_rh(h), s) for h, s in payload.aa_records
        ]
        renamed_cluster_by_header: Dict[str, str] = {
            _rh(h): ck for h, ck in payload.cluster_by_header.items()
        }
        renamed_orig_aa_len: Dict[str, int] = {
            _rh(h): n for h, n in payload.orig_aa_len_by_header.items()
        }
        renamed_nt_cull_map: Dict[str, Set[int]] = {
            _rh(h): v for h, v in payload.nt_cull_map.items()
        }
        renamed_cull_nt_seqs: Dict[str, str] = {
            _rh(h): v for h, v in payload.cull_nt_seqs.items()
        }

        (
            post_split_records,
            split_kicked_headers,
            gene_split_trim,
            gene_split_calc_log,
        ) = run_final_split(
            gene_tag=payload.gene_tag,
            records=renamed_records,
            cluster_by_header=renamed_cluster_by_header,
            orig_aa_len_by_header=renamed_orig_aa_len,
            nt_cull_map=renamed_nt_cull_map,
            gff_nodes=gff_nodes,
            skip_exon_split=payload.skip_exon_split,
        )

        if gene_split_calc_log:
            all_split_calc_log.extend(gene_split_calc_log)
            all_split_calc_log.append("")
        for node_name, (l, r) in gene_split_trim.items():
            prev_l, prev_r = all_split_trim.get(node_name, (0, 0))
            all_split_trim[node_name] = (prev_l + l, prev_r + r)

        # Kicked header -> final tag for downstream filter steps.
        for hdr in split_kicked_headers:
            tag = _tag_from_header(hdr)
            if tag:
                split_kicked_final_tags.add(tag)
        kicked_headers.update(split_kicked_headers)

        # Write final AA + NT fastas for this gene.
        refs_out = [(h, s.upper()) for h, s in post_split_records if h.endswith(".")]
        cands_out = [(h, s.upper()) for h, s in post_split_records if not h.endswith(".")]
        cands_out.sort(key=lambda r: genomic_sort_key(r, gff_nodes))
        final_records = refs_out + cands_out
        write_fasta(payload.dst_aa, final_records, payload.compress)

        t_nt = time()
        if renamed_cull_nt_seqs:
            nt_input = []
            for header, _ in final_records:
                if header.endswith(".") or header not in renamed_cull_nt_seqs:
                    continue
                nt_seq = renamed_cull_nt_seqs[header]
                drops = renamed_nt_cull_map.get(header)
                if drops:
                    codons = [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]
                    for idx in sorted(set(drops), reverse=True):
                        if 0 <= idx < len(codons):
                            codons.pop(idx)
                    nt_seq = "".join(codons)
                nt_input.append((header, nt_seq.upper()))
            if nt_input:
                safe_name = payload.aa_file.replace("/", "_").replace("\\", "_")
                tmp_nt = path.join(payload.tmpdir, f"exonfinder_nt_{safe_name}")
                write_fasta(tmp_nt, nt_input, False)
                codon_map_align_nt(
                    payload.dst_aa, tmp_nt, payload.dst_nt,
                    payload.table, payload.verbose, payload.compress,
                )
        t_nt_total += time() - t_nt

        # Post-split node_occupancy for iso propagation (only when this
        # gene had surviving GAPs -- matches the old gate).
        gene_has_gaps = any(
            not h.endswith(".") and _tag_from_header(h).startswith("GAP_")
            for h, _ in final_records
        )
        if gene_has_gaps:
            node_occ: Dict[str, Set[int]] = {}
            for h, s in final_records:
                if h.endswith("."):
                    continue
                hf = h.split("|")
                if len(hf) <= 3:
                    continue
                node_occ[hf[3]] = {i for i, ch in enumerate(s) if ch not in "-."}
            node_occupancy_by_gene[gene_key] = node_occ

    total_nt += t_nt_total

    # Filter kicked tags out of downstream insertion containers so they
    # don't try to reference nodes that no longer exist in the FASTA.
    if split_kicked_final_tags:
        for gk, items in list(flank_insertions.items()):
            flank_insertions[gk] = [
                it for it in items if it[0] not in split_kicked_final_tags
            ]
        for gk, items in list(gap_insertions.items()):
            gap_insertions[gk] = [
                it for it in items if it[0] not in split_kicked_final_tags
            ]
        for gk, items in list(mxe_replacements.items()):
            mxe_replacements[gk] = [
                it for it in items if it[0] not in split_kicked_final_tags
            ]
        for group_key, entries in list(cassette_groups.items()):
            cassette_groups[group_key] = [
                e for e in entries if e[0] not in split_kicked_final_tags
            ]

    # Filter kicked headers from GFF and recovered
    if kicked_headers:
        all_recovered = [r for r in all_recovered if r[1] not in kicked_headers]

        # Build set of kicked node names for GFF line filtering
        kicked_gff_nodes = set()
        for header in kicked_headers:
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            node_name = node_field
            if node_name:
                kicked_gff_nodes.add(node_name)

        filtered_gff = []
        for line in all_gff_lines:
            parts = line.split("\t")
            if len(parts) >= 9:
                skip = False
                for attr in parts[8].split(";"):
                    attr = attr.strip()
                    if attr.startswith("Name="):
                        node_name = attr[5:]
                        if node_name in kicked_gff_nodes:
                            skip = True
                            break
                if skip:
                    continue
            filtered_gff.append(line)
        all_gff_lines = filtered_gff

    # Rewrite GFF lines for DP_*/FLANK_*/GAP_* nodes whose aligned
    # residues got trimmed by the final split pass.  The split pass
    # runs after FLANK/GAP GFF lines are built (from the original
    # cand["hit_start"]/["hit_end"]), so all three prefixes need the
    # same post-hoc start/end shift here.
    if all_split_trim:
        rewritten: List[str] = []
        for line in all_gff_lines:
            if not line or line.startswith("#"):
                rewritten.append(line)
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                rewritten.append(line)
                continue
            name = None
            for attr in parts[8].split(";"):
                a = attr.strip()
                if a.startswith("Name="):
                    name = a[5:]
                    break
            if (
                not name
                or not name.startswith(("DP_", "FLANK_", "GAP_"))
                or name not in all_split_trim
            ):
                rewritten.append(line)
                continue
            left_aa, right_aa = all_split_trim[name]
            try:
                s = int(parts[3])
                e = int(parts[4])
            except ValueError:
                rewritten.append(line)
                continue
            strand = parts[6]
            if strand == "-":
                s += right_aa * 3
                e -= left_aa * 3
            else:
                s += left_aa * 3
                e -= right_aa * 3
            if s >= e:
                rewritten.append(line)
                continue
            parts[3] = str(s)
            parts[4] = str(e)
            # Refresh aa_len= note if present so downstream validation
            # doesn't trip on the stale codon count.
            attrs = parts[8].split(";")
            new_aa_len = (e - s) // 3
            for idx, a in enumerate(attrs):
                a_stripped = a.strip()
                if "aa_len=" in a_stripped:
                    prefix, _, rest = a_stripped.partition("aa_len=")
                    tail_split = rest.split(",", 1)
                    replacement = f"{prefix}aa_len={new_aa_len}"
                    if len(tail_split) > 1:
                        replacement += "," + tail_split[1]
                    attrs[idx] = replacement
            parts[8] = ";".join(attrs)
            rewritten.append("\t".join(parts))
        all_gff_lines = rewritten

    t_kick_end = time()
    print(f"  Post-processing: {t_post_end - t_post_start:.2f}s ({len(jobs)} genes)")
    print(f"    hmm_align:    {total_hmm:.2f}s")
    print(f"    column_cull:  {total_cull:.2f}s")
    print(f"    codon_map_nt: {total_nt:.2f}s")
    print(f"  Kick filtering: {t_kick_end - t_kick_start:.2f}s ({len(kicked_headers)} kicked headers, {len(all_kicked_nodes)} kicked nodes)")

    # Write logs
    log_dir = path.join(str(orthoset_root), "logs")
    makedirs(log_dir, exist_ok=True)

    # Cassette audit log is written below, after CSV emission.

    if _debug_level:
        with open(path.join(log_dir, "internal_search.log"), "w") as f:
            f.write("\n".join(all_log))
        if flank_log:
            with open(path.join(log_dir, "flanking_search.log"), "w") as f:
                f.write("\n".join(flank_log))

    if flank_recovered_log:
        with open(path.join(log_dir, "flanking_recovered.log"), "w") as f:
            f.write(f"# Flanking recovery: {flank_survived}/{flank_total_hits} candidates survived\n\n")
            f.write("\n\n".join(flank_recovered_log))
            f.write("\n")

    if gap_recovered_log:
        with open(path.join(log_dir, "internal_recovered.log"), "w") as f:
            f.write(f"# Internal recovery: {gap_survived}/{gap_total_hits} candidates survived\n\n")
            f.write("\n\n".join(gap_recovered_log))
            f.write("\n")

    with open(path.join(log_dir, "exonfinder_recovered.log"), "w") as f:
        f.write(f"# ExonFinder recovery summary\n")
        f.write(f"# Internal exons: {gap_survived}/{gap_total_hits} candidates survived\n")
        f.write(f"# Flanking exons: {flank_survived}/{flank_total_hits} candidates survived\n\n")
        if gap_recovered_log:
            f.write("=== INTERNAL EXONS ===\n\n")
            f.write("\n\n".join(gap_recovered_log))
            f.write("\n\n")
        if flank_recovered_log:
            f.write("=== FLANKING EXONS ===\n\n")
            f.write("\n\n".join(flank_recovered_log))
            f.write("\n")

    # Rewrite log entries to annotate tmp tags with their final tags.
    # Log lines inside post_process_gene were emitted before the final
    # FLANK_<gene>_<idx> / GAP_<gene>_<idx> names existed, so they
    # reference candidates only by _TMPFLANK_<coords> / _TMPGAP_<coords>.
    # Without rewriting, a user who sees FLANK_clan2_31 in the cassette
    # audit cannot grep the debug log for it -- the debug log uses only
    # the tmp tag.  Annotate rather than replace so both names remain
    # grep-visible in either direction.
    if all_renames and all_rejections:
        flat_rename: Dict[str, str] = {}
        for rmap in all_renames.values():
            flat_rename.update(rmap)
        if flat_rename:
            # Longest-first alternation so "_TMPFLANK_clan2_1_123_456_-_-2" is
            # matched before any prefix substring of another tmp tag.  Single
            # regex pass per line replaces a per-line scan over every key.
            ordered_tmps = sorted(flat_rename, key=len, reverse=True)
            tmp_pattern = re.compile("|".join(re.escape(k) for k in ordered_tmps))
            all_rejections = [
                tmp_pattern.sub(
                    lambda m: f"{flat_rename[m.group(0)]} (tmp={m.group(0)})",
                    line,
                )
                for line in all_rejections
            ]

    # Separate cassette entries from rejections.  New diagnostic line
    # types (FLANK_GROUP_SUMMARY, GAP_GROUP_SUMMARY, CASSETTE_GATE) are
    # aggregated alongside cassette entries since they're diagnostic, not
    # candidate rejections.  CASSETTE_GATE lines are debug-level only;
    # they already require --debug-level to emit.
    cassette_entries = [
        r for r in all_rejections
        if r.startswith("CASSETTE_DETECTED")
    ]
    group_summary_entries = [
        r for r in all_rejections
        if r.startswith(("FLANK_GROUP_SUMMARY", "GAP_GROUP_SUMMARY"))
    ]
    cassette_gate_entries = [
        r for r in all_rejections
        if r.startswith("CASSETTE_GATE")
    ]
    actual_rejections = [
        r for r in all_rejections
        if not r.startswith((
            "CASSETTE_DETECTED", "CASSETTE_GATE",
            "FLANK_GROUP_SUMMARY", "GAP_GROUP_SUMMARY",
            "DEBUG",
        ))
    ]

    if actual_rejections:
        with open(path.join(log_dir, "exonfinder_rejections.log"), "w") as f:
            f.write(f"# ExonFinder rejections: {len(actual_rejections)} candidates rejected\n\n")
            f.write("\n".join(actual_rejections))
            f.write("\n")

    if all_split_calc_log:
        with open(path.join(log_dir, "exon_split_calc.log"), "w") as f:
            f.write("\n".join(all_split_calc_log))
            f.write("\n")

    if _debug_level:
        debug_entries = [r for r in all_rejections if r.startswith("DEBUG")]
        if debug_entries:
            with open(path.join(log_dir, "exonfinder_debug.log"), "w") as f:
                f.write("\n".join(debug_entries))
                f.write("\n")

    # Cassette detection log
    if _debug_level >= 3 and (cassette_groups or cassette_entries or group_summary_entries or cassette_gate_entries):
        with open(path.join(log_dir, "exonfinder_cassettes.log"), "w") as f:
            f.write("# ExonFinder cassette/MXE detections\n\n")
            if group_summary_entries:
                f.write("=== GROUP SUMMARIES ===\n\n")
                f.write("\n".join(group_summary_entries))
                f.write("\n\n")
            if cassette_entries:
                f.write("=== CASSETTE DETECTIONS ===\n\n")
                f.write("\n".join(cassette_entries))
                f.write("\n\n")
            if cassette_gate_entries:
                # Debug-level gate-by-gate trace.  Only emitted under
                # --debug-level; high-volume but necessary when diagnosing
                # borderline cassette acceptances.
                f.write("=== CASSETTE GATE TRACE (debug) ===\n\n")
                f.write("\n".join(cassette_gate_entries))
                f.write("\n\n")
            if cassette_groups:
                f.write("=== CASSETTE GROUPS ===\n\n")
                for (gene_key, cluster_key), members in sorted(cassette_groups.items()):
                    f.write(f"gene={gene_key} cluster={cluster_key}\n")
                    for entry in members:
                        final_tag, ctype, after_node, before_node = entry[:4]
                        strand = entry[4] if len(entry) > 4 else "?"
                        hit_start = entry[5] if len(entry) > 5 else "?"
                        f.write(
                            f"  {final_tag} type={ctype} "
                            f"after={after_node} before={before_node} "
                            f"strand={strand} hit_start={hit_start}\n"
                        )
                    f.write("\n")

    # Partition each cassette group: promote the genomic-first member
    # into flank_insertions/gap_insertions; keep the rest as alternatives.
    cassette_rep_tags: Dict[Tuple[str, str], str] = {}
    for group_key, members in list(cassette_groups.items()):
        if len(members) < 2:
            continue
        is_minus = any(
            (entry[4] if len(entry) > 4 else "+") == "-"
            for entry in members
        )
        sorted_members = sorted(
            members,
            key=lambda e: e[5] if len(e) > 5 and e[5] is not None else 0,
            reverse=is_minus,
        )
        rep = sorted_members[0]
        rep_final_tag = rep[0]
        rep_after = rep[2]
        rep_before = rep[3]
        rep_is_leading = rep[6] if len(rep) > 6 else None
        rep_data_cols = rep[7] if len(rep) > 7 else None

        gene_key, cluster_key = group_key
        if rep_is_leading is not None:
            flank_insertions[gene_key].append(
                (rep_final_tag, rep_after, rep_is_leading)
            )
        else:
            gap_insertions[gene_key].append(
                (rep_final_tag, rep_after, rep_before, cluster_key,
                 rep_data_cols if rep_data_cols is not None else frozenset())
            )

        cassette_rep_tags[group_key] = rep_final_tag
        cassette_groups[group_key] = sorted_members[1:]

    # Rebuild cluster CSV
    t_csv_start = time()
    cluster_insertions: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)

    # Gap insertions keyed by (gene, cluster_key)
    for gene_key, gap_ins_list in gap_insertions.items():
        gene_stripped = gene_key.removesuffix(".gz")
        for final_tag, node_a, node_b, ck, _data_cols in gap_ins_list:
            cluster_insertions[(gene_stripped, ck)].append((final_tag, node_a, node_b))

    def _node_matches(token, target):
        """Check if a CSV node token matches a target node name."""
        return token == target

    def _is_recovered_node(token):
        """Check if a token is a recovered node (not an original cluster node)."""
        return token.startswith("DP_") or token.startswith("GAP_") or token.startswith("FLANK_")

    def _apply_insertions(node_tokens, insertions):
        """Insert recovered nodes into node_tokens in-place. Returns the mutated list."""
        for new_node, after_node, before_node in insertions:
            # Only insert if both flanking nodes are present in this
            # row.  For isoform rows with cassette exons, the gap
            # between two alternatives only exists in the row that
            # contains both flanking nodes.  Inserting into a row
            # that lacks one flank would assign the node to the
            # wrong isoform.
            if before_node:
                if not any(_node_matches(t, before_node)
                           for t in node_tokens
                           if not _is_recovered_node(t)):
                    continue
            inserted = False
            for ni, token in enumerate(node_tokens):
                if _node_matches(token, after_node):
                    node_tokens.insert(ni + 1, new_node)
                    inserted = True
                    break
            if not inserted:
                continue
        return node_tokens

    def _gap_applies_to_isoform(
        gap_data_cols: frozenset,
        base_flanks: Tuple[str, str],
        iso_tokens: List[str],
        node_occupancy: Dict[str, Set[int]],
        iso_native_recovered: Optional[List[str]] = None,
    ) -> Tuple[bool, Optional[str], str]:
        """Per-isoform GAP propagation decision. Returns (accepted, iso_after_node, reason).

        Gates: shared-flank topology + column-coverage content + alt-path block
        + native-recovery block. ``iso_native_recovered`` is the list of final
        recovered tokens (GAP_*/FLANK_*/DP_*) that exonfinder has already
        attached to this isoform via its own cluster annotation (e.g. for iso
        86_1, the GAPs whose own ``cluster=86_1``). Recoveries are not yet in
        ``iso_tokens`` at gate time -- ``iso_tokens`` comes from the upstream
        resolve_clusters.csv, which contains only raw cluster nodes.
        """
        node_a, node_b = base_flanks

        share_a = node_a and any(_node_matches(t, node_a) for t in iso_tokens)
        share_b = node_b and any(_node_matches(t, node_b) for t in iso_tokens)
        if not (share_a or share_b):
            return False, None, "no_shared_flank"

        if not gap_data_cols:
            return True, None, "accepted(no_data_cols)"

        # Determine the GAP's structural slot in MSA column space.
        # The slot is the interval between the base flanks' occupied
        # columns. Iso nodes whose columns fall entirely outside this
        # slot are not filling the GAP's position and must not count
        # toward iso_filled, otherwise alt-path sibling nodes that sit
        # elsewhere in the alignment cause spurious rejections, and
        # boundary column spill at exon edges can push a legitimate
        # propagation below the unfilled threshold.
        flank_a_cols = node_occupancy.get(node_a) if node_a else None
        flank_b_cols = node_occupancy.get(node_b) if node_b else None
        slot_lo = (max(flank_a_cols) + 1) if flank_a_cols else None
        slot_hi = (min(flank_b_cols) - 1) if flank_b_cols else None

        def _in_slot(cols: Set[int]) -> bool:
            if not cols:
                return False
            if slot_lo is not None and max(cols) < slot_lo:
                return False
            if slot_hi is not None and min(cols) > slot_hi:
                return False
            return True

        iso_filled: Set[int] = set()
        for tok in iso_tokens:
            if _is_recovered_node(tok):
                continue
            cols = node_occupancy.get(tok)
            if cols and _in_slot(cols):
                iso_filled |= cols

        unfilled = gap_data_cols - iso_filled
        unfilled_frac = len(unfilled) / len(gap_data_cols)
        # Apply when the iso shares either flank. The _in_slot filter
        # above keeps non-recovered tokens that sit outside the GAP's
        # base-defined column slot from polluting iso_filled, so a
        # one-flank-shared iso (AFE / alt-terminal / alt-path middle)
        # whose variant exon legitimately sits at the slot's column
        # range will be detected here. Native-recovery cases (iso has
        # its own GAP/FLANK in the slot) are handled by a separate
        # gate below since recovered tokens are excluded from
        # iso_filled.
        if (share_a or share_b) and unfilled_frac < _GAP_ISOFORM_UNFILLED_THRESHOLD:
            return False, None, (
                f"iso_already_fills_cols"
                f"(unfilled={unfilled_frac:.2f}<{_GAP_ISOFORM_UNFILLED_THRESHOLD})"
            )

        # _next_non_recovered_neighbor is retained for the anchor
        # fallback below; it walks iso_tokens to find a present-in-iso
        # anchor when no token sits strictly upstream of the GAP in
        # column space (the iso's own variant exon overlaps the GAP
        # slot, AFE / alt-terminal case).
        def _next_non_recovered_neighbor(
            tokens: List[str], flank: str, forward: bool,
        ) -> Optional[str]:
            """Return the first non-recovered token after (forward=True) or
            before (forward=False) the given flank in tokens order.
            Returns None if no such token exists.
            """
            idxs = [i for i, t in enumerate(tokens) if t == flank]
            if not idxs:
                return None
            idx = idxs[0]
            step = 1 if forward else -1
            j = idx + step
            while 0 <= j < len(tokens):
                if not _is_recovered_node(tokens[j]):
                    return tokens[j]
                j += step
            return None

        gap_first = min(gap_data_cols)
        gap_last = max(gap_data_cols)

        # Native-recovery gate: if the iso already has its own recovered
        # node (cluster-annotated to this iso, like cluster=86_1) whose
        # columns substantially cover this base GAP's columns, the iso's
        # own recovery already fills the slot and the base GAP must not
        # propagate. This catches the alt-path sibling case (e.g. P450
        # clan2 clus86_1 has its own GAP_70 covering the same column
        # slot as base clus86's GAP_67).
        #
        # Note: ``iso_tokens`` here is the upstream resolve_clusters.csv
        # row, which has no recovered tokens. The iso's recoveries live
        # in the caller's ``gaps_by_gene_basekey[gene][iso_key]`` and
        # are passed in as ``iso_native_recovered``.
        #
        # Mirrors the unfilled gate's threshold semantics: reject when
        # the recovered node fills more than (1 - threshold) of the GAP.
        if iso_native_recovered:
            for tok in iso_native_recovered:
                tok_cols = node_occupancy.get(tok)
                if not tok_cols:
                    continue
                cover = len(gap_data_cols & tok_cols)
                cover_frac = cover / len(gap_data_cols)
                if cover_frac > (1.0 - _GAP_ISOFORM_UNFILLED_THRESHOLD):
                    t_lo, t_hi = min(tok_cols), max(tok_cols)
                    return False, None, (
                        f"iso_native_recovery_fills(tok={tok},"
                        f"tok_cols={t_lo}-{t_hi},"
                        f"gap_cols={gap_first}-{gap_last},"
                        f"cover={cover}/{len(gap_data_cols)})"
                    )

        best_tok: Optional[str] = None
        best_last = -1
        for tok in iso_tokens:
            if _is_recovered_node(tok):
                continue
            cols = node_occupancy.get(tok)
            if not cols:
                continue
            last = max(cols)
            if last < gap_first and last > best_last:
                best_last = last
                best_tok = tok
        # Fallback: no iso token sits strictly upstream of the GAP in
        # column space (the iso's own variant exon overlaps the GAP
        # slot, AFE case). Anchor to the iso's token immediately
        # before node_b in iso order so _apply_insertions has a
        # present-in-iso anchor. Without this, anchor falls back to
        # base node_a, which the iso doesn't carry, and the insertion
        # silently no-ops.
        if best_tok is None and share_b and node_b:
            best_tok = _next_non_recovered_neighbor(
                iso_tokens, node_b, forward=False,
            )
        return True, best_tok, (
            f"accepted(unfilled={unfilled_frac:.2f}"
            f",shared_a={bool(share_a)},shared_b={bool(share_b)})"
        )

    # Isoform GAP propagation pre-pass: decide per isoform row which
    # base-cluster GAPs apply. Default _apply_insertions would silently
    # drop GAPs whose after_node isn't in the isoform's node list.
    iso_gap_insertions: Dict[Tuple[str, str], List[Tuple[str, str, Optional[str]]]] = defaultdict(list)
    iso_gap_log: List[str] = []

    gaps_by_gene_basekey: Dict[str, Dict[str, List[Tuple[str, str, str, frozenset]]]] = (
        defaultdict(lambda: defaultdict(list))
    )
    gene_key_unstripped: Dict[str, str] = {}
    for gene_key, gap_ins_list in gap_insertions.items():
        gene_stripped = gene_key.removesuffix(".gz")
        gene_key_unstripped[gene_stripped] = gene_key
        for final_tag, node_a, node_b, ck, data_cols in gap_ins_list:
            gaps_by_gene_basekey[gene_stripped][ck].append(
                (final_tag, node_a, node_b, data_cols)
            )

    if gaps_by_gene_basekey and path.exists(cluster_csv_path):
        with open(cluster_csv_path) as _fp:
            for _li, raw in enumerate(_fp):
                if _li == 0:
                    continue
                stripped_line = raw.rstrip("\n")
                if not stripped_line:
                    continue
                fields = stripped_line.split(",")
                if len(fields) < 7:
                    continue
                gene_file_csv = fields[0].removesuffix(".gz")
                c_key_csv = fields[1]
                if "_" not in c_key_csv:
                    continue
                base_key_csv = c_key_csv.rsplit("_", 1)[0]
                base_gaps = gaps_by_gene_basekey.get(gene_file_csv, {}).get(base_key_csv)
                if not base_gaps:
                    continue

                iso_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                if not iso_tokens:
                    continue

                # Iso's own cluster-annotated recoveries (e.g. for iso 86_1,
                # GAPs whose ``cluster=86_1``). These aren't in iso_tokens
                # (resolve_clusters.csv has no recovered nodes), but they're
                # what the iso's column footprint will look like after this
                # pass writes the final CSV.
                iso_native_gaps = gaps_by_gene_basekey.get(gene_file_csv, {}).get(c_key_csv, [])
                iso_native_recovered = [tag for tag, _na, _nb, _dc in iso_native_gaps]

                occ_key = gene_key_unstripped.get(gene_file_csv, gene_file_csv)
                node_occupancy = node_occupancy_by_gene.get(occ_key, {})

                for gap_tag, node_a, node_b, gap_data_cols in base_gaps:
                    accepted, iso_after, reason = _gap_applies_to_isoform(
                        gap_data_cols, (node_a, node_b), iso_tokens, node_occupancy,
                        iso_native_recovered=iso_native_recovered,
                    )
                    iso_gap_log.append(
                        f"gene={gene_file_csv} iso={c_key_csv} gap={gap_tag} "
                        f"base_flanks=({node_a},{node_b}) -> "
                        f"{'ACCEPT' if accepted else 'REJECT'} {reason}"
                        + (f" iso_after={iso_after}" if iso_after else "")
                    )
                    if accepted:
                        # Anchor to iso's own upstream exon if found, else
                        # fall back to base's after_node. before_node=None
                        # so _apply_insertions doesn't require it present.
                        anchor = iso_after if iso_after else node_a
                        iso_gap_insertions[(gene_file_csv, c_key_csv)].append(
                            (gap_tag, anchor, None)
                        )

    if iso_gap_log:
        with open(path.join(log_dir, "exonfinder_iso_gap_propagation.log"), "w") as f:
            f.write("# Per-isoform GAP propagation decisions\n")
            f.write(f"# Threshold: GAP columns must be >={_GAP_ISOFORM_UNFILLED_THRESHOLD:.0%} unfilled in isoform\n\n")
            f.write("\n".join(iso_gap_log))
            f.write("\n")

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    if path.exists(cluster_csv_path):
        with open(cluster_csv_path) as fp:
            csv_lines = fp.readlines()

        # Per-gene metrics context cache, populated lazily from the
        # post-recovery AA MSA on disk.  Each entry is
        #   gene_file -> (node_data, ref_coords, median_ref_len)
        # where ``node_data`` maps token to ``(data_cols, seq)``.
        # ``gene_file`` is the CSV's ``fields[0]`` (no ``.gz`` suffix; see
        # ``_get_metrics_ctx`` for the on-disk fallback).
        metrics_ctx_cache: Dict[
            str, Tuple[Dict[str, Tuple[set, str]], set, float]
        ] = {}

        def _get_metrics_ctx(
            gene_file_token: str,
        ) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
            if gene_file_token in metrics_ctx_cache:
                return metrics_ctx_cache[gene_file_token]
            # CSV ``fields[0]`` carries no ``.gz`` suffix (genome_resolve
            # strips it before passing to cluster_gene), but the on-disk
            # AA file keeps ``.gz`` when compress is enabled.  Try both.
            aa_path = path.join(out_aa_path, gene_file_token)
            if not path.exists(aa_path):
                gz_path = aa_path + ".gz"
                if path.exists(gz_path):
                    aa_path = gz_path
            ctx = _build_gene_metrics_ctx(aa_path)
            metrics_ctx_cache[gene_file_token] = ctx
            return ctx

        def _emit_row(out_fields: List[str], fp_) -> None:
            """Recompute coverage and ambiguity metrics, then write.

            Reads the member token list from ``out_fields[6]`` (the canonical
            "; "-joined ``nodes_in_cluster`` string) and rewrites
            ``out_fields[3]`` (cluster_coverage), ``out_fields[4]``
            (ambiguous_positions), and ``out_fields[5]`` (ambiguous_fraction).
            """
            nd, rc, mrl = _get_metrics_ctx(out_fields[0])
            row_tokens = [t.strip() for t in out_fields[6].split("; ") if t.strip()]
            cov, ambig, ambig_frac = _recompute_cluster_metrics(
                row_tokens, nd, rc, mrl,
            )
            out_fields[3] = f"{cov}"
            out_fields[4] = f"{ambig}"
            out_fields[5] = f"{ambig_frac}"
            fp_.write(",".join(out_fields) + "\n")

        # Pre-scan: find the highest isoform suffix per (gene, base_key)
        # so MXE replacement rows get unique keys.
        mxe_iso_counters: Dict[Tuple[str, str], int] = {}
        for line in csv_lines[1:]:
            stripped = line.rstrip("\n")
            if not stripped:
                continue
            f = stripped.split(",")
            if len(f) < 2:
                continue
            gf = f[0].removesuffix(".gz")
            ck = f[1]
            bk = ck.rsplit("_", 1)[0] if "_" in ck else ck
            try:
                suffix = int(ck.rsplit("_", 1)[1]) + 1 if "_" in ck else 1
            except ValueError:
                suffix = 1
            key = (gf, bk)
            if key not in mxe_iso_counters or suffix > mxe_iso_counters[key]:
                mxe_iso_counters[key] = suffix

        with open(csv_out, "w") as fp:
            if csv_lines:
                fp.write(csv_lines[0])

            for line in csv_lines[1:]:
                stripped = line.rstrip("\n")
                if not stripped:
                    continue
                fields = stripped.split(",")
                if len(fields) < 7:
                    fp.write(line)
                    continue

                gene_file = fields[0].removesuffix(".gz")
                c_key = fields[1]

                if "_" in c_key:
                    # Use pre-pass's per-isoform GAP acceptance instead of
                    # blindly inheriting all base-cluster insertions.
                    iso_specific_ins = cluster_insertions.get((gene_file, c_key), [])
                    iso_propagated_ins = iso_gap_insertions.get((gene_file, c_key), [])
                    combined = iso_propagated_ins + iso_specific_ins
                    insertions = combined if combined else None
                else:
                    insertions = cluster_insertions.get((gene_file, c_key))

                m_ins = flank_insertions.get(gene_file, [])

                # A cluster whose only recoveries are cassette members (e.g.
                # all-MXE clusters with no regular gap or flank insertions)
                # has empty insertions/m_ins here, but still needs the
                # cassette-emission block below to run. Gate the early-skip
                # on cassette presence so those rows aren't dropped.
                has_cassette = (gene_file, c_key) in cassette_groups

                if not insertions and not m_ins and not has_cassette:
                    # Still need to filter culled nodes for realigned genes
                    gene_file_gz = gene_file + ".gz"
                    has_work = (
                        gene_file in gene_to_recovered
                        or gene_file in gene_to_flank
                        or gene_file in gene_to_gap
                        or gene_file_gz in gene_to_gap
                    )
                    if all_kicked_nodes and has_work:
                        node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                        node_tokens = [t for t in node_tokens if t not in all_kicked_nodes]
                        if not node_tokens:
                            continue
                        fields[6] = "; ".join(node_tokens)
                        fields[2] = str(len(node_tokens))
                        _emit_row(fields, fp)
                    else:
                        fp.write(line)
                    continue

                node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                if insertions:
                    node_tokens = _apply_insertions(node_tokens, insertions)

                # Apply flank insertions: leading → before adjacent node, trailing → after
                for flank_node, adj_node, is_leading in m_ins:
                    for ni, token in enumerate(node_tokens):
                        if _node_matches(token, adj_node):
                            if is_leading:
                                node_tokens.insert(ni, flank_node)
                            else:
                                node_tokens.insert(ni + 1, flank_node)
                            break

                if all_kicked_nodes:
                    node_tokens = [t for t in node_tokens if t not in all_kicked_nodes]
                if not node_tokens:
                    continue

                # Resolve row (rep is already in node_tokens via m_ins).
                fields[6] = "; ".join(node_tokens)
                fields[2] = str(len(node_tokens))
                _emit_row(fields, fp)

                # Emit one alt iso row per cassette sibling. Lookup uses
                # full c_key; alt rows are named base_c_key + "_<idx>".
                base_c_key = c_key.rsplit("_", 1)[0] if "_" in c_key else c_key
                group_key = (gene_file, c_key)
                cg = cassette_groups.get(group_key)
                rep_tag = cassette_rep_tags.get(group_key)

                if cg and rep_tag is not None and rep_tag in node_tokens:
                    counter_key = (gene_file, base_c_key)
                    cassette_type = cg[0][1]
                    for entry in cg:
                        alt_tag = entry[0]
                        alt_tokens = [alt_tag if t == rep_tag else t
                                      for t in node_tokens]
                        idx = mxe_iso_counters.get(counter_key, 1)
                        mxe_iso_counters[counter_key] = idx + 1
                        out_fields = list(fields)
                        out_fields[1] = f"{base_c_key}_{idx}"
                        out_fields[6] = "; ".join(alt_tokens)
                        out_fields[2] = str(len(alt_tokens))
                        while len(out_fields) < 9:
                            out_fields.append("")
                        out_fields[8] = cassette_type
                        _emit_row(out_fields, fp)
                    cassette_emitted_keys.add(group_key)

                # MXE scan replacement rows: each GAP gets exactly one
                # isoform row where it replaces the base cluster's
                # slot_node.  Only process from the base row (no "_"
                # in c_key) to avoid duplicating across isoform rows.
                if "_" not in c_key:
                    gene_mxe = mxe_replacements.get(gene_file, [])
                    if gene_mxe:
                        counter_key = (gene_file, base_c_key)
                        for repl_tag, slot_node, _repl_cluster in gene_mxe:
                            if slot_node not in node_tokens:
                                continue
                            repl_tokens = [repl_tag if t == slot_node else t
                                           for t in node_tokens]
                            idx = mxe_iso_counters.get(counter_key, 1)
                            mxe_iso_counters[counter_key] = idx + 1
                            out_fields = list(fields)
                            out_fields[1] = f"{base_c_key}_{idx}"
                            out_fields[6] = "; ".join(repl_tokens)
                            out_fields[2] = str(len(repl_tokens))
                            while len(out_fields) < 9:
                                out_fields.append("")
                            out_fields[8] = "MXE"
                            _emit_row(out_fields, fp)

    t_csv_end = time()
    print(f"  CSV update: {t_csv_end - t_csv_start:.2f}s")

    # Cassette groups that survived but had no CSV alts emitted.
    emission_orphan_entries: List[Tuple[str, str, Optional[str], List[str]]] = []
    for group_key, members in cassette_groups.items():
        if not members:
            continue
        if group_key in cassette_emitted_keys:
            continue
        rep = cassette_rep_tags.get(group_key)
        emission_orphan_entries.append(
            (group_key[0], group_key[1], rep, [e[0] for e in members])
        )

    # === Cassette survival audit ===
    # For each surviving candidate that was flagged as a cassette member
    # during dedup, verify its claimed partner also survived (i.e. the
    # partner's tmp tag ended up in all_renames).  A claimed cassette
    # pair where only one member survives is a signal the cassette
    # branding is spurious -- it was really a dedup conflict dressed up
    # as biology.  The final tag stays the same (we don't change
    # behavior here), but the audit log makes the problem visible.
    # Emission orphans are appended in their own section.
    if (cassette_pairs_audit or emission_orphan_entries) and _debug_level >= 2:
        # Flip all_renames so we can look up final tag by tmp tag.
        tmp_to_final: Dict[str, Dict[str, str]] = {
            gk: {tmp: final for tmp, final in rmap.items()}
            for gk, rmap in all_renames.items()
        }
        # Index audit entries by (gene_key, final_tag) so that a PAIRED
        # entry can cite the partner's own length/scores rather than
        # forcing the reader to find the partner's separate audit line.
        audit_by_final: Dict[Tuple[str, str], Tuple] = {
            (e[0], e[1]): e for e in cassette_pairs_audit
        }
        audit_lines: List[str] = []
        orphan_count = 0
        paired_count = 0
        for entry in cassette_pairs_audit:
            (gene_key, final_tag, kind, cassette_type, partner_tmp,
             cluster, scaffold, strand, hit_start, hit_end,
             gap_residues, full_blosum, covered_blosum) = entry
            if not partner_tmp:
                audit_lines.append(
                    f"CASSETTE_AUDIT_ORPHAN {final_tag} ({kind}, type={cassette_type}): "
                    f"no partner tmp tag recorded; dedup metadata missing. "
                    f"gene={gene_key} cluster={cluster} "
                    f"region={scaffold}:{hit_start}-{hit_end}({strand}) "
                    f"len={gap_residues} full_blosum={full_blosum:.1f}% "
                    f"covered_blosum={covered_blosum:.1f}%"
                )
                orphan_count += 1
                continue
            partner_final = tmp_to_final.get(gene_key, {}).get(partner_tmp)
            if partner_final is None:
                audit_lines.append(
                    f"CASSETTE_AUDIT_ORPHAN {final_tag} ({kind}, type={cassette_type}): "
                    f"partner tmp={partner_tmp} did NOT survive to final output; "
                    f"cassette branding likely spurious (failed dedup re-branded as cassette). "
                    f"gene={gene_key} cluster={cluster} "
                    f"region={scaffold}:{hit_start}-{hit_end}({strand}) "
                    f"len={gap_residues} full_blosum={full_blosum:.1f}% "
                    f"covered_blosum={covered_blosum:.1f}%"
                )
                orphan_count += 1
            else:
                # Pull the partner's audit entry so we can report both
                # sides' metrics on the PAIRED line.  The partner is
                # guaranteed present in audit_by_final because it
                # survived (final tag exists) AND was cassette-flagged
                # (else it wouldn't have been appended to
                # cassette_pairs_audit either).
                partner_entry = audit_by_final.get((gene_key, partner_final))
                if partner_entry is None:
                    # Partner has a final tag but was never cassette-
                    # flagged on its own iteration, meaning the
                    # bidirectional propagation in the _check_cassette
                    # caller didn't fire.  That's a real bug.
                    raise RuntimeError(
                        f"cassette partner {partner_final} of {final_tag} "
                        f"survived but has no audit entry; bidirectional "
                        f"cassette metadata propagation broken"
                    )
                (_, _, _, _, _, _, p_scaf, p_strand, p_hit_start,
                 p_hit_end, p_len, p_full, p_covered) = partner_entry
                audit_lines.append(
                    f"CASSETTE_AUDIT_PAIRED {final_tag} <-> {partner_final} "
                    f"({kind}, type={cassette_type}, cluster={cluster}): both survived. "
                    f"{final_tag}: region={scaffold}:{hit_start}-{hit_end}({strand}) "
                    f"len={gap_residues} full_blosum={full_blosum:.1f}% "
                    f"covered_blosum={covered_blosum:.1f}% | "
                    f"{partner_final}: region={p_scaf}:{p_hit_start}-{p_hit_end}({p_strand}) "
                    f"len={p_len} full_blosum={p_full:.1f}% "
                    f"covered_blosum={p_covered:.1f}%"
                )
                paired_count += 1

        with open(path.join(log_dir, "exonfinder_cassette_audit.log"), "w") as f:
            f.write("# Cassette survival audit\n")
            f.write(
                f"# {paired_count} cassette-flagged members had a surviving partner "
                f"(genuine pairs)\n"
            )
            f.write(
                f"# {orphan_count} cassette-flagged members had NO surviving partner "
                f"(spurious cassette branding)\n"
            )
            f.write(
                f"# {len(emission_orphan_entries)} cassette groups had no CSV "
                f"alternatives emitted (emission orphans)\n"
            )
            f.write(
                "# A CASSETTE_AUDIT_ORPHAN entry means _check_cassette accepted the pair but "
                "the partner\n"
                "# was dropped by a later filter, so the cassette decision was "
                "effectively\n"
                "# a dedup rejection that got re-labeled.  These entries\n"
                "# indicate the cassette gates (size ratio, col overlap, "
                "genomic distance)\n"
                "# are too permissive for the real geometry of the siblings "
                "being compared.\n"
                "# CASSETTE_EMISSION_ORPHAN: cassette group survived but its "
                "alts were never emitted to CSV.\n\n"
            )
            if audit_lines:
                f.write("\n".join(audit_lines))
                f.write("\n")
            if emission_orphan_entries:
                f.write("\n")
                for gene, cluster, rep, alts in emission_orphan_entries:
                    f.write(
                        f"CASSETTE_EMISSION_ORPHAN gene={gene} cluster={cluster} "
                        f"rep={rep} orphaned_alternatives=[{','.join(alts)}]\n"
                    )

    # Write output GFF
    t_gff_start = time()
    if resolve_gff_path and path.exists(resolve_gff_path):
        with open(resolve_gff_path) as fp:
            raw_lines = [line.rstrip("\n") for line in fp]

        version_line = ""
        seq_region_lines: Dict[str, str] = {}
        data_lines = []
        for line in raw_lines:
            if line.startswith("##gff-version"):
                version_line = line
            elif line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 2:
                    seq_region_lines[parts[1]] = line
            elif line and not line.startswith("#"):
                data_lines.append(line)

        data_lines.extend(all_gff_lines)

        # Remove GFF entries for sequences culled by column_cull
        if all_kicked_nodes:
            filtered_data = []
            for line in data_lines:
                parts = line.split("\t")
                if len(parts) >= 9:
                    attrs = parts[8]
                    skip = False
                    for attr in attrs.split(";"):
                        attr = attr.strip()
                        if attr.startswith("Name="):
                            node_name = attr[5:]
                            if node_name in all_kicked_nodes:
                                skip = True
                                break
                    if skip:
                        continue
                filtered_data.append(line)
            data_lines = filtered_data

        def _gff_sort_key(line):
            parts = line.split("\t")
            scaffold = parts[0]
            try:
                start = int(parts[3])
            except (ValueError, IndexError):
                start = 0
            try:
                end = int(parts[4])
            except (ValueError, IndexError):
                end = 0
            return (scaffold, start, end)

        data_lines.sort(key=_gff_sort_key)

        gff_lines_out = [version_line] if version_line else []
        current_scaffold = None
        for line in data_lines:
            scaffold = line.split("\t", 1)[0]
            if scaffold != current_scaffold:
                current_scaffold = scaffold
                region_line = seq_region_lines.get(scaffold)
                if region_line:
                    gff_lines_out.append(region_line)
            gff_lines_out.append(line)

        orthoset = args.orthoset
        if orthoset:
            out_gff_name = f"{orthoset}_exonfinder_coords.gff"
        else:
            out_gff_name = path.basename(resolve_gff_path).replace("_resolve_", "_exonfinder_")
        out_gff_path = path.join(output_folder, out_gff_name)
        with open(out_gff_path, "w") as fp:
            fp.write("\n".join(gff_lines_out) + "\n")

    t_gff_end = time()
    print(f"  GFF update: {t_gff_end - t_gff_start:.2f}s")

    # --- Pseudogene detection ---
    t_pseudo_start = time()
    out_gff_for_pseudo = None
    if resolve_gff_path and path.exists(resolve_gff_path):
        out_gff_for_pseudo = out_gff_path
    if out_gff_for_pseudo and path.exists(csv_out):
        pseudogene_detect.run(
            gff_path=out_gff_for_pseudo,
            csv_path=csv_out,
            aa_dir=out_aa_path,
            output_path=path.join(output_folder, "pseudogene_results.csv"),
            verbose=args.verbose,
        )

    t_pseudo_end = time()
    print(f"  Pseudogene detection: {t_pseudo_end - t_pseudo_start:.2f}s")

    # Clean up temp directory
    if path.exists(tmpdir):
        rmtree(tmpdir, ignore_errors=True)

    printv(
        f"ExonFinder: {total_gaps} gaps examined, "
        f"{gap_survived}/{gap_total_hits} internal candidates recovered, "
        f"{flank_survived}/{flank_total_hits} flanking candidates recovered, "
        f"{genome_count} scaffolds cached. Took {tk.differential():.2f}s",
        args.verbose,
    )

    return True


def main(args, sub_dir: str) -> bool:
    """Run the exonfinder entry point."""
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    if isinstance(args.INPUT, str):
        return do_folder(args.INPUT, args, sub_dir)
    return False