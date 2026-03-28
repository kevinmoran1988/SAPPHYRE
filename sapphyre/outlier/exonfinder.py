"""Exon recovery via PSSM-to-genome DP alignment.

Replaces motif.py for multi/exonfinder gene-finding modes.  Uses parent
genomic sequences stored in the NT RocksDB (getparent:{scaffold}) to search
for missing exons between resolved nodes using a protein-profile DP that
handles introns and splice sites natively.
"""
from __future__ import annotations

import os
import re
from collections import defaultdict
from math import ceil
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy2, rmtree
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from sapphyre_tools import bio_revcomp, find_index_pair
from wrap_rocks import RocksDB

from ..utils.common import is_genome_by_flag
from ..utils.core import printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.timekeeper import KeeperMode, TimeKeeper


# ============================================================================
# Constants
# ============================================================================

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_BLOSUM62_AAS = "ARNDCQEGHILKMFPSTWYV"

_BLOSUM62_HALF = [
    [ 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0],
    [-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3],
    [-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3],
    [ 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2],
    [-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2],
    [ 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3],
    [-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1],
    [-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2],
    [ 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2],
    [ 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1],
    [ 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4],
]

BLOSUM62: Dict[Tuple[str, str], int] = {}
for _i, _a1 in enumerate(_BLOSUM62_AAS):
    for _j, _a2 in enumerate(_BLOSUM62_AAS):
        BLOSUM62[(_a1, _a2)] = _BLOSUM62_HALF[_i][_j]
BLOSUM62_DEFAULT = -4

DONOR_SCORES = {"GT": 2.0, "GC": 1.0, "AT": 0.5}
ACCEPTOR_SCORES = {"AG": 2.0, "AC": 0.5}

INTRON_OPEN_PENALTY = -12.0
MIN_INTRON_NT       = 30
MAX_INTRON_NT       = 200_000
MIN_EXON_AA         = 10
SCORE_FLOOR_FRAC    = 0.35
SEED_THRESHOLD      = 50_000

MINIMUM_GAP_BP      = 15
MAX_INTERNAL_GAP_BP = 15_000
REF_COVERAGE_THRESH = 0.7
REF_GAP_THRESH      = 0.7
MIN_CONSEC_CHAR     = 5

_TR_START  = 0
_TR_EXTEND = 1
_TR_INTRON = 2
_NEG_INF = float("-inf")


# ============================================================================
# Data structures
# ============================================================================

class ExonHit(NamedTuple):
    pssm_start: int
    pssm_end: int
    genome_start: int
    genome_end: int
    frame: int
    score: float
    aa_seq: str


# ============================================================================
# Helper functions
# ============================================================================

def translate_codon(nt3: str) -> str:
    return CODON_TABLE.get(nt3.upper(), "X")


def translate_seq(nt_seq: str) -> str:
    aas = []
    for i in range(0, len(nt_seq) - 2, 3):
        aas.append(CODON_TABLE.get(nt_seq[i:i+3].upper(), "X"))
    return "".join(aas)


def _score_donor(genome: str, pos: int) -> float:
    if pos + 1 >= len(genome):
        return _NEG_INF
    return DONOR_SCORES.get(genome[pos:pos + 2], _NEG_INF)


def _score_acceptor(genome: str, pos: int) -> float:
    if pos + 1 >= len(genome):
        return _NEG_INF
    return ACCEPTOR_SCORES.get(genome[pos:pos + 2], _NEG_INF)


# ============================================================================
# PSSM building
# ============================================================================

def build_blosum_pssm(
    consensus: Dict[int, List[str]],
    ref_cols: List[int],
) -> Tuple[List[Dict[str, float]], List[float]]:
    pssm_scores: List[Dict[str, float]] = []
    col_maxes: List[float] = []

    for col in ref_cols:
        ref_aas = consensus.get(col, [])
        if not ref_aas:
            pssm_scores.append({})
            col_maxes.append(0.0)
            continue

        n = len(ref_aas)
        col_dict: Dict[str, float] = {}
        for q in _BLOSUM62_AAS:
            total = 0.0
            for r in ref_aas:
                total += BLOSUM62.get((q, r), BLOSUM62_DEFAULT)
            col_dict[q] = total / n

        pssm_scores.append(col_dict)
        col_maxes.append(max(col_dict.values()) if col_dict else 0.0)

    return pssm_scores, col_maxes


# ============================================================================
# Core DP
# ============================================================================

def _dp_align(
    genome: str,
    pssm_scores: List[Dict[str, float]],
    col_maxes: List[float],
    intron_open: float = INTRON_OPEN_PENALTY,
    min_intron: int = MIN_INTRON_NT,
    max_intron: int = MAX_INTRON_NT,
) -> Tuple[float, int, int, List[dict], List[dict]]:
    G = len(genome)
    N = len(pssm_scores)

    if G < 6 or N < 1:
        return _NEG_INF, -1, -1, [], []

    codon_aa = [""] * G
    for j in range(G - 2):
        codon_aa[j] = CODON_TABLE.get(genome[j:j + 3], "X")

    donor_at: Dict[int, float] = {}
    acceptor_at: Dict[int, float] = {}
    for j in range(G - 1):
        di = genome[j:j + 2]
        if di in DONOR_SCORES:
            donor_at[j] = DONOR_SCORES[di]
        if di in ACCEPTOR_SCORES:
            acceptor_at[j] = ACCEPTOR_SCORES[di]

    all_scores: List[Dict[int, float]] = [{} for _ in range(N)]
    all_tb: List[Dict[int, Tuple[int, int]]] = [{} for _ in range(N)]

    for j in range(G - 2):
        aa = codon_aa[j]
        if not aa or aa == "X":
            continue
        ms = pssm_scores[0].get(aa, _NEG_INF)
        if ms is _NEG_INF:
            continue
        if ms > 0:
            all_scores[0][j] = ms
            all_tb[0][j] = (-1, _TR_START)

    best_score = _NEG_INF
    best_i = -1
    best_j = -1

    for j, sc in all_scores[0].items():
        if sc > best_score:
            best_score = sc
            best_i = 0
            best_j = j

    for i in range(1, N):
        prev_scores = all_scores[i - 1]
        if not prev_scores:
            for j in range(G - 2):
                aa = codon_aa[j]
                if not aa or aa == "X":
                    continue
                ms = pssm_scores[i].get(aa, _NEG_INF)
                if ms is not _NEG_INF and ms > 0:
                    all_scores[i][j] = ms
                    all_tb[i][j] = (-1, _TR_START)
                    if ms > best_score:
                        best_score = ms
                        best_i = i
                        best_j = j
            continue

        entry_points: List[Tuple[int, float]] = []
        for jp, prev_sc in prev_scores.items():
            donor_pos = jp + 3
            if donor_pos in donor_at:
                es = prev_sc + intron_open + donor_at[donor_pos]
                entry_points.append((jp, es))
        entry_points.sort(key=lambda x: x[0])

        ep_idx = 0
        running_best_sc = _NEG_INF
        running_best_j = -1

        col_scores = all_scores[i]
        col_tb = all_tb[i]

        for j in range(G - 2):
            aa = codon_aa[j]
            if not aa or aa == "X":
                continue

            ms = pssm_scores[i].get(aa, _NEG_INF)
            if ms is _NEG_INF:
                continue

            sc_best = _NEG_INF
            src_best = -1
            tr_best = -1

            if ms > 0:
                sc_best = ms
                src_best = -1
                tr_best = _TR_START

            prev_j = j - 3
            if prev_j >= 0 and prev_j in prev_scores:
                sc = prev_scores[prev_j] + ms
                if sc > sc_best:
                    sc_best = sc
                    src_best = prev_j
                    tr_best = _TR_EXTEND

            if j >= 2:
                acc_pos = j - 2
                if acc_pos in acceptor_at:
                    max_entry_jp = j - min_intron - 3
                    while ep_idx < len(entry_points) and entry_points[ep_idx][0] <= max_entry_jp:
                        ej, es = entry_points[ep_idx]
                        if es > running_best_sc:
                            running_best_sc = es
                            running_best_j = ej
                        ep_idx += 1

                    if running_best_sc > _NEG_INF:
                        intron_len = j - running_best_j - 3
                        if intron_len <= max_intron:
                            sc = running_best_sc + acceptor_at[acc_pos] + ms
                            if sc > sc_best:
                                sc_best = sc
                                src_best = running_best_j
                                tr_best = _TR_INTRON

            if sc_best > _NEG_INF:
                col_scores[j] = sc_best
                col_tb[j] = (src_best, tr_best)

                if sc_best > best_score:
                    best_score = sc_best
                    best_i = i
                    best_j = j

    return best_score, best_i, best_j, all_scores, all_tb


def _traceback(
    best_i: int,
    best_j: int,
    all_tb: List[Dict[int, Tuple[int, int]]],
) -> List[Tuple[int, int, int]]:
    if best_i < 0 or best_j < 0:
        return []

    path_list = []
    i = best_i
    j = best_j

    while i >= 0 and j >= 0:
        if j not in all_tb[i]:
            break
        src_j, tr_type = all_tb[i][j]
        path_list.append((i, j, tr_type))

        if tr_type == _TR_START:
            break
        elif tr_type == _TR_EXTEND:
            i -= 1
            j = src_j
        elif tr_type == _TR_INTRON:
            i -= 1
            j = src_j
        else:
            break

    path_list.reverse()
    return path_list


def _extract_exons(
    path_list: List[Tuple[int, int, int]],
    genome: str,
    pssm_scores: List[Dict[str, float]],
    min_exon_aa: int = MIN_EXON_AA,
) -> List[ExonHit]:
    if not path_list:
        return []

    exons: List[ExonHit] = []
    exon_cols: List[int] = []
    exon_gpos: List[int] = []
    exon_score = 0.0
    exon_aas: List[str] = []

    def _flush_exon():
        if len(exon_cols) < min_exon_aa:
            return
        pssm_start = exon_cols[0]
        pssm_end = exon_cols[-1] + 1
        g_start = exon_gpos[0]
        g_end = exon_gpos[-1] + 3
        frame = g_start % 3
        aa_seq = "".join(exon_aas)
        exons.append(ExonHit(
            pssm_start=pssm_start,
            pssm_end=pssm_end,
            genome_start=g_start,
            genome_end=g_end,
            frame=frame,
            score=exon_score,
            aa_seq=aa_seq,
        ))

    for col_i, gpos, tr_type in path_list:
        aa = translate_codon(genome[gpos:gpos + 3])
        ms = pssm_scores[col_i].get(aa, 0.0)

        if tr_type in (_TR_INTRON, _TR_START):
            if exon_cols:
                _flush_exon()
            exon_cols = [col_i]
            exon_gpos = [gpos]
            exon_score = ms
            exon_aas = [aa]
        elif tr_type == _TR_EXTEND:
            exon_cols.append(col_i)
            exon_gpos.append(gpos)
            exon_score += ms
            exon_aas.append(aa)
        else:
            if exon_cols:
                _flush_exon()
            exon_cols = [col_i]
            exon_gpos = [gpos]
            exon_score = ms
            exon_aas = [aa]

    if exon_cols:
        _flush_exon()

    return exons


# ============================================================================
# Seeded DP for large genomes
# ============================================================================

def _seed_regions(
    genome: str,
    pssm_scores: List[Dict[str, float]],
    col_maxes: List[float],
    window_aa: int = 15,
    top_n: int = 20,
    flank: int = 5000,
) -> List[Tuple[int, int]]:
    G = len(genome)
    N = len(pssm_scores)

    if N < window_aa:
        window_aa = N

    probe_starts = set()
    probe_starts.add(0)
    probe_starts.add(max(0, N // 2 - window_aa // 2))
    probe_starts.add(max(0, N - window_aa))

    seeds: List[Tuple[float, int]] = []

    for probe_start in probe_starts:
        probe_end = min(probe_start + window_aa, N)
        probe_len = probe_end - probe_start
        probe_pssm = pssm_scores[probe_start:probe_end]
        probe_max = sum(col_maxes[probe_start:probe_end])
        threshold = probe_max * SCORE_FLOOR_FRAC

        for frame in range(3):
            for j in range(frame, G - probe_len * 3 + 1, 3):
                score = 0.0
                for ci in range(probe_len):
                    nt_pos = j + ci * 3
                    if nt_pos + 2 >= G:
                        break
                    aa = CODON_TABLE.get(genome[nt_pos:nt_pos + 3], "X")
                    score += probe_pssm[ci].get(aa, 0.0)
                if score >= threshold:
                    center = j + (probe_len * 3) // 2
                    seeds.append((score, center))

    if not seeds:
        return []

    seeds.sort(key=lambda x: -x[0])
    regions: List[Tuple[int, int]] = []

    for _, center in seeds:
        r_start = max(0, center - flank)
        r_end = min(G, center + flank)

        overlaps = False
        for rs, re_ in regions:
            if r_start < re_ and r_end > rs:
                overlaps = True
                break
        if overlaps:
            continue

        regions.append((r_start, r_end))
        if len(regions) >= top_n:
            break

    return sorted(regions)


# ============================================================================
# High-level DP solver
# ============================================================================

def solve_gap_dp(
    splice_region: str,
    consensus: Dict[int, List[str]],
    ref_cols: List[int],
    ref_gaps: Set[int],
    insert_at: List[int],
    gap_start: int,
    gap_end: int,
    table: int,
    log_output: List[str],
    *,
    intron_open: float = INTRON_OPEN_PENALTY,
    min_intron: int = MIN_INTRON_NT,
    max_intron: int = MAX_INTRON_NT,
    min_exon_aa: int = MIN_EXON_AA,
    score_threshold: float = SCORE_FLOOR_FRAC,
) -> List[Tuple[int, int, int, int, int, float, str]]:
    if not consensus or not ref_cols:
        log_output.append("DP: no consensus or ref_cols")
        return []

    n_cols = len(ref_cols)
    if n_cols < min_exon_aa:
        log_output.append(f"DP: too few PSSM columns ({n_cols} < {min_exon_aa})")
        return []

    pssm_scores, col_maxes = build_blosum_pssm(consensus, ref_cols)

    total_max = sum(col_maxes)
    if total_max <= 0:
        log_output.append("DP: PSSM has no positive scoring columns")
        return []

    log_output.append(
        f"DP: {n_cols} PSSM cols, genome={len(splice_region)} nt, "
        f"max_possible={total_max:.1f}, scoring=BLOSUM62"
    )

    genome = splice_region.upper()

    if len(genome) > SEED_THRESHOLD:
        log_output.append(
            f"DP: genome > {SEED_THRESHOLD} nt, using seeded approach"
        )
        regions = _seed_regions(genome, pssm_scores, col_maxes)
        if not regions:
            log_output.append("DP: no seed regions found")
            return []
        log_output.append(f"DP: {len(regions)} seed region(s) identified")
    else:
        regions = [(0, len(genome))]

    all_exons: List[ExonHit] = []

    for r_start, r_end in regions:
        sub_genome = genome[r_start:r_end]

        score, bi, bj, a_scores, a_tb = _dp_align(
            sub_genome, pssm_scores, col_maxes,
            intron_open=intron_open,
            min_intron=min_intron,
            max_intron=max_intron,
        )

        if score <= 0 or bi < 0:
            continue

        path_list = _traceback(bi, bj, a_tb)
        exons = _extract_exons(path_list, sub_genome, pssm_scores, min_exon_aa)

        for exon in exons:
            all_exons.append(ExonHit(
                pssm_start=exon.pssm_start,
                pssm_end=exon.pssm_end,
                genome_start=exon.genome_start + r_start,
                genome_end=exon.genome_end + r_start,
                frame=exon.frame,
                score=exon.score,
                aa_seq=exon.aa_seq,
            ))

    if not all_exons:
        log_output.append("DP: no exons recovered")
        return []

    # Per-exon quality filter
    filtered_exons: List[ExonHit] = []
    for exon in all_exons:
        exon_max = sum(col_maxes[exon.pssm_start:exon.pssm_end])
        if exon_max > 0 and exon.score / exon_max >= score_threshold:
            filtered_exons.append(exon)
        else:
            log_output.append(
                f"DP: dropped low-quality exon pssm={exon.pssm_start}-{exon.pssm_end} "
                f"score={exon.score:.1f}/{exon_max:.1f}"
            )
    all_exons = filtered_exons

    if not all_exons:
        log_output.append("DP: all exons filtered by per-exon quality")
        return []

    # Deduplicate overlapping PSSM regions
    if len(all_exons) > 1:
        all_exons.sort(key=lambda e: -e.score)
        used_cols: Set[int] = set()
        deduped: List[ExonHit] = []
        for exon in all_exons:
            exon_cols = set(range(exon.pssm_start, exon.pssm_end))
            overlap = exon_cols & used_cols
            if len(overlap) > 8:
                log_output.append(
                    f"DP: deduped overlapping exon pssm={exon.pssm_start}-{exon.pssm_end} "
                    f"({len(overlap)} col overlap)"
                )
                continue
            deduped.append(exon)
            used_cols |= exon_cols
        all_exons = sorted(deduped, key=lambda e: e.pssm_start)

    # Validate coverage and score
    cols_covered: Set[int] = set()
    total_score = 0.0
    total_exon_max = 0.0

    for exon in all_exons:
        for c in range(exon.pssm_start, exon.pssm_end):
            cols_covered.add(c)
        total_score += exon.score
        total_exon_max += sum(col_maxes[exon.pssm_start:exon.pssm_end])

    coverage = len(cols_covered) / n_cols
    score_frac = total_score / total_exon_max if total_exon_max > 0 else 0

    log_output.append(
        f"DP result: {len(all_exons)} exon(s), "
        f"{len(cols_covered)}/{n_cols} cols covered ({coverage:.1%}), "
        f"score {total_score:.1f}/{total_exon_max:.1f} ({score_frac:.1%})"
    )

    if score_frac < score_threshold:
        log_output.append(
            f"DP: chain rejected -- score fraction {score_frac:.1%} "
            f"< threshold {score_threshold:.0%}"
        )
        return []

    result = []
    for exon in all_exons:
        result.append((
            exon.pssm_start,
            exon.pssm_end,
            exon.genome_start,
            exon.genome_end,
            exon.frame,
            exon.score,
            exon.aa_seq,
        ))

    for exon in all_exons:
        exon_max = sum(col_maxes[exon.pssm_start:exon.pssm_end])
        frac = exon.score / exon_max if exon_max > 0 else 0
        log_output.append(
            f"  Exon: pssm={exon.pssm_start}-{exon.pssm_end} "
            f"({exon.pssm_end - exon.pssm_start} AA) frame={exon.frame} "
            f"score={exon.score:.1f}/{exon_max:.1f} ({frac:.1%}) "
            f"genome_nt={exon.genome_start}-{exon.genome_end} "
            f"AA={exon.aa_seq[:40]}{'...' if len(exon.aa_seq) > 40 else ''}"
        )

    return result


# ============================================================================
# Boundary refinement (phase 1/2 splice)
# ============================================================================

def refine_exon_boundaries(
    exons: List[Tuple[int, int, int, int, int, float, str]],
    genome: str,
    pssm_scores: List[Dict[str, float]],
    search_window: int = 6,
) -> List[Tuple[int, int, int, int, int, float, str]]:
    if len(exons) < 2:
        return exons

    genome_upper = genome.upper()
    refined = list(exons)

    for idx in range(len(refined) - 1):
        exon_a = refined[idx]
        exon_b = refined[idx + 1]

        a_end = exon_a[3]
        b_start = exon_b[2]

        if b_start <= a_end:
            continue

        donor_pos = a_end
        acceptor_pos = b_start - 2
        curr_donor = _score_donor(genome_upper, donor_pos)
        curr_acceptor = _score_acceptor(genome_upper, acceptor_pos)
        curr_splice = (curr_donor if curr_donor > _NEG_INF else 0) + \
                      (curr_acceptor if curr_acceptor > _NEG_INF else 0)

        best_shift = 0
        best_splice = curr_splice

        for shift in [-2, -1, 1, 2]:
            new_a_end = a_end + shift
            new_b_start = b_start + shift

            if new_a_end < exon_a[2] + 3 or new_b_start + 3 > exon_b[3]:
                continue

            intron_len = (new_b_start - 2) - new_a_end
            if intron_len < MIN_INTRON_NT:
                continue

            d = _score_donor(genome_upper, new_a_end)
            a = _score_acceptor(genome_upper, new_b_start - 2)
            splice = (d if d > _NEG_INF else 0) + (a if a > _NEG_INF else 0)

            if splice > best_splice:
                best_splice = splice
                best_shift = shift

        if best_shift != 0:
            p_s_a, p_e_a, g_s_a, g_e_a, fr_a, sc_a, aa_a = exon_a
            p_s_b, p_e_b, g_s_b, g_e_b, fr_b, sc_b, aa_b = exon_b

            new_g_e_a = g_e_a + best_shift
            new_g_s_b = g_s_b + best_shift

            new_nt_a = genome_upper[g_s_a:new_g_e_a]
            new_nt_b = genome_upper[new_g_s_b:g_e_b]

            if abs(best_shift) == 1:
                if best_shift > 0:
                    split_codon = genome_upper[g_e_a:g_e_a + 1] + \
                                  genome_upper[new_g_s_b:new_g_s_b + 2]
                else:
                    split_codon = genome_upper[new_g_e_a - 1:new_g_e_a] + \
                                  genome_upper[g_s_b:g_s_b + 2]
            elif abs(best_shift) == 2:
                if best_shift > 0:
                    split_codon = genome_upper[g_e_a:g_e_a + 2] + \
                                  genome_upper[new_g_s_b:new_g_s_b + 1]
                else:
                    split_codon = genome_upper[new_g_e_a - 2:new_g_e_a] + \
                                  genome_upper[g_s_b:g_s_b + 1]
            else:
                split_codon = ""

            if len(split_codon) == 3:
                split_aa = translate_codon(split_codon)
                if split_aa != "*" and split_aa != "X":
                    new_aa_a = translate_seq(new_nt_a)
                    new_aa_b = translate_seq(new_nt_b)
                    new_frame_a = g_s_a % 3
                    new_frame_b = new_g_s_b % 3

                    refined[idx] = (
                        p_s_a, p_e_a, g_s_a, new_g_e_a,
                        new_frame_a, sc_a, new_aa_a,
                    )
                    refined[idx + 1] = (
                        p_s_b, p_e_b, new_g_s_b, g_e_b,
                        new_frame_b, sc_b, new_aa_b,
                    )

    return refined


# ============================================================================
# PSSM consensus preparation from MSA
# ============================================================================

def count_ref_gaps(gap_start, gap_end, ref_consensus, ref_gap_thresh):
    ref_gaps: Set[int] = set()
    insert_at: List[int] = []
    longest_consecutive = 0
    current_run = 0
    for relative_i, col in enumerate(range(gap_start, gap_end)):
        col_chars = ref_consensus[col]
        gap_frac = col_chars.count("-") / len(col_chars) if col_chars else 1.0
        if gap_frac >= ref_gap_thresh:
            ref_gaps.add(col)
            insert_at.append(relative_i)
            longest_consecutive = max(longest_consecutive, current_run)
            current_run = 0
        else:
            current_run += 1
    longest_consecutive = max(longest_consecutive, current_run)
    return ref_gaps, insert_at, longest_consecutive


def filter_ref_consensus(ref_count, ref_consensus, ref_gaps,
                         gap_start, gap_end, coverage_thresh, data_cols_required):
    left_thresh, right_thresh = data_cols_required
    trimmed_cols: Set[int] = set()

    def _col_data_fraction(col):
        chars = ref_consensus[col]
        return 1 - ((chars.count("-") + chars.count(" ")) / ref_count)

    if left_thresh is not None:
        for col in range(gap_start, gap_end):
            if _col_data_fraction(col) < left_thresh:
                trimmed_cols.add(col)
            else:
                break

    if right_thresh is not None:
        for col in range(gap_end - 1, gap_start - 1, -1):
            if _col_data_fraction(col) < right_thresh:
                trimmed_cols.add(col)
            else:
                break

    usable_cols = (gap_end - gap_start) - len(trimmed_cols) - len(ref_gaps)
    if usable_cols <= 0:
        return {}, [], trimmed_cols

    ref_seqs = []
    for y in range(ref_count):
        sub_seq = "".join(
            ref_consensus[x][y]
            for x in range(gap_start, gap_end)
            if x not in ref_gaps and x not in trimmed_cols
        )
        coverage = 1 - ((sub_seq.count("-") + sub_seq.count(" ")) / len(sub_seq)) if sub_seq else 0
        ref_seqs.append((sub_seq, coverage))

    best_coverage = max(cov for _, cov in ref_seqs)
    target_coverage = coverage_thresh * best_coverage
    ref_indices = [i for i, (_, cov) in enumerate(ref_seqs) if cov >= target_coverage]

    filtered_consensus: Dict[int, List[str]] = {}
    for col in range(gap_start, gap_end):
        if col in ref_gaps or col in trimmed_cols:
            continue
        filtered_consensus[col] = [
            ref_consensus[col][y]
            for y in ref_indices
            if ref_consensus[col][y] not in (" ", "-")
        ]

    return filtered_consensus, ref_indices, trimmed_cols


def prepare_gap_consensus(gap_start, gap_end, ref_consensus, ref_count,
                          coverage_thresh, data_cols_required, log_output,
                          combined_consensus=None):
    ref_gaps, insert_at, longest_consecutive = count_ref_gaps(
        gap_start, gap_end, ref_consensus, REF_GAP_THRESH
    )
    if longest_consecutive < MIN_CONSEC_CHAR:
        log_output.append("Not enough consecutive non-gap columns")
        return None

    this_consensus, ref_indices, edge_trim_cols = filter_ref_consensus(
        ref_count, ref_consensus, ref_gaps,
        gap_start, gap_end, coverage_thresh, data_cols_required,
    )
    if not this_consensus:
        log_output.append("No usable consensus columns after filtering")
        return None

    skip_cols = edge_trim_cols | ref_gaps
    ref_cols = [col for col in range(gap_start, gap_end) if col not in skip_cols]

    if combined_consensus is not None:
        final_consensus: Dict[int, List[str]] = {}
        for col in ref_cols:
            chars = combined_consensus.get(col, [])
            final_consensus[col] = [c for c in chars if c not in ("-", " ")]
        for col in ref_cols:
            if not final_consensus.get(col):
                final_consensus[col] = this_consensus.get(col, [])
    else:
        final_consensus = this_consensus

    return final_consensus, ref_cols, ref_gaps, insert_at


def _parse_node_field(header: str) -> str:
    return header.split("|")[3]


# ============================================================================
# GFF / cluster parsing
# ============================================================================

def parse_gff(gff_path: str) -> Dict[str, Tuple[str, int, int, str]]:
    nodes: Dict[str, Tuple[str, int, int, str]] = {}
    with open(gff_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            scaffold = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = parts[8]
            name = None
            for attr in attrs.split(";"):
                if attr.startswith("Name="):
                    name = attr[5:]
                    break
            if name:
                nodes[name] = (scaffold, start, end, strand)
    return nodes


def parse_clusters(csv_path: str) -> Dict[str, Dict[str, List[str]]]:
    gene_clusters: Dict[str, Dict[str, List[str]]] = defaultdict(dict)
    with open(csv_path) as f:
        lines = f.readlines()
    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        fields = line.split(",")
        if len(fields) < 7:
            continue
        gene = fields[0]
        cluster_key = fields[1]
        nodes_field = fields[6]
        node_tokens = [t.strip() for t in nodes_field.split(";")]
        gene_clusters[gene][cluster_key] = node_tokens
    return dict(gene_clusters)


# ============================================================================
# Parent sequence loading from RocksDB
# ============================================================================

def load_parents_from_db(nt_db: RocksDB, verbose: int = 1) -> Dict[str, str]:
    """Load all parent sequences from batched FASTA blobs in the nt RocksDB."""
    recipe = nt_db.get("getall:parentbatches")
    if not recipe:
        return {}

    batch_keys = recipe.split(",")
    printv(f"Loading parent scaffolds ({len(batch_keys)} batch(es))...", verbose)

    keys = [f"parentbatch:{k}" for k in batch_keys]
    batch_data = nt_db.batch_get(keys)

    scaffolds: Dict[str, str] = {}
    for key in keys:
        data = batch_data.get(key)
        if not data:
            continue
        if isinstance(data, bytes):
            data = data.decode()
        lines = data.splitlines()
        for i in range(0, len(lines) - 1, 2):
            if not lines[i]:
                continue
            name = lines[i][1:]  # Strip leading '>'
            scaffolds[name] = lines[i + 1]
    printv(f"Loaded {len(scaffolds)} parent scaffolds.", verbose)
    return scaffolds


# ============================================================================
# Per-gene gap processing
# ============================================================================

def process_gene(
    aa_file: str,
    aa_dir: str,
    gene_clusters: Dict[str, Dict[str, List[str]]],
    gff_nodes: Dict[str, Tuple[str, int, int, str]],
    genome: Dict[str, str],
    table: int,
    score_threshold: float,
    min_exon_aa: int,
) -> Tuple[List[str], int, int, List[str]]:
    """Process a single gene for gap recovery.

    Returns (log_lines, gaps_examined, hits_found, new_gff_lines).
    """
    gene = aa_file
    full_log: List[str] = []
    new_gff_lines: List[str] = []
    recovered_exons: List[Tuple[str, str, str, str, float]] = []  # (gene, header, aa_seq, scaffold_region, score)
    total_gaps = 0
    total_hits = 0

    if gene not in gene_clusters:
        return full_log, 0, 0, new_gff_lines, recovered_exons

    clusters = gene_clusters[gene]
    gene_base = gene.split(".")[0]

    aa_path = path.join(aa_dir, aa_file)
    entries = list(parse_fasta(aa_path))

    ref_consensus: Dict[int, List[str]] = defaultdict(list)
    ref_count = 0
    candidate_nodes: List[dict] = []
    candidate_seqs: List[Tuple[int, int, str]] = []

    for header, seq in entries:
        if isinstance(header, int):
            header = str(header)
        if header.endswith("."):
            ref_count += 1
            start, end = find_index_pair(seq, "-")
            for i, bp in enumerate(seq):
                if start <= i <= end:
                    ref_consensus[i].append(bp)
                else:
                    ref_consensus[i].append("-")
        else:
            parts = header.split("|")
            if len(parts) > 4:
                frame = int(parts[4])
                start, end = find_index_pair(seq, "-")
                node_field = _parse_node_field(header)
                candidate_nodes.append({
                    "header": header,
                    "seq": seq,
                    "frame": frame,
                    "start": start,
                    "end": end,
                    "node_field": node_field,
                })
                candidate_seqs.append((start, end, seq))

    if ref_count == 0 or not candidate_nodes:
        return full_log, 0, 0, new_gff_lines, recovered_exons

    # Build combined consensus
    combined_consensus: Dict[int, List[str]] = defaultdict(list)
    for col in ref_consensus:
        combined_consensus[col] = list(ref_consensus[col])
    for c_start, c_end, c_seq in candidate_seqs:
        for i in range(c_start, c_end):
            if i < len(c_seq):
                aa = c_seq[i]
                if aa != "-":
                    combined_consensus[i].append(aa)

    full_log.append(f"=== {gene}: {ref_count} refs, "
                    f"{len(candidate_nodes)} candidates ===")

    hit_id = 0
    for cluster_key, node_tokens in sorted(clusters.items()):
        cluster_node_fields = {f"NODE_{t}" for t in node_tokens}

        aa_subset = [
            n for n in candidate_nodes
            if n["node_field"] in cluster_node_fields
        ]
        if len(aa_subset) < 2:
            continue

        is_negative = aa_subset[0]["frame"] < 0
        aa_subset.sort(key=lambda x: x["start"], reverse=is_negative)

        for i in range(1, len(aa_subset)):
            node_a = aa_subset[i - 1]
            node_b = aa_subset[i]

            if is_negative:
                left_end = node_b["end"]
                right_start = node_a["start"]
            else:
                left_end = node_a["end"]
                right_start = node_b["start"]

            gap_aa = right_start - left_end
            gap_nt = gap_aa * 3

            if gap_aa <= 0 or gap_nt < MINIMUM_GAP_BP or gap_nt > MAX_INTERNAL_GAP_BP:
                continue

            gap_start = left_end
            gap_end = right_start

            total_gaps += 1

            node_a_name = node_a["node_field"].replace("NODE_", "")
            node_b_name = node_b["node_field"].replace("NODE_", "")

            gff_a = gff_nodes.get(node_a_name)
            gff_b = gff_nodes.get(node_b_name)

            if not gff_a or not gff_b:
                continue

            scaf_a, start_a, end_a, strand_a = gff_a
            scaf_b, start_b, end_b, strand_b = gff_b

            if scaf_a != scaf_b:
                continue

            strand = strand_a

            if start_a < start_b:
                region_start = end_a + 1
                region_end = start_b - 1
            else:
                region_start = end_b + 1
                region_end = start_a - 1

            scaffold_seq = genome.get(scaf_a)
            if not scaffold_seq:
                continue

            splice_region = scaffold_seq[region_start - 1:region_end]

            if strand == "-":
                splice_region = bio_revcomp(splice_region)

            full_log.append("")
            full_log.append(f"Gene: {gene}  Cluster: {cluster_key}")
            full_log.append(
                f"  Alignment gap: {gap_start}-{gap_end} "
                f"({gap_end - gap_start} AA cols, {gap_nt} nt)")
            full_log.append(
                f"  Genomic region: {scaf_a}:{region_start}-{region_end} "
                f"({len(splice_region)} bp)")

            log_output: List[str] = []
            prepared = prepare_gap_consensus(
                gap_start, gap_end, ref_consensus, ref_count,
                REF_COVERAGE_THRESH, (None, None), log_output,
                combined_consensus=combined_consensus,
            )
            if prepared is None:
                full_log.extend(f"  {l}" for l in log_output)
                continue

            this_consensus, ref_cols, ref_gaps, insert_at = prepared

            exon_hits = solve_gap_dp(
                splice_region, this_consensus, ref_cols,
                ref_gaps, insert_at,
                gap_start, gap_end, table, log_output,
                score_threshold=score_threshold,
                min_exon_aa=min_exon_aa,
            )

            full_log.extend(f"  {l}" for l in log_output)

            if exon_hits:
                total_hits += len(exon_hits)
                full_log.append(
                    f"  >>> FOUND {len(exon_hits)} exon(s)")

                for exon in exon_hits:
                    p_s, p_e, g_s, g_e, fr, sc, aa = exon
                    hit_id += 1

                    if strand == "+":
                        hit_scaffold_start = region_start + g_s
                        hit_scaffold_end = region_start + g_e - 1
                    else:
                        region_len = region_end - region_start + 1
                        hit_scaffold_start = region_start + (region_len - g_e)
                        hit_scaffold_end = region_start + (region_len - g_s) - 1

                    attrs = (
                        f"ID=dp_hit_{gene_base}_{hit_id};"
                        f"Name=dp_{gene_base}_{hit_id};"
                        f"Parent={gene_base};"
                        f"Note=dp_recovered,frame={fr+1},"
                        f"pssm={p_s}-{p_e},"
                        f"score={sc:.1f},aa_len={len(aa)},"
                        f"between={node_a_name}+{node_b_name},"
                        f"cluster={cluster_key};"
                        f"AA={aa}"
                    )
                    gff_line = (
                        f"{scaf_a}\tExonDP\texon\t"
                        f"{hit_scaffold_start}\t{hit_scaffold_end}"
                        f"\t{sc:.1f}\t{strand}\t.\t{attrs}"
                    )
                    new_gff_lines.append(gff_line)

                    header = f"dp_{gene_base}_{hit_id}"
                    region_str = f"{scaf_a}:{hit_scaffold_start}-{hit_scaffold_end}({strand})"
                    recovered_exons.append((gene, header, aa, region_str, sc))

    return full_log, total_gaps, total_hits, new_gff_lines, recovered_exons


# ============================================================================
# Folder-level processing
# ============================================================================

def do_folder(folder: str, args, sub_dir: str) -> bool:
    tk = TimeKeeper(KeeperMode.DIRECT)
    rocksdb_path = path.join(folder, "rocksdb", "sequences", "nt")
    nt_db = RocksDB(rocksdb_path, read_only=True)

    is_genome = is_genome_by_flag(folder)
    if not is_genome:
        printv(f"Skipping {folder}: not a genome assembly.", args.verbose)
        return True

    printv(f"ExonFinder processing: {folder}", args.verbose)

    # Read from upstream resolve folder
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    input_aa_path = str(input_folder / "aa")

    # Output to outlier/exonfinder
    output_folder = path.join(folder, "outlier", "exonfinder")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    # Load resolve GFF
    gff_nodes = {}
    resolve_gff_path = None
    for search_dir in [input_folder, Path(folder, "outlier", "resolve")]:
        if search_dir.exists():
            matches = sorted(search_dir.glob("*_coords.gff"))
            if matches:
                resolve_gff_path = str(matches[0])
                break

    if resolve_gff_path and path.exists(resolve_gff_path):
        gff_nodes = parse_gff(resolve_gff_path)
        printv(f"Loaded {len(gff_nodes)} GFF entries.", args.verbose)

    # Load all parent scaffolds from batched blobs
    genome = load_parents_from_db(nt_db, args.verbose)
    if not genome:
        printv("No parent sequences in DB. Was prepare run with parent storage?", args.verbose, 0)
        return True

    # Load resolve cluster CSV
    gene_clusters = {}
    cluster_csv_path = str(input_folder / "resolve_clusters.csv")
    if path.exists(cluster_csv_path):
        gene_clusters = parse_clusters(cluster_csv_path)
        printv(f"Loaded cluster data for {len(gene_clusters)} genes.", args.verbose)

    # Discover AA files
    genes = [i for i in listdir(input_aa_path) if i.endswith(".fa") or ".fa." in i]
    printv(f"Found {len(genes)} AA files.", args.verbose)

    table = args.table
    score_threshold = SCORE_FLOOR_FRAC
    min_exon_aa = MIN_EXON_AA

    # Process genes in parallel
    all_log: List[str] = []
    all_gff_lines: List[str] = []
    total_gaps = 0
    total_hits = 0

    processes = args.processes
    gene_args = [
        (gene, input_aa_path, gene_clusters, gff_nodes, genome,
         table, score_threshold, min_exon_aa)
        for gene in genes
    ]

    if processes <= 1:
        results = [process_gene(*ga) for ga in gene_args]
    else:
        with Pool(processes) as pool:
            results = pool.starmap(process_gene, gene_args)

    all_recovered: List[Tuple[str, str, str, str, float]] = []

    for gi, (gene_log, gaps, hits, gff_lines, recovered) in enumerate(results):
        if hits:
            printv(f"  {genes[gi]}: {hits} exon(s) recovered from {gaps} gap(s)", args.verbose)
        all_log.extend(gene_log)
        all_gff_lines.extend(gff_lines)
        all_recovered.extend(recovered)
        total_gaps += gaps
        total_hits += hits

    # Copy AA and NT files through (exonfinder doesn't modify the MSAs,
    # it only adds GFF annotations for recovered exons)
    compress = args.compress
    input_nt_path = str(input_folder / "nt")

    for aa_file in genes:
        src_aa = path.join(input_aa_path, aa_file)
        dst_aa = path.join(out_aa_path, aa_file)
        copy2(src_aa, dst_aa)

    if path.exists(input_nt_path):
        nt_files = [f for f in listdir(input_nt_path) if ".fa" in f]
        for nt_file in nt_files:
            src_nt = path.join(input_nt_path, nt_file)
            dst_nt = path.join(out_nt_path, nt_file)
            copy2(src_nt, dst_nt)

    # Write debug log
    log_path = path.join(output_folder, "exonfinder.log")
    with open(log_path, "w") as f:
        f.write("\n".join(all_log))

    # Write recovered exons summary
    recovered_log_path = path.join(output_folder, "exonfinder_recovered.log")
    with open(recovered_log_path, "w") as f:
        f.write(f"# ExonFinder recovered exons: {len(all_recovered)}\n")
        f.write(f"# Gene\tHeader\tScaffold_Region\tScore\tAA_Sequence\n")
        for gene_name, header, aa_seq, region, score in all_recovered:
            f.write(f"{gene_name}\t{header}\t{region}\t{score:.1f}\t{aa_seq}\n")

    # Copy cluster CSV through
    csv_out = path.join(output_folder, "resolve_clusters.csv")
    if path.exists(cluster_csv_path):
        copy2(cluster_csv_path, csv_out)

    # Write output GFF
    if resolve_gff_path and path.exists(resolve_gff_path):
        gff_lines_out = []
        with open(resolve_gff_path) as fp:
            for line in fp:
                gff_lines_out.append(line.rstrip("\n"))

        if all_gff_lines:
            gff_lines_out.append("## exonfinder recovered hits")
            gff_lines_out.extend(all_gff_lines)

        orthoset = args.orthoset
        if orthoset:
            out_gff_name = f"{orthoset}_exonfinder_coords.gff"
        else:
            out_gff_name = path.basename(resolve_gff_path).replace("_resolve_", "_exonfinder_")
        out_gff_path = path.join(output_folder, out_gff_name)
        with open(out_gff_path, "w") as fp:
            fp.write("\n".join(gff_lines_out))

    printv(
        f"ExonFinder: {total_gaps} gaps examined, {total_hits} exons recovered, "
        f"{len(genome)} scaffolds cached. Took {tk.differential():.2f}s",
        args.verbose,
    )
    return True


def main(args, sub_dir: str = "resolve") -> bool:
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    return do_folder(args.INPUT, args, sub_dir)
