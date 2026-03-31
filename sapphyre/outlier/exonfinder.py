"""Exon recovery via PSSM-to-genome DP alignment.

Replaces motif.py for multi/exonfinder gene-finding modes.  Uses parent
genomic sequences stored in the NT RocksDB (getparent:{scaffold}) to search
for missing exons between resolved nodes using a protein-profile DP that
handles introns and splice sites natively.
"""
from __future__ import annotations

import traceback
from collections import defaultdict
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy, rmtree
from typing import Dict, List, NamedTuple, Set, Tuple

from sapphyre_tools import bio_revcomp, find_index_pair
from wrap_rocks import RocksDB

from ..aligner import codon_map_nt, hmm_align
from ..utils import column_cull
from ..utils.common import is_genome_by_flag
from ..utils.core import get_temp_dir, printv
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

# Precomputed lookup: for each reference AA, the score against each query AA
# _BLOSUM_BY_REF[ref_aa] = {query_aa: score, ...}
_BLOSUM_BY_REF: Dict[str, Dict[str, int]] = {}
for _r in _BLOSUM62_AAS:
    _BLOSUM_BY_REF[_r] = {_q: BLOSUM62.get((_q, _r), BLOSUM62_DEFAULT) for _q in _BLOSUM62_AAS}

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

_TR_START        = 0
_TR_EXTEND       = 1
_TR_INTRON       = 2
_TR_SPLICE_START = 3   # acceptor-anchored start (exon begins at splice site)
_NEG_INF = float("-inf")

# Ordinal-indexed amino acid lookup for fast array access in DP
_AA_TO_IDX: Dict[str, int] = {aa: i for i, aa in enumerate(_BLOSUM62_AAS)}
_NUM_AA = len(_BLOSUM62_AAS)

# Dinucleotide donor/acceptor scores as lookup by 2-char string
_DONOR_LOOKUP: Dict[str, float] = {"GT": 2.0, "GC": 1.0, "AT": 0.5}
_ACCEPTOR_LOOKUP: Dict[str, float] = {"AG": 2.0, "AC": 0.5}

# Codon-to-AA-index table: maps 3-char codon to _AA_TO_IDX index, or -1
_CODON_TO_AA_IDX: Dict[str, int] = {}
for _codon, _aa in CODON_TABLE.items():
    _CODON_TO_AA_IDX[_codon] = _AA_TO_IDX.get(_aa, -1)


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
        # Accumulate scores using precomputed per-ref lookup tables
        accum = {q: 0.0 for q in _BLOSUM62_AAS}
        for r in ref_aas:
            ref_row = _BLOSUM_BY_REF.get(r)
            if ref_row:
                for q in _BLOSUM62_AAS:
                    accum[q] += ref_row[q]
            else:
                for q in _BLOSUM62_AAS:
                    accum[q] += BLOSUM62_DEFAULT

        col_dict = {q: accum[q] / n for q in _BLOSUM62_AAS}
        pssm_scores.append(col_dict)
        col_maxes.append(max(col_dict.values()))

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

    # Pre-translate codons to AA index (-1 = invalid/stop)
    codon_idx = [-1] * G
    _ctai = _CODON_TO_AA_IDX
    for j in range(G - 2):
        codon_idx[j] = _ctai.get(genome[j:j + 3], -1)

    # Convert PSSM dicts to flat arrays: pssm_arr[col][aa_idx] = score
    # Unknown AAs get _NEG_INF
    neg = _NEG_INF
    pssm_arr: List[List[float]] = []
    _aas = _BLOSUM62_AAS
    _n_aa = _NUM_AA
    for col_dict in pssm_scores:
        row = [neg] * _n_aa
        for k in range(_n_aa):
            v = col_dict.get(_aas[k], neg)
            if v is not neg:
                row[k] = v
        pssm_arr.append(row)

    # Build donor/acceptor score arrays (0.0 = no site)
    donor_arr = [0.0] * G
    acceptor_arr = [0.0] * G
    _dl = _DONOR_LOOKUP
    _al = _ACCEPTOR_LOOKUP
    for j in range(G - 1):
        di = genome[j:j + 2]
        d = _dl.get(di)
        if d:
            donor_arr[j] = d
        a = _al.get(di)
        if a:
            acceptor_arr[j] = a

    all_scores: List[Dict[int, float]] = [{} for _ in range(N)]
    all_tb: List[Dict[int, Tuple[int, int]]] = [{} for _ in range(N)]

    # Initialize first PSSM column
    pssm_row0 = pssm_arr[0]
    scores0 = all_scores[0]
    tb0 = all_tb[0]
    start_tuple = (-1, _TR_START)
    splice_start_tuple = (-1, _TR_SPLICE_START)
    for j in range(G - 2):
        ai = codon_idx[j]
        if ai < 0:
            continue
        ms = pssm_row0[ai]
        if ms == neg:
            continue

        sc_best = neg
        tr_tuple = start_tuple

        # Free start: require positive match score
        if ms > 0:
            sc_best = ms
            tr_tuple = start_tuple

        # Splice-anchored start: allow starting at acceptor sites even
        # when the match score is negative
        if j >= 2:
            acc_sc = acceptor_arr[j - 2]
            if acc_sc > 0.0:
                sc_splice = acc_sc + ms
                if sc_splice > sc_best:
                    sc_best = sc_splice
                    tr_tuple = splice_start_tuple

        if sc_best > neg:
            scores0[j] = sc_best
            tb0[j] = tr_tuple

    best_score = neg
    best_i = -1
    best_j = -1

    for j, sc in scores0.items():
        if sc > best_score:
            best_score = sc
            best_i = 0
            best_j = j

    for i in range(1, N):
        prev_scores = all_scores[i - 1]
        pssm_row = pssm_arr[i]

        if not prev_scores:
            col_scores_i = all_scores[i]
            col_tb_i = all_tb[i]
            for j in range(G - 2):
                ai = codon_idx[j]
                if ai < 0:
                    continue
                ms = pssm_row[ai]
                if ms == neg:
                    continue

                sc_here = neg
                tr_here = start_tuple

                if ms > 0:
                    sc_here = ms
                    tr_here = start_tuple

                if j >= 2:
                    acc_sc = acceptor_arr[j - 2]
                    if acc_sc > 0.0:
                        sc_splice = acc_sc + ms
                        if sc_splice > sc_here:
                            sc_here = sc_splice
                            tr_here = splice_start_tuple

                if sc_here > neg:
                    col_scores_i[j] = sc_here
                    col_tb_i[j] = tr_here
                    if sc_here > best_score:
                        best_score = sc_here
                        best_i = i
                        best_j = j
            continue

        # Build intron entry points from previous column's scored positions
        entry_points: List[Tuple[int, float]] = []
        ep_append = entry_points.append
        for jp, prev_sc in prev_scores.items():
            donor_pos = jp + 3
            ds = donor_arr[donor_pos] if donor_pos < G else 0.0
            if ds > 0.0:
                ep_append((jp, prev_sc + intron_open + ds))
        entry_points.sort(key=lambda x: x[0])

        ep_idx = 0
        ep_len = len(entry_points)
        running_best_sc = neg
        running_best_j = -1

        col_scores = all_scores[i]
        col_tb = all_tb[i]

        # Local refs for speed
        prev_get = prev_scores.get

        for j in range(G - 2):
            ai = codon_idx[j]
            if ai < 0:
                continue

            ms = pssm_row[ai]
            if ms == neg:
                continue

            sc_best = neg
            src_best = -1
            tr_best = -1

            # -- Free start (semi-global) --
            if ms > 0:
                sc_best = ms
                src_best = -1
                tr_best = _TR_START

            # -- Splice-anchored start --
            if j >= 2:
                acc_sc = acceptor_arr[j - 2]
                if acc_sc > 0.0:
                    sc_splice = acc_sc + ms
                    if sc_splice > sc_best:
                        sc_best = sc_splice
                        src_best = -1
                        tr_best = _TR_SPLICE_START

            # Codon extend from previous column
            prev_j = j - 3
            if prev_j >= 0:
                prev_sc = prev_get(prev_j)
                if prev_sc is not None:
                    sc = prev_sc + ms
                    if sc > sc_best:
                        sc_best = sc
                        src_best = prev_j
                        tr_best = _TR_EXTEND

            # Intron jump via acceptor site
            if j >= 2:
                acc_sc = acceptor_arr[j - 2]
                if acc_sc > 0.0:
                    max_entry_jp = j - min_intron - 3
                    while ep_idx < ep_len and entry_points[ep_idx][0] <= max_entry_jp:
                        ej, es = entry_points[ep_idx]
                        if es > running_best_sc:
                            running_best_sc = es
                            running_best_j = ej
                        ep_idx += 1

                    if running_best_sc > neg:
                        intron_len = j - running_best_j - 3
                        if intron_len <= max_intron:
                            sc = running_best_sc + acc_sc + ms
                            if sc > sc_best:
                                sc_best = sc
                                src_best = running_best_j
                                tr_best = _TR_INTRON

            if sc_best > neg:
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


def _find_runner_ups(
    all_scores: List[Dict[int, float]],
    all_tb: List[Dict[int, Tuple[int, int]]],
    genome: str,
    pssm_scores: List[Dict[str, float]],
    col_maxes: List[float],
    best_exons: List[ExonHit],
    min_exon_aa: int,
    score_threshold: float,
    n_runners: int = 2,
) -> List[Tuple[float, float, List[ExonHit]]]:
    """Find the next N best non-substring DP alignment candidates.

    Returns a list of (total_score, score_frac, exon_list) tuples for
    each runner-up, where the genomic span does not fall entirely within
    any already-accepted candidate's genomic span.
    """
    if not all_scores:
        return []

    # Collect genomic intervals already taken by the best chain
    taken_intervals = [
        (e.genome_start, e.genome_end) for e in best_exons
    ]

    N = len(all_scores)

    # Gather all scored endpoints: (score, pssm_col, genome_pos)
    endpoints = []
    for i in range(N):
        for j, sc in all_scores[i].items():
            endpoints.append((sc, i, j))
    endpoints.sort(key=lambda x: -x[0])

    runners: List[Tuple[float, float, List[ExonHit]]] = []

    for _, ei, ej in endpoints:
        if len(runners) >= n_runners:
            break

        path_list = _traceback(ei, ej, all_tb)
        exons = _extract_exons(path_list, genome, pssm_scores, min_exon_aa)
        if not exons:
            continue

        # Check that this candidate is NOT a substring of any accepted chain.
        # A candidate is a substring if every one of its exon genomic spans
        # is entirely contained within some taken interval.
        all_intervals = list(taken_intervals)
        for _, _, rexons in runners:
            all_intervals.extend(
                (e.genome_start, e.genome_end) for e in rexons
            )

        is_substring = True
        for exon in exons:
            contained = False
            for ts, te in all_intervals:
                if exon.genome_start >= ts and exon.genome_end <= te:
                    contained = True
                    break
            if not contained:
                is_substring = False
                break

        if is_substring:
            continue

        total_score = sum(e.score for e in exons)
        total_max = sum(
            sum(col_maxes[e.pssm_start:e.pssm_end]) for e in exons
        )
        score_frac = total_score / total_max if total_max > 0 else 0

        runners.append((total_score, score_frac, exons))

    return runners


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

        if tr_type in (_TR_INTRON, _TR_START, _TR_SPLICE_START):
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


def _extend_to_splice_sites(
    exons: List[ExonHit],
    genome: str,
    pssm_scores: List[Dict[str, float]],
    col_maxes: List[float],
    max_extend_aa: int = 15,
) -> List[ExonHit]:
    """Extend exon boundaries to nearby canonical splice sites.

    The core DP may start or end an exon a few codons inside the true
    boundary when the outermost codons score poorly against the PSSM.
    This walks each boundary outward (in-frame) looking for a canonical
    splice acceptor (5') or donor (3') and extends the exon to include
    the additional codons.
    """
    if not exons:
        return exons

    G = len(genome)
    N = len(pssm_scores)
    extended: List[ExonHit] = []

    for exon in exons:
        new_pssm_start = exon.pssm_start
        new_pssm_end = exon.pssm_end
        new_genome_start = exon.genome_start
        new_genome_end = exon.genome_end
        extra_score = 0.0
        extra_aa_front: List[str] = []
        extra_aa_back: List[str] = []

        # --- 5' extension: look for acceptor upstream ----------------------
        has_canonical_acceptor = False
        if new_genome_start >= 2:
            if genome[new_genome_start - 2:new_genome_start] == "AG":
                has_canonical_acceptor = True

        if not has_canonical_acceptor and new_pssm_start > 0:
            best_ext_start_g = new_genome_start
            best_ext_start_p = new_pssm_start
            best_ext_score = 0.0
            best_ext_aas: List[str] = []
            best_ext_acc_score = -1.0

            candidate_g = new_genome_start
            candidate_p = new_pssm_start
            running_score = 0.0
            running_aas: List[str] = []

            for _step in range(1, max_extend_aa + 1):
                next_g = candidate_g - 3
                next_p = candidate_p - 1
                if next_g < 0 or next_p < 0:
                    break

                codon = genome[next_g:next_g + 3]
                aa = CODON_TABLE.get(codon, "X")
                if aa == "X" or aa == "*":
                    break

                ms = pssm_scores[next_p].get(aa, 0.0)
                running_score += ms
                running_aas.insert(0, aa)
                candidate_g = next_g
                candidate_p = next_p

                if candidate_g >= 2:
                    di = genome[candidate_g - 2:candidate_g]
                    if di in ACCEPTOR_SCORES:
                        acc_sc = ACCEPTOR_SCORES[di]
                        if acc_sc > best_ext_acc_score:
                            best_ext_start_g = candidate_g
                            best_ext_start_p = candidate_p
                            best_ext_score = running_score
                            best_ext_aas = list(running_aas)
                            best_ext_acc_score = acc_sc
                        if di == "AG":
                            break

            if best_ext_start_g < new_genome_start:
                new_genome_start = best_ext_start_g
                new_pssm_start = best_ext_start_p
                extra_score += best_ext_score
                extra_aa_front = best_ext_aas

        # --- 3' extension: look for donor downstream -----------------------
        has_canonical_donor = False
        if new_genome_end + 1 < G:
            if genome[new_genome_end:new_genome_end + 2] == "GT":
                has_canonical_donor = True

        if not has_canonical_donor and new_pssm_end < N:
            best_ext_end_g = new_genome_end
            best_ext_end_p = new_pssm_end
            best_ext_score_back = 0.0
            best_ext_aas_back: List[str] = []
            best_ext_don_score = -1.0

            candidate_g = new_genome_end
            candidate_p = new_pssm_end
            running_score = 0.0
            running_aas_back: List[str] = []

            for _step in range(1, max_extend_aa + 1):
                next_g = candidate_g + 3
                next_p = candidate_p + 1
                if next_g > G or next_p > N:
                    break
                if candidate_p >= N:
                    break

                codon = genome[candidate_g:candidate_g + 3]
                aa = CODON_TABLE.get(codon, "X")
                if aa == "X" or aa == "*":
                    break

                ms = pssm_scores[candidate_p].get(aa, 0.0)
                running_score += ms
                running_aas_back.append(aa)
                candidate_g = next_g
                candidate_p = next_p

                if candidate_g + 1 < G:
                    di = genome[candidate_g:candidate_g + 2]
                    if di in DONOR_SCORES:
                        don_sc = DONOR_SCORES[di]
                        if don_sc > best_ext_don_score:
                            best_ext_end_g = candidate_g
                            best_ext_end_p = candidate_p
                            best_ext_score_back = running_score
                            best_ext_aas_back = list(running_aas_back)
                            best_ext_don_score = don_sc
                        if di == "GT":
                            break

            if best_ext_end_g > new_genome_end:
                new_genome_end = best_ext_end_g
                new_pssm_end = best_ext_end_p
                extra_score += best_ext_score_back
                extra_aa_back = best_ext_aas_back

        # Build the extended exon
        if new_genome_start != exon.genome_start or new_genome_end != exon.genome_end:
            extended.append(ExonHit(
                pssm_start=new_pssm_start,
                pssm_end=new_pssm_end,
                genome_start=new_genome_start,
                genome_end=new_genome_end,
                frame=new_genome_start % 3,
                score=exon.score + extra_score,
                aa_seq="".join(extra_aa_front) + exon.aa_seq + "".join(extra_aa_back),
            ))
        else:
            extended.append(exon)

    return extended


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

    # Pre-translate all codons once for all 3 frames
    codon_aa_all = [""] * G
    for j in range(G - 2):
        codon_aa_all[j] = CODON_TABLE.get(genome[j:j + 3], "")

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
                    aa = codon_aa_all[j + ci * 3]
                    if aa:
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

    # Log the PSSM matrix
    log_output.append("PSSM matrix (col_index: {AA: score, ...} | max):")
    for ci, col in enumerate(ref_cols):
        col_dict = pssm_scores[ci]
        if not col_dict:
            log_output.append(f"  col {col}: (empty)")
            continue
        # Show only AAs with scores above -2 to keep it readable
        entries = sorted(
            ((aa, sc) for aa, sc in col_dict.items() if sc > -2.0),
            key=lambda x: -x[1],
        )
        entry_str = ", ".join(f"{aa}:{sc:+.1f}" for aa, sc in entries)
        log_output.append(f"  col {col}: {{{entry_str}}} | max={col_maxes[ci]:.1f}")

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

    # Track DP data from the best-scoring region for runner-up analysis
    best_region_score = _NEG_INF
    best_region_data = None  # (sub_genome, a_scores, a_tb, r_start)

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

        if score > best_region_score:
            best_region_score = score
            best_region_data = (sub_genome, a_scores, a_tb, r_start)

        path_list = _traceback(bi, bj, a_tb)
        exons = _extract_exons(path_list, sub_genome, pssm_scores, min_exon_aa)
        exons = _extend_to_splice_sites(exons, sub_genome, pssm_scores, col_maxes)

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

    # Find and log the next 2 highest-scoring non-substring candidates
    if best_region_data is not None:
        sub_genome, a_scores, a_tb, r_start = best_region_data
        # Adjust best exon coords back to sub_genome-relative for comparison
        best_exons_relative = [
            ExonHit(
                pssm_start=e.pssm_start,
                pssm_end=e.pssm_end,
                genome_start=e.genome_start - r_start,
                genome_end=e.genome_end - r_start,
                frame=e.frame,
                score=e.score,
                aa_seq=e.aa_seq,
            )
            for e in all_exons
        ]
        runners = _find_runner_ups(
            a_scores, a_tb, sub_genome, pssm_scores, col_maxes,
            best_exons_relative, min_exon_aa, score_threshold,
            n_runners=2,
        )
        if runners:
            log_output.append(f"Runner-up candidates ({len(runners)}):")
            for ri, (r_score, r_frac, r_exons) in enumerate(runners, 1):
                log_output.append(
                    f"  Runner-up #{ri}: total_score={r_score:.1f} "
                    f"({r_frac:.1%} of max), {len(r_exons)} exon(s)"
                )
                for exon in r_exons:
                    exon_max = sum(col_maxes[exon.pssm_start:exon.pssm_end])
                    efrac = exon.score / exon_max if exon_max > 0 else 0
                    # Translate genome coords back to global
                    g_start_global = exon.genome_start + r_start
                    g_end_global = exon.genome_end + r_start
                    log_output.append(
                        f"    Exon: pssm={exon.pssm_start}-{exon.pssm_end} "
                        f"({exon.pssm_end - exon.pssm_start} AA) "
                        f"frame={exon.frame} "
                        f"score={exon.score:.1f}/{exon_max:.1f} ({efrac:.1%}) "
                        f"genome_nt={g_start_global}-{g_end_global} "
                        f"AA={exon.aa_seq[:40]}{'...' if len(exon.aa_seq) > 40 else ''}"
                    )
        else:
            log_output.append("Runner-up candidates: none found")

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


def parse_clusters(csv_path: str) -> Dict[str, Dict[str, Tuple[List[str], str]]]:
    gene_clusters: Dict[str, Dict[str, Tuple[List[str], str]]] = defaultdict(dict)
    with open(csv_path) as f:
        lines = f.readlines()
    for line in lines[1:]:
        line = line.strip()
        if not line:
            continue
        fields = line.split(",")
        if len(fields) < 7:
            continue
        gene = fields[0].removesuffix(".gz")
        cluster_key = fields[1]
        nodes_field = fields[6]
        node_tokens = [t.strip() for t in nodes_field.split(";")]
        isoform_type = fields[8].strip() if len(fields) > 8 else ""
        gene_clusters[gene][cluster_key] = (node_tokens, isoform_type)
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
        # Parse FASTA without splitlines() — scan for newlines directly
        pos = 0
        dlen = len(data)
        while pos < dlen:
            # Find header line (starts with '>')
            nl = data.find("\n", pos)
            if nl < 0:
                break
            name = data[pos + 1:nl]  # Skip '>'
            pos = nl + 1
            # Find sequence line
            nl2 = data.find("\n", pos)
            if nl2 < 0:
                scaffolds[name] = data[pos:]
                break
            scaffolds[name] = data[pos:nl2]
            pos = nl2 + 1
    printv(f"Loaded {len(scaffolds)} parent scaffolds.", verbose)
    return scaffolds


# ============================================================================
# Per-gene gap processing (multiprocessing shared state)
# ============================================================================

_worker_genome: Dict[str, str] = {}
_worker_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
_worker_gene_clusters: Dict[str, Dict[str, Tuple[List[str], str]]] = {}


def _init_worker(genome, gff_nodes, gene_clusters):
    """Initialize per-worker shared data (called once per Pool worker)."""
    global _worker_genome, _worker_gff_nodes, _worker_gene_clusters
    _worker_genome = genome
    _worker_gff_nodes = gff_nodes
    _worker_gene_clusters = gene_clusters


def _process_gene_worker(args_tuple):
    """Pool-compatible wrapper that reads shared state from module globals."""
    aa_file, aa_dir, table, score_threshold, min_exon_aa = args_tuple
    return process_gene(
        aa_file, aa_dir, _worker_gene_clusters, _worker_gff_nodes,
        _worker_genome, table, score_threshold, min_exon_aa,
    )


def process_gene(
    aa_file: str,
    aa_dir: str,
    gene_clusters: Dict[str, Dict[str, Tuple[List[str], str]]],
    gff_nodes: Dict[str, Tuple[str, int, int, str]],
    genome: Dict[str, str],
    table: int,
    score_threshold: float,
    min_exon_aa: int,
) -> Tuple[List[str], int, int, List[str], List[Tuple[str, str, str, str, str, float, str, str, str]]]:
    """Process a single gene for gap recovery.

    Returns (log_lines, gaps_examined, hits_found, new_gff_lines, recovered_exons).
    """
    gene = aa_file.removesuffix(".gz")
    full_log: List[str] = []
    new_gff_lines: List[str] = []
    recovered_exons: List[Tuple[str, str, str, str, str, float, str, str, str]] = []  # (gene, header, aa_seq, nt_seq, scaffold_region, score, cluster_key, node_a_name, node_b_name)
    total_gaps = 0
    total_hits = 0

    if gene not in gene_clusters:
        return full_log, 0, 0, new_gff_lines, recovered_exons

    clusters = gene_clusters[gene]
    gene_base = gene.split(".")[0]

    aa_path = path.join(aa_dir, aa_file)
    try:
        entries = list(parse_fasta(aa_path))
    except (ValueError, OSError):
        print(f"[exonfinder] Failed to parse fasta for gene '{aa_file}': {traceback.format_exc()}")
        return full_log, 0, 0, new_gff_lines, recovered_exons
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
                try:
                    frame = int(parts[4])
                except (ValueError, IndexError):
                    print(f"[exonfinder] Could not parse frame from header '{header}' in '{aa_file}': {traceback.format_exc()}")
                    continue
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

    # Two-pass processing: base clusters first, then MXE isoforms.
    # Recovered exon scaffold positions from base clusters are used to
    # narrow MXE search windows so only the modular region is scanned.
    #   base_recovered_gff[cluster_key] -> list of (scaffold, start, end)
    base_recovered_gff: Dict[str, List[Tuple[str, int, int]]] = defaultdict(list)

    # Separate clusters into base and MXE for ordered processing.
    base_clusters = []
    mxe_clusters = []
    for cluster_key, (node_tokens, isoform_type) in sorted(clusters.items()):
        if isoform_type == "N-terminal":
            continue
        if isoform_type == "MXE":
            mxe_clusters.append((cluster_key, node_tokens, isoform_type))
        else:
            base_clusters.append((cluster_key, node_tokens, isoform_type))

    for cluster_key, node_tokens, isoform_type in base_clusters + mxe_clusters:

        cluster_node_fields = {f"NODE_{t}" for t in node_tokens}

        # For MXE clusters, identify the base cluster and modular nodes.
        base_key = None
        modular_node_fields: Set[str] = set()
        if isoform_type == "MXE" and "_" in str(cluster_key):
            base_key = str(cluster_key).rsplit("_", 1)[0]
            base_entry = clusters.get(base_key)
            if base_entry:
                base_tokens, _ = base_entry
                base_node_fields = {f"NODE_{t}" for t in base_tokens}
                modular_node_fields = cluster_node_fields - base_node_fields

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

            # For MXE clusters, skip gaps between two shared (non-modular)
            # nodes -- the base cluster already searched that region.
            if isoform_type == "MXE" and modular_node_fields:
                a_is_modular = node_a["node_field"] in modular_node_fields
                b_is_modular = node_b["node_field"] in modular_node_fields
                if not a_is_modular and not b_is_modular:
                    continue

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

            # For MXE clusters, narrow the search window using recovered
            # exons from the base cluster.  When a gap flanks a modular
            # node on one side and a shared node on the other, the base
            # cluster may have recovered exons in the shared portion of
            # the gap.  Tighten the boundary to the nearest recovered
            # exon so we only search the modular region.
            if isoform_type == "MXE" and base_key and base_recovered_gff.get(base_key):
                recovered = base_recovered_gff[base_key]
                # Filter to recovered exons on the same scaffold and
                # within the current gap region.
                gap_recovered = [
                    (rs, re) for rscaf, rs, re in recovered
                    if rscaf == scaf_a and rs >= region_start and re <= region_end
                ]
                if gap_recovered:
                    a_is_modular = node_a["node_field"] in modular_node_fields
                    b_is_modular = node_b["node_field"] in modular_node_fields

                    if a_is_modular and not b_is_modular:
                        # Modular node is on the left; tighten from the
                        # right using the leftmost recovered exon.
                        leftmost = min(gap_recovered, key=lambda x: x[0])
                        region_end = leftmost[0] - 1
                    elif b_is_modular and not a_is_modular:
                        # Modular node is on the right; tighten from the
                        # left using the rightmost recovered exon.
                        rightmost = max(gap_recovered, key=lambda x: x[1])
                        region_start = rightmost[1] + 1

                    if region_start >= region_end:
                        continue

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
                # Refine splice boundaries between adjacent exons
                if len(exon_hits) > 1:
                    pssm_for_refine, _ = build_blosum_pssm(this_consensus, ref_cols)
                    exon_hits = refine_exon_boundaries(
                        exon_hits, splice_region, pssm_for_refine,
                    )

                total_hits += len(exon_hits)
                full_log.append(
                    f"  >>> FOUND {len(exon_hits)} exon(s)")

                # Build header template from node_a
                parts_a = node_a["header"].split("|")
                # parts: gene|clan|genome|NODE_xxx|frame|count[|coords|strand]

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

                    # Extract NT sequence for the exon
                    if strand == "+":
                        nt_seq = scaffold_seq[hit_scaffold_start - 1:hit_scaffold_end]
                    else:
                        nt_seq = bio_revcomp(scaffold_seq[hit_scaffold_start - 1:hit_scaffold_end])

                    # Build pipe-delimited header matching existing format
                    frame_val = fr + 1 if strand == "+" else -(fr + 1)
                    dp_name = f"DP_{gene_base}_{hit_id}"
                    exon_header = (
                        f"{parts_a[0]}|{parts_a[1]}|{parts_a[2]}|"
                        f"NODE_{dp_name}|{frame_val}|1|"
                        f"{hit_scaffold_start}-{hit_scaffold_end}|{strand}"
                    )

                    attrs = (
                        f"ID={dp_name};"
                        f"Name={dp_name};"
                        f"Parent={gene_base};"
                        f"Note=dp_recovered,frame={frame_val},"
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

                    region_str = f"{scaf_a}:{hit_scaffold_start}-{hit_scaffold_end}({strand})"
                    recovered_exons.append((gene, exon_header, aa, nt_seq, region_str, sc, cluster_key, node_a_name, node_b_name))

                    # Track scaffold positions of recovered exons so MXE
                    # isoform clusters can narrow their search windows.
                    base_recovered_gff[cluster_key].append(
                        (scaf_a, hit_scaffold_start, hit_scaffold_end)
                    )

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
        return False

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
        (gene, input_aa_path, table, score_threshold, min_exon_aa)
        for gene in genes
    ]

    if processes <= 1:
        # Single process: call directly with shared data
        _init_worker(genome, gff_nodes, gene_clusters)
        results = [_process_gene_worker(ga) for ga in gene_args]
    else:
        # Multi process: share large dicts via initializer (not per-task pickle)
        with Pool(
            processes,
            initializer=_init_worker,
            initargs=(genome, gff_nodes, gene_clusters),
        ) as pool:
            results = pool.map(_process_gene_worker, gene_args)

    all_recovered: List[Tuple[str, str, str, str, str, float, str, str, str]] = []

    # Group recovered exons by gene file
    gene_to_recovered: Dict[str, List[Tuple[str, str, str, str, str, float, str, str, str]]] = defaultdict(list)

    for gi, (gene_log, gaps, hits, gff_lines, recovered) in enumerate(results):
        if hits:
            printv(f"  {genes[gi]}: {hits} exon(s) recovered from {gaps} gap(s)", args.verbose)
        all_log.extend(gene_log)
        all_gff_lines.extend(gff_lines)
        all_recovered.extend(recovered)
        for rec in recovered:
            gene_to_recovered[rec[0]].append(rec)
        total_gaps += gaps
        total_hits += hits

    # Register recovered DP nodes in gff_nodes so the genomic sort can
    # look them up alongside original resolve nodes.
    for _gene, exon_header, _aa, _nt, region_str, _score, _ckey, _na, _nb in all_recovered:
        dp_name = exon_header.split("|")[3].replace("NODE_", "")  # e.g. DP_EOG091G0U75_1
        # region_str format: scaffold:start-end(strand)
        colon = region_str.index(":")
        paren = region_str.index("(")
        scaffold = region_str[:colon]
        coords = region_str[colon + 1:paren]
        strand = region_str[paren + 1:paren + 2]
        r_start, r_end = coords.split("-")
        gff_nodes[dp_name] = (scaffold, int(r_start), int(r_end), strand)

    # Insert recovered seqs into MSAs and realign, or copy through
    # Track headers kicked by column_cull (too short after culling)
    kicked_headers: set = set()
    compress = getattr(args, "compress", "")
    input_nt_path = str(input_folder / "nt")
    tmpdir = get_temp_dir()

    for aa_file in genes:
        src_aa = path.join(input_aa_path, aa_file)
        dst_aa = path.join(out_aa_path, aa_file)

        gene_key = aa_file.removesuffix(".gz")
        if gene_key not in gene_to_recovered:
            copy(src_aa, dst_aa)
            # Copy NT too
            nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
            src_nt = path.join(input_nt_path, nt_file)
            dst_nt = path.join(out_nt_path, nt_file)
            if path.exists(src_nt):
                copy(src_nt, dst_nt)
            continue

        recovered = gene_to_recovered[gene_key]
        printv(f"  Realigning {aa_file} with {len(recovered)} new seq(s)...", args.verbose)

        # Read existing AA MSA, split refs (keep aligned) and candidates (strip gaps)
        try:
            existing = list(parse_fasta(src_aa))
        except (ValueError, OSError):
            print(f"[exonfinder] Failed to parse fasta '{src_aa}' for gene '{aa_file}': {traceback.format_exc()}")
            continue
        refs_aa = []
        cands_aa = []
        for header, seq in existing:
            if isinstance(header, int):
                header = str(header)
            if header.endswith("."):
                # Refs keep their original alignment for hmmalign --mapali
                refs_aa.append((header, seq))
            else:
                cands_aa.append((header, seq.replace("-", "").replace(".", "")))

        # Add new recovered AA seqs (already ungapped)
        for _gene, exon_header, aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
            cands_aa.append((exon_header, aa_seq))

        # Realign with hmmalign --mapali (refs stay aligned, cands get aligned to them)
        target_dict = {}
        aligned = list(hmm_align.align(cands_aa, refs_aa, tmpdir, target_dict))

        # Build ungapped NT lookup for column cull splice detection
        nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
        src_nt = path.join(input_nt_path, nt_file)
        dst_nt = path.join(out_nt_path, nt_file)

        cull_nt_seqs = {}
        if path.exists(src_nt):
            try:
                for header, seq in parse_fasta(src_nt):
                    if isinstance(header, int):
                        header = str(header)
                    cull_nt_seqs[header] = seq.replace("-", "").replace(".", "")
            except (ValueError, OSError):
                print(f"[exonfinder] Failed to parse NT fasta '{src_nt}' for gene '{aa_file}': {traceback.format_exc()}")

        # Add new NT seqs to the lookup
        for _gene, exon_header, _aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
            cull_nt_seqs[exon_header] = nt_seq

        # Run column cull on the aligned output
        culled_records, nt_cull_map, _gff_cull_map, _gff_intron_map, _exon_split_map = (
            column_cull.cull_columns(
                aligned,
                nt_seqs=cull_nt_seqs,
                debug=getattr(args, "debug", 0) or 0,
            )
        )
        
        # Detect recovered headers that were kicked by column_cull
        culled_header_set = {h for h, _ in culled_records}
        for rec in recovered:
            if rec[1] not in culled_header_set:
                kicked_headers.add(rec[1])

        # Sort candidates by genomic position, matching reporter ordering.
        # Look up coordinates from gff_nodes using the node name from the header.
        def _genomic_sort_key(record):
            header = record[0]
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            # Strip NODE_ prefix; keep full name (e.g. 48796_2&&48797) for GFF lookup
            node_name = node_field.replace("NODE_", "")
            gff_entry = gff_nodes.get(node_name)
            if gff_entry:
                parent, start, end, _ = gff_entry
            else:
                parent = ""
                start = end = 0
            # Node int tiebreaker (matches reporter get_primary_node_int)
            primary = node_name.split("&&")[0].split("_")[0]
            try:
                node_int = int(primary)
            except (ValueError, TypeError):
                node_int = 0
            return (parent, start, end, node_int, node_field)

        refs_out = [(h, s.upper()) for h, s in culled_records if h.endswith(".")]
        cands_out = [(h, s.upper()) for h, s in culled_records if not h.endswith(".")]
        cands_out.sort(key=_genomic_sort_key)
        culled_records = refs_out + cands_out

        # Write culled AA
        write_fasta(dst_aa, culled_records, compress)

        # Align NT to the culled AA alignment via codon_map_nt.
        # Apply codon drops from column_cull first so the ungapped NT
        # length matches the culled AA residue count.
        if cull_nt_seqs:
            nt_input = []
            for header, _ in culled_records:
                if header.endswith(".") or header not in cull_nt_seqs:
                    continue
                nt_seq = cull_nt_seqs[header]
                drops = nt_cull_map.get(header)
                if drops:
                    codons = [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]
                    for idx in sorted(set(drops), reverse=True):
                        if 0 <= idx < len(codons):
                            codons.pop(idx)
                    nt_seq = "".join(codons)
                nt_input.append((header, nt_seq.upper()))
            if nt_input:
                tmp_nt = path.join(tmpdir, "exonfinder_nt_ungapped.fa")
                write_fasta(tmp_nt, nt_input, False)
                codon_map_nt.align_nt(
                    dst_aa, tmp_nt, dst_nt, table, args.verbose, compress,
                )

    # Remove entries kicked by column_cull from GFF and recovered lists
    if kicked_headers:
        # all_gff_lines and all_recovered are parallel (1:1), filter together
        filtered_gff = []
        filtered_recovered = []
        for gff_line, rec in zip(all_gff_lines, all_recovered):
            if rec[1] not in kicked_headers:
                filtered_gff.append(gff_line)
                filtered_recovered.append(rec)
        printv(
            f"  Column cull removed {len(all_recovered) - len(filtered_recovered)} "
            f"recovered sequence(s) (too short after culling).",
            args.verbose,
        )
        all_gff_lines = filtered_gff
        all_recovered = filtered_recovered

    # Write debug log
    log_path = path.join(output_folder, "exonfinder.log")
    with open(log_path, "w") as f:
        f.write("\n".join(all_log))

    # Write recovered exons summary
    recovered_log_path = path.join(output_folder, "exonfinder_recovered.log")
    with open(recovered_log_path, "w") as f:
        f.write(f"# ExonFinder recovered exons: {len(all_recovered)}\n")
        f.write(f"# Gene\tHeader\tScaffold_Region\tScore\tAA_Sequence\tNT_Sequence\n")
        for gene_name, header, aa_seq, nt_seq, region, score, _ckey, _na, _nb in all_recovered:
            f.write(f"{gene_name}\t{header}\t{region}\t{score:.1f}\t{aa_seq}\t{nt_seq}\n")

    # Rebuild cluster CSV with recovered DP nodes inserted into their clusters.
    # Build a lookup: (gene_file, base_cluster_key) -> [(dp_node, after_node, before_node), ...]
    # where after_node/before_node are the flanking nodes that define the gap.
    # Hits found on base clusters are propagated to isoform sub-clusters
    # that share both flanking nodes.
    cluster_insertions: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)
    for _gene, exon_header, _aa, _nt, _region, _score, cluster_key, node_a_name, node_b_name in all_recovered:
        dp_node_field = exon_header.split("|")[3]
        dp_node_stripped = dp_node_field.replace("NODE_", "")
        cluster_insertions[(_gene, cluster_key)].append((dp_node_stripped, node_a_name, node_b_name))

    def _apply_insertions(node_tokens, insertions):
        """Insert DP nodes into a node list between their flanking nodes.

        Each insertion is (dp_node, after_node, before_node).  The DP node
        is placed right after after_node.
        """
        for dp_node, after_node, _before_node in insertions:
            inserted = False
            for ni, token in enumerate(node_tokens):
                if token == after_node or token.split("_")[0] == after_node.split("_")[0]:
                    node_tokens.insert(ni + 1, dp_node)
                    inserted = True
                    break
            if not inserted:
                node_tokens.append(dp_node)
        return node_tokens

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    if path.exists(cluster_csv_path):
        with open(cluster_csv_path) as fp:
            csv_lines = fp.readlines()

        with open(csv_out, "w") as fp:
            # Write header line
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

                # For N-terminal isoform clusters (e.g. 19_1), look up
                # insertions from their base cluster (e.g. 19) and
                # propagate hits where both flanking nodes are present.
                # MXE isoforms combine their own hits with base-cluster
                # hits from shared regions; _apply_insertions only
                # inserts nodes whose flanking nodes are present in the
                # cluster's node list, so modular-region hits from the
                # base cluster are naturally excluded.
                iso_type = fields[8].strip() if len(fields) > 8 else ""
                if iso_type == "N-terminal" and "_" in c_key:
                    base_key = c_key.rsplit("_", 1)[0]
                    insertions = cluster_insertions.get((gene_file, base_key))
                elif iso_type == "MXE" and "_" in c_key:
                    base_key = c_key.rsplit("_", 1)[0]
                    own = cluster_insertions.get((gene_file, c_key), [])
                    from_base = cluster_insertions.get((gene_file, base_key), [])
                    # Only propagate base-cluster hits where both flanking
                    # nodes exist in the MXE cluster's node list; this
                    # excludes modular-region hits whose flanking nodes
                    # belong to the other module.
                    if from_base:
                        mxe_node_set = {t.strip() for t in fields[6].split(";") if t.strip()}
                        from_base = [
                            (dp, a, b) for dp, a, b in from_base
                            if a in mxe_node_set and b in mxe_node_set
                        ]
                    insertions = own + from_base if (own or from_base) else None
                else:
                    insertions = cluster_insertions.get((gene_file, c_key))

                if not insertions:
                    fp.write(line)
                    continue

                node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                node_tokens = _apply_insertions(node_tokens, insertions)

                fields[6] = "; ".join(node_tokens)
                fields[2] = str(len(node_tokens))
                fp.write(",".join(fields) + "\n")

    # Write output GFF — merge existing resolve lines and new exonfinder
    # lines in genomic order, grouped per scaffold with ##sequence-region
    # headers preceding their scaffold's data lines.
    if resolve_gff_path and path.exists(resolve_gff_path):
        with open(resolve_gff_path) as fp:
            raw_lines = [line.rstrip("\n") for line in fp]

        # Separate version header, sequence-region tags, and data lines
        version_line = ""
        seq_region_lines: Dict[str, str] = {}
        data_lines = []
        for line in raw_lines:
            if line.startswith("##gff-version"):
                version_line = line
            elif line.startswith("##sequence-region"):
                # Format: ##sequence-region scaffold start end
                parts = line.split()
                if len(parts) >= 2:
                    seq_region_lines[parts[1]] = line
            elif line and not line.startswith("#"):
                data_lines.append(line)

        # Add new exonfinder GFF lines
        data_lines.extend(all_gff_lines)

        # Sort all data lines by (scaffold, start, end) for genomic order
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

        # Group data lines by scaffold, emit ##sequence-region before each group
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
