"""Exon recovery via PSSM-to-genome DP alignment.

Thin Python wrapper around the Rust exon_dp binary. All heavy lifting
(RocksDB genome loading, GFF/cluster parsing, FASTA reading, PSSM-DP
alignment) happens in Rust. Python handles only:
  - Calling the Rust binary via subprocess
  - Post-processing with hmm_align / column_cull / codon_map_nt
  - Writing output files (FASTA, GFF, CSV, logs)
"""
from __future__ import annotations

from multiprocessing import Pool
from time import time
import traceback
from collections import defaultdict
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy, rmtree
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from sapphyre_tools import exon_dp

from ..aligner import codon_map_nt, hmm_align
from ..utils import column_cull
from ..utils.common import is_genome_by_flag
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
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


def _build_column_pssm(ref_aas: List[str]) -> Tuple[Dict[str, float], float]:
    """Build a BLOSUM62-weighted PSSM score vector for one alignment column.

    For each candidate residue, the score is the sum of BLOSUM62(candidate, ref_i)
    weighted by the frequency of ref_i at this column.  This is equivalent to
    the log-odds PSSM that build_blosum_pssm constructed in the old Rust DP.

    Returns (score_dict, max_score) where score_dict maps AA -> score and
    max_score is the best achievable score at this column.
    """
    if not ref_aas:
        return {}, 0.0

    # Count ref residue frequencies
    counts: Dict[str, int] = {}
    for r in ref_aas:
        ru = r.upper()
        if ru in _BLOSUM62:
            counts[ru] = counts.get(ru, 0) + 1
    total = sum(counts.values())
    if total == 0:
        return {}, 0.0

    # For each possible query AA, compute weighted BLOSUM score
    scores: Dict[str, float] = {}
    for query_aa in _BLOSUM62:
        row = _BLOSUM62[query_aa]
        s = 0.0
        for ref_aa, cnt in counts.items():
            s += row.get(ref_aa, -4.0) * cnt
        scores[query_aa] = s / total

    max_score = max(scores.values()) if scores else 0.0
    return scores, max_score


def _score_candidates_pssm(
    seq: str,
    ref_seqs: List[str],
    data_cols: set,
) -> Tuple[float, float, int]:
    """Score a candidate sequence against refs using per-column PSSM.

    For each ref-data column where the candidate has a residue, build
    a BLOSUM-weighted PSSM from the refs and score the candidate.
    Sum candidate scores and max possible scores across all columns.

    Returns (cand_total, max_total, scored_cols).
    """
    cand_total = 0.0
    max_total = 0.0
    scored_cols = 0

    for col in data_cols:
        if col >= len(seq) or seq[col] in "-.":
            continue
        ref_aas = [
            s[col] for s in ref_seqs
            if col < len(s) and s[col] not in "-."
        ]
        if not ref_aas:
            continue
        pssm, col_max = _build_column_pssm(ref_aas)
        if not pssm or col_max <= 0:
            continue
        q = seq[col].upper()
        cand_score = pssm.get(q, -4.0)
        cand_total += cand_score
        max_total += col_max
        scored_cols += 1

    return cand_total, max_total, scored_cols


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


# Module-level globals set by init_pool_worker for multiprocessing Pool
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""


def init_pool_worker(gff_nodes, tmpdir):
    global pool_gff_nodes, pool_tmpdir
    pool_gff_nodes = gff_nodes
    pool_tmpdir = tmpdir


def genomic_sort_key(record, gff_nodes):
    header = record[0]
    fields = header.split("|")
    node_field = fields[3] if len(fields) > 3 else ""
    node_name = node_field.replace("NODE_", "")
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


def post_process_gene(job: GeneJob) -> Tuple[Set[str], Set[str], List[Tuple], List[Tuple], List[str]]:
    """Process a single gene: hmm_align, column_cull, codon_map_nt.

    Returns (kicked_headers, kicked_nodes, surviving_flank_hits, surviving_gap_hits, rejection_log).
    """
    gff_nodes = pool_gff_nodes
    tmpdir = pool_tmpdir

    aa_file = job.aa_file
    nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
    src_aa = path.join(job.input_aa_path, aa_file)
    dst_aa = path.join(job.out_aa_path, aa_file)
    src_nt = path.join(job.input_nt_path, nt_file)
    dst_nt = path.join(job.out_nt_path, nt_file)

    # No recovered exons, flank hits, or gap hits -- just copy
    if job.recovered is None and job.flank_hits is None and job.gap_hits is None:
        copy(src_aa, dst_aa)
        if path.exists(src_nt):
            copy(src_nt, dst_nt)
        return set(), set(), [], [], []

    recovered = job.recovered or []
    flank_hits = job.flank_hits or []
    gap_hits = job.gap_hits or []
    rejection_log: List[str] = []

    try:
        existing = list(parse_fasta_str(src_aa))
    except (ValueError, OSError):
        print(f"[exonfinder] Failed to parse fasta '{src_aa}': {traceback.format_exc()}")
        return set(), set(), []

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

    # Build a map from gap header -> (gap_start, gap_end, full_tuple)
    # Build a map from gap header -> list of (gap_start, gap_end, full_tuple).
    # The same ORF can be a candidate for multiple gaps (e.g. different clusters
    # sharing the same genomic search region).  Each gap entry gets its own
    # window check so the ORF is accepted if it passes for ANY of them.
    gap_gap_map: Dict[str, List] = defaultdict(list)
    gap_seen_headers: Set[str] = set()
    for gt in gap_hits:
        gap_header, gap_aa, gap_nt = gt[0], gt[1], gt[2]
        gap_start, gap_end = gt[3], gt[4]
        if gap_header not in gap_seen_headers:
            cands_aa.append((gap_header, gap_aa))
            gap_seen_headers.add(gap_header)
        gap_gap_map[gap_header].append((gap_start, gap_end, gt))

    aligned = list(hmm_align.align(cands_aa, refs_aa, tmpdir))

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

    culled_records, nt_cull_map, _gff_cull_map, _gff_intron_map, _exon_split_map = (
        column_cull.cull_columns(
            aligned,
            nt_seqs=cull_nt_seqs,
            debug=job.debug_level,
            log_dir=job.log_dir,
        )
    )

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
                nf = fields[3].replace("NODE_", "")
                node_to_seq[nf] = s

        filtered_culled = []
        for header, seq in culled_records:
            if header not in flank_gap_map:
                filtered_culled.append((header, seq))
                continue
            gap_start, gap_end, full_tuple = flank_gap_map[header]
            is_leading_cand = full_tuple[5]
            adj_node_name = full_tuple[6]

            # Find the adjacent node's aligned sequence.
            # The adj_node_name might not match exactly (compound nodes,
            # suffixes). Match by base ID and pick the one at the correct
            # edge: for leading flanks, the node with the earliest first
            # residue; for trailing, the one with the latest last residue.
            adj_seq = node_to_seq.get(adj_node_name)
            if adj_seq is None:
                base_id = adj_node_name.split("_")[0]
                best_seq = None
                best_col = None
                for nf, ns in node_to_seq.items():
                    nf_base = nf.split("_")[0].split("&&")[0]
                    # Also check if base_id appears in a compound node
                    nf_parts = set()
                    for part in nf.split("&&"):
                        nf_parts.add(part.split("_")[0])
                    if base_id != nf_base and base_id not in nf_parts:
                        continue
                    # Find first/last residue col
                    first_col = -1
                    last_col = -1
                    for col in range(len(ns)):
                        if ns[col] not in "-.":
                            if first_col == -1:
                                first_col = col
                            last_col = col
                    if first_col == -1:
                        continue
                    if is_leading_cand:
                        # Want the node with the earliest start
                        if best_col is None or first_col < best_col:
                            best_col = first_col
                            best_seq = ns
                    else:
                        # Want the node with the latest end
                        if best_col is None or last_col > best_col:
                            best_col = last_col
                            best_seq = ns
                adj_seq = best_seq
            if adj_seq is None:
                continue

            # Find the adj node's first and last residue columns
            adj_first = -1
            adj_last = -1
            for col in range(len(adj_seq)):
                if adj_seq[col] not in "-.":
                    if adj_first == -1:
                        adj_first = col
                    adj_last = col
            if adj_first == -1:
                continue

            # Define the gap window from the adj node's edge
            if is_leading_cand:
                win_start = 0
                win_end = adj_first
            else:
                win_start = adj_last + 1
                win_end = aln_len

            if win_end <= win_start:
                continue

            # Find ref-data columns within the window (where >=30% of refs
            # have a residue = expected data)
            ref_data_cols = set()
            if n_refs > 0:
                for col in range(win_start, win_end):
                    data_count = sum(
                        1 for s in ref_seqs_culled
                        if col < len(s) and s[col] not in "-."
                    )
                    if data_count / n_refs >= 0.3:
                        ref_data_cols.add(col)

            # Count candidate residues at ref-data columns
            gap_residues = sum(
                1 for col in ref_data_cols
                if col < len(seq) and seq[col] not in "-."
            )
            if gap_residues < 10:
                continue

            # Score using BLOSUM-weighted PSSM
            cand_total, max_total, scored_cols = _score_candidates_pssm(
                seq, ref_seqs_culled, ref_data_cols
            )
            blosum_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

            if blosum_pct < 20.0:
                tag = header.split("|")[3].replace("NODE_", "") if len(header.split("|")) > 3 else header
                cand_info = full_tuple[7]
                region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
                direction = "leading" if is_leading_cand else "trailing"
                rejection_log.append(
                    f"REJECTED {tag}: blosum={blosum_pct:.1f}% < 20% "
                    f"({direction}, adj_node={adj_node_name}, region={region}, "
                    f"gap_residues={gap_residues}, scored_cols={scored_cols})"
                )
                continue

            filtered_culled.append((header, seq))

            # Culled AA: the aligned sequence with gaps stripped
            culled_aa = seq.replace("-", "").replace(".", "")

            # Culled NT: apply codon drops from nt_cull_map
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

            # Compute culled genomic coordinates.
            orig_aa_len = len(cand["aa_seq"])
            kept_indices = sorted(set(range(orig_aa_len)) - drops)

            if kept_indices:
                left_trim_codons = kept_indices[0]
                right_trim_codons = orig_aa_len - 1 - kept_indices[-1]
            else:
                left_trim_codons = 0
                right_trim_codons = 0

            strand = cand["strand"]
            orig_start = cand["hit_start"]
            orig_end = cand["hit_end"]

            if strand == "-":
                culled_start = orig_start + right_trim_codons * 3
                culled_end = orig_end - left_trim_codons * 3
            else:
                culled_start = orig_start + left_trim_codons * 3
                culled_end = orig_end - right_trim_codons * 3

            if culled_start > culled_end:
                culled_start, culled_end = orig_start, orig_end

            # Build an updated tuple with culled coords and sequences
            updated_cand = dict(cand)
            updated_cand["hit_start"] = culled_start
            updated_cand["hit_end"] = culled_end
            updated_cand["blosum_score"] = blosum_pct
            updated_cand["gap_residues"] = gap_residues
            updated_tuple = (
                full_tuple[0], culled_aa, culled_nt,
                full_tuple[3], full_tuple[4], full_tuple[5],
                full_tuple[6], updated_cand,
            )
            surviving_flanks.append(updated_tuple)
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
                nf = fields[3].replace("NODE_", "")
                gap_node_to_seq[nf] = s

        def _find_node_seq(name, node_map):
            s = node_map.get(name)
            if s is not None:
                return s
            base = name.split("_")[0].split("&&")[0]
            for nf, ns in node_map.items():
                nf_base = nf.split("_")[0].split("&&")[0]
                parts = set()
                for part in nf.split("&&"):
                    parts.add(part.split("_")[0])
                if base == nf_base or base in parts:
                    return ns
            return None

        # Phase 1: score all gap candidates, collect passing ones per cluster.
        # The same ORF can be a candidate for multiple gaps (different clusters
        # sharing the same genomic search region).  We try each gap entry and
        # accept under the best-scoring one.
        filtered_culled = []
        # pending_by_cluster: {cluster_key: [(blosum_pct, header, seq, data_cols, full_tuple, gap_residues)]}
        pending_by_cluster = defaultdict(list)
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

                if seq_a is None or seq_b is None:
                    win_start = gap_start
                    win_end = min(gap_end, aln_len)
                else:
                    a_last = -1
                    for col in range(len(seq_a)):
                        if seq_a[col] not in "-.":
                            a_last = col
                    b_first = -1
                    for col in range(len(seq_b)):
                        if seq_b[col] not in "-.":
                            b_first = col
                            break
                    if a_last == -1 or b_first == -1 or b_first <= a_last:
                        win_start = gap_start
                        win_end = min(gap_end, aln_len)
                    else:
                        win_start = a_last + 1
                        win_end = b_first

                tag = header.split("|")[3].replace("NODE_", "") if len(header.split("|")) > 3 else header
                cand_info = full_tuple[7]
                region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
                cluster = cand_info.get("cluster_key", "?")

                if win_end <= win_start:
                    all_rejected_reasons.append(
                        f"REJECTED {tag}: empty gap window (win={win_start}-{win_end}) "
                        f"(cluster={cluster}, between={node_a_name}+{node_b_name}, region={region})"
                    )
                    continue

                ref_data_cols = set()
                if n_refs > 0:
                    for col in range(win_start, win_end):
                        data_count = sum(
                            1 for s in ref_seqs_culled
                            if col < len(s) and s[col] not in "-."
                        )
                        if data_count / n_refs >= 0.3:
                            ref_data_cols.add(col)

                gap_residues = sum(
                    1 for col in ref_data_cols
                    if col < len(seq) and seq[col] not in "-."
                )
                if gap_residues < 10:
                    all_rejected_reasons.append(
                        f"REJECTED {tag}: gap_residues={gap_residues} < 10 "
                        f"(cluster={cluster}, between={node_a_name}+{node_b_name}, region={region}, "
                        f"win={win_start}-{win_end}, ref_data_cols={len(ref_data_cols)})"
                    )
                    continue

                cand_total, max_total, scored_cols = _score_candidates_pssm(
                    seq, ref_seqs_culled, ref_data_cols
                )
                blosum_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

                if blosum_pct < 20.0:
                    all_rejected_reasons.append(
                        f"REJECTED {tag}: blosum={blosum_pct:.1f}% < 20% "
                        f"(cluster={cluster}, between={node_a_name}+{node_b_name}, region={region}, "
                        f"gap_residues={gap_residues}, scored_cols={scored_cols})"
                    )
                    continue

                # This gap entry passed.  Keep the best-scoring one.
                data_cols = {i for i, ch in enumerate(seq) if ch not in "-."}
                cluster_key = cand_info.get("cluster_key", "?")
                if best_result is None or blosum_pct > best_result[0]:
                    best_result = (blosum_pct, gap_residues, full_tuple, data_cols, cluster_key)

            if best_result is not None:
                blosum_pct, gap_residues, full_tuple, data_cols, cluster_key = best_result
                pending_by_cluster[cluster_key].append(
                    (blosum_pct, header, seq, data_cols, full_tuple, gap_residues)
                )
            else:
                # All gap entries rejected; log all reasons
                rejection_log.extend(all_rejected_reasons)

        # Phase 2: per-cluster greedy dedup on MSA data columns.
        # Within each cluster, sort candidates by BLOSUM score descending.
        # Accept greedily; reject any candidate whose MSA data columns
        # overlap the already-claimed set by more than 8 columns.
        # This mirrors the dedup in exon_dp.rs (solve_gap_dp) which
        # prevents multiple ORFs from the same protein position (e.g.
        # paralog/pseudogene fragments in a tandem array) from all
        # being accepted.  Candidates from different protein positions
        # (different MSA columns) within the same gap pass through.
        _GAP_DEDUP_MAX_OVERLAP = 8
        accepted_candidates = []
        for cluster_key, cands in pending_by_cluster.items():
            cands.sort(key=lambda c: -c[0])  # descending BLOSUM
            claimed_cols = set()
            for blosum_pct, header, seq, data_cols, full_tuple, gap_residues in cands:
                overlap = len(data_cols & claimed_cols)
                if overlap > _GAP_DEDUP_MAX_OVERLAP:
                    tag = header.split("|")[3].replace("NODE_", "") if len(header.split("|")) > 3 else header
                    cand_info = full_tuple[7]
                    region = f"{cand_info['scaffold']}:{cand_info['hit_start']}-{cand_info['hit_end']}({cand_info['strand']})"
                    rejection_log.append(
                        f"REJECTED {tag}: dedup_overlap ({overlap} cols) "
                        f"(cluster={cluster_key}, region={region}, "
                        f"blosum={blosum_pct:.1f}%, gap_residues={gap_residues})"
                    )
                    continue
                claimed_cols.update(data_cols)
                accepted_candidates.append(
                    (header, seq, full_tuple, blosum_pct, gap_residues)
                )

        # Phase 3: build culled outputs and surviving_gaps from accepted candidates.
        for header, seq, full_tuple, blosum_pct, gap_residues in accepted_candidates:
            filtered_culled.append((header, seq))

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

            orig_aa_len = len(cand["aa_seq"])
            kept_indices = sorted(set(range(orig_aa_len)) - drops)
            if kept_indices:
                left_trim_codons = kept_indices[0]
                right_trim_codons = orig_aa_len - 1 - kept_indices[-1]
            else:
                left_trim_codons = 0
                right_trim_codons = 0

            strand = cand["strand"]
            orig_start = cand["hit_start"]
            orig_end = cand["hit_end"]
            if strand == "-":
                culled_start = orig_start + right_trim_codons * 3
                culled_end = orig_end - left_trim_codons * 3
            else:
                culled_start = orig_start + left_trim_codons * 3
                culled_end = orig_end - right_trim_codons * 3
            if culled_start > culled_end:
                culled_start, culled_end = orig_start, orig_end

            updated_cand = dict(cand)
            updated_cand["hit_start"] = culled_start
            updated_cand["hit_end"] = culled_end
            updated_cand["blosum_score"] = blosum_pct
            updated_cand["gap_residues"] = gap_residues
            updated_tuple = (
                full_tuple[0], culled_aa, culled_nt,
                full_tuple[3], full_tuple[4], full_tuple[5],
                full_tuple[6], updated_cand,
            )
            surviving_gaps.append(updated_tuple)
        culled_records = filtered_culled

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
            node_name = node_field.replace("NODE_", "")
            if node_name:
                kicked_nodes.add(node_name)

    refs_out = [(h, s.upper()) for h, s in culled_records if h.endswith(".")]
    cands_out = [(h, s.upper()) for h, s in culled_records if not h.endswith(".")]
    cands_out.sort(key=lambda r: genomic_sort_key(r, gff_nodes))
    culled_records = refs_out + cands_out

    write_fasta(dst_aa, culled_records, job.compress)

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
            safe_name = aa_file.replace("/", "_").replace("\\", "_")
            tmp_nt = path.join(tmpdir, f"exonfinder_nt_{safe_name}")
            write_fasta(tmp_nt, nt_input, False)
            codon_map_nt.align_nt(
                dst_aa, tmp_nt, dst_nt, job.table, job.verbose, job.compress,
            )

    return kicked_headers, kicked_nodes, surviving_flanks, surviving_gaps, rejection_log


def do_folder(folder: str, args, sub_dir: str) -> bool:
    tk = TimeKeeper(KeeperMode.DIRECT)

    is_genome = is_genome_by_flag(folder)
    if not is_genome:
        printv(f"Skipping {folder}: not a genome assembly.", args.verbose)
        return True

    printv(f"ExonFinder processing: {folder}", args.verbose)

    # Resolve input paths
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    input_aa_path = str(input_folder / "aa")

    # Output directory
    output_folder = path.join(folder, "outlier", "exonfinder")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    # Find GFF path (needed for post-processing GFF merge)
    resolve_gff_path = None
    for search_dir in [input_folder, Path(folder, "outlier", "resolve")]:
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
    rust_output = exon_dp(folder, sub_dir)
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

    # Process gap candidate results (internal exons): pass ALL candidates
    # through to post_process_gene via the same hmm_align + column_cull pipeline.
    gene_to_gap: Dict[str, List[Tuple]] = defaultdict(list)
    gap_insertions: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)
    gap_total_hits = 0

    for gi, result in enumerate(rust_output["results"]):
        gene_name = genes[gi] if gi < len(genes) else "?"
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
                header_fields[3] = f"NODE_{gap_tag}"
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            gap_header = "|".join(header_fields)

            cand["_gene_key"] = gene_aa_file.removesuffix(".gz")
            cand["_is_gap"] = True

            gff_nodes[gap_tag] = (
                cand["scaffold"],
                cand["hit_start"],
                cand["hit_end"],
                cand["strand"],
            )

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
                header_fields[3] = f"NODE_{flank_tag}"
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            flank_header = "|".join(header_fields)

            # Stash gene key for later GFF/CSV registration
            cand["_gene_key"] = gene

            # Pre-register in gff_nodes so genomic_sort_key works in post_process_gene.
            # GFF lines and CSV insertions are only created for survivors later.
            gff_nodes[flank_tag] = (
                cand["scaffold"],
                cand["hit_start"],
                cand["hit_end"],
                cand["strand"],
            )

            # Tuple: (header, aa, nt, gap_start, gap_end, is_leading, node_name, cand_dict)
            gene_to_flank[gene_aa_file].append((
                flank_header, cand["aa_seq"], cand["nt_seq"],
                cand["gap_start"], cand["gap_end"],
                cand["is_leading"], cand["node_name"], cand,
            ))
            flank_total_hits += 1

    # Register recovered DP nodes in gff_nodes for genomic sort
    for _gene, exon_header, _aa, _nt, region_str, _score, _ckey, _na, _nb in all_recovered:
        dp_name = exon_header.split("|")[3].replace("NODE_", "")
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
    _log_dir = path.join(folder, "logs") if _debug_level else None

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
        ))

    t_post_start = time()
    if args.processes <= 1:
        init_pool_worker(gff_nodes, tmpdir)
        results = [post_process_gene(job) for job in jobs]
    else:
        chunksize = max(1, len(jobs) // (args.processes * 4))
        with Pool(
            args.processes,
            initializer=init_pool_worker,
            initargs=(gff_nodes, tmpdir),
        ) as pool:
            results = pool.map(post_process_gene, jobs, chunksize=chunksize)
    t_post_end = time()
    print(f"  Post-processing (hmm_align + column_cull + codon_map): {t_post_end - t_post_start:.2f}s ({len(jobs)} genes)")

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

    for gene_kicked, gene_nodes, surviving_flanks, surviving_gaps, gene_rejections in results:
        kicked_headers.update(gene_kicked)
        all_kicked_nodes.update(gene_nodes)
        all_rejections.extend(gene_rejections)

        # Register GFF nodes and lines only for FLANK candidates that survived
        for ft in surviving_flanks:
            flank_survived += 1
            flank_header = ft[0]
            flank_aa = ft[1]
            flank_nt = ft[2]
            gap_start_col = ft[3]
            gap_end_col = ft[4]
            is_leading = ft[5]
            node_name = ft[6]
            cand = ft[7]

            gene_key = cand.get("_gene_key", "")
            direction = "leading" if is_leading else "trailing"

            tmp_tag = flank_header.split("|")[3].replace("NODE_", "") if len(flank_header.split("|")) > 3 else ""
            parts = tmp_tag.split("_")
            gene_base = parts[2] if len(parts) > 2 else ""

            idx = flank_name_counters[gene_key]
            flank_name_counters[gene_key] = idx + 1
            final_tag = f"FLANK_{gene_base}_{idx}"

            all_renames[gene_key][tmp_tag] = final_tag

            header_fields = flank_header.split("|")
            if len(header_fields) > 3:
                header_fields[3] = f"NODE_{final_tag}"
            final_header = "|".join(header_fields)

            gff_nodes[final_tag] = (
                cand["scaffold"],
                cand["hit_start"],
                cand["hit_end"],
                cand["strand"],
            )

            culled_aa_len = (cand["hit_end"] - cand["hit_start"]) // 3
            attrs = (
                f"ID={final_tag};Name={final_tag};Parent={gene_base};"
                f"Note=flank_recovered,frame={cand['frame']},aa_len={culled_aa_len}"
            )
            all_gff_lines.append(
                f"{cand['scaffold']}\tFlankScan\texon\t{cand['hit_start']}\t{cand['hit_end']}"
                f"\t.\t{cand['strand']}\t.\t{attrs}"
            )

            flank_insertions[gene_key].append((final_tag, node_name, is_leading))

            region = f"{cand['scaffold']}:{cand['hit_start']}-{cand['hit_end']}({cand['strand']})"
            cluster = cand.get("cluster_key", "?")
            bscore = cand.get("blosum_score", 0.0)
            gres = cand.get("gap_residues", 0)
            flank_recovered_log.append(
                f"RECOVERED {final_tag} ({direction}) gene={gene_key} "
                f"cluster={cluster} gap_cols={gap_start_col}-{gap_end_col} frame={cand['frame']}\n"
                f"  region={region}\n"
                f"  adj_node={node_name}\n"
                f"  blosum={bscore:.1f}% gap_residues={gres}\n"
                f"  aa={flank_aa}\n"
                f"  nt={flank_nt}"
            )

        # Register GAP candidates that survived
        for gt in surviving_gaps:
            gap_survived += 1
            gap_header = gt[0]
            gap_aa = gt[1]
            gap_nt = gt[2]
            gap_start_col = gt[3]
            gap_end_col = gt[4]
            node_a_name = gt[5]
            node_b_name = gt[6]
            cand = gt[7]

            gene_key = cand.get("_gene_key", "")

            tmp_tag = gap_header.split("|")[3].replace("NODE_", "") if len(gap_header.split("|")) > 3 else ""
            parts = tmp_tag.split("_")
            gene_base = parts[2] if len(parts) > 2 else ""

            idx = gap_name_counters[gene_key]
            gap_name_counters[gene_key] = idx + 1
            final_tag = f"GAP_{gene_base}_{idx}"

            all_renames[gene_key][tmp_tag] = final_tag

            gff_nodes[final_tag] = (
                cand["scaffold"],
                cand["hit_start"],
                cand["hit_end"],
                cand["strand"],
            )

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

            # CSV insertion: gap exons go between node_a and node_b
            gap_insertions[gene_key].append((final_tag, node_a_name, node_b_name, cluster))

            region = f"{cand['scaffold']}:{cand['hit_start']}-{cand['hit_end']}({cand['strand']})"
            bscore = cand.get("blosum_score", 0.0)
            gres = cand.get("gap_residues", 0)
            gap_recovered_log.append(
                f"RECOVERED {final_tag} gene={gene_key} "
                f"cluster={cluster} gap_cols={gap_start_col}-{gap_end_col} frame={cand['frame']}\n"
                f"  region={region}\n"
                f"  between={node_a_name}+{node_b_name}\n"
                f"  blosum={bscore:.1f}% gap_residues={gres}\n"
                f"  aa={gap_aa}\n"
                f"  nt={gap_nt}"
            )

    # Rename temp headers to final names in output FASTA files.
    if all_renames:
        for gene_key, rename_map in all_renames.items():
            if not rename_map:
                continue
            for suffix in ["aa", "nt"]:
                fasta_dir = out_aa_path if suffix == "aa" else out_nt_path
                fname = gene_key.replace(".aa.", f".{suffix}.")
                fpath = path.join(fasta_dir, fname)
                if not path.exists(fpath):
                    # Try .gz
                    fpath_gz = fpath + ".gz"
                    if path.exists(fpath_gz):
                        fpath = fpath_gz
                    else:
                        continue
                try:
                    records = list(parse_fasta(fpath))
                except (ValueError, OSError):
                    continue
                changed = False
                new_records = []
                for header, seq in records:
                    new_header = header
                    for old_tag, new_tag in rename_map.items():
                        if old_tag in header:
                            new_header = header.replace(old_tag, new_tag)
                            changed = True
                            break
                    new_records.append((new_header, seq))
                if changed:
                    compress = "gz" if fpath.endswith(".gz") else ""
                    write_fasta(fpath, new_records, compress)

    # Filter kicked headers from GFF and recovered
    if kicked_headers:
        all_recovered = [r for r in all_recovered if r[1] not in kicked_headers]

        # Build set of kicked node names for GFF line filtering
        kicked_gff_nodes = set()
        for header in kicked_headers:
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            node_name = node_field.replace("NODE_", "")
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
                        node_name = attr[5:].replace("NODE_", "")
                        if node_name in kicked_gff_nodes:
                            skip = True
                            break
                if skip:
                    continue
            filtered_gff.append(line)
        all_gff_lines = filtered_gff

    t_kick_end = time()
    print(f"  Kick filtering: {t_kick_end - t_kick_start:.2f}s ({len(kicked_headers)} kicked headers, {len(all_kicked_nodes)} kicked nodes)")

    # Write logs
    if _debug_level:
        exon_log_dir = path.join(folder, "logs")
        makedirs(exon_log_dir, exist_ok=True)
        with open(path.join(exon_log_dir, "internal_search.log"), "w") as f:
            f.write("\n".join(all_log))
        if flank_log:
            with open(path.join(exon_log_dir, "flanking_search.log"), "w") as f:
                f.write("\n".join(flank_log))

    # Always write flank recovered log
    if flank_recovered_log:
        log_dir = path.join(folder, "logs")
        makedirs(log_dir, exist_ok=True)
        with open(path.join(log_dir, "flanking_recovered.log"), "w") as f:
            f.write(f"# Flanking recovery: {flank_survived}/{flank_total_hits} candidates survived\n\n")
            f.write("\n\n".join(flank_recovered_log))
            f.write("\n")

    # Always write gap recovered log
    if gap_recovered_log:
        log_dir = path.join(folder, "logs")
        makedirs(log_dir, exist_ok=True)
        with open(path.join(log_dir, "internal_recovered.log"), "w") as f:
            f.write(f"# Internal recovery: {gap_survived}/{gap_total_hits} candidates survived\n\n")
            f.write("\n\n".join(gap_recovered_log))
            f.write("\n")

    # Combined summary log (always written)
    log_dir = path.join(folder, "logs")
    makedirs(log_dir, exist_ok=True)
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

    # Always write rejection log
    if all_rejections:
        log_dir = path.join(folder, "logs")
        makedirs(log_dir, exist_ok=True)
        with open(path.join(log_dir, "exonfinder_rejections.log"), "w") as f:
            f.write(f"# ExonFinder rejections: {len(all_rejections)} candidates rejected\n\n")
            f.write("\n".join(all_rejections))
            f.write("\n")

    # Rebuild cluster CSV
    t_csv_start = time()
    cluster_insertions: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)

    # Gap insertions keyed by (gene, cluster_key)
    for gene_key, gap_ins_list in gap_insertions.items():
        gene_stripped = gene_key.removesuffix(".gz")
        for final_tag, node_a, node_b, ck in gap_ins_list:
            cluster_insertions[(gene_stripped, ck)].append((final_tag, node_a, node_b))

    def _node_matches(token, target):
        """Check if a CSV node token matches a target node name.

        Matches exactly, or by base ID (split on first '_'), but only
        when neither side is a compound (&&) node mismatching the
        other.  E.g. '116872_1' matches '116872', but '116872_1&&116873'
        does NOT match '116872', and '116869' does NOT match
        '116869_1&&116869'.
        """
        if token == target:
            return True
        # Compound vs non-compound: never match by base alone.
        if ("&&" in token) != ("&&" in target):
            return False
        return token.split("_")[0] == target.split("_")[0]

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

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    if path.exists(cluster_csv_path):
        with open(cluster_csv_path) as fp:
            csv_lines = fp.readlines()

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
                    base_key = c_key.rsplit("_", 1)[0]
                    base_ins = cluster_insertions.get((gene_file, base_key), [])
                    iso_ins = cluster_insertions.get((gene_file, c_key), [])
                    combined = base_ins + iso_ins
                    insertions = combined if combined else None
                else:
                    insertions = cluster_insertions.get((gene_file, c_key))

                m_ins = flank_insertions.get(gene_file, [])

                if not insertions and not m_ins:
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
                        fp.write(",".join(fields) + "\n")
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

                fields[6] = "; ".join(node_tokens)
                fields[2] = str(len(node_tokens))
                fp.write(",".join(fields) + "\n")

    t_csv_end = time()
    print(f"  CSV update: {t_csv_end - t_csv_start:.2f}s")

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
                            node_name = attr[5:].replace("NODE_", "")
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