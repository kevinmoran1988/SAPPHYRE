"""Per-gene worker that runs inside the multiprocessing pool.

``post_process_gene`` is the function the pool dispatches by name: it
HMM-aligns flank and gap candidates against the reference set, culls
columns, PSSM-scores the candidates, dedups, supersedes natives, runs
the final per-cluster split, writes AA/NT fastas, and returns a
``GeneResult`` to the pipeline.

The pool's shared state (``pool_gff_nodes``, ``pool_tmpdir``,
``pool_clusters``) lives at module scope and is populated by
``init_pool_worker``. ``post_process_gene`` must stay picklable
(top-level, no closures over pool state) so the pool can dispatch it.

The three sub-stage helpers (``_cross_cluster_genomic_dedup``,
``_mxe_late_kick``, ``_supersede_natives``) used to live in a separate
``worker_stages.py``; they are pure functions called between the
scan, dedup, and split phases.
"""
from __future__ import annotations

import traceback
from collections import defaultdict
from os import path
from shutil import copy
from time import time
from typing import Dict, List, Optional, Set, Tuple

from sapphyre_tools import cull_columns, hmm_align, is_low_complexity_nt

from ...utils.codon_map_nt import align_nt as codon_map_align_nt
from ...utils.parsers import write_fasta
from .core import (
    GeneJob,
    GeneResult,
    Recovery,
    ScoreInfo,
    _GAP_CHARS,
    _MIN_COVERED_PCT,
    _MIN_GAP_RESIDUES,
    _NATIVE_OVERLAP_FRAC,
    _blosum_identity,
    _build_flank_recovery,
    _build_gap_recovery,
    _count_residues,
    _data_cols,
    _interval_overlap_bp,
    _is_final_recovery_tag,
    _load_payload,
    _score_window,
    _seq_residue_bounds,
    _tag_from_header,
    _token_seq_map,
    _ungap,
    parse_fasta_str,
)
from .recovery import (
    _apply_cull_trim,
    _collect_mxe_slot_siblings,
    _dedup_group,
    _emit_group_summary,
    run_final_split,
)


# Module-level globals set by init_pool_worker for multiprocessing Pool.
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""
pool_clusters: Dict[str, Dict[str, List[str]]] = {}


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


# ---------------------------------------------------------------------------
# Sub-stage helpers
# ---------------------------------------------------------------------------

def _cross_cluster_genomic_dedup(
    pending_by_cluster: Dict[str, List[Tuple[str, str, Recovery]]],
    rejection_log: List[str],
) -> Dict[str, List[Tuple[str, str, Recovery]]]:
    """Drop gap recoveries that share a physical locus with a higher-scoring
    sibling emitted under a different cluster framing.

    The same bp range emitted twice (exact match or >=50% overlap on the same
    scaffold+strand) keeps only the higher (full_blosum, residue-length)
    winner. Real cassette siblings never genomically overlap, so any overlap
    is a same-locus duplicate.
    """
    GENO_OVERLAP_FRAC = 0.5
    _all_recs: List[Tuple[str, int, Recovery]] = []
    for ck, cands in pending_by_cluster.items():
        for idx, (_hdr, _seq, rec) in enumerate(cands):
            _all_recs.append((ck, idx, rec))

    def _rec_rank(rec: Recovery) -> Tuple[float, int]:
        return (rec.score.full_blosum, _count_residues(rec.aa_seq))

    _losers: Set[Tuple[str, int]] = set()
    _loser_winner: Dict[Tuple[str, int], Recovery] = {}
    for i in range(len(_all_recs)):
        ck_i, idx_i, rec_i = _all_recs[i]
        if (ck_i, idx_i) in _losers:
            continue
        for j in range(i + 1, len(_all_recs)):
            ck_j, idx_j, rec_j = _all_recs[j]
            if (ck_j, idx_j) in _losers:
                continue
            if rec_i.locus.scaffold != rec_j.locus.scaffold:
                continue
            if rec_i.locus.strand != rec_j.locus.strand:
                continue
            overlap = _interval_overlap_bp(
                rec_i.locus.bp_start, rec_i.locus.bp_end,
                rec_j.locus.bp_start, rec_j.locus.bp_end,
            )
            if overlap <= 0:
                continue
            len_i = rec_i.locus.bp_end - rec_i.locus.bp_start + 1
            len_j = rec_j.locus.bp_end - rec_j.locus.bp_start + 1
            if overlap < GENO_OVERLAP_FRAC * min(len_i, len_j):
                continue
            if _rec_rank(rec_i) >= _rec_rank(rec_j):
                win, lose = (ck_i, idx_i, rec_i), (ck_j, idx_j, rec_j)
            else:
                win, lose = (ck_j, idx_j, rec_j), (ck_i, idx_i, rec_i)
            _losers.add((lose[0], lose[1]))
            _loser_winner[(lose[0], lose[1])] = win[2]
            if (lose[0], lose[1]) == (ck_i, idx_i):
                break

    out: Dict[str, List[Tuple[str, str, Recovery]]] = defaultdict(list)
    for ck, cands in pending_by_cluster.items():
        for idx, entry in enumerate(cands):
            if (ck, idx) not in _losers:
                out[ck].append(entry)
                continue
            _hdr, _seq, rec = entry
            winner_rec = _loser_winner[(ck, idx)]
            region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
            rejection_log.append(
                f"REJECTED {rec.tag} reason=duplicate_genomic_locus_across_clusters "
                f"partner={winner_rec.tag} "
                f"cluster={rec.cluster_key} partner_cluster={winner_rec.cluster_key} "
                f"full_blosum={rec.score.full_blosum:.1f}% "
                f"partner_full_blosum={winner_rec.score.full_blosum:.1f}% "
                f"region={region}"
            )
    return out


def _mxe_late_kick(
    surviving_gaps: List[Recovery],
    seq_by_token: Dict[str, str],
    clusters_by_gene: Dict[str, Dict[str, List[str]]],
    rejection_log: List[str],
    gap_counts: Dict[str, int],
) -> Tuple[List[Recovery], Set[str], Set[str]]:
    """Drop unpaired MXE recoveries whose length is >20% off the sibling
    range, or whose best sibling BLOSUM-identity is below 25%.

    Paired cassette members (real fragments that compose) are exempt — only
    unpaired MXE-scan candidates run this gate. Returns (kept_gaps,
    kicked_headers, kicked_tags).
    """
    mxe_late_kick_headers: Set[str] = set()
    mxe_late_kicks: Set[str] = set()
    kept_gaps: List[Recovery] = []
    for rec in surviving_gaps:
        if rec.mxe_anchor is None or rec.cassette is not None:
            kept_gaps.append(rec)
            continue
        sibs = _collect_mxe_slot_siblings(
            rec.gene_key, rec.cluster_key,
            rec.mxe_anchor.left_flank, rec.mxe_anchor.right_flank,
            rec.mxe_anchor.slot_node, clusters_by_gene,
        )
        sib_seqs = [(t, seq_by_token[t]) for t in sibs if t in seq_by_token]
        if not sib_seqs:
            kept_gaps.append(rec)
            continue
        sib_lens = [_count_residues(s) for _, s in sib_seqs]
        min_len = min(sib_lens)
        max_len = max(sib_lens)
        r_len = _count_residues(rec.aa_seq)
        region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
        if r_len < min_len * 0.8 or r_len > max_len * 1.2:
            gap_counts["kick_mxe_length"] += 1
            mxe_late_kicks.add(rec.current_tag)
            mxe_late_kick_headers.add(rec.header)
            rejection_log.append(
                f"REJECTED {rec.tag} reason=mxe_length "
                f"cand_len={r_len} range=[{min_len},{max_len}] "
                f"slot={rec.mxe_anchor.slot_node} cluster={rec.cluster_key} region={region}"
            )
            continue
        sim_scores = [(t, _blosum_identity(rec.aa_seq, s)) for t, s in sib_seqs]
        best_sib, best_sim = max(sim_scores, key=lambda x: x[1])
        if best_sim < 0.25:
            gap_counts["kick_mxe_similarity"] += 1
            mxe_late_kicks.add(rec.current_tag)
            mxe_late_kick_headers.add(rec.header)
            rejection_log.append(
                f"REJECTED {rec.tag} reason=mxe_similarity "
                f"best_sim={best_sim:.1%} thr=25.0% against={best_sib} "
                f"slot={rec.mxe_anchor.slot_node} cluster={rec.cluster_key} region={region}"
            )
            continue
        kept_gaps.append(rec)
    return kept_gaps, mxe_late_kick_headers, mxe_late_kicks


def _supersede_natives(
    gene_key: str,
    surviving_gaps: List[Recovery],
    gff_nodes: Dict[str, Tuple[str, int, int, str]],
    clusters_by_gene: Dict[str, Dict[str, List[str]]],
) -> Tuple[Set[str], Dict[str, str], Set[str], List[str]]:
    """Pre-split MXE supersession + plain-gap re-find rejection.

    An MXE-slot recovery (one carrying an mxe_anchor, from the dedicated MXE
    region scan) that genomically contains a native exon, or overlaps >=80%
    of its length, supersedes it. Plain-gap recoveries that cover the same
    native are rejected as duplicate re-finds.

    Returns (superseded_names, supersession_pairs, refind_rejects, audit).
    """
    superseded_names: Set[str] = set()
    supersession_pairs: Dict[str, str] = {}      # native_token -> gap_final_tag
    supersession_audit: List[str] = []
    refind_rejects: Set[str] = set()             # gap final_tag -> drop

    gene_clusters_for_super = clusters_by_gene.get(gene_key, {})
    if not gene_clusters_for_super:
        return superseded_names, supersession_pairs, refind_rejects, supersession_audit

    native_tokens: Set[str] = set()
    for _ck, _toks in gene_clusters_for_super.items():
        native_tokens.update(_toks)
    mxe_gap_loci = [
        (r.locus.scaffold, r.locus.bp_start, r.locus.bp_end, r.locus.strand,
         r.current_tag)
        for r in surviving_gaps
        if r.mxe_anchor is not None
    ]
    plain_gap_loci = [
        (r.locus.scaffold, r.locus.bp_start, r.locus.bp_end, r.locus.strand,
         r.current_tag)
        for r in surviving_gaps
        if r.mxe_anchor is None and (r.current_tag).startswith("GAP_")
    ]

    def _gap_covers_native(g, n_scaf, n_start, n_end, n_strand, n_len):
        """If gap locus ``g`` covers the native (contained OR overlap_frac
        >= threshold), return (contained_bool, overlap_bp); else None."""
        g_scaf, g_start, g_end, g_strand, _g_tag = g
        if g_scaf != n_scaf or g_strand != n_strand:
            return None
        contained = n_start >= g_start and n_end <= g_end
        overlap = _interval_overlap_bp(g_start, g_end, n_start, n_end)
        if contained or overlap / n_len >= _NATIVE_OVERLAP_FRAC:
            return contained, overlap
        return None

    def _coverage_audit(verb_and_pair, g, n_scaf, n_start, n_end, n_strand,
                        n_len, contained, overlap):
        g_scaf, g_start, g_end, g_strand, _g_tag = g
        return (
            f"{verb_and_pair} "
            f"native={n_scaf}:{n_start}-{n_end}({n_strand}) "
            f"gap={g_scaf}:{g_start}-{g_end}({g_strand}) "
            f"overlap_bp={overlap}/{n_len} contained={contained}"
        )

    for n_tok in native_tokens:
        if _is_final_recovery_tag(n_tok):
            continue
        n_entry = gff_nodes.get(n_tok)
        if n_entry is None:
            continue
        n_scaf, n_start, n_end, n_strand = n_entry
        n_len = n_end - n_start + 1
        if n_len <= 0:
            continue
        # MXE supersession: first matching MXE recovery REPLACES the native
        # (stop on first hit). Plain gap re-find: every matching plain gap
        # recovery is REJECTED as a duplicate of the native (scan all).
        for loci, stop_on_match, on_hit in (
            (mxe_gap_loci,   True,  "supersede"),
            (plain_gap_loci, False, "refind"),
        ):
            for g in loci:
                hit = _gap_covers_native(g, n_scaf, n_start, n_end, n_strand, n_len)
                if hit is None:
                    continue
                contained, overlap = hit
                g_tag = g[4]
                if on_hit == "supersede":
                    superseded_names.add(n_tok)
                    supersession_pairs[n_tok] = g_tag
                    supersession_audit.append(_coverage_audit(
                        f"SUPERSEDED_NATIVE {n_tok} superseded_by={g_tag}",
                        g, n_scaf, n_start, n_end, n_strand, n_len, contained, overlap,
                    ))
                else:
                    refind_rejects.add(g_tag)
                    supersession_audit.append(_coverage_audit(
                        f"REJECTED_REFIND {g_tag} duplicates_native={n_tok}",
                        g, n_scaf, n_start, n_end, n_strand, n_len, contained, overlap,
                    ))
                if stop_on_match:
                    break

    return superseded_names, supersession_pairs, refind_rejects, supersession_audit


# ---------------------------------------------------------------------------
# Main worker entrypoint
# ---------------------------------------------------------------------------

def post_process_gene(job: GeneJob) -> Tuple:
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
        return GeneResult(
            kicked_headers=set(), kicked_nodes=set(),
            surviving_flanks=[], surviving_gaps=[],
            rejection_log=[],
            timings=(0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
            split_trim={}, split_calc_log=[],
            split_kicked_tags=set(),
            gff_lines=[], recovered_log=[],
            node_occupancy={},
            gene_key=job.aa_file.removesuffix(".gz"),
            supersession_pairs={}, supersession_audit=[],
        )

    if job.flank_raw_path is None and job.gap_raw_path is None and job.flank_raw_mem is None and job.gap_raw_mem is None:
        copy(src_aa, dst_aa)
        if path.exists(src_nt):
            copy(src_nt, dst_nt)
        return _empty()

    flank_hits = [
        _build_flank_recovery(d, h, t, gk)
        for d, h, t, gk in _load_payload(job.flank_raw_mem, job.flank_raw_path)
    ]

    # Gap candidates: defer Recovery construction until the gap dedup loop.
    gap_raw_by_header: Dict[str, List[Tuple[dict, str, str, str]]] = defaultdict(list)
    gap_header_seqs: Dict[str, Tuple[str, str]] = {}  # header -> (aa_seq, nt_seq)
    for entry in _load_payload(job.gap_raw_mem, job.gap_raw_path):
        d, h, t, gk = entry
        gap_raw_by_header[h].append(entry)
        if h not in gap_header_seqs:
            gap_header_seqs[h] = (d["aa_seq"], d["nt_seq"])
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
            cands_aa.append((header, _ungap(seq)))

    flank_recoveries_by_header: Dict[str, Recovery] = {}
    for fr in flank_hits:
        cands_aa.append((fr.header, fr.aa_seq))
        flank_recoveries_by_header[fr.header] = fr

    gap_recoveries_by_header: Dict[str, List[Recovery]] = defaultdict(list)
    for header, (aa_seq, _nt_seq) in gap_header_seqs.items():
        cands_aa.append((header, aa_seq))

    t_hmm = time()
    gene_name = aa_file.split(".", 1)[0]
    aligned = list(hmm_align(cands_aa, refs_aa, tmpdir or None, gene_name, job.taxa or None))
    t_hmm = time() - t_hmm

    cull_nt_seqs = {}
    if path.exists(src_nt):
        try:
            for header, seq in parse_fasta_str(src_nt):
                cull_nt_seqs[header] = _ungap(seq)
        except (ValueError, OSError):
            print(f"[exonfinder] Failed to parse NT fasta '{src_nt}': {traceback.format_exc()}")

    for fr in flank_hits:
        cull_nt_seqs[fr.header] = fr.nt_seq

    for header, (_aa_seq, nt_seq) in gap_header_seqs.items():
        cull_nt_seqs[header] = nt_seq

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

    t_flank_start = time()
    culled_headers = {h for h, _ in culled_records if not h.endswith(".")}
    if culled_headers and cull_nt_seqs:
        lc_kicked = set()
        for header in culled_headers:
            nt_seq = cull_nt_seqs.get(header)
            if nt_seq and is_low_complexity_nt(nt_seq):
                lc_kicked.add(header)
        if lc_kicked:
            for h in lc_kicked:
                rejection_log.append(f"REJECTED {h} reason=low_complexity_nt")
            culled_records = [(h, s) for h, s in culled_records if h not in lc_kicked]
            for h in lc_kicked:
                cull_nt_seqs.pop(h, None)

    # Gap locus trims are deferred to lazy Recovery construction.
    for header, _seq in culled_records:
        if header.endswith("."):
            continue
        rec = flank_recoveries_by_header.get(header)
        if rec is not None:
            _apply_cull_trim(rec, nt_cull_map.get(header, set()))

    surviving_flanks: List[Recovery] = []
    if flank_recoveries_by_header:
        aln_len = len(culled_records[0][1]) if culled_records else 0

        ref_seqs_culled = [s for h, s in culled_records if h.endswith(".")]

        node_to_seq = _token_seq_map(
            culled_records, exclude=set(flank_recoveries_by_header)
        )

        filtered_culled = []
        pending_flanks: List[Tuple[str, str, Recovery]] = []
        _window_cache: Dict[Tuple[int, int], Tuple[Set[int], Dict[int, Tuple[Dict[str, float], float]], float]] = {}
        for header, seq in culled_records:
            if header not in flank_recoveries_by_header:
                filtered_culled.append((header, seq))
                continue
            rec = flank_recoveries_by_header[header]
            is_leading_cand = rec.flank_anchor.is_leading
            adj_node_name = rec.flank_anchor.adj_node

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

            score = _score_window(seq, ref_seqs_culled, win_start, win_end, _window_cache)
            if score.gap_residues < _MIN_GAP_RESIDUES:
                continue

            tag = rec.tag
            region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
            direction = "leading" if is_leading_cand else "trailing"
            suffix = f"direction={direction} adj_node={adj_node_name}"

            if job.debug_level:
                rejection_log.append(
                    f"DEBUG_SCORE {tag} blosum={score.blosum_pct:.1f}%/{score.covered_pct:.1f}% "
                    f"scored={score.scored_cols}/{score.pssm_total_cols} "
                    f"gap_residues={score.gap_residues} {suffix} region={region}"
                )

            if score.covered_pct < _MIN_COVERED_PCT:
                rejection_log.append(
                    f"REJECTED {tag} reason=low_blosum "
                    f"blosum={score.blosum_pct:.1f}%/{score.covered_pct:.1f}% "
                    f"thr={_MIN_COVERED_PCT}% "
                    f"scored={score.scored_cols}/{score.pssm_total_cols} "
                    f"gap_residues={score.gap_residues} "
                    f"aa_len={_count_residues(seq)} {suffix} region={region}"
                )
                continue

            rec.locus = rec.locus._replace(msa_cols=frozenset(_data_cols(seq)))
            rec.score = ScoreInfo(
                full_blosum=score.blosum_pct,
                covered_blosum=score.covered_pct,
                gap_residues=score.gap_residues,
                win_start=score.win_start,
                win_end=score.win_end,
            )
            pending_flanks.append((header, seq, rec))

        flank_groups: Dict[Tuple[str, bool], List[Tuple[str, str, Recovery]]] = defaultdict(list)
        for entry in pending_flanks:
            _hdr, _seq, _rec = entry
            flank_groups[(_rec.flank_anchor.adj_node, _rec.flank_anchor.is_leading)].append(entry)

        def _flank_cassette_type(r: Recovery) -> str:
            return "N-terminal" if r.flank_anchor.is_leading else "C-terminal"

        for (adj_node, is_leading), group_cands in flank_groups.items():
            group_cands.sort(key=lambda c: -c[2].score.full_blosum)
            group_label = (
                f"adj_node={adj_node} "
                f"direction={'leading' if is_leading else 'trailing'}"
            )
            accepted_with_seq, counts = _dedup_group(
                group_cands,
                scope="flank",
                group_label=group_label,
                cassette_type_for=_flank_cassette_type,
                rejection_log=rejection_log,
                debug_level=job.debug_level,
            )
            for header, seq, rec in accepted_with_seq:
                filtered_culled.append((header, seq))
                surviving_flanks.append(rec)
            _emit_group_summary(
                rejection_log,
                scope="flank",
                group_label=group_label,
                counts=counts,
            )

        culled_records = filtered_culled
    t_flank = time() - t_flank_start

    t_gap_start = time()
    surviving_gaps: List[Recovery] = []
    mxe_late_kicks: Set[str] = set()

    # Build Recovery objects only for gap headers that survived cull.
    if gap_raw_by_header:
        culled_header_set = {h for h, _ in culled_records if not h.endswith(".")}
        for header in culled_header_set:
            raw_entries = gap_raw_by_header.get(header)
            if raw_entries is None:
                continue
            for d, h, t, gk in raw_entries:
                # Register temp tag in gff_nodes for genomic_sort_key
                gff_nodes[t] = (d["scaffold"], d["hit_start"], d["hit_end"], d["strand"])
                rec = _build_gap_recovery(d, h, t, gk)
                _apply_cull_trim(rec, nt_cull_map.get(header, set()))
                gap_recoveries_by_header[header].append(rec)

    if gap_recoveries_by_header:
        aln_len = len(culled_records[0][1]) if culled_records else 0
        ref_seqs_culled = [s for h, s in culled_records if h.endswith(".")]

        gap_node_to_seq = _token_seq_map(
            culled_records, exclude=set(gap_recoveries_by_header)
        )

        filtered_culled = []
        pending_by_cluster: Dict[str, List[Tuple[str, str, Recovery]]] = defaultdict(list)
        _window_cache: Dict[Tuple[int, int], Tuple[Set[int], Dict[int, Tuple[Dict[str, float], float]], float]] = {}
        _bounds_cache: Dict[str, Tuple[int, int]] = {}  # node_name -> (first, last)
        _gap_counts = {
            "headers_total": 0,
            "anchors_total": 0,
            "kick_gap_residues": 0,
            "kick_low_blosum": 0,
            "kick_mxe_length": 0,
            "kick_mxe_similarity": 0,
            "pass_blosum": 0,
        }
        for header, seq in culled_records:
            if header not in gap_recoveries_by_header:
                filtered_culled.append((header, seq))
                continue

            _gap_counts["headers_total"] += 1
            best_rec: Optional[Recovery] = None
            best_blosum = -1.0
            all_rejected_reasons: List[str] = []

            for rec in gap_recoveries_by_header[header]:
                _gap_counts["anchors_total"] += 1
                node_a_name = rec.gap_anchor.node_a
                node_b_name = rec.gap_anchor.node_b
                seq_a = gap_node_to_seq.get(node_a_name)
                seq_b = gap_node_to_seq.get(node_b_name)

                cluster = rec.cluster_key
                strand = rec.locus.strand

                gap_start = rec.score.win_start
                gap_end = rec.score.win_end

                if seq_a is None or seq_b is None:
                    win_start = gap_start
                    win_end = min(gap_end, aln_len)
                else:
                    # Cache residue bounds per node
                    a_bounds = _bounds_cache.get(node_a_name)
                    if a_bounds is None:
                        a_bounds = _seq_residue_bounds(seq_a)
                        _bounds_cache[node_a_name] = a_bounds
                    b_bounds = _bounds_cache.get(node_b_name)
                    if b_bounds is None:
                        b_bounds = _seq_residue_bounds(seq_b)
                        _bounds_cache[node_b_name] = b_bounds
                    a_first, a_last = a_bounds
                    b_first, b_last = b_bounds
                    if a_first == -1 or b_first == -1:
                        win_start = gap_start
                        win_end = min(gap_end, aln_len)
                    elif strand == "-":
                        win_start = b_last + 1
                        win_end = a_first
                    else:
                        win_start = a_last + 1
                        win_end = b_first

                score = _score_window(seq, ref_seqs_culled, win_start, win_end, _window_cache)
                if score.gap_residues < _MIN_GAP_RESIDUES:
                    _gap_counts["kick_gap_residues"] += 1
                    continue

                # Deferred: only compute tag/region for candidates that survive cheap filters
                tag = rec.tag
                region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
                suffix = f"cluster={cluster}"

                if job.debug_level:
                    rejection_log.append(
                        f"DEBUG_SCORE {tag} blosum={score.blosum_pct:.1f}%/{score.covered_pct:.1f}% "
                        f"scored={score.scored_cols}/{score.pssm_total_cols} "
                        f"gap_residues={score.gap_residues} {suffix} region={region}"
                    )

                if score.covered_pct < _MIN_COVERED_PCT:
                    _gap_counts["kick_low_blosum"] += 1
                    all_rejected_reasons.append(
                        f"REJECTED {tag} reason=low_blosum "
                        f"blosum={score.blosum_pct:.1f}%/{score.covered_pct:.1f}% "
                        f"thr={_MIN_COVERED_PCT}% "
                        f"scored={score.scored_cols}/{score.pssm_total_cols} "
                        f"gap_residues={score.gap_residues} "
                        f"aa_len={_count_residues(seq)} {suffix} region={region}"
                    )
                    continue

                # MXE sibling similarity is diagnostic only; the real MXE
                # length/similarity gate runs post-dedup below.
                if job.debug_level:
                    mxe_slot = rec.mxe_anchor.slot_node if rec.mxe_anchor else ""
                    if mxe_slot:
                        sibling_slices: List[Tuple[str, str]] = []
                        for sib in _collect_mxe_slot_siblings(
                            gene=aa_file.removesuffix(".gz"),
                            candidate_cluster_key=rec.cluster_key,
                            left_flank=rec.mxe_anchor.left_flank,
                            right_flank=rec.mxe_anchor.right_flank,
                            mxe_slot_node=mxe_slot,
                            clusters=clusters_by_gene,
                        ):
                            sib_row = gap_node_to_seq.get(sib)
                            if sib_row is None:
                                continue
                            sib_slice = sib_row[win_start:win_end]
                            if any(c not in _GAP_CHARS for c in sib_slice):
                                sibling_slices.append((sib, sib_slice))
                        if sibling_slices:
                            cand_slice = seq[win_start:win_end]
                            best_sib, best_sim = max(
                                (
                                    (sib, _blosum_identity(cand_slice, sib_slice))
                                    for sib, sib_slice in sibling_slices
                                ),
                                key=lambda x: x[1],
                            )
                            rejection_log.append(
                                f"DEBUG_MXE_SIB {tag} "
                                f"best_sim={best_sim:.1%} against={best_sib} "
                                f"slot={mxe_slot} region={region}"
                            )

                if score.blosum_pct > best_blosum:
                    _gap_counts["pass_blosum"] += 1
                    best_blosum = score.blosum_pct
                    rec.locus = rec.locus._replace(msa_cols=frozenset(_data_cols(seq)))
                    rec.score = ScoreInfo(
                        full_blosum=score.blosum_pct,
                        covered_blosum=score.covered_pct,
                        gap_residues=score.gap_residues,
                        win_start=score.win_start,
                        win_end=score.win_end,
                    )
                    best_rec = rec

            if best_rec is not None:
                pending_by_cluster[best_rec.cluster_key].append((header, seq, best_rec))
            else:
                rejection_log.extend(all_rejected_reasons)

        def _gap_cassette_type(_r: Recovery) -> str:
            return "MXE"

        pending_by_cluster = _cross_cluster_genomic_dedup(
            pending_by_cluster, rejection_log,
        )

        for cluster_key, cands in pending_by_cluster.items():
            cands.sort(key=lambda c: -c[2].score.full_blosum)
            group_label = f"cluster={cluster_key}"
            accepted_with_seq, counts = _dedup_group(
                cands,
                scope="gap",
                group_label=group_label,
                cassette_type_for=_gap_cassette_type,
                rejection_log=rejection_log,
                debug_level=job.debug_level,
            )
            for header, seq, rec in accepted_with_seq:
                filtered_culled.append((header, seq))
                surviving_gaps.append(rec)
            _emit_group_summary(
                rejection_log,
                scope="gap",
                group_label=group_label,
                counts=counts,
            )
        culled_records = filtered_culled

        # Re-enabled MXE length and similarity gates, applied AFTER _dedup_group
        # so paired cassette members (real fragments that compose) are exempt.
        # Only unpaired MXE-scan candidates are judged against sibling baselines.
        surviving_gaps, mxe_late_kick_headers, _new_kicks = _mxe_late_kick(
            surviving_gaps, _token_seq_map(culled_records), clusters_by_gene,
            rejection_log, _gap_counts,
        )
        mxe_late_kicks.update(_new_kicks)
        if mxe_late_kick_headers:
            culled_records = [
                (h, s) for h, s in culled_records if h not in mxe_late_kick_headers
            ]
    t_gap = time() - t_gap_start

    t_finalize_start = time()
    cluster_by_header: Dict[str, str] = {}
    orig_aa_len_by_header: Dict[str, int] = {}
    for fr in surviving_flanks:
        if fr.cluster_key:
            cluster_by_header[fr.header] = fr.cluster_key
            orig_aa_len_by_header[fr.header] = len(fr.aa_seq)
    for gr in surviving_gaps:
        if gr.cluster_key:
            cluster_by_header[gr.header] = gr.cluster_key
            orig_aa_len_by_header[gr.header] = len(gr.aa_seq)
    # Natives too: the cassette path trims native siblings, and _apply_drop
    # needs orig_len to map AA drops to NT codon drops. cull_nt_seqs is the
    # pre-cull basis nt_cull_map indexes against.
    for header, nt_seq in cull_nt_seqs.items():
        if header.endswith("."):
            continue
        orig_aa_len_by_header.setdefault(header, len(nt_seq) // 3)

    kicked_headers: Set[str] = set()
    kicked_nodes: Set[str] = set()
    kicked_nodes.update(mxe_late_kicks)

    culled_header_set = {h for h, _ in culled_records}

    for header, _seq in existing:
        if not header.endswith(".") and header not in culled_header_set:
            node_name = _tag_from_header(header)
            if node_name:
                kicked_nodes.add(node_name)

    # ---- Assign final tags in-worker (no cross-gene dependency) ----
    gene_key = job.aa_file.removesuffix(".gz")
    flank_renames: Dict[str, str] = {}
    gap_renames: Dict[str, str] = {}
    worker_gff_lines: List[str] = []
    recovered_log: List[str] = []

    def _assign_tags(survivors, kind, renames):
        sorted_surv = sorted(survivors, key=lambda r: (
            r.locus.scaffold, r.locus.strand,
            r.locus.bp_start, r.locus.bp_end, r.locus.frame,
        ))
        gff_source = "FlankScan" if kind == "FLANK" else "ExonFinder"
        note_prefix = "flank_recovered" if kind == "FLANK" else "gap_recovered"
        for idx, r in enumerate(sorted_surv):
            tmp_tag = r.tag
            # Derive gene_base from gene_key, not by re-splitting the temp tag
            # (which truncates gene ids that contain underscores).
            gene_base = r.gene_key.split(".")[0]
            final_tag = f"{kind}_{gene_base}_{idx}"
            r.final_tag = final_tag
            renames[tmp_tag] = final_tag
            gff_nodes[final_tag] = (
                r.locus.scaffold, r.locus.bp_start, r.locus.bp_end, r.locus.strand,
            )
            culled_aa_len = (r.locus.bp_end - r.locus.bp_start) // 3
            if kind == "FLANK":
                attrs = (
                    f"ID={final_tag};Name={final_tag};Parent={gene_base};"
                    f"Note={note_prefix},frame={r.locus.frame},aa_len={culled_aa_len}"
                )
                anchor_line = f"  adj_node={r.flank_anchor.adj_node}"
                direction = "leading" if r.flank_anchor.is_leading else "trailing"
                header_suffix = f" ({direction})"
            else:
                na, nb = r.gap_anchor.node_a, r.gap_anchor.node_b
                attrs = (
                    f"ID={final_tag};Name={final_tag};Parent={gene_base};"
                    f"Note={note_prefix},frame={r.locus.frame},aa_len={culled_aa_len},"
                    f"between={na}+{nb},cluster={r.cluster_key}"
                )
                anchor_line = f"  between={na}+{nb}"
                header_suffix = ""
            worker_gff_lines.append(
                f"{r.locus.scaffold}\t{gff_source}\texon\t{r.locus.bp_start}\t{r.locus.bp_end}"
                f"\t.\t{r.locus.strand}\t.\t{attrs}"
            )
            region = f"{r.locus.scaffold}:{r.locus.bp_start}-{r.locus.bp_end}({r.locus.strand})"
            cassette_label = (
                f" CASSETTE={r.cassette.cassette_type}" if r.cassette else ""
            )
            recovered_log.append(
                f"RECOVERED {final_tag}{header_suffix} gene={gene_key} "
                f"cluster={r.cluster_key} win_cols={r.score.win_start}-{r.score.win_end} "
                f"frame={r.locus.frame}{cassette_label}\n"
                f"  region={region}\n"
                f"{anchor_line}\n"
                f"  full_blosum={r.score.full_blosum:.1f}% "
                f"covered_blosum={r.score.covered_blosum:.1f}% "
                f"gap_residues={r.score.gap_residues}\n"
                f"  aa={r.aa_seq}\n"
                f"  nt={r.nt_seq}"
            )

    _assign_tags(surviving_flanks, "FLANK", flank_renames)
    _assign_tags(surviving_gaps, "GAP", gap_renames)
    rename_map = {**flank_renames, **gap_renames}

    # ---- Apply renames to records ----
    # Genomic sort is applied post-split to final_records; no need to sort here.
    refs_out = [(h, s.upper()) for h, s in culled_records if h.endswith(".")]
    cands_out = [(h, s.upper()) for h, s in culled_records if not h.endswith(".")]
    culled_records = refs_out + cands_out

    if rename_map:
        def _rh(hdr: str, _rm=rename_map) -> str:
            parts = hdr.split("|")
            if len(parts) <= 3:
                return hdr
            new_tag = _rm.get(parts[3])
            if new_tag is None:
                return hdr
            parts[3] = new_tag
            return "|".join(parts)

        renamed_records = [(_rh(h), s) for h, s in culled_records]
        renamed_cluster_by_header = {_rh(h): v for h, v in cluster_by_header.items()}
        renamed_orig_aa_len = {_rh(h): v for h, v in orig_aa_len_by_header.items()}
        renamed_nt_cull_map = {_rh(h): v for h, v in nt_cull_map.items()}
        renamed_cull_nt_seqs = {_rh(h): v for h, v in cull_nt_seqs.items()}
    else:
        renamed_records = culled_records
        renamed_cluster_by_header = cluster_by_header
        renamed_orig_aa_len = orig_aa_len_by_header
        renamed_nt_cull_map = nt_cull_map
        renamed_cull_nt_seqs = cull_nt_seqs

    # Supersession (pre-split, MXE only) + plain-gap refind rejection.
    superseded_names, supersession_pairs, refind_rejects, supersession_audit = (
        _supersede_natives(gene_key, surviving_gaps, gff_nodes, clusters_by_gene)
    )
    # Drop rejected re-find gaps from the surviving set and worker GFF.
    if refind_rejects:
        surviving_gaps = [
            r for r in surviving_gaps
            if (r.current_tag) not in refind_rejects
        ]
        worker_gff_lines = [
            _ln for _ln in worker_gff_lines
            if not any(f"Name={_t};" in _ln for _t in refind_rejects)
        ]
    # Remove superseded natives (substituted by their MXE recovery) and
    # rejected re-find gaps from the records the split and fasta see.
    drop_tags = superseded_names | refind_rejects
    if drop_tags:
        renamed_records = [
            (h, s) for h, s in renamed_records
            if h.endswith(".") or _tag_from_header(h) not in drop_tags
        ]
        renamed_cluster_by_header = {
            h: v for h, v in renamed_cluster_by_header.items()
            if _tag_from_header(h) not in drop_tags
        }
        kicked_nodes.update(superseded_names)

    # ---- run_final_split ----
    # Map native tokens of each recovery's cluster to their MSA headers so the
    # split can trim recoveries against the native exons in the same slot.
    native_cluster_members: Dict[str, List[str]] = defaultdict(list)
    if renamed_cluster_by_header:
        token_to_header: Dict[str, str] = {}
        for h, _s in renamed_records:
            if h.endswith("."):
                continue
            tag = _tag_from_header(h)
            if tag != h:
                token_to_header[tag] = h
        gene_clusters = clusters_by_gene.get(gene_key, {})
        recovery_cks = set(renamed_cluster_by_header.values())
        for ck in recovery_cks:
            seen_h: Set[str] = set()
            for tok in gene_clusters.get(ck, []):
                hdr = token_to_header.get(tok)
                if hdr is not None and hdr not in seen_h:
                    native_cluster_members[ck].append(hdr)
                    seen_h.add(hdr)

    (
        post_split_records,
        split_kicked_headers,
        gene_split_trim,
        gene_split_calc_log,
    ) = run_final_split(
        gene_tag=gene_key,
        records=renamed_records,
        cluster_by_header=renamed_cluster_by_header,
        orig_aa_len_by_header=renamed_orig_aa_len,
        nt_cull_map=renamed_nt_cull_map,
        gff_nodes=gff_nodes,
        skip_exon_split=bool(getattr(job, "skip_exon_split", False)),
        native_cluster_members=native_cluster_members,
        debug=job.debug_level >= 2,
    )

    # Apply split trims to Recovery loci
    if gene_split_trim:
        tag_to_rec: Dict[str, Recovery] = {
            (r.current_tag): r
            for r in (*surviving_flanks, *surviving_gaps)
        }
        for node_name, (l, r) in gene_split_trim.items():
            rec = tag_to_rec.get(node_name)
            if rec is not None and (l > 0 or r > 0):
                rec.locus = rec.locus.trim_aa(l, r)

    split_kicked_tags: Set[str] = set()
    for hdr in split_kicked_headers:
        tag = _tag_from_header(hdr)
        if tag:
            split_kicked_tags.add(tag)
    kicked_headers.update(split_kicked_headers)
    # Nodes dropped by the final split must also leave the CSV/GFF, not just
    # the fasta (a split-kicked native would otherwise crash metric recompute).
    kicked_nodes.update(split_kicked_tags)

    # ---- Write AA fasta ----
    refs_final = [(h, s.upper()) for h, s in post_split_records if h.endswith(".")]
    cands_final = [(h, s.upper()) for h, s in post_split_records if not h.endswith(".")]
    cands_final.sort(key=lambda r: genomic_sort_key(r, gff_nodes))
    final_records = refs_final + cands_final
    write_fasta(dst_aa, final_records, job.compress)

    # ---- Write NT fasta ----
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
            safe_name = aa_file.replace("/", "_").replace("\\", "_")
            tmp_nt = path.join(tmpdir, f"exonfinder_nt_{safe_name}")
            write_fasta(tmp_nt, nt_input, False)
            codon_map_align_nt(
                dst_aa, tmp_nt, dst_nt,
                job.table, job.verbose, job.compress,
            )
    t_nt_time = time() - t_nt

    # ---- Build node occupancy ----
    node_occupancy: Dict[str, Set[int]] = {}
    gene_has_gaps = any(
        not h.endswith(".") and _tag_from_header(h).startswith("GAP_")
        for h, _ in final_records
    )
    if gene_has_gaps:
        for h, s in final_records:
            if h.endswith("."):
                continue
            tag = _tag_from_header(h)
            if tag != h:
                node_occupancy[tag] = _data_cols(s)

    t_finalize = time() - t_finalize_start

    return GeneResult(
        kicked_headers=kicked_headers,
        kicked_nodes=kicked_nodes,
        surviving_flanks=surviving_flanks,
        surviving_gaps=surviving_gaps,
        rejection_log=rejection_log,
        timings=(t_hmm, t_cull, t_nt_time, t_flank, t_gap, t_finalize),
        split_trim=gene_split_trim,
        split_calc_log=gene_split_calc_log,
        split_kicked_tags=split_kicked_tags,
        gff_lines=worker_gff_lines,
        recovered_log=recovered_log,
        node_occupancy=node_occupancy,
        gene_key=gene_key,
        supersession_pairs=supersession_pairs,
        supersession_audit=supersession_audit,
    )


__all__ = [
    "init_pool_worker",
    "genomic_sort_key",
    "post_process_gene",
    "pool_gff_nodes",
    "pool_tmpdir",
    "pool_clusters",
    "_cross_cluster_genomic_dedup",
    "_mxe_late_kick",
    "_supersede_natives",
]
