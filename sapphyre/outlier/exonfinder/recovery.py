"""Recovery algorithms: cluster CSV/metrics, pairwise pair classification +
greedy per-group dedup, and the final per-cluster overlap + cassette split.

Three logically-independent subsystems that share only the data layer in
``.core``:

  * Cluster utilities -- parse resolve_clusters.csv, per-gene metric
    context, ambiguity recompute, MXE sibling enumeration, slot occupancy.
  * Dedup -- ``classify_pair`` for pairwise verdicts and ``_dedup_group``
    for greedy per-group filtering.
  * Final split -- pairwise overlap trim + cassette sibling trim
    (``run_final_split``) and its column-drop helpers.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Callable, Dict, List, Optional, Set, Tuple

from sapphyre_tools import is_same_kmer

from ...utils.parsers import parse_fasta
from ...utils.split_calc import (
    build_ref_columns,
    calculate_split,
    conserved_ref_columns,
    detect_cassette_groups,
    is_cassette_pair,
)
from .core import (
    CassetteRel,
    IsoState,
    PairKind,
    PairRelation,
    Recovery,
    SlotKind,
    SlotState,
    _DEDUP_MAX_OVERLAP,
    _GAP_CHARS,
    _MIN_AA_AFTER_SPLIT,
    _MIN_CASSETTE_COL_OVERLAP,
    _MIN_CASSETTE_COL_OVERLAP_LARGER,
    _MIN_CASSETTE_SIZE_RATIO,
    _MIN_INTRON_BP,
    _SLOT_AUTHORITATIVE_THRESHOLD,
    _count_residues,
    _data_cols,
    _interval_overlap_bp,
    _is_recovered_token,
    _seq_residue_bounds,
    _tag_from_header,
)


# ---------------------------------------------------------------------------
# Cluster utilities
# ---------------------------------------------------------------------------

def _parse_resolve_clusters(
    path_str: str,
) -> Dict[str, Dict[str, List[str]]]:
    """Parse resolve_clusters.csv into {gene: {cluster_key: [tokens]}}.
    Pseudogenic rows are dropped from the lookup."""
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
                parts = line.split(",")
                if len(parts) < 7:
                    continue
                gene = parts[0]
                cluster_key = parts[1]
                nodes_field = parts[6]
                pseudo_flag = parts[7].strip() if len(parts) >= 8 else ""
                if pseudo_flag == "Pseudogenic":
                    continue
                tokens = [t.strip() for t in nodes_field.split(";") if t.strip()]
                result.setdefault(gene, {})[cluster_key] = tokens
    except (OSError, ValueError):
        pass
    return result


def _build_gene_metrics_ctx(
    aa_path: str,
) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
    node_data: Dict[str, Tuple[set, str]] = {}
    ref_only_seqs: List[str] = []
    ref_lens: List[int] = []

    for header, seq in parse_fasta(aa_path):
        if header.endswith("."):
            ref_lens.append(sum(1 for c in seq if c != "-"))
            ref_only_seqs.append(seq)
            continue

        node_data[_tag_from_header(header)] = (_data_cols(seq), seq)

    ref_coords = conserved_ref_columns(build_ref_columns(ref_only_seqs))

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


def slot_state(slot_cols: frozenset, iso: IsoState) -> SlotState:
    if not slot_cols:
        return SlotState(kind=SlotKind.EMPTY)

    slot_total = len(slot_cols)
    threshold_cover = _SLOT_AUTHORITATIVE_THRESHOLD * slot_total

    best_native_cover = 0
    best_native_tag = ""
    best_native_cols: Optional[frozenset] = None
    for rec in iso.native_recoveries:
        tok_cols = rec.locus.msa_cols
        if not tok_cols:
            continue
        cover = len(slot_cols & tok_cols)
        if cover > best_native_cover:
            best_native_cover = cover
            best_native_tag = rec.current_tag
            best_native_cols = tok_cols

    def _native_tok_range() -> Optional[Tuple[int, int]]:
        return (
            (min(best_native_cols), max(best_native_cols))
            if best_native_cols else None
        )

    if best_native_cover > threshold_cover:
        return SlotState(
            kind=SlotKind.AUTHORITATIVE_FILL,
            by=best_native_tag,
            cover=best_native_cover,
            total=slot_total,
            tok_cols=_native_tok_range(),
        )

    raw_filled: Set[int] = set()
    raw_first_tag = ""
    for tok in iso.raw_tokens:
        if _is_recovered_token(tok):
            continue
        cols = iso.node_occupancy.get(tok)
        if not cols:
            continue
        ovlp = cols & slot_cols
        if ovlp:
            raw_filled |= ovlp
            if not raw_first_tag:
                raw_first_tag = tok

    if len(raw_filled) > threshold_cover:
        return SlotState(
            kind=SlotKind.AUTHORITATIVE_FILL,
            by=raw_first_tag,
            cover=len(raw_filled),
            total=slot_total,
        )

    scan_lo, scan_hi = iso.scan_scope
    scanned = (
        sum(1 for c in slot_cols if scan_lo <= c <= scan_hi)
        if scan_lo <= scan_hi else 0
    )

    if scanned == 0:
        return SlotState(kind=SlotKind.OUT_OF_SCAN_SCOPE, total=slot_total)

    if best_native_cover > 0 or len(raw_filled) > 0:
        return SlotState(
            kind=SlotKind.PARTIAL,
            by=best_native_tag or raw_first_tag,
            cover=max(best_native_cover, len(raw_filled)),
            total=slot_total,
            tok_cols=_native_tok_range(),
        )

    return SlotState(
        kind=SlotKind.EMPTY,
        cover=0,
        total=slot_total,
    )


# ---------------------------------------------------------------------------
# Dedup
# ---------------------------------------------------------------------------

def classify_pair(
    cand: Recovery,
    acc: Recovery,
    *,
    cassette_overlap_frac: float = 0.5,
    max_overlap: int = 8,
    min_size_ratio: float = 0.75,
    min_col_overlap_smaller: float = 0.80,
    min_col_overlap_larger: float = 0.75,
    min_intron_bp: int = 30,
    min_cassette_score_ratio: float = 0.85,
    cand_is_mxe_scan: bool = False,
) -> PairRelation:
    cand_cols = cand.locus.msa_cols
    acc_cols = acc.locus.msa_cols
    col_overlap = len(cand_cols & acc_cols)

    cand_msa_min = min(cand_cols) if cand_cols else 0
    cand_msa_max = max(cand_cols) if cand_cols else 0
    acc_msa_min = min(acc_cols) if acc_cols else 0
    acc_msa_max = max(acc_cols) if acc_cols else 0
    cand_span = max(1, cand_msa_max - cand_msa_min + 1)
    acc_span = max(1, acc_msa_max - acc_msa_min + 1)
    overlap_min = max(cand_msa_min, acc_msa_min)
    overlap_max = min(cand_msa_max, acc_msa_max)
    msa_overlap_len = (
        max(0, overlap_max - overlap_min + 1) if overlap_max >= overlap_min else 0
    )
    shorter_span = min(cand_span, acc_span)
    msa_overlap_frac = (msa_overlap_len / shorter_span) if shorter_span > 0 else 0.0

    same_locus = (
        cand.locus.scaffold == acc.locus.scaffold
        and cand.locus.strand == acc.locus.strand
    )
    genomic_overlap = same_locus and _interval_overlap_bp(
        cand.locus.bp_start, cand.locus.bp_end,
        acc.locus.bp_start, acc.locus.bp_end,
    ) > 0
    genomic_dist = abs(cand.locus.bp_start - acc.locus.bp_start) if same_locus else 0

    smaller = min(cand.score.gap_residues, acc.score.gap_residues)
    larger = max(cand.score.gap_residues, acc.score.gap_residues)
    size_ratio = (smaller / larger) if larger > 0 else 0.0
    col_overlap_frac_smaller = (col_overlap / smaller) if smaller > 0 else 0.0
    col_overlap_frac_larger = (col_overlap / larger) if larger > 0 else 0.0
    score_ratio_ok = (
        acc.score.covered_blosum <= 0
        or cand.score.covered_blosum
        >= acc.score.covered_blosum * min_cassette_score_ratio
    )

    msa_cassette_skip = (
        shorter_span > 0 and msa_overlap_frac >= cassette_overlap_frac
    )

    if col_overlap > max_overlap:
        if genomic_overlap:
            return PairRelation(PairKind.SLOT_DUPLICATE, genomic_dist)
        cassette_geometry = (
            same_locus
            and larger > 0
            and size_ratio >= min_size_ratio
            and col_overlap_frac_smaller >= min_col_overlap_smaller
            and col_overlap_frac_larger >= min_col_overlap_larger
            and genomic_dist >= min_intron_bp
            and score_ratio_ok
        )
        if cassette_geometry:
            return PairRelation(PairKind.CASSETTE, genomic_dist)
        return PairRelation(PairKind.SLOT_DUPLICATE, genomic_dist)

    if not same_locus:
        return PairRelation(PairKind.INDEPENDENT, genomic_dist)

    if not cand_is_mxe_scan and not msa_cassette_skip:
        mono_break = False
        if cand.locus.strand == "+":
            if cand.locus.bp_start > acc.locus.bp_start and cand_msa_min < acc_msa_min:
                mono_break = True
            elif cand.locus.bp_start < acc.locus.bp_start and cand_msa_min > acc_msa_min:
                mono_break = True
        else:
            if cand.locus.bp_start > acc.locus.bp_start and cand_msa_min > acc_msa_min:
                mono_break = True
            elif cand.locus.bp_start < acc.locus.bp_start and cand_msa_min < acc_msa_min:
                mono_break = True
        if mono_break:
            return PairRelation(PairKind.MONOTONICITY_BREAK, genomic_dist)

    if genomic_overlap:
        return PairRelation(PairKind.GENOMIC_OVERLAP, genomic_dist)

    return PairRelation(PairKind.INDEPENDENT, genomic_dist)


def _dedup_group(
    sorted_cands: List[Tuple[str, str, Recovery]],
    *,
    scope: str,
    group_label: str,
    cassette_type_for: Callable[[Recovery], str],
    rejection_log: List[str],
    debug_level: int,
) -> Tuple[List[Tuple[str, str, Recovery]], Dict[str, int]]:
    accepted: List[Recovery] = []
    accepted_with_seq: List[Tuple[str, str, Recovery]] = []
    claimed_cols: Set[int] = set()
    counts = {"in": len(sorted_cands), "accepted": 0, "cassette": 0,
              "rej_mono": 0, "rej_genomic": 0, "rej_overlap": 0}

    for header, seq, rec in sorted_cands:
        tag = rec.tag
        region = (
            f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}"
            f"({rec.locus.strand})"
        )
        data_cols = rec.locus.msa_cols
        is_mxe_scan = rec.mxe_anchor is not None
        overlap = len(data_cols & claimed_cols)
        overlap_thr = min(_DEDUP_MAX_OVERLAP, len(data_cols) * 0.5)

        mono_violator: Optional[Recovery] = None
        genomic_violator: Optional[Recovery] = None
        cassette_partner: Optional[Tuple[Recovery, PairRelation]] = None
        for acc in accepted:
            rel = classify_pair(
                rec, acc,
                max_overlap=_DEDUP_MAX_OVERLAP,
                min_size_ratio=_MIN_CASSETTE_SIZE_RATIO,
                min_col_overlap_smaller=_MIN_CASSETTE_COL_OVERLAP,
                min_col_overlap_larger=_MIN_CASSETTE_COL_OVERLAP_LARGER,
                min_intron_bp=_MIN_INTRON_BP,
                cand_is_mxe_scan=is_mxe_scan,
            )
            if rel.kind == PairKind.MONOTONICITY_BREAK and mono_violator is None:
                mono_violator = acc
            elif rel.kind == PairKind.GENOMIC_OVERLAP and genomic_violator is None:
                genomic_violator = acc
            elif rel.kind == PairKind.CASSETTE and cassette_partner is None:
                cassette_partner = (acc, rel)

        if debug_level:
            rejection_log.append(
                f"DEBUG_DEDUP {tag} data_cols={len(data_cols)} overlap={overlap} "
                f"thr={overlap_thr:.0f} claimed={len(claimed_cols)} "
                f"blosum={rec.score.full_blosum:.1f}%/{rec.score.covered_blosum:.1f}% "
                f"gap_residues={rec.score.gap_residues} "
                f"scope={scope} {group_label} region={region}"
            )

        if mono_violator is not None:
            rejection_log.append(
                f"REJECTED {tag} reason=monotonicity_break "
                f"partner={mono_violator.tag} scope={scope} region={region}"
            )
            counts["rej_mono"] += 1
            continue
        if genomic_violator is not None:
            rejection_log.append(
                f"REJECTED {tag} reason=genomic_overlap "
                f"partner={genomic_violator.tag} scope={scope} region={region}"
            )
            counts["rej_genomic"] += 1
            continue

        if cassette_partner is not None:
            acc, rel = cassette_partner
            cassette_type = cassette_type_for(rec)
            rec.cassette = CassetteRel(
                partner_tag=acc.tag,
                cassette_type=cassette_type,
                slot_cols=data_cols,
            )
            acc.cassette = CassetteRel(
                partner_tag=tag,
                cassette_type=cassette_type,
                slot_cols=acc.locus.msa_cols,
            )
            rejection_log.append(
                f"CASSETTE_DETECTED {tag} partner={acc.tag} type={cassette_type} "
                f"dist={rel.genomic_dist}bp scope={scope} region={region}"
            )
            counts["cassette"] += 1
        elif overlap > overlap_thr:
            rejection_log.append(
                f"REJECTED {tag} reason=slot_duplicate "
                f"overlap={overlap} scope={scope} region={region}"
            )
            counts["rej_overlap"] += 1
            continue

        accepted.append(rec)
        accepted_with_seq.append((header, seq, rec))
        claimed_cols.update(data_cols)
        counts["accepted"] += 1

    return accepted_with_seq, counts


def _emit_group_summary(
    rejection_log: List[str],
    *,
    scope: str,
    group_label: str,
    counts: Dict[str, int],
) -> None:
    if (counts["in"] > 1 or counts["cassette"] > 0
            or counts["rej_mono"] > 0 or counts["rej_genomic"] > 0
            or counts["rej_overlap"] > 0):
        rejection_log.append(
            f"GROUP_SUMMARY in={counts['in']} accepted={counts['accepted']} "
            f"cassette={counts['cassette']} "
            f"rej_mono={counts['rej_mono']} "
            f"rej_genomic={counts['rej_genomic']} "
            f"rej_overlap={counts['rej_overlap']} "
            f"scope={scope} {group_label}"
        )


# ---------------------------------------------------------------------------
# Final split
# ---------------------------------------------------------------------------

def _apply_cull_trim(rec: Recovery, drops: Set[int]) -> None:
    """Trim rec.locus by the leading/trailing culled columns in `drops`."""
    if not drops:
        return
    orig_aa_len = len(rec.aa_seq)
    left_trim = 0
    while left_trim < orig_aa_len and left_trim in drops:
        left_trim += 1
    if left_trim == orig_aa_len:
        return
    right_trim = 0
    while right_trim < orig_aa_len and (orig_aa_len - 1 - right_trim) in drops:
        right_trim += 1
    if left_trim == 0 and right_trim == 0:
        return
    new_locus = rec.locus.trim_aa(left_trim, right_trim)
    if new_locus.bp_start > new_locus.bp_end:
        return
    rec.locus = new_locus


def _apply_drop(
    hdr: str,
    drop_cols: Set[int],
    records_map: Dict[str, str],
    nt_cull_map: Dict[str, Set[int]],
    orig_aa_len_by_header: Dict[str, int],
) -> int:
    if not drop_cols:
        return 0
    seq = records_map[hdr]
    residue_cols = [c for c in drop_cols if 0 <= c < len(seq) and seq[c] not in _GAP_CHARS]
    chars = list(seq)
    for c in drop_cols:
        if 0 <= c < len(chars):
            chars[c] = "-"
    records_map[hdr] = "".join(chars)
    if not residue_cols:
        return 0
    orig_len = orig_aa_len_by_header.get(hdr, 0)
    if orig_len <= 0:
        raise ValueError(f"_apply_drop: no orig AA len for {hdr}; NT drops cannot sync")
    existing = nt_cull_map.get(hdr, set())
    kept_sorted = sorted(set(range(orig_len)) - existing)
    residue_col_set = set(residue_cols)
    aligned_idx = 0
    new_drops: List[int] = []
    for col, ch in enumerate(seq):
        if ch in _GAP_CHARS:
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
    native_cluster_members: Optional[Dict[str, List[str]]] = None,
    debug: bool = False,
) -> Tuple[
    List[Tuple[str, str]],
    Set[str],
    Dict[str, Tuple[int, int]],
    List[str],
]:
    split_kicked: Set[str] = set()
    split_calc_log: List[str] = []
    split_trim: Dict[str, List[int]] = defaultdict(lambda: [0, 0])  # node -> [left, right]

    if skip_exon_split:
        if debug:
            split_calc_log.append(f"gene={gene_tag} SKIPPED (--skip-exon-split)")
        return records, split_kicked, {}, split_calc_log

    if not cluster_by_header or not records:
        return records, split_kicked, {}, split_calc_log

    records_map: Dict[str, str] = {h: s for h, s in records}
    ref_only_seqs = [s for h, s in records if h.endswith(".")]
    ref_columns = build_ref_columns(ref_only_seqs)

    cluster_members: Dict[str, List[str]] = defaultdict(list)
    for hdr, ck in cluster_by_header.items():
        if hdr in records_map:
            cluster_members[ck].append(hdr)
    # Add natives so recoveries can be split against the native exons sharing
    # their cluster slot, not only against other recoveries.
    if native_cluster_members:
        for ck, hdrs in native_cluster_members.items():
            existing = set(cluster_members[ck])
            for hdr in hdrs:
                if hdr in records_map and hdr not in existing:
                    cluster_members[ck].append(hdr)
                    existing.add(hdr)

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

        members.sort(key=lambda h: (_seq_residue_bounds(records_map[h])[0], h))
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
                data_cols_a = _data_cols(seq_a)
                data_cols_b = _data_cols(seq_b)
                if not (data_cols_a & data_cols_b):
                    continue
                a_first, a_last = _seq_residue_bounds(seq_a)
                b_first, b_last = _seq_residue_bounds(seq_b)
                overlap_start = max(a_first, b_first)
                overlap_end = min(a_last, b_last) + 1
                if overlap_end <= overlap_start:
                    continue

                a_tag = _tag_from_header(a_hdr)
                b_tag = _tag_from_header(b_hdr)
                gff_a = _header_to_gff(a_hdr)
                gff_b = _header_to_gff(b_hdr)
                if gff_a is not None and gff_b is not None:
                    if is_cassette_pair(
                        seq_a, seq_b,
                        gff_a[0], gff_a[1],
                        gff_b[0], gff_b[1],
                    ):
                        if debug:
                            cluster_block.append(
                                f"gene={gene_tag} cluster={ck} CASSETTE_SKIP {a_tag} vs {b_tag}"
                            )
                        continue

                kmer_a = seq_a[overlap_start:overlap_end]
                kmer_b = seq_b[overlap_start:overlap_end]
                if is_same_kmer(kmer_a, kmer_b):
                    continue

                split_k = calculate_split(
                    seq_a, seq_b, overlap_start, overlap_end, ref_columns,
                )
                a_native = not a_tag.startswith(("GAP_", "FLANK_", "_TMPGAP_", "_TMPFLANK_"))
                b_native = not b_tag.startswith(("GAP_", "FLANK_", "_TMPGAP_", "_TMPFLANK_"))
                a_drop_cols = set(range(split_k, a_last + 1))
                b_drop_cols = set(range(b_first, split_k))
                a_dropped = 0 if a_native else _apply_drop(
                    a_hdr, a_drop_cols, records_map, nt_cull_map, orig_aa_len_by_header,
                )
                b_dropped = 0 if b_native else _apply_drop(
                    b_hdr, b_drop_cols, records_map, nt_cull_map, orig_aa_len_by_header,
                )
                if a_dropped:
                    split_trim[a_tag][1] += a_dropped
                if b_dropped:
                    split_trim[b_tag][0] += b_dropped

                a_remaining = _count_residues(records_map[a_hdr])
                b_remaining = _count_residues(records_map[b_hdr])

                if debug:
                    cluster_block.append(
                        f"gene={gene_tag} cluster={ck} PAIR {a_tag} vs {b_tag} "
                        f"split_at={split_k} trimmed={a_dropped}/{b_dropped} "
                        f"remaining={a_remaining}/{b_remaining}"
                    )

                # Floor-kick each side independently. Natives are exempt: the
                # split never trims a native, so a sub-floor native was already
                # short and must not be dropped here.
                a_kicked = False
                if a_remaining < _MIN_AA_AFTER_SPLIT and not a_native:
                    split_kicked.add(a_hdr)
                    a_kicked = True
                    if debug:
                        cluster_block.append(
                            f"gene={gene_tag} cluster={ck} KICK {a_tag} "
                            f"reason=<{_MIN_AA_AFTER_SPLIT}_aa_after_split remaining={a_remaining}"
                        )
                if b_remaining < _MIN_AA_AFTER_SPLIT and not b_native:
                    split_kicked.add(b_hdr)
                    if debug:
                        cluster_block.append(
                            f"gene={gene_tag} cluster={ck} KICK {b_tag} "
                            f"reason=<{_MIN_AA_AFTER_SPLIT}_aa_after_split remaining={b_remaining}"
                        )
                if a_kicked:
                    break

        for group in groups:
            rep_hdr = group[0]
            siblings = group[1:]
            if rep_hdr not in records_map:
                continue
            rep_seq = records_map[rep_hdr]
            rep_start, rep_last = _seq_residue_bounds(rep_seq)
            rep_end = rep_last + 1 if rep_last >= 0 else rep_start
            rep_tag = _tag_from_header(rep_hdr)
            rep_kicked = rep_hdr in split_kicked

            for sib_hdr in siblings:
                if sib_hdr in split_kicked or sib_hdr not in records_map:
                    continue
                sib_seq = records_map[sib_hdr]
                sib_first, sib_last = _seq_residue_bounds(sib_seq)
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
                remaining = _count_residues(records_map[sib_hdr])

                left_trim = sum(
                    1 for c in trim_cols
                    if c < rep_start and 0 <= c < len(before_sib) and before_sib[c] not in _GAP_CHARS
                )
                right_trim = dropped - left_trim
                tag = _tag_from_header(sib_hdr)
                if left_trim:
                    split_trim[tag][0] += left_trim
                if right_trim:
                    split_trim[tag][1] += right_trim

                if debug:
                    rep_kick_note = " rep_kicked=True" if rep_kicked else ""
                    cluster_block.append(
                        f"gene={gene_tag} cluster={ck} CASSETTE_TRIM rep={rep_tag} sib={tag} "
                        f"dropped={dropped} left={left_trim} right={right_trim} "
                        f"window=[{rep_start},{rep_end}) remaining={remaining}{rep_kick_note}"
                    )

                if remaining < _MIN_AA_AFTER_SPLIT:
                    split_kicked.add(sib_hdr)
                    if debug:
                        cluster_block.append(
                            f"gene={gene_tag} cluster={ck} KICK {tag} "
                            f"reason=<{_MIN_AA_AFTER_SPLIT}_aa_after_cassette_trim remaining={remaining}"
                        )

        if cluster_block:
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


__all__ = [
    # Cluster utilities
    "_parse_resolve_clusters",
    "_build_gene_metrics_ctx",
    "_recompute_cluster_metrics",
    "_collect_mxe_slot_siblings",
    "slot_state",
    # Dedup
    "classify_pair",
    "_dedup_group",
    "_emit_group_summary",
    # Final split
    "_apply_cull_trim",
    "_apply_drop",
    "run_final_split",
]
