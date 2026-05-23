"""Exon recovery via PSSM-to-genome DP alignment."""
from __future__ import annotations

import csv
import re
import msgspec.json as mjson
from multiprocessing import Pool
from time import time
import traceback
from collections import defaultdict
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy, rmtree
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, NamedTuple, Optional, Set, Tuple

from sapphyre_tools import exon_dp, hmm_align, cull_columns, apply_gff_culls, is_low_complexity_nt, is_same_kmer, compute_pssm_for_window

from ..utils.codon_map_nt import align_nt as codon_map_align_nt
from ..utils.common import is_genome_by_flag, run_root
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.split_calc import (
    build_ref_columns,
    calculate_split,
    conserved_ref_columns,
    detect_cassette_groups,
    is_cassette_pair,
)
from ..utils.timekeeper import KeeperMode, TimeKeeper
from . import mxm_label, pseudogene_detect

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


_GAP_ISOFORM_UNFILLED_THRESHOLD = 0.55
_SLOT_AUTHORITATIVE_THRESHOLD = 1.0 - _GAP_ISOFORM_UNFILLED_THRESHOLD

# SlotKind.PARTIAL routing: "accept" treats it like EMPTY (GAP propagates),
# "reject" treats it like AUTHORITATIVE_FILL (any iso material claims the slot).
_PARTIAL_SLOT_POLICY = "accept"

_DEDUP_MAX_OVERLAP = 8
_MIN_CASSETTE_SIZE_RATIO = 0.75
_MIN_CASSETTE_COL_OVERLAP = 0.80
_MIN_CASSETTE_COL_OVERLAP_LARGER = 0.75
_MIN_INTRON_BP = 30


class Locus(NamedTuple):
    scaffold: str
    strand: str
    bp_start: int
    bp_end: int
    msa_cols: frozenset
    frame: int

    def trim(self, drop_cols: frozenset) -> "Locus":
        if not drop_cols:
            return self
        residue_cols = self.msa_cols & drop_cols
        if not residue_cols:
            return self
        sorted_keep = sorted(self.msa_cols - residue_cols)
        if not sorted_keep:
            return self._replace(
                msa_cols=frozenset(),
                bp_start=self.bp_start,
                bp_end=self.bp_start - 1,
            )
        left_drop = sum(1 for c in residue_cols if c < sorted_keep[0])
        right_drop = sum(1 for c in residue_cols if c > sorted_keep[-1])
        return self.trim_aa(left_drop, right_drop)._replace(
            msa_cols=frozenset(self.msa_cols - residue_cols),
        )

    def trim_aa(self, left_aa: int, right_aa: int) -> "Locus":
        if left_aa == 0 and right_aa == 0:
            return self
        if self.strand == "-":
            return self._replace(
                bp_start=self.bp_start + right_aa * 3,
                bp_end=self.bp_end - left_aa * 3,
            )
        return self._replace(
            bp_start=self.bp_start + left_aa * 3,
            bp_end=self.bp_end - right_aa * 3,
        )


class ScoreInfo(NamedTuple):
    full_blosum: float
    covered_blosum: float
    gap_residues: int
    win_start: int
    win_end: int


class FlankAnchor(NamedTuple):
    adj_node: str
    is_leading: bool


class GapAnchor(NamedTuple):
    node_a: str
    node_b: str


class MxeAnchor(NamedTuple):
    slot_node: str
    base_cluster_key: str
    left_flank: str
    right_flank: str


class CassetteRel(NamedTuple):
    partner_tag: str
    cassette_type: str
    slot_cols: frozenset


class IsoApply(NamedTuple):
    iso_key: str
    anchor_node: Optional[str]
    slot_kind: str


@dataclass
class Recovery:
    tag: str
    header: str
    aa_seq: str
    nt_seq: str
    locus: Locus
    score: ScoreInfo
    kind: str  # "FLANK" | "GAP"
    cluster_key: str
    gene_key: str
    flank_anchor: Optional[FlankAnchor] = None
    gap_anchor: Optional[GapAnchor] = None
    mxe_anchor: Optional[MxeAnchor] = None
    cassette: Optional[CassetteRel] = None
    final_tag: Optional[str] = None
    iso_applies: List[IsoApply] = field(default_factory=list)


class SlotKind:
    EMPTY = "empty"
    OUT_OF_SCAN_SCOPE = "out_of_scan_scope"
    AUTHORITATIVE_FILL = "authoritative_fill"
    PARTIAL = "partial"
    CASSETTE_PARTNER = "cassette_partner"


class SlotState(NamedTuple):
    kind: str
    by: str = ""
    cover: int = 0
    total: int = 0
    tok_cols: Optional[Tuple[int, int]] = None


class IsoState(NamedTuple):
    iso_key: str
    raw_tokens: List[str]
    native_recoveries: List[Recovery]
    scan_scope: Tuple[int, int]
    node_occupancy: Dict[str, Set[int]]


class PairKind:
    INDEPENDENT = "independent"
    MONOTONICITY_BREAK = "monotonicity_break"
    GENOMIC_OVERLAP = "genomic_overlap"
    CASSETTE = "cassette"
    SLOT_DUPLICATE = "slot_duplicate"


class PairRelation(NamedTuple):
    kind: str
    genomic_dist: int = 0


@dataclass
class GeneState:
    gene_key: str
    recoveries: List[Recovery] = field(default_factory=list)
    kicked_nodes: Set[str] = field(default_factory=set)
    node_occupancy: Dict[str, Set[int]] = field(default_factory=dict)
    cassette_rep_tags: Set[str] = field(default_factory=set)

    @property
    def gene_stripped(self) -> str:
        return self.gene_key.removesuffix(".gz")

    def has_recoveries(self) -> bool:
        return bool(self.recoveries)

    def finalize_cassettes(self) -> None:
        self.cassette_rep_tags.clear()
        for members in self.cassette_groups_by_cluster().values():
            if len(members) >= 2:
                rep = members[0]
                self.cassette_rep_tags.add(rep.final_tag or rep.tag)

    def _is_cassette_alt(self, r: Recovery) -> bool:
        if r.cassette is None:
            return False
        return (r.final_tag or r.tag) not in self.cassette_rep_tags

    def by_cluster(self, cluster_key: str) -> List[Recovery]:
        return [r for r in self.recoveries if r.cluster_key == cluster_key]

    def base_gaps_for_propagation(self, base_key: str) -> List[Recovery]:
        return [
            r for r in self.recoveries
            if r.kind == "GAP"
            and r.cluster_key == base_key
            and not self._is_cassette_alt(r)
            and r.mxe_anchor is None
        ]

    def gap_insertions_for_cluster(
        self, cluster_key: str,
    ) -> List[Tuple[str, str, str]]:
        return [
            (r.final_tag or r.tag, r.gap_anchor.node_a, r.gap_anchor.node_b)
            for r in self.recoveries
            if r.kind == "GAP"
            and r.mxe_anchor is None
            and r.cluster_key == cluster_key
            and not self._is_cassette_alt(r)
        ]

    def flank_insertions(self) -> List[Tuple[str, str, bool]]:
        return [
            (r.final_tag or r.tag, r.flank_anchor.adj_node, r.flank_anchor.is_leading)
            for r in self.recoveries
            if r.kind == "FLANK" and not self._is_cassette_alt(r)
        ]

    def mxe_replacements(self) -> List[Tuple[str, str, str]]:
        return [
            (r.final_tag or r.tag, r.mxe_anchor.slot_node, r.cluster_key)
            for r in self.recoveries
            if r.mxe_anchor is not None
        ]

    def cassette_alternatives(self, cluster_key: str) -> List[Recovery]:
        members = self.cassette_groups_by_cluster().get(cluster_key, [])
        return members[1:] if len(members) >= 2 else []

    def cassette_rep_for(self, cluster_key: str) -> Optional[Recovery]:
        members = self.cassette_groups_by_cluster().get(cluster_key, [])
        return members[0] if len(members) >= 2 else None

    def cassette_recoveries(self) -> List[Recovery]:
        return [r for r in self.recoveries if r.cassette is not None]

    def cassette_groups_by_cluster(self) -> Dict[str, List[Recovery]]:
        """Cassette recoveries grouped by their full cluster_key (with any
        _N isoform suffix preserved).  Cassette pairs are formed inside a
        single per-cluster dedup pass, so members never span clusters;
        keying by full cluster_key is the natural index."""
        groups: Dict[str, List[Recovery]] = defaultdict(list)
        for r in self.recoveries:
            if r.cassette is not None:
                groups[r.cluster_key].append(r)
        for members in groups.values():
            if len(members) >= 2:
                is_minus = members[0].locus.strand == "-"
                members.sort(key=lambda r: r.locus.bp_start, reverse=is_minus)
        return groups

    def iso_propagation_anchors(
        self, iso_key: str,
    ) -> List[Tuple[str, str, Optional[str]]]:
        out: List[Tuple[str, str, Optional[str]]] = []
        for r in self.recoveries:
            if r.kind != "GAP" or self._is_cassette_alt(r) or r.mxe_anchor is not None:
                continue
            for ia in r.iso_applies:
                if ia.iso_key == iso_key:
                    out.append((
                        r.final_tag or r.tag,
                        ia.anchor_node or "",
                        None,
                    ))
        return out


def _is_recovered_token(token: str) -> bool:
    return token.startswith(("DP_", "GAP_", "FLANK_"))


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
            best_native_tag = rec.final_tag or rec.tag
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


def _score_candidate(
    seq: str,
    pssm: Dict[int, Tuple[Dict[str, float], float]],
) -> Tuple[float, float, int]:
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


def _seq_residue_bounds(seq: str) -> Tuple[int, int]:
    """(first, last) residue column indices; (-1, -1) if all-gap."""
    first = last = -1
    for col in range(len(seq)):
        if seq[col] not in "-.":
            if first == -1:
                first = col
            last = col
    return first, last


def _data_cols(seq: str) -> Set[int]:
    """Set of column indices holding a residue (non-gap, non-dot)."""
    return {i for i, ch in enumerate(seq) if ch not in "-."}


def _interval_overlap_bp(
    start_a: int, end_a: int, start_b: int, end_b: int,
) -> int:
    """Inclusive-coordinate genomic overlap in bp; 0 if disjoint."""
    return max(0, min(end_a, end_b) - max(start_a, start_b) + 1)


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


def _blosum_identity(seq_a: str, seq_b: str) -> float:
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


def _build_gap_recovery(
    cand_dict: dict, header: str, tag: str, gene_key: str,
) -> Recovery:
    mxe_slot = cand_dict.get("mxe_slot_node", "")
    mxe_anchor = MxeAnchor(
        slot_node=mxe_slot,
        base_cluster_key=cand_dict.get("cluster_key", ""),
        left_flank=cand_dict.get("node_a_name", ""),
        right_flank=cand_dict.get("node_b_name", ""),
    ) if mxe_slot else None
    return Recovery(
        tag=tag,
        header=header,
        aa_seq=cand_dict["aa_seq"],
        nt_seq=cand_dict["nt_seq"],
        locus=Locus(
            scaffold=cand_dict["scaffold"],
            strand=cand_dict["strand"],
            bp_start=cand_dict["hit_start"],
            bp_end=cand_dict["hit_end"],
            msa_cols=frozenset(),
            frame=cand_dict["frame"],
        ),
        score=ScoreInfo(
            full_blosum=0.0, covered_blosum=0.0, gap_residues=0,
            win_start=cand_dict["gap_start"], win_end=cand_dict["gap_end"],
        ),
        kind="GAP",
        cluster_key=cand_dict.get("cluster_key", ""),
        gene_key=gene_key,
        gap_anchor=GapAnchor(
            node_a=cand_dict["node_a_name"],
            node_b=cand_dict["node_b_name"],
        ),
        mxe_anchor=mxe_anchor,
    )


def _build_flank_recovery(
    cand_dict: dict, header: str, tag: str, gene_key: str,
) -> Recovery:
    return Recovery(
        tag=tag,
        header=header,
        aa_seq=cand_dict["aa_seq"],
        nt_seq=cand_dict["nt_seq"],
        locus=Locus(
            scaffold=cand_dict["scaffold"],
            strand=cand_dict["strand"],
            bp_start=cand_dict["hit_start"],
            bp_end=cand_dict["hit_end"],
            msa_cols=frozenset(),
            frame=cand_dict["frame"],
        ),
        score=ScoreInfo(
            full_blosum=0.0, covered_blosum=0.0, gap_residues=0,
            win_start=cand_dict["gap_start"], win_end=cand_dict["gap_end"],
        ),
        kind="FLANK",
        cluster_key=cand_dict.get("cluster_key", ""),
        gene_key=gene_key,
        flank_anchor=FlankAnchor(
            adj_node=cand_dict["node_name"],
            is_leading=cand_dict["is_leading"],
        ),
    )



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
    sorted_cands: List[Tuple[str, str, "Recovery"]],
    *,
    scope: str,
    group_label: str,
    cassette_type_for: "Callable[[Recovery], str]",
    rejection_log: List[str],
    debug_level: int,
) -> Tuple[List[Tuple[str, str, "Recovery"]], Dict[str, int]]:
    accepted: List["Recovery"] = []
    accepted_with_seq: List[Tuple[str, str, "Recovery"]] = []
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

        mono_violator: Optional["Recovery"] = None
        genomic_violator: Optional["Recovery"] = None
        cassette_partner: Optional[Tuple["Recovery", PairRelation]] = None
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


_MIN_AA_AFTER_SPLIT = 15


class GeneJob(NamedTuple):
    aa_file: str
    input_aa_path: str
    input_nt_path: str
    out_aa_path: str
    out_nt_path: str
    flank_raw_path: Optional[str]  # path to JSON temp file (multiprocessing)
    gap_raw_path: Optional[str]    # path to JSON temp file (multiprocessing)
    compress: str
    table: int
    verbose: int
    debug_level: int
    log_dir: Optional[str]
    taxa: str = ""
    skip_exon_split: bool = False
    disable_column_cull: bool = False
    flank_raw_mem: Optional[List[Tuple[dict, str, str, str]]] = None  # in-memory (single-thread)
    gap_raw_mem: Optional[List[Tuple[dict, str, str, str]]] = None    # in-memory (single-thread)


class GeneResult(NamedTuple):
    """Per-gene output of post_process_gene. Named fields so the structure
    cannot silently drift from its consumer."""
    kicked_headers: Set[str]
    kicked_nodes: Set[str]
    surviving_flanks: List[Recovery]
    surviving_gaps: List[Recovery]
    rejection_log: List[str]
    timings: Tuple[float, float, float, float, float, float]
    split_trim: Dict[str, Tuple[int, int]]
    split_calc_log: List[str]
    split_kicked_tags: Set[str]
    gff_lines: List[str]
    recovered_log: List[str]
    node_occupancy: Dict[str, Set[int]]
    gene_key: str
    supersession_pairs: Dict[str, str]
    supersession_audit: List[str]


# Module-level globals set by init_pool_worker for multiprocessing Pool
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""
pool_clusters: Dict[str, Dict[str, List[str]]] = {}


def _tag_from_header(hdr: str) -> str:
    parts = hdr.split("|")
    return parts[3] if len(parts) > 3 else hdr


def _token_seq_map(
    records: List[Tuple[str, str]], exclude: Set[str] = frozenset(),
) -> Dict[str, str]:
    """Map node token (header field 3) -> aligned seq, skipping refs and `exclude`."""
    out: Dict[str, str] = {}
    for h, s in records:
        if h.endswith(".") or h in exclude:
            continue
        tag = _tag_from_header(h)
        if tag != h:
            out[tag] = s
    return out


def _apply_cull_trim(rec: "Recovery", drops: Set[int]) -> None:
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
    residue_cols = [c for c in drop_cols if 0 <= c < len(seq) and seq[c] not in "-."]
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

                a_remaining = sum(1 for ch in records_map[a_hdr] if ch not in "-.")
                b_remaining = sum(1 for ch in records_map[b_hdr] if ch not in "-.")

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
                remaining = sum(1 for ch in records_map[sib_hdr] if ch not in "-.")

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
    for header, seq in parse_fasta(filepath):
        yield (str(header) if isinstance(header, int) else header), seq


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

    flank_hits = []
    if job.flank_raw_mem is not None:
        for d, h, t, gk in job.flank_raw_mem:
            flank_hits.append(_build_flank_recovery(d, h, t, gk))
    elif job.flank_raw_path:
        with open(job.flank_raw_path, "rb") as f:
            for d, h, t, gk in mjson.decode(f.read()):
                flank_hits.append(_build_flank_recovery(d, h, t, gk))

    # Gap candidates: defer Recovery construction until the gap dedup loop.
    gap_raw_by_header: Dict[str, List[Tuple[dict, str, str, str]]] = defaultdict(list)
    gap_header_seqs: Dict[str, Tuple[str, str]] = {}  # header -> (aa_seq, nt_seq)

    def _load_gap_entries(entries):
        for entry in entries:
            d, h, t, gk = entry
            gap_raw_by_header[h].append(entry)
            if h not in gap_header_seqs:
                gap_header_seqs[h] = (d["aa_seq"], d["nt_seq"])

    if job.gap_raw_mem is not None:
        _load_gap_entries(job.gap_raw_mem)
    elif job.gap_raw_path:
        with open(job.gap_raw_path, "rb") as f:
            _load_gap_entries(mjson.decode(f.read()))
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
                cull_nt_seqs[header] = seq.replace("-", "").replace(".", "")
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

            _wkey = (win_start, win_end)
            cached = _window_cache.get(_wkey)
            if cached is None:
                ref_data_cols, pssm, full_max = compute_pssm_for_window(
                    ref_seqs_culled, win_start, win_end
                )
                _window_cache[_wkey] = (ref_data_cols, pssm, full_max)
            else:
                ref_data_cols, pssm, full_max = cached

            gap_residues = sum(1 for col in ref_data_cols if col < len(seq) and seq[col] not in "-.")
            if gap_residues < 15:
                continue

            cand_total, max_total, scored_cols = _score_candidate(seq, pssm)
            blosum_pct = (cand_total / full_max * 100.0) if full_max > 0 else 0.0
            covered_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

            tag = rec.tag
            region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
            direction = "leading" if is_leading_cand else "trailing"

            if job.debug_level:
                pssm_total_cols = len(pssm)
                rejection_log.append(
                    f"DEBUG_SCORE {tag} blosum={blosum_pct:.1f}%/{covered_pct:.1f}% "
                    f"scored={scored_cols}/{pssm_total_cols} gap_residues={gap_residues} "
                    f"direction={direction} adj_node={adj_node_name} region={region}"
                )

            if covered_pct < 20.0:
                aa_len = sum(1 for ch in seq if ch not in "-.")
                rejection_log.append(
                    f"REJECTED {tag} reason=low_blosum "
                    f"blosum={blosum_pct:.1f}%/{covered_pct:.1f}% thr=20.0% "
                    f"scored={scored_cols}/{len(pssm)} gap_residues={gap_residues} "
                    f"aa_len={aa_len} direction={direction} region={region}"
                )
                continue

            rec.locus = rec.locus._replace(msa_cols=frozenset(_data_cols(seq)))
            rec.score = ScoreInfo(
                full_blosum=blosum_pct,
                covered_blosum=covered_pct,
                gap_residues=gap_residues,
                win_start=win_start,
                win_end=win_end,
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

                _wkey = (win_start, win_end)
                cached = _window_cache.get(_wkey)
                if cached is None:
                    ref_data_cols, pssm, full_max = compute_pssm_for_window(
                        ref_seqs_culled, win_start, win_end
                    )
                    _window_cache[_wkey] = (ref_data_cols, pssm, full_max)
                else:
                    ref_data_cols, pssm, full_max = cached

                gap_residues = sum(1 for col in ref_data_cols if col < len(seq) and seq[col] not in "-.")
                if gap_residues < 15:
                    _gap_counts["kick_gap_residues"] += 1
                    continue

                cand_total, max_total, scored_cols = _score_candidate(seq, pssm)
                blosum_pct = (cand_total / full_max * 100.0) if full_max > 0 else 0.0
                covered_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0

                # Deferred: only compute tag/region for candidates that survive cheap filters
                tag = rec.tag
                region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"

                if job.debug_level:
                    pssm_total_cols = len(pssm)
                    rejection_log.append(
                        f"DEBUG_SCORE {tag} blosum={blosum_pct:.1f}%/{covered_pct:.1f}% "
                        f"scored={scored_cols}/{pssm_total_cols} gap_residues={gap_residues} "
                        f"cluster={cluster} region={region}"
                    )

                if covered_pct < 20.0:
                    _gap_counts["kick_low_blosum"] += 1
                    aa_len = sum(1 for ch in seq if ch not in "-.")
                    all_rejected_reasons.append(
                        f"REJECTED {tag} reason=low_blosum "
                        f"blosum={blosum_pct:.1f}%/{covered_pct:.1f}% thr=20.0% "
                        f"scored={scored_cols}/{len(pssm)} gap_residues={gap_residues} "
                        f"aa_len={aa_len} cluster={cluster} region={region}"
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
                            if any(c not in "-." for c in sib_slice):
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

                if blosum_pct > best_blosum:
                    _gap_counts["pass_blosum"] += 1
                    best_blosum = blosum_pct
                    rec.locus = rec.locus._replace(msa_cols=frozenset(_data_cols(seq)))
                    rec.score = ScoreInfo(
                        full_blosum=blosum_pct,
                        covered_blosum=covered_pct,
                        gap_residues=gap_residues,
                        win_start=win_start,
                        win_end=win_end,
                    )
                    best_rec = rec

            if best_rec is not None:
                pending_by_cluster[best_rec.cluster_key].append((header, seq, best_rec))
            else:
                rejection_log.extend(all_rejected_reasons)

        def _gap_cassette_type(_r: Recovery) -> str:
            return "MXE"

        # Cross-cluster genomic dedup: the same physical locus emitted under
        # multiple cluster framings (exact coords OR overlapping bp ranges on
        # the same scaffold+strand) keeps only the best. Real cassette siblings
        # never genomically overlap, so any overlap is a same-locus duplicate.
        # Winner ranks by full_blosum, then residue length.
        GENO_OVERLAP_FRAC = 0.5
        _all_recs: List[Tuple[str, int, Recovery]] = []
        for ck, cands in pending_by_cluster.items():
            for idx, (_hdr, _seq, rec) in enumerate(cands):
                _all_recs.append((ck, idx, rec))

        def _rec_rank(rec: Recovery) -> Tuple[float, int]:
            rlen = sum(1 for c in rec.aa_seq if c not in "-.")
            return (rec.score.full_blosum, rlen)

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

        _new_pending: Dict[str, List[Tuple[str, str, Recovery]]] = defaultdict(list)
        for ck, cands in pending_by_cluster.items():
            for idx, entry in enumerate(cands):
                if (ck, idx) not in _losers:
                    _new_pending[ck].append(entry)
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
        pending_by_cluster = _new_pending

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
        seq_by_token = _token_seq_map(culled_records)

        mxe_late_kick_headers: Set[str] = set()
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
            sib_lens = [sum(1 for c in s if c not in "-.") for _, s in sib_seqs]
            min_len = min(sib_lens)
            max_len = max(sib_lens)
            r_len = sum(1 for c in rec.aa_seq if c not in "-.")
            region = f"{rec.locus.scaffold}:{rec.locus.bp_start}-{rec.locus.bp_end}({rec.locus.strand})"
            if r_len < min_len * 0.8 or r_len > max_len * 1.2:
                _gap_counts["kick_mxe_length"] += 1
                mxe_late_kicks.add(rec.final_tag or rec.tag)
                mxe_late_kick_headers.add(rec.header)
                rejection_log.append(
                    f"REJECTED {rec.tag} reason=mxe_length "
                    f"cand_len={r_len} range=[{min_len},{max_len}] "
                    f"slot={rec.mxe_anchor.slot_node} cluster={rec.cluster_key} region={region}"
                )
                continue
            sim_scores = [
                (t, _blosum_identity(rec.aa_seq, s)) for t, s in sib_seqs
            ]
            best_sib, best_sim = max(sim_scores, key=lambda x: x[1])
            if best_sim < 0.25:
                _gap_counts["kick_mxe_similarity"] += 1
                mxe_late_kicks.add(rec.final_tag or rec.tag)
                mxe_late_kick_headers.add(rec.header)
                rejection_log.append(
                    f"REJECTED {rec.tag} reason=mxe_similarity "
                    f"best_sim={best_sim:.1%} thr=25.0% against={best_sib} "
                    f"slot={rec.mxe_anchor.slot_node} cluster={rec.cluster_key} region={region}"
                )
                continue
            kept_gaps.append(rec)
        surviving_gaps = kept_gaps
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

    # Supersession (pre-split, MXE only): an MXE-slot recovery (one carrying an
    # mxe_anchor, from the dedicated MXE region scan) that genomically contains
    # a native exon, or overlaps >=80% of its length, supersedes it. Plain gap
    # recoveries are never supersession candidates.
    superseded_names: Set[str] = set()
    supersession_pairs: Dict[str, str] = {}      # native_token -> gap_final_tag
    supersession_audit: List[str] = []
    # Re-find rejection: the gap path scans whole inter-member intervals and
    # re-discovers any native exon inside them. A plain gap recovery coincident
    # with an existing native is not novel -- drop it, keep the native. This is
    # a rejection, not a supersession.
    refind_rejects: Set[str] = set()             # gap final_tag -> drop
    gene_clusters_for_super = clusters_by_gene.get(gene_key, {})
    if gene_clusters_for_super:
        native_tokens: Set[str] = set()
        for _ck, _toks in gene_clusters_for_super.items():
            native_tokens.update(_toks)
        mxe_gap_loci = [
            (r.locus.scaffold, r.locus.bp_start, r.locus.bp_end, r.locus.strand,
             r.final_tag or r.tag)
            for r in surviving_gaps
            if r.mxe_anchor is not None
        ]
        plain_gap_loci = [
            (r.locus.scaffold, r.locus.bp_start, r.locus.bp_end, r.locus.strand,
             r.final_tag or r.tag)
            for r in surviving_gaps
            if r.mxe_anchor is None and (r.final_tag or r.tag).startswith("GAP_")
        ]
        for n_tok in native_tokens:
            if n_tok.startswith(("GAP_", "FLANK_")):
                continue
            n_entry = gff_nodes.get(n_tok)
            if n_entry is None:
                continue
            n_scaf, n_start, n_end, n_strand = n_entry
            n_len = n_end - n_start + 1
            if n_len <= 0:
                continue
            # MXE supersession: an MXE recovery may replace the native.
            for g_scaf, g_start, g_end, g_strand, g_tag in mxe_gap_loci:
                if g_scaf != n_scaf or g_strand != n_strand:
                    continue
                contained = n_start >= g_start and n_end <= g_end
                overlap = _interval_overlap_bp(g_start, g_end, n_start, n_end)
                if contained or overlap / n_len >= 0.80:
                    superseded_names.add(n_tok)
                    supersession_pairs[n_tok] = g_tag
                    supersession_audit.append(
                        f"SUPERSEDED_NATIVE {n_tok} superseded_by={g_tag} "
                        f"native={n_scaf}:{n_start}-{n_end}({n_strand}) "
                        f"gap={g_scaf}:{g_start}-{g_end}({g_strand}) "
                        f"overlap_bp={overlap}/{n_len} contained={contained}"
                    )
                    break
            # Re-find rejection: a plain gap recovery coincident with the
            # native duplicates it; drop the recovery.
            for g_scaf, g_start, g_end, g_strand, g_tag in plain_gap_loci:
                if g_scaf != n_scaf or g_strand != n_strand:
                    continue
                contained = n_start >= g_start and n_end <= g_end
                overlap = _interval_overlap_bp(g_start, g_end, n_start, n_end)
                if contained or overlap / n_len >= 0.80:
                    refind_rejects.add(g_tag)
                    supersession_audit.append(
                        f"REJECTED_REFIND {g_tag} duplicates_native={n_tok} "
                        f"native={n_scaf}:{n_start}-{n_end}({n_strand}) "
                        f"gap={g_scaf}:{g_start}-{g_end}({g_strand}) "
                        f"overlap_bp={overlap}/{n_len} contained={contained}"
                    )
    # Drop rejected re-find gaps from the surviving set and worker GFF.
    if refind_rejects:
        surviving_gaps = [
            r for r in surviving_gaps
            if (r.final_tag or r.tag) not in refind_rejects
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
            (r.final_tag or r.tag): r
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
    clusters_by_gene = _parse_resolve_clusters(cluster_csv_path)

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
    gene_to_gap: Dict[str, List[Recovery]] = defaultdict(list)
    gap_total_hits = 0
    total_gaps = 0
    total_hits = 0
    _debug_level = args.debug
    # Per-window rows; consumed at end to build exonfinder_search.csv.
    search_window_rows: List[Dict[str, Any]] = []

    t_gap_insert = time()
    for gi, result in enumerate(rust_output["results"]):
        gene_name = genes[gi] if gi < len(genes) else "?"
        gaps = result["gaps"]
        hits = result["hits"]
        all_log.extend(result["log"])
        total_gaps += gaps
        total_hits += hits

        # Process gap candidates from this gene's result
        gap_cands = result.get("gap_candidates", [])
        if not gap_cands:
            continue

        gene = gene_name.removesuffix(".gz")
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

        # Precompute header prefix/suffix once per gene
        header_fields = template_header.split("|")
        _has_fields = len(header_fields) > 5
        if _has_fields:
            _hdr_prefix = "|".join(header_fields[:3]) + "|"
            _hdr_suffix = "|" + "|".join(header_fields[6:]) if len(header_fields) > 6 else ""

        gene_csv_key = gene_aa_file.removesuffix(".gz")
        gene_key = gene_csv_key
        for ci, cand in enumerate(gap_cands):
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            gap_tag = f"_TMPGAP_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            if _has_fields:
                gap_header = f"{_hdr_prefix}{gap_tag}|{cand['frame']}|1{_hdr_suffix}"
            else:
                gap_header = template_header

            gene_to_gap[gene_aa_file].append(
                (cand, gap_header, gap_tag, gene_key)
            )
            gap_total_hits += 1

            if _debug_level:
                row_type = "mxe" if cand.get("mxe_slot_node") else "gap"
                search_window_rows.append({
                    "type": row_type,
                    "gene": gene_key,
                    "scaffold": cand["scaffold"],
                    "strand": cand["strand"],
                    "frame": cand["frame"],
                    "window_start": cand.get("gap_start"),
                    "window_end": cand.get("gap_end"),
                    "hit_start": cand["hit_start"],
                    "hit_end": cand["hit_end"],
                    "cluster_key": cand.get("cluster_key", ""),
                    "tag": gap_tag,
                    "node_a": cand.get("node_a_name", ""),
                    "node_b": cand.get("node_b_name", ""),
                })

    print(f"  Gap candidate insertion: {time() - t_gap_insert:.2f}s ({gap_total_hits} candidates across {len(gene_to_gap)} genes)")

    t_flank_start = time()
    tmpdir = get_temp_dir()
    flank_log: List[str] = rust_output.get("flank_log", [])
    flank_candidates_raw = rust_output.get("flank_candidates", [])
    gene_to_flank: Dict[str, List[Recovery]] = defaultdict(list)
    flank_total_hits = 0

    for fc in flank_candidates_raw:
        gene = fc["gene"]
        candidates = fc["candidates"]
        if not candidates:
            continue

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

        template_header = None
        for h, _s in gene_records:
            if not h.endswith("."):
                template_header = h
                break
        if template_header is None:
            continue

        gene_base = gene.split(".")[0]

        seen_coords = set()
        deduped = []
        for cand in candidates:
            key = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])
            if key not in seen_coords:
                seen_coords.add(key)
                deduped.append(cand)
        candidates = deduped

        for ci, cand in enumerate(candidates):
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            flank_tag = f"_TMPFLANK_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            header_fields = template_header.split("|")
            if len(header_fields) > 5:
                header_fields[3] = flank_tag
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            flank_header = "|".join(header_fields)

            gff_nodes[flank_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            gene_to_flank[gene_aa_file].append(
                (cand, flank_header, flank_tag, gene)
            )
            flank_total_hits += 1

            search_window_rows.append({
                "type": "flank",
                "gene": gene_aa_file.removesuffix(".gz"),
                "scaffold": cand["scaffold"],
                "strand": cand["strand"],
                "frame": cand["frame"],
                "window_start": cand.get("gap_start"),
                "window_end": cand.get("gap_end"),
                "hit_start": cand["hit_start"],
                "hit_end": cand["hit_end"],
                "cluster_key": cand.get("cluster_key", ""),
                "tag": flank_tag,
                "node_a": cand.get("node_name", ""),
                "node_b": "",
            })

    t_flank_insert = time()
    print(f"  Flank candidate insertion: {t_flank_insert - t_flank_start:.2f}s ({flank_total_hits} candidates across {len(gene_to_flank)} genes)")

    # Post-processing: hmm_align, column_cull, codon_map_nt
    kicked_headers: set = set()
    all_kicked_nodes: set = set()
    compress = args.compress
    input_nt_path = str(input_folder / "nt")
    table = args.table

    _log_dir = path.join(str(orthoset_root), "logs") if _debug_level else None

    taxa = path.basename(str(folder).rstrip("/\\"))

    use_pool = args.processes > 1
    jobs = []
    if use_pool:
        _cand_tmpdir = path.join(tmpdir, "ef_candidates")
        makedirs(_cand_tmpdir, exist_ok=True)
    for aa_file in all_genes:
        flank = gene_to_flank.get(aa_file)
        gap = gene_to_gap.get(aa_file)

        if use_pool:
            flank_path = None
            if flank:
                flank_path = path.join(_cand_tmpdir, aa_file + ".flank.json")
                with open(flank_path, "wb") as f:
                    f.write(mjson.encode(flank))

            gap_path = None
            if gap:
                gap_path = path.join(_cand_tmpdir, aa_file + ".gap.json")
                with open(gap_path, "wb") as f:
                    f.write(mjson.encode(gap))

            jobs.append(GeneJob(
                aa_file=aa_file,
                input_aa_path=input_aa_path,
                input_nt_path=input_nt_path,
                out_aa_path=out_aa_path,
                out_nt_path=out_nt_path,
                flank_raw_path=flank_path,
                gap_raw_path=gap_path,
                compress=compress,
                table=table,
                verbose=args.verbose,
                debug_level=_debug_level,
                log_dir=_log_dir,
                taxa=taxa,
                skip_exon_split=getattr(args, "skip_exon_split", False),
                disable_column_cull=args.disable_column_cull,
            ))
        else:
            jobs.append(GeneJob(
                aa_file=aa_file,
                input_aa_path=input_aa_path,
                input_nt_path=input_nt_path,
                out_aa_path=out_aa_path,
                out_nt_path=out_nt_path,
                flank_raw_path=None,
                gap_raw_path=None,
                compress=compress,
                table=table,
                verbose=args.verbose,
                debug_level=_debug_level,
                log_dir=_log_dir,
                taxa=taxa,
                skip_exon_split=getattr(args, "skip_exon_split", False),
                disable_column_cull=args.disable_column_cull,
                flank_raw_mem=flank,
                gap_raw_mem=gap,
            ))

    t_post_start = time()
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
    total_hmm = total_cull = total_nt = total_flank = total_gap = total_finalize = 0.0

    flank_survived = gap_survived = 0
    flank_recovered_log: List[str] = []
    gap_recovered_log: List[str] = []
    all_rejections: List[str] = []
    all_renames: Dict[str, Dict[str, str]] = defaultdict(dict)
    all_split_calc_log: List[str] = []
    all_split_trim: Dict[str, Tuple[int, int]] = {}
    gene_states: Dict[str, GeneState] = {}
    split_kicked_final_tags: Set[str] = set()
    # Supersession payload accumulated from workers (decided pre-split).
    supersession_map: Dict[str, Dict[str, str]] = defaultdict(dict)
    superseded_audit_lines: List[str] = []

    def _gene_state(gene_key: str) -> GeneState:
        gs = gene_states.get(gene_key)
        if gs is None:
            gs = GeneState(gene_key=gene_key)
            gene_states[gene_key] = gs
        return gs

    for gr in results:
        gene_kicked = gr.kicked_headers
        gene_nodes = gr.kicked_nodes
        surviving_flanks = gr.surviving_flanks
        surviving_gaps = gr.surviving_gaps
        gene_rejections = gr.rejection_log
        gene_timings = gr.timings
        gene_split_trim = gr.split_trim
        gene_split_calc_log = gr.split_calc_log
        gene_split_kicked_tags = gr.split_kicked_tags
        gene_gff_lines = gr.gff_lines
        gene_recovered_log = gr.recovered_log
        gene_node_occupancy = gr.node_occupancy
        gene_key = gr.gene_key
        gene_supersession_pairs = gr.supersession_pairs
        gene_supersession_audit = gr.supersession_audit

        # kicked_nodes already includes superseded natives (merged in-worker).
        kicked_headers.update(gene_kicked)
        all_kicked_nodes.update(gene_nodes)
        all_rejections.extend(gene_rejections)
        if gene_supersession_pairs:
            supersession_map[gene_key].update(gene_supersession_pairs)
        if gene_supersession_audit:
            superseded_audit_lines.extend(gene_supersession_audit)
        total_hmm += gene_timings[0]
        total_cull += gene_timings[1]
        total_nt += gene_timings[2]
        total_flank += gene_timings[3] if len(gene_timings) > 3 else 0.0
        total_gap += gene_timings[4] if len(gene_timings) > 4 else 0.0
        total_finalize += gene_timings[5] if len(gene_timings) > 5 else 0.0

        gs = _gene_state(gene_key)
        for _r in (*surviving_flanks, *surviving_gaps):
            gs.recoveries.append(_r)
        if gene_nodes:
            gs.kicked_nodes.update(gene_nodes)
        if gene_node_occupancy:
            gs.node_occupancy = gene_node_occupancy

        flank_survived += len(surviving_flanks)
        gap_survived += len(surviving_gaps)

        # Collect worker-produced GFF lines and logs
        all_gff_lines.extend(gene_gff_lines)
        flank_recovered_log.extend([l for l in gene_recovered_log if "FLANK_" in l])
        gap_recovered_log.extend([l for l in gene_recovered_log if "GAP_" in l])

        # Register gff_nodes from worker results
        for _r in (*surviving_flanks, *surviving_gaps):
            if _r.final_tag:
                gff_nodes[_r.final_tag] = (
                    _r.locus.scaffold, _r.locus.bp_start, _r.locus.bp_end, _r.locus.strand,
                )

        # Build rename map from worker-assigned tags
        gene_rename_map: Dict[str, str] = {}
        for _r in (*surviving_flanks, *surviving_gaps):
            if _r.final_tag and _r.tag != _r.final_tag:
                gene_rename_map[_r.tag] = _r.final_tag
        if gene_rename_map:
            all_renames[gene_key] = gene_rename_map

        # Accumulate split data
        if gene_split_calc_log:
            all_split_calc_log.extend(gene_split_calc_log)
        for node_name, (l, r) in gene_split_trim.items():
            prev_l, prev_r = all_split_trim.get(node_name, (0, 0))
            all_split_trim[node_name] = (prev_l + l, prev_r + r)
        split_kicked_final_tags.update(gene_split_kicked_tags)

    if split_kicked_final_tags:
        for _gs in gene_states.values():
            _gs.recoveries = [
                r for r in _gs.recoveries
                if (r.final_tag or r.tag) not in split_kicked_final_tags
            ]
            _gs.finalize_cassettes()

    def _gff_name(parts: List[str]) -> Optional[str]:
        for attr in parts[8].split(";"):
            a = attr.strip()
            if a.startswith("Name="):
                return a[5:]
        return None

    if kicked_headers:
        kicked_gff_nodes = {_tag_from_header(h) for h in kicked_headers}
        kicked_gff_nodes.discard("")
        all_gff_lines = [
            line for line in all_gff_lines
            if not (
                len(line.split("\t")) >= 9
                and _gff_name(line.split("\t")) in kicked_gff_nodes
            )
        ]

    if all_split_trim:
        rec_by_final_tag: Dict[str, Recovery] = {
            r.final_tag: r for _gs in gene_states.values() for r in _gs.recoveries
            if r.final_tag is not None
        }
        rewritten: List[str] = []
        for line in all_gff_lines:
            if not line or line.startswith("#"):
                rewritten.append(line)
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                rewritten.append(line)
                continue
            name = _gff_name(parts)
            rec = rec_by_final_tag.get(name) if name else None
            if rec is None or not name.startswith(("FLANK_", "GAP_")):
                rewritten.append(line)
                continue
            s, e = rec.locus.bp_start, rec.locus.bp_end
            if s >= e:
                rewritten.append(line)
                continue
            parts[3], parts[4] = str(s), str(e)
            new_aa_len = (e - s) // 3
            attrs = parts[8].split(";")
            for idx, a in enumerate(attrs):
                a_stripped = a.strip()
                if "aa_len=" in a_stripped:
                    prefix, _, rest = a_stripped.partition("aa_len=")
                    tail = rest.split(",", 1)
                    attrs[idx] = f"{prefix}aa_len={new_aa_len}" + (
                        "," + tail[1] if len(tail) > 1 else ""
                    )
            parts[8] = ";".join(attrs)
            rewritten.append("\t".join(parts))
        all_gff_lines = rewritten

    print(f"  Post-processing: {t_post_end - t_post_start:.2f}s ({len(jobs)} genes)")
    print(f"    hmm_align:    {total_hmm:.2f}s")
    print(f"    column_cull:  {total_cull:.2f}s")
    print(f"    gap_dedup:    {total_gap:.2f}s")
    print(f"    codon_map_nt: {total_nt:.2f}s")

    # Write logs
    log_dir = path.join(str(orthoset_root), "logs")
    makedirs(log_dir, exist_ok=True)

    # Bulk Rust DP traces gated behind verbose debug.
    if _debug_level >= 2:
        with open(path.join(log_dir, "internal_search.log"), "w") as f:
            f.write("\n".join(all_log))
        if flank_log:
            with open(path.join(log_dir, "flanking_search.log"), "w") as f:
                f.write("\n".join(flank_log))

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

    if all_renames and all_rejections:
        flat_rename: Dict[str, str] = {}
        for rmap in all_renames.values():
            flat_rename.update(rmap)
        if flat_rename:
            ordered_tmps = sorted(flat_rename, key=len, reverse=True)
            tmp_pattern = re.compile("|".join(re.escape(k) for k in ordered_tmps))
            all_rejections = [
                tmp_pattern.sub(
                    lambda m: f"{flat_rename[m.group(0)]} (tmp={m.group(0)})",
                    line,
                )
                for line in all_rejections
            ]

    actual_rejections = [
        r for r in all_rejections
        if not r.startswith(("CASSETTE_DETECTED", "GROUP_SUMMARY", "DEBUG"))
    ]

    if actual_rejections:
        with open(path.join(log_dir, "exonfinder_rejections.log"), "w") as f:
            f.write(f"# ExonFinder rejections: {len(actual_rejections)} candidates rejected\n\n")
            f.write("\n".join(actual_rejections))
            f.write("\n")

    # Exon-split calc is deep-debug detail.
    if _debug_level >= 2 and all_split_calc_log:
        with open(path.join(log_dir, "exon_split_calc.log"), "w") as f:
            f.write("\n".join(all_split_calc_log))
            f.write("\n")

    # Search-window log: per-window, per-gene, and global tallies.
    # Built from search_window_rows (gap + flank insertions), survivor tags
    # gathered from post-processing, and the rejection reason histogram.
    if _debug_level:
        # Pull survivor tags by walking the results list again.
        survivor_tags: Set[str] = set()
        for r in results:
            surv_flanks = r.surviving_flanks
            surv_gaps = r.surviving_gaps
            for rec in surv_flanks:
                survivor_tags.add(rec.tag)
            for rec in surv_gaps:
                survivor_tags.add(rec.tag)
        # Aggregate per window, pooling across reading frames. Gap/MXE windows
        # key on (type, gene, scaffold, strand, node_a, node_b, window_start,
        # window_end); flank windows key on (type, gene, scaffold, strand,
        # node_a, hit_start, hit_end).
        _csv_fields = [
            "type", "gene", "scaffold", "strand",
            "gap_size_bp", "window_start", "window_end",
            "node_a", "node_b",
            "n_orfs", "n_kept", "n_rejected",
        ]
        windows: Dict[Tuple, Dict[str, Any]] = {}
        for w in search_window_rows:
            ws = w.get("window_start")
            we = w.get("window_end")
            if w["type"] == "flank":
                key = ("flank", w["gene"], w["scaffold"], w["strand"],
                       w.get("node_a", ""), w["hit_start"], w["hit_end"])
            else:
                key = (w["type"], w["gene"], w["scaffold"], w["strand"],
                       w.get("node_a", ""), w.get("node_b", ""), ws, we)
            agg = windows.get(key)
            if agg is None:
                gap_bp = abs(we - ws) if (ws is not None and we is not None) else ""
                agg = {
                    "type": w["type"],
                    "gene": w["gene"],
                    "scaffold": w["scaffold"],
                    "strand": w["strand"],
                    "gap_size_bp": gap_bp,
                    "window_start": "" if w["type"] == "flank" else ws,
                    "window_end": "" if w["type"] == "flank" else we,
                    "node_a": w.get("node_a", ""),
                    "node_b": w.get("node_b", ""),
                    "n_orfs": 0,
                    "n_kept": 0,
                    "n_rejected": 0,
                }
                windows[key] = agg
            agg["n_orfs"] += 1
            if w["tag"] in survivor_tags:
                agg["n_kept"] += 1
            else:
                agg["n_rejected"] += 1

        with open(path.join(log_dir, "exonfinder_search.csv"), "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=_csv_fields)
            writer.writeheader()
            for agg in windows.values():
                writer.writerow(agg)

    for _gs in gene_states.values():
        _gs.finalize_cassettes()

    t_csv_start = time()

    def _apply_insertions(node_tokens, insertions):
        for new_node, after_node, before_node in insertions:
            if before_node and not any(
                t == before_node for t in node_tokens if not _is_recovered_token(t)
            ):
                continue
            for ni, token in enumerate(node_tokens):
                if token == after_node:
                    node_tokens.insert(ni + 1, new_node)
                    break
        return node_tokens

    def _gap_applies_to_isoform(
        gap_data_cols: frozenset,
        base_flanks: Tuple[str, str],
        iso: IsoState,
    ) -> Tuple[bool, Optional[str], str]:
        node_a, node_b = base_flanks
        iso_tokens = iso.raw_tokens
        share_a = node_a and node_a in iso_tokens
        share_b = node_b and node_b in iso_tokens
        if not (share_a or share_b):
            return False, None, "no_shared_flank"
        if not gap_data_cols:
            return True, None, "accepted(no_data_cols)"

        occupancy = slot_state(gap_data_cols, iso)
        gap_first = min(gap_data_cols)
        gap_last = max(gap_data_cols)
        unfilled_frac = (
            (occupancy.total - occupancy.cover) / occupancy.total
            if occupancy.total > 0 else 1.0
        )
        cover_str = f"cover={occupancy.cover}/{occupancy.total}"
        share_str = f"shared_a={bool(share_a)},shared_b={bool(share_b)}"

        if occupancy.kind == SlotKind.AUTHORITATIVE_FILL:
            if occupancy.tok_cols is not None:
                tok_lo, tok_hi = occupancy.tok_cols
                return False, None, (
                    f"AUTHORITATIVE_FILL(by={occupancy.by},"
                    f"tok_cols={tok_lo}-{tok_hi},"
                    f"gap_cols={gap_first}-{gap_last},{cover_str})"
                )
            return False, None, (
                f"AUTHORITATIVE_FILL(by={occupancy.by},"
                f"unfilled={unfilled_frac:.2f}<{_GAP_ISOFORM_UNFILLED_THRESHOLD},"
                f"{cover_str})"
            )

        if occupancy.kind == SlotKind.PARTIAL and _PARTIAL_SLOT_POLICY == "reject":
            return False, None, (
                f"PARTIAL_REJECTED(by={occupancy.by},"
                f"unfilled={unfilled_frac:.2f},{cover_str},{share_str})"
            )

        # EMPTY, OUT_OF_SCAN_SCOPE, or PARTIAL-with-accept-policy: accept.
        best_tok: Optional[str] = None
        best_last = -1
        for tok in iso_tokens:
            if _is_recovered_token(tok):
                continue
            cols = iso.node_occupancy.get(tok)
            if not cols:
                continue
            last = max(cols)
            if last < gap_first and last > best_last:
                best_last = last
                best_tok = tok

        if best_tok is None and share_b and node_b:
            try:
                j = iso_tokens.index(node_b) - 1
                while j >= 0 and _is_recovered_token(iso_tokens[j]):
                    j -= 1
                if j >= 0:
                    best_tok = iso_tokens[j]
            except ValueError:
                pass

        return True, best_tok, (
            f"{occupancy.kind.upper()}(unfilled={unfilled_frac:.2f},"
            f"{cover_str},{share_str})"
        )

    iso_gap_log: List[str] = []

    if gene_states and path.exists(cluster_csv_path):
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

                # Rust may give us .gz or non-.gz; try both.
                gs = gene_states.get(gene_file_csv) or gene_states.get(gene_file_csv + ".gz")
                if gs is None:
                    continue

                base_gaps = gs.base_gaps_for_propagation(base_key_csv)
                if not base_gaps:
                    continue

                iso_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                if not iso_tokens:
                    continue

                iso_native_recoveries = gs.by_cluster(c_key_csv)

                _scan_lo, _scan_hi = -1, -1
                for _tok in iso_tokens:
                    if _is_recovered_token(_tok):
                        continue
                    _cols = gs.node_occupancy.get(_tok)
                    if _cols:
                        _tlo, _thi = min(_cols), max(_cols)
                        if _scan_lo == -1 or _tlo < _scan_lo:
                            _scan_lo = _tlo
                        if _thi > _scan_hi:
                            _scan_hi = _thi
                if _scan_lo == -1:
                    _scan_lo, _scan_hi = 0, -1

                iso_state = IsoState(
                    iso_key=c_key_csv,
                    raw_tokens=iso_tokens,
                    native_recoveries=iso_native_recoveries,
                    scan_scope=(_scan_lo, _scan_hi),
                    node_occupancy=gs.node_occupancy,
                )

                for gap_rec in base_gaps:
                    node_a = gap_rec.gap_anchor.node_a
                    node_b = gap_rec.gap_anchor.node_b
                    gap_data_cols = gap_rec.locus.msa_cols
                    gap_tag = gap_rec.final_tag or gap_rec.tag
                    accepted, iso_after, reason = _gap_applies_to_isoform(
                        gap_data_cols, (node_a, node_b), iso_state,
                    )
                    iso_gap_log.append(
                        f"gene={gene_file_csv} iso={c_key_csv} gap={gap_tag} "
                        f"base_flanks=({node_a},{node_b}) -> "
                        f"{'ACCEPT' if accepted else 'REJECT'} {reason}"
                        + (f" iso_after={iso_after}" if iso_after else "")
                    )
                    if accepted:
                        anchor = iso_after if iso_after else node_a
                        gap_rec.iso_applies.append(IsoApply(
                            iso_key=c_key_csv,
                            anchor_node=anchor,
                            slot_kind=SlotKind.EMPTY,
                        ))

    cassette_recs_all: List[Tuple[str, Recovery]] = [
        (gk, r) for gk, _gs in gene_states.items()
        for r in _gs.cassette_recoveries()
    ]
    cassette_entries = [r for r in all_rejections if r.startswith("CASSETTE_DETECTED")]
    group_summary_entries = [r for r in all_rejections if r.startswith("GROUP_SUMMARY")]


    # Populated by the CSV emit loop below; read after to surface
    # CASSETTE_EMISSION_ORPHAN entries (cassette groups that survived
    # dedup + rep promotion but never had alts emitted -- a smoking gun
    # for lookup-key mismatches between the indexer and the writer).
    cassette_emitted_clusters: Set[Tuple[str, str]] = set()

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    if path.exists(cluster_csv_path):
        with open(cluster_csv_path) as fp:
            csv_lines = fp.readlines()

        metrics_ctx_cache: Dict[
            str, Tuple[Dict[str, Tuple[set, str]], set, float]
        ] = {}

        def _get_metrics_ctx(
            gene_file_token: str,
        ) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
            if gene_file_token in metrics_ctx_cache:
                return metrics_ctx_cache[gene_file_token]
            aa_path = path.join(out_aa_path, gene_file_token)
            if not path.exists(aa_path):
                gz_path = aa_path + ".gz"
                if path.exists(gz_path):
                    aa_path = gz_path
            ctx = _build_gene_metrics_ctx(aa_path)
            metrics_ctx_cache[gene_file_token] = ctx
            return ctx

        def _emit_row(out_fields: List[str], fp_) -> None:
            nd, rc, mrl = _get_metrics_ctx(out_fields[0])
            row_tokens = [t.strip() for t in out_fields[6].split("; ") if t.strip()]
            cov, ambig, ambig_frac = _recompute_cluster_metrics(
                row_tokens, nd, rc, mrl,
            )
            out_fields[3] = f"{cov}"
            out_fields[4] = f"{ambig}"
            out_fields[5] = f"{ambig_frac}"
            fp_.write(",".join(out_fields) + "\n")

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

                gs = gene_states.get(gene_file) or gene_states.get(gene_file + ".gz")

                if gs is not None:
                    if "_" in c_key:
                        insertions = (
                            gs.iso_propagation_anchors(c_key)
                            + gs.gap_insertions_for_cluster(c_key)
                        )
                    else:
                        insertions = gs.gap_insertions_for_cluster(c_key)
                    m_ins = gs.flank_insertions()
                else:
                    insertions = []
                    m_ins = []

                if not insertions:
                    insertions = None

                has_cassette = (
                    gs is not None
                    and gs.cassette_rep_for(c_key) is not None
                )

                gene_kicks = gs.kicked_nodes if gs is not None else set()
                gene_subs = supersession_map.get(gene_file, {})

                if not insertions and not m_ins and not has_cassette:
                    if gene_kicks or gene_subs:
                        node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                        new_tokens = [gene_subs.get(t, t) for t in node_tokens if t not in gene_kicks]
                        if new_tokens == node_tokens:
                            fp.write(line)
                            continue
                        if not new_tokens:
                            continue
                        fields[6] = "; ".join(new_tokens)
                        fields[2] = str(len(new_tokens))
                        _emit_row(fields, fp)
                    else:
                        fp.write(line)
                    continue

                node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                node_tokens = [gene_subs.get(t, t) for t in node_tokens]
                if insertions:
                    node_tokens = _apply_insertions(node_tokens, insertions)

                for flank_node, adj_node, is_leading in m_ins:
                    for ni, token in enumerate(node_tokens):
                        if token == adj_node:
                            node_tokens.insert(ni if is_leading else ni + 1, flank_node)
                            break

                if gene_kicks:
                    node_tokens = [t for t in node_tokens if t not in gene_kicks]
                if not node_tokens:
                    continue

                fields[6] = "; ".join(node_tokens)
                fields[2] = str(len(node_tokens))
                _emit_row(fields, fp)

                if gs is None:
                    continue

                # Cassette alts / MXE replacements: substitute one slot token,
                # advance the iso suffix counter, write the row. base_c_key
                # keeps sibling numbering aligned with mxe_iso_counters.
                base_c_key = c_key.rsplit("_", 1)[0] if "_" in c_key else c_key
                counter_key = (gene_file, base_c_key)

                def _emit_iso(repl_tag: str, slot_token: str, cassette_type: str) -> None:
                    if slot_token not in node_tokens:
                        return
                    iso_tokens = [repl_tag if t == slot_token else t for t in node_tokens]
                    idx = mxe_iso_counters.get(counter_key, 1)
                    mxe_iso_counters[counter_key] = idx + 1
                    out_fields = list(fields)
                    out_fields[1] = f"{base_c_key}_{idx}"
                    out_fields[6] = "; ".join(iso_tokens)
                    out_fields[2] = str(len(iso_tokens))
                    while len(out_fields) < 9:
                        out_fields.append("")
                    out_fields[8] = cassette_type
                    _emit_row(out_fields, fp)

                # Cassette alts: lookup by full c_key (cassette pairs are
                # single-cluster, keyed under the cluster they were detected
                # in -- including any _N suffix).  Both base and iso rows can
                # carry their own cassette group; whichever c_key matches the
                # index is the row that emits.
                rep = gs.cassette_rep_for(c_key)
                alts = gs.cassette_alternatives(c_key)
                if rep is not None and alts:
                    rep_tag = rep.final_tag or rep.tag
                    cassette_type = (
                        alts[0].cassette.cassette_type if alts[0].cassette else "MXE"
                    )
                    for alt in alts:
                        _emit_iso(alt.final_tag or alt.tag, rep_tag, cassette_type)
                    cassette_emitted_clusters.add((gene_file, c_key))

                # MXE replacements are gene-keyed (no per-cluster index);
                # gating on base rows prevents per-iso duplication.
                if "_" not in c_key:
                    for repl_tag, slot_node, _repl_cluster in gs.mxe_replacements():
                        _emit_iso(repl_tag, slot_node, "MXE")

    t_csv_end = time()
    print(f"  CSV update: {t_csv_end - t_csv_start:.2f}s")

    if _debug_level and (
        cassette_recs_all or cassette_entries or group_summary_entries or iso_gap_log
        or superseded_audit_lines
    ):
        def _audit_region(r: Recovery) -> str:
            return f"{r.locus.scaffold}:{r.locus.bp_start}-{r.locus.bp_end}({r.locus.strand})"

        def _audit_stats(r: Recovery) -> str:
            return (f"blosum={r.score.full_blosum:.1f}%/{r.score.covered_blosum:.1f}% "
                    f"len={r.score.gap_residues}")

        per_gene_tmp_to_rec: Dict[str, Dict[str, Recovery]] = defaultdict(dict)
        for gk, _gs in gene_states.items():
            for r in _gs.recoveries:
                per_gene_tmp_to_rec[gk][r.tag] = r

        audit_lines: List[str] = []
        orphan_count = paired_count = 0
        for gene_key, rec in cassette_recs_all:
            base_kind = "FLANK" if rec.kind == "FLANK" else "GAP"
            partner_tmp = rec.cassette.partner_tag
            final_tag = rec.final_tag or rec.tag
            ctype = rec.cassette.cassette_type

            if not partner_tmp:
                audit_lines.append(
                    f"CASSETTE_ORPHAN {final_tag} kind={base_kind} type={ctype} "
                    f"reason=no_partner_tmp gene={gene_key} cluster={rec.cluster_key}"
                )
                audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
                orphan_count += 1
                continue
            partner_rec = per_gene_tmp_to_rec.get(gene_key, {}).get(partner_tmp)
            if partner_rec is None or partner_rec.final_tag is None:
                audit_lines.append(
                    f"CASSETTE_ORPHAN {final_tag} kind={base_kind} type={ctype} "
                    f"reason=partner_dropped partner_tmp={partner_tmp} "
                    f"gene={gene_key} cluster={rec.cluster_key}"
                )
                audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
                orphan_count += 1
                continue
            if partner_rec.cassette is None:
                raise RuntimeError(
                    f"cassette partner {partner_rec.final_tag} of {final_tag} "
                    f"survived but has no cassette field; bidirectional "
                    f"cassette metadata propagation broken"
                )
            audit_lines.append(
                f"CASSETTE_PAIRED {final_tag} <-> {partner_rec.final_tag} "
                f"kind={base_kind} type={ctype} cluster={rec.cluster_key}"
            )
            audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
            audit_lines.append(
                f"  {partner_rec.final_tag}: region={_audit_region(partner_rec)} "
                f"{_audit_stats(partner_rec)}"
            )
            paired_count += 1

        emission_orphans: List[str] = []
        for gk, gs in gene_states.items():
            for cluster_key, members in gs.cassette_groups_by_cluster().items():
                if len(members) < 2:
                    continue
                if (gk, cluster_key) in cassette_emitted_clusters:
                    continue
                rep = members[0]
                alt_tags = [m.final_tag or m.tag for m in members[1:]]
                emission_orphans.append(
                    f"CASSETTE_EMISSION_ORPHAN gene={gk} cluster={cluster_key} "
                    f"rep={rep.final_tag or rep.tag} "
                    f"orphaned_alts=[{','.join(alt_tags)}] "
                    f"reason=csv_writer_did_not_consume_cluster_key"
                )

        with open(path.join(log_dir, "exonfinder_cassette_audit.log"), "w") as f:
            f.write("# ExonFinder cassette/MXE audit\n\n")
            if audit_lines:
                f.write(f"=== SURVIVAL AUDIT ({paired_count} paired, {orphan_count} orphan) ===\n\n")
                f.write("\n".join(audit_lines))
                f.write("\n\n")
            f.write(f"=== EMISSION ORPHANS ({len(emission_orphans)}) ===\n\n")
            if emission_orphans:
                f.write("\n".join(emission_orphans))
                f.write("\n\n")
            if group_summary_entries:
                f.write("=== GROUP SUMMARIES ===\n\n")
                f.write("\n".join(group_summary_entries))
                f.write("\n\n")
            if cassette_entries:
                f.write("=== CASSETTE DETECTIONS ===\n\n")
                f.write("\n".join(cassette_entries))
                f.write("\n\n")
            if superseded_audit_lines:
                f.write(f"=== NATIVE SUPERSESSIONS ({len(superseded_audit_lines)}) ===\n\n")
                f.write("\n".join(superseded_audit_lines))
                f.write("\n\n")
            if iso_gap_log:
                f.write(
                    f"=== ISO GAP PROPAGATION (threshold "
                    f">={_GAP_ISOFORM_UNFILLED_THRESHOLD:.0%} unfilled) ===\n\n"
                )
                f.write("\n".join(iso_gap_log))
                f.write("\n")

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

        # Propagate native split trims to source-GFF coords. Recovery lines were
        # already rewritten above (their loci carry the trim); skip them here.
        if all_split_trim:
            trimmed_data: List[str] = []
            for line in data_lines:
                parts = line.split("\t")
                if len(parts) < 9:
                    trimmed_data.append(line)
                    continue
                name = None
                for attr in parts[8].split(";"):
                    a = attr.strip()
                    if a.startswith("Name="):
                        name = a[5:]
                        break
                trim = all_split_trim.get(name) if name else None
                if trim is None or name.startswith(("FLANK_", "GAP_")):
                    trimmed_data.append(line)
                    continue
                left, right = trim
                try:
                    s, e = int(parts[3]), int(parts[4])
                except ValueError:
                    trimmed_data.append(line)
                    continue
                # Minus strand: left/right are AA-end trims, so swap bp ends.
                if parts[6] == "-":
                    s += right * 3
                    e -= left * 3
                else:
                    s += left * 3
                    e -= right * 3
                if s > e:
                    continue  # fully trimmed away; kick handles removal
                parts[3], parts[4] = str(s), str(e)
                new_aa_len = (e - s) // 3
                attrs = parts[8].split(";")
                for idx, a in enumerate(attrs):
                    a_stripped = a.strip()
                    if "aa_len=" in a_stripped:
                        prefix, _, rest = a_stripped.partition("aa_len=")
                        tail = rest.split(",", 1)
                        attrs[idx] = f"{prefix}aa_len={new_aa_len}" + (
                            "," + tail[1] if len(tail) > 1 else ""
                        )
                parts[8] = ";".join(attrs)
                trimmed_data.append("\t".join(parts))
            data_lines = trimmed_data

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
        mxm_label.run(
            gff_path=out_gff_for_pseudo,
            csv_path=csv_out,
            aa_dir=out_aa_path,
            verbose=args.verbose,
        )

    t_pseudo_end = time()
    print(f"  Pseudogene detection: {t_pseudo_end - t_pseudo_start:.2f}s")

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
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    if isinstance(args.INPUT, str):
        return do_folder(args.INPUT, args, sub_dir)
    return False