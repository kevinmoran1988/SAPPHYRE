"""Foundational layer for exonfinder: constants, data types, helpers, PSSM
scoring, Recovery factories, and the per-gene ``GeneState`` aggregator.

The only module in the package with no dependencies on its siblings (it
pulls from stdlib, sapphyre utils, and ``sapphyre_tools`` only).
Everything else builds on it. The historical sub-modules were merged
here so callers only need one import line.

Layout:
  * Constants -- BLOSUM62, scoring thresholds, recovery-tag prefixes,
    the ``_DROP_LINE`` sentinel.
  * Data types -- NamedTuples (Locus, ScoreInfo, anchors, ...), the
    ``Recovery`` dataclass, the string-enum classes (SlotKind / PairKind),
    and the worker job/result records.
  * Helpers -- residue/gap counting, payload (mem-or-disk) loading, GFF
    rewriting, tag/column primitives, parse_fasta_str.
  * Scoring -- PSSM-vs-candidate scoring and BLOSUM-similarity.
  * Recovery factories -- ``_build_gap_recovery`` / ``_build_flank_recovery``.
  * ``GeneState`` -- per-gene aggregator used by the pipeline.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Callable, Dict, List, NamedTuple, Optional, Set, Tuple

import msgspec.json as mjson

from sapphyre_tools import compute_pssm_for_window

from ...utils.parsers import parse_fasta


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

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

# Characters that represent a gap or missing residue in an aligned AA/NT
# sequence. Centralised so the gap-set is consistent everywhere.
_GAP_CHARS = "-."

# Native-supersession / refind-rejection overlap threshold: a native is
# considered covered by a gap recovery when overlap_bp / native_len >= this.
_NATIVE_OVERLAP_FRAC = 0.80

# Window scoring thresholds shared by the flank scan and the gap scan.
_MIN_GAP_RESIDUES = 15
_MIN_COVERED_PCT = 20.0

_MIN_AA_AFTER_SPLIT = 15

_FINAL_RECOVERY_PREFIXES = ("FLANK_", "GAP_")
_ALL_RECOVERY_PREFIXES = ("DP_", "GAP_", "FLANK_")
_TEMP_RECOVERY_PREFIXES = ("GAP_", "FLANK_", "_TMPGAP_", "_TMPFLANK_")

# Sentinel returned by `_rewrite_gff_lines` span resolvers to mean "this
# feature collapsed; drop the line entirely". Distinct from None (which
# means "pass the line through unchanged").
_DROP_LINE = "drop"


# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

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

    @property
    def current_tag(self) -> str:
        """final_tag once assigned, otherwise the temp tag used during scan."""
        return self.final_tag or self.tag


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
    timings: List[Tuple[str, float, float]]  # (stage, start_wall, end_wall)
    split_trim: Dict[str, Tuple[int, int]]
    split_calc_log: List[str]
    split_kicked_tags: Set[str]
    gff_lines: List[str]
    recovered_log: List[str]
    node_occupancy: Dict[str, Set[int]]
    gene_key: str
    supersession_pairs: Dict[str, str]
    supersession_audit: List[str]


class _WindowScore(NamedTuple):
    """Result of scoring an aligned candidate against a window PSSM."""
    gap_residues: int
    blosum_pct: float
    covered_pct: float
    scored_cols: int
    pssm_total_cols: int
    win_start: int
    win_end: int


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _count_residues(seq: str) -> int:
    """Count non-gap characters in an aligned sequence."""
    return sum(1 for ch in seq if ch not in _GAP_CHARS)


_UNGAP_TRANSLATION = str.maketrans("", "", "-.")


def _ungap(seq: str) -> str:
    """Strip gap characters from an aligned sequence.

    Single-pass C-level deletion via ``str.translate`` -- faster than chained
    ``replace`` calls, which would allocate an intermediate string.
    """
    return seq.translate(_UNGAP_TRANSLATION)


def _load_payload(
    mem: Optional[List[Tuple[dict, str, str, str]]],
    raw_path: Optional[str],
):
    """Yield raw flank/gap entries from whichever source is populated.

    When the worker job carries entries in memory (single-process path) they
    are yielded directly; otherwise the msgspec-encoded JSON file at
    ``raw_path`` is decoded and yielded. Yields nothing if both are absent.
    """
    if mem is not None:
        for entry in mem:
            yield entry
        return
    if raw_path:
        with open(raw_path, "rb") as f:
            for entry in mjson.decode(f.read()):
                yield entry


def _set_gff_aa_len(parts: List[str], new_aa_len: int) -> None:
    """Rewrite the ``aa_len=N`` token inside the attrs column (parts[8])
    in-place, preserving any prefix and trailing attributes."""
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


def _gff_name(parts: List[str]) -> Optional[str]:
    """Pull the Name= attribute out of a parsed GFF row, or None."""
    for attr in parts[8].split(";"):
        a = attr.strip()
        if a.startswith("Name="):
            return a[5:]
    return None


def _rewrite_gff_lines(
    lines: List[str],
    span_for: Callable,
) -> List[str]:
    """Walk GFF lines and apply per-line bp_start/bp_end overrides.

    ``span_for(parts, name)`` decides what to do with each data line:
      * ``None``           -> pass the line through unchanged
      * ``_DROP_LINE``     -> omit the line from output (feature collapsed)
      * ``(s, e)``         -> rewrite bp_start/bp_end and aa_len=

    Comments and malformed (< 9 column) rows always pass through unchanged.
    """
    out: List[str] = []
    for line in lines:
        if not line or line.startswith("#"):
            out.append(line)
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            out.append(line)
            continue
        result = span_for(parts, _gff_name(parts))
        if result is None:
            out.append(line)
            continue
        if result == _DROP_LINE:
            continue
        s, e = result
        parts[3], parts[4] = str(s), str(e)
        _set_gff_aa_len(parts, (e - s) // 3)
        out.append("\t".join(parts))
    return out


def _is_recovered_token(token: str) -> bool:
    """Any-stage recovery token (post-rename + pre-DP tags)."""
    return token.startswith(_ALL_RECOVERY_PREFIXES)


def _is_final_recovery_tag(tag: str) -> bool:
    """Recovery tag after final naming (FLANK_<gene>_N / GAP_<gene>_N)."""
    return tag.startswith(_FINAL_RECOVERY_PREFIXES)


def _is_temp_or_final_recovery(tag: str) -> bool:
    """Recovery tag in either temp form (`_TMPGAP_…`) or final form, used
    only by run_final_split where both can be in play simultaneously."""
    return tag.startswith(_TEMP_RECOVERY_PREFIXES)


def _tag_from_header(hdr: str) -> str:
    parts = hdr.split("|")
    return parts[3] if len(parts) > 3 else hdr


def _seq_residue_bounds(seq: str) -> Tuple[int, int]:
    """(first, last) residue column indices; (-1, -1) if all-gap."""
    first = last = -1
    for col in range(len(seq)):
        if seq[col] not in _GAP_CHARS:
            if first == -1:
                first = col
            last = col
    return first, last


def _data_cols(seq: str) -> Set[int]:
    """Set of column indices holding a residue (non-gap, non-dot)."""
    return {i for i, ch in enumerate(seq) if ch not in _GAP_CHARS}


def _interval_overlap_bp(
    start_a: int, end_a: int, start_b: int, end_b: int,
) -> int:
    """Inclusive-coordinate genomic overlap in bp; 0 if disjoint."""
    return max(0, min(end_a, end_b) - max(start_a, start_b) + 1)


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


def parse_fasta_str(filepath):
    for header, seq in parse_fasta(filepath):
        yield (str(header) if isinstance(header, int) else header), seq


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------

def _score_candidate(
    seq: str,
    pssm: Dict[int, Tuple[Dict[str, float], float]],
) -> Tuple[float, float, int]:
    cand_total = 0.0
    max_total = 0.0
    scored_cols = 0
    for col, (scores, col_max) in pssm.items():
        if col >= len(seq) or seq[col] in _GAP_CHARS:
            continue
        cand_total += scores.get(seq[col].upper(), -4.0)
        max_total += col_max
        scored_cols += 1
    return cand_total, max_total, scored_cols


def _score_window(
    seq: str,
    ref_seqs_culled: List[str],
    win_start: int,
    win_end: int,
    window_cache: Dict,
) -> _WindowScore:
    """Compute (or fetch cached) PSSM for ``[win_start, win_end)`` and score
    ``seq`` against it. The cache holds the heavy PSSM tuple keyed by window."""
    key = (win_start, win_end)
    cached = window_cache.get(key)
    if cached is None:
        ref_data_cols, pssm, full_max = compute_pssm_for_window(
            ref_seqs_culled, win_start, win_end
        )
        window_cache[key] = (ref_data_cols, pssm, full_max)
    else:
        ref_data_cols, pssm, full_max = cached
    gap_residues = sum(
        1 for col in ref_data_cols
        if col < len(seq) and seq[col] not in _GAP_CHARS
    )
    cand_total, max_total, scored_cols = _score_candidate(seq, pssm)
    blosum_pct = (cand_total / full_max * 100.0) if full_max > 0 else 0.0
    covered_pct = (cand_total / max_total * 100.0) if max_total > 0 else 0.0
    return _WindowScore(
        gap_residues=gap_residues,
        blosum_pct=blosum_pct,
        covered_pct=covered_pct,
        scored_cols=scored_cols,
        pssm_total_cols=len(pssm),
        win_start=win_start,
        win_end=win_end,
    )


def _blosum_identity(seq_a: str, seq_b: str) -> float:
    if not seq_a or not seq_b:
        return 0.0
    n = min(len(seq_a), len(seq_b))
    scored = 0
    matched = 0
    for i in range(n):
        a = seq_a[i]
        b = seq_b[i]
        if a in _GAP_CHARS or b in _GAP_CHARS:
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


# ---------------------------------------------------------------------------
# Recovery factories
# ---------------------------------------------------------------------------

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


# ---------------------------------------------------------------------------
# GeneState aggregator
# ---------------------------------------------------------------------------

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
                self.cassette_rep_tags.add(rep.current_tag)

    def _is_cassette_alt(self, r: Recovery) -> bool:
        if r.cassette is None:
            return False
        return (r.current_tag) not in self.cassette_rep_tags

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
            (r.current_tag, r.gap_anchor.node_a, r.gap_anchor.node_b)
            for r in self.recoveries
            if r.kind == "GAP"
            and r.mxe_anchor is None
            and r.cluster_key == cluster_key
            and not self._is_cassette_alt(r)
        ]

    def flank_insertions(self) -> List[Tuple[str, str, bool, str]]:
        return [
            (
                r.current_tag,
                r.flank_anchor.adj_node,
                r.flank_anchor.is_leading,
                r.locus.strand,
            )
            for r in self.recoveries
            if r.kind == "FLANK" and not self._is_cassette_alt(r)
        ]

    def mxe_replacements(self) -> List[Tuple[str, str, str]]:
        return [
            (r.current_tag, r.mxe_anchor.slot_node, r.cluster_key)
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
        keying by full cluster_key is the natural index.

        Sort picks the *rep* (members[0]) as the member genomically closest
        to its cassette anchor:

        * FLANK cassettes share a single ``adj_node``. The flank that sits
          immediately adjacent to ``adj_node`` in the protein-reading
          direction is the rep; the more distant alternative becomes
          ``_N``. The XOR ``is_leading != (strand == '-')`` encodes
          "MSA direction, reversed on '-' strand" and equals True iff
          the closer-to-adj_node member has the *higher* bp.
        * GAP/MXE cassettes have two flanking anchors so "closer" is
          ill-defined; keep the legacy genomic-first-in-protein-reading
          convention.
        """
        groups: Dict[str, List[Recovery]] = defaultdict(list)
        for r in self.recoveries:
            if r.cassette is not None:
                groups[r.cluster_key].append(r)
        for members in groups.values():
            if len(members) >= 2:
                r0 = members[0]
                if r0.flank_anchor is not None:
                    descending = r0.flank_anchor.is_leading != (
                        r0.locus.strand == "-"
                    )
                else:
                    descending = r0.locus.strand == "-"
                members.sort(key=lambda r: r.locus.bp_start, reverse=descending)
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
                        r.current_tag,
                        ia.anchor_node or "",
                        None,
                    ))
        return out


__all__ = [
    # Constants
    "_BLOSUM62",
    "_GAP_ISOFORM_UNFILLED_THRESHOLD",
    "_SLOT_AUTHORITATIVE_THRESHOLD",
    "_PARTIAL_SLOT_POLICY",
    "_DEDUP_MAX_OVERLAP",
    "_MIN_CASSETTE_SIZE_RATIO",
    "_MIN_CASSETTE_COL_OVERLAP",
    "_MIN_CASSETTE_COL_OVERLAP_LARGER",
    "_MIN_INTRON_BP",
    "_GAP_CHARS",
    "_NATIVE_OVERLAP_FRAC",
    "_MIN_GAP_RESIDUES",
    "_MIN_COVERED_PCT",
    "_MIN_AA_AFTER_SPLIT",
    "_FINAL_RECOVERY_PREFIXES",
    "_ALL_RECOVERY_PREFIXES",
    "_TEMP_RECOVERY_PREFIXES",
    "_DROP_LINE",
    # Data types
    "Locus",
    "ScoreInfo",
    "FlankAnchor",
    "GapAnchor",
    "MxeAnchor",
    "CassetteRel",
    "IsoApply",
    "Recovery",
    "SlotKind",
    "SlotState",
    "IsoState",
    "PairKind",
    "PairRelation",
    "GeneJob",
    "GeneResult",
    "_WindowScore",
    # Helpers
    "_count_residues",
    "_ungap",
    "_load_payload",
    "_set_gff_aa_len",
    "_gff_name",
    "_rewrite_gff_lines",
    "_is_recovered_token",
    "_is_final_recovery_tag",
    "_is_temp_or_final_recovery",
    "_tag_from_header",
    "_seq_residue_bounds",
    "_data_cols",
    "_interval_overlap_bp",
    "_token_seq_map",
    "parse_fasta_str",
    # Scoring
    "_score_candidate",
    "_score_window",
    "_blosum_identity",
    # Recovery factories
    "_build_gap_recovery",
    "_build_flank_recovery",
    # Aggregator
    "GeneState",
]
