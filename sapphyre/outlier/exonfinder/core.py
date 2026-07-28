"""Foundational layer for exonfinder: constants, data types, helpers, and
the per-gene ``GeneState`` aggregator.

The only module in the package with no dependencies on its siblings (it
pulls from stdlib, sapphyre utils, and ``sapphyre_tools`` only).
Everything else builds on it. The historical sub-modules were merged
here so callers only need one import line.

Layout:
  * Constants -- slot thresholds, recovery-tag prefixes, and the
    ``_DROP_LINE`` sentinel.
  * Data types -- NamedTuples (Locus, ScoreInfo, anchors, ...), the
    ``Recovery`` dataclass, the string-enum classes (SlotKind / SlotState),
    and the worker job/result records.
  * Helpers -- residue/gap counting, payload (mem-or-disk) loading, GFF
    rewriting, tag/column primitives, parse_fasta_str.
  * ``GeneState`` -- per-gene aggregator used by the pipeline.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from typing import Callable, Dict, List, NamedTuple, Optional, Set, Tuple

import msgspec.json as mjson

from ...utils.parsers import parse_fasta


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------


_GAP_ISOFORM_UNFILLED_THRESHOLD = 0.55
_SLOT_AUTHORITATIVE_THRESHOLD = 1.0 - _GAP_ISOFORM_UNFILLED_THRESHOLD

# SlotKind.PARTIAL routing: "accept" treats it like EMPTY (GAP propagates),
# "reject" treats it like AUTHORITATIVE_FILL (any iso material claims the slot).
_PARTIAL_SLOT_POLICY = "accept"

# Characters that represent a gap or missing residue in an aligned AA/NT
# sequence. Centralised so the gap-set is consistent everywhere.
_GAP_CHARS = "-."

_FINAL_RECOVERY_PREFIXES = ("FLANK_", "GAP_")
_ALL_RECOVERY_PREFIXES = ("DP_", "GAP_", "FLANK_")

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


class ImxAnchor(NamedTuple):
    slot_node: str
    base_cluster_key: str
    left_flank: str
    right_flank: str


class ModuleRel(NamedTuple):
    partner_tag: str
    module_type: str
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
    imx_anchor: Optional[ImxAnchor] = None
    module: Optional[ModuleRel] = None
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
    MODULE_PARTNER = "module_partner"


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
    # Native column-cull GFF-propagation maps, keyed by record header.
    gff_cull: Dict[str, Tuple[int, int]] = {}
    gff_intron: Dict[str, List[Tuple[int, int]]] = {}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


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


def _slot_taken(rec_cols: frozenset, row_cols: Optional[Set[int]]) -> bool:
    """True when native nodes already hold most of a recovery's columns."""
    if not row_cols or not rec_cols:
        return False
    return len(rec_cols & row_cols) > _SLOT_AUTHORITATIVE_THRESHOLD * len(rec_cols)


def _is_recovered_token(token: str) -> bool:
    """Any-stage recovery token (post-rename + pre-DP tags)."""
    return token.startswith(_ALL_RECOVERY_PREFIXES)


def _is_final_recovery_tag(tag: str) -> bool:
    """Recovery tag after final naming (FLANK_<gene>_N / GAP_<gene>_N)."""
    return tag.startswith(_FINAL_RECOVERY_PREFIXES)


def _tag_from_header(hdr: str) -> str:
    parts = hdr.split("|")
    return parts[3] if len(parts) > 3 else hdr


def _data_cols(seq: str) -> Set[int]:
    """Set of column indices holding a residue (non-gap, non-dot)."""
    return {i for i, ch in enumerate(seq) if ch not in _GAP_CHARS}


def parse_fasta_str(filepath):
    for header, seq in parse_fasta(filepath):
        yield (str(header) if isinstance(header, int) else header), seq


# ---------------------------------------------------------------------------
# GeneState aggregator
# ---------------------------------------------------------------------------

@dataclass
class GeneState:
    gene_key: str
    recoveries: List[Recovery] = field(default_factory=list)
    kicked_nodes: Set[str] = field(default_factory=set)
    node_occupancy: Dict[str, Set[int]] = field(default_factory=dict)
    module_rep_tags: Set[str] = field(default_factory=set)


    def finalize_modules(self) -> None:
        self.module_rep_tags.clear()
        for members in self.module_slots_by_cluster().values():
            if len(members) >= 2:
                rep = members[0]
                self.module_rep_tags.add(rep.current_tag)

    def _is_module_alt(self, r: Recovery) -> bool:
        if r.module is None:
            return False
        return (r.current_tag) not in self.module_rep_tags

    def by_cluster(self, cluster_key: str) -> List[Recovery]:
        return [r for r in self.recoveries if r.cluster_key == cluster_key]

    def base_gaps_for_propagation(self, base_key: str) -> List[Recovery]:
        return [
            r for r in self.recoveries
            if r.kind == "GAP"
            and r.cluster_key == base_key
            and not self._is_module_alt(r)
            and r.imx_anchor is None
        ]

    def gap_insertions_for_cluster(
        self, cluster_key: str, row_cols: Optional[Set[int]] = None,
    ) -> List[Tuple[str, str, str]]:
        """Pass row_cols (a row's occupied columns) to drop gaps that land on
        a node already in that row."""
        return [
            (r.current_tag, r.gap_anchor.node_a, r.gap_anchor.node_b)
            for r in self.recoveries
            if r.kind == "GAP"
            and r.imx_anchor is None
            and r.cluster_key == cluster_key
            and not self._is_module_alt(r)
            and not _slot_taken(r.locus.msa_cols, row_cols)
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
            if r.kind == "FLANK"
            and r.imx_anchor is None
            and not self._is_module_alt(r)
        ]

    def imx_replacements(self) -> List[Tuple[str, str, str]]:
        return [
            (r.current_tag, r.imx_anchor.slot_node, r.cluster_key)
            for r in self.recoveries
            if r.imx_anchor is not None
        ]

    def module_alternatives(self, cluster_key: str) -> List[Recovery]:
        members = self.module_slots_by_cluster().get(cluster_key, [])
        return members[1:] if len(members) >= 2 else []

    def module_rep_for(self, cluster_key: str) -> Optional[Recovery]:
        members = self.module_slots_by_cluster().get(cluster_key, [])
        return members[0] if len(members) >= 2 else None

    def module_recoveries(self) -> List[Recovery]:
        return [r for r in self.recoveries if r.module is not None]

    def module_slots_by_cluster(self) -> Dict[str, List[Recovery]]:
        """Module recoveries grouped by their full cluster_key (with any
        _N isoform suffix preserved).  Module pairs are formed inside a
        single per-cluster dedup pass, so members never span clusters;
        keying by full cluster_key is the natural index.

        Sort picks the *rep* (members[0]) as the member genomically closest
        to its module anchor:

        * FLANK modules share a single ``adj_node``. The flank that sits
          immediately adjacent to ``adj_node`` in the protein-reading
          direction is the rep; the more distant alternative becomes
          ``_N``. The XOR ``is_leading != (strand == '-')`` encodes
          "MSA direction, reversed on '-' strand" and equals True iff
          the closer-to-adj_node member has the *higher* bp.
        * GAP/IMX modules have two flanking anchors so "closer" is
          ill-defined; keep the legacy genomic-first-in-protein-reading
          convention.
        """
        groups: Dict[str, List[Recovery]] = defaultdict(list)
        for r in self.recoveries:
            if r.module is not None:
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
            if r.kind != "GAP" or self._is_module_alt(r) or r.imx_anchor is not None:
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
    "_GAP_ISOFORM_UNFILLED_THRESHOLD",
    "_SLOT_AUTHORITATIVE_THRESHOLD",
    "_PARTIAL_SLOT_POLICY",
    "_GAP_CHARS",
    "_FINAL_RECOVERY_PREFIXES",
    "_ALL_RECOVERY_PREFIXES",
    "_DROP_LINE",
    # Data types
    "Locus",
    "ScoreInfo",
    "FlankAnchor",
    "GapAnchor",
    "ImxAnchor",
    "ModuleRel",
    "IsoApply",
    "Recovery",
    "SlotKind",
    "SlotState",
    "IsoState",
    "GeneJob",
    "GeneResult",
    # Helpers
    "_slot_taken",
    "_ungap",
    "_load_payload",
    "_set_gff_aa_len",
    "_gff_name",
    "_rewrite_gff_lines",
    "_is_recovered_token",
    "_is_final_recovery_tag",
    "_tag_from_header",
    "_data_cols",
    "parse_fasta_str",
    # Aggregator
    "GeneState",
]
