"""Recovery cluster utilities: resolve_clusters.csv parsing, per-gene metric
context, ambiguity recompute, and slot occupancy.

The pairwise dedup and the final per-cluster overlap/module split that
used to live here are now handled in ``sapphyre_tools`` (the Rust
``exonfinder_process_gene`` worker); only the data layer in ``.core`` is
shared.
"""
from __future__ import annotations

from typing import (
    Dict,
    List,
    Optional,
    Set,
    Tuple,
)

from ...utils.parsers import parse_fasta
from ...utils.split_calc import (
    build_ref_columns,
    cluster_row_metrics,
    conserved_ref_columns,
)
from .core import (
    IsoState,
    SlotKind,
    SlotState,
    _SLOT_AUTHORITATIVE_THRESHOLD,
    _data_cols,
    _is_recovered_token,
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
                if len(parts) < 6:
                    continue
                gene = parts[0]
                cluster_key = parts[1]
                nodes_field = parts[5]
                pseudo_flag = parts[6].strip() if len(parts) >= 7 else ""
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
    return _gene_metrics_ctx(parse_fasta(aa_path))


def _gene_metrics_ctx(records) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
    """_build_gene_metrics_ctx from (header, seq) records already in memory."""
    node_data: Dict[str, Tuple[set, str]] = {}
    ref_only_seqs: List[str] = []
    ref_lens: List[int] = []

    for header, seq in records:
        if header.endswith("."):
            ref_lens.append(sum(1 for c in seq if c != "-"))
            ref_only_seqs.append(seq)
            continue

        # (data_cols, seq): _route_paralog_flanks consumes the precomputed
        # column set, so this tuple shape is part of the contract.
        node_data[_tag_from_header(header)] = (_data_cols(seq), seq)

    ref_coords = conserved_ref_columns(build_ref_columns(ref_only_seqs))

    ref_lens.sort()
    n = len(ref_lens)
    if n == 0:
        median_ref_len = 0.0
    elif n % 2 == 1:
        median_ref_len = ref_lens[n // 2]
    else:
        median_ref_len = (ref_lens[n // 2 - 1] + ref_lens[n // 2]) / 2

    return node_data, ref_coords, float(median_ref_len)


def _recompute_cluster_metrics(
    tokens: List[str],
    node_data: Dict[str, Tuple[set, str]],
    ref_coords: set,
    median_ref_len: float,
) -> Tuple[float, int, float]:
    # Thin adapter over the shared split_calc.cluster_row_metrics: map the row's
    # tokens to their aligned seqs ([1] of the (cols, seq) pair) and delegate.
    # Empty rows keep the historical (0.0, 0, 0.0) contract (the shared fn
    # returns None for an empty row).
    return cluster_row_metrics(
        [node_data[tok][1] for tok in tokens], ref_coords, median_ref_len
    ) or (0.0, 0, 0.0)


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


__all__ = [
    # Cluster utilities
    "_parse_resolve_clusters",
    "_build_gene_metrics_ctx",
    "_recompute_cluster_metrics",
    "slot_state",
]
