"""Multi-exon module flagging for SAPPHYRE.

Adds a ``multi_exon`` column to the recovery step's cluster CSV.  For each row whose
module at a variable slot spans two or more exons, the column is set to
``Multi``; single-exon rows are left blank.  BASE rows are assessed too: the
base is one alternative among the set and carries no guarantee of being
single-exon.  The architecture tag (``isoform_type``) is NOT modified --
module cardinality is an attribute of the module, not a separate architecture
type.

Detection (per group):

  1. Group sibling rows by base cluster (``cluster_index`` split on ``_``,
     taking the prefix).  All variants of one Pass 1 cluster share a prefix.
  2. For each non-base row, ``removed`` = BASE nodes the row lacks.  This is
     the stretch of base the row's module displaces.
  3. Build slots by removal co-occurrence: union two base nodes when some row
     removes both.  Adjacency alone must NOT merge them, or two independent
     single-exon slots sitting side by side in the walk read as one two-exon
     module and flag the entire family.
  4. Cardinality at a slot is how many of the row's exons occupy it.  BASE:
     the component size.  Any other row: its added exons plus any slot member
     it retained.
  5. Cardinality >= 2 -> ``multi_exon = "Multi"``.  Otherwise blank.

One ``;`` field is one exon, including ``&&``-merged names and GAP nodes.

Writes a debug log adjacent to the CSV (``mxm_label_debug.log``) recording
per-group slot geometry and per-row cardinality.
"""
from __future__ import annotations

import csv
import os
import traceback
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

from ..utils.core import logv
from .pseudogene_detect import parse_gff_nodes


# Architecture tags whose modules are cardinality-assessed. These are the
# literal isoform_type labels the pipeline emits; NMX/CMX were never produced.
_MXA_TYPES = ("IMX", "N-terminal", "C-terminal")
_BASE_TYPE = "BASE"
# Cluster-CSV column carrying the multi-exon flag ("Multi" or blank).
_MULTI_EXON_COLUMN = "multi_exon"


def _parse_nodes(field: str) -> List[str]:
    """Split nodes_in_cluster on ``;`` (the literal exon delimiter)."""
    return [n.strip() for n in field.split("; ") if n.strip()]


def _base_cluster(cluster_index: str) -> str:
    """Return the Pass 1 cluster prefix shared by all isoform variants."""
    return cluster_index.split("_", 1)[0] if cluster_index else ""


def _find(parent: Dict[str, str], node: str) -> str:
    """Union-find root with path compression."""
    while parent[node] != node:
        parent[node] = parent[parent[node]]
        node = parent[node]
    return node


def _union(parent: Dict[str, str], a: str, b: str) -> None:
    """Merge two slot components."""
    ra, rb = _find(parent, a), _find(parent, b)
    if ra != rb:
        parent[rb] = ra


def _walk_order(
    node_names: List[str],
    gff_nodes: Dict[str, Tuple[str, int, int, str, str]],
) -> Tuple[List[str], List[str]]:
    """Order nodes in protein-reading order by gpos. Returns (walk, missing)."""
    placed: List[Tuple[str, int]] = []
    missing: List[str] = []
    for name in node_names:
        entry = gff_nodes.get(name)
        if entry is None:
            missing.append(name)
            continue
        placed.append((name, entry[1]))
    if not placed:
        return [], missing
    is_minus = gff_nodes[placed[0][0]][3] == "-"
    placed.sort(key=lambda n: n[1], reverse=is_minus)
    return [n[0] for n in placed], missing


def run(
    gff_path: str,
    csv_path: str,
    aa_dir: str,
    verbose: int = 1,
    log_path: Optional[str] = None,
    rows: Optional[list] = None,
    fieldnames: Optional[list] = None,
):
    """Flag multi-exon modules in a ``multi_exon`` column.

    File mode (rows is None): read/rewrite csv_path in place; returns True.
    In-memory mode (rows/fieldnames given): appends multi_exon to fieldnames and
    sets it on the row dicts, returns (rows, fieldnames) without touching
    csv_path -- lets consensus_merge annotate without an on-disk copy.

    Args:
        gff_path: Path to the recovery step's coords GFF (exonfill or exonfinder).
        csv_path: Path to its cluster CSV (file mode).
        aa_dir: Unused (kept for call-site symmetry with pseudogene_detect).
        verbose: Verbosity level.
        log_path: Where to write the debug log.
        rows, fieldnames: pre-parsed CSV rows/header for in-memory mode.
    """
    del aa_dir  # not needed; the rule is gpos-only via the GFF.
    in_memory = rows is not None

    log_lines: List[str] = []
    log_lines.append(f"mxm_label.run: gff={gff_path} csv={csv_path}")

    if not os.path.isfile(gff_path) or (not in_memory and not os.path.isfile(csv_path)):
        msg = "Multi-exon label: missing GFF or CSV, skipping."
        logv(msg)
        log_lines.append(msg)
        _flush_log(log_lines, log_path, csv_path)
        return (rows, fieldnames) if in_memory else True

    try:
        gff_nodes = parse_gff_nodes(gff_path)
    except Exception as e:
        log_lines.append(f"GFF parse FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        logv(f"Multi-exon label: GFF parse failed ({e}); skipping.")
        return (rows, fieldnames) if in_memory else True

    if in_memory:
        all_rows = rows
    else:
        try:
            with open(csv_path, newline="") as fin:
                reader = csv.DictReader(fin)
                fieldnames = list(reader.fieldnames)
                all_rows = list(reader)
        except Exception as e:
            log_lines.append(f"CSV read FAILED: {e}\n{traceback.format_exc()}")
            _flush_log(log_lines, log_path, csv_path)
            logv(f"Multi-exon label: CSV read failed ({e}); skipping.")
            return True

    # Append the multi_exon column to the schema (idempotent across re-runs).
    if _MULTI_EXON_COLUMN not in fieldnames:
        fieldnames.append(_MULTI_EXON_COLUMN)
    # Initialize the column to blank on every row; only flagged rows get "Multi"
    # below. File mode's DictWriter restval-fills the blank implicitly, but the
    # in-memory caller consumes the row dicts directly, so set the default here.
    for _r in all_rows:
        _r.setdefault(_MULTI_EXON_COLUMN, "")

    # Group rows by (gene, base cluster index).
    groups: Dict[Tuple[str, str], List[int]] = defaultdict(list)
    for i, row in enumerate(all_rows):
        key = (row.get("gene", ""), _base_cluster(row.get("cluster_index", "")))
        groups[key].append(i)

    flagged = 0
    assessed = 0
    no_base = 0

    try:
        for (gene, base_idx), indices in groups.items():
            # Base row is found by label, not index shape: rebasing can put the
            # base at "13_1" and leave an isoform at "13".
            base_i = next(
                (i for i in indices
                 if (all_rows[i].get("isoform_type") or "").strip() == _BASE_TYPE),
                None,
            )
            mxa_i = [
                i for i in indices
                if (all_rows[i].get("isoform_type") or "").strip() in _MXA_TYPES
            ]
            if not mxa_i:
                continue
            if base_i is None:
                # No base means no reference to diff against; never flag blind.
                no_base += len(mxa_i)
                log_lines.append(f"group gene={gene} base={base_idx} SKIP (no BASE row)")
                continue

            base_nodes = _parse_nodes(all_rows[base_i].get("nodes_in_cluster", ""))
            base_walk, base_missing = _walk_order(base_nodes, gff_nodes)
            if base_missing:
                log_lines.append(
                    f"group gene={gene} base={base_idx} "
                    f"WARN base nodes not in GFF: {'; '.join(base_missing)}"
                )
            if not base_walk:
                continue
            base_set = set(base_walk)
            base_rank = {n: i for i, n in enumerate(base_walk)}

            # What each row displaces from base.
            removed: Dict[int, List[str]] = {}
            row_nodes: Dict[int, List[str]] = {}
            for i in mxa_i:
                parsed = _parse_nodes(all_rows[i].get("nodes_in_cluster", ""))
                row_nodes[i] = parsed
                row_set = set(parsed)
                removed[i] = [n for n in base_walk if n not in row_set]

            # Slots by removal co-occurrence. Adjacency alone does not merge.
            parent = {n: n for n in base_walk}
            for rem in removed.values():
                for n in rem[1:]:
                    _union(parent, rem[0], n)
            variable = {n for rem in removed.values() for n in rem}
            slots: Dict[str, List[str]] = defaultdict(list)
            for n in base_walk:
                if n in variable:
                    slots[_find(parent, n)].append(n)

            log_lines.append(
                f"group gene={gene} base={base_idx} rows={len(indices)} "
                f"base_exons={len(base_walk)} slots={len(slots)}"
            )
            for members in slots.values():
                ranks = sorted(base_rank[m] for m in members)
                contig = all(ranks[k + 1] - ranks[k] == 1 for k in range(len(ranks) - 1))
                log_lines.append(
                    f"  slot n={len(members)} contiguous={contig}: {'; '.join(members)}"
                )
                if not contig:
                    log_lines.append("    WARN non-contiguous slot; check walk order")

            # BASE occupies each slot with the whole component.
            base_card = max((len(m) for m in slots.values()), default=0)
            assessed += 1
            if base_card >= 2:
                all_rows[base_i][_MULTI_EXON_COLUMN] = "Multi"
                flagged += 1
            log_lines.append(
                f"  row {all_rows[base_i]['cluster_index']} BASE card={base_card}"
                + (" FLAG" if base_card >= 2 else "")
            )

            # Every other row: exons it adds, plus any slot member it kept.
            for i in mxa_i:
                row = all_rows[i]
                label = (row.get("isoform_type") or "").strip()
                rem = removed[i]
                assessed += 1
                if not rem:
                    log_lines.append(
                        f"  row {row['cluster_index']} {label} card=0 (displaces nothing)"
                    )
                    continue
                comp = slots[_find(parent, rem[0])]
                nodes = row_nodes[i]
                added = [n for n in nodes if n not in base_set]
                retained = [n for n in comp if n not in rem]
                card = len(added) + len(retained)
                if card >= 2:
                    row[_MULTI_EXON_COLUMN] = "Multi"
                    flagged += 1
                log_lines.append(
                    f"  row {row['cluster_index']} {label} card={card} "
                    f"added={'; '.join(added) or '-'} "
                    f"retained={'; '.join(retained) or '-'}"
                    + (" FLAG" if card >= 2 else "")
                )
    except Exception as e:
        log_lines.append(f"group processing FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        logv(f"Multi-exon label: group processing failed ({e}); see debug log.")
        return (all_rows, fieldnames) if in_memory else False

    if not in_memory:
        try:
            with open(csv_path, "w", newline="") as fout:
                writer = csv.DictWriter(fout, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(all_rows)
        except Exception as e:
            log_lines.append(f"CSV write FAILED: {e}\n{traceback.format_exc()}")
            _flush_log(log_lines, log_path, csv_path)
            logv(f"Multi-exon label: CSV write failed ({e}); see debug log.")
            return False

    summary = (
        f"Multi-exon label: {len(all_rows)} rows, {assessed} assessed, "
        f"{flagged} flagged multi_exon, {no_base} skipped (no BASE row)."
    )
    log_lines.append(summary)
    logv(summary)
    _flush_log(log_lines, log_path, csv_path)
    return (all_rows, fieldnames) if in_memory else True


def _flush_log(lines: List[str], log_path: Optional[str], csv_path: str) -> None:
    """Write log lines to log_path (or csv_dir/mxm_label_debug.log default)."""
    if log_path is None:
        log_path = os.path.join(
            os.path.dirname(os.path.abspath(csv_path)), "mxm_label_debug.log"
        )
    try:
        with open(log_path, "w") as f:
            f.write("\n".join(lines))
            f.write("\n")
    except Exception:
        pass
