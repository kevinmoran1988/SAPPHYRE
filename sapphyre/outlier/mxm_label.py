"""Multi-exon module flagging for SAPPHYRE.

Adds a ``multi_exon`` column to the exonfinder cluster CSV.  For each MXA row
(``isoform_type`` in {IMX, NMX, CMX}) whose alternative module spans two or
more consecutive exons, the column is set to ``Multi``; single-exon MXA rows
and every non-MXA row are left blank.  The architecture tag (``isoform_type``)
is NOT modified -- module cardinality is an attribute of the module, not a
separate architecture type.

Detection (per row):

  1. Group sibling rows by base cluster (``cluster_index`` split on ``_``,
     taking the prefix).  All variants of one Pass 1 cluster share a prefix
     (cluster index "5" + suffixes "_1", "_2", ... live in one group).
  2. Within the group, ``constitutive`` = the node-name intersection across
     all sibling rows.
  3. For the row, walk its nodes in protein-reading order (sorted by gpos
     from the GFF; this reflects alignment order since the alignment is
     sorted by genomic start).
  4. Find the longest run of consecutive *unique* (non-constitutive) nodes
     in that walk -- the module's exon cardinality.
  5. Run length >= 2 -> ``multi_exon = "Multi"`` (multi-exon module).
     Run length <= 1 -> blank (single-exon module at the slot).

A single-exon MXA alternative occupies one position in the walk; a multi-exon
module occupies 2+ adjacent positions.

Writes a debug log adjacent to the CSV (``mxm_label_debug.log``) recording
per-row decisions: constitutive set size, walk order, unique-run lengths, and
whether the row was flagged.
"""
from __future__ import annotations

import csv
import os
import traceback
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

from ..utils.core import printv
from .pseudogene_detect import parse_gff_nodes


# Architecture tags whose alternative modules are cardinality-assessed.
_MXA_TYPES = ("IMX", "NMX", "CMX")
# Cluster-CSV column carrying the multi-exon flag ("Multi" or blank).
_MULTI_EXON_COLUMN = "multi_exon"


def _parse_nodes(field: str) -> List[str]:
    """Split nodes_in_cluster on ``;`` (the literal exon delimiter)."""
    return [n.strip() for n in field.split("; ") if n.strip()]


def _base_cluster(cluster_index: str) -> str:
    """Return the Pass 1 cluster prefix shared by all isoform variants.

    ``cluster_index`` looks like "5" (base row), "5_1", "5_2", etc.  The
    prefix before the first underscore identifies the underlying cluster.
    """
    return cluster_index.split("_", 1)[0] if cluster_index else ""


def _max_unique_run(
    walk_order: List[str],
    constitutive: Set[str],
) -> int:
    """Longest run of consecutive nodes in walk_order that are NOT in constitutive."""
    max_run = 0
    cur = 0
    for name in walk_order:
        if name in constitutive:
            cur = 0
        else:
            cur += 1
            if cur > max_run:
                max_run = cur
    return max_run


def run(
    gff_path: str,
    csv_path: str,
    aa_dir: str,
    verbose: int = 1,
    log_path: Optional[str] = None,
) -> bool:
    """Flag multi-exon MXA modules in a ``multi_exon`` column (in-place).

    Args:
        gff_path: Path to exonfinder_coords.gff.
        csv_path: Path to exonfinder_clusters.csv (updated in-place; a
            ``multi_exon`` column is appended if not already present).
        aa_dir: Unused (kept for call-site symmetry with pseudogene_detect).
        verbose: Verbosity level.
        log_path: Where to write the debug log.  Defaults to
            ``<csv_dir>/mxm_label_debug.log``.

    Returns:
        True on success.
    """
    del aa_dir  # not needed; the rule is gpos-only via the GFF.

    log_lines: List[str] = []
    log_lines.append(f"mxm_label.run: gff={gff_path} csv={csv_path}")

    if not os.path.isfile(gff_path) or not os.path.isfile(csv_path):
        msg = "Multi-exon label: missing GFF or CSV, skipping."
        printv(msg, verbose)
        log_lines.append(msg)
        _flush_log(log_lines, log_path, csv_path)
        return True

    try:
        gff_nodes = parse_gff_nodes(gff_path)
    except Exception as e:
        log_lines.append(f"GFF parse FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"Multi-exon label: GFF parse failed ({e}); skipping.", verbose)
        return True

    try:
        with open(csv_path, newline="") as fin:
            reader = csv.DictReader(fin)
            fieldnames = list(reader.fieldnames)
            all_rows = list(reader)
    except Exception as e:
        log_lines.append(f"CSV read FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"Multi-exon label: CSV read failed ({e}); skipping.", verbose)
        return True

    # Append the multi_exon column to the schema (idempotent across re-runs).
    if _MULTI_EXON_COLUMN not in fieldnames:
        fieldnames.append(_MULTI_EXON_COLUMN)

    # Group rows by (gene, base cluster index).
    groups: Dict[Tuple[str, str], List[int]] = defaultdict(list)
    for i, row in enumerate(all_rows):
        gene = row.get("gene", "")
        idx = row.get("cluster_index", "")
        groups[(gene, _base_cluster(idx))].append(i)

    # Compute constitutive node set per group.
    constitutive: Dict[Tuple[str, str], Set[str]] = {}
    for key, indices in groups.items():
        node_sets = [
            set(_parse_nodes(all_rows[i].get("nodes_in_cluster", "")))
            for i in indices
        ]
        constit = set.intersection(*node_sets) if node_sets else set()
        constitutive[key] = constit

    # Flag each MXA row whose module spans >= 2 consecutive unique nodes.
    flagged = 0
    mxa_seen = 0

    try:
        for row in all_rows:
            label = (row.get("isoform_type") or "").strip()
            if label not in _MXA_TYPES:
                continue

            mxa_seen += 1
            gene = row["gene"]
            idx = row["cluster_index"]
            base = _base_cluster(idx)

            constit = constitutive.get((gene, base), set())
            node_names = _parse_nodes(row.get("nodes_in_cluster", ""))

            log_lines.append(
                f"row gene={gene} cluster={idx} label={label} "
                f"nodes={len(node_names)} "
                f"unique={len([n for n in node_names if n not in constit])}"
            )

            nodes_with_gpos: List[Tuple[str, int, int, str]] = []
            for name in node_names:
                entry = gff_nodes.get(name)
                if entry is None:
                    continue
                _scaffold, gstart, gend, strand, _fam = entry
                nodes_with_gpos.append((name, gstart, gend, strand))

            if not nodes_with_gpos:
                continue

            is_minus = nodes_with_gpos[0][3] == "-"
            ordered = sorted(nodes_with_gpos, key=lambda n: n[1], reverse=is_minus)
            walk_names = [n[0] for n in ordered]
            log_lines.append(
                f"  walk ({'minus' if is_minus else 'plus'}): "
                + "; ".join(
                    f"{n[0]}{'*' if n[0] not in constit else ''}"
                    for n in ordered
                )
            )

            run_len = _max_unique_run(walk_names, constit)
            if run_len >= 2:
                row[_MULTI_EXON_COLUMN] = "Multi"
                flagged += 1
                log_lines.append(
                    f"  FLAG multi_exon ({label}, max_unique_run={run_len})"
                )
            else:
                log_lines.append(
                    f"  single-exon ({label}, max_unique_run={run_len})"
                )
    except Exception as e:
        log_lines.append(f"row processing FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"Multi-exon label: row processing failed ({e}); see debug log.", verbose)
        return False

    try:
        with open(csv_path, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_rows)
    except Exception as e:
        log_lines.append(f"CSV write FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"Multi-exon label: CSV write failed ({e}); see debug log.", verbose)
        return False

    summary = (
        f"Multi-exon label: {len(all_rows)} rows, {mxa_seen} MXA candidates, "
        f"{flagged} flagged multi_exon."
    )
    log_lines.append(summary)
    printv(summary, verbose)
    _flush_log(log_lines, log_path, csv_path)
    return True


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
