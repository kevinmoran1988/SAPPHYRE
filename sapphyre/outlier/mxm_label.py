"""MXE -> MXM relabeling for SAPPHYRE.

Re-labels ``isoform_type == "MXE"`` rows in the exonfinder cluster CSV as
``MXM`` when the row's variant against its sibling rows is a multi-exon path.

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
     in that walk.
  5. Run length >= 2 -> ``MXM`` (the row's variant is a multi-exon module).
     Run length <= 1 -> stays ``MXE`` (single-exon variant at a slot).

The "disjoint paths" property surfaces as a >= 2 run because real
cassette alternatives at one MXE slot occupy a single position in the
walk; multi-exon module alternatives occupy 2+ adjacent positions.

Runs after ``pseudogene_detect.run()`` so any future Asymmetric work can
exempt pseudogene-flagged rows without re-shuffling the call site.

Writes a debug log adjacent to the CSV (``mxm_label_debug.log``) recording
per-row decisions: constitutive set size, walk order, unique-run lengths,
and the final label.
"""
from __future__ import annotations

import csv
import os
import traceback
from collections import defaultdict
from typing import Dict, List, Optional, Set, Tuple

from ..utils.core import printv
from .pseudogene_detect import parse_gff_nodes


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
    """Re-label MXE rows as MXM where the row's variant is a multi-exon path.

    Args:
        gff_path: Path to exonfinder_coords.gff.
        csv_path: Path to exonfinder_clusters.csv (updated in-place).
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
        msg = "MXM label: missing GFF or CSV, skipping."
        printv(msg, verbose)
        log_lines.append(msg)
        _flush_log(log_lines, log_path, csv_path)
        return True

    try:
        gff_nodes = parse_gff_nodes(gff_path)
        log_lines.append(f"GFF parse: {len(gff_nodes)} nodes")
    except Exception as e:
        log_lines.append(f"GFF parse FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"MXM label: GFF parse failed ({e}); skipping.", verbose)
        return True

    try:
        with open(csv_path, newline="") as fin:
            reader = csv.DictReader(fin)
            fieldnames = list(reader.fieldnames)
            all_rows = list(reader)
    except Exception as e:
        log_lines.append(f"CSV read FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"MXM label: CSV read failed ({e}); skipping.", verbose)
        return True

    log_lines.append(f"CSV read: {len(all_rows)} rows")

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
        log_lines.append(
            f"group gene={key[0]} base={key[1]}: {len(indices)} row(s), "
            f"constitutive={len(constit)} nodes"
        )

    # Process each MXE row.
    relabeled = 0
    skipped_unresolved = 0
    skipped_pseudogenic = 0
    mxe_seen = 0

    try:
        for row in all_rows:
            label = (row.get("isoform_type") or "").strip()
            if label != "MXE":
                continue

            mxe_seen += 1
            gene = row["gene"]
            idx = row["cluster_index"]
            base = _base_cluster(idx)
            pseudo_flag = (row.get("pseudogenic") or "").strip()

            if pseudo_flag:
                skipped_pseudogenic += 1
                log_lines.append(
                    f"row gene={gene} cluster={idx}: SKIP pseudogenic"
                    f" (flag={pseudo_flag})"
                )
                continue

            constit = constitutive.get((gene, base), set())
            node_names = _parse_nodes(row.get("nodes_in_cluster", ""))

            log_lines.append(
                f"row gene={gene} cluster={idx} nodes={len(node_names)} "
                f"unique={len([n for n in node_names if n not in constit])}"
            )

            nodes_with_gpos: List[Tuple[str, int, int, str]] = []
            missing = []
            for name in node_names:
                entry = gff_nodes.get(name)
                if entry is None:
                    missing.append(name)
                    continue
                _scaffold, gstart, gend, strand, _fam = entry
                nodes_with_gpos.append((name, gstart, gend, strand))

            if missing or not nodes_with_gpos:
                skipped_unresolved += 1
                log_lines.append(
                    f"  SKIP unresolved nodes: {'; '.join(missing) or '<empty>'}"
                )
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
                row["isoform_type"] = "MXM"
                relabeled += 1
                log_lines.append(f"  RELABEL MXE -> MXM (max_unique_run={run_len})")
            else:
                log_lines.append(f"  KEEP MXE (max_unique_run={run_len})")
    except Exception as e:
        log_lines.append(f"row processing FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"MXM label: row processing failed ({e}); see debug log.", verbose)
        return False

    try:
        with open(csv_path, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_rows)
    except Exception as e:
        log_lines.append(f"CSV write FAILED: {e}\n{traceback.format_exc()}")
        _flush_log(log_lines, log_path, csv_path)
        printv(f"MXM label: CSV write failed ({e}); see debug log.", verbose)
        return False

    summary = (
        f"MXM label: {len(all_rows)} rows, {mxe_seen} MXE candidates, "
        f"{relabeled} relabeled MXE -> MXM, "
        f"{skipped_pseudogenic} skipped (pseudogenic), "
        f"{skipped_unresolved} skipped (unresolved nodes)."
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
