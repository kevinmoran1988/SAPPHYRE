"""REWIND VARIANT of directional clustering for split-alignment hits.

Experimental variant for testing.  Snapshot the cluster state at each
accept.  Before committing a PATH D break, tentatively un-accept the
most recent record and re-classify the break-trigger against the
prior frontier.  If the break-trigger now fits cleanly, commit the
un-accept (drop the rewound record) and continue with the new
classification.  If it still breaks, redo the original accept and
proceed with the break normally.

Single-step only -- try undoing the most recent accept and see if
the break-trigger now fits.  No iterative backtracking; if a single
step doesn't rescue the break, the break commits as normal.

Rewound records are dropped, not stashed.  They were already shown
to be the wrong accept (they caused the next record to break), so
they don't get re-considered for the current cluster or any later
cluster.

Pass 1 of the alt-splice pipeline. Each candidate is classified along
two axes against the cluster being built:

  - extends: directional adjacency to the frontier with meaningful new
    MSA content
  - overlaps: aggregate overlap with cluster content >= threshold

The four (extends, overlaps) combinations route to:

  Path A (extends, low overlap)   - clean extension; accept
  Path B (overlaps, no extension) - module / paralog / pseudogenic fragment
  Path C (extends, overlaps)      - extension with seam; fragment-guard
                                    + pairwise paralog check
  Path D (neither)                - virtual-module partner / pseudogenic fragment
                                    / break

Output: ``ClusterResult`` objects whose ``ClusterMember`` entries carry
the role they entered with ("extending" / "module") and a
``module_slot`` ID populated during the main loop.

----------------------------------------------------------------------

This package's ``__init__`` is the public facade for the clustering
logic. The implementation lives in four submodules:

  core       - constants, debug logging, helpers, data types, and the
               geometric predicates (containment, frontier, pseudogene, walls)
  detection  - module-pair detection, two-axis classification, slot bookkeeping
  emit       - subset-fragment eviction, isoform-row emission, finalize
  loop       - the main per-strand pass (``cluster_ids``)

Only the names other modules consume are re-exported below (see
``__all__``); import anything else straight from its submodule, e.g.
``from sapphyre.utils.directional_cluster.core import _paralog_check``.
"""

import os

from .core import (
    ClusterRec,
    ClusterMember,
    ClusterResult,
    IsoformRow,
    quick_rec,
    determine_direction,
    node_to_ids,
    get_min_distance,
    compute_wall_positions,
    enable_cluster_debug,
    take_cluster_debug_log,
    _bare,
    _has_wall_between,
)
from .loop import cluster_ids


# Public API of the clustering package. These are the only names other
# modules import from here; the rest of the implementation stays private
# to this package -- import it from the relevant submodule
# directly if you ever need an internal helper.
__all__ = [
    # data types
    "ClusterRec", "ClusterMember", "ClusterResult", "IsoformRow", "quick_rec",
    # helpers
    "determine_direction", "node_to_ids", "get_min_distance",
    "compute_wall_positions",
    # debug controls
    "enable_cluster_debug", "take_cluster_debug_log",
    # entry points
    "cluster_gene", "cluster_ids",
    # underscore names that are part of the cross-module contract
    "_bare", "_has_wall_between", "_cluster_ids_pass1",
]


# ---- Public per-gene entry ----------------------------------------------

def cluster_gene(gene, candidates, node_to_gff_data, ref_coords,
                 median_ref_len, alignment_len, max_id_distance=200,
                 output_csv=False, ref_columns=None, jump_rewind=False):
    """Build ClusterRecs, compute walls, and run cluster_ids for one gene.

    Returns the same ``(cluster_results, kicks, csv_data)`` tuple as
    ``cluster_ids``.  ``cluster_results`` is a list of ``ClusterResult``
    objects.
    """
    from sapphyre_tools import find_index_pair

    ids = []
    for header, frame, seq in candidates:
        node_name = header.split("|")[3].replace("NODE_", "")
        start, end = find_index_pair(seq, "-")
        parent, genomic_start, _gff_strand = node_to_gff_data[node_name]
        ids.append(quick_rec(header, frame, seq, start, end,
                             genomic_start, parent))

    if not ids:
        return [], set(), ([] if output_csv else None)

    wall_positions = compute_wall_positions(ids, node_to_gff_data, gene)
    max_gap_size = round(alignment_len * 0.5)

    return cluster_ids(
        gene, ids, max_id_distance, max_gap_size,
        ref_coords, median_ref_len,
        output_csv=output_csv, wall_positions=wall_positions,
        ref_columns=ref_columns, jump_rewind=jump_rewind,
    )


# ---- Optional Pass 2 swap -----------------------------------------------
# Public ``cluster_ids`` defaults to Pass 1. When SAPPHYRE_ALT_SPLICE_CLUSTER=1,
# it rebinds to alt_splice_cluster.cluster_ids (two-pass entry point).
# Pass 1 stays accessible as ``_cluster_ids_pass1`` for direct callers.

_cluster_ids_pass1 = cluster_ids

if os.getenv("SAPPHYRE_ALT_SPLICE_CLUSTER") == "1":
    from .. import alt_splice_cluster as _alt_splice_cluster

    cluster_ids = _alt_splice_cluster.cluster_ids
