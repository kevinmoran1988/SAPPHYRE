"""Exon recovery via PSSM-to-genome DP alignment.

Five-module layout:

  * :mod:`.core` -- foundational layer: data classes, slot thresholds,
    recovery-tag prefixes, GFF rewriting, gap/column primitives, and the
    ``GeneState`` aggregator. No internal dependencies; everything else
    builds on it.
  * :mod:`.recovery` -- cluster utilities: cluster CSV parsing & metrics,
    ambiguity recompute, and slot occupancy.
  * :mod:`.post_process` -- the per-gene worker shim (``post_process_gene``)
    that dispatches to the Rust ``exonfinder_process_gene`` and re-wraps its
    results, plus the worker-pool globals.
  * :mod:`.pipeline` -- the ``do_folder`` orchestrator and the
    per-folder output writers (cluster CSV, exonfinder GFF, cassette
    audit log).

Public surface kept at the package level for backwards compatibility
with existing callers (notably :mod:`sapphyre.outlier.__init__`, which
only needs ``main``).
"""
from .core import (
    CassetteRel,
    FlankAnchor,
    GapAnchor,
    GeneJob,
    GeneResult,
    IsoApply,
    IsoState,
    Locus,
    MxeAnchor,
    Recovery,
    ScoreInfo,
    SlotKind,
    SlotState,
)
from .pipeline import do_folder, main

__all__ = [
    "main",
    "do_folder",
    "CassetteRel",
    "FlankAnchor",
    "GapAnchor",
    "GeneJob",
    "GeneResult",
    "IsoApply",
    "IsoState",
    "Locus",
    "MxeAnchor",
    "Recovery",
    "ScoreInfo",
    "SlotKind",
    "SlotState",
]
