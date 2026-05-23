"""Exon recovery via PSSM-to-genome DP alignment.

Five-module layout:

  * :mod:`.core` -- foundational layer: data classes, BLOSUM62 matrix,
    thresholds, recovery-tag prefixes, GFF rewriting, gap/column primitives,
    PSSM scoring, ``Recovery`` factories, and the ``GeneState`` aggregator.
    No internal dependencies; everything else builds on it.
  * :mod:`.recovery` -- per-cluster algorithms: cluster CSV parsing &
    metrics, MXE sibling enumeration, slot occupancy, pairwise pair
    classification, greedy per-group dedup, and the final per-cluster
    overlap + cassette split.
  * :mod:`.post_process` -- the per-gene worker (``post_process_gene``)
    plus the worker pool globals and the sub-stage helpers
    (cross-cluster genomic dedup, MXE late-kick, native supersession).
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
    PairKind,
    PairRelation,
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
    "PairKind",
    "PairRelation",
    "Recovery",
    "ScoreInfo",
    "SlotKind",
    "SlotState",
]
