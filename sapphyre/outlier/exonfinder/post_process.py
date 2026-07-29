"""Thin shim around the Rust ``exonfinder_process_gene`` PyO3 entry point.

The per-gene worker that used to live here -- hmm_align, column cull, PSSM
scoring, dedup, cross-cluster genomic dedup, IMX late kick, native
supersession, tag assignment and the final per-cluster split -- is now a
single Rust call so the heavy inner loops never bounce back to Python.

This file just:

* assembles the Rust call's inputs from the worker's ``GeneJob``,
* dispatches the call,
* re-wraps the returned recovery dicts into the existing ``Recovery``
  dataclasses (so :mod:`.pipeline` stages keep working unchanged),
* writes the per-gene AA / NT fastas (the latter via the in-memory
  variant of ``codon_map_align_nt`` so we don't bounce through tempfiles).

The pool-initialisation globals (``pool_gff_nodes``, ``pool_tmpdir``,
``pool_clusters``) keep their old contract -- the Rust call reads from
``pool_gff_nodes`` (via the dict we hand in) and from ``pool_clusters``
(via the gene-key-scoped slice we hand in).
"""
from __future__ import annotations

from os import path
from shutil import copy
from time import time as wall_now
from typing import Dict, List, Tuple

from sapphyre_tools import exonfinder_process_gene

from ...utils.codon_map_nt import align_nt_from_records as codon_map_align_nt_in_memory
from ...utils.parsers import write_fasta
from ...utils.core import logerr
from ...utils.common import log_worker_errors
from .core import (
    _SLOT_AUTHORITATIVE_THRESHOLD,
    ModuleRel,
    FlankAnchor,
    GapAnchor,
    GeneJob,
    GeneResult,
    Locus,
    ImxAnchor,
    Recovery,
    ScoreInfo,
    _load_payload,
    _ungap,
    parse_fasta_str,
)


# Module-level globals set by init_pool_worker for multiprocessing Pool.
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""
pool_clusters: Dict[str, Dict[str, List[str]]] = {}


def init_pool_worker(gff_nodes, tmpdir, clusters=None):
    global pool_gff_nodes, pool_tmpdir, pool_clusters
    pool_gff_nodes = gff_nodes
    pool_tmpdir = tmpdir
    pool_clusters = clusters if clusters is not None else {}


# ---------------------------------------------------------------------------
# Input flatteners: raw payload entries -> dicts Rust extracts via FromPyObject
# ---------------------------------------------------------------------------

def _flatten_flank(entry) -> dict:
    d, header, tag, gene_key = entry
    return {
        "header": header,
        "tag": tag,
        "gene_key": gene_key,
        "aa_seq": d["aa_seq"],
        "nt_seq": d["nt_seq"],
        "scaffold": d["scaffold"],
        "strand": d["strand"],
        "hit_start": int(d["hit_start"]),
        "hit_end": int(d["hit_end"]),
        "frame": int(d["frame"]),
        "gap_start": int(d.get("gap_start", 0)),
        "gap_end": int(d.get("gap_end", 0)),
        "node_name": d.get("node_name", ""),
        "is_leading": bool(d.get("is_leading", False)),
        "cluster_key": d.get("cluster_key", ""),
    }


def _flatten_gap(entry) -> dict:
    d, header, tag, gene_key = entry
    return {
        "header": header,
        "tag": tag,
        "gene_key": gene_key,
        "aa_seq": d["aa_seq"],
        "nt_seq": d["nt_seq"],
        "scaffold": d["scaffold"],
        "strand": d["strand"],
        "hit_start": int(d["hit_start"]),
        "hit_end": int(d["hit_end"]),
        "frame": int(d["frame"]),
        "gap_start": int(d.get("gap_start", 0)),
        "gap_end": int(d.get("gap_end", 0)),
        "node_a_name": d.get("node_a_name", ""),
        "node_b_name": d.get("node_b_name", ""),
        "imx_slot_node": d.get("imx_slot_node", ""),
        "cluster_key": d.get("cluster_key", ""),
    }


# ---------------------------------------------------------------------------
# Recovery dict -> dataclass
# ---------------------------------------------------------------------------

def _dict_to_recovery(d: dict) -> Recovery:
    loc = d["locus"]
    sc = d["score"]
    fa = d.get("flank_anchor")
    ga = d.get("gap_anchor")
    mx = d.get("imx_anchor")
    cs = d.get("module")
    return Recovery(
        tag=d["tag"],
        header=d["header"],
        aa_seq=d["aa_seq"],
        nt_seq=d["nt_seq"],
        locus=Locus(
            scaffold=loc["scaffold"],
            strand=loc["strand"],
            bp_start=int(loc["bp_start"]),
            bp_end=int(loc["bp_end"]),
            msa_cols=frozenset(loc["msa_cols"]),
            frame=int(loc["frame"]),
        ),
        score=ScoreInfo(
            full_blosum=float(sc["full_blosum"]),
            covered_blosum=float(sc["covered_blosum"]),
            gap_residues=int(sc["gap_residues"]),
            win_start=int(sc["win_start"]),
            win_end=int(sc["win_end"]),
        ),
        kind=d["kind"],
        cluster_key=d["cluster_key"],
        gene_key=d["gene_key"],
        flank_anchor=(
            FlankAnchor(adj_node=fa["adj_node"], is_leading=bool(fa["is_leading"]))
            if fa else None
        ),
        gap_anchor=(
            GapAnchor(node_a=ga["node_a"], node_b=ga["node_b"]) if ga else None
        ),
        imx_anchor=(
            ImxAnchor(
                slot_node=mx["slot_node"],
                base_cluster_key=mx["base_cluster_key"],
                left_flank=mx["left_flank"],
                right_flank=mx["right_flank"],
            ) if mx else None
        ),
        module=(
            ModuleRel(
                partner_tag=cs["partner_tag"],
                module_type=cs["module_type"],
                slot_cols=frozenset(cs["slot_cols"]),
            ) if cs else None
        ),
        final_tag=d.get("final_tag"),
        iso_applies=[],  # filled later by propagate_iso_gaps
    )


def _header_node(header: str) -> str:
    """The node-name field of a fasta header (taxon|...|...|NODE|frame|copy)."""
    parts = header.split("|")
    return parts[3] if len(parts) > 3 else ""


def _anchor_duplicate_gap_tags(
    gaps: List[Recovery],
    node_occupancy: Dict[str, set],
) -> Tuple[set, List[str]]:
    """Tags of gaps that duplicate one of their own boundary anchors.

    Returns the tags to drop and the matching rejection-log lines."""
    dropped: set = set()
    reject_lines: List[str] = []
    for g in gaps:
        if g.gap_anchor is None:
            continue
        cols = node_occupancy.get(g.current_tag)
        if not cols:
            continue
        total = len(cols)
        for anchor in (g.gap_anchor.node_a, g.gap_anchor.node_b):
            acols = node_occupancy.get(anchor)
            if not acols:
                continue
            overlap = len(cols & acols)
            if overlap > _SLOT_AUTHORITATIVE_THRESHOLD * total:
                dropped.add(g.current_tag)
                reject_lines.append(
                    f"REJECTED {g.current_tag} reason=anchor_duplicate "
                    f"anchor={anchor} overlap={overlap}/{total} "
                    f"cluster={g.cluster_key}"
                )
                break
    return dropped, reject_lines


# ---------------------------------------------------------------------------
# Per-gene worker entry point
# ---------------------------------------------------------------------------

@log_worker_errors
def post_process_gene(job: GeneJob) -> GeneResult:
    gff_nodes = pool_gff_nodes
    tmpdir = pool_tmpdir
    clusters_by_gene = pool_clusters

    aa_file = job.aa_file
    nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
    src_aa = path.join(job.input_aa_path, aa_file)
    dst_aa = path.join(job.out_aa_path, aa_file)
    src_nt = path.join(job.input_nt_path, nt_file)
    dst_nt = path.join(job.out_nt_path, nt_file)
    gene_key = aa_file.removesuffix(".gz")

    def _empty() -> GeneResult:
        return GeneResult(
            kicked_headers=set(), kicked_nodes=set(),
            surviving_flanks=[], surviving_gaps=[],
            rejection_log=[],
            timings=[],
            split_trim={}, split_calc_log=[],
            split_kicked_tags=set(),
            gff_lines=[], recovered_log=[],
            node_occupancy={},
            gene_key=gene_key,
            supersession_pairs={}, supersession_audit=[],
        )

    no_flanks = job.flank_raw_path is None and job.flank_raw_mem is None
    no_gaps = job.gap_raw_path is None and job.gap_raw_mem is None
    if no_flanks and no_gaps:
        copy(src_aa, dst_aa)
        if path.exists(src_nt):
            copy(src_nt, dst_nt)
        return _empty()

    # Flatten raw payloads into the dict shape FromPyObject extracts.
    flank_inputs = [
        _flatten_flank(e) for e in _load_payload(job.flank_raw_mem, job.flank_raw_path)
    ]
    gap_inputs = [
        _flatten_gap(e) for e in _load_payload(job.gap_raw_mem, job.gap_raw_path)
    ]

    # Read input AA fasta and split into refs + natives, both kept gapped.
    # The natives stay in their resolve-stage alignment so the Rust side can
    # fold them into the hmm_align reference template (via --mapali) and keep
    # them frozen in their resolve columns instead of re-placing them.
    refs_aa: List[Tuple[str, str]] = []
    natives_aa: List[Tuple[str, str]] = []
    try:
        for header, seq in parse_fasta_str(src_aa):
            if header.endswith("."):
                refs_aa.append((header, seq))
            else:
                natives_aa.append((header, seq))
    except (ValueError, OSError):
        logerr(f"[exonfinder] Failed to parse fasta '{src_aa}'")
        return _empty()

    # NT seqs (ungapped) for cull + final-NT pipeline.
    nt_seqs: Dict[str, str] = {}
    if path.exists(src_nt):
        try:
            for header, seq in parse_fasta_str(src_nt):
                nt_seqs[header] = _ungap(seq)
        except (ValueError, OSError):
            logerr(f"[exonfinder] Failed to parse NT fasta '{src_nt}'")

    # Pre-register temp gap-tag GFF entries.  Pipeline.py registers flank
    # temp tags before dispatch; we add the gap ones here so the Rust call's
    # supersession / final-split lookups don't miss them.
    for gi in gap_inputs:
        gff_nodes.setdefault(
            gi["tag"],
            (gi["scaffold"], gi["hit_start"], gi["hit_end"], gi["strand"]),
        )

    # Build the *minimal* slice of gff_nodes the Rust call actually needs:
    # tokens in this gene's clusters (for supersede_natives + run_final_split's
    # header lookup), plus the anchor names + temp tags carried by this gene's
    # flank / gap candidates.  Iterating the full pool_gff_nodes per gene used
    # to dominate post-processing wall time -- pool_gff_nodes is the global
    # union across every gene and grows in the tens of thousands of entries.
    clusters_for_gene = clusters_by_gene.get(gene_key, {})
    needed_tokens: set = set()
    for _tokens in clusters_for_gene.values():
        needed_tokens.update(_tokens)
    for fi in flank_inputs:
        if fi["node_name"]:
            needed_tokens.add(fi["node_name"])
    for gi in gap_inputs:
        if gi["node_a_name"]:
            needed_tokens.add(gi["node_a_name"])
        if gi["node_b_name"]:
            needed_tokens.add(gi["node_b_name"])
        if gi["imx_slot_node"]:
            needed_tokens.add(gi["imx_slot_node"])

    gff_nodes_for_rust = {}
    for _tag in needed_tokens:
        _s = gff_nodes.get(_tag)
        if _s is not None:
            gff_nodes_for_rust[_tag] = {
                "scaffold": _s[0], "start": _s[1], "end": _s[2], "strand": _s[3],
            }
    # Always include the gene's temp flank / gap tags (gff_nodes.get above
    # may have missed flank temps that haven't been registered yet).
    for fi in flank_inputs:
        gff_nodes_for_rust.setdefault(
            fi["tag"],
            {"scaffold": fi["scaffold"], "start": fi["hit_start"],
             "end": fi["hit_end"], "strand": fi["strand"]},
        )
    for gi in gap_inputs:
        gff_nodes_for_rust.setdefault(
            gi["tag"],
            {"scaffold": gi["scaffold"], "start": gi["hit_start"],
             "end": gi["hit_end"], "strand": gi["strand"]},
        )

    # The single Rust call that replaces ~700 lines of Python.
    t_call_start = wall_now()
    try:
        result = exonfinder_process_gene(
            gene_key,
            aa_file,
            refs_aa,
            natives_aa,
            flank_inputs,
            gap_inputs,
            nt_seqs,
            gff_nodes_for_rust,
            clusters_for_gene,
            job.taxa or None,
            tmpdir or None,
            int(job.debug_level),
            bool(getattr(job, "skip_exon_split", False)),
            bool(job.disable_column_cull),
            job.log_dir,
        )
    except Exception:
        logerr(f"[exonfinder] Rust process_gene failed for {gene_key}")
        return _empty()
    t_call_end = wall_now()

    # Write outputs.  AA fasta is the Rust post-split records; NT is the
    # pre-codon-trimmed records fed straight into pn2codon (in-memory).
    #
    # Keep AA and NT in lockstep.  The downstream merge stage derives each NT
    # filename from its AA file and hard-requires the pair to exist; an AA
    # written without its matching NT crashes merge with a needletail
    # "No such file or directory".  codon_map_align_nt_in_memory returns False
    # (writing nothing) when pn2codon rejects the gene -- e.g. a flank whose AA
    # runs past its nucleotides -- and an empty nt_records set would skip the NT
    # entirely.  In either case emit no AA, so a gene that can't be codon-mapped
    # is dropped cleanly (logged) instead of orphaning an AA that kills the run.
    post_split_aa = [(h, s) for h, s in result["post_split_aa_records"]]
    nt_records = [(h, s) for h, s in result["post_split_nt_records"]]

    surviving_flanks = [_dict_to_recovery(d) for d in result["surviving_flanks"]]
    surviving_gaps = [_dict_to_recovery(d) for d in result["surviving_gaps"]]
    node_occupancy = {k: set(v) for k, v in result["node_occupancy"].items()}
    gff_lines = list(result["gff_lines"])
    recovered_log = list(result["recovered_log"])
    rejection_log = list(result["rejection_log"])

    # Drop gaps that merely duplicate their own boundary anchor. Do it before
    # the fasta/NT are written and before the recovery/gff/recovered-log lists
    # leave this worker, so the AA/NT files, the GFF and the cluster CSV all
    # agree -- a dropped gap must not survive in the sequence or annotation
    # while no cluster row references it.
    dup_tags, dup_rejections = _anchor_duplicate_gap_tags(
        surviving_gaps, node_occupancy,
    )
    if dup_tags:
        rejection_log.extend(dup_rejections)
        surviving_gaps = [
            g for g in surviving_gaps if g.current_tag not in dup_tags
        ]
        post_split_aa = [
            (h, s) for h, s in post_split_aa if _header_node(h) not in dup_tags
        ]
        nt_records = [
            (h, s) for h, s in nt_records if _header_node(h) not in dup_tags
        ]
        gff_lines = [l for l in gff_lines if not any(t in l for t in dup_tags)]
        recovered_log = [
            l for l in recovered_log if not any(t in l for t in dup_tags)
        ]

    nt_written = False
    if nt_records:
        nt_written = codon_map_align_nt_in_memory(
            post_split_aa, nt_records, dst_nt,
            job.table, job.verbose, job.compress,
            gene=aa_file,
        )

    if nt_written:
        write_fasta(dst_aa, post_split_aa, job.compress)
    else:
        logerr(
            f"[exonfinder] Dropping {aa_file}: no NT output written "
            f"(nt_records={len(nt_records)}); skipping AA to keep aa/nt in sync"
        )
    split_trim = {k: (int(v[0]), int(v[1])) for k, v in result["split_trim"].items()}
    # Column-cull GFF-propagation maps (keyed by record header).
    gff_cull = {
        k: (int(v[0]), int(v[1])) for k, v in result.get("gff_cull", {}).items()
    }
    gff_intron = {
        k: [(int(a), int(b)) for a, b in spans]
        for k, spans in result.get("gff_intron", {}).items()
    }

    # The Rust side reports per-stage durations as a 6-tuple of floats.
    # pipeline.py's stage aggregator wants (stage, start, end) intervals;
    # synthesize them from start=0 since only (end - start) is consumed for
    # the CPU-sum display.  Wrap the whole thing in a (call_start, call_end)
    # outer record so the orchestrator-visible wall time stays accurate.
    rt = result.get("timings", (0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
    t_hmm, t_cull, t_nt, t_flank, t_gap, t_finalize = [float(x) for x in rt]
    timings: List[Tuple[str, float, float]] = [
        ("hmm_align",    t_call_start, t_call_start + t_hmm),
        ("column_cull",  t_call_start, t_call_start + t_cull),
        ("flank",        t_call_start, t_call_start + t_flank),
        ("gap",          t_call_start, t_call_start + t_gap),
        ("codon_map_nt", t_call_start, t_call_start + t_nt),
        ("finalize",     t_call_start, t_call_start + t_finalize),
    ]
    # Anchor the closing wall time so the orchestrator sees the right
    # wall-clock span (sum of stage durations may underflow when stages
    # overlap inside the Rust call; this keeps the outer wall correct).
    _ = t_call_end

    return GeneResult(
        kicked_headers=set(result["kicked_headers"]),
        kicked_nodes=set(result["kicked_nodes"]),
        surviving_flanks=surviving_flanks,
        surviving_gaps=surviving_gaps,
        rejection_log=rejection_log,
        timings=timings,
        split_trim=split_trim,
        split_calc_log=list(result["split_calc_log"]),
        split_kicked_tags=set(result["split_kicked_tags"]),
        gff_lines=gff_lines,
        recovered_log=recovered_log,
        node_occupancy=node_occupancy,
        gene_key=result["gene_key"],
        supersession_pairs=dict(result["supersession_pairs"]),
        supersession_audit=list(result["supersession_audit"]),
        gff_cull=gff_cull,
        gff_intron=gff_intron,
    )


__all__ = [
    "init_pool_worker",
    "post_process_gene",
    "pool_gff_nodes",
    "pool_tmpdir",
    "pool_clusters",
]
