"""Pipeline orchestrator and per-folder output writers.

Owns the high-level flow:
  * Resolve paths, run the Rust exon-DP, insert gap and flank candidates
    as temp recoveries, fan out to the worker pool, fold the per-gene
    results back together.
  * Emit the cluster CSV (with iso-gap propagation, IMX-replacement /
    module-alt rows, recomputed coverage / ambiguity metrics).
  * Merge worker GFF lines into the resolve GFF (apply native split
    trims, drop kicked nodes, sort, write).
  * Write the module / IMX / supersession / iso-gap audit log.
  * Hand off to pseudogene detection.

Per-gene number-crunching lives in :mod:`.post_process`; foundational
types and helpers live in :mod:`.core`; cluster utilities, dedup, and
the final split live in :mod:`.recovery`.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from multiprocessing import Pool
from os import listdir, makedirs, path
from pathlib import Path
from shutil import rmtree
from tempfile import mkdtemp
from time import perf_counter
from typing import Any, Dict, List, Optional, Set, Tuple

import msgspec.json as mjson
from sapphyre_tools import exon_dp, apply_gff_culls

from ...utils.common import is_genome_by_flag, run_root
from ...utils.core import get_temp_dir, logv, log_step, reset_lap
from ...utils.parsers import parse_fasta
# mxm_label + pseudogene_detect are now invoked from consensus_merge, not here.
from .core import (
    GeneJob,
    GeneState,
    IsoApply,
    IsoState,
    ImxAnchor,
    Recovery,
    SlotKind,
    _DROP_LINE,
    _GAP_ISOFORM_UNFILLED_THRESHOLD,
    _PARTIAL_SLOT_POLICY,
    _gff_name,
    _is_final_recovery_tag,
    _is_recovered_token,
    _rewrite_gff_lines,
    _tag_from_header,
    parse_fasta_str,
)
from .post_process import init_pool_worker, post_process_gene
from .recovery import (
    _build_gene_metrics_ctx,
    _parse_resolve_clusters,
    _recompute_cluster_metrics,
    slot_state,
)


# ---------------------------------------------------------------------------
# Cluster CSV writer
# ---------------------------------------------------------------------------

def _gap_applies_to_isoform(
    gap_data_cols: frozenset,
    base_flanks: Tuple[str, str],
    iso: IsoState,
) -> Tuple[bool, Optional[str], str]:
    node_a, node_b = base_flanks
    iso_tokens = iso.raw_tokens
    share_a = node_a and node_a in iso_tokens
    share_b = node_b and node_b in iso_tokens
    if not (share_a or share_b):
        return False, None, "no_shared_flank"
    if not gap_data_cols:
        return True, None, "accepted(no_data_cols)"

    occupancy = slot_state(gap_data_cols, iso)
    gap_first = min(gap_data_cols)
    gap_last = max(gap_data_cols)
    unfilled_frac = (
        (occupancy.total - occupancy.cover) / occupancy.total
        if occupancy.total > 0 else 1.0
    )
    cover_str = f"cover={occupancy.cover}/{occupancy.total}"
    share_str = f"shared_a={bool(share_a)},shared_b={bool(share_b)}"

    if occupancy.kind == SlotKind.AUTHORITATIVE_FILL:
        if occupancy.tok_cols is not None:
            tok_lo, tok_hi = occupancy.tok_cols
            return False, None, (
                f"AUTHORITATIVE_FILL(by={occupancy.by},"
                f"tok_cols={tok_lo}-{tok_hi},"
                f"gap_cols={gap_first}-{gap_last},{cover_str})"
            )
        return False, None, (
            f"AUTHORITATIVE_FILL(by={occupancy.by},"
            f"unfilled={unfilled_frac:.2f}<{_GAP_ISOFORM_UNFILLED_THRESHOLD},"
            f"{cover_str})"
        )

    if occupancy.kind == SlotKind.PARTIAL and _PARTIAL_SLOT_POLICY == "reject":
        return False, None, (
            f"PARTIAL_REJECTED(by={occupancy.by},"
            f"unfilled={unfilled_frac:.2f},{cover_str},{share_str})"
        )

    # EMPTY, OUT_OF_SCAN_SCOPE, or PARTIAL-with-accept-policy: accept.
    # node_a is the gap's before-flank; the cluster list is genomic-ascending,
    # so inserting after it lands the gap correctly on either strand -- exactly
    # what the base row does. Only re-derive an anchor when node_a is gone.
    if share_a:
        return True, node_a, (
            f"{occupancy.kind.upper()}(anchor=node_a,{cover_str},{share_str})"
        )

    best_tok: Optional[str] = None
    best_last = -1
    for tok in iso_tokens:
        if _is_recovered_token(tok):
            continue
        cols = iso.node_occupancy.get(tok)
        if not cols:
            continue
        last = max(cols)
        if last < gap_first and last > best_last:
            best_last = last
            best_tok = tok

    if best_tok is None and share_b and node_b:
        try:
            j = iso_tokens.index(node_b) - 1
            while j >= 0 and _is_recovered_token(iso_tokens[j]):
                j -= 1
            if j >= 0:
                best_tok = iso_tokens[j]
        except ValueError:
            pass

    return True, best_tok, (
        f"{occupancy.kind.upper()}(unfilled={unfilled_frac:.2f},"
        f"{cover_str},{share_str})"
    )


def propagate_iso_gaps(
    cluster_csv_path: str,
    gene_states: Dict[str, GeneState],
) -> List[str]:
    """Walk the input cluster CSV; for each (base_gap, iso) decide if the
    gap applies. Mutates each accepted recovery's ``iso_applies`` list and
    returns the per-decision audit log."""
    iso_gap_log: List[str] = []
    if not gene_states or not path.exists(cluster_csv_path):
        return iso_gap_log

    with open(cluster_csv_path) as _fp:
        for _li, raw in enumerate(_fp):
            if _li == 0:
                continue
            stripped_line = raw.rstrip("\n")
            if not stripped_line:
                continue
            fields = stripped_line.split(",")
            if len(fields) < 6:
                continue
            gene_file_csv = fields[0].removesuffix(".gz")
            c_key_csv = fields[1]
            if "_" not in c_key_csv:
                continue
            base_key_csv = c_key_csv.rsplit("_", 1)[0]

            # Rust may give us .gz or non-.gz; try both.
            gs = gene_states.get(gene_file_csv) or gene_states.get(gene_file_csv + ".gz")
            if gs is None:
                continue

            base_gaps = gs.base_gaps_for_propagation(base_key_csv)
            if not base_gaps:
                continue

            iso_tokens = [t.strip() for t in fields[5].split("; ") if t.strip()]
            if not iso_tokens:
                continue

            iso_native_recoveries = gs.by_cluster(c_key_csv)

            _scan_lo, _scan_hi = -1, -1
            for _tok in iso_tokens:
                if _is_recovered_token(_tok):
                    continue
                _cols = gs.node_occupancy.get(_tok)
                if _cols:
                    _tlo, _thi = min(_cols), max(_cols)
                    if _scan_lo == -1 or _tlo < _scan_lo:
                        _scan_lo = _tlo
                    if _thi > _scan_hi:
                        _scan_hi = _thi
            if _scan_lo == -1:
                _scan_lo, _scan_hi = 0, -1

            iso_state = IsoState(
                iso_key=c_key_csv,
                raw_tokens=iso_tokens,
                native_recoveries=iso_native_recoveries,
                scan_scope=(_scan_lo, _scan_hi),
                node_occupancy=gs.node_occupancy,
            )

            for gap_rec in base_gaps:
                node_a = gap_rec.gap_anchor.node_a
                node_b = gap_rec.gap_anchor.node_b
                gap_data_cols = gap_rec.locus.msa_cols
                gap_tag = gap_rec.current_tag
                accepted, iso_after, reason = _gap_applies_to_isoform(
                    gap_data_cols, (node_a, node_b), iso_state,
                )
                iso_gap_log.append(
                    f"gene={gene_file_csv} iso={c_key_csv} gap={gap_tag} "
                    f"base_flanks=({node_a},{node_b}) -> "
                    f"{'ACCEPT' if accepted else 'REJECT'} {reason}"
                    + (f" iso_after={iso_after}" if iso_after else "")
                )
                if accepted:
                    anchor = iso_after if iso_after else node_a
                    gap_rec.iso_applies.append(IsoApply(
                        iso_key=c_key_csv,
                        anchor_node=anchor,
                        slot_kind=SlotKind.EMPTY,
                    ))

    return iso_gap_log


def _apply_insertions(node_tokens, insertions):
    for new_node, after_node, before_node in insertions:
        if before_node and not any(
            t == before_node for t in node_tokens if not _is_recovered_token(t)
        ):
            continue
        for ni, token in enumerate(node_tokens):
            if token == after_node:
                node_tokens.insert(ni + 1, new_node)
                break
    return node_tokens


_PARALOG_FLANK_COVERAGE = 0.85


def _route_paralog_flanks(
    gene_states: Dict[str, GeneState],
    clusters_by_gene: Dict[str, Dict[str, List[str]]],
    out_aa_path: str,
) -> Tuple[Dict[str, List[Recovery]], List[str]]:
    standalone_by_gene: Dict[str, List[Recovery]] = {}
    audit: List[str] = []

    for gene_file, gs in gene_states.items():
        flanks = [r for r in gs.recoveries if r.kind == "FLANK"]
        if not flanks:
            continue
        gene_clusters = (
            clusters_by_gene.get(gene_file)
            or clusters_by_gene.get(gene_file + ".gz")
        )
        if not gene_clusters:
            continue

        aa_path = path.join(out_aa_path, gene_file)
        if not path.exists(aa_path):
            gz = aa_path + ".gz"
            if path.exists(gz):
                aa_path = gz
        if not path.exists(aa_path):
            continue
        try:
            node_data, _ref_coords, _mrl = _build_gene_metrics_ctx(aa_path)
        except (OSError, ValueError):
            continue

        to_standalone: List[Recovery] = []
        to_imx: List[Tuple[Recovery, str]] = []
        for fr in flanks:
            ck = fr.cluster_key
            if not ck:
                continue
            tokens = gene_clusters.get(ck)
            if not tokens:
                continue
            natives = [t for t in tokens if not _is_recovered_token(t)]
            if not natives:
                continue
            flank_cols, _seq = node_data.get(fr.current_tag, (set(), ""))
            if not flank_cols:
                continue

            shadowed: List[Tuple[str, float]] = []
            for tok in natives:
                cols, _ = node_data.get(tok, (set(), ""))
                if not cols:
                    continue
                cov = len(flank_cols & cols) / len(cols)
                if cov >= _PARALOG_FLANK_COVERAGE:
                    shadowed.append((tok, cov))

            if not shadowed:
                continue

            if len(shadowed) == 1 and len(natives) >= 2:
                slot_tok, cov = shadowed[0]
                to_imx.append((fr, slot_tok))
                audit.append(
                    f"IMX_CONVERT_FLANK {fr.current_tag} "
                    f"gene={gene_file} cluster={ck} slot={slot_tok} "
                    f"coverage={cov:.3f}"
                )
            else:
                covs = ",".join(f"{t}={c:.2f}" for t, c in shadowed)
                to_standalone.append(fr)
                audit.append(
                    f"STANDALONE_PARALOG_FLANK {fr.current_tag} "
                    f"gene={gene_file} cluster={ck} "
                    f"shadowed={len(shadowed)}/{len(natives)} ({covs})"
                )

        if not to_standalone and not to_imx:
            continue

        partner_tmps: Set[str] = set()
        for fr in to_standalone:
            if fr.module is not None and fr.module.partner_tag:
                partner_tmps.add(fr.module.partner_tag)
        for fr, _slot in to_imx:
            if fr.module is not None and fr.module.partner_tag:
                partner_tmps.add(fr.module.partner_tag)

        for fr, slot_tok in to_imx:
            fr.imx_anchor = ImxAnchor(
                slot_node=slot_tok,
                base_cluster_key=fr.cluster_key,
                left_flank="",
                right_flank="",
            )
            fr.module = None

        if to_standalone:
            standalone_tmps = {fr.tag for fr in to_standalone}
            gs.recoveries = [
                r for r in gs.recoveries if r.tag not in standalone_tmps
            ]
            standalone_by_gene[gene_file] = list(to_standalone)

        if partner_tmps:
            for r in gs.recoveries:
                if r.tag in partner_tmps:
                    r.module = None

        gs.finalize_modules()

    return standalone_by_gene, audit


def _blank_seam_residues(seq: str, left: int, right: int) -> str:
    """Gap-mask the first ``left`` and last ``right`` non-gap residues of an
    aligned row -- the seam columns the split trimmed off a node's ends, so the
    recomputed ambiguity/coverage reflect the post-split boundaries."""
    if not left and not right:
        return seq
    data = [i for i, c in enumerate(seq) if c not in "-."]
    n = len(data)
    if n == 0:
        return seq
    blank = set(data[:left])
    if right:
        blank |= set(data[max(0, n - right):])
    if not blank:
        return seq
    return "".join("-" if i in blank else c for i, c in enumerate(seq))


def write_clusters_csv(
    cluster_csv_path: str,
    csv_out: str,
    gene_states: Dict[str, GeneState],
    supersession_map: Dict[str, Dict[str, str]],
    out_aa_path: str,
    all_split_trim: Dict[str, Tuple[int, int]],
    standalone_flanks: Optional[Dict[str, List[Recovery]]] = None,
) -> Set[Tuple[str, str]]:
    """Write the exonfinder cluster CSV. Returns the set of (gene_file,
    cluster_key) pairs that emitted module-alt isoform rows; used by the
    audit log to flag module slots whose alts never made it out."""
    module_emitted_clusters: Set[Tuple[str, str]] = set()
    if not path.exists(cluster_csv_path):
        return module_emitted_clusters

    with open(cluster_csv_path) as fp:
        csv_lines = fp.readlines()

    metrics_ctx_cache: Dict[
        str, Tuple[Dict[str, Tuple[set, str]], set, float]
    ] = {}

    def _get_metrics_ctx(
        gene_file_token: str,
    ) -> Tuple[Dict[str, Tuple[set, str]], set, float]:
        if gene_file_token in metrics_ctx_cache:
            return metrics_ctx_cache[gene_file_token]
        aa_path = path.join(out_aa_path, gene_file_token)
        if not path.exists(aa_path):
            gz_path = aa_path + ".gz"
            if path.exists(gz_path):
                aa_path = gz_path
        ctx = _build_gene_metrics_ctx(aa_path)
        if all_split_trim:
            # The split's seam trims live in the coords/GFF, not the written aa,
            # so mask them here before metrics -- otherwise ambiguity counts the
            # pre-split seam overlaps the split already resolved.
            nd, rc, mrl = ctx
            nd = {
                tok: (
                    cols,
                    _blank_seam_residues(seq, *all_split_trim[tok])
                    if tok in all_split_trim else seq,
                )
                for tok, (cols, seq) in nd.items()
            }
            ctx = (nd, rc, mrl)
        metrics_ctx_cache[gene_file_token] = ctx
        return ctx

    def _emit_row(out_fields: List[str], fp_) -> None:
        nd, rc, mrl = _get_metrics_ctx(out_fields[0])
        row_tokens = [t.strip() for t in out_fields[5].split("; ") if t.strip()]
        cov, _ambig, ambig_frac = _recompute_cluster_metrics(
            row_tokens, nd, rc, mrl,
        )
        out_fields[3] = "0" if round(cov, 4) == 0 else f"{cov:.4f}"
        out_fields[4] = "0" if round(ambig_frac, 4) == 0 else f"{ambig_frac:.4f}"
        fp_.write(",".join(out_fields) + "\n")

    imx_iso_counters: Dict[Tuple[str, str], int] = {}
    max_base_idx_per_gene: Dict[str, int] = {}
    for line in csv_lines[1:]:
        stripped = line.rstrip("\n")
        if not stripped:
            continue
        f = stripped.split(",")
        if len(f) < 2:
            continue
        gf = f[0].removesuffix(".gz")
        ck = f[1]
        bk = ck.rsplit("_", 1)[0] if "_" in ck else ck
        try:
            suffix = int(ck.rsplit("_", 1)[1]) + 1 if "_" in ck else 1
        except ValueError:
            suffix = 1
        key = (gf, bk)
        if key not in imx_iso_counters or suffix > imx_iso_counters[key]:
            imx_iso_counters[key] = suffix
        try:
            base_int = int(bk)
        except ValueError:
            base_int = -1
        if base_int >= 0 and base_int > max_base_idx_per_gene.get(gf, -1):
            max_base_idx_per_gene[gf] = base_int

    next_standalone_idx: Dict[str, int] = {
        gf: max_base_idx_per_gene.get(gf, -1) + 1
        for gf in (standalone_flanks or {})
    }
    pending_standalone: Dict[str, List[Recovery]] = dict(standalone_flanks or {})

    def _flush_standalone(gene_file_token: str, fp_) -> None:
        flanks = pending_standalone.pop(gene_file_token, None)
        if not flanks:
            return
        idx = next_standalone_idx.get(gene_file_token, 0)
        for fr in flanks:
            out_fields = [
                gene_file_token,
                str(idx),
                "1",
                "",
                "",
                fr.current_tag,
                "",
                "",
                "",  # pass2_group; standalone flanks have none
                "",  # group_primary
            ]
            _emit_row(out_fields, fp_)
            idx += 1
        next_standalone_idx[gene_file_token] = idx

    with open(csv_out, "w") as fp:
        if csv_lines:
            fp.write(csv_lines[0])

        last_emitted_gene: Optional[str] = None
        for line in csv_lines[1:]:
            stripped = line.rstrip("\n")
            if not stripped:
                continue
            fields = stripped.split(",")
            if len(fields) < 7:
                fp.write(line)
                continue

            gene_file = fields[0].removesuffix(".gz")
            if last_emitted_gene is not None and last_emitted_gene != gene_file:
                _flush_standalone(last_emitted_gene, fp)
            last_emitted_gene = gene_file
            c_key = fields[1]

            gs = gene_states.get(gene_file) or gene_states.get(gene_file + ".gz")

            if gs is not None:
                if "_" in c_key:
                    insertions = (
                        gs.iso_propagation_anchors(c_key)
                        + gs.gap_insertions_for_cluster(c_key)
                    )
                else:
                    insertions = gs.gap_insertions_for_cluster(c_key)
                m_ins = gs.flank_insertions()
            else:
                insertions = []
                m_ins = []

            if not insertions:
                insertions = None

            rep = gs.module_rep_for(c_key) if gs is not None else None
            alts = gs.module_alternatives(c_key) if rep is not None else []
            has_module = rep is not None and bool(alts)
            module_type = (
                (alts[0].module.module_type if alts[0].module else "IMX")
                if has_module else None
            )

            gene_kicks = gs.kicked_nodes if gs is not None else set()
            gene_subs = supersession_map.get(gene_file, {})

            _input_token_set = (
                {t.strip() for t in fields[5].split("; ") if t.strip()}
                if gs is not None and "_" not in c_key else set()
            )
            has_imx_for_cluster = bool(_input_token_set) and any(
                slot_node in _input_token_set
                for _t, slot_node, _c in (
                    gs.imx_replacements() if gs is not None else []
                )
            )

            if (not insertions and not m_ins and not has_module
                    and not has_imx_for_cluster):
                if gene_kicks or gene_subs:
                    node_tokens = [t.strip() for t in fields[5].split("; ") if t.strip()]
                    new_tokens = [gene_subs.get(t, t) for t in node_tokens if t not in gene_kicks]
                    if new_tokens == node_tokens:
                        fp.write(line)
                        continue
                    if not new_tokens:
                        continue
                    fields[5] = "; ".join(new_tokens)
                    fields[2] = str(len(new_tokens))
                    _emit_row(fields, fp)
                else:
                    fp.write(line)
                continue

            node_tokens = [t.strip() for t in fields[5].split("; ") if t.strip()]
            node_tokens = [gene_subs.get(t, t) for t in node_tokens]
            if insertions:
                node_tokens = _apply_insertions(node_tokens, insertions)

            for flank_node, adj_node, is_leading, strand in m_ins:
                # is_leading is MSA-direction, but the cluster CSV is genomic-
                # ascending (matches MSA on '+', reversed on '-'). Flip the insert
                # side on '-' so the flank lands on the correct genomic flank.
                insert_before = is_leading != (strand == "-")
                for ni, token in enumerate(node_tokens):
                    if token == adj_node:
                        node_tokens.insert(ni if insert_before else ni + 1, flank_node)
                        break

            if gene_kicks:
                node_tokens = [t for t in node_tokens if t not in gene_kicks]
            if not node_tokens:
                continue

            fields[5] = "; ".join(node_tokens)
            fields[2] = str(len(node_tokens))
            # IMX replacements emit an alt against this row only when the
            # row is a base (no _N) and a replacement's slot is present.
            # Mirror _emit_iso's gating so the base-label test matches what
            # actually emits below.
            has_imx_alt = (
                gs is not None
                and "_" not in c_key
                and any(
                    slot_node in node_tokens
                    for _t, slot_node, _c in gs.imx_replacements()
                )
            )
            # The rep / base row is the anchor others diff against, not an
            # alternative; label it BASE whenever alternatives exist (a
            # module pair here, or an IMX replacement targeting this row).
            # The alt rows are labeled by _emit_iso. Preserve any
            # pre-existing resolve label.
            if has_module or has_imx_alt:
                while len(fields) < 8:
                    fields.append("")
                if not fields[7]:
                    fields[7] = "BASE"
            _emit_row(fields, fp)

            if gs is None:
                continue

            # Module alts / IMX replacements: substitute one slot token,
            # advance the iso suffix counter, write the row. base_c_key
            # keeps sibling numbering aligned with imx_iso_counters.
            base_c_key = c_key.rsplit("_", 1)[0] if "_" in c_key else c_key
            counter_key = (gene_file, base_c_key)

            def _emit_iso(repl_tag: str, slot_token: str, module_type: str,
                          _nt=node_tokens, _ck=counter_key,
                          _fields=fields, _bk=base_c_key) -> None:
                if slot_token not in _nt:
                    return
                iso_tokens = [repl_tag if t == slot_token else t for t in _nt]
                idx = imx_iso_counters.get(_ck, 1)
                imx_iso_counters[_ck] = idx + 1
                out_fields = list(_fields)
                out_fields[1] = f"{_bk}_{idx}"
                out_fields[5] = "; ".join(iso_tokens)
                out_fields[2] = str(len(iso_tokens))
                while len(out_fields) < 8:
                    out_fields.append("")
                out_fields[7] = module_type
                _emit_row(out_fields, fp)

            # Module alts: lookup by full c_key (module pairs are single-cluster,
            # keyed under the cluster they were detected in, _N suffix included).
            # Base and iso rows each carry their own slot; the matching c_key emits.
            if has_module:
                rep_tag = rep.current_tag
                for alt in alts:
                    _emit_iso(alt.current_tag, rep_tag, module_type)
                module_emitted_clusters.add((gene_file, c_key))

            # IMX replacements are gene-keyed (no per-cluster index);
            # gating on base rows prevents per-iso duplication.
            if "_" not in c_key:
                for repl_tag, slot_node, _repl_cluster in gs.imx_replacements():
                    _emit_iso(repl_tag, slot_node, "IMX")

        if last_emitted_gene is not None:
            _flush_standalone(last_emitted_gene, fp)
        for orphan_gene in list(pending_standalone.keys()):
            _flush_standalone(orphan_gene, fp)

    return module_emitted_clusters


# ---------------------------------------------------------------------------
# GFF merge
# ---------------------------------------------------------------------------

def write_exonfinder_gff(
    resolve_gff_path: Optional[str],
    out_gff_path: str,
    worker_gff_lines: List[str],
    all_split_trim: Dict[str, Tuple[int, int]],
    all_kicked_nodes: Set[str],
) -> None:
    """Read resolve_gff_path, append worker_gff_lines, apply native split
    trims, drop kicked nodes, sort, and write to out_gff_path. Returns
    silently if resolve_gff_path is missing."""
    if not resolve_gff_path or not path.exists(resolve_gff_path):
        return

    with open(resolve_gff_path) as fp:
        raw_lines = [line.rstrip("\n") for line in fp]

    version_line = ""
    seq_region_lines: Dict[str, str] = {}
    data_lines = []
    for line in raw_lines:
        if line.startswith("##gff-version"):
            version_line = line
        elif line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) >= 2:
                seq_region_lines[parts[1]] = line
        elif line and not line.startswith("#"):
            data_lines.append(line)

    data_lines.extend(worker_gff_lines)

    # Propagate native split trims to source-GFF coords. Recovery lines were
    # already rewritten in the worker (their loci carry the trim); skip them
    # here.
    if all_split_trim:
        def _native_span(parts, name):
            if not name or _is_final_recovery_tag(name):
                return None
            trim = all_split_trim.get(name)
            if trim is None:
                return None
            left, right = trim
            try:
                s, e = int(parts[3]), int(parts[4])
            except ValueError:
                return None
            # Minus strand: left/right are AA-end trims, so swap bp ends.
            if parts[6] == "-":
                s += right * 3
                e -= left * 3
            else:
                s += left * 3
                e -= right * 3
            if s > e:
                return _DROP_LINE  # fully trimmed away
            return s, e

        data_lines = _rewrite_gff_lines(data_lines, _native_span)

    if all_kicked_nodes:
        filtered_data = []
        for line in data_lines:
            parts = line.split("\t")
            if len(parts) >= 9:
                if _gff_name(parts) in all_kicked_nodes:
                    continue
            filtered_data.append(line)
        data_lines = filtered_data

    def _gff_sort_key(line):
        parts = line.split("\t")
        scaffold = parts[0]
        try:
            start = int(parts[3])
        except (ValueError, IndexError):
            start = 0
        try:
            end = int(parts[4])
        except (ValueError, IndexError):
            end = 0
        return (scaffold, start, end)

    data_lines.sort(key=_gff_sort_key)

    gff_lines_out = [version_line] if version_line else []
    current_scaffold = None
    for line in data_lines:
        scaffold = line.split("\t", 1)[0]
        if scaffold != current_scaffold:
            current_scaffold = scaffold
            region_line = seq_region_lines.get(scaffold)
            if region_line:
                gff_lines_out.append(region_line)
        gff_lines_out.append(line)

    with open(out_gff_path, "w") as fp:
        fp.write("\n".join(gff_lines_out) + "\n")


def rewrite_recovery_gff_spans(
    all_gff_lines: List[str],
    gene_states: Dict[str, GeneState],
) -> List[str]:
    """Rewrite recovery-line bp ranges to match their post-split loci.
    Collapsed recoveries (bp_start >= bp_end after split) keep the old
    coords; the subsequent kick filter drops them entirely."""
    rec_by_final_tag: Dict[str, Recovery] = {
        r.final_tag: r for _gs in gene_states.values() for r in _gs.recoveries
        if r.final_tag is not None
    }

    def _recovery_span(parts, name):
        if not name or not _is_final_recovery_tag(name):
            return None
        rec = rec_by_final_tag.get(name)
        if rec is None:
            return None
        s, e = rec.locus.bp_start, rec.locus.bp_end
        if s >= e:
            return None
        return s, e

    return _rewrite_gff_lines(all_gff_lines, _recovery_span)


# ---------------------------------------------------------------------------
# Module audit log
# ---------------------------------------------------------------------------

def write_module_audit_log(
    log_dir: str,
    gene_states: Dict[str, GeneState],
    all_rejections: List[str],
    iso_gap_log: List[str],
    superseded_audit_lines: List[str],
    module_emitted_clusters: Set[Tuple[str, str]],
    paralog_flank_audit_lines: Optional[List[str]] = None,
) -> None:
    module_recs_all: List[Tuple[str, Recovery]] = [
        (gk, r) for gk, _gs in gene_states.items()
        for r in _gs.module_recoveries()
    ]
    module_entries = [r for r in all_rejections if r.startswith("MODULE_DETECTED")]
    group_summary_entries = [r for r in all_rejections if r.startswith("GROUP_SUMMARY")]

    if not (module_recs_all or module_entries or group_summary_entries
            or iso_gap_log or superseded_audit_lines
            or paralog_flank_audit_lines):
        return

    def _audit_region(r: Recovery) -> str:
        # Match the Rust fmt_region key: scaffold:gstart-gend(strand):frame.
        return f"{r.locus.scaffold}:{r.locus.bp_start}-{r.locus.bp_end}({r.locus.strand}):{r.locus.frame}"

    def _audit_stats(r: Recovery) -> str:
        return (f"blosum={r.score.full_blosum:.1f}%/{r.score.covered_blosum:.1f}% "
                f"len={r.score.gap_residues}")

    per_gene_tmp_to_rec: Dict[str, Dict[str, Recovery]] = defaultdict(dict)
    for gk, _gs in gene_states.items():
        for r in _gs.recoveries:
            per_gene_tmp_to_rec[gk][r.tag] = r

    audit_lines: List[str] = []
    orphan_count = paired_count = 0
    for gene_key, rec in module_recs_all:
        base_kind = "FLANK" if rec.kind == "FLANK" else "GAP"
        partner_tmp = rec.module.partner_tag
        final_tag = rec.current_tag
        ctype = rec.module.module_type

        if not partner_tmp:
            audit_lines.append(
                f"MODULE_ORPHAN {final_tag} kind={base_kind} type={ctype} "
                f"reason=no_partner_tmp gene={gene_key} cluster={rec.cluster_key}"
            )
            audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
            orphan_count += 1
            continue
        partner_rec = per_gene_tmp_to_rec.get(gene_key, {}).get(partner_tmp)
        if partner_rec is None or partner_rec.final_tag is None:
            audit_lines.append(
                f"MODULE_ORPHAN {final_tag} kind={base_kind} type={ctype} "
                f"reason=partner_dropped partner_tmp={partner_tmp} "
                f"gene={gene_key} cluster={rec.cluster_key}"
            )
            audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
            orphan_count += 1
            continue
        if partner_rec.module is None:
            raise RuntimeError(
                f"module partner {partner_rec.final_tag} of {final_tag} "
                f"survived but has no module field; bidirectional "
                f"module metadata propagation broken"
            )
        audit_lines.append(
            f"MODULE_PAIRED {final_tag} <-> {partner_rec.final_tag} "
            f"kind={base_kind} type={ctype} cluster={rec.cluster_key}"
        )
        audit_lines.append(f"  {final_tag}: region={_audit_region(rec)} {_audit_stats(rec)}")
        audit_lines.append(
            f"  {partner_rec.final_tag}: region={_audit_region(partner_rec)} "
            f"{_audit_stats(partner_rec)}"
        )
        paired_count += 1

    emission_orphans: List[str] = []
    for gk, gs in gene_states.items():
        for cluster_key, members in gs.module_slots_by_cluster().items():
            if len(members) < 2:
                continue
            if (gk, cluster_key) in module_emitted_clusters:
                continue
            rep = members[0]
            alt_tags = [m.current_tag for m in members[1:]]
            emission_orphans.append(
                f"MODULE_EMISSION_ORPHAN gene={gk} cluster={cluster_key} "
                f"rep={rep.current_tag} "
                f"orphaned_alts=[{','.join(alt_tags)}] "
                f"reason=csv_writer_did_not_consume_cluster_key"
            )

    with open(path.join(log_dir, "exonfinder_module_audit.log"), "w") as f:
        f.write("# ExonFinder module/IMX audit\n\n")
        if audit_lines:
            f.write(f"=== SURVIVAL AUDIT ({paired_count} paired, {orphan_count} orphan) ===\n\n")
            f.write("\n".join(audit_lines))
            f.write("\n\n")
        f.write(f"=== EMISSION ORPHANS ({len(emission_orphans)}) ===\n\n")
        if emission_orphans:
            f.write("\n".join(emission_orphans))
            f.write("\n\n")
        if group_summary_entries:
            f.write("=== GROUP SUMMARIES ===\n\n")
            f.write("\n".join(group_summary_entries))
            f.write("\n\n")
        if module_entries:
            f.write("=== MODULE DETECTIONS ===\n\n")
            f.write("\n".join(module_entries))
            f.write("\n\n")
        if superseded_audit_lines:
            f.write(f"=== NATIVE SUPERSESSIONS ({len(superseded_audit_lines)}) ===\n\n")
            f.write("\n".join(superseded_audit_lines))
            f.write("\n\n")
        if paralog_flank_audit_lines:
            f.write(f"=== PARALOG FLANKS ({len(paralog_flank_audit_lines)}) ===\n\n")
            f.write("\n".join(paralog_flank_audit_lines))
            f.write("\n\n")
        if iso_gap_log:
            f.write(
                f"=== ISO GAP PROPAGATION (threshold "
                f">={_GAP_ISOFORM_UNFILLED_THRESHOLD:.0%} unfilled) ===\n\n"
            )
            f.write("\n".join(iso_gap_log))
            f.write("\n")


# ---------------------------------------------------------------------------
# do_folder orchestrator
# ---------------------------------------------------------------------------

def do_folder(folder: str, args, sub_dir: str) -> bool:
    reset_lap()

    is_genome = is_genome_by_flag(folder)
    if not is_genome:
        logv(f"Skipping {folder}: not a genome assembly.")
        return True

    logv(f"ExonFinder processing: {folder}")

    # Resolve input paths
    orthoset_root = Path(run_root(folder, args.orthoset))
    input_folder = Path(orthoset_root, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(orthoset_root, sub_dir)

    input_aa_path = str(input_folder / "aa")

    # Output directory
    output_folder = path.join(str(orthoset_root), "outlier", "exonfinder")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    # Find GFF path (needed for post-processing GFF merge)
    resolve_gff_path = None
    for search_dir in [input_folder, Path(orthoset_root, "outlier", "resolve")]:
        if search_dir.exists():
            matches = sorted(search_dir.glob("*_coords.gff"))
            if matches:
                resolve_gff_path = str(matches[0])
                break

    # Cluster CSV path (needed for post-processing CSV update)
    cluster_csv_path = str(input_folder / "resolve_clusters.csv")
    clusters_by_gene = _parse_resolve_clusters(cluster_csv_path)

    # Call Rust via pyo3 — reads RocksDB, GFF, clusters, FASTAs directly
    logv("Running exon_dp...")
    start = perf_counter()
    rust_output = exon_dp(str(orthoset_root), sub_dir, str(folder))
    print(f"Rust took {perf_counter()-start:.2f}s")

    gff_nodes: Dict[str, Tuple[str, int, int, str]] = {
        name: (e["scaffold"], e["start"], e["end"], e["strand"])
        for name, e in rust_output["gff_nodes"].items()
    }
    genes = rust_output["genes"]
    genome_count = rust_output["genome_count"]
    all_genes = [i for i in listdir(input_aa_path) if i.endswith(".fa") or ".fa." in i]

    all_log: List[str] = []
    all_gff_lines: List[str] = []
    gene_to_gap: Dict[str, List[Recovery]] = defaultdict(list)
    gap_total_hits = 0
    total_gaps = 0
    total_hits = 0
    _debug_level = args.debug
    # Per-window rows; consumed at end to build exonfinder_search.csv.
    search_window_rows: List[Dict[str, Any]] = []

    t_gap_insert = perf_counter()
    for gi, result in enumerate(rust_output["results"]):
        gene_name = genes[gi] if gi < len(genes) else "?"
        gaps = result["gaps"]
        hits = result["hits"]
        all_log.extend(result["log"])
        total_gaps += gaps
        total_hits += hits

        # Process gap candidates from this gene's result
        gap_cands = result.get("gap_candidates", [])
        if not gap_cands:
            continue

        gene = gene_name.removesuffix(".gz")
        gene_aa_file = gene_name
        if gene_aa_file not in all_genes:
            gene_aa_file_gz = gene_name + ".gz" if not gene_name.endswith(".gz") else gene_name
            if gene_aa_file_gz in all_genes:
                gene_aa_file = gene_aa_file_gz
            else:
                continue

        src_aa = path.join(input_aa_path, gene_aa_file)
        try:
            gene_records = list(parse_fasta(src_aa))
        except (ValueError, OSError):
            continue

        template_header = None
        for h, _s in gene_records:
            if not h.endswith("."):
                template_header = h
                break
        if template_header is None:
            continue

        gene_base = gene.split(".")[0]

        # Precompute header prefix/suffix once per gene
        header_fields = template_header.split("|")
        _has_fields = len(header_fields) > 5
        if _has_fields:
            _hdr_prefix = "|".join(header_fields[:3]) + "|"
            _hdr_suffix = "|" + "|".join(header_fields[6:]) if len(header_fields) > 6 else ""

        gene_csv_key = gene_aa_file.removesuffix(".gz")
        gene_key = gene_csv_key
        for ci, cand in enumerate(gap_cands):
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            gap_tag = f"_TMPGAP_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            if _has_fields:
                gap_header = f"{_hdr_prefix}{gap_tag}|{cand['frame']}|1{_hdr_suffix}"
            else:
                gap_header = template_header

            gene_to_gap[gene_aa_file].append(
                (cand, gap_header, gap_tag, gene_key)
            )
            gap_total_hits += 1

            if _debug_level:
                row_type = "imx" if cand.get("imx_slot_node") else "gap"
                search_window_rows.append({
                    "type": row_type,
                    "gene": gene_key,
                    "scaffold": cand["scaffold"],
                    "strand": cand["strand"],
                    "frame": cand["frame"],
                    "window_start": cand.get("gap_start"),
                    "window_end": cand.get("gap_end"),
                    "hit_start": cand["hit_start"],
                    "hit_end": cand["hit_end"],
                    "cluster_key": cand.get("cluster_key", ""),
                    "tag": gap_tag,
                    "node_a": cand.get("node_a_name", ""),
                    "node_b": cand.get("node_b_name", ""),
                })

    print(f"  Gap candidate insertion: {perf_counter() - t_gap_insert:.2f}s ({gap_total_hits} candidates across {len(gene_to_gap)} genes)")

    t_flank_start = perf_counter()
    tmpdir = mkdtemp(prefix="sapphyre_ef_", dir=get_temp_dir())
    flank_log: List[str] = rust_output.get("flank_log", [])
    flank_candidates_raw = rust_output.get("flank_candidates", [])
    gene_to_flank: Dict[str, List[Recovery]] = defaultdict(list)
    flank_total_hits = 0
    # Tags are the sole header discriminator, so two candidates sharing a tag
    # collide downstream (cull keys removed_columns by header; the union of
    # their trim masks desyncs the survivor's AA from its NT). seen_coords
    # below only dedups within one fc; dedup by tag across the whole gene.
    flank_seen_tags: Dict[str, set] = defaultdict(set)

    for fc in flank_candidates_raw:
        gene = fc["gene"]
        candidates = fc["candidates"]
        if not candidates:
            continue

        gene_aa_file = gene
        if gene_aa_file not in all_genes:
            gene_aa_file_gz = gene + ".gz"
            if gene_aa_file_gz in all_genes:
                gene_aa_file = gene_aa_file_gz
            else:
                continue

        src_aa = path.join(input_aa_path, gene_aa_file)
        try:
            gene_records = list(parse_fasta_str(src_aa))
        except (ValueError, OSError):
            continue

        template_header = None
        for h, _s in gene_records:
            if not h.endswith("."):
                template_header = h
                break
        if template_header is None:
            continue

        gene_base = gene.split(".")[0]

        seen_coords = set()
        deduped = []
        for cand in candidates:
            key = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])
            if key not in seen_coords:
                seen_coords.add(key)
                deduped.append(cand)
        candidates = deduped

        for ci, cand in enumerate(candidates):
            scaf_short = cand["scaffold"].rsplit(".", 1)[-1] if "." in cand["scaffold"] else cand["scaffold"]
            flank_tag = f"_TMPFLANK_{gene_base}_{scaf_short}_{cand['hit_start']}_{cand['hit_end']}_{cand['strand']}_{cand['frame']}"

            if flank_tag in flank_seen_tags[gene_aa_file]:
                continue
            flank_seen_tags[gene_aa_file].add(flank_tag)

            header_fields = template_header.split("|")
            if len(header_fields) > 5:
                header_fields[3] = flank_tag
                header_fields[4] = str(cand["frame"])
                header_fields[5] = "1"
            flank_header = "|".join(header_fields)

            gff_nodes[flank_tag] = (cand["scaffold"], cand["hit_start"], cand["hit_end"], cand["strand"])

            gene_to_flank[gene_aa_file].append(
                (cand, flank_header, flank_tag, gene)
            )
            flank_total_hits += 1

            if _debug_level:
                search_window_rows.append({
                    "type": "flank",
                    "gene": gene_aa_file.removesuffix(".gz"),
                    "scaffold": cand["scaffold"],
                    "strand": cand["strand"],
                    "frame": cand["frame"],
                    "window_start": cand.get("gap_start"),
                    "window_end": cand.get("gap_end"),
                    "hit_start": cand["hit_start"],
                    "hit_end": cand["hit_end"],
                    "cluster_key": cand.get("cluster_key", ""),
                    "tag": flank_tag,
                    "node_a": cand.get("node_name", ""),
                    "node_b": "",
                })

    t_flank_insert = perf_counter()
    print(f"  Flank candidate insertion: {t_flank_insert - t_flank_start:.2f}s ({flank_total_hits} candidates across {len(gene_to_flank)} genes)")

    # Post-processing: hmm_align, column_cull, codon_map_nt
    kicked_headers: set = set()
    all_kicked_nodes: set = set()
    compress = args.compress
    input_nt_path = str(input_folder / "nt")
    table = args.table

    _log_dir = path.join(str(orthoset_root), "logs") if _debug_level else None

    taxa = path.basename(str(folder).rstrip("/\\"))

    use_pool = args.processes > 1
    jobs = []
    if use_pool:
        _cand_tmpdir = path.join(tmpdir, "ef_candidates")
        makedirs(_cand_tmpdir, exist_ok=True)
    for aa_file in all_genes:
        flank = gene_to_flank.get(aa_file)
        gap = gene_to_gap.get(aa_file)

        if use_pool:
            flank_path = None
            if flank:
                flank_path = path.join(_cand_tmpdir, aa_file + ".flank.json")
                with open(flank_path, "wb") as f:
                    f.write(mjson.encode(flank))

            gap_path = None
            if gap:
                gap_path = path.join(_cand_tmpdir, aa_file + ".gap.json")
                with open(gap_path, "wb") as f:
                    f.write(mjson.encode(gap))

            jobs.append(GeneJob(
                aa_file=aa_file,
                input_aa_path=input_aa_path,
                input_nt_path=input_nt_path,
                out_aa_path=out_aa_path,
                out_nt_path=out_nt_path,
                flank_raw_path=flank_path,
                gap_raw_path=gap_path,
                compress=compress,
                table=table,
                verbose=args.verbose,
                debug_level=_debug_level,
                log_dir=_log_dir,
                taxa=taxa,
                skip_exon_split=getattr(args, "skip_exon_split", False),
                disable_column_cull=args.disable_column_cull,
                disable_score_filter=getattr(args, "disable_score_filter", False),
            ))
        else:
            jobs.append(GeneJob(
                aa_file=aa_file,
                input_aa_path=input_aa_path,
                input_nt_path=input_nt_path,
                out_aa_path=out_aa_path,
                out_nt_path=out_nt_path,
                flank_raw_path=None,
                gap_raw_path=None,
                compress=compress,
                table=table,
                verbose=args.verbose,
                debug_level=_debug_level,
                log_dir=_log_dir,
                taxa=taxa,
                skip_exon_split=getattr(args, "skip_exon_split", False),
                disable_column_cull=args.disable_column_cull,
                disable_score_filter=getattr(args, "disable_score_filter", False),
                flank_raw_mem=flank,
                gap_raw_mem=gap,
            ))

    t_post_start = perf_counter()
    if args.processes <= 1:
        init_pool_worker(gff_nodes, tmpdir, clusters_by_gene)
        results = [post_process_gene(job) for job in jobs]
    else:
        chunksize = max(1, len(jobs) // (args.processes * 4))
        with Pool(
            args.processes,
            initializer=init_pool_worker,
            initargs=(gff_nodes, tmpdir, clusters_by_gene),
        ) as pool:
            results = pool.map(post_process_gene, jobs, chunksize=chunksize)
    t_post_end = perf_counter()
    stage_intervals: Dict[str, List[Tuple[float, float]]] = defaultdict(list)

    flank_survived = gap_survived = 0
    flank_recovered_log: List[str] = []
    gap_recovered_log: List[str] = []
    all_rejections: List[str] = []
    all_renames: Dict[str, Dict[str, str]] = defaultdict(dict)
    all_split_calc_log: List[str] = []
    all_split_trim: Dict[str, Tuple[int, int]] = {}
    # Native column-cull trims to propagate to the exonfinder GFF, re-keyed
    # (gene, node, frame) so they match the GFF rows (via apply_gff_culls).
    all_gff_culls: Dict[Tuple[str, str, str], Tuple[int, int]] = {}
    all_gff_intron_culls: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = {}
    gene_states: Dict[str, GeneState] = {}
    split_kicked_final_tags: Set[str] = set()
    # Supersession payload accumulated from workers (decided pre-split).
    supersession_map: Dict[str, Dict[str, str]] = defaultdict(dict)
    superseded_audit_lines: List[str] = []

    def _gene_state(gene_key: str) -> GeneState:
        gs = gene_states.get(gene_key)
        if gs is None:
            gs = GeneState(gene_key=gene_key)
            gene_states[gene_key] = gs
        return gs

    for gr in results:
        gene_kicked = gr.kicked_headers
        gene_nodes = gr.kicked_nodes
        surviving_flanks = gr.surviving_flanks
        surviving_gaps = gr.surviving_gaps
        gene_rejections = gr.rejection_log
        gene_timings = gr.timings
        gene_split_trim = gr.split_trim
        gene_split_calc_log = gr.split_calc_log
        gene_split_kicked_tags = gr.split_kicked_tags
        gene_gff_lines = gr.gff_lines
        gene_recovered_log = gr.recovered_log
        gene_node_occupancy = gr.node_occupancy
        gene_key = gr.gene_key
        gene_supersession_pairs = gr.supersession_pairs
        gene_supersession_audit = gr.supersession_audit

        # kicked_nodes already includes superseded natives (merged in-worker).
        kicked_headers.update(gene_kicked)
        all_kicked_nodes.update(gene_nodes)
        all_rejections.extend(gene_rejections)
        if gene_supersession_pairs:
            supersession_map[gene_key].update(gene_supersession_pairs)
        if gene_supersession_audit:
            superseded_audit_lines.extend(gene_supersession_audit)
        for stage, start, end in gene_timings:
            stage_intervals[stage].append((start, end))

        gs = _gene_state(gene_key)
        for _r in (*surviving_flanks, *surviving_gaps):
            gs.recoveries.append(_r)
        if gene_nodes:
            gs.kicked_nodes.update(gene_nodes)
        if gene_node_occupancy:
            gs.node_occupancy = gene_node_occupancy

        flank_survived += len(surviving_flanks)
        gap_survived += len(surviving_gaps)

        # Collect worker-produced GFF lines and logs
        all_gff_lines.extend(gene_gff_lines)
        flank_recovered_log.extend([l for l in gene_recovered_log if "FLANK_" in l])
        gap_recovered_log.extend([l for l in gene_recovered_log if "GAP_" in l])

        # Register gff_nodes from worker results
        for _r in (*surviving_flanks, *surviving_gaps):
            if _r.final_tag:
                gff_nodes[_r.final_tag] = (
                    _r.locus.scaffold, _r.locus.bp_start, _r.locus.bp_end, _r.locus.strand,
                )

        # Build rename map from worker-assigned tags
        gene_rename_map: Dict[str, str] = {}
        for _r in (*surviving_flanks, *surviving_gaps):
            if _r.final_tag and _r.tag != _r.final_tag:
                gene_rename_map[_r.tag] = _r.final_tag
        if gene_rename_map:
            all_renames[gene_key] = gene_rename_map

        # Accumulate split data
        if gene_split_calc_log:
            all_split_calc_log.extend(gene_split_calc_log)
        for node_name, (l, r) in gene_split_trim.items():
            prev_l, prev_r = all_split_trim.get(node_name, (0, 0))
            all_split_trim[node_name] = (prev_l + l, prev_r + r)
        split_kicked_final_tags.update(gene_split_kicked_tags)

        # Native column-cull edge-trims / intron-splits, re-keyed
        # (gene, node, frame) from the record header so they line up with the
        # exonfinder GFF rows. Recovery stubs carry _TMP* node names that never
        # match a native GFF Name, so they're harmlessly ignored downstream.
        for _hdr, _culls in gr.gff_cull.items():
            _hp = _hdr.split("|")
            if len(_hp) >= 5:
                all_gff_culls[(_hp[0], _hp[3], _hp[4])] = _culls
        for _hdr, _spans in gr.gff_intron.items():
            _hp = _hdr.split("|")
            if len(_hp) >= 5:
                all_gff_intron_culls[(_hp[0], _hp[3], _hp[4])] = _spans

    if split_kicked_final_tags:
        for _gs in gene_states.values():
            _gs.recoveries = [
                r for r in _gs.recoveries
                if (r.current_tag) not in split_kicked_final_tags
            ]
            _gs.finalize_modules()

    if kicked_headers:
        kicked_gff_nodes = {_tag_from_header(h) for h in kicked_headers}
        kicked_gff_nodes.discard("")
        all_gff_lines = [
            line for line in all_gff_lines
            if not (
                len(line.split("\t")) >= 9
                and _gff_name(line.split("\t")) in kicked_gff_nodes
            )
        ]

    if all_split_trim:
        all_gff_lines = rewrite_recovery_gff_spans(all_gff_lines, gene_states)

    # Stage totals are CPU time -- sum of per-worker time spent in each
    # stage.  These sum to the total CPU work done in the post-processing
    # block.  Wall time at the top is what the orchestrator actually waited.
    def _stage_total(intervals: List[Tuple[float, float]]) -> float:
        return sum(e - s for s, e in intervals)

    wall = t_post_end - t_post_start
    stage_order = ("hmm_align", "column_cull", "flank", "gap", "codon_map_nt", "finalize")
    stage_totals = {st: _stage_total(stage_intervals.get(st, [])) for st in stage_order}
    total_cpu = sum(stage_totals.values())
    print(
        f"  Post-processing: {wall:.2f}s ({len(jobs)} genes, "
        f"{total_cpu:.2f}s CPU across stages)"
    )
    for _stage in stage_order:
        t = stage_totals[_stage]
        if t > 0:
            pct = (t / total_cpu * 100.0) if total_cpu > 0 else 0.0
            print(f"    {_stage:13s} {t:7.2f}s  ({pct:5.1f}%)")

    # Write logs
    log_dir = path.join(str(orthoset_root), "logs")
    makedirs(log_dir, exist_ok=True)

    # Bulk Rust DP traces gated behind verbose debug.
    if _debug_level >= 2:
        with open(path.join(log_dir, "internal_search.log"), "w") as f:
            f.write("\n".join(all_log))
        if flank_log:
            with open(path.join(log_dir, "flanking_search.log"), "w") as f:
                f.write("\n".join(flank_log))

    with open(path.join(log_dir, "exonfinder_recovered.log"), "w") as f:
        f.write(f"# ExonFinder recovery summary\n")
        f.write(f"# Internal exons: {gap_survived}/{gap_total_hits} candidates survived\n")
        f.write(f"# Flanking exons: {flank_survived}/{flank_total_hits} candidates survived\n\n")
        if gap_recovered_log:
            f.write("=== INTERNAL EXONS ===\n\n")
            f.write("\n\n".join(gap_recovered_log))
            f.write("\n\n")
        if flank_recovered_log:
            f.write("=== FLANKING EXONS ===\n\n")
            f.write("\n\n".join(flank_recovered_log))
            f.write("\n")

    if all_renames and all_rejections:
        flat_rename: Dict[str, str] = {}
        for rmap in all_renames.values():
            flat_rename.update(rmap)
        if flat_rename:
            ordered_tmps = sorted(flat_rename, key=len, reverse=True)
            tmp_pattern = re.compile("|".join(re.escape(k) for k in ordered_tmps))
            all_rejections = [
                tmp_pattern.sub(
                    lambda m: f"{flat_rename[m.group(0)]} (tmp={m.group(0)})",
                    line,
                )
                for line in all_rejections
            ]

    actual_rejections = [
        r for r in all_rejections
        if not r.startswith(("MODULE_DETECTED", "GROUP_SUMMARY", "DEBUG"))
    ]

    if actual_rejections:
        with open(path.join(log_dir, "exonfinder_rejections.log"), "w") as f:
            f.write(f"# ExonFinder rejections: {len(actual_rejections)} candidates rejected\n\n")
            f.write("\n".join(actual_rejections))
            f.write("\n")

    # Exon-split calc is deep-debug detail.
    if _debug_level >= 2 and all_split_calc_log:
        with open(path.join(log_dir, "exon_split_calc.log"), "w") as f:
            f.write("\n".join(all_split_calc_log))
            f.write("\n")

    if _debug_level:
        _write_search_window_csv(log_dir, search_window_rows, results)

    for _gs in gene_states.values():
        _gs.finalize_modules()

    standalone_flanks, paralog_audit_lines = _route_paralog_flanks(
        gene_states, clusters_by_gene, out_aa_path,
    )

    t_csv_start = perf_counter()
    iso_gap_log = propagate_iso_gaps(cluster_csv_path, gene_states)

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    module_emitted_clusters = write_clusters_csv(
        cluster_csv_path, csv_out, gene_states, supersession_map, out_aa_path,
        all_split_trim,
        standalone_flanks=standalone_flanks,
    )
    t_csv_end = perf_counter()
    print(f"  CSV update: {t_csv_end - t_csv_start:.2f}s")


    if _debug_level:
        write_module_audit_log(
            log_dir, gene_states, all_rejections, iso_gap_log,
            superseded_audit_lines, module_emitted_clusters,
            paralog_flank_audit_lines=paralog_audit_lines,
        )

    t_gff_start = perf_counter()
    out_gff_path = None
    if resolve_gff_path and path.exists(resolve_gff_path):
        orthoset = args.orthoset
        if orthoset:
            out_gff_name = f"{orthoset}_exonfinder_coords.gff"
        else:
            out_gff_name = path.basename(resolve_gff_path).replace("_resolve_", "_exonfinder_")
        out_gff_path = path.join(output_folder, out_gff_name)
        write_exonfinder_gff(
            resolve_gff_path, out_gff_path, all_gff_lines,
            all_split_trim, all_kicked_nodes,
        )
        # Propagate native column-cull edge-trims / intron-splits onto the
        # freshly-written exonfinder GFF (the maps cull_columns produced but the
        # worker used to discard). Mirrors aligner.py's apply_gff_culls step;
        # keyed by (gene, node, frame) so recovery rows are left untouched.
        if all_gff_culls or all_gff_intron_culls:
            apply_gff_culls(
                out_gff_path, out_gff_path, all_gff_culls, all_gff_intron_culls,
            )
    t_gff_end = perf_counter()
    print(f"  GFF update: {t_gff_end - t_gff_start:.2f}s")

    # Pseudogene tagging + multi-exon labelling were moved to consensus_merge
    # (do_folder): it runs the same two modules on the cluster CSV it consumes,
    # after cluster_consensus. cluster_consensus no longer needs the truncated
    # tag (finalize drops truncated copies downstream), so nothing between here
    # and merge depends on these annotations.

    if path.exists(tmpdir):
        rmtree(tmpdir, ignore_errors=True)

    log_step(f"ExonFinder: {total_gaps} gaps examined, "
        f"{gap_survived}/{gap_total_hits} internal candidates recovered, "
        f"{flank_survived}/{flank_total_hits} flanking candidates recovered, "
        f"{genome_count} scaffolds cached.", lap=True)

    return True


def _write_search_window_csv(
    log_dir: str,
    search_window_rows: List[Dict[str, Any]],
    results,
) -> None:
    """Per-window survivor/rejection tallies for exonfinder_search.csv."""
    survivor_tags: Set[str] = set()
    for r in results:
        for rec in r.surviving_flanks:
            survivor_tags.add(rec.tag)
        for rec in r.surviving_gaps:
            survivor_tags.add(rec.tag)
    # Aggregate per window, pooling across reading frames. Gap/IMX windows
    # key on (type, gene, scaffold, strand, node_a, node_b, window_start,
    # window_end); flank windows key on (type, gene, scaffold, strand,
    # node_a, hit_start, hit_end).
    _csv_fields = [
        "type", "gene", "scaffold", "strand",
        "gap_size_bp", "window_start", "window_end",
        "node_a", "node_b",
        "n_orfs", "n_kept", "n_rejected",
    ]
    windows: Dict[Tuple, Dict[str, Any]] = {}
    for w in search_window_rows:
        ws = w.get("window_start")
        we = w.get("window_end")
        if w["type"] == "flank":
            key = ("flank", w["gene"], w["scaffold"], w["strand"],
                   w.get("node_a", ""), w["hit_start"], w["hit_end"])
        else:
            key = (w["type"], w["gene"], w["scaffold"], w["strand"],
                   w.get("node_a", ""), w.get("node_b", ""), ws, we)
        agg = windows.get(key)
        if agg is None:
            gap_bp = abs(we - ws) if (ws is not None and we is not None) else ""
            agg = {
                "type": w["type"],
                "gene": w["gene"],
                "scaffold": w["scaffold"],
                "strand": w["strand"],
                "gap_size_bp": gap_bp,
                "window_start": "" if w["type"] == "flank" else ws,
                "window_end": "" if w["type"] == "flank" else we,
                "node_a": w.get("node_a", ""),
                "node_b": w.get("node_b", ""),
                "n_orfs": 0,
                "n_kept": 0,
                "n_rejected": 0,
            }
            windows[key] = agg
        agg["n_orfs"] += 1
        if w["tag"] in survivor_tags:
            agg["n_kept"] += 1
        else:
            agg["n_rejected"] += 1

    with open(path.join(log_dir, "exonfinder_search.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=_csv_fields)
        writer.writeheader()
        for agg in windows.values():
            writer.writerow(agg)


def main(args, sub_dir: str) -> bool:
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    if isinstance(args.INPUT, str):
        return do_folder(args.INPUT, args, sub_dir)
    return False


__all__ = [
    "do_folder",
    "main",
    "propagate_iso_gaps",
    "write_clusters_csv",
    "write_exonfinder_gff",
    "rewrite_recovery_gff_spans",
    "write_module_audit_log",
]
