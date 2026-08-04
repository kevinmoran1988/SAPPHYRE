"""Pseudogene detection module for SAPPHYRE.

Analyzes exonfinder clusters for pseudogene indicators by combining
per-node protein MSA column coverage with genomic coordinates.

Detection features:
  1. Premature stop codons in per-node AA sequences
  2. Internal deletions (ref-occupied MSA columns between consecutive
     exons that the cluster doesn't cover, with insufficient genomic space)
     -- DISABLED (detector-artifact false positives)
  3. Intron violations (consecutive exons too close genomically for a
     real intron) -- DISABLED (unreliable on its own; no longer scored)
  4. Truncation (contiguous run of ref columns the group's best copy has
     and a member lacks)
"""
from __future__ import annotations

import csv
from isal import igzip as isal_gzip
import os
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from ..utils.core import logv

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Minimum genomic gap (bp) between two exons for a real intron to exist.
# Used by both the deletion and intron-violation detectors.
MIN_INTRON_BP = 30

# Minimum fraction of spanning refs that must occupy a column for it to
# count as a "ref column".
REF_COL_THRESHOLD = 0.33

# Composite score weights.
_W_STOPS = 3.0
_W_DELETIONS = 2.0
_W_INTRON = 3.0
_W_TOTAL = _W_STOPS + _W_DELETIONS + _W_INTRON

# Rebase only, not detection. How far below the best copy a base may sit.
_REBASE_MIN_COV_DEFICIT = 0.05

# A run, not a count: scattered misses are divergence, not truncation.
_TRUNC_MIN_RUN = 10

_TRUNC_RUN_MAX_GAP = 3

# Only internal-cassette isoforms are checked. Terminal types (N-/C-terminal)
# legitimately vary in length, and BASE is the cluster itself, not a copy of
# anything. "IMX" is the only internal-cassette label the pipeline emits.
_TRUNC_CHECK_TYPES = frozenset({"IMX"})


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

class NodeInfo(NamedTuple):
    name: str
    scaffold: str
    start: int
    end: int
    strand: str
    covered_cols: frozenset
    aa_seq: str


class ClusterInfo(NamedTuple):
    gene: str
    family: str
    cluster_idx: str
    pseudo_label: str
    csv_coverage: float
    total_nodes: int
    isoform_type: str
    node_names: List[str]
    # Pass-2 fold group: blank for a cluster's own (native) rows, else a
    # per-cluster copy index. Isolates truncation to within one copy.
    pass2_group: str = ""


class PseudoResult(NamedTuple):
    cluster_id: str
    family: str
    cluster_idx: str
    current_label: str
    isoform_type: str
    scaffold: str
    gff_start: int
    gff_end: int
    stops: int
    deletions: int
    intron_violations: int
    csv_coverage: float
    missing_internal_cols: int
    covered_cols: frozenset
    ref_columns: frozenset
    total_exons: int
    pseudo_score: float
    nodes_in_cluster: str
    pass2_group: str = ""


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def _open_maybe_gz(filepath):
    if filepath.endswith(".gz"):
        return isal_gzip.open(filepath, "rt")
    return open(filepath, "r")


def _find_msa_file(aa_dir: str, family: str) -> Optional[str]:
    for suffix in (".aa.fa", ".aa.fa.gz", ".fa", ".fa.gz"):
        candidate = os.path.join(aa_dir, family + suffix)
        if os.path.isfile(candidate):
            return candidate
    return None


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def parse_gff_nodes(gff_path: str) -> Dict[str, Tuple[str, int, int, str, str]]:
    """Parse pre-merge GFF. Returns {node_name: (scaffold, start, end, strand, family)}."""
    nodes = {}
    with _open_maybe_gz(gff_path) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            if parts[1] not in ("Sapphyre", "ExonFinder", "FlankScan") or parts[2] != "exon":
                continue

            scaffold = parts[0].replace("%20", " ")
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]

            attrs = {}
            for attr in parts[8].split(";"):
                attr = attr.strip()
                if "=" in attr:
                    key, val = attr.split("=", 1)
                    val = val.replace("%20", " ").replace("%26%26", "&&").replace("%2C", ",")
                    attrs[key] = val

            name = attrs.get("Name", "")
            if name:
                nodes[name] = (scaffold, start, end, strand, attrs.get("Parent", ""))
    return nodes


def parse_clusters(csv_path: str) -> Dict[str, ClusterInfo]:
    """Parse pre-merge cluster CSV. Returns {cluster_id: ClusterInfo}."""
    clusters = {}
    with open(csv_path) as f:
        for row in csv.DictReader(f):
            gene = row["gene"]
            family = gene.replace(".aa.fa", "")
            idx = row["cluster_index"]

            clusters[f"{family}_clus_{idx}"] = ClusterInfo(
                gene=gene,
                family=family,
                cluster_idx=idx,
                pseudo_label=(row.get("pseudogenic") or "").strip(),
                csv_coverage=float(row["cluster_coverage"]),
                total_nodes=int(row["total_nodes_in_cluster"]),
                isoform_type=(row.get("isoform_type") or "").strip(),
                node_names=[n.strip() for n in row["nodes_in_cluster"].split("; ") if n.strip()],
                pass2_group=(row.get("pass2_group") or "").strip(),
            )
    return clusters


def parse_msa_nodes(fasta_path: str) -> Tuple[Dict[str, Tuple[str, frozenset, str]], frozenset]:
    """Parse pre-merge per-node MSA.

    Returns:
        node_seqs: {node_name: (header, covered_columns_frozenset, ungapped_aa)}
        ref_columns: frozenset of MSA columns where >= REF_COL_THRESHOLD of spanning refs
                     have content
    """
    seqs = {}
    current = None
    chunks: list[str] = []
    with _open_maybe_gz(fasta_path) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if current is not None:
                    seqs[current] = "".join(chunks)
                current = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if current is not None:
        seqs[current] = "".join(chunks)

    if not seqs:
        return {}, frozenset()

    aln_len = len(next(iter(seqs.values())))
    col_occupied = [0] * aln_len
    col_spanning = [0] * aln_len
    node_seqs = {}

    for header, seq in seqs.items():
        if header.endswith("."):
            # Reference sequence: track column occupancy.
            first = last = None
            for i, c in enumerate(seq):
                if c != "-":
                    if first is None:
                        first = i
                    last = i
            if first is None:
                continue
            for i in range(first, last + 1):
                col_spanning[i] += 1
                if seq[i] != "-":
                    col_occupied[i] += 1
        else:
            parts = header.split("|")
            if len(parts) >= 4:
                node_name = parts[3].strip()
                covered = frozenset(i for i, c in enumerate(seq) if c != "-")
                node_seqs[node_name] = (header, covered, seq.replace("-", ""))

    ref_columns = frozenset(
        i for i in range(aln_len)
        if col_spanning[i] > 0 and col_occupied[i] / col_spanning[i] >= REF_COL_THRESHOLD
    )

    return node_seqs, ref_columns


# ---------------------------------------------------------------------------
# Core analysis
# ---------------------------------------------------------------------------

def _genomic_gap(na: NodeInfo, nb: NodeInfo) -> int:
    """Signed genomic gap between two consecutive nodes in transcript order."""
    if na.strand == "+":
        return nb.start - na.end - 1
    return na.start - nb.end - 1


def analyze_cluster(
    cluster_id: str,
    cluster_info: ClusterInfo,
    node_infos: List[NodeInfo],
    ref_columns: frozenset,
) -> PseudoResult:
    """Analyze a single cluster for pseudogene indicators."""
    if not node_infos:
        return _empty_result(cluster_id, cluster_info)

    scaffold = node_infos[0].scaffold

    # Sort nodes in transcript direction.
    nodes = sorted(
        node_infos,
        key=lambda n: n.start,
        reverse=(node_infos[0].strand == "-"),
    )

    # --- Premature stop codons (disabled; may be re-enabled later) ---
    total_stops = 0
    # total_stops = sum(n.aa_seq.count("*") for n in nodes if n.aa_seq)

    # --- Missing internal ref columns ---
    missing_internal = 0
    all_covered = frozenset().union(*(n.covered_cols for n in nodes))
    if ref_columns:
        if all_covered:
            internal_range = range(min(all_covered), max(all_covered) + 1)
            missing_internal = len(ref_columns.intersection(internal_range) - all_covered)

    # Deletion detection is intentionally disabled: it can't tell a real
    # missing-ref-column run from a detector artifact that splits one exon
    # into two records.
    #
    # Intron-violation detection is also disabled: a small genomic gap between
    # consecutive exons is not a reliable pseudogene signal on its own and
    # produced too many false positives, so it no longer contributes to the
    # pseudogene score. The counting loop is kept commented for easy re-enable.
    deletions = 0
    intron_violations = 0

    # for i in range(len(nodes) - 1):
    #     na, nb = nodes[i], nodes[i + 1]
    #     if na.scaffold != nb.scaffold:
    #         continue
    #     if _genomic_gap(na, nb) < MIN_INTRON_BP:
    #         intron_violations += 1

    # --- Genomic span ---
    gff_start = min(n.start for n in nodes)
    gff_end = max(n.end for n in nodes)

    # --- Composite score ---
    stop_score = min(1.0, total_stops * 0.4)
    del_score = min(1.0, deletions * 0.4)
    intron_score = min(1.0, intron_violations * 0.5)

    pseudo_score = min(
        1.0,
        (_W_STOPS * stop_score + _W_DELETIONS * del_score + _W_INTRON * intron_score) / _W_TOTAL,
    )

    return PseudoResult(
        cluster_id=cluster_id,
        family=cluster_info.family,
        cluster_idx=cluster_info.cluster_idx,
        current_label=cluster_info.pseudo_label,
        isoform_type=cluster_info.isoform_type,
        scaffold=scaffold,
        gff_start=gff_start,
        gff_end=gff_end,
        stops=total_stops,
        deletions=deletions,
        intron_violations=intron_violations,
        csv_coverage=round(cluster_info.csv_coverage, 4),
        missing_internal_cols=missing_internal,
        covered_cols=all_covered,
        ref_columns=ref_columns,
        total_exons=len(nodes),
        pseudo_score=round(pseudo_score, 4),
        nodes_in_cluster="; ".join(cluster_info.node_names),
        pass2_group=cluster_info.pass2_group,
    )


def _empty_result(cluster_id, cluster_info):
    return PseudoResult(
        cluster_id=cluster_id,
        family=cluster_info.family,
        cluster_idx=cluster_info.cluster_idx,
        current_label=cluster_info.pseudo_label,
        isoform_type=cluster_info.isoform_type,
        scaffold="",
        gff_start=0,
        gff_end=0,
        stops=0, deletions=0, intron_violations=0,
        csv_coverage=round(cluster_info.csv_coverage, 4),
        missing_internal_cols=0,
        covered_cols=frozenset(),
        ref_columns=frozenset(),
        total_exons=0,
        pseudo_score=0.0,
        nodes_in_cluster="; ".join(cluster_info.node_names),
        pass2_group=cluster_info.pass2_group,
    )


def _suffix_rank(cluster_idx: str) -> int:
    """0 for the base row, else its numeric isoform suffix."""
    parts = str(cluster_idx).split("_", 1)
    if len(parts) == 1:
        return 0
    try:
        return int(parts[1])
    except ValueError:
        return 1 << 30


def rebase_families(
    results: List[PseudoResult],
) -> Tuple[List[PseudoResult], Dict[Tuple[str, str], str]]:
    """Give the bare cluster index to the best-covering copy in each family.

    The base is the representative later stages trust and cluster_consensus
    never kicks it, but nothing guaranteed it was the best copy. Only families
    whose base is worse by _REBASE_MIN_COV_DEFICIT are touched, so labels stay
    stable where the base is already fine.

    Returns (results, remap) with remap mapping (family, old_idx) -> new_idx.
    """
    groups: Dict[Tuple[str, str], List[PseudoResult]] = {}
    for r in results:
        groups.setdefault((r.family, str(r.cluster_idx).split("_")[0]), []).append(r)

    remap: Dict[Tuple[str, str], str] = {}
    for (_family, base_idx), grp in groups.items():
        # total_exons == 0 means no MSA data, so its 0 hole is not a real score.
        if len(grp) < 2 or any(r.total_exons == 0 for r in grp):
            continue
        base = next((r for r in grp if str(r.cluster_idx) == base_idx), None)
        if base is None:
            continue
        best = max(r.csv_coverage for r in grp)
        if best <= 0 or 1.0 - base.csv_coverage / best < _REBASE_MIN_COV_DEFICIT:
            continue
        order = sorted(
            grp, key=lambda r: (-r.csv_coverage, _suffix_rank(r.cluster_idx))
        )
        for rank, r in enumerate(order):
            new_idx = base_idx if rank == 0 else f"{base_idx}_{rank}"
            if new_idx != str(r.cluster_idx):
                remap[(r.family, str(r.cluster_idx))] = new_idx

    if not remap:
        return results, remap

    rebased = []
    for r in results:
        new_idx = remap.get((r.family, str(r.cluster_idx)))
        if new_idx is None:
            rebased.append(r)
        else:
            rebased.append(r._replace(
                cluster_idx=new_idx, cluster_id=f"{r.family}_clus_{new_idx}",
            ))
    return rebased, remap


def _longest_deficit_run(base: PseudoResult, alt: PseudoResult,
                         max_gap: int = _TRUNC_RUN_MAX_GAP) -> int:
    deficit = (base.ref_columns & base.covered_cols) - alt.covered_cols
    if not deficit:
        return 0
    rank = {c: i for i, c in enumerate(sorted(base.ref_columns))}
    cols = sorted(deficit)
    best = run = 1
    for a, b in zip(cols, cols[1:]):
        if rank[b] == rank[a] + 1 and b - a <= max_gap:
            run += 1
        else:
            run = 1
        if run > best:
            best = run
    return best


def detect_truncated_copies(results: List[PseudoResult]) -> Set[str]:
    """Return cluster_ids truncated relative to their isoform group.

    Within a group (shared cluster_idx base AND pass2 copy group), an
    internal-cassette isoform is truncated when it lacks a contiguous block of
    >= _TRUNC_MIN_RUN ref columns the best-covering member has. The yardstick
    may be any member; only _TRUNC_CHECK_TYPES rows are candidates. Never
    compared across the gene family or across copy groups (a Pass-2 fold from a
    different copy is not a truncation reference), and no alt-count gate: a lone
    alternative can be truncated.
    """
    groups: Dict[Tuple[str, str, str], List[PseudoResult]] = {}
    for r in results:
        base_idx = str(r.cluster_idx).split("_")[0]
        groups.setdefault((r.family, base_idx, r.pass2_group), []).append(r)

    truncated: Set[str] = set()
    for grp in groups.values():
        yardstick = max(grp, key=lambda r: (r.csv_coverage, len(r.covered_cols)))
        for r in grp:
            if r is yardstick or r.isoform_type not in _TRUNC_CHECK_TYPES:
                continue
            if _longest_deficit_run(yardstick, r) >= _TRUNC_MIN_RUN:
                truncated.add(r.cluster_id)
    return truncated


def _disablement_flags(r: PseudoResult) -> str:
    flags = []
    if r.stops > 0:
        flags.append(f"stops:{r.stops}")
    if r.deletions > 0:
        flags.append(f"deletions:{r.deletions}")
    if r.intron_violations > 0:
        flags.append(f"intron_violations:{r.intron_violations}")
    if r.current_label == "Fragment":
        flags.append("fragment")
    return ";".join(flags)


# ---------------------------------------------------------------------------
# Pipeline entry point
# ---------------------------------------------------------------------------

def run(
    gff_path: str,
    csv_path: str,
    aa_dir: str,
    output_path: str,
    verbose: int = 1,
) -> bool:
    """Run pseudogene detection and tag the cluster CSV in-place.

    Args:
        gff_path: Path to exonfinder_coords.gff.
        csv_path: Path to exonfinder_clusters.csv (will be updated in-place).
        aa_dir: Directory containing per-node protein MSA files.
        output_path: Path for the pseudogene results CSV.
        verbose: Verbosity level.

    Returns:
        True on success.
    """
    if not os.path.isfile(gff_path) or not os.path.isfile(csv_path):
        logv("Pseudogene detect: missing GFF or CSV, skipping.")
        return True

    gff_nodes = parse_gff_nodes(gff_path)
    logv(f"  {len(gff_nodes)} exon nodes from GFF.")

    clusters = parse_clusters(csv_path)
    logv(f"  {len(clusters)} clusters from CSV.")

    # Load MSA data per family.
    csv_families = {cinfo.family for cinfo in clusters.values()}
    all_node_seqs: Dict[str, Dict[str, Tuple[str, frozenset, str]]] = {}
    all_ref_columns: Dict[str, frozenset] = {}

    for family in sorted(csv_families):
        msa_path = _find_msa_file(aa_dir, family)
        if msa_path is not None:
            node_seqs, ref_cols = parse_msa_nodes(msa_path)
            all_node_seqs[family] = node_seqs
            all_ref_columns[family] = ref_cols

    # Analyze each cluster.
    results: List[PseudoResult] = []

    for cid, cinfo in sorted(clusters.items()):
        family_node_seqs = all_node_seqs.get(cinfo.family, {})
        node_infos = []

        for node_name in cinfo.node_names:
            if node_name not in gff_nodes:
                continue
            scaffold, start, end, strand, _family = gff_nodes[node_name]
            msa_entry = family_node_seqs.get(node_name)

            node_infos.append(NodeInfo(
                name=node_name,
                scaffold=scaffold,
                start=start,
                end=end,
                strand=strand,
                covered_cols=msa_entry[1] if msa_entry else frozenset(),
                aa_seq=msa_entry[2] if msa_entry else "",
            ))

        if not node_infos:
            continue

        results.append(analyze_cluster(
            cid, cinfo, node_infos, all_ref_columns.get(cinfo.family, frozenset()),
        ))

    # Make the best copy the base first, so truncation is measured against it.
    results, rebased_idx = rebase_families(results)

    # Detect truncated tandem copies -- used only for the isoform_type tag below.
    truncated_cids = detect_truncated_copies(results)

    # Pseudogenic scoring/tagging is disabled: the `pseudogenic` column and the
    # pseudogene_results.csv (which feeds consensus_merge's disablement_flags)
    # are intentionally left empty. Kept commented for easy re-enable.
    # pseudo_cids = {r.cluster_id for r in results if r.pseudo_score > 0} | truncated_cids
    #
    # # Write results CSV.
    # results.sort(key=lambda r: r.pseudo_score, reverse=True)
    #
    # fields = [
    #     "cluster_id", "family", "cluster_idx",
    #     "pseudo_score", "pseudogenic", "stops", "deletions",
    #     "intron_violations",
    #     "csv_coverage", "missing_internal_cols",
    #     "total_exons", "scaffold", "gff_start", "gff_end",
    #     "nodes_in_cluster", "disablement_flags",
    # ]
    #
    # with open(output_path, "w", newline="") as f:
    #     writer = csv.writer(f)
    #     writer.writerow(fields)
    #     for r in results:
    #         writer.writerow([
    #             r.cluster_id, r.family, r.cluster_idx,
    #             r.pseudo_score, r.cluster_id in pseudo_cids,
    #             r.stops, r.deletions, r.intron_violations,
    #             r.csv_coverage, r.missing_internal_cols,
    #             r.total_exons, r.scaffold, r.gff_start, r.gff_end,
    #             r.nodes_in_cluster, _disablement_flags(r),
    #         ])

    # Update the cluster CSV in-place.
    tagged_count = 0
    rows_out = []
    with open(csv_path, newline="") as fin:
        reader = csv.DictReader(fin)
        fieldnames = list(reader.fieldnames)
        if "pseudogenic" not in fieldnames:
            fieldnames.append("pseudogenic")
        if "isoform_type" not in fieldnames:
            fieldnames.append("isoform_type")
        for row in reader:
            family = row["gene"].replace(".aa.fa", "")
            new_idx = rebased_idx.get((family, row["cluster_index"]))
            if new_idx is not None:
                row["cluster_index"] = new_idx
            cid = f"{family}_clus_{row['cluster_index']}"
            # Pseudogenic tagging disabled (kept for re-enable):
            # if cid in pseudo_cids:
            #     row["pseudogenic"] = "Pseudogenic"
            #     tagged_count += 1
            # Truncated copies tag the pseudogenic column; isoform_type is left
            # alone so the MXE/N-terminal call survives and re-runs agree.
            if cid in truncated_cids:
                row["pseudogenic"] = "truncated"
                tagged_count += 1
            rows_out.append(row)

    with open(csv_path, "w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_out)

    # Pseudogenic scoring (stops/deletions/introns) and the results CSV are
    # disabled; only the truncated tag is applied.
    logv(f"Pseudogene detect: {len(results)} clusters analyzed, "
        f"rebased={len(rebased_idx)} cluster indices, "
        f"truncated={tagged_count} tagged pseudogenic=truncated "
        f"(pseudogenic scoring disabled).")

    return True
