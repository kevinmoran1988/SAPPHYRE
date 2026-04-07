"""Pseudogene detection module for SAPPHYRE.

Analyzes exonfinder clusters for pseudogene indicators by combining
per-node protein MSA column coverage with genomic coordinates.

Detection features:
  1. Premature stop codons in per-node AA sequences
  2. Internal deletions (ref-occupied MSA columns between nodes that
     the cluster doesn't cover, with insufficient genomic space)
  3. Truncation (csv_coverage: fraction of ref-occupied columns covered)
"""
from __future__ import annotations

import csv
import gzip
import os
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from ..utils.core import printv

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

MIN_INTRON_NT = 30

# Minimum genomic gap (bp) between two exons on the same scaffold for a
# real intron to exist.  Mirrors _MIN_INTRON_BP in directional_cluster.py.
MIN_INTRON_GAP_BP = 15

REF_COL_THRESHOLD = 0.33


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

class NodeInfo(NamedTuple):
    name: str
    scaffold: str
    start: int
    end: int
    strand: str
    family: str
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
    total_exons: int
    pseudo_score: float
    nodes_in_cluster: str


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def _open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def _find_msa_file(aa_dir: str, family: str) -> Optional[str]:
    candidates = [
        os.path.join(aa_dir, f"{family}.aa.fa"),
        os.path.join(aa_dir, f"{family}.aa.fa.gz"),
        os.path.join(aa_dir, f"{family}.fa"),
        os.path.join(aa_dir, f"{family}.fa.gz"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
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
            if parts[1] not in ("Sapphyre", "ExonDP") or parts[2] != "exon":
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
            family = attrs.get("Parent", "")
            if name:
                nodes[name] = (scaffold, start, end, strand, family)
    return nodes


def parse_clusters(csv_path: str) -> Dict[str, ClusterInfo]:
    """Parse pre-merge cluster CSV. Returns {cluster_id: ClusterInfo}."""
    clusters = {}
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row["gene"]
            family = gene.replace(".aa.fa", "")
            idx = row["cluster_index"]
            cid = f"{family}_clus_{idx}"

            raw_nodes = row["nodes_in_cluster"]
            node_names = [n.strip() for n in raw_nodes.split("; ") if n.strip()]

            clusters[cid] = ClusterInfo(
                gene=gene,
                family=family,
                cluster_idx=idx,
                pseudo_label=(row.get("pseudogenic") or "").strip(),
                csv_coverage=float(row["cluster_coverage"]),
                total_nodes=int(row["total_nodes_in_cluster"]),
                isoform_type=(row.get("isoform_type") or "").strip(),
                node_names=node_names,
            )
    return clusters


def parse_msa_nodes(fasta_path: str) -> Tuple[Dict[str, Tuple[str, frozenset, str]], Set[int]]:
    """Parse pre-merge per-node MSA.

    Returns:
        node_seqs: {node_name: (header, covered_columns_frozenset, ungapped_aa)}
        ref_columns: set of MSA columns where >= 33% of spanning refs have content
    """
    seqs = {}
    current = None
    chunks = []
    with _open_maybe_gz(fasta_path) as f:
        for raw_line in f:
            line = raw_line if isinstance(raw_line, str) else raw_line.decode("utf-8", errors="replace")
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
        return {}, set()

    aln_len = len(next(iter(seqs.values())))

    ref_seqs = []
    node_seqs = {}

    for header, seq in seqs.items():
        if header.endswith("."):
            ref_seqs.append(seq)
        else:
            parts = header.split("|")
            if len(parts) >= 4:
                raw_node = parts[3].strip()
                node_name = raw_node.replace("NODE_", "")
                covered = frozenset(i for i, c in enumerate(seq) if c != "-")
                ungapped_aa = seq.replace("-", "")
                node_seqs[node_name] = (header, covered, ungapped_aa)

    # Build ref columns with occupancy threshold
    col_occupied = [0] * aln_len
    col_spanning = [0] * aln_len

    for seq in ref_seqs:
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

    ref_columns = set()
    for i in range(aln_len):
        if col_spanning[i] > 0:
            if col_occupied[i] / col_spanning[i] >= REF_COL_THRESHOLD:
                ref_columns.add(i)

    return node_seqs, ref_columns


# ---------------------------------------------------------------------------
# Core analysis
# ---------------------------------------------------------------------------

def analyze_cluster(
    cluster_id: str,
    cluster_info: ClusterInfo,
    node_infos: List[NodeInfo],
    ref_columns: Set[int],
) -> PseudoResult:
    """Analyze a single cluster for pseudogene indicators."""
    if not node_infos:
        return _empty_result(cluster_id, cluster_info)

    strand = node_infos[0].strand
    scaffold = node_infos[0].scaffold

    # Sort nodes in transcript direction
    if strand == "-":
        nodes = sorted(node_infos, key=lambda n: n.start, reverse=True)
    else:
        nodes = sorted(node_infos, key=lambda n: n.start)

    # --- Count stops from existing AA sequences ---
    total_stops = 0
    for node in nodes:
        if node.aa_seq:
            total_stops += node.aa_seq.count("*")

    # --- Deletion detection using per-node MSA columns ---
    missing_internal = 0
    deletions = 0

    if ref_columns:
        all_covered = set()
        for node in nodes:
            all_covered |= set(node.covered_cols)

        if all_covered:
            first_col = min(all_covered)
            last_col = max(all_covered)
            for col in range(first_col, last_col + 1):
                if col not in all_covered and col in ref_columns:
                    missing_internal += 1

        for idx in range(len(nodes) - 1):
            na = nodes[idx]
            nb = nodes[idx + 1]

            if na.covered_cols and nb.covered_cols:
                col_end_a = max(na.covered_cols)
                col_start_b = min(nb.covered_cols)

                expected_cols = sum(
                    1 for col in range(col_end_a + 1, col_start_b)
                    if col in ref_columns
                )

                if expected_cols <= 0:
                    continue

                if strand == "+":
                    genomic_gap = nb.start - na.end - 1
                else:
                    genomic_gap = na.start - nb.end - 1

                if genomic_gap < 0:
                    continue

                expected_coding_nt = expected_cols * 3
                if genomic_gap < expected_coding_nt and genomic_gap < MIN_INTRON_NT:
                    deletions += 1

    # --- Intron-gap violations ---
    # All-pairs: if two nodes on the same scaffold have less than
    # MIN_INTRON_GAP_BP genomic space between them, there is no room
    # for a real intron (frameshift / pseudogenic disruption).
    intron_violations = 0
    for i, na in enumerate(nodes):
        for nb in nodes[i + 1:]:
            if na.scaffold != nb.scaffold:
                continue
            if na.start <= nb.start:
                gap = nb.start - na.end
            else:
                gap = na.start - nb.end
            if gap < MIN_INTRON_GAP_BP:
                intron_violations += 1

    # --- Genomic span ---
    gff_start = min(n.start for n in nodes)
    gff_end = max(n.end for n in nodes)

    # --- Composite score ---
    stop_score = min(1.0, total_stops * 0.4)
    del_score = min(1.0, deletions * 0.4)
    intron_score = min(1.0, intron_violations * 0.5)

    weights = {
        "stops": 3.0,
        "deletions": 2.0,
        "intron_violations": 3.0,
    }

    total_weight = sum(weights.values())
    raw = (
        weights["stops"] * stop_score
        + weights["deletions"] * del_score
        + weights["intron_violations"] * intron_score
    )

    pseudo_score = min(1.0, raw / total_weight)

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
        total_exons=len(nodes),
        pseudo_score=round(pseudo_score, 4),
        nodes_in_cluster="; ".join(cluster_info.node_names),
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
        total_exons=0,
        pseudo_score=0.0,
        nodes_in_cluster="; ".join(cluster_info.node_names),
    )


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
    return ";".join(flags) if flags else "none"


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
        printv("Pseudogene detect: missing GFF or CSV, skipping.", verbose)
        return True

    # --- Parse GFF ---
    gff_nodes = parse_gff_nodes(gff_path)
    printv(f"  {len(gff_nodes)} exon nodes from GFF.", verbose)

    # --- Parse clusters ---
    clusters = parse_clusters(csv_path)
    printv(f"  {len(clusters)} clusters from CSV.", verbose)

    # --- Discover families ---
    csv_families = {cinfo.family for cinfo in clusters.values()}

    # --- Load MSA files ---
    all_node_seqs: Dict[str, Dict[str, Tuple[str, frozenset, str]]] = {}
    all_ref_columns: Dict[str, Set[int]] = {}

    for family in sorted(csv_families):
        msa_path = _find_msa_file(aa_dir, family)
        if msa_path is None:
            continue
        node_seqs, ref_cols = parse_msa_nodes(msa_path)
        all_node_seqs[family] = node_seqs
        all_ref_columns[family] = ref_cols

    # --- Analyze each cluster ---
    results: List[PseudoResult] = []
    analyzed = 0

    for cid, cinfo in sorted(clusters.items()):
        node_infos = []
        family_node_seqs = all_node_seqs.get(cinfo.family, {})

        for node_name in cinfo.node_names:
            if node_name not in gff_nodes:
                continue
            scaffold, start, end, strand, family = gff_nodes[node_name]

            msa_entry = family_node_seqs.get(node_name)
            covered_cols = msa_entry[1] if msa_entry else frozenset()
            aa_seq = msa_entry[2] if msa_entry else ""

            node_infos.append(NodeInfo(
                name=node_name,
                scaffold=scaffold,
                start=start,
                end=end,
                strand=strand,
                family=family,
                covered_cols=covered_cols,
                aa_seq=aa_seq,
            ))

        if not node_infos:
            continue

        ref_cols = all_ref_columns.get(cinfo.family, set())
        result = analyze_cluster(
            cid, cinfo, node_infos, ref_cols,
        )
        results.append(result)
        analyzed += 1

    # --- Build set of pseudogenic cluster IDs ---
    pseudo_cids = {r.cluster_id for r in results if r.pseudo_score > 0}

    # --- Write results CSV ---
    results.sort(key=lambda r: r.pseudo_score, reverse=True)

    fields = [
        "cluster_id", "family", "cluster_idx",
        "pseudo_score", "pseudogenic", "stops", "deletions",
        "intron_violations",
        "csv_coverage", "missing_internal_cols",
        "total_exons", "scaffold", "gff_start", "gff_end",
        "nodes_in_cluster", "disablement_flags",
    ]

    with open(output_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        for r in results:
            writer.writerow([
                r.cluster_id, r.family, r.cluster_idx,
                r.pseudo_score, r.pseudo_score > 0,
                r.stops, r.deletions, r.intron_violations,
                r.csv_coverage, r.missing_internal_cols,
                r.total_exons, r.scaffold, r.gff_start, r.gff_end,
                r.nodes_in_cluster, _disablement_flags(r),
            ])

    # --- Update the cluster CSV in-place ---
    tagged_count = 0
    rows_out = []
    with open(csv_path, newline="") as fin:
        reader = csv.DictReader(fin)
        fieldnames = list(reader.fieldnames)
        if "pseudogenic" not in fieldnames:
            fieldnames.append("pseudogenic")
        for row in reader:
            gene = row["gene"]
            family = gene.replace(".aa.fa", "")
            idx = row["cluster_index"]
            cid = f"{family}_clus_{idx}"
            if cid in pseudo_cids:
                row["pseudogenic"] = "Pseudogenic"
                tagged_count += 1
            rows_out.append(row)

    with open(csv_path, "w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_out)

    with_stops = sum(1 for r in results if r.stops > 0)
    with_del = sum(1 for r in results if r.deletions > 0)
    with_intron = sum(1 for r in results if r.intron_violations > 0)

    printv(
        f"Pseudogene detect: {analyzed} clusters analyzed, "
        f"{tagged_count} tagged pseudogenic "
        f"(stops={with_stops}, deletions={with_del}, "
        f"intron_violations={with_intron}). "
        f"Wrote {output_path}",
        verbose,
    )

    return True
