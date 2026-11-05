"""Pseudogene detection module for SAPPHYRE.

Tags the recovery step's clusters, combining per-node protein MSA column
coverage, genomic coordinates and exonfill's alignments.

Detection features:
  1. Disablements on exonfill's alignments: frameshifts, in-frame stops and
     non-canonical splice sites
  2. Deletions (a split module where no intron fits and a sibling chain
     covers the missing model positions in one exon)
  3. Truncation (contiguous run of ref columns the group's best copy has
     and a member lacks)
  4. Dead-end C-terminal alternatives (a flank is recovered past the base's
     end but not the alternative's) -- dropped, not tagged
  5. Repeat copies (repeat_copy.py), tagged ahead of truncation
"""
from __future__ import annotations

import csv
import io
from collections import Counter, defaultdict
from isal import igzip as isal_gzip
import os
import re
import numpy as np
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from ..utils.checkpoint import FlatFolder
from ..utils.core import logerr, logv
from .exonfill_place import _is_recovered_token
from .repeat_copy import detect_repeat_copies

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Minimum fraction of spanning refs that must occupy a column for it to
# count as a "ref column".
REF_COL_THRESHOLD = 0.33

# A run, not a count: scattered misses are divergence, not truncation.
_TRUNC_MIN_RUN = 10

_TRUNC_RUN_MAX_GAP = 3

# Isoform types eligible for the truncation check (not N-terminal or BASE).
_TRUNC_CHECK_TYPES = frozenset({"IMX", "C-terminal"})

# Disablements needed to call a cluster pseudogenic; one in-frame stop or
# frameshift is enough on its own.
_SPLICE_MIN_DISABLEMENTS = 2
# A frameshift in a gap this short counts as confident (no real intron is this short),
# as does one inside, or between, the untrimmed hits (column cull trims the residues
# either side of a frameshift, widening the gap exonfill sees), unless a real intron
# fits the gap between the row's exons (hits can read into a short intron).
_FS_MIN_INTRON = 50
# A split module where no intron fits (neither side has a splice site) and a sibling
# chain covers the missing model positions in one exon is a deletion, when the gap
# is no longer than the missing positions' length in nt plus this slack.
_DEL_MIN_MISSING = 10
_DEL_GAP_SLACK = 60

# Kind of each pseudogenic tag part, for the summary line; a tag with several kinds is "mixed".
_TAG_KINDS = {"repeat_copy": "repeat_copy", "truncated": "truncated", "deletion": "deletion", "stop": "stop",
              "fs": "fs", "noncanonical": "noncanonical", "fragment": "fragment"}
_TAG_ORDER = ("repeat_copy", "truncated", "deletion", "stop", "fs", "mixed", "noncanonical", "fragment", "other")
_TAG_ALWAYS = frozenset(("repeat_copy", "truncated", "stop", "fs", "mixed"))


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
    csv_coverage: float
    covered_cols: frozenset
    ref_columns: frozenset
    nodes_in_cluster: str
    pass2_group: str = ""
    # (col, residue) pairs over covered columns; b.seq_pairs <= a.seq_pairs
    # means b is contained in a (same columns, matching residues).
    seq_pairs: frozenset = frozenset()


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


def _clusters_from_rows(rows) -> Dict[str, ClusterInfo]:
    """Build {cluster_id: ClusterInfo} from an iterable of CSV row dicts."""
    clusters = {}
    for row in rows:
        gene = row["gene"]
        family = gene.replace(".aa.fa", "")
        idx = row["cluster_index"]

        clusters[f"{family}_clus_{idx}"] = ClusterInfo(
            gene=gene,
            family=family,
            cluster_idx=idx,
            pseudo_label=(row.get("pseudogenic") or "").strip(),
            csv_coverage=float(row["cluster_coverage"]),
            isoform_type=(row.get("isoform_type") or "").strip(),
            node_names=[n.strip() for n in row["nodes_in_cluster"].split("; ") if n.strip()],
            pass2_group=(row.get("pass2_group") or "").strip(),
        )
    return clusters


def _row_cluster_id(row) -> str:
    return f"{row['gene'].replace('.aa.fa', '')}_clus_{row['cluster_index']}"


def parse_clusters(csv_path: str) -> Dict[str, ClusterInfo]:
    """Parse pre-merge cluster CSV. Returns {cluster_id: ClusterInfo}."""
    with open(csv_path) as f:
        return _clusters_from_rows(csv.DictReader(f))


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
    col_occupied = np.zeros(aln_len, dtype=np.int64)
    col_spanning = np.zeros(aln_len, dtype=np.int64)
    node_seqs = {}

    for header, seq in seqs.items():
        filled = np.frombuffer(seq.encode("ascii"), dtype=np.uint8) != ord("-")
        if header.endswith("."):
            # Reference sequence: track column occupancy.
            cols = np.flatnonzero(filled)
            if not len(cols):
                continue
            first, last = cols[0], cols[-1] + 1
            col_spanning[first:last] += 1
            col_occupied[first:last] += filled[first:last]
        else:
            parts = header.split("|")
            if len(parts) >= 4:
                node_name = parts[3].strip()
                covered = frozenset(np.flatnonzero(filled).tolist())
                node_seqs[node_name] = (header, covered, seq.replace("-", ""))

    frac = np.divide(col_occupied, col_spanning, out=np.zeros(aln_len),
                     where=col_spanning > 0)
    ref_columns = frozenset(
        np.flatnonzero((col_spanning > 0) & (frac >= REF_COL_THRESHOLD)).tolist()
    )

    return node_seqs, ref_columns


# ---------------------------------------------------------------------------
# Core analysis
# ---------------------------------------------------------------------------

def analyze_cluster(
    cluster_id: str,
    cluster_info: ClusterInfo,
    node_infos: List[NodeInfo],
    ref_columns: frozenset,
) -> PseudoResult:
    """Span, covered columns and residues of a single cluster."""
    if not node_infos:
        return _empty_result(cluster_id, cluster_info)

    scaffold = node_infos[0].scaffold

    # Sort nodes in transcript direction.
    nodes = sorted(
        node_infos,
        key=lambda n: n.start,
        reverse=(node_infos[0].strand == "-"),
    )

    all_covered = frozenset().union(*(n.covered_cols for n in nodes))

    # --- Genomic span ---
    gff_start = min(n.start for n in nodes)
    gff_end = max(n.end for n in nodes)

    # (col, residue) pairs across the isoform, for containment detection.
    # aa_seq is ungapped in ascending-column order, so zip with sorted cols.
    seq_pairs = frozenset(
        (col, res)
        for n in nodes
        for col, res in zip(sorted(n.covered_cols), n.aa_seq)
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
        csv_coverage=round(cluster_info.csv_coverage, 4),
        covered_cols=all_covered,
        ref_columns=ref_columns,
        nodes_in_cluster="; ".join(cluster_info.node_names),
        pass2_group=cluster_info.pass2_group,
        seq_pairs=seq_pairs,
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
        csv_coverage=round(cluster_info.csv_coverage, 4),
        covered_cols=frozenset(),
        ref_columns=frozenset(),
        nodes_in_cluster="; ".join(cluster_info.node_names),
        pass2_group=cluster_info.pass2_group,
        seq_pairs=frozenset(),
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


def _longest_deficit_run(base_have: frozenset, base_rank: Dict[int, int],
                         alt: PseudoResult,
                         max_gap: int = _TRUNC_RUN_MAX_GAP,
                         end: Optional[int] = None) -> int:
    deficit = base_have - alt.covered_cols
    if end is not None:
        # columns past an alternative's own end are not missing from it
        deficit = {c for c in deficit if c <= end}
    if not deficit:
        return 0
    cols = sorted(deficit)
    best = run = 1
    for a, b in zip(cols, cols[1:]):
        if base_rank[b] == base_rank[a] + 1 and b - a <= max_gap:
            run += 1
        else:
            run = 1
        if run > best:
            best = run
    return best


def detect_truncated_copies(results: List[PseudoResult],
                            own_stop: frozenset = frozenset()) -> Set[str]:
    """Return cluster_ids truncated relative to their isoform group.

    Within a group (shared cluster_idx base AND pass2 copy group), an
    internal-cassette isoform is truncated when it lacks a contiguous block of
    >= _TRUNC_MIN_RUN ref columns the best-covering member has. The yardstick
    may be any member; only _TRUNC_CHECK_TYPES rows are candidates. Never
    compared across the gene family or across copy groups (a Pass-2 fold from a
    different copy is not a truncation reference), and no alt-count gate: a lone
    alternative can be truncated. A C-terminal row in own_stop ((family, idx)
    whose last exon reaches its own in-frame stop) is a shorter end of the gene,
    so only columns up to its own end count against it.
    """
    groups: Dict[Tuple[str, str, str], List[PseudoResult]] = {}
    for r in results:
        base_idx = str(r.cluster_idx).split("_")[0]
        groups.setdefault((r.family, base_idx, r.pass2_group), []).append(r)

    truncated: Set[str] = set()
    for grp in groups.values():
        yardstick = max(grp, key=lambda r: (r.csv_coverage, len(r.covered_cols)))
        candidates = [
            r for r in grp
            if r is not yardstick and r.isoform_type in _TRUNC_CHECK_TYPES
        ]
        if not candidates:
            continue
        # yardstick is loop-invariant across the group: build its covered-ref
        # set and column-rank index once, not once per candidate.
        yard_have = yardstick.ref_columns & yardstick.covered_cols
        yard_rank = {c: i for i, c in enumerate(sorted(yardstick.ref_columns))}
        for r in candidates:
            end = None
            own = r.covered_cols & r.ref_columns
            if r.isoform_type == "C-terminal" and own and (r.family, r.cluster_idx) in own_stop:
                # its last reference column: unplaced end residues sit in trailing columns
                end = max(own)
            if _longest_deficit_run(yard_have, yard_rank, r, end=end) >= _TRUNC_MIN_RUN:
                truncated.add(r.cluster_id)
    return truncated



def _work_has(path):
    """Whether one of exonfill's work/ files exists, loose or inside work's sealed tar (checkpoint.pack_flat)."""
    return os.path.basename(path) in FlatFolder(os.path.dirname(path))


def _work_open(path):
    """One of exonfill's work/ files as a text stream, as open() gives it, whether loose (plain or gzipped) or
    read in place from work's sealed tar (checkpoint.pack_flat)."""
    data = FlatFolder(os.path.dirname(path)).read(os.path.basename(path))
    if data is None:
        raise FileNotFoundError(path)
    return io.StringIO(data.decode(), newline=None)


def _exonfill_own_stops(exonfill_dir: str) -> frozenset:
    """(family, cluster_idx) of rows whose chain's last exon exonfill read on to
    its own in-frame stop (stop=1 in exonfill.gff3); rows split across contigs
    are left out."""
    path = os.path.join(exonfill_dir, "exonfill.gff3")
    if not _work_has(path):
        return frozenset()
    alt_row = {}
    alt_path = os.path.join(exonfill_dir, "exonfill.alt_rows.tsv")
    if _work_has(alt_path):
        with _work_open(alt_path) as fp:
            alt_row = dict(line.rstrip("\n").split("\t") for line in fp if "\t" in line)
    last_stop = {}   # chain -> whether its last exon so far carries stop=1
    with _work_open(path) as fp:
        for line in fp:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            cid = attrs.get("Parent", "")
            if "#" not in cid or "#r" in cid or "@" in cid:
                continue
            last_stop[cid] = attrs.get("stop") == "1"
    return frozenset((cid.split("#", 1)[0], alt_row.get(cid, cid.split("#", 1)[1]))
                     for cid, stop in last_stop.items() if stop)


def _flank_past(seqs, node_names, col: int) -> bool:
    """True when node_names holds a recovered flank starting past MSA column col."""
    return any(
        n.startswith("FLANK_") and n in seqs and seqs[n][1] and min(seqs[n][1]) > col
        for n in node_names
    )


def detect_dead_end_c_terminal(
    clusters: Dict[str, ClusterInfo],
    node_seqs: Dict[str, Dict[str, Tuple[str, frozenset, str]]],
) -> Set[str]:
    """Return cluster_ids of C-terminal alternatives that exon recovery rules out.

    The alternative swaps the base's last exon(s) for its own. When the base has
    a recovered flank past the exons it gives up and the alternative has none
    past its own, the base continues where the alternative stops, so the
    alternative's exon is not a second end of this gene. IMX rows built on the
    same exons go with it. N-terminal alternatives are exempt: an alternative
    first-exon array looks the same.
    """
    groups: Dict[Tuple[str, str], List[Tuple[str, ClusterInfo]]] = {}
    for cid, ci in clusters.items():
        groups.setdefault((ci.family, ci.cluster_idx.split("_")[0]), []).append((cid, ci))

    dropped: Set[str] = set()
    for members in groups.values():
        bases = [ci for _cid, ci in members if ci.isoform_type == "BASE"]
        if len(bases) != 1:
            continue
        base = bases[0]
        seqs = node_seqs.get(base.family, {})
        for cid, ci in members:
            if ci.isoform_type != "C-terminal" or ci.pass2_group != base.pass2_group:
                continue
            given_up = [n for n in base.node_names
                        if n not in ci.node_names and not _is_recovered_token(n)]
            swapped_in = [n for n in ci.node_names
                          if n not in base.node_names and not _is_recovered_token(n)]
            if not given_up or not swapped_in or not all(
                n in seqs and seqs[n][1] for n in given_up + swapped_in
            ):
                continue
            base_end = max(max(seqs[n][1]) for n in given_up)
            alt_end = max(max(seqs[n][1]) for n in swapped_in)
            if (not _flank_past(seqs, base.node_names, base_end)
                    or _flank_past(seqs, ci.node_names, alt_end)):
                continue
            dropped.add(cid)
            dropped.update(
                ocid for ocid, oci in members
                if oci.isoform_type == "IMX"
                and all(n in oci.node_names for n in swapped_in)
            )
    return dropped


def detect_contained_isoforms(results: List[PseudoResult]) -> Dict[str, str]:
    """Map cluster_id -> container cluster_idx for isoforms wholly contained
    in another isoform of the same base cluster.

    B is contained in A when B's (col, residue) pairs are a subset of A's: B
    covers no column A lacks and matches A on every shared column -- it adds
    nothing. Exact duplicates keep one representative (BASE first, else lowest
    suffix) and flag the rest. Grouped by base cluster only: containment is
    redundancy regardless of pass2 copy.
    """
    def rep_key(r):
        return (0 if r.isoform_type == "BASE" else 1, _suffix_rank(r.cluster_idx))

    groups: Dict[Tuple[str, str], List[PseudoResult]] = {}
    for r in results:
        base_idx = str(r.cluster_idx).split("_")[0]
        groups.setdefault((r.family, base_idx), []).append(r)

    contained: Dict[str, str] = {}
    for grp in groups.values():
        members = [r for r in grp if r.seq_pairs]
        for b in members:
            best = None
            for a in members:
                if a is b or not (b.seq_pairs <= a.seq_pairs):
                    continue
                # Exact duplicate: flag only the lower-ranked copy, once.
                if len(a.seq_pairs) == len(b.seq_pairs) and rep_key(a) >= rep_key(b):
                    continue
                if best is None or len(a.seq_pairs) > len(best.seq_pairs):
                    best = a
            if best is not None:
                contained[b.cluster_id] = best.cluster_idx
    return contained


def _tag_kind(tag: str) -> str:
    """truncated, deletion, stop, fs, noncanonical or fragment; mixed when a tag has more than one."""
    kinds = {_TAG_KINDS.get(part.split(":")[0], "other") for part in tag.split(";") if part}
    return kinds.pop() if len(kinds) == 1 else "mixed"


def _tag_breakdown(tags) -> Tuple[int, str]:
    """(total, '2 truncated, 5 stop, 3 fs, 1 mixed') for the summary line."""
    counts = Counter(_tag_kind(t) for t in tags)
    shown = [f"{counts[k]} {k}" for k in _TAG_ORDER if counts[k] or k in _TAG_ALWAYS]
    return sum(counts.values()), ", ".join(shown)


class Findings:
    """What exonfill's alignments found for one cluster."""

    __slots__ = ("frameshifts", "stops", "noncanonical")

    def __init__(self, frameshifts=(), stops=(), noncanonical=0):
        self.frameshifts = list(frameshifts)   # (genomic, nt, region, no_intron_fits)
        self.stops = list(stops)               # (genomic, ref_col, region, no_intron_fits)
        self.noncanonical = noncanonical

    @property
    def strict(self):
        """Disablements where no intron could fit: in a record, or a gap < 30 nt."""
        return (sum(1 for f in self.frameshifts if f[3])
                + sum(1 for s in self.stops if s[3]) + self.noncanonical)

    def flags(self, gap=False):
        """Tag string, e.g. 'fs:2;stop:1;noncanonical:1'."""
        fs = sum(1 for f in self.frameshifts if bool(f[3]) != gap)
        st = sum(1 for s in self.stops if bool(s[3]) != gap)
        out = []
        if fs:
            out.append(f"fs:{fs}")
        if st:
            out.append(f"stop:{st}")
        if not gap and self.noncanonical:
            out.append(f"noncanonical:{self.noncanonical}")
        return ";".join(out)


def _splice_called(f) -> bool:
    """One stop or frameshift where no intron fits calls it; a lone bad splice site does not."""
    return (f.strict >= _SPLICE_MIN_DISABLEMENTS or any(s[3] for s in f.stops)
            or any(x[3] for x in f.frameshifts))


def _untrimmed_hits(exonfill_dir):
    """(scaffold, strand, family) -> sorted untrimmed hit extents from coords/<orthoset>_coords.gff."""
    coords = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(exonfill_dir))), "coords")
    hits = {}
    if not os.path.isdir(coords):
        return hits
    names = [n for n in os.listdir(coords) if n.endswith("_coords.gff") and "cull" not in n]
    if not names:
        return hits
    with open(os.path.join(coords, sorted(names)[0])) as fp:
        for line in fp:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 9 or f[2] != "exon" or "Parent=" not in f[8]:
                continue
            fam = f[8].split("Parent=", 1)[1].split(";", 1)[0]
            hits.setdefault((f[0], f[6], fam), []).append((int(f[3]), int(f[4])))
    for v in hits.values():
        v.sort()
    return hits


def _in_untrimmed(hits, pos):
    """pos inside an untrimmed hit, or between two closer than _FS_MIN_INTRON."""
    if any(a <= pos <= b for a, b in hits):
        return True
    return any(b1 < pos < a2 and a2 - b1 - 1 < _FS_MIN_INTRON for (_, b1), (a2, _) in zip(hits, hits[1:]))


def _repeat_copies(results, clusters, gff_path, gff_nodes, genome_dir, threads=1):
    """cluster_ids that are repeat copies, read on search-hit coordinates (resolve's GFF, else exonfill's)."""
    from .exonfill_stage import DbGenome
    resolve_gff = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(gff_path))), "resolve",
                               os.path.basename(gff_path).replace("_exonfill_coords.gff", "_resolve_coords.gff"))
    coords = dict(gff_nodes)
    if os.path.isfile(resolve_gff):
        coords.update(parse_gff_nodes(resolve_gff))
    genome, seqs = DbGenome(genome_dir), {}

    def seq_of(node):
        if node not in seqs:
            c = coords.get(node)
            try:
                seqs[node] = genome.fetch(c[0], c[1], c[2]).upper() if c else None
            except KeyError:
                seqs[node] = None
        return seqs[node]

    rows = [(r.cluster_id, r.family, r.cluster_idx, clusters[r.cluster_id].node_names) for r in results]
    return detect_repeat_copies(rows, seq_of, threads)


def _exonfill_deletions(results, exonfill_dir):
    """(family, cluster_idx) of rows whose chain skips model positions its siblings
    (chains of the same base cluster) cover in one exon, across a gap with no intron."""
    path = os.path.join(exonfill_dir, "exonfill.gff3")
    if not _work_has(path):
        return set()
    alt_row = {}
    alt_path = os.path.join(exonfill_dir, "exonfill.alt_rows.tsv")
    if _work_has(alt_path):
        with _work_open(alt_path) as fp:
            alt_row = dict(line.rstrip("\n").split("\t") for line in fp if "\t" in line)
    exons = {}   # chain -> [(start, end, first node, last node, acceptor, donor)]
    with _work_open(path) as fp:
        for line in fp:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            cid = attrs.get("Parent", "")
            if "#" not in cid or "#r" in cid or "~" in cid or "nodes" not in attrs:
                continue
            a, b = map(int, attrs["nodes"].split("-"))
            exons.setdefault(cid, []).append((int(f[3]), int(f[4]), a, b, "acceptor" in attrs, "donor" in attrs))
    base = {}
    for cid, ex in exons.items():
        ex.sort(key=lambda e: e[2])
        fam, rest = cid.split("#", 1)
        base.setdefault((fam, alt_row.get(cid, rest.split("@")[0]).split("_")[0]), []).append(cid)
    want = {(r.family, r.cluster_idx) for r in results}
    out = set()
    for (fam, _), chains in base.items():
        for cid in chains:
            key = (fam, alt_row.get(cid, cid.split("#", 1)[1].split("@")[0]))
            if key not in want or key in out:
                continue
            for x, y in zip(exons[cid], exons[cid][1:]):
                lo, hi = x[3] + 1, y[2] - 1
                gap = max(x[0], y[0]) - min(x[1], y[1]) - 1
                if (x[5] or y[4] or hi - lo + 1 < _DEL_MIN_MISSING
                        or gap > 3 * (hi - lo + 1) + _DEL_GAP_SLACK):
                    continue
                if any(e[2] <= lo and e[3] >= hi for s in chains if s != cid for e in exons[s]):
                    out.add(key)
                    break
    return out


def _intron_fits(genome, pair, strand):
    """The gap between a junction's two exons is intron length, with a GT or GC donor and an AG acceptor."""
    (sc, s1, e1), (_, s2, e2) = pair
    lo, hi = min(e1, e2) + 1, max(s1, s2) - 1
    if hi - lo + 1 < _FS_MIN_INTRON:
        return False
    try:
        seq = genome.fetch(sc, lo, hi).upper()
    except KeyError:
        return False
    if strand == "+":
        return seq[:2] in ("GT", "GC") and seq[-2:] == "AG"
    return seq[:2] == "CT" and seq[-2:] in ("AC", "GC")


def _junction_spans(exonfill_dir, exon_spans):
    """(nt between the exons, the two exons' (scaffold, start, end)) per junction id of junctions.tsv.
    exon_spans: chain -> {exon index after joins: (scaffold, start, end)}."""
    # junctions.tsv numbers a chain's exons before exonfill joins split exons, exonscores.tsv after;
    # joins.tsv gives each merged exon's member count
    merged = {}       # chain -> {exon index after joins: exons merged into it}
    path = os.path.join(exonfill_dir, "exonfill.joins.tsv")
    if _work_has(path):
        with _work_open(path) as fp:
            for line in fp:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3 and not line.startswith("#"):
                    merged.setdefault(f[0], {})[int(f[1])] = f[2].count(";") + 1
    jx_gap = {}       # junction -> nt between exonfill's exons
    jx_spans = {}     # junction -> its two exons' (scaffold, start, end); the id comes from their coordinates
    path = os.path.join(exonfill_dir, "exonfill.junctions.tsv")
    if _work_has(path):
        with _work_open(path) as fp:
            for line in fp:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 12:
                    jx_gap[f[11]] = int(f[6])
                    ex, m = exon_spans.get(f[0], {}), merged.get(f[0], {})
                    pre = [j for j in sorted(ex) for _ in range(m.get(j, 1))]  # pre-join index -> post-join
                    ia, ib = int(f[3]), int(f[4])
                    if ib < len(pre):
                        jx_spans[f[11]] = (ex[pre[ia]], ex[pre[ib]])
    return jx_gap, jx_spans


def _gff_offsets(gff_path):
    """{(family, scaffold, start, end): nt from the exon's 5' end to its first codon} from a coords GFF's frames.
    A search hit's frame (Note=+-1..3) counts on the whole scaffold, from its end on the minus strand (length from
    ##sequence-region); a recovered exon's (ExonFinder, FlankScan; frame=) counts from its own 5' end."""
    offsets, length = {}, {}
    if not gff_path or not os.path.isfile(gff_path):
        return offsets
    with open(gff_path) as fp:
        for line in fp:
            if line.startswith("##sequence-region"):
                p = line.split()
                if len(p) == 4:
                    length[p[1]] = int(p[3])
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "exon":
                continue
            m = re.search(r"Note=(-?\d)(?:;|$)", p[8]) or re.search(r"frame=(-?\d)", p[8])
            parent = re.search(r"Parent=([^;]+)", p[8])
            if not m or not parent:
                continue
            frame, start, end = abs(int(m.group(1))), int(p[3]), int(p[4])
            if p[1] in ("ExonFinder", "FlankScan"):
                off = frame - 1
            elif p[6] == "+":
                off = (frame - start) % 3
            elif p[0] in length:
                off = (frame - (length[p[0]] - end + 1)) % 3
            else:
                continue
            offsets[(parent.group(1), p[0], start, end)] = off
    return offsets


def _exonfill_phase_jumps(results, exonfill_dir, gff_path=None):
    """Junctions per (family, cluster_idx) where an exon is read from an offset the exon before it does not leave,
    (offset - length) % 3, and no frameshift is recorded there: the row skips an exon whose length is not a multiple
    of 3, or reads an exon out of register. The offset is (3 - phase) % 3 from refined.tsv, or the coords GFF frame
    where exonfill has no phase. Rows with no chain of their own are not read."""
    path = os.path.join(exonfill_dir, "exonfill.refined.tsv")
    if not _work_has(path):
        return {}
    want = {(r.family, r.cluster_idx) for r in results}
    alt_row = {}
    alt_path = os.path.join(exonfill_dir, "exonfill.alt_rows.tsv")
    if _work_has(alt_path):
        with _work_open(alt_path) as fp:
            alt_row = dict(line.rstrip("\n").split("\t") for line in fp if "\t" in line)
    gff_off = _gff_offsets(gff_path)
    exons = defaultdict(dict)       # chain -> {exon index: (refined start, refined end, offset or -1)}
    exon_spans = defaultdict(dict)  # chain -> {exon index: (scaffold, start, end)} as exonscores.tsv has them
    with _work_open(path) as fp:
        for line in fp:
            f = line.rstrip("\n").split("\t")
            if len(f) < 14 or "#" not in f[0] or "#r" in f[0]:
                continue
            j, start, end, phase = int(f[3]), int(f[6]), int(f[7]), int(f[10])
            off = (3 - phase) % 3 if phase >= 0 else gff_off.get((f[0].split("#", 1)[0], f[1], start, end), -1)
            exons[f[0]][j] = (start, end, off)
            exon_spans[f[0]][j] = (f[1], int(f[4]), int(f[5]))
    _, jx_spans = _junction_spans(exonfill_dir, exon_spans)
    fs_at = defaultdict(set)        # chain -> {(exon index, next exon index)} with a frameshift recorded
    index_of = {}                   # chain -> {(scaffold, start, end): exon index}
    dis_path = os.path.join(exonfill_dir, "exonfill.disablements.tsv")
    if _work_has(dis_path):
        with _work_open(dis_path) as fp:
            for line in fp:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 8 and f[4] == "fs" and f[3] in jx_spans and f[0] in exon_spans:
                    if f[0] not in index_of:
                        index_of[f[0]] = {v: k for k, v in exon_spans[f[0]].items()}
                    a, b = (index_of[f[0]].get(s) for s in jx_spans[f[3]])
                    if a is not None and b is not None:
                        fs_at[f[0]].add((a, b))
    out = Counter()
    for cid, xs in exons.items():
        fam, rest = cid.split("#", 1)
        key = (fam, alt_row.get(cid, rest.split("@")[0]))
        if key not in want:
            continue
        for j in sorted(xs):
            if j + 1 not in xs or (j, j + 1) in fs_at[cid]:
                continue
            (s0, e0, o0), (_, _, o1) = xs[j], xs[j + 1]
            if o0 >= 0 and o1 >= 0 and (o0 - (e0 - s0 + 1)) % 3 != o1:
                out[key] += 1
    return dict(out)


def _exonfill_findings(results, exonfill_dir, gff_nodes, genome=None):
    """Findings per (family, cluster_idx) from exonfill's alignments:
    frameshifts, stops and non-canonical introns on the refined junction paths
    (disablements.tsv), plus in-frame stops inside each exon (exonscores.tsv,
    always tight). A disablement belongs to the rows of the chain it was found
    on; an alternative chain's row is in alt_rows.tsv. A row placement split off
    a terminal isoform has no chain of its own and takes its findings from the
    chains of its base row and that row's alternatives."""
    want = {(r.family, r.cluster_idx) for r in results}
    alt_row = {}
    path = os.path.join(exonfill_dir, "exonfill.alt_rows.tsv")
    if _work_has(path):
        with _work_open(path) as fp:
            alt_row = dict(line.rstrip("\n").split("\t") for line in fp if "\t" in line)
    exon_stops = {}   # chain -> [positions]
    exon_spans = {}   # chain -> {exon index: (scaffold, start, end)}
    row_chains = {}   # (family, idx) -> [chains]
    with _work_open(os.path.join(exonfill_dir, "exonfill.exonscores.tsv")) as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            cid = f[0]
            if "#" not in cid or "#r" in cid:
                continue
            fam, rest = cid.split("#", 1)
            key = (fam, alt_row.get(cid, rest.split("@")[0]))
            if cid not in exon_stops:
                exon_stops[cid] = []
                exon_spans[cid] = {}
                row_chains.setdefault(key, []).append(cid)
            exon_spans[cid][int(f[1]) - 1] = (f[2], int(f[4]), int(f[5]))
            if len(f) > 14 and f[14]:
                exon_stops[cid] += [int(x) for x in f[14].split(",")]
    jx_gap, jx_spans = _junction_spans(exonfill_dir, exon_spans)
    hits = _untrimmed_hits(exonfill_dir)
    by_chain = {}     # chain -> [(pos, kind, n, tight, junction)]
    path = os.path.join(exonfill_dir, "exonfill.disablements.tsv")
    if _work_has(path):
        with _work_open(path) as fp:
            for line in fp:
                f = line.rstrip("\n").split("\t")
                if len(f) < 8:
                    continue
                pos, tight = int(f[5]), f[7] == "1"
                if f[4] == "fs" and not tight:
                    pair = jx_spans.get(f[3])
                    tight = (jx_gap.get(f[3], _FS_MIN_INTRON) < _FS_MIN_INTRON
                             or (_in_untrimmed(hits.get((f[1], f[2], f[0].split("#", 1)[0]), ()), pos)
                                 and not (genome and pair and _intron_fits(genome, pair, f[2]))))
                by_chain.setdefault(f[0], []).append((pos, f[4], int(f[6]), tight, f[3]))

    def collect(chains, on_junction=None, in_exon=None):
        """Findings of these chains; the two tests, when given, pick the ones a row holds."""
        fs_, stops, nonc, seen = [], [], 0, set()
        for cid in chains:
            for pos, kind, n, tight, jx in by_chain.get(cid, ()):
                if (pos, kind) in seen or (on_junction and not on_junction(cid, jx)):
                    continue
                seen.add((pos, kind))
                if kind == "fs":
                    fs_.append((pos, n, 0, tight))
                elif kind == "stop":
                    stops.append((pos, 0, 0, tight))
                else:
                    nonc += 1
        have = [p for p, *_ in stops]
        for cid in chains:
            for pos in exon_stops[cid]:
                if in_exon and not in_exon(cid, pos):
                    continue
                if all(abs(pos - q) > 2 for q in have):
                    stops.append((pos, 0, 0, True))
                    have.append(pos)
        return Findings(frameshifts=fs_, stops=stops, noncanonical=nonc)

    out = {key: collect(chains) for key, chains in row_chains.items() if key in want}
    for r in results:
        key = (r.family, r.cluster_idx)
        if key in out:
            continue
        root = r.cluster_idx.split("_")[0]
        chains = [c for (fam, idx), cs in row_chains.items()
                  if fam == r.family and idx.split("_")[0] == root for c in cs]
        own = sorted(gff_nodes[n][:3] for n in r.nodes_in_cluster.split("; ") if n in gff_nodes)
        if not chains or not own:
            continue

        def holds(sc, lo, hi):
            return any(s == sc and a <= hi and b >= lo for s, a, b in own)

        def on_junction(cid, jx):
            # both exons are the row's, with none of its exons between them
            pair = jx_spans.get(jx)
            if pair is None:
                return False
            (sc, s1, e1), (_, s2, e2) = pair
            lo, hi = min(e1, e2), max(s1, s2)
            return (holds(sc, s1, e1) and holds(sc, s2, e2)
                    and not any(s == sc and a > lo and b < hi for s, a, b in own))

        def in_exon(cid, pos):
            return any(lo <= pos <= hi and holds(sc, pos, pos) for sc, lo, hi in exon_spans[cid].values())

        out[key] = collect(chains, on_junction, in_exon)
    return out


# ---------------------------------------------------------------------------
# Pipeline entry point
# ---------------------------------------------------------------------------

def run(
    gff_path: str,
    csv_path: str,
    aa_dir: str,
    verbose: int = 1,
    rows: Optional[list] = None,
    fieldnames: Optional[list] = None,
    genome_dir: Optional[str] = None,
    threads: int = 1,
):
    """Run pseudogene detection and tag the cluster CSV.

    File mode (rows is None): reads and rewrites csv_path in place; returns True.
    In-memory mode (rows/fieldnames given): rebases cluster_index and sets the
    pseudogenic tag on the row dicts, removes dead-end C-terminal rows from the
    list, extends fieldnames, and returns
    (rows, fieldnames) without touching csv_path -- lets consensus_merge annotate
    without an on-disk copy.

    Args:
        gff_path: Path to exonfill's coords GFF; its alignments are read from
            the work folder beside it.
        csv_path: Path to its cluster CSV (file mode).
        aa_dir: Directory containing per-node protein MSA files.
        verbose: Verbosity level.
        rows, fieldnames: pre-parsed CSV rows/header for in-memory mode.
        genome_dir: The taxon folder whose nt database holds the genome; without
            it no row is tagged repeat_copy.
        threads: Threads for the repeat-copy scoring.
    """
    in_memory = rows is not None
    if not os.path.isfile(gff_path) or (not in_memory and not os.path.isfile(csv_path)):
        logv("Pseudogene detect: missing GFF or CSV, skipping.")
        return (rows, fieldnames) if in_memory else True

    gff_nodes = parse_gff_nodes(gff_path)
    logv(f"  {len(gff_nodes)} exon nodes from GFF.")

    clusters = _clusters_from_rows(rows) if in_memory else parse_clusters(csv_path)
    logv(f"  {len(clusters)} clusters from CSV.")

    # Load MSA data per family.
    csv_families = {cinfo.family for cinfo in clusters.values()}
    all_node_seqs: Dict[str, Dict[str, Tuple[str, frozenset, str]]] = {}
    all_ref_columns: Dict[str, frozenset] = {}

    if not os.path.isdir(aa_dir):
        logerr(f"Pseudogene detect: no MSA folder at {aa_dir}; truncation, dead-end and containment checks see no sequences.")
    for family in sorted(csv_families):
        msa_path = _find_msa_file(aa_dir, family)
        if msa_path is not None:
            node_seqs, ref_cols = parse_msa_nodes(msa_path)
            all_node_seqs[family] = node_seqs
            all_ref_columns[family] = ref_cols

    # Dead-end C-terminal alternatives are dropped outright, before truncation
    # and containment can use one as a yardstick or container.
    dead_end_cids = detect_dead_end_c_terminal(clusters, all_node_seqs)

    # Analyze each cluster.
    results: List[PseudoResult] = []

    for cid, cinfo in sorted(clusters.items()):
        if cid in dead_end_cids:
            continue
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

    # Detect truncated tandem copies -- these take the "truncated" tag below.
    # No rebasing: detect_truncated_copies picks its own best-coverage yardstick
    # and detect_contained_isoforms is all-pairs, so the base choice is
    # irrelevant to both. Rebasing only relabelled the output, which scrambled
    # resolve's genomic isoform numbering, so it is dropped.
    exonfill_dir = os.path.join(os.path.dirname(os.path.abspath(gff_path)), "work")
    truncated_cids = detect_truncated_copies(results, _exonfill_own_stops(exonfill_dir))
    repeat_cids = _repeat_copies(results, clusters, gff_path, gff_nodes, genome_dir, threads) if genome_dir else set()

    # Map contained (redundant) isoforms -> their container, recorded in the
    # contained_in column; finalize drops these under --keep-truncated.
    contained_map = detect_contained_isoforms(results)

    # Flag string per cluster: the disablements on exonfill's alignments where
    # no intron could fit. A non-empty string tags the cluster pseudogenic;
    # repeat_copy and truncated supersede it, so those rows aren't read.
    scanned = [r for r in results if r.cluster_id not in truncated_cids and r.cluster_id not in repeat_cids]
    from .exonfill_stage import DbGenome
    found = _exonfill_findings(scanned, exonfill_dir, gff_nodes, DbGenome(genome_dir) if genome_dir else None)
    deleted = _exonfill_deletions(scanned, exonfill_dir)
    deletion_cids = {r.cluster_id for r in scanned if (r.family, r.cluster_idx) in deleted}
    logv(f"  exonfill alignments: {len(found)} clusters")
    missing = sum(1 for r in scanned if (r.family, r.cluster_idx) not in found)
    if missing:
        logerr(f"Pseudogene detect: {missing} clusters have no exonfill alignment "
               "and were not checked for disablements.")
    gap_by_cid = {}
    flags_by_cid = {}
    for r in scanned:
        f = found.get((r.family, r.cluster_idx))
        called = f is not None and _splice_called(f)
        flags_by_cid[r.cluster_id] = (f.flags() if called else "") or (
            "fragment" if r.current_label == "Fragment" else "")
        if f is None:
            continue
        parts = []
        if f.flags():
            parts.append(f.flags())
        if f.flags(gap=True):
            parts.append("gap " + f.flags(gap=True))
        if parts:
            gap_by_cid[r.cluster_id] = " | ".join(parts)
    # phase jumps go to splice_flags only: the row is wrong there, not the gene disabled
    jumps = _exonfill_phase_jumps(results, exonfill_dir, gff_path)
    n_jump = 0
    for r in results:
        n = jumps.get((r.family, r.cluster_idx))
        if n:
            n_jump += 1
            gap_by_cid[r.cluster_id] = " | ".join(p for p in (gap_by_cid.get(r.cluster_id, ""), f"phase_jump:{n}") if p)

    # Tag rows: set pseudogenic + contained_in. File mode re-reads the CSV;
    # in-memory mode mutates the passed rows/fieldnames.
    tags = []
    if in_memory:
        target_rows = rows
    else:
        with open(csv_path, newline="") as fin:
            reader = csv.DictReader(fin)
            fieldnames = list(reader.fieldnames)
            target_rows = list(reader)
    if "pseudogenic" not in fieldnames:
        fieldnames.append("pseudogenic")
    if "isoform_type" not in fieldnames:
        fieldnames.append("isoform_type")
    if "contained_in" not in fieldnames:
        fieldnames.append("contained_in")
    if "splice_flags" not in fieldnames:
        fieldnames.append("splice_flags")
    # Sliced in place so an in-memory caller's list loses the rows too.
    target_rows[:] = [r for r in target_rows if _row_cluster_id(r) not in dead_end_cids]
    for row in target_rows:
        cid = _row_cluster_id(row)
        row["contained_in"] = contained_map.get(cid, "")
        row["splice_flags"] = gap_by_cid.get(cid, "")
        # repeat_copy, then truncated, supersede the flag string. isoform_type is
        # left alone so the MXE/N-terminal call survives and re-runs agree.
        if cid in repeat_cids:
            row["pseudogenic"] = "repeat_copy"
            tags.append(row["pseudogenic"])
        elif cid in truncated_cids:
            row["pseudogenic"] = "truncated"
            tags.append(row["pseudogenic"])
        elif flags_by_cid.get(cid):
            row["pseudogenic"] = flags_by_cid[cid]
            tags.append(row["pseudogenic"])
        elif cid in deletion_cids:
            row["pseudogenic"] = "deletion"
            tags.append(row["pseudogenic"])

    if not in_memory:
        with open(csv_path, "w", newline="") as fout:
            writer = csv.DictWriter(fout, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(target_rows)

    tagged, breakdown = _tag_breakdown(tags)
    logv(f"Pseudogene detect: {len(results)} clusters analyzed, "
        f"{tagged} tagged pseudogenic ({breakdown}; exonfill alignments), "
        f"{len(dead_end_cids)} dead-end C-terminal isoforms dropped, {n_jump} with a phase jump (splice_flags).")

    return (target_rows, fieldnames) if in_memory else True
