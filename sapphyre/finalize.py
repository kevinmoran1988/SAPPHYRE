import csv
import json
import os
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import ceil
from statistics import median
from multiprocessing.pool import Pool
from pathlib import Path
import re
from shutil import rmtree
from typing import NamedTuple
from sapphyre_tools import find_index_pair
from openpyxl import Workbook
from openpyxl.styles import PatternFill

from bs4 import BeautifulSoup

from numpy import arange, flatnonzero, frombuffer, int64, ones, uint8, zeros
from .utils.common import ISOFORM_CONTAINMENT_FRACTION, ISOFORM_IDENTITY_THRESHOLD, _overlap_identity, _ungapped_len, log_worker_errors, run_root, set_taxa_log, to_percent
from .utils.checkpoint import ensure_available, is_sealed, seal
from .utils.parsers import parse_fasta, write_fasta
from .utils.core import log_step, logerr, logv, reset_elapsed
from .utils.web import fetch_url
from .utils.reporter_utils import clean_taxa

STOPCODON = "*"
AA_REPLACE = "X"
NT_REPLACE = "N"
NUC_SET = {"A", "T", "C", "G"}
DASH_ORD = ord("-")
AMBIG_OK = NUC_SET | {"-", "?"}


class GeneResult(NamedTuple):
    gene: str
    taxa_local: set
    aa_content: list
    nt_content: list
    path_to: tuple
    column_stats: dict
    candidate_count: int
    gene_taxa_present: set
    coverage_kicks: list
    ambig_log: list
    renamed_to_original: dict


class GeneSummary(NamedTuple):
    """What the parent needs from a finished gene. Sequences only when kept."""

    gene: str
    gene_taxa_present: set
    ambig_log: list
    survived: bool
    column_stats: dict
    candidate_count: int
    taxons_present: set
    surviving_clusters: dict
    recovered: dict
    recovered_base: dict
    stop_counts: dict
    cull_counts: dict
    taxon_to_taxa: dict
    totals: dict
    aa_content: list
    nt_content: list


class GeneScan(NamedTuple):
    """What a gene's own cleaning leaves, without its sequences."""

    taxa_local: set
    gene_taxa_present: dict
    ambig_log: list
    # Equal-length amino acid rows with data in them: at least one column
    # reaches the global culls.
    has_columns: bool


# Run-wide collections; each worker receives them once, not once per gene.
_SHARED = {}


def _init_worker(shared):
    _SHARED.clear()
    _SHARED.update(shared)


@dataclass
class GeneConfig:
    gene: str
    localcull: float
    kick_ambiguities: float
    coverage: float
    minimum_bp: int
    stopcodon: bool
    rename: bool
    taxa_folder: Path
    aa_file: Path
    nt_file: Path
    verbose: int
    generating_names: bool
    keep_references: bool
    compress: bool
    internal_char: str
    runcolumn_stats: bool
    root_taxa: str
    id_for_rename: dict
    is_gfm: bool
    coverage_exon_counts: dict
    coverage_min_exons: int
    truncated_clusters: set
    ref_coverage: float
    coverage_ref_values: dict
    exon_curve: bool
    completeness: float
    taxacull: float
    strip_gaps: bool
    count: bool
    keep_content: bool




def gene_name_from_fasta_filename(filename: str) -> str:
    """Return the gene name from a SAPPHYRE FASTA filename."""
    for suffix in (".aa.fa.gz", ".nt.fa.gz", ".aa.fa", ".nt.fa", ".fa.gz", ".fa"):
        if filename.endswith(suffix):
            return filename[: -len(suffix)]
    return filename


def split_gene_subclusters(gene_name: str) -> tuple[str, tuple[int, ...]]:
    """Split trailing `_N` or `.N` suffixes from a gene name."""
    subclusters = []
    base_name = gene_name
    while True:
        match = re.search(r"[._](\d+)$", base_name)
        if not match:
            break
        subclusters.append(int(match.group(1)))
        base_name = base_name[: match.start()]
    return base_name, tuple(reversed(subclusters))


# Rows compared at once when counting over a gene, to bound the temporaries.
_COUNT_ROWS = 256
_IS_DATA = ones(256, dtype=bool)
_IS_DATA[[ord(char) for char in "-?X"]] = False


def _take_columns(aa_content, nt_content, aa_arr, keep):
    """Rebuild both alignments from the amino acid columns in ``keep``."""
    # One row at a time, so neither block is ever held twice.
    aa_out = [
        (h, row[keep].tobytes().decode()) for (h, _), row in zip(aa_content, aa_arr)
    ]
    codons = (keep[:, None] * 3 + arange(3)).ravel()
    nt_out = [
        (h, frombuffer(s.encode(), dtype=uint8)[codons].tobytes().decode())
        for h, s in nt_content
    ]
    return aa_out, nt_out


def apply_global_completeness(
    aa_content: list[tuple[str, str]],
    nt_content: list[tuple[str, str]],
    taxa_global: set,
    completeness: float,
    minimum_bp: int,
    drop_empty: bool = False,
):
    """Cull columns whose data-count is below completeness * |taxa_global|.

    Only true gaps, ? and X count as non-data. Sequences left under
    ``minimum_bp`` go with their columns, and the gene goes if too few taxa
    remain. ``drop_empty`` also removes the columns nothing occupies, as
    drop_empty_columns would have beforehand, in the same rebuild.
    """
    if not aa_content:
        return aa_content, nt_content

    width = len(aa_content[0][1])
    rectangular = all(
        len(s) == width and s.isascii() for _h, s in aa_content
    ) and all(len(s) == width * 3 and s.isascii() for _h, s in nt_content)
    if not rectangular:
        if drop_empty:
            aa_content, nt_content = drop_empty_columns(aa_content, nt_content)
        return _global_completeness_ragged(
            aa_content, nt_content, taxa_global, completeness, minimum_bp
        )

    aa_arr = frombuffer(
        "".join(s for _h, s in aa_content).encode(), dtype=uint8
    ).reshape(len(aa_content), width)

    # One row per taxon counts toward a column, the last one read.
    row_of = {}
    for i, (header, _seq) in enumerate(aa_content):
        row_of[header.split("|")[1]] = i
    counted = [i for taxon, i in row_of.items() if taxon in taxa_global]
    data_count = zeros(width, dtype=int64)
    for first in range(0, len(counted), _COUNT_ROWS):
        data_count += _IS_DATA[aa_arr[counted[first : first + _COUNT_ROWS]]].sum(axis=0)
    wanted = data_count >= ceil(completeness * len(taxa_global))

    available = width
    if drop_empty:
        occupied = zeros(width, dtype=bool)
        for first in range(0, len(aa_arr), _COUNT_ROWS):
            occupied |= (aa_arr[first : first + _COUNT_ROWS] != DASH_ORD).any(axis=0)
        wanted &= occupied
        available = int(occupied.sum())
    if int(wanted.sum()) == available:
        # Completeness removes nothing, so the minimum-bp and taxa tests
        # below do not apply either.
        if available == width:
            return aa_content, nt_content
        return _take_columns(aa_content, nt_content, aa_arr, flatnonzero(occupied))

    aa_out, nt_out = _take_columns(aa_content, nt_content, aa_arr, flatnonzero(wanted))
    return _after_completeness(aa_out, nt_out, taxa_global, completeness, minimum_bp)


def _after_completeness(aa_out, nt_out, taxa_global, completeness, minimum_bp):
    """Apply the minimum-bp and taxa tests to a gene that lost columns."""
    # Minimum bp
    nt_final = []
    headers_with_minimum = set()
    for head, seq in nt_out:
        nt_data = sum(seq.count(base) for base in NUC_SET)
        if nt_data >= minimum_bp:
            nt_final.append((head, seq))
            headers_with_minimum.add(head)
    aa_final = [(head, seq) for head, seq in aa_out if head in headers_with_minimum]
    taxa_local = get_taxa_local(aa_final)
    # Minimum taxa count

    if kick_gene(taxa_local, completeness, taxa_global):
        return [], []

    # A kept reference has no nucleotide record to test, so it stays with
    # the gene; it is not one of the taxa counted above.
    nt_headers = {head for head, _seq in nt_out}
    aa_final = [
        (head, seq)
        for head, seq in aa_out
        if head in headers_with_minimum
        or (head.endswith(".") and head not in nt_headers)
    ]
    return aa_final, nt_final


def _global_completeness_ragged(aa_content, nt_content, taxa_global, completeness, minimum_bp):
    """apply_global_completeness for rows of unequal length, a character at a time."""

    # Build taxon -> seq maps
    aa_by_taxon = {}
    for header, seq in aa_content:
        taxon = header.split("|")[1]
        aa_by_taxon[taxon] = seq

    gene_len = len(next(iter(aa_by_taxon.values())))

    # For column completeness only true gaps count as non-data.
    # X (unknown AA) and N (ambiguous NT) still represent real sequence
    # at that position, so they must NOT be treated as gaps here.
    nondata = {"-", "?", "X"}

    min_data = ceil(completeness * len(taxa_global))

    # Pre-filter to sequences that are actually present (avoids dict.get() per column)
    present_seqs = [aa_by_taxon[t] for t in taxa_global if t in aa_by_taxon]

    keep_cols = []
    for i in range(gene_len):
        data_count = 0
        for seq in present_seqs:
            if seq[i] not in nondata:
                data_count += 1
        if data_count >= min_data:
            keep_cols.append(i)

    if len(keep_cols) == gene_len:
        return aa_content, nt_content

    keep_set = set(keep_cols)

    def filter_aa(seq: str) -> str:
        """Filter AA.

        Args:
        ----
            seq (str): str value for seq.
        Returns:
        -------
            str: Computed result for filter aa.
        """
        return "".join(ch for j, ch in enumerate(seq) if j in keep_set)

    def filter_nt(seq: str) -> str:
        # Keep full codons for the AA columns retained
        """Filter NT.

        Args:
        ----
            seq (str): str value for seq.
        Returns:
        -------
            str: Computed result for filter nt.
        """
        out = []
        for j in keep_cols:
            k = j * 3
            out.append(seq[k : k + 3])
        return "".join(out)

    aa_out = [(h, filter_aa(s)) for h, s in aa_content]
    nt_out = [(h, filter_nt(s)) for h, s in nt_content] if nt_content else nt_content
    return _after_completeness(aa_out, nt_out, taxa_global, completeness, minimum_bp)


def kick_taxa(content: list[tuple, tuple], to_kick: set, is_gfm, renamed_to_original) -> list:
    """Remove taxa.

    Args:
    ----
        content (list[tuple, tuple]): list[tuple, tuple] value for content.
        to_kick (set): Set of taxa/indices marked for removal.
        is_gfm (Any): Boolean flag controlling whether to gfm.
        renamed_to_original (dict): Mapping of renamed taxon names to original names.
    Returns:
    -------
        list: Computed result for kick taxa.
    """
    out = []
    for header, sequence in content:
        parts = header.split("|")
        taxon = parts[1].lower()
        taxa = parts[2].lower()
        if is_gfm:
            taxon = renamed_to_original.get(parts[1], parts[1]).lower()
        if taxon not in to_kick and taxa not in to_kick:
            out.append((header, sequence))
    return out


# --- Isoform picker --------------------------------------------------------

def _contained_fraction(short_start, short_end, long_start, long_end):
    if short_end <= short_start:
        return 1.0
    ov_start = max(short_start, long_start)
    ov_end = min(short_end, long_end)
    if ov_end <= ov_start:
        return 0.0
    return (ov_end - ov_start) / (short_end - short_start)


def _pick_isoform_winner(members, spans):
    """Return the header of the best isoform in the group.

    Mirrors makeref.splice_overlap: containment-drop for pairs, median
    pairwise-distance for >=3, with a deterministic tiebreaker.
    """
    # Pass 2 (pairs): high-identity containment -> keep the longer
    if len(members) == 2:
        (h_a, s_a, _), (h_b, s_b, _) = members
        a_start, a_end = spans[h_a]
        b_start, b_end = spans[h_b]
        a_len = _ungapped_len(s_a, a_start, a_end)
        b_len = _ungapped_len(s_b, b_start, b_end)
        if a_len <= b_len:
            short_h, long_h, short_seq, long_seq = h_a, h_b, s_a, s_b
        else:
            short_h, long_h, short_seq, long_seq = h_b, h_a, s_b, s_a
        s_start, s_end = spans[short_h]
        l_start, l_end = spans[long_h]
        if _contained_fraction(s_start, s_end, l_start, l_end) >= ISOFORM_CONTAINMENT_FRACTION:
            ov_start = max(s_start, l_start)
            ov_end = min(s_end, l_end)
            if ov_end > ov_start:
                ident = _overlap_identity(short_seq, long_seq, ov_start, ov_end)
                if ident >= ISOFORM_IDENTITY_THRESHOLD:
                    return long_h

    # Pass 3 (>=3): lowest median pairwise distance
    if len(members) >= 3:
        dists = {h: [] for h, _, _ in members}
        for i, (h_a, s_a, _) in enumerate(members):
            a_start, a_end = spans[h_a]
            for j in range(i + 1, len(members)):
                h_b, s_b, _ = members[j]
                b_start, b_end = spans[h_b]
                ov_start = max(a_start, b_start)
                ov_end = min(a_end, b_end)
                if ov_end <= ov_start:
                    continue
                d = 1.0 - _overlap_identity(s_a, s_b, ov_start, ov_end)
                dists[h_a].append(d)
                dists[h_b].append(d)
        scored = [
            (h, median(dists[h]) if dists[h] else float("inf"))
            for h, _, _ in members
        ]
        if any(s != float("inf") for _, s in scored):
            return min(scored, key=lambda x: x[1])[0]

    # Tiebreaker: longest non-gap -> fewest X/* -> primary (iso=None) -> header
    def _key(member):
        h, s, iso = member
        start, end = spans[h]
        length = _ungapped_len(s, start, end)
        x_count = s.count("X") + s.count("*")
        is_primary = 0 if iso is None else 1
        return (-length, x_count, is_primary, h)

    return min(members, key=_key)[0]


def pick_best_isoforms(aa_content, nt_content):
    """Drop all-but-best sibling isoforms per (taxon, cluster_base).

    Self-gates on header shape: only triggers when at least one header
    carries a ``clus_`` node field (i.e. combine has rewritten it).
    Non-genome data passes through unchanged.

    Returns ``(aa_content, nt_content, dropped_headers)``.
    """
    groups = defaultdict(list)  # (taxon, base) -> [(header, seq, iso_id), ...]
    for header, seq in aa_content:
        if header.endswith("."):
            continue
        parts = header.split("|")
        if len(parts) < 4:
            continue
        base, iso = _parse_clus_node(parts[3])
        if base is None:
            continue
        groups[(parts[1], base)].append((header, seq, iso))

    if not groups:
        return aa_content, nt_content, set()

    dropped = set()
    for members in groups.values():
        if len(members) < 2:
            continue
        spans = {}
        for h, s, _ in members:
            spans[h] = find_index_pair(s, "-")
        winner = _pick_isoform_winner(members, spans)
        for h, _, _ in members:
            if h != winner:
                dropped.add(h)

    if not dropped:
        return aa_content, nt_content, dropped

    aa_out = [(h, s) for h, s in aa_content if h not in dropped]
    nt_out = [(h, s) for h, s in nt_content if h not in dropped]
    return aa_out, nt_out, dropped


def _drop_truncated_isoforms(aa_content, nt_content, truncated):
    """Drop sequences whose (taxa, cluster_index) is tagged truncated or repeat_copy.

    ``truncated`` is the per-gene set of ``(taxa_id, cluster_index)`` from
    _load_cluster_metadata (pseudogene_detect's tag, carried through the
    combined cluster CSV). Run before pick_best_isoforms so a truncated isoform
    can't win the sibling collapse and strand its non-truncated siblings.
    """
    if not truncated:
        return aa_content, nt_content

    def is_truncated(header):
        if header.endswith("."):
            return False
        parts = header.split("|")
        if len(parts) < 4:
            return False
        base, iso = _parse_clus_node(parts[3])
        if base is None:
            return False
        cluster_index = base if iso is None else f"{base}_{iso}"
        return (parts[2], cluster_index) in truncated

    aa_out = [(h, s) for h, s in aa_content if not is_truncated(h)]
    nt_out = [(h, s) for h, s in nt_content if not is_truncated(h)]
    return aa_out, nt_out


# Coverage a maximally-complex cluster can be eased down to. Fixed floor -- a
# sequence never passes the coverage kick below this no matter how many exons.
_CLUSTER_COVERAGE_FLOOR = 0.5

# Exon count at which the eased coverage requirement reaches the floor, and the
# count at or below which the full bar still applies. Both baked in, not CLI args.
_CLUSTER_EXONS_FOR_FLOOR = 15
_CLUSTER_MIN_EXONS = 5


def _cluster_required_coverage(exon_count, base_coverage, min_exons, exons_for_floor):
    """Coverage a sequence must reach, eased down by its cluster's exon complexity.

    At or below ``min_exons`` exons the full ``base_coverage`` (--coverage) applies.
    Above that gate the requirement eases toward the 0.5 floor on a concave
    (saturating) curve, reaching it at ``exons_for_floor`` exons -- so relief comes
    on fast past the gate and flattens near the floor (15 vs 17 exons land at
    essentially the same bar). No-op when ``base_coverage`` is already at/below the
    floor, so a low --coverage is never silently raised.
    """
    floor = _CLUSTER_COVERAGE_FLOOR
    if (
        base_coverage <= floor
        or exons_for_floor <= min_exons
        or exon_count <= min_exons
    ):
        return base_coverage
    frac = min(1.0, (exon_count - min_exons) / (exons_for_floor - min_exons))
    return floor + (base_coverage - floor) * ((1.0 - frac) ** 2)


def _isoform_order(member):
    """Sort a cluster's ``(header, isoform_id)`` rows: base rep first, then alts by suffix."""
    _header, isoform_id = member
    if isoform_id is None:
        return (0, 0, "")
    try:
        return (1, int(isoform_id), "")
    except ValueError:
        return (1, float("inf"), isoform_id)


def generate_copy_ids(aa_folder, truncated_clusters):
    """Number each taxa's gene copies, restarting at 1 within every gene.

    Returns ``gene -> {header: (copy_number, isoform_label)}`` for rename_taxon.
    Isoforms of one base cluster share its copy number; a cluster with siblings
    labels every row 1..n, base rep first, while a lone base row goes
    unlabelled. Copies in ``truncated_clusters`` are skipped, matching the drop
    in clean_gene, so the numbering has no holes.
    """
    id_generation = defaultdict(dict)
    for aa_file in sorted(aa_folder.glob("*.fa*")):
        gene = gene_name_from_fasta_filename(aa_file.name)
        gene_truncated = truncated_clusters.get(gene.split(".")[0])
        # Rebuilt per file: this is what makes the numbering per-gene.
        id_counter = defaultdict(int)
        copy_for_cluster = {}  # (taxa_id, cluster_base) -> copy number
        cluster_members = defaultdict(list)  # same key -> [(header, isoform_id)]
        for header, _ in parse_fasta(str(aa_file)):
            if header.endswith("."):  # reference, never renamed
                continue
            parts = header.split("|")
            if len(parts) < 4:
                continue
            taxa_id = parts[2]
            # combine.py rewrites the node field as clus_N / clus_N_M.
            cluster_base, isoform_id = _parse_clus_node(parts[3])
            if cluster_base is None:
                cluster_base = parts[3]
            elif gene_truncated:
                cluster_index = (
                    cluster_base
                    if isoform_id is None
                    else f"{cluster_base}_{isoform_id}"
                )
                if (taxa_id, cluster_index) in gene_truncated:
                    continue

            copy_key = (taxa_id, cluster_base)
            if copy_key not in copy_for_cluster:
                id_counter[taxa_id] += 1
                copy_for_cluster[copy_key] = id_counter[taxa_id]
            cluster_members[copy_key].append((header, isoform_id))

        for copy_key, members in cluster_members.items():
            copy_number = copy_for_cluster[copy_key]
            if len(members) == 1 and members[0][1] is None:
                id_generation[gene][members[0][0]] = copy_number, None
                continue
            for label, (header, _iso) in enumerate(
                sorted(members, key=_isoform_order), start=1
            ):
                id_generation[gene][header] = copy_number, label

    return id_generation


def _load_cluster_metadata(search_bases):
    """Load per-gene exon counts and truncated tandem copies from combine's CSV.

    Reads the ``*_combined_cluster.csv`` sitting in one of ``search_bases`` (the
    reconcile output) exactly once and derives both maps in a single pass:

    * ``exon_counts``: ``gene -> {(taxa_id, cluster_index): exon_count}``, where
      ``taxa_id`` is ``clean_taxa(csv taxa)`` (matches a header's field-2) and
      ``exon_count`` is the number of ``; ``-separated node groups.
    * ``truncated``: ``gene -> {(taxa_id, cluster_index), ...}`` for copies tagged
      "truncated" or "repeat_copy" by pseudogene_detect in the ``pseudogenic``
      column (located by name).

    Returns ``({}, {})`` when no CSV is present (non-genome runs). ``truncated``
    stays empty when the CSV has no ``pseudogenic`` column.
    """
    source = None
    for base in search_bases:
        matches = sorted(Path(base).glob("*_combined_cluster.csv"))
        if matches:
            source = matches[0]
            break
    if source is None:
        return {}, {}, {}

    counts = defaultdict(dict)
    truncated = defaultdict(set)
    ref_cov = defaultdict(dict)
    with open(source, newline="") as fp:
        reader = csv.reader(fp)
        try:
            header = next(reader)
        except StopIteration:
            return {}, {}, {}
        try:
            tag_col = header.index("pseudogenic")
        except ValueError:
            tag_col = None
        contained_col = header.index("contained_in") if "contained_in" in header else None
        for row in reader:
            if len(row) >= 7:
                taxa_id = clean_taxa(row[0])
                gene = row[1].split(".")[0]
                cluster_index = row[2]
                exon_count = len([n for n in row[6].split("; ") if n.strip()])
                counts[gene][(taxa_id, cluster_index)] = exon_count
                try:
                    ref_cov[gene][(taxa_id, cluster_index)] = float(row[4])
                except (ValueError, IndexError):
                    pass
            if (
                tag_col is not None
                and len(row) > tag_col
                and row[tag_col].strip().lower() in ("repeat_copy", "truncated")
            ):
                taxa_id = clean_taxa(row[0])
                gene = row[1].split(".")[0]
                cluster_index = row[2]
                truncated[gene].add((taxa_id, cluster_index))
            # Contained (redundant subset) copies drop with truncated, under the
            # same --keep-truncated gate; flagged in the contained_in column.
            if (
                contained_col is not None
                and len(row) > contained_col
                and row[contained_col].strip()
            ):
                truncated[row[1].split(".")[0]].add((clean_taxa(row[0]), row[2]))
    return counts, truncated, ref_cov


def coverage_kick_masked(
    candidates: list[tuple[str, str]],
    required_coverage: float,
    min_col_occupancy: float = 0.10,
    exon_counts: dict = None,
    min_exons: int = 5,
    exons_for_floor: int = _CLUSTER_EXONS_FOR_FLOOR,
    ref_required: float = 0.0,
    ref_values: dict = None,
    exon_curve: bool = False,
) -> tuple[list[tuple[str, str]], list[str], list[int]]:
    """
    Coverage computed only over columns whose occupancy >= min_col_occupancy.

    Returns:
        passed (list[(header, seq)]),
        kicks (list[header]),
        keep_cols (list[int])  # columns counted toward coverage
    """
    NONDATA = {"-", "?", "X"}

    # Exclude reference records if present (you use trailing '.' for those in other places)
    seqs = [(h, s) for (h, s) in candidates if not h.endswith(".")]
    if not seqs:
        return candidates, [], []

    n = len(seqs)
    L = len(seqs[0][1])
    # (Optional) sanity: assume all same length; if not, you may want to guard/skip.

    # 1) Build keep_cols by column occupancy across taxa
    keep_cols = []
    min_data = max(1, int(ceil(min_col_occupancy * n)))  # >=10% of taxa, at least 1
    for j in range(L):
        data_count = 0
        for _, s in seqs:
            if s[j] not in NONDATA:
                data_count += 1
        if data_count >= min_data:
            keep_cols.append(j)

    # If everything is “globally gappy”, decide how you want to behave.
    # Sensible default: keep all sequences (no meaningful columns to judge coverage).
    if not keep_cols:
        return candidates, [], []

    # 2) Per-sequence coverage over keep_cols only
    kicks = []
    passed = []
    for header, sequence in candidates:
        if header.endswith("."):
            # keep references untouched, or skip depending on your policy
            passed.append((header, sequence))
            continue

        data = 0
        for j in keep_cols:
            if sequence[j] not in NONDATA:
                data += 1
        cov = data / len(keep_cols)

        # Resolve the cluster this sequence belongs to once; both bars key on it.
        # An isoform with no row of its own inherits its base cluster.
        exon_count = ref_value = None
        parts = header.split("|")
        if len(parts) > 3:
            base, iso = _parse_clus_node(parts[3])
            if base is not None:
                cluster_index = base if iso is None else f"{base}_{iso}"
                keys = [(parts[2], cluster_index)]
                if iso is not None:
                    keys.append((parts[2], base))
                for key in keys:
                    if exon_count is None and exon_counts:
                        exon_count = exon_counts.get(key)
                    if ref_value is None and ref_values:
                        ref_value = ref_values.get(key)

        # --exon-curve eases both bars for complex clusters; off by default, and
        # a cluster at or below min_exons always pays the full bar either way.
        req, ref_req = required_coverage, ref_required
        if exon_curve and exon_count is not None:
            if req:
                req = _cluster_required_coverage(
                    exon_count, req, min_exons, exons_for_floor)
            if ref_req:
                ref_req = _cluster_required_coverage(
                    exon_count, ref_req, min_exons, exons_for_floor)

        # A sequence must clear every bar that is switched on.
        kicked = bool(req) and cov < req
        if not kicked and ref_req and ref_value is not None:
            kicked = ref_value < ref_req

        if kicked:
            kicks.append(header)
        else:
            passed.append((header, sequence))

    return passed, kicks, keep_cols


def align_kick_nt(
    fasta_content: list,
    to_kick: set,
    aa_kicks: set,
):
    """Align kick NT.

    Args:
    ----
        fasta_content (list): FASTA records as `(header, sequence)` tuples.
        to_kick (set): Set of taxa/indices marked for removal.
        aa_kicks (set): set value for aa kicks.
    Returns:
    -------
        Any: Computed result for align kick nt.
    """
    result = []
    for header, sequence in fasta_content:
        if header not in aa_kicks:
            sequence = "".join(
                [
                    sequence[i : i + 3]
                    for i in range(0, len(sequence), 3)
                    if i not in to_kick
                ],
            )

            result.append((header, sequence))
    return result


def kick_empty_columns(
    fasta_content: list,
    kick_percent: float,
    minimum_bp: int,
) -> list:
    """Remove empty columns.

    Args:
    ----
        fasta_content (list): FASTA records as `(header, sequence)` tuples.
        kick_percent (float): Column kick threshold expressed as a fraction.
        minimum_bp (int): Minimum number of non-gap bases/residues required.
    Returns:
    -------
        list: Tuple containing computed output values.
    """
    kicks = set()
    fasta_data = defaultdict(list)
    out = {}
    kick_percent = 1 - kick_percent
    for header, sequence in fasta_content:
        for i, let in enumerate(sequence):
            fasta_data[i].append(let)

        out[header] = sequence

    to_kick = set()
    for i, characters in fasta_data.items():
        if characters.count("-") / len(characters) > kick_percent:
            to_kick.add(i * 3)

    result = []
    for header, sequence in out.items():
        sequence = "".join(
            [let for i, let in enumerate(sequence) if i * 3 not in to_kick],
        )
        if len(sequence) - sequence.count("-") >= minimum_bp:
            result.append((header, sequence))
        else:
            kicks.add(header)

    return result, kicks, to_kick


def stopcodon(aa_content: list, nt_content: list, is_gfm: bool) -> tuple:
    """Mask stop codons in AA/NT pairs or drop them in gene-finding mode.

    Args:
    ----
        aa_content (list): list value for aa content.
        nt_content (list): list value for nt content.
        is_gfm (bool): Boolean flag controlling whether to gfm.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    # By header: kept references (header ends in ".") have no nucleotide row.
    nt_by_header = dict(nt_content)
    aa_out = []
    dropped = set()

    for aa_header, aa_line in aa_content:
        if aa_header.endswith(".") or STOPCODON not in aa_line:
            aa_out.append((aa_header, aa_line))
            continue
        nt_line = nt_by_header.get(aa_header)
        if nt_line is None:
            print(f"Warning STOPCODON: no nucleotide record for {aa_header}")
            aa_out.append((aa_header, aa_line))
            continue
        if is_gfm:
            dropped.add(aa_header)
            continue

        aa_line = list(aa_line)
        nt_line = list(nt_line)
        for pos, char in enumerate(aa_line):
            if char == STOPCODON:
                aa_line[pos] = AA_REPLACE

                nt_line[pos * 3] = NT_REPLACE
                nt_line[(pos * 3) + 1] = NT_REPLACE
                nt_line[(pos * 3) + 2] = NT_REPLACE

        aa_out.append((aa_header, "".join(aa_line)))
        nt_by_header[aa_header] = "".join(nt_line)

    nt_out = [(h, nt_by_header[h]) for h, _ in nt_content if h not in dropped]
    return aa_out, nt_out


def rename_taxon(
    aa_content: list,
    nt_content: list,
    generating_names: bool,
    taxa_to_taxon: dict,
    ids_for_gfm: dict,
    root_taxa: str,
) -> tuple:
    """Rename taxon.

    Args:
    ----
        aa_content (list): list value for aa content.
        nt_content (list): list value for nt content.
        generating_names (bool): bool value for generating names.
        taxa_to_taxon (dict): dict value for taxa to taxon.
        ids_for_gfm (dict): dict value for ids for gfm.
        root_taxa (str): str value for root taxa.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    new_aa_content = []
    new_nt_content = []
    renamed_to_original = {}
    aa_candidates = []
    for header, seq in aa_content:
        if header.endswith("."):
            new_aa_content.append((header, seq))
        else:
            aa_candidates.append((header, seq))

    gene = aa_candidates[0][0].split("|")[0]

    nt_candidates = []
    for header, seq in nt_content:
        if header.endswith("."):
            new_nt_content.append((header, seq))
        else:
            nt_candidates.append((header, seq))
    for (aa_header, aa_line), (nt_header, nt_line) in zip(aa_candidates, nt_candidates):
        if not aa_header.endswith("."):
            if aa_header != nt_header:
                print("Warning RENAME: Nucleotide order doesn't match Amino Acid order")
            aa_components = aa_header.split("|")
            nt_components = nt_header.split("|")
            if len(aa_components) < 3:
                print(f"Warning: Malformed header in {gene}: {aa_header}. Skipping.")
                continue
            taxa = aa_components[2]

            if generating_names:
                taxon = taxa_to_taxon.setdefault(taxa, taxa)
            else:
                if taxa not in taxa_to_taxon:
                    print(
                        f"Error: Taxa ID, {taxa}, not found in names csv file",
                    )

                taxon = taxa_to_taxon[taxa]

            original_taxon = taxon

            if ids_for_gfm is not None:
                id, isoform = ids_for_gfm.get(aa_header, ("ERROR", False))
                add_isoform = f"_Isoform{isoform}" if isoform else ""
                taxon = f"{taxon}_{gene}_{id}{add_isoform}"

            renamed_to_original[taxon] = original_taxon

            aa_components[1] = taxon
            nt_components[1] = taxon

            aa_header = "|".join(aa_components)
            nt_header = "|".join(nt_components)
            if root_taxa:
                aa_header = root_taxa + aa_header
                nt_header = root_taxa + nt_header

        new_aa_content.append((aa_header, aa_line))
        new_nt_content.append((nt_header, nt_line))

    return new_aa_content, new_nt_content, renamed_to_original


def taxon_only(content):
    """Return `(taxon, sequence)` pairs extracted from FASTA headers.

    Args:
    ----
        content (Any): Value for content.
    Returns:
    -------
        Any: Computed result for taxon only.
    """
    return [(header.split("|")[1], sequence) for header, sequence in content]


def kick_gene(present_taxa, minimum_percentage, global_total_taxon):
    """Remove gene.

    Args:
    ----
        present_taxa (Any): Value for present taxa.
        minimum_percentage (Any): Fraction/ratio used for minimum percentage.
        global_total_taxon (Any): Value for global total taxon.
    Returns:
    -------
        Any: Computed result for kick gene.
    """
    if len(present_taxa) == 0 or len(global_total_taxon) == 0:
        return 0 <= minimum_percentage

    return (len(present_taxa) / len(global_total_taxon)) < minimum_percentage


def strip_gap_columns(aa_content, nt_content):
    """Remove every gap character from each sequence, collapsing left.

    Each sequence is processed independently: all gap characters are dropped
    and the remaining residues are pulled to the left. Corresponding NT codons
    (3 columns each) are removed in lockstep with the AA gaps they back.
    """
    if not aa_content:
        return aa_content, nt_content

    nt_by_header = dict(nt_content)

    aa_out = []
    nt_out = []
    for header, seq in aa_content:
        keep_indices = [i for i, ch in enumerate(seq) if ch != "-"]
        aa_out.append((header, "".join(seq[i] for i in keep_indices)))

        nt_seq = nt_by_header.get(header)
        if nt_seq is not None:
            nt_out.append(
                (header, "".join(nt_seq[i * 3:i * 3 + 3] for i in keep_indices))
            )

    return aa_out, nt_out




def drop_empty_columns(aa_content, nt_content):
    """Drop alignment columns nothing occupies, NT codons in lockstep.

    Occupancy counts every record present, so references hold a column open
    under --keep-references and are never trimmed; without that flag they are
    already stripped and only candidates count. Correctness rather than tuning
    -- a column nothing occupies carries no information -- so this is
    unconditional, unlike --localcull.
    """
    if not aa_content:
        return aa_content, nt_content

    rows = [s for _h, s in aa_content]
    length = max(len(s) for s in rows)
    nt_rows = [s for _h, s in nt_content]

    # A rectangular alignment with exactly tripled NT transposes into one uint8
    # block, so occupancy and the rebuild are column slices rather than a
    # per-character scan. Ragged input keeps the original path.
    rectangular = len({len(s) for s in rows}) == 1 and (
        not nt_rows
        or (len({len(s) for s in nt_rows}) == 1 and len(nt_rows[0]) == length * 3)
    )

    if rectangular:
        aa_arr = frombuffer("".join(rows).encode(), dtype=uint8).reshape(
            len(rows), length,
        )
        occupied = (aa_arr != DASH_ORD).any(axis=0)
        if occupied.all():
            return aa_content, nt_content

        keep = flatnonzero(occupied)
        aa_out = [
            (h, row.tobytes().decode())
            for (h, _), row in zip(aa_content, aa_arr[:, keep])
        ]
        if nt_rows:
            nt_arr = frombuffer("".join(nt_rows).encode(), dtype=uint8).reshape(
                len(nt_rows), length * 3,
            )
            nt_idx = (keep[:, None] * 3 + arange(3)).ravel()
            nt_out = [
                (h, row.tobytes().decode())
                for (h, _), row in zip(nt_content, nt_arr[:, nt_idx])
            ]
        else:
            nt_out = []
        return aa_out, nt_out

    keep = [
        j for j in range(length)
        if any(j < len(s) and s[j] != "-" for s in rows)
    ]
    if len(keep) == length:
        return aa_content, nt_content

    aa_out = [
        (h, "".join(s[j] for j in keep if j < len(s))) for h, s in aa_content
    ]
    nt_out = [
        (h, "".join(s[j * 3: j * 3 + 3] for j in keep)) for h, s in nt_content
    ]
    return aa_out, nt_out


def convert_gaps(aa_content, nt_content, internal_char):
    """Convert gaps.

    Args:
    ----
        aa_content (Any): Value for aa content.
        nt_content (Any): Value for nt content.
        internal_char (Any): Value for internal char.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    out_aa = []
    out_nt = []
    coords = {}

    for header, sequence in aa_content:
        start, end = find_index_pair(sequence, "-")
        coords[header] = start * 3, end * 3
        sequence = (
            sequence[:start]
            + sequence[start:end].replace("-", internal_char)
            + sequence[end:]
        )
        out_aa.append((header, sequence))

    for header, sequence in nt_content:
        start, end = coords[header]
        sequence = (
            sequence[:start]
            + sequence[start:end].replace("-", internal_char)
            + sequence[end:]
        )
        out_nt.append((header, sequence))

    return out_aa, out_nt


def kick_ambigs(aa_content, nt_content, kick_ambiguities):
    """Remove ambigs.

    Args:
    ----
        aa_content (Any): Value for aa content.
        nt_content (Any): Value for nt content.
        kick_ambiguities (Any): Value for kick ambiguities.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    aa_out = []
    log = []
    kicks = set()
    for aa_header, aa_line in aa_content:
        if aa_header.endswith("."):
            aa_out.append((aa_header, aa_line))
            continue
        denom = len(aa_line) - aa_line.count("-")
        ambig = aa_line.count("X") / denom if denom else 0.0
        if ambig >= kick_ambiguities:
            log.append(f"{aa_header},{ambig}")
            kicks.add(aa_header)
            continue
        aa_out.append((aa_header, aa_line))

    nt_out = [
        (nt_header, nt_line)
        for nt_header, nt_line in nt_content
        if nt_header.endswith(".") or nt_header not in kicks
    ]

    return aa_out, nt_out, log


def _folds_empty_columns(gene_config):
    """True when the completeness cull also drops the unoccupied columns.

    Both rebuild every sequence, so one pass does for the two. Gap conversion
    sits between them and changes what counts as data, so it rules this out.
    """
    return bool(gene_config.completeness) and gene_config.internal_char is None


@log_worker_errors
def clean_gene(gene_config: GeneConfig, scan: bool = False):
    """Apply a gene's own filters and return what is left of it.

    ``scan`` asks only for who is left. The amino acids decide that, so the
    nucleotide records stand in as bare headers and the column work is
    skipped. Stop codon masking and kept references still read both files.
    """
    logv(f"Doing: {gene_config.gene}", level=2)
    headers_only = (
        scan and not gene_config.stopcodon and not gene_config.keep_references
    )
    try:
        if gene_config.keep_references:
            # Lists: the steps below read each more than once.
            aa_content = list(parse_fasta(str(gene_config.aa_file)))
            nt_content = list(parse_fasta(str(gene_config.nt_file)))
        else:
            aa_content = [
                pair
                for pair in parse_fasta(str(gene_config.aa_file))
                if not pair[0].endswith(".")
            ]
            if headers_only:
                nt_content = [(header, "") for header, _ in aa_content]
            else:
                nt_content = [
                    pair
                    for pair in parse_fasta(str(gene_config.nt_file))
                    if not pair[0].endswith(".")
                ]
    except (ValueError, OSError):
        logerr(f"Error parsing FASTA for gene {gene_config.gene}")
        return None

    if gene_config.stopcodon:
        aa_content, nt_content = stopcodon(aa_content, nt_content, gene_config.is_gfm)

    # Before the rename so dropped copies claim no copy id, and before the
    # isoform collapse so a truncated isoform can't win it.
    aa_content, nt_content = _drop_truncated_isoforms(
        aa_content, nt_content, gene_config.truncated_clusters
    )

    renamed_to_original = {}
    if gene_config.rename:
        aa_content, nt_content, renamed_to_original = rename_taxon(
            aa_content,
            nt_content,
            gene_config.generating_names,
            _SHARED["taxa_to_taxon"],
            gene_config.id_for_rename,
            gene_config.root_taxa,
        )

    to_kick = _SHARED["to_kick"]
    if to_kick:
        aa_content = kick_taxa(
            aa_content, to_kick, gene_config.is_gfm, renamed_to_original
        )
        nt_content = kick_taxa(
            nt_content, to_kick, gene_config.is_gfm, renamed_to_original
        )

    aa_content, nt_content, _isoforms_dropped = pick_best_isoforms(
        aa_content, nt_content,
    )

    if gene_config.localcull:
        aa_content, aa_kicks, cols_to_kick = kick_empty_columns(
            aa_content,
            gene_config.localcull,
            gene_config.minimum_bp,
        )
        nt_content = align_kick_nt(nt_content, cols_to_kick, aa_kicks)

    coverage_kicks = []
    if gene_config.coverage or gene_config.ref_coverage:
        aa_content, coverage_kicks, _keep_cols = coverage_kick_masked(
            aa_content,
            gene_config.coverage,
            min_col_occupancy=0.10,
            exon_counts=gene_config.coverage_exon_counts,
            min_exons=gene_config.coverage_min_exons,
            ref_required=gene_config.ref_coverage,
            ref_values=gene_config.coverage_ref_values,
            exon_curve=gene_config.exon_curve,
        )
        passed_headers = {h for h, _ in aa_content if not h.endswith(".")}
        nt_content = [
            (h, s) for (h, s) in nt_content
            if h.endswith(".") or h in passed_headers
        ]


    ambig_log = []
    if gene_config.kick_ambiguities:
        aa_content, nt_content, ambig_log = kick_ambigs(
            aa_content, nt_content, gene_config.kick_ambiguities
        )

    # Last sequence-removing step is above, so anything emptied by a kick is
    # cleared here. Must precede convert_gaps, which rewrites gaps away from "-".
    deferred = _folds_empty_columns(gene_config)
    if not scan:
        if not deferred:
            aa_content, nt_content = drop_empty_columns(aa_content, nt_content)

        if gene_config.internal_char is not None:
            aa_content, nt_content = convert_gaps(
                aa_content, nt_content, gene_config.internal_char
            )

    processed_folder = gene_config.taxa_folder.joinpath("Processed")

    on_target = Path(processed_folder).joinpath("Target")
    on_target_aa = Path(on_target).joinpath("aa")
    on_target_nt = Path(on_target).joinpath("nt")

    off_target = Path(processed_folder).joinpath("Off_Target")
    off_target_aa = Path(off_target).joinpath("aa")
    off_target_nt = Path(off_target).joinpath("nt")

    aa_target_content = []
    nt_target_content = []
    gene_taxa_present = {}

    column_stats = {}
    candidate_count = 0

    target = _SHARED["target"]
    if not target or gene_config.gene in target:
        if gene_config.generating_names:
            _, _, gene_taxa_present = taxon_present(aa_content)

        # With the empty columns still in, finish_gene counts them afterwards.
        if gene_config.runcolumn_stats and not scan and not deferred:
            column_stats, candidate_count = gene_column_stats(nt_content)

        aa_target_content.extend(aa_content)
        nt_target_content.extend(nt_content)

        aa_path = str(on_target_aa.joinpath(gene_config.aa_file.name))
        nt_path = str(on_target_nt.joinpath(gene_config.nt_file.name))

    else:
        aa_path = str(off_target_aa.joinpath(gene_config.aa_file.name))
        nt_path = str(off_target_nt.joinpath(gene_config.nt_file.name))

    path_to = (aa_path, nt_path)

    taxa_local = get_taxa_local(aa_target_content)

    return GeneResult(
        gene=gene_config.gene,
        taxa_local=taxa_local,
        aa_content=aa_target_content,
        nt_content=nt_target_content,
        path_to=path_to,
        column_stats=column_stats,
        candidate_count=candidate_count,
        gene_taxa_present=gene_taxa_present,
        coverage_kicks=coverage_kicks,
        ambig_log=ambig_log,
        renamed_to_original=renamed_to_original,
    )


def scan_gene(gene_config: GeneConfig) -> GeneScan:
    """Who is left in a gene after its own cleaning; feeds the global culls."""
    result = clean_gene(gene_config, scan=True)
    rows = [seq for _header, seq in result.aa_content]
    has_columns = len({len(seq) for seq in rows}) == 1 and any(
        len(seq) != seq.count("-") for seq in rows
    )
    return GeneScan(
        result.taxa_local, result.gene_taxa_present, result.ambig_log, has_columns
    )


def _fails_global_cull(scan: GeneScan, gene_config: GeneConfig, taxa_global: set):
    """True when the taxa a gene kept already decide it against a global cull.

    Too few taxa for the completeness floor leaves no column, and with no
    column no sequence meets a minimum bp above zero.
    """
    if gene_config.taxacull and kick_gene(
        scan.taxa_local, gene_config.taxacull, taxa_global
    ):
        return True
    return bool(
        gene_config.completeness
        and gene_config.minimum_bp > 0
        and scan.has_columns
        and len(scan.taxa_local)
        < ceil(gene_config.completeness * len(taxa_global))
    )


def _culled_summary(gene, gene_taxa_present, ambig_log) -> GeneSummary:
    """Summary of a gene the global culls removed."""
    return GeneSummary(
        gene, gene_taxa_present, ambig_log,
        False, {}, 0, set(), {}, {}, {}, {}, {}, {}, {}, [], [],
    )


def finish_gene(gene_config: GeneConfig) -> GeneSummary:
    """Clean a gene, apply the global culls, write it and summarise it."""
    result = clean_gene(gene_config)
    gene = result.gene
    aa_content = result.aa_content
    nt_content = result.nt_content
    column_stats = result.column_stats
    candidate_count = result.candidate_count
    taxa_global = _SHARED["taxa_global"]

    # Optional global completeness cull applied to each gene BEFORE concatenation.
    # This cleans the individual gene FASTAs and ensures concat partitions reflect the same columns.
    if gene_config.completeness:
        aa_content, nt_content = apply_global_completeness(
            aa_content=aa_content,
            nt_content=nt_content,
            taxa_global=taxa_global,
            completeness=gene_config.completeness,
            minimum_bp=gene_config.minimum_bp,
            drop_empty=_folds_empty_columns(gene_config),
        )
        if gene_config.runcolumn_stats and nt_content and (
            _folds_empty_columns(gene_config)
            or nt_content is not result.nt_content
        ):
            column_stats, candidate_count = gene_column_stats(nt_content)

    survived = bool(nt_content)
    # Completeness/min-bp culls can drop taxa entirely; recount before taxacull.
    if survived and gene_config.taxacull:
        survived = not kick_gene(
            get_taxa_local(aa_content), gene_config.taxacull, taxa_global
        )

    if not survived:
        return _culled_summary(gene, result.gene_taxa_present, result.ambig_log)

    # Write final per-gene outputs after taxacull (no further kicks).
    aa_path, nt_path = result.path_to
    aa_write = taxon_only(aa_content) if gene_config.rename else aa_content
    nt_write = taxon_only(nt_content) if gene_config.rename else nt_content
    if gene_config.strip_gaps:
        aa_write, nt_write = strip_gap_columns(aa_write, nt_write)
    write_fasta(aa_path, aa_write, gene_config.compress)
    write_fasta(nt_path, nt_write, gene_config.compress)

    renamed_to_original = result.renamed_to_original
    gene_base = gene.split(".")[0]
    taxons_present = set()
    surviving_clusters = {}
    recovered = {}
    recovered_base = {}
    stop_counts = {}
    for header, seq in aa_content:
        _parts = header.split("|")
        taxon = _parts[1]
        taxon = renamed_to_original.get(taxon, taxon)
        taxons_present.add(taxon)

        # Record the cluster this surviving sequence belongs to. The header is
        # gene|ref|taxa|clus_N[_M]; join key mirrors the cluster CSV's
        # (clean_taxa(taxa), gene, cluster_index). _parts[1] holds the final
        # renamed name (rename overwrote the ref field) for the extra column.
        if len(_parts) > 3:
            _base, _iso = _parse_clus_node(_parts[3])
            if _base is not None:
                _cluster_index = _base if _iso is None else f"{_base}_{_iso}"
                surviving_clusters[(_parts[2], gene_base, _cluster_index)] = _parts[1]

        recovered[taxon] = recovered.get(taxon, 0) + 1
        if not _header_is_isoform(header):
            recovered_base[taxon] = recovered_base.get(taxon, 0) + 1
        if "*" in seq:
            stop_counts[taxon] = stop_counts.get(taxon, 0) + 1

    cull_counts = {}
    for header in result.coverage_kicks:
        taxon = header.split("|")[1]
        taxon = renamed_to_original.get(taxon, taxon)
        cull_counts[taxon] = cull_counts.get(taxon, 0) + 1

    taxon_to_taxa = {}
    totals = {}
    if gene_config.count:
        taxon_count, gene_taxon_to_taxa, _ = taxon_present(aa_content)
        for renamed_taxon, taxa_id in gene_taxon_to_taxa.items():
            original = renamed_to_original.get(renamed_taxon, renamed_taxon)
            taxon_to_taxa[original] = taxa_id
        for taxon, count in taxon_count.items():
            original = renamed_to_original.get(taxon, taxon)
            present, bp = totals.get(original, (0, 0))
            totals[original] = (present + count["p"], bp + count["bp"])

    keep = gene_config.keep_content
    return GeneSummary(
        gene, result.gene_taxa_present, result.ambig_log,
        True, column_stats, candidate_count, taxons_present, surviving_clusters,
        recovered, recovered_base, stop_counts, cull_counts, taxon_to_taxa, totals,
        aa_content if keep else [], nt_content if keep else [],
    )


def get_taxa_local(aa_content: list) -> set:
    """Return the set of taxon names from AA FASTA headers."""
    return {header.split("|")[1] for header, _ in aa_content}


def gene_column_stats(nt_content: list) -> tuple[dict, int]:
    """Return per-column statistics and the candidate count for one gene's NT records."""
    column_stats = {}
    candidate_count = 0
    has_ambig = {}
    raw_seqs = []
    for header, sequence in nt_content:
        if not header.endswith("."):
            candidate_count += 1
        raw_seqs.append(sequence)

    # Coverage normalization only: X, ? and N are missing, as Dietz et
    # al. (2023, Methods in Ecology and Evolution 14:543-555) count
    # them. replace is per-character independent, so normalising the
    # whole sequence once matches the per-character form.
    norm_seqs = [
        s.replace("X", "-").replace("?", "-").replace("N", "-") for s in raw_seqs
    ]

    # zip transposes in C but truncates to the shortest input, so it
    # only applies when every record shares a length.
    if raw_seqs and len({len(s) for s in raw_seqs}) == 1:
        col_dict = dict(enumerate(zip(*norm_seqs)))
        # Ambiguity: based on raw char
        for i, raw_col in enumerate(zip(*raw_seqs)):
            if not AMBIG_OK.issuperset(raw_col):
                has_ambig[i] = True
    else:
        col_dict = defaultdict(list)
        for raw, normalized in zip(raw_seqs, norm_seqs):
            for i, char in enumerate(raw):
                col_dict[i].append(normalized[i])
                if not has_ambig.get(i) and char not in AMBIG_OK:
                    has_ambig[i] = True

    for col, chars in col_dict.items():
        char_counts = Counter(chars)
        # Only the top two entries are read below, and the len(...) == 1
        # test still separates "one distinct value" from "more".
        this_most_common = char_counts.most_common(2)
        most_common_inclusive = (
            this_most_common[0][1] if this_most_common else 0
        )

        # Non-gap coverage
        non_gap = len(chars) - chars.count("-")

        # Most common among NON-GAP characters (kept for coverage metrics/compatibility)
        if not this_most_common:
            most_common_AA_count = 0
        elif len(this_most_common) == 1:
            most_common_AA_count = (
                0 if this_most_common[0][0] == "-" else this_most_common[0][1]
            )
        else:
            most_common_AA_count = (
                this_most_common[1][1]
                if this_most_common[0][0] == "-"
                else this_most_common[0][1]
            )

        # Fold U into T over the distinct characters already tallied
        # rather than walking the column a second time.
        pi_counts = {}
        for b, b_count in char_counts.items():
            b2 = "T" if b == "U" else b
            if b2 in NUC_SET:
                pi_counts[b2] = pi_counts.get(b2, 0) + b_count
        is_pi = sum(1 for v in pi_counts.values() if v >= 2) >= 2

        column_stats[col] = (
            len(chars),
            non_gap,
            most_common_inclusive,
            most_common_AA_count,
            has_ambig.get(col, False),
            is_pi,
        )

    return column_stats, candidate_count


def taxon_present(aa_content: list) -> dict:
    """Summarize per-taxon presence and bp totals for a gene.

    Args:
    ----
        aa_content (list): list value for aa content.
    Returns:
    -------
        dict: Tuple containing computed output values.
    """
    taxonc_present = defaultdict({"p": 0, "bp": 0}.copy)
    gene_taxon_to_taxa = {}
    taxa_present = set()
    for header, sequence in aa_content:
        _parts = header.split("|")
        taxa = _parts[2]
        taxon = _parts[1]

        if not header.endswith("."):
            gene_taxon_to_taxa[taxon] = taxa
            taxa_present.add(taxa)

        taxonc_present[taxon]["p"] += 1
        taxonc_present[taxon]["bp"] += (
            len(sequence)
            - sequence.count("-")
            - sequence.count("X")
            - sequence.count("?")
        )

    return taxonc_present, gene_taxon_to_taxa, taxa_present


@log_worker_errors
def scrape_taxa(taxas):
    """Fetch taxa-to-organism mappings from NCBI pages.

    Args:
    ----
        taxas (Any): Value for taxas.
    Returns:
    -------
        Any: Computed result for scrape taxa.
    """
    result = {}
    for taxa in taxas:
        try:
            req = fetch_url(f"https://www.ncbi.nlm.nih.gov/datasets/genome/{taxa}")
            if req is None:
                continue
            soup = BeautifulSoup(req.content, "html.parser")
            title = soup.title.text

            if "genome" not in title:
                continue

            result[taxa] = title.split(" genome")[0]
        except Exception:
            logerr(f"Warning: failed to scrape genome page for {taxa}")
            continue

        if taxa in result:
            continue

        try:
            req = fetch_url(f"https://www.ncbi.nlm.nih.gov/sra/{taxa}[accn]")
            if req is None:
                continue
            soup = BeautifulSoup(req.content, "html.parser")
            for anchor in soup.find("div", {"id": "maincontent"}).find_all("a"):
                if anchor.get("href", "").startswith("/Taxonomy/Browser/wwwtax.cgi?"):
                    result[taxa] = anchor.contents[0]
                    break
        except Exception:
            logerr(f"Warning: failed to scrape SRA page for {taxa}")
            continue

    return json.dumps(result)


def _parse_clus_node(node):
    """Parse a combine-rewritten cluster-id node into (base, isoform_id or None).

    Reconcile's combine step rewrites genome-mode headers so the node
    field is ``clus_N`` (base cluster) or ``clus_N_M`` (isoform M of
    cluster N).  Returns ``(None, None)`` for non-clus nodes so
    non-genome / legacy data passes through cleanly.
    """
    if not node.startswith("clus_"):
        return None, None
    body = node[5:]
    if "_" in body:
        base, iso = body.split("_", 1)
        return base, iso
    return body, None


def _header_is_isoform(header):
    """Return True if the header's node field marks it an isoform."""
    parts = header.split("|")
    if len(parts) <= 3:
        return False
    _, iso = _parse_clus_node(parts[3])
    return iso is not None


def generate_stats(taxon_to_taxa, counter_dict, base_counter_dict, codon_dict, kick_dict, taxons_present):
    """Generate stats.

    Args:
    ----
        taxon_to_taxa (Any): Value for taxon to taxa.
        counter_dict (Any): Count value for counter dict.
        codon_dict (Any): Value for codon dict.
        kick_dict (Any): Value for kick dict.
        taxons_present (Any): Value for taxons present.
    Returns:
    -------
        Any: Computed result for generate stats.
    """
    taxons_present = sorted(taxons_present, key=lambda x: taxon_to_taxa.get(x, x))

    # Custom sorting function
    def custom_sort_key(column_name):
        """Build a sortable key for gene names with numeric suffixes.

        Args:
        ----
            column_name (Any): Value for column name.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        base_name, subclusters = split_gene_subclusters(column_name)
        match = re.match(r"([A-Za-z]+)(\d*)$", base_name)
        if match:
            letters = match.group(1)
            number = int(match.group(2)) if match.group(2) else 0
            subset_key = subclusters if subclusters else (-1,)
            return (letters, number, subset_key, column_name)
        return (base_name, float("inf"), subclusters if subclusters else (-1,), column_name)

    genes_present = sorted(counter_dict.keys(), key=custom_sort_key)
    this_stats = [
        ["Taxa Id", "Organism name"]
        + list(genes_present)
        + ["Gene Count", "Isoform Count", "Stops", "Kicks"]
    ]
    taxon_iso_totals = Counter()
    taxon_gene_totals = Counter()
    gene_totals = Counter()

    for taxon in taxons_present:
        this_line = [taxon_to_taxa.get(taxon, ""), taxon]
        for gene in genes_present:
            val = counter_dict.get(gene, {}).get(taxon, 0)
            base_val = base_counter_dict.get(gene, {}).get(taxon, 0)
            this_line.append(str(val))
            taxon_iso_totals[taxon] += val
            taxon_gene_totals[taxon] += base_val
            gene_totals[gene] += val
        this_stats.append(
            this_line
            + [
                str(taxon_gene_totals[taxon]),
                str(taxon_iso_totals[taxon]),
                str(codon_dict[taxon]),
                str(kick_dict[taxon]),
            ]
        )

    this_stats.append(
        ["", "Total"]
        + [str(gene_totals[gene]) for gene in genes_present]
        + [
            str(sum(taxon_gene_totals.values())),
            str(sum(taxon_iso_totals.values())),
            str(sum(codon_dict.values())),
            str(sum(kick_dict.values())),
        ]
    )

    return this_stats


def makent(gene, aa_path):
    """Build the matching NT filename for a gene AA file."""
    name = gene + ".nt.fa"
    if ".gz" in str(aa_path):
        name += ".gz"
    return name


def _propagate_cluster_csv(search_bases, processed_folder, surviving_clusters, rename, verbose):
    """Propagate combine's ``*_combined_cluster.csv`` into the Processed folder.

    Rows whose cluster's sequence was kicked by finalize are dropped; a row is
    kept only if ``(clean_taxa(taxa), gene, cluster_index)`` is in
    ``surviving_clusters`` (built from the sequences finalize actually wrote).
    When ``rename`` is set, a ``final_name`` column carrying the renamed sequence
    name is appended. Genome-mode only in practice: the CSV only exists then.

    Args:
    ----
        search_bases (list): Bases (orthoset root, input folder) to find the CSV in.
        processed_folder (Path): The run's ``Processed`` output folder.
        surviving_clusters (dict): ``(taxa_id, gene, cluster_index) -> final_name``.
        rename (bool): Whether ``--rename`` is active (controls the extra column).
        verbose (int): Verbosity.
    """
    source = None
    for base in search_bases:
        matches = sorted(Path(base).glob("*_combined_cluster.csv"))
        if matches:
            source = matches[0]
            break
    if source is None:
        return

    kept = []
    with open(source, newline="") as in_fp:
        reader = csv.reader(in_fp)
        try:
            header = next(reader)
        except StopIteration:
            return
        for row in reader:
            if len(row) < 3:
                continue
            key = (clean_taxa(row[0]), row[1].split(".")[0], row[2])
            final_name = surviving_clusters.get(key)
            if final_name is None:
                continue
            kept.append(row + ([final_name] if rename else []))

    dest = Path(processed_folder).joinpath(source.name)
    with open(dest, "w", newline="") as out_fp:
        writer = csv.writer(out_fp)
        writer.writerow(header + (["final_name"] if rename else []))
        writer.writerows(kept)
    logv(f"Wrote filtered cluster CSV: {dest}", 0)


def process_folder(args, input_path):
    """Process folder.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        input_path (Any): Input path.
    Returns:
    -------
        Any: Computed result for process folder.
    """
    taxa_folder = Path(input_path)
    basename = os.path.basename(taxa_folder)
    no_suffix = basename.split(".")[0]
    print(f"Processing: {basename}")

    # Search bases: orthoset-nested run_root (for pipeline outputs) first, then
    # the input folder itself (for hand-curated final folders that don't nest
    # under <orthoset>/).  Output goes alongside whichever base matched.
    search_bases = []
    if args.orthoset:
        search_bases.append(Path(run_root(input_path, args.orthoset)))
    if taxa_folder not in search_bases:
        search_bases.append(taxa_folder)

    aa_folder = None
    nt_folder = None
    orthoset_root = None
    sealed_inputs = []
    for base in search_bases:
        for pos_aa, pos_nt in [
            (os.path.join("merge", "aa"), os.path.join("merge", "nt")),
            (os.path.join("align", "aa"), os.path.join("align", "nt")),
            ("aa", "nt"),
            ("aa_merged", "nt_merged"),
        ]:
            stage_root = base.joinpath(pos_aa).parent
            if is_sealed(stage_root):
                sealed_inputs.append(stage_root)
                ensure_available(stage_root)
            if base.joinpath(pos_aa).exists() and base.joinpath(pos_nt).exists():
                aa_folder = base.joinpath(pos_aa)
                nt_folder = base.joinpath(pos_nt)
                orthoset_root = base
                break
        if aa_folder is not None:
            break

    if aa_folder is None:
        logerr(f"No aa/nt folder pair found for {basename} under {[str(b) for b in search_bases]}. Please make sure Merge (or a prior stage) has run for this taxa.")
        for stage_root in sealed_inputs:
            seal(stage_root, True)
        return

    logv("Grabbing necessary files and directories")
    processed_folder = orthoset_root.joinpath("Processed")
    rmtree(processed_folder, ignore_errors=True)
    processed_folder.mkdir(exist_ok=True)

    on_target = Path(processed_folder).joinpath("Target")
    on_target_aa = Path(on_target).joinpath("aa")
    on_target_nt = Path(on_target).joinpath("nt")

    off_target = Path(processed_folder).joinpath("Off_Target")
    off_target_aa = Path(off_target).joinpath("aa")
    off_target_nt = Path(off_target).joinpath("nt")

    for dir in [
        on_target,
        on_target_aa,
        on_target_nt,
        off_target,
        off_target_aa,
        off_target_nt,
    ]:
        dir.mkdir(exist_ok=True)

    to_kick = set()
    if args.kick:
        with open(args.kick, encoding="utf-8-sig") as fp:
            for line in fp:
                to_kick.add(line.strip().lower())

    target = set()
    if args.target_file:
        with open(args.target_file, encoding="utf-8-sig") as fp:
            for line in fp:
                target.add(line.strip())

    taxa_to_taxon = {}
    names_taxon_to_taxa = {}
    generate_names = False
    warn_blank = False
    if args.names_csv and os.path.exists(taxa_folder.joinpath(args.names_csv)):
        with open(taxa_folder.joinpath(args.names_csv), encoding="utf-8-sig") as fp:
            for line in fp:
                if line != "\n":
                    parse = line.strip().split(",")

                    id = parse[0]
                    name = parse[1]

                    if not name and id:
                        name = id
                        warn_blank = True

                    taxa_to_taxon[id] = name
                    names_taxon_to_taxa[name] = id
    else:
        generate_names = True

    if generate_names or warn_blank:
        logv("No/Blank Names.csv file found. Will continue and use ID for name. Edit names.csv to provide alternate names.", level=0)

    # Per-gene exon counts (from combine's cluster CSV) drive the exon-aware
    # easing of the --coverage kick. Empty for non-genome runs -> flat coverage.
    logv("Loading cluster exon counts for coverage kick", level=1)
    cluster_exon_counts, truncated_all, cluster_ref_cov = _load_cluster_metadata(
        search_bases)
    if args.ref_coverage and not cluster_ref_cov:
        logerr(
            "WARNING: --ref-coverage needs a *_combined_cluster.csv; none was "
            "found, so the reference-coverage filter will not run."
        )
    # Dropped in clean_gene and skipped by the copy-id pass below.
    # On by default; --keep-truncated drops nothing.
    truncated_clusters = (
        {} if getattr(args, "keep_truncated", False) else truncated_all
    )

    id_generation = None
    if args.gene_finding_mode in {"multi", "exonfinder", "prokka"}:
        logv("Generating copy IDs for isoforms.", level=0)
        id_generation = generate_copy_ids(aa_folder, truncated_clusters)

    column_completeness = to_percent(args.completeness)
    taxacull = to_percent(args.taxacull)

    configs = []
    for aa_file in aa_folder.glob("*.fa*"):
        gene = gene_name_from_fasta_filename(aa_file.name)
        nt_file = nt_folder.joinpath(makent(gene, aa_file))
        coverage = args.coverage
        if coverage:
            coverage /= 100
        ref_coverage = args.ref_coverage
        if ref_coverage:
            ref_coverage /= 100
        this_config = GeneConfig(
            gene=gene,
            localcull=to_percent(args.localcull),
            kick_ambiguities=to_percent(args.kick_ambiguities),
            coverage=coverage,
            minimum_bp=args.min_bp,
            stopcodon=args.stopcodon,
            rename=args.rename,
            taxa_folder=orthoset_root,
            aa_file=aa_file,
            nt_file=nt_file,
            verbose=args.verbose,
            generating_names=generate_names,
            keep_references=args.keep_references,
            compress=args.compress,
            internal_char=args.replace_internals,
            runcolumn_stats=args.column_stats,
            root_taxa=args.root,
            id_for_rename=(id_generation[gene] if id_generation is not None else None),
            is_gfm=(args.gene_finding_mode == "multi"),
            coverage_exon_counts=cluster_exon_counts.get(gene.split(".")[0]),
            coverage_min_exons=_CLUSTER_MIN_EXONS,
            ref_coverage=ref_coverage,
            coverage_ref_values=cluster_ref_cov.get(gene.split(".")[0]),
            exon_curve=args.exon_curve,
            truncated_clusters=truncated_clusters.get(gene.split(".")[0]),
            completeness=column_completeness,
            taxacull=taxacull,
            strip_gaps=args.strip_gaps,
            count=args.count,
            keep_content=bool(args.concat or args.append),
        )

        configs.append(this_config)

    shared = {
        "to_kick": to_kick,
        "taxa_to_taxon": taxa_to_taxon,
        "target": target,
        "taxa_global": None,
    }

    def _run(func, jobs):
        if args.processes > 1:
            with Pool(
                args.processes, initializer=_init_worker, initargs=(shared,)
            ) as pool:
                return pool.map(func, jobs, chunksize=1)
        _init_worker(shared)
        return [func(config) for config in jobs]

    logv(f"Processing {len(configs)} genes with {args.processes} processes", level=1)
    if column_completeness or taxacull:
        # A global cull needs every gene's surviving taxa before any gene is final.
        scans = _run(scan_gene, configs)
        taxa_global = set().union(*(scan.taxa_local for scan in scans))
        shared["taxa_global"] = taxa_global
        # Genes the scan already rules out are not read a second time.
        summaries = [
            _culled_summary(config.gene, scan.gene_taxa_present, scan.ambig_log)
            if _fails_global_cull(scan, config, taxa_global)
            else None
            for config, scan in zip(configs, scans)
        ]
        del scans
        finished = iter(
            _run(
                finish_gene,
                [c for c, summary in zip(configs, summaries) if summary is None],
            )
        )
        summaries = [
            next(finished) if summary is None else summary for summary in summaries
        ]
    else:
        summaries = _run(finish_gene, configs)

    to_scrape = set()
    if generate_names:
        for summary in summaries:
            to_scrape.update(summary.gene_taxa_present)

    if generate_names:
        to_scrape = list(to_scrape)
        scrape = {}
        if args.scrape:
            logv("Attempting to scrape names.csv")

            per_thread = ceil(len(to_scrape) / args.processes)
            scrape_args = [
                to_scrape[i : i + per_thread]
                for i in range(0, len(to_scrape), per_thread)
            ]

            if args.processes > 1:
                with Pool(args.processes) as pool:
                    scrape_components = pool.map(scrape_taxa, scrape_args)
            else:
                scrape_components = [scrape_taxa(i) for i in scrape_args]

            for component in scrape_components:
                scrape.update(json.loads(component))

        _organism_name_table = str.maketrans(
            {" ": "_", "\t": "_", "[": "{", "]": "}", "(": "{", ")": "}",
             "*": "", ",": "", ":": "", ";": ""}
        )
        with open(taxa_folder.joinpath("names.csv"), "w") as fp:
            writer = csv.writer(fp)
            for taxa in to_scrape:
                organism_name = (
                    scrape.get(taxa, "" if args.scrape else taxa)
                    .strip()
                    .translate(_organism_name_table)
                )
                writer.writerow([taxa, organism_name])

    sequences = {"aa": defaultdict(dict), "nt": defaultdict(dict)}
    gene_lengths = defaultdict(dict)
    total = defaultdict({"p": 0, "bp": 0}.copy)
    taxon_to_taxa = {}

    positions = None
    keep_offsets = None
    if set(str(args.position)) != {"1", "2", "3"}:
        positions = [i for i in range(3) if str(i + 1) not in set(str(args.position))]
        # Complement of `positions`, ascending: the within-codon offsets kept.
        keep_offsets = [i for i in range(3) if i not in positions]

    # --- column classification counters (per run) ---
    total_lax = 0
    total_strict = 0
    total_inform = 0
    total_inform_lax = 0

    total_above_50 = 0
    total_above_75 = 0

    # UNambiguous: informative AND no ambiguities (matches paper spec)
    total_unambiguous_inform = 0
    total_unambiguous_lax = 0

    # Totals requested
    total_usco = 0  # genes that are single-copy (present taxa only)
    total_strict_usco = 0  # single-copy AND present in all taxa_global
    total_clean_len = 0  # columns with no ambiguities and global-max coverage

    column_stats_res = []

    taxaculls = Counter()
    gene_recovered = defaultdict(dict)
    gene_recovered_base = defaultdict(dict)  # non-isoform counts only
    gene_cluster_with_codons = Counter()
    taxons_present = set()
    # (taxa_id, gene, cluster_index) -> final (renamed) sequence name, for every
    # sequence finalize actually writes; used to filter combine's cluster CSV.
    surviving_clusters = {}

    ambig_global = []

    # -app: every surviving sequence, gap-stripped, in one file per type.
    # Inverse of --concat, which lays genes side by side per taxon. Streamed in
    # the gene loop so peak memory holds no second copy of the dataset.
    append_handles = {}
    if args.append:
        for _type in ("aa", "nt"):
            append_handles[_type] = open(
                processed_folder.joinpath(f"{no_suffix}_appended.{_type}.fa"),
                "w", encoding="UTF-8",
            )

    max_candidate_count = max(
        (summary.candidate_count for summary in summaries if summary.survived),
        default=0,
    )
    for i, summary in enumerate(summaries):
        summaries[i] = None
        ambig_global.extend(summary.ambig_log)
        if not summary.survived:
            continue

        gene = summary.gene
        column_stats = summary.column_stats
        aa_content = summary.aa_content
        nt_content = summary.nt_content

        if append_handles:
            aa_write = taxon_only(aa_content) if args.rename else aa_content
            nt_write = taxon_only(nt_content) if args.rename else nt_content
            aa_bare, nt_bare = strip_gap_columns(aa_write, nt_write)
            for _header, _seq in aa_bare:
                append_handles["aa"].write(f">{_header}\n{_seq}\n")
            for _header, _seq in nt_bare:
                append_handles["nt"].write(f">{_header}\n{_seq}\n")

        taxons_present.update(summary.taxons_present)
        surviving_clusters.update(summary.surviving_clusters)
        if summary.recovered:
            gene_recovered[gene].update(summary.recovered)
        if summary.recovered_base:
            gene_recovered_base[gene].update(summary.recovered_base)
        gene_cluster_with_codons.update(summary.stop_counts)
        taxaculls.update(summary.cull_counts)

        # --- per-gene tallies (classification) ---
        this_lax = 0
        this_strict = 0
        this_inform = 0
        this_inform_lax = 0

        this_above_50 = 0
        this_above_75 = 0

        # UNambiguous: informative AND no ambiguities (matches paper spec)
        this_unambiguous_inform = 0
        this_unambiguous_lax = 0

        # Per-gene clean alignment length (GLOBAL): no ambiguities and global-max coverage
        gene_clean_len = 0

        for col_i, (
            total_count,  # len(chars) for this column
            non_gap,  # number of non-gap chars at this column
            most_common_inclusive,  # top char count including gaps
            most_common_AA_count,  # top non-gap base count
            has_ambig,  # True if any non-ATCG (per raw char rule)
            is_pi,
        ) in column_stats.items():
            position_relative_to_triplet = col_i % 3
            if positions and position_relative_to_triplet in positions:
                continue

            data_percent = non_gap / total_count if total_count > 0 else 0
            if data_percent >= 0.5:
                this_above_50 += 1
            if data_percent >= 0.75:
                this_above_75 += 1

            # Strict coverage = global max
            if non_gap >= max_candidate_count:
                this_strict += 1
                # Strict informative: inclusive variability vs global max
                if is_pi:
                    this_inform += 1
                    # UNambiguous informative (strict): require NO ambiguity
                    if not has_ambig:
                        this_unambiguous_inform += 1

            # Lax coverage = >= 3 non-gap present
            if non_gap >= 3:
                # Lax informative: variability among NON-GAP bases
                if is_pi:
                    this_inform_lax += 1
                    # UNambiguous lax informative: require NO ambiguity
                    if not has_ambig:
                        this_unambiguous_lax += 1

                this_lax += 1

            # CLEAN (GLOBAL): no ambiguities AND meets global max coverage
            if (not has_ambig) and (non_gap >= max_candidate_count):
                gene_clean_len += 1

        is_strict_usco = this_strict >= 1

        # --- accumulate run totals ---
        total_lax += this_lax
        total_strict += this_strict
        total_inform += this_inform
        total_inform_lax += this_inform_lax
        total_unambiguous_inform += this_unambiguous_inform
        total_unambiguous_lax += this_unambiguous_lax
        total_clean_len += gene_clean_len
        total_usco += 1
        total_strict_usco += int(is_strict_usco)
        total_above_50 += this_above_50
        total_above_75 += this_above_75

        # Per-gene CSV row
        if column_stats:
            column_stats_res.append(
                (
                    gene,
                    f"{gene},{this_lax},{this_strict},{this_inform},{this_inform_lax},{this_unambiguous_inform},{this_unambiguous_lax},{1},{int(is_strict_usco)},{gene_clean_len},{this_above_50},{this_above_75}",
                )
            )

        taxon_to_taxa.update(summary.taxon_to_taxa)
        for original, (present, bp) in summary.totals.items():
            total[original]["p"] += present
            total[original]["bp"] += bp

        if args.concat:
            this_gene_global_length = 0
            for i, (header, sequence) in enumerate(aa_content):
                if i == 0:
                    this_gene_global_length = len(sequence)
                    gene_lengths["aa"][gene] = this_gene_global_length

                taxon = header.split("|")[1]
                sequences["aa"][gene][taxon] = sequence

            for i, (header, sequence) in enumerate(nt_content):
                if positions:
                    # Emit the kept codon offsets directly instead of expanding
                    # the sequence into a per-character list, blanking entries
                    # and re-joining (that materialised one list element per
                    # base for every sequence).
                    sequence = "".join(
                        sequence[ai + t]
                        for ai in range(0, len(sequence), 3)
                        for t in keep_offsets
                    )

                if i == 0:
                    this_gene_global_length = len(sequence)
                    gene_lengths["nt"][gene] = this_gene_global_length

                taxon = header.split("|")[1]
                sequences["nt"][gene][taxon] = sequence

    for _handle in append_handles.values():
        _handle.close()

    if args.concat:
        for type_ in ["aa", "nt"]:
            log = {}
            genes_in_order = list(sequences[type_])

            # Charset ranges: a cheap pass over gene lengths, no sequence data.
            end = 0
            for gene_i, gene in enumerate(genes_in_order):
                if gene_i == 0:
                    start = 1
                    end = gene_lengths[type_][gene]
                else:
                    start = end + 1
                    end = start + (gene_lengths[type_][gene] - 1)
                log[gene] = (start, end)

            # One shared gap string per gene. This used to allocate a fresh
            # "-" * gene_length for every taxon missing from every gene, i.e.
            # up to genes x taxa full-length allocations.
            gap_for_gene = {
                gene: "-" * gene_lengths[type_][gene] for gene in genes_in_order
            }

            output_fas = processed_folder.joinpath(no_suffix + f".{type_}.fas")
            output_nex = processed_folder.joinpath(no_suffix + f".{type_}.nex")

            # Matches the old sorted(taxa_sequences_global.keys()), which was
            # only populated from inside the gene loop -- so no genes means no
            # rows, rather than a file of empty records.
            taxa_present = sorted(set().union(*sequences[type_].values()))

            # Stream each row straight to disk. Previously every row was
            # accumulated into a list (a second full index of the alignment),
            # joined into one multi-MB string, and then copied again by the
            # trailing + "\n" -- so peak memory held the whole supermatrix
            # plus two copies of the widest row.
            with open(output_fas, "w", encoding="UTF-8") as fp:
                for taxa in taxa_present:
                    fp.write(">" + taxa + "\n")
                    for gene in genes_in_order:
                        seq = sequences[type_][gene].get(taxa)
                        fp.write(gap_for_gene[gene] if seq is None else seq)
                    fp.write("\n")

            with open(output_nex, "w", encoding="UTF-8") as fp:
                fp.write("#nexus\nbegin sets;\n")
                for gene, (start, end) in log.items():
                    fp.write(f"CHARSET {gene} = {start}-{end} ;\n")

                fp.write("end;\n")

            # Release this half before building the other one; aa and nt were
            # both held in memory until the end of the run.
            sequences[type_].clear()
            gap_for_gene.clear()

    if args.rename and id_generation is not None and not generate_names:
        ors_stats = generate_stats(
            names_taxon_to_taxa,
            gene_recovered,
            gene_recovered_base,
            gene_cluster_with_codons,
            taxaculls,
            taxons_present,
        )

        # Named after the folder so several runs' stats stay distinguishable.
        excel_path = str(processed_folder.joinpath(f"{basename}_CopyStats.xlsx"))

        # Create a new workbook and worksheet
        wb = Workbook()
        ws = wb.active

        # Define color fills
        colors = {
            "red": PatternFill(
                start_color="F22E2E", end_color="F22E2E", fill_type="solid"
            ),
            "yellow": PatternFill(
                start_color="F2DC18", end_color="F2DC18", fill_type="solid"
            ),
            "green": PatternFill(
                start_color="51FF6B", end_color="51FF6B", fill_type="solid"
            ),
            "purple": PatternFill(
                start_color="AD30D6", end_color="AD30D6", fill_type="solid"
            ),
            "blue": PatternFill(
                start_color="2E84E6", end_color="2E84E6", fill_type="solid"
            ),
        }

        # Write ors_stats data to the worksheet and apply formatting
        num_rows = len(ors_stats)
        num_cols = len(ors_stats[0]) if ors_stats else 0  # Get number of columns

        for row_idx, row in enumerate(ors_stats, start=1):
            for col_idx, value in enumerate(row, start=1):
                cell = ws.cell(row=row_idx, column=col_idx, value=value)

                # Apply conditional formatting (excluding first/last row and first two columns)
                if 2 <= row_idx < num_rows and 2 <= col_idx < num_cols - 2:
                    try:
                        value = float(value)  # Convert to float if possible
                        if value >= 50:
                            cell.fill = colors["red"]
                        elif value >= 16:
                            cell.fill = colors["yellow"]
                        elif value >= 6:
                            cell.fill = colors["green"]
                        elif value >= 2:
                            cell.fill = colors["purple"]
                        elif value >= 1:
                            cell.fill = colors["blue"]
                    except (ValueError, TypeError):
                        pass  # Skip if not a number

        # Save the workbook
        wb.save(excel_path)
        wb.close()

    if column_stats_res:
        column_stats_res.sort(key=lambda x: x[0], reverse=True)
        # Header reflects UNambiguous semantics + requested totals
        column_stats_res = [
            "Gene,Lax,Strict,Informative,Lax Informative,Unambiguous Informative,Unambiguous Lax Informative,USCOs,Strict USCOs,Clean Alignment Length,Columns Above 50% Data,Columns Above 75% Data"
        ] + [i[1] for i in column_stats_res]

        # Append totals in the same column order
        column_stats_res.append(
            f"Total,{total_lax},{total_strict},{total_inform},{total_inform_lax},{total_unambiguous_inform},{total_unambiguous_lax},{total_usco},{total_strict_usco},{total_clean_len},{total_above_50},{total_above_75}"
        )

        with open(
            processed_folder.joinpath(f"ColumnStats_{basename}.csv"), "w"
        ) as fwcsv:
            fwcsv.write("\n".join(column_stats_res))

    if ambig_global:
        with open(
            processed_folder.joinpath(f"Ambiguities_{basename}.csv"), "w"
        ) as fwcsv:
            fwcsv.write("Kicked Header,Ambiguity Percentage\n")
            fwcsv.write("\n".join(ambig_global))

    if args.count:
        out = ["ID,Organism name,Present,Total AA"]

        for taxon, total_taxa in total.items():
            out.append(
                f"{taxon_to_taxa.get(taxon, '')},{taxon},{total_taxa['p']},{total_taxa['bp']}"
            )

        with open(
            processed_folder.joinpath(f"TaxaPresent_{basename}.csv"), "w"
        ) as fp:
            fp.write("\n".join(out))

    _propagate_cluster_csv(
        search_bases, processed_folder, surviving_clusters, args.rename, args.verbose
    )

    for stage_root in sealed_inputs:
        seal(stage_root, True)

    log_step("Done!", lap=True)


def main(args):
    """Run the finalize entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    if not all(os.path.exists(i) for i in args.INPUT):
        logv("ERROR: All folders passed as argument must exists.", level=0)
        return False
    for input_path in args.INPUT:
        reset_elapsed()  # taxa boundary
        set_taxa_log(input_path, args)
        process_folder(args, input_path)
    if len(args.INPUT) > 1 or not args.verbose:
        log_step("", "overall.", module=True, level=0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre finalize"
    raise Exception(
        msg,
    )
