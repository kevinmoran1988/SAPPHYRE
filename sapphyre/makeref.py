"""makeref - Build reference ortholog sets from FASTA/SQLite inputs.

Handles ingestion, alignment, culling, deviation filtering, splice-overlap
merging, and Diamond DB construction for downstream phylogenomic pipelines.
"""

from __future__ import annotations

import os
import re
import sqlite3
import subprocess
import traceback
from collections import Counter, defaultdict, namedtuple
from itertools import combinations
from math import ceil, floor as math_floor
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import copyfile, copyfileobj, rmtree
from statistics import median
from tempfile import NamedTemporaryFile
from json import dumps

import numpy as np
import pyfamsa
import wrap_rocks
import xxhash
from Bio import SeqIO
from isal import igzip as isal_gzip
from msgspec import DecodeError, json
from sapphyre_tools import (
    blosum62_distance,
    constrained_distance,
    find_index_pair,
    get_overlap,
)

from .utils.core import get_temp_dir, printv
from .utils.parsers import parse_fasta, write_fasta
from .utils.timekeeper import KeeperMode, TimeKeeper

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

VALID_CHARACTERS = set("STJGNWMERFVPYBKIQCZLOD.HXA*")

# Deviation filter defaults
FULLSEQ_IQR_COEFFICIENT = 2.0
FULLSEQ_CUTOFF_FLOOR = 0.03
FULLSEQ_REPEATS = 2
HALFSEQ_IQR_COEFFICIENT = 2.0
HALFSEQ_CUTOFF_FLOOR = 0.05
HALFSEQ_REPEATS = 1
MIN_AA = 15

# Splice defaults
DEFAULT_ALLOWED_ADJACENCY = 3
DEFAULT_MAXIMUM_OVERLAP = 0.5

# Isoform handling defaults
ISOFORM_IDENTITY_THRESHOLD = 0.95
ISOFORM_CONTAINMENT_FRACTION = 0.80
MULTICOPY_OVERLAP_THRESHOLD = 0.80  # min reciprocal overlap to consider copies "same region"

SQLITE_EXTENSIONS = {"sql", "sqlite", "sqlite3", "db", "db3", "s3db", "sl3"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fa.gz", ".fasta.gz"}

# ---------------------------------------------------------------------------
# Named tuples / data carriers
# ---------------------------------------------------------------------------

AlnArgs = namedtuple(
    "AlnArgs",
    [
        "gene",
        "raw_path",
        "aln_path",
        "trimmed_path",
        "nt_trimmed_path",
        "cleaned_path",
        "cleaned_nt_path",
        "align_method",
        "align_threads",
        "overwrite",
        "verbosity",
        "do_cull",
        "do_internal",
        "cull_percent",
        "cull_internal",
        "has_nt",
        "no_halves",
        "skip_deviation_filter",
        "skip_violation_filter",
        "realign",
        "debug_halves",
        "skip_splice",
        "compress",
    ],
)

# ---------------------------------------------------------------------------
# Core data classes
# ---------------------------------------------------------------------------


class AlignedRecord:
    """A single aligned sequence with cached boundary indices."""

    __slots__ = (
        "header",
        "raw_header",
        "seq",
        "start",
        "end",
        "distances",
        "mean",
        "all_mean",
        "half",
        "gene",
        "first_start",
        "first_end",
        "second_start",
        "second_end",
        "fail",
    )

    def __init__(self, header: str, seq: str, gene: str):
        self.header = header
        self.raw_header = header
        self.seq = seq
        self.gene = gene
        self.distances: list = []
        self.mean = None
        self.all_mean = None
        self.fail = None
        self._compute_indices()

    def _compute_indices(self):
        """(Re)compute alignment boundary indices from current seq."""
        self.start, self.end = find_index_pair(self.seq, "-")
        self.half = len(self.seq) // 2
        self.first_start, self.first_end = find_index_pair(
            self.seq[: self.half], "-"
        )
        s_start, s_end = find_index_pair(self.seq[self.half : self.end], "-")
        self.second_start = s_start + self.half
        self.second_end = s_end + self.half

    def remake_indices(self):
        self._compute_indices()


class Sequence:
    """An input sequence (AA + optional NT) with taxon/gene metadata."""

    __slots__ = ("raw_head", "header", "aa_sequence", "nt_sequence", "taxon", "gene")

    def __init__(
        self,
        raw_head: str | None,
        header: str,
        aa_sequence: str,
        nt_sequence: str | None,
        taxon: str,
        gene: str,
    ):
        self.raw_head = raw_head
        self.header = header
        self.aa_sequence = aa_sequence.replace("-", "").upper().replace("U", "X")
        self.nt_sequence = (
            nt_sequence if nt_sequence is None else nt_sequence.replace("-", "").upper()
        )
        invalid = set(self.aa_sequence) - VALID_CHARACTERS
        if invalid:
            raise ValueError(f"Invalid characters in sequence {header}: {invalid}")
        self.taxon = taxon
        self.gene = gene

    def raw_seq(self) -> str:
        """Return the unaligned AA sequence (gaps already removed at init)."""
        return self.aa_sequence

    def to_tuple(self) -> tuple[str, str]:
        return self.header, self.aa_sequence

    def seq_with_regen_data(self, nt: bool = False) -> tuple[str, str]:
        """Return (header_with_metadata, sequence) for raw file output."""
        sequence = self.nt_sequence if nt else self.aa_sequence
        if self.raw_head:
            return self.raw_head, sequence
        meta_header = (
            f'{self.header} {{"organism_name": "{self.taxon}", '
            f'"pub_og_id": "{self.gene}"}}'
        )
        return meta_header, sequence

    def __str__(self) -> str:
        return f">{self.header}\n{self.aa_sequence}\n"


class SequenceSet:
    """Collection of Sequence objects grouped by gene, with optional aligned state."""

    def __init__(self, name: str):
        self.name = name
        self.sequences: list[Sequence] = []
        self.aligned_sequences: dict[str, list[Sequence]] = {}
        self.has_aligned = False
        self.has_nt = False

    def add_sequence(self, seq: Sequence):
        if not self.has_nt and seq.nt_sequence:
            self.has_nt = True
        self.sequences.append(seq)

    def get_taxon_present(self) -> set[str]:
        return {s.taxon for s in self.sequences}

    def get_gene_taxon_count(self) -> Counter:
        data: dict[str, set] = defaultdict(set)
        for seq in self.sequences:
            data[seq.taxon].add(seq.gene)
        return Counter({taxon: len(genes) for taxon, genes in data.items()})

    def kick_dupes(self, headers: set[str]):
        self.sequences = [s for s in self.sequences if s.header not in headers]

    def get_taxon_in_set(self) -> list[str]:
        return list({s.taxon for s in self.sequences})

    def get_genes(self) -> list[str]:
        return list({s.gene for s in self.sequences})

    def get_gene_dict(self, raw: bool = False) -> dict[str, list]:
        data: dict[str, list] = {}
        for seq in self.sequences:
            data.setdefault(seq.gene, []).append(seq if raw else str(seq))
        return data

    def _flat_sequences(self) -> list[Sequence]:
        """Return aligned sequences (flattened) if available, else raw sequences."""
        if self.has_aligned:
            return [s for batch in self.aligned_sequences.values() for s in batch]
        return self.sequences

    def get_core_sequences(self) -> dict:
        core: dict = {}
        for seq in self._flat_sequences():
            aa = seq.raw_seq() if self.has_aligned else seq.aa_sequence
            entry = core.setdefault(seq.gene, {"aa": [], "nt": []})
            entry["aa"].append((seq.taxon, seq.header, aa))
            if seq.nt_sequence:
                entry["nt"].append((seq.taxon, seq.header, seq.nt_sequence))
        return core

    def get_diamond_data(self) -> tuple[str, dict]:
        parts = []
        target_to_taxon = {}
        for seq in self._flat_sequences():
            aa = seq.raw_seq() if self.has_aligned else seq.aa_sequence
            key = f"{seq.gene}|{seq.header}"
            parts.append(f">{key}\n{aa}\n")
            target_to_taxon[key] = (seq.gene, seq.taxon, len(aa))
        return "".join(parts), target_to_taxon

    def absorb(self, other: SequenceSet):
        """Merge another SequenceSet into this one."""
        if other.has_aligned:
            self.has_aligned = True
        if other.has_nt:
            self.has_nt = True
        self.sequences.extend(other.sequences)
        self.aligned_sequences.update(other.aligned_sequences)

    def separate(self, n_subsets: int) -> list[tuple[SequenceSet, list[str]]]:
        """Split into *n_subsets* by gene."""
        genes = self.get_genes()
        per = ceil(len(genes) / n_subsets)
        by_gene = self.get_gene_dict(raw=True)
        subsets = []
        for i in range(n_subsets):
            chunk = genes[per * i : per * (i + 1)]
            sub = SequenceSet(f"{self.name}_{i}")
            sub.sequences = [s for g in chunk for s in by_gene.get(g, [])]
            sub.has_nt = self.has_nt
            sub.has_aligned = self.has_aligned
            subsets.append((sub, chunk))
        return subsets

    def __str__(self) -> str:
        return "".join(map(str, self.sequences))


# ---------------------------------------------------------------------------
# Alignment helpers
# ---------------------------------------------------------------------------


def _run_aligner(method: str, input_path, output_path, threads: int = 1):
    """Run an external aligner via subprocess (with error checking)."""
    if method == "clustal":
        result = subprocess.run(
            [
                "clustalo", "-i", str(input_path), "-o", str(output_path),
                f"--threads={threads}", "--force",
            ],
            check=True,
        )
        if result.returncode != 0:
            print(f"Warning: Alignment tool failed with code {result.returncode} for {input_path}")
    elif method == "mafft":
        with open(output_path, "w") as out_fh:
            result = subprocess.run(
                [
                    "mafft", "--quiet", "--anysymbol", "--legacygappenalty",
                    "--thread", str(threads), str(input_path),
                ],
                stdout=out_fh,
                check=True,
            )
            if result.returncode != 0:
                print(f"Warning: Alignment tool failed with code {result.returncode} for {input_path}")
    else:
        raise ValueError(f"Unknown align method: {method}")


# ---------------------------------------------------------------------------
# Column / cull operations
# ---------------------------------------------------------------------------


def internal_cull(
    records: list[AlignedRecord], cull_internal: float, has_nt: bool
) -> tuple[dict, list[AlignedRecord]]:
    """Remove highly-gapped internal columns (gap fraction > cull_internal)."""
    msa_length = len(records[0].seq)
    n = len(records)

    # Positions to KEEP: those where gap fraction does NOT exceed the threshold
    keep_positions = {
        i
        for i in range(msa_length)
        if sum(r.seq[i] == "-" for r in records) / n <= cull_internal
    }

    cull_result: dict = {}
    out = []
    for rec in records:
        if has_nt:
            actual_i = 0
            nt_culls: set[int] = set()
            for i, let in enumerate(rec.seq[rec.start : rec.end], rec.start):
                if let == "-":
                    continue
                if i not in keep_positions:
                    nt_culls.add(actual_i * 3)
                actual_i += 1
            cull_result[rec.header] = nt_culls

        rec.seq = "".join(rec.seq[i] for i in range(msa_length) if i in keep_positions)
        rec.remake_indices()
        out.append(rec)

    return cull_result, out


def cull(
    records: list[AlignedRecord], percent: float, has_nt: bool
) -> tuple[dict, list[AlignedRecord]]:
    """Trim alignment edges to columns with >= *percent* occupancy."""
    if not records:
        return {}, []

    msa_length = len(records[0].seq)
    n = len(records)

    cull_start = 0
    for i in range(msa_length):
        if sum(r.seq[i] != "-" for r in records) / n >= percent:
            cull_start = i
            break
    else:
        # No column meets the threshold
        return {}, []

    cull_end = msa_length
    for i in range(msa_length - 1, cull_start - 1, -1):
        if sum(r.seq[i] != "-" for r in records) / n >= percent:
            cull_end = i + 1
            break

    cull_result: dict = {}
    out = []
    for rec in records:
        trimmed = rec.seq[cull_start:cull_end]
        if cull_start >= cull_end or not any(c != "-" for c in trimmed):
            continue
        new_rec = AlignedRecord(rec.header, trimmed, rec.gene)
        if has_nt:
            left_flank = rec.seq[:cull_start]
            right_flank = rec.seq[cull_end:]
            cull_result[rec.header] = (
                len(left_flank) - left_flank.count("-"),
                len(right_flank) - right_flank.count("-"),
            )
        out.append(new_rec)

    return cull_result, out


def delete_empty_columns(
    references: list[AlignedRecord], verbose: bool = False, gene_file: str = ""
) -> list[int]:
    """Remove all-gap columns from alignment, return kept positions.

    WARNING: mutates records in place. Records with mismatched length are
    removed from the list to avoid downstream corruption.
    """
    if not references:
        return []
    seq_len = len(references[0].seq)
    to_keep = [i for i in range(seq_len) if any(r.seq[i] != "-" for r in references)]

    bad_indices = set()
    for idx, ref in enumerate(references):
        try:
            ref.seq = "".join(ref.seq[x] for x in to_keep)
            ref.remake_indices()
        except IndexError:
            if verbose:
                loc = f" in {gene_file}" if gene_file else ""
                print(f"WARNING: Length mismatch{loc} for {ref.header}, dropping from alignment")
            bad_indices.add(idx)

    if bad_indices:
        for idx in sorted(bad_indices, reverse=True):
            references.pop(idx)

    return to_keep


def delete_nt_columns(
    references: list[tuple[str, str]], to_keep: list[int]
) -> list[tuple[str, str]]:
    """Keep only NT codons at positions in *to_keep*."""
    return [
        (header, "".join(seq[x * 3 : x * 3 + 3] for x in to_keep))
        for header, seq in references
    ]


def del_cols(sequence: str, columns: set[int], nt: bool = False) -> str:
    """Mask selected columns with gap characters."""
    if nt:
        codons = [sequence[i : i + 3] for i in range(0, len(sequence), 3)]
        for i in columns:
            codons[i] = "---"
        return "".join(codons)
    chars = list(sequence)
    for i in columns:
        chars[i] = "-"
    return "".join(chars)


# ---------------------------------------------------------------------------
# Deviation / violation filtering
# ---------------------------------------------------------------------------


def short_seq_check(
    records: list[AlignedRecord], min_aa: int
) -> tuple[list[AlignedRecord], list[AlignedRecord]]:
    """Partition records into those meeting *min_aa* and those below it."""
    regular, too_short = [], []
    for rec in records:
        span = rec.seq[rec.start : rec.end]
        if len(span) - span.count("-") >= min_aa:
            regular.append(rec)
        else:
            too_short.append(rec)
    return regular, too_short


def filter_deviation(
    records: list[AlignedRecord],
    repeats: int,
    iqr_coefficient: float = 1.0,
    cutoff_floor: float = 0.03,
    min_aa: int = 0,
) -> tuple[list[AlignedRecord], list[AlignedRecord]]:
    """Iteratively remove outlier sequences by BLOSUM62 distance from median.

    Pairwise distances are computed once and cached.  When a record is
    removed, its entries are purged from the cache and per-record medians
    are recomputed from the surviving pairs -- no new distance calls.
    """
    failed: list[AlignedRecord] = []
    too_short: list[AlignedRecord] = []

    if min_aa:
        records, too_short = short_seq_check(records, min_aa)
        if not records:
            return too_short, failed

    # --- Build pairwise distance cache (one-time O(n^2) pass) ---
    # dist_cache[(ha, hb)] = distance  (symmetric: store both directions)
    # per_record[ha] = [list of distances to all overlapping partners]
    dist_cache: dict[tuple[str, str], float] = {}
    per_record: dict[str, list[float]] = defaultdict(list)

    for i, rec1 in enumerate(records):
        for j in range(i + 1, len(records)):
            rec2 = records[j]
            # Overlap check
            ov_start = max(rec1.start, rec2.start)
            ov_end = min(rec1.end, rec2.end)
            if ov_end <= ov_start:
                continue
            dist = blosum62_distance(
                rec1.seq[ov_start:ov_end],
                rec2.seq[ov_start:ov_end],
            )
            ha, hb = rec1.header, rec2.header
            dist_cache[(ha, hb)] = dist
            dist_cache[(hb, ha)] = dist
            per_record[ha].append(dist)
            per_record[hb].append(dist)

    # --- Iterative outlier removal using cached distances ---
    alive = {r.header for r in records}
    record_map = {r.header: r for r in records}

    has_changed = True
    while has_changed and repeats > 0:
        repeats -= 1
        has_changed = False

        all_medians = [
            median(per_record[h]) for h in alive if per_record[h]
        ]
        if not all_medians:
            break

        q3, med, q1 = np.percentile(all_medians, [75, 50, 25])
        cutoff = max(med + iqr_coefficient * (q3 - q1), cutoff_floor)

        to_remove: list[str] = []
        for h in list(alive):
            record = record_map[h]
            dists = per_record[h]
            if not dists:
                too_short.append(record)
                to_remove.append(h)
                continue
            avg = np.median(dists)
            record.mean = avg
            record.all_mean = cutoff
            record.distances = []
            if avg > cutoff:
                failed.append(record)
                to_remove.append(h)
                has_changed = True

        # Purge removed records from cache and per-record lists
        if to_remove:
            removed_set = set(to_remove)
            alive -= removed_set

            # Rebuild per_record for surviving records by removing
            # distances that involved any kicked record
            for h in alive:
                per_record[h] = [
                    dist_cache[(h, partner)]
                    for partner in alive
                    if partner != h and (h, partner) in dist_cache
                ]

    records = [record_map[h] for h in alive]

    if min_aa:
        records.extend(too_short)
    return records, failed


def severe_violation(
    aligned_result: list[AlignedRecord],
    threshold: float = 1.5,
    violation_floor: float = 0.2,
) -> tuple[list[AlignedRecord], list[str]]:
    """Drop records whose consensus distance exceeds an IQR-based bound."""
    violations: list[str] = []

    node_matrix: dict[int, list[str]] = defaultdict(list)
    for node in aligned_result:
        for i, let in enumerate(node.seq):
            node_matrix[i].append(let if node.start <= i < node.end else "?")

    consensus = "".join(
        Counter(node_matrix[i]).most_common(1)[0][0] for i in range(len(node_matrix))
    )

    differences = []
    for i, node in enumerate(aligned_result):
        kmer = node.seq[node.start : node.end]
        dist = constrained_distance(kmer, consensus[node.start : node.end])
        if dist > 0:
            differences.append((i, dist / len(kmer)))

    if differences:
        vals = [d for _, d in differences]
        q1, q3 = np.percentile(vals, [25, 75])
        upper_bound = max(q3 + threshold * (q3 - q1), violation_floor)

        for i, diff in differences:
            node = aligned_result[i]
            if diff > upper_bound:
                violations.append(
                    f"{node.gene},{upper_bound},{node.header},{diff}"
                )
                aligned_result[i] = None

    return [n for n in aligned_result if n is not None], violations


# ---------------------------------------------------------------------------
# Splice / overlap merging (isoform-aware)
# ---------------------------------------------------------------------------


def _ungapped_len(seq: str, start: int, end: int) -> int:
    """Count non-gap characters in seq[start:end]."""
    return sum(1 for c in seq[start:end] if c != "-")


def _overlap_identity(seq_a: str, seq_b: str, start: int, end: int) -> float:
    """Fraction of identical non-gap residues in the overlap window.

    Positions where both sequences have a residue (not '-') are compared.
    Returns 1.0 if there are no comparable positions.
    """
    match = 0
    total = 0
    for i in range(start, end):
        a, b = seq_a[i], seq_b[i]
        if a == "-" or b == "-":
            continue
        total += 1
        if a == b:
            match += 1
    return match / total if total else 1.0


def _is_contained(
    short_rec, long_rec, containment_fraction: float,
) -> bool:
    """True if short_rec's non-gap span is mostly contained within long_rec's."""
    ov_start = max(short_rec.start, long_rec.start)
    ov_end = min(short_rec.end, long_rec.end)
    if ov_end <= ov_start:
        return False
    short_span = short_rec.end - short_rec.start
    if short_span == 0:
        return True
    return (ov_end - ov_start) / short_span >= containment_fraction


def calculate_splice(kmer_a, kmer_b, overlap_start, candidate_consensus):
    """Find the best splice index within an overlap region."""
    best_index, best_score = 0, -1
    for i in range(len(kmer_a) + 1):
        joined = kmer_a[:i] + kmer_b[i:]
        score = sum(
            candidate_consensus[j].count(let)
            for j, let in enumerate(joined, overlap_start)
        )
        if score > best_score:
            best_score = score
            best_index = i
    return best_index + overlap_start


def splice_overlap(
    records: list[AlignedRecord],
    candidate_consensus: dict,
    allowed_adjacency: int,
    maximum_overlap: float,
    identity_threshold: float = ISOFORM_IDENTITY_THRESHOLD,
    containment_fraction: float = ISOFORM_CONTAINMENT_FRACTION,
    multicopy_overlap: float = MULTICOPY_OVERLAP_THRESHOLD,
) -> tuple[list[AlignedRecord], dict[str, str], list[str]]:
    """Isoform-aware merge of same-component records.

    Three-pass approach:
      Pass 1 -- Fragment merging with identity gate: tiling/adjacent fragments
                are spliced together only if their overlap region is highly
                similar.  Divergent overlaps are left as separate records.
      Pass 2 -- Redundant isoform collapse: if one record is a high-identity
                subset of another (contained in alignment space, >=threshold
                identity), drop the shorter one.
      Pass 3 -- Multi-copy collapse: for same-component records that heavily
                overlap each other in alignment space, keep only the most
                representative copy (lowest median pairwise distance).
    """
    logs: list[str] = []
    merged_out: set[str] = set()
    dropped_out: set[str] = set()
    has_merge: dict[str, str] = {}

    component_dict: dict[str, list] = defaultdict(list)
    for rec in records:
        component_dict[rec.header.split(":")[0]].append(rec)

    for component, comp_records in component_dict.items():
        if len(comp_records) < 2:
            continue

        comp_records.sort(key=lambda x: x.start)

        # --- Pass 1: merge tiling fragments (with identity gate) ---
        merge_occurred = True
        while merge_occurred:
            merge_occurred = False
            for ra, rb in combinations(comp_records, 2):
                if ra.header in merged_out or rb.header in merged_out:
                    continue
                overlap = get_overlap(
                    ra.start, ra.end, rb.start, rb.end,
                    -allowed_adjacency + 1,
                )
                if overlap is None:
                    continue

                amount = overlap[1] - overlap[0]
                shorter_span = min(rb.end - rb.start, ra.end - ra.start)
                if shorter_span == 0:
                    continue
                pct = amount / shorter_span
                if pct > maximum_overlap:
                    continue

                if amount > 0:
                    # Check identity before merging
                    ident = _overlap_identity(
                        ra.seq, rb.seq, overlap[0], overlap[1],
                    )
                    if ident < identity_threshold:
                        logs.append(
                            f"Kept as variants: {ra.gene}|{ra.header} and "
                            f"{rb.header} ({ident:.1%} identity in overlap)\n"
                        )
                        continue

                    ka = ra.seq[overlap[0] : overlap[1]]
                    kb = rb.seq[overlap[0] : overlap[1]]
                    if constrained_distance(ka, kb) == 0:
                        continue
                    splice_idx = calculate_splice(
                        ka, kb, overlap[0], candidate_consensus,
                    )
                else:
                    splice_idx = ra.end

                if splice_idx is not None:
                    ra.seq = ra.seq[:splice_idx] + rb.seq[splice_idx:]
                    ra.header = f"{ra.header}&&{rb.header.split(':')[1]}"
                    ra.remake_indices()
                    merged_out.add(rb.header)
                    merge_occurred = True
                    logs.append(
                        f"Spliced {ra.gene}|{ra.header} and {rb.gene}|{rb.header} at {splice_idx}\n"
                    )
                    break

        comp_records = [r for r in comp_records if r.header not in merged_out]

        # --- Pass 2: drop redundant isoforms ---
        for ra, rb in combinations(comp_records, 2):
            if ra.header in dropped_out or rb.header in dropped_out:
                continue

            len_a = _ungapped_len(ra.seq, ra.start, ra.end)
            len_b = _ungapped_len(rb.seq, rb.start, rb.end)
            short, long = (ra, rb) if len_a <= len_b else (rb, ra)

            if not _is_contained(short, long, containment_fraction):
                continue

            ov_start = max(short.start, long.start)
            ov_end = min(short.end, long.end)
            if ov_end <= ov_start:
                continue

            ident = _overlap_identity(short.seq, long.seq, ov_start, ov_end)
            if ident >= identity_threshold:
                dropped_out.add(short.header)
                logs.append(
                    f"Dropped redundant isoform {short.gene}|{short.header} "
                    f"(contained in {long.header}, {ident:.1%} identity)\n"
                )

        comp_records = [r for r in comp_records if r.header not in dropped_out]

        # --- Pass 3: multi-copy collapse ---
        if len(comp_records) > 2:
            overlap_groups: list[list[AlignedRecord]] = []
            assigned: set[str] = set()

            for i, ra in enumerate(comp_records):
                if ra.header in assigned:
                    continue
                group = [ra]
                assigned.add(ra.header)
                span_a = ra.end - ra.start
                if span_a == 0:
                    continue

                for j in range(i + 1, len(comp_records)):
                    rb = comp_records[j]
                    if rb.header in assigned:
                        continue
                    span_b = rb.end - rb.start
                    if span_b == 0:
                        continue
                    ov_start = max(ra.start, rb.start)
                    ov_end = min(ra.end, rb.end)
                    if ov_end <= ov_start:
                        continue
                    ov_len = ov_end - ov_start
                    if ov_len / span_a >= multicopy_overlap and ov_len / span_b >= multicopy_overlap:
                        group.append(rb)
                        assigned.add(rb.header)

                if len(group) > 1:
                    overlap_groups.append(group)

            for group in overlap_groups:
                if len(group) < 3:
                    continue

                group_dists: dict[str, list[float]] = {r.header: [] for r in group}
                for i, ra in enumerate(group):
                    for j in range(i + 1, len(group)):
                        rb = group[j]
                        ov_start = max(ra.start, rb.start)
                        ov_end = min(ra.end, rb.end)
                        ident = _overlap_identity(ra.seq, rb.seq, ov_start, ov_end)
                        dist = 1.0 - ident
                        group_dists[ra.header].append(dist)
                        group_dists[rb.header].append(dist)

                best_header = min(group_dists, key=lambda h: median(group_dists[h]) if group_dists[h] else float("inf"))
                for rec in group:
                    if rec.header != best_header:
                        dropped_out.add(rec.header)
                        logs.append(
                            f"Dropped multi-copy {rec.gene}|{rec.header} "
                            f"(kept representative {best_header}, "
                            f"{len(group)} copies in group)\n"
                        )

    removed = merged_out | dropped_out
    records = [r for r in records if r.header not in removed]
    for rec in records:
        if "&&" in rec.header:
            has_merge[rec.raw_header] = rec.header

    return records, has_merge, logs


# ---------------------------------------------------------------------------
# Half-sequence checking
# ---------------------------------------------------------------------------


def check_halves(
    references: list[AlignedRecord],
    repeats: int,
    iqr_coefficient: float,
    cutoff_floor: float,
    min_aa: int,
    out_dir,
    fasta_name: str,
    debug_halves: bool,
) -> tuple[list[AlignedRecord], list[AlignedRecord], list[AlignedRecord]]:
    """Run deviation filtering on each half of the alignment independently."""
    # -- First half --
    for ref in references:
        ref.start, ref.end = ref.first_start, ref.first_end

    if debug_halves:
        first_dir = Path(out_dir, "first")
        first_dir.mkdir(exist_ok=True)
        with open(first_dir / fasta_name, "w") as f:
            for rec in references:
                f.write(f">{rec.header}\n{rec.seq[:rec.half]}\n")

    references, first_failing = filter_deviation(
        references, repeats, iqr_coefficient, cutoff_floor, min_aa
    )
    for ref in references:
        ref.start, ref.end = ref.first_start, ref.first_end
    for fail in first_failing:
        fail.fail = "first half"

    # -- Second half --
    for ref in references:
        ref.start, ref.end, ref.second_start, ref.second_end = (
            ref.second_start, ref.second_end, ref.start, ref.end,
        )

    if debug_halves:
        second_dir = Path(out_dir, "second")
        second_dir.mkdir(exist_ok=True)
        with open(second_dir / fasta_name, "w") as f:
            for rec in references:
                f.write(f">{rec.header}\n{rec.seq[rec.half:]}\n")

    references, second_failing = filter_deviation(
        references, repeats, iqr_coefficient, cutoff_floor, min_aa
    )
    for fail in second_failing:
        fail.fail = "second half"

    # Restore original start/end
    for ref in references:
        ref.start, ref.end, ref.second_start, ref.second_end = (
            ref.second_start, ref.second_end, ref.start, ref.end,
        )

    return references, first_failing, second_failing


# ---------------------------------------------------------------------------
# Raw / alignment generation
# ---------------------------------------------------------------------------


def _write_raw_gene(gene, sequences, raw_path, raw_nt_path, verbosity, compress):
    """Write raw AA (and optionally NT) FASTA for a single gene."""
    aa_file = raw_path / f"{gene}.fa"
    if not aa_file.exists():
        printv(f"Generating: {gene}", verbosity, 2)
        write_fasta(aa_file, [s.seq_with_regen_data() for s in sequences], compress)
    if raw_nt_path:
        nt_file = raw_nt_path / f"{gene}.nt.fa"
        if not nt_file.exists():
            write_fasta(
                nt_file, [s.seq_with_regen_data(nt=True) for s in sequences], compress
            )


def generate_raw(
    seq_set: SequenceSet,
    overwrite: bool,
    processes: int,
    verbosity: int,
    raw_path: Path,
    raw_nt_path: Path | None,
    compress: bool,
):
    """Write raw FASTA files for every gene in the set."""
    sequences = seq_set.get_gene_dict(raw=True)

    if overwrite:
        rmtree(raw_path, ignore_errors=True)
        if raw_nt_path:
            rmtree(raw_nt_path, ignore_errors=True)

    raw_path.mkdir(exist_ok=True)
    if raw_nt_path:
        raw_nt_path.mkdir(exist_ok=True)

    args_list = [
        (gene, fasta, raw_path, raw_nt_path, verbosity, compress)
        for gene, fasta in sequences.items()
    ]

    if processes > 1:
        with Pool(processes) as pool:
            pool.starmap(_write_raw_gene, args_list)
    else:
        for a in args_list:
            _write_raw_gene(*a)


def _apply_nt_culling(seq: Sequence, cull_result: dict, internal_result: dict):
    """Apply edge and internal cull results to a Sequence's NT data in place."""
    if cull_result:
        left_rm, right_rm = cull_result.get(seq.header, (0, 0))
        if left_rm:
            seq.nt_sequence = seq.nt_sequence[left_rm * 3:]
        if right_rm:
            seq.nt_sequence = seq.nt_sequence[:-right_rm * 3]
    if internal_result:
        remove = internal_result.get(seq.header, set())
        seq.nt_sequence = "".join(
            seq.nt_sequence[i : i + 3]
            for i in range(0, len(seq.nt_sequence), 3)
            if i not in remove
        )


def aln_function(
    args: AlnArgs,
    sequences: list[Sequence],
    min_length: float = 0.5,
):
    """Align one gene: run aligner, dedup, cull, filter, clean, return results."""
    raw_fa = args.raw_path / f"{args.gene}.fa"
    if not raw_fa.exists():
        raw_fa = args.raw_path / f"{args.gene}.fa.gz"

    aln_file = args.aln_path / f"{args.gene}.aln.fa"
    aln_file_gz = args.aln_path / f"{args.gene}.aln.fa.gz"
    trimmed_path = args.trimmed_path / f"{args.gene}.aln.fa"
    nt_trimmed_path = args.nt_trimmed_path / f"{args.gene}.nt.aln.fa"

    # Map truncated headers back to full headers (clustal truncates at 127)
    raw_seqs = list(parse_fasta(raw_fa))
    header_map = {h[:127]: h for h, _ in raw_seqs}

    aligned_seqs = None
    existing_aln = (
        aln_file if aln_file.exists()
        else aln_file_gz if aln_file_gz.exists()
        else None
    )

    if existing_aln is None:
        printv(f"Generating: {args.gene}", args.verbosity, 2)
        if not raw_fa.exists():
            raise FileNotFoundError(f"Raw file {raw_fa} does not exist")
        if len(raw_seqs) == 1:
            write_fasta(aln_file, raw_seqs, args.compress)
            existing_aln = aln_file
        elif args.align_method == "famsa":
            famsa_seqs = [
                pyfamsa.Sequence(h.encode(), s.encode()) for h, s in raw_seqs
            ]
            msa = pyfamsa.Aligner(threads=args.align_threads).align(famsa_seqs)
            aligned_seqs = [
                (seq.id.decode(), seq.sequence.decode()) for seq in msa
            ]
        else:
            _run_aligner(args.align_method, raw_fa, aln_file, args.align_threads)
            existing_aln = aln_file

    # Parse aligned result
    if aligned_seqs is not None:
        parsed = aligned_seqs
    else:
        parsed = list(parse_fasta(existing_aln, True))

    aligned_result = [
        (header_map[h[:127]], s.upper()) for h, s in parsed
    ]
    if existing_aln is None:
        write_fasta(aln_file, aligned_result, args.compress)

    aligned_result = [
        AlignedRecord(h.split(" ")[0], s, args.gene) for h, s in aligned_result
    ]

    # Deduplicate by component+seq hash
    duped_headers: set[str] = set()
    seen_hashes: set[str] = set()
    for rec in aligned_result:
        component = rec.header.split(":")[0]
        h = xxhash.xxh3_64(component + rec.seq).hexdigest()
        if h in seen_hashes:
            duped_headers.add(rec.header)
        else:
            seen_hashes.add(h)

    if duped_headers:
        aligned_result = [r for r in aligned_result if r.header not in duped_headers]

    # Build candidate consensus for splice
    cand_consensus: dict[int, list[str]] = defaultdict(list)
    for rec in aligned_result:
        for i, let in enumerate(rec.seq[rec.start : rec.end], rec.start):
            if let != "-":
                cand_consensus[i].append(let)

    # Splice overlapping fragments
    splice_log: list[str] = []
    if not args.skip_splice:
        aligned_result, merged_header, splice_log = splice_overlap(
            aligned_result, cand_consensus,
            DEFAULT_ALLOWED_ADJACENCY, DEFAULT_MAXIMUM_OVERLAP,
        )
        for seq in sequences:
            if seq.header in merged_header:
                seq.header = merged_header[seq.header]

    # Remove sequences shorter than min_length * median
    lengths = [len(n.seq) - n.seq.count("-") for n in aligned_result]
    med_len = median(lengths)
    aligned_result = [
        n for n in aligned_result
        if len(n.seq) - n.seq.count("-") >= med_len * min_length
    ]

    # Edge culling
    cull_result: dict = {}
    if args.do_cull:
        cull_result, aligned_result = cull(aligned_result, args.cull_percent, args.has_nt)

    # Violation filter
    violation_log: list[str] = []
    if not args.skip_violation_filter:
        aligned_result, violation_log = severe_violation(aligned_result)

    # Internal culling
    internal_result: dict = {}
    if args.do_internal:
        internal_result, aligned_result = internal_cull(
            aligned_result, args.cull_internal, args.has_nt
        )

    # Drop extremely short (<10 non-gap AA)
    aligned_result = [
        r for r in aligned_result
        if len(r.seq) - r.seq.count("-") >= 10
    ]

    # Build first trimmed output
    aligned_dict = {r.header: r.seq for r in aligned_result}
    nt_result = []
    for seq in sequences:
        if seq.header in aligned_dict:
            seq.aa_sequence = aligned_dict[seq.header]
            if args.has_nt:
                _apply_nt_culling(seq, cull_result, internal_result)
                nt_result.append((seq.header, seq.nt_sequence))

    write_fasta(trimmed_path, [(r.header, r.seq) for r in aligned_result], args.compress)
    if nt_result:
        write_fasta(nt_trimmed_path, nt_result, args.compress)

    # Deviation filter (full sequence)
    passed = aligned_result
    failed: list[AlignedRecord] = []
    to_keep = None
    to_keep2 = None

    if not args.skip_deviation_filter:
        passed, failed = filter_deviation(
            aligned_result, FULLSEQ_REPEATS,
            FULLSEQ_IQR_COEFFICIENT, FULLSEQ_CUTOFF_FLOOR, MIN_AA,
        )
        for f in failed:
            f.fail = "full"
        to_keep = delete_empty_columns(passed)

    # Optional realignment of passing sequences
    if args.realign:
        if len(passed) == 1:
            realigned = {r.header: r.seq for r in passed}
        elif args.align_method == "famsa":
            pf_seqs = [
                pyfamsa.Sequence(r.header.encode(), r.seq.encode()) for r in passed
            ]
            msa = pyfamsa.Aligner(threads=1).align(pf_seqs)
            realigned = {s.id.decode(): s.sequence.decode() for s in msa}
        else:
            with (
                NamedTemporaryFile(dir=get_temp_dir()) as tmp_in,
                NamedTemporaryFile(dir=get_temp_dir()) as tmp_out,
            ):
                write_fasta(
                    tmp_in.name,
                    [(r.header, r.seq.replace("-", "")) for r in passed],
                    False,
                )
                _run_aligner(args.align_method, tmp_in.name, tmp_out.name, threads=1)
                realigned = dict(parse_fasta(tmp_out.name, True))

        cull_result = {}
        if args.do_cull:
            cull_result, passed = cull(passed, args.cull_percent, args.has_nt)
        for rec in passed:
            rec.seq = realigned[rec.header]
            rec.remake_indices()

    # Half-sequence deviation filter
    if not args.skip_deviation_filter and not args.no_halves:
        passed, former, latter = check_halves(
            passed, HALFSEQ_REPEATS,
            HALFSEQ_IQR_COEFFICIENT, HALFSEQ_CUTOFF_FLOOR, MIN_AA,
            args.cleaned_path, f"{args.gene}.fa", args.debug_halves,
        )
        failed.extend(former)
        failed.extend(latter)
        to_keep2 = delete_empty_columns(passed)

    # Final cleaned output
    clean_dict = {r.header: r.seq for r in passed}
    output: list[Sequence] = []
    nt_result = []
    for seq in sequences:
        if seq.header in clean_dict:
            seq.aa_sequence = clean_dict[seq.header]
            if args.has_nt:
                nt_result.append((seq.header, seq.nt_sequence))
            output.append(seq)

    if nt_result:
        if to_keep is not None:
            nt_result = delete_nt_columns(nt_result, to_keep)
        if not args.no_halves and to_keep2 is not None:
            nt_result = delete_nt_columns(nt_result, to_keep2)

    clean_file = args.cleaned_path / f"{args.gene}.aln.fa"
    clean_nt_file = args.cleaned_nt_path / f"{args.gene}.nt.aln.fa"

    write_fasta(clean_file, [(r.header, r.seq) for r in passed], args.compress)
    if nt_result:
        write_fasta(clean_nt_file, nt_result, args.compress)

    log = [
        f"{r.header.split()[0]},{r.end - r.start},{r.fail},{r.mean},{r.all_mean},{r.gene}\n"
        for r in failed
    ]

    # Final pass: map cleaned sequences back
    final_dict = {r.header: r.seq for r in passed}
    final_output = [s for s in sequences if s.header in final_dict]
    for s in final_output:
        s.aa_sequence = final_dict[s.header]

    return args.gene, final_output, duped_headers, log, violation_log, splice_log


def _mine_aln(subset, genes, aligned_sequence_dict, dupes_in_genes):
    """Assign aligned sequences to a subset, kicking duplicates."""
    for gene in genes:
        dupe_headers = dupes_in_genes.get(gene)
        if dupe_headers:
            subset.kick_dupes(dupe_headers)
        subset.aligned_sequences[gene] = aligned_sequence_dict.get(gene)
    return subset, []


def generate_aln(
    seq_set: SequenceSet,
    align_method: str,
    align_threads: int,
    overwrite: bool,
    processes: int,
    verbosity: int,
    set_path: Path,
    raw_path: Path,
    do_cull: bool,
    do_internal: bool,
    cull_internal: float,
    cull_percent: float,
    has_nt: bool,
    no_halves: bool,
    skip_deviation_filter: bool,
    skip_violation_filter: bool,
    realign: bool,
    taxon_set: set,
    kick_genes_percent: float,
    debug_halves: bool,
    skip_splice: bool,
    compress: bool,
) -> SequenceSet:
    """Align, filter, and clean all genes. Returns updated SequenceSet."""
    sequences = seq_set.get_gene_dict(raw=True)

    aln_path = set_path / "aln"
    if overwrite:
        rmtree(aln_path, ignore_errors=True)
    aln_path.mkdir(exist_ok=True)

    trimmed_path = set_path / "trimmed"
    nt_trimmed_path = set_path / "trimmed_nt"
    cleaned_path = set_path / "cleaned"
    cleaned_nt_path = set_path / "cleaned_nt"

    # Ensure clean slate for output dirs
    for p in [trimmed_path, nt_trimmed_path, cleaned_path, cleaned_nt_path]:
        if p.exists():
            rmtree(p)
    trimmed_path.mkdir(exist_ok=True)
    cleaned_path.mkdir(exist_ok=True)
    Path(cleaned_path, "first").mkdir(exist_ok=True)
    Path(cleaned_path, "second").mkdir(exist_ok=True)

    if has_nt:
        cleaned_nt_path.mkdir(exist_ok=True)
        nt_trimmed_path.mkdir(exist_ok=True)

    # Build per-gene alignment arguments
    aln_args_list = []
    caller_threads = math_floor(processes / align_threads)
    for gene, fasta in sequences.items():
        aln_args_list.append((
            AlnArgs(
                gene, raw_path, aln_path, trimmed_path, nt_trimmed_path,
                cleaned_path, cleaned_nt_path, align_method, align_threads,
                overwrite, verbosity, do_cull, do_internal, cull_percent,
                cull_internal, has_nt, no_halves, skip_deviation_filter,
                skip_violation_filter, realign, debug_halves, skip_splice,
                compress,
            ),
            fasta,
        ))

    if caller_threads > 1:
        with Pool(caller_threads) as pool:
            components = pool.starmap(aln_function, aln_args_list)
    else:
        components = [aln_function(*a) for a in aln_args_list]

    seq_set.has_aligned = True

    clean_log_out, splice_log_out, violation_log_out = [], [], []
    aligned_genes, dupes_in_genes = {}, {}
    for gene, aligned_seqs, dupe_headers, dist_log, viol_log, spl_log in components:
        dupes_in_genes[gene] = dupe_headers
        aligned_genes[gene] = aligned_seqs
        clean_log_out.extend(dist_log)
        splice_log_out.extend(spl_log)
        violation_log_out.extend(viol_log)

    # Distribute aligned data back to subsets
    subsets = seq_set.separate(processes)
    mine_args = [
        (sub, genes, {g: aligned_genes[g] for g in genes}, {g: dupes_in_genes[g] for g in genes})
        for sub, genes in subsets
    ]

    if processes > 1:
        with Pool(processes) as pool:
            results = pool.starmap(_mine_aln, mine_args)
    else:
        results = [_mine_aln(*a) for a in mine_args]

    merged = SequenceSet(seq_set.name)
    for subset, genes_to_kick in results:
        merged.absorb(subset)
        for gene in genes_to_kick:
            print(f"Kicking {gene}")
            for d in [aln_path, trimmed_path, cleaned_path]:
                f = d / f"{gene}.aln.fa"
                if f.exists():
                    f.unlink()
            for d in [nt_trimmed_path, cleaned_nt_path]:
                f = d / f"{gene}.nt.aln.fa"
                if f.exists():
                    f.unlink()

    printv("Writing Aln to RocksDB", verbosity, 1)

    if not skip_deviation_filter:
        (set_path / "cleaned.log").write_text("".join(clean_log_out))
    (set_path / "splice.log").write_text("".join(splice_log_out))
    (set_path / "violations.log").write_text(
        "Gene,Header,Upper Bound,Difference\n" + "\n".join(violation_log_out)
    )

    return merged


# ---------------------------------------------------------------------------
# Diamond DB
# ---------------------------------------------------------------------------


def make_diamonddb(seq_set: SequenceSet, processes: int) -> dict:
    """Build a Diamond DB and return the target-to-taxon mapping."""
    diamond_dir = Path(SETS_DIR, seq_set.name, "diamond")
    diamond_dir.mkdir(exist_ok=True)
    db_file = diamond_dir / f"{seq_set.name}.dmnd"

    diamond_data, target_to_taxon = seq_set.get_diamond_data()

    with NamedTemporaryFile(mode="w") as fp:
        fp.write(diamond_data)
        fp.flush()
        result = subprocess.run(
            ["diamond", "makedb", "--in", fp.name, "--db", str(db_file),
             "--threads", str(processes)],
            check=True,
        )
        if result.returncode != 0:
            print(f"Warning: diamond makedb failed with code {result.returncode} for {db_file}")

    return target_to_taxon


# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

SETS_DIR: Path | None = None


def _is_fasta_file(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in FASTA_SUFFIXES)


def generate_subset(
    file_paths: list[str],
    taxon_to_kick: set[str],
    skip_multi_headers: bool,
    gfm: bool,
    nt_input: str | None = None,
) -> tuple[SequenceSet, set[str]]:
    """Parse FASTA files into a SequenceSet subset."""
    subset = SequenceSet("subset")
    exclusive_refs: set[str] = set()

    for raw_file in file_paths:
        nt_seqs: dict[str, str] = {}
        if nt_input:
            gene_as_nt = os.path.join(
                nt_input, os.path.basename(raw_file).replace(".aa.", ".nt.")
            )
            if os.path.exists(gene_as_nt):
                nt_seqs = dict(parse_fasta(gene_as_nt))

        # Decompress .gz to temp if needed
        temp_file = None
        if raw_file.endswith(".gz"):
            temp_file = NamedTemporaryFile(dir=get_temp_dir(), delete=False)
            with isal_gzip.open(raw_file, "rb") as f_in, open(temp_file.name, "wb") as f_out:
                copyfileobj(f_in, f_out)
            file = temp_file.name
        else:
            file = raw_file

        counter = Counter()

        # Detect multi-headers
        headers: set[str] = set()
        multiheaders: set[str] = set()
        if not gfm and not skip_multi_headers:
            with open(file) as fp:
                for line in fp:
                    if line[0] != ">" or line[-1] == ".":
                        continue
                    if "{" in line:
                        header = line.split(" ")[0]
                    elif "|" in line:
                        header = line.split("|")[2]
                    else:
                        header = None
                    if header in headers:
                        multiheaders.add(header)
                    else:
                        headers.add(header)

        for seq_record in SeqIO.parse(file, "fasta"):
            _parse_one_record(
                seq_record, file, raw_file, gfm, multiheaders, counter,
                taxon_to_kick, nt_seqs, subset, exclusive_refs,
            )

        if temp_file is not None:
            os.unlink(temp_file.name)

    return subset, exclusive_refs


def _parse_one_record(
    seq_record, file, raw_file, gfm, multiheaders, counter,
    taxon_to_kick, nt_seqs, subset, exclusive_refs,
):
    """Parse a single SeqIO record into *subset* (mutates in place)."""
    desc = seq_record.description

    def _dedup_header(header):
        if header in multiheaders:
            counter[header] += 1
            return f"{header}_{counter[header]}"
        multiheaders.add(header)
        return header

    if gfm:
        seq = str(seq_record.seq)
        taxon = desc.split("|")[0].replace(" ", "_")
        gene = os.path.basename(raw_file).split(".")[0].replace(" ", "_")
        header = taxon if taxon.startswith(f"{gene}_") else f"{gene}_{taxon}"
        if taxon.startswith(f"{gene}_"):
            taxon = taxon[len(gene) + 1 :]
        header = _dedup_header(header)
        subset.add_sequence(
            Sequence(None, header, seq, nt_seqs.get(desc), taxon, gene)
        )

    elif "|" in desc and " " not in desc:
        if desc.endswith("."):
            return
        gene, taxon, header = desc.replace(" ", "_").split("|")[:3]
        header = _dedup_header(header)
        if taxon.lower().strip() in taxon_to_kick:
            return
        subset.add_sequence(
            Sequence(None, header, str(seq_record.seq), nt_seqs.get(desc), taxon, gene)
        )

    elif "{" in desc and "organism_name" in desc:
        header, raw_data = desc.split(" {", 1)
        header = header.replace(" ", "_")
        raw_data = "{" + raw_data
        header = _dedup_header(header)

        cleaned = (
            re.sub(r'(".*?")', lambda m: m.group(1).replace("'", ""), raw_data)
            .replace("'", '"')
            .replace('""', '"')
            .replace("True", "true")
            .replace("False", "false")
        )
        try:
            data = json.decode(cleaned)
        except DecodeError:
            raise ValueError(
                f"Failed to parse JSON in {raw_file}: {desc}\nCleaned: {cleaned}"
            )

        if data.get("exclusive") is True:
            exclusive_refs.add(header)

        taxon = data["organism_name"].replace(" ", "_")
        if taxon.lower().strip() in taxon_to_kick or data["organism_name"].lower().strip() in taxon_to_kick:
            return
        gene = data["pub_og_id"].replace(" ", "_")

        subset.add_sequence(
            Sequence(
                f"{header} {dumps(data)}", header,
                str(seq_record.seq), nt_seqs.get(desc), taxon, gene,
            )
        )

    else:
        header = desc.split(" ")[0].replace(" ", "_")
        header = _dedup_header(header)
        gene = os.path.basename(raw_file).split(".")[0].replace(" ", "_")

        # Default (v9): gene from filename
        #   >TAXID:ISOFORM  e.g. 10090:000517  -> taxon=10090
        #   >TAXID           e.g. 10090         -> taxon=10090 (no isoform)
        # v10: detected by underscore before the colon
        #   >GENE_TAXID_COPY:ISOFORM  e.g. 5951at33208_10020_0:001a48
        #   strip gene prefix -> taxon=10020_0, header=10020_0:001a48
        if ":" in header:
            seq_id, isoform = header.split(":", 1)
            if "_" in seq_id:
                # v10: strip gene prefix
                taxid = seq_id.split("_", 1)[1]
                header = f"{taxid}:{isoform}"
            else:
                # v9 with isoform
                taxid = seq_id
        else:
            # No colon: entire header is the taxon
            taxid = header

        if taxid.lower().strip() in taxon_to_kick:
            return
        subset.add_sequence(
            Sequence(header, header, str(seq_record.seq), nt_seqs.get(desc), taxid, gene)
        )


# ---------------------------------------------------------------------------
# Input directory resolution
# ---------------------------------------------------------------------------


def _resolve_inputs(input_file: str, nt_input: str | None):
    """Resolve input_file (possibly a directory) into (aa_path, nt_path) pairs."""
    if not os.path.isdir(input_file):
        return [(input_file, nt_input)]

    for subdir in ("merge", "align"):
        candidate = os.path.join(input_file, subdir, "aa")
        if os.path.exists(candidate):
            return [(candidate, os.path.join(input_file, subdir, "nt"))]

    # Super-directory: each child has merge/aa
    subdirs = os.listdir(input_file)
    pairs = [
        (
            os.path.join(input_file, d, "merge", "aa"),
            os.path.join(input_file, d, "merge", "nt"),
        )
        for d in subdirs
        if os.path.exists(os.path.join(input_file, d, "merge", "aa"))
    ]
    return pairs or [(input_file, nt_input)]


def _load_file_set(path: str) -> set[str]:
    """Load a newline-delimited file into a set, stripping blanks."""
    if not path or not os.path.exists(path):
        return set()
    with open(path) as fp:
        return {line.lower().strip() for line in fp.read().splitlines() if line.strip()}


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main(args) -> bool:
    tk = TimeKeeper(KeeperMode.DIRECT)

    global SETS_DIR
    SETS_DIR = Path(args.orthoset_dir)

    verbosity = args.verbose

    set_name = args.set
    if not set_name:
        printv("Fatal: Missing set name (-s)", verbosity, 0)
        assume = os.path.basename(args.INPUT).split(".")[0].replace(" ", "_")
        answer = input(
            f"Use input filename as set name? ({assume}) (y/n): "
        ).lower()
        if answer == "y":
            set_name = assume
        else:
            return False

    # Load kick list
    kick: set[str] = set()
    if args.kick:
        if not os.path.exists(args.kick):
            printv(f"Warning: Kick file {args.kick} does not exist, ignoring", verbosity, 0)
        else:
            kick = _load_file_set(args.kick)
            printv(f"Found {len(kick)} taxon to kick.", verbosity)

    # Load non-coding gene list
    nc_genes: set[str] = set()
    if args.non_coding_genes:
        if not os.path.exists(args.non_coding_genes):
            printv(
                f"Warning: NC gene file {args.non_coding_genes} does not exist, ignoring",
                verbosity, 0,
            )
        else:
            with open(args.non_coding_genes) as fh:
                nc_genes = set(fh.read().splitlines())
            printv(f"Found {len(nc_genes)} non-coding genes.", verbosity)

    input_file = args.INPUT
    print(input_file)
    if not input_file or not os.path.exists(input_file):
        printv("Fatal: Input file not defined or does not exist (-i)", verbosity, 0)
        return False

    align_method = args.align_method
    align_threads = args.align_threads
    nt_input = args.nt_input
    processes = args.processes
    overwrite = args.overwrite
    do_align = args.align or args.all
    do_count = args.count or args.all
    do_diamond = args.diamond or args.all
    no_halves = args.no_halves
    skip_deviation_filter = args.skip_deviation_filter
    skip_violation_filter = args.skip_violation_filter
    realign = args.realign

    cull_percent = args.cull_percent
    if cull_percent > 1:
        cull_percent /= 100
    do_cull = cull_percent != 0

    cull_internal = args.cull_internal
    if cull_internal > 1:
        cull_internal /= 100
    do_internal = cull_internal != 0

    this_set = SequenceSet(set_name)
    set_path = SETS_DIR / set_name
    set_path.mkdir(exist_ok=True)

    raw_input_path = set_path / "input"
    raw_input_path.mkdir(exist_ok=True)

    exclusive_refs: set[str] = set()
    gfm = args.gene_finding_mode != "normal"

    inputs = _resolve_inputs(input_file, nt_input)

    for inp_file, inp_nt in inputs:
        printv(f"Reading files from {inp_file}", verbosity)

        ext = inp_file.rsplit(".", 1)[-1]

        if ext == "fa" and os.path.isfile(inp_file):
            printv("Input Detected: Single fasta", verbosity)
            subset, exc = generate_subset(
                [inp_file], kick, args.skip_multi_headers, gfm
            )
            exclusive_refs.update(exc)
            this_set.absorb(subset)

        elif ext in SQLITE_EXTENSIONS:
            printv("Input Detected: Legacy SQL database", verbosity)
            db_path = Path(inp_file)
            if not db_path.exists():
                db_path = SETS_DIR / inp_file

            con = sqlite3.connect(db_path)
            nt_data = dict(
                con.execute("SELECT n.id, n.sequence FROM orthograph_ntseqs AS n")
            )
            rows = con.execute(
                """SELECT p.nt_seq, t.name, o.ortholog_gene_id, a.header, a.sequence
                   FROM orthograph_orthologs AS o
                   INNER JOIN orthograph_sequence_pairs AS p ON o.sequence_pair = p.id
                   INNER JOIN orthograph_aaseqs AS a ON a.id = p.aa_seq
                   INNER JOIN orthograph_taxa AS t ON a.taxid = t.id"""
            )
            for nt_id, taxon, gene, header, aa_seq in rows:
                if taxon in kick:
                    continue
                nt_seq = nt_data.get(nt_id)
                this_set.add_sequence(
                    Sequence(None, header, aa_seq, nt_seq, taxon, gene)
                )

        else:
            printv("Input Detected: Folder containing Fasta", verbosity)
            file_paths = [
                os.path.join(inp_file, f)
                for f in os.listdir(inp_file)
                if _is_fasta_file(f)
            ]

            for fp in file_paths:
                dest = raw_input_path / os.path.basename(fp)
                if not dest.exists() or overwrite:
                    copyfile(fp, dest)

            per_thread = ceil(len(file_paths) / processes)
            chunks = [
                (file_paths[i : i + per_thread], kick, args.skip_multi_headers, gfm, inp_nt)
                for i in range(0, len(file_paths), per_thread)
            ]

            printv(
                f"Generating {processes} subsets of ~{per_thread} files each",
                verbosity,
            )
            if processes == 1:
                subsets = [generate_subset(*c) for c in chunks]
            else:
                with Pool(processes) as pool:
                    subsets = pool.starmap(generate_subset, chunks)

            printv("Merging subsets", verbosity)
            for subset, exc in subsets:
                exclusive_refs.update(exc)
                this_set.absorb(subset)

    printv("Got input!", verbosity)

    taxon_set = this_set.get_taxon_present()
    raw_path = set_path / "raw"
    raw_nt_path = (set_path / "raw_nt") if this_set.has_nt else None

    printv("Generating raw", verbosity)
    generate_raw(this_set, overwrite, processes, verbosity, raw_path, raw_nt_path, args.compress)

    if do_align or do_cull:
        printv("Generating aln", verbosity)
        this_set = generate_aln(
            this_set, align_method, align_threads, overwrite, processes,
            verbosity, set_path, raw_path, do_cull, do_internal, cull_internal,
            cull_percent, this_set.has_nt, no_halves, skip_deviation_filter,
            skip_violation_filter, realign, taxon_set, args.kick_genes,
            args.debug, args.skip_splice, args.compress,
        )

    target_to_taxon = None
    if do_diamond:
        printv("Making Diamond DB", verbosity)
        target_to_taxon = make_diamonddb(this_set, processes)

    if do_count:
        printv("Generating taxon stats", verbosity)
        counts = this_set.get_gene_taxon_count()
        with open(set_path / "taxon_stats.csv", "w") as fp:
            fp.write("taxon,count\n")
            for taxon, cnt in counts.most_common():
                fp.write(f"{taxon},{cnt}\n")

    printv("Writing core sequences to RocksDB", verbosity, 1)
    rocksdb = wrap_rocks.RocksDB(str(set_path / "rocksdb"))
    encoder = json.Encoder()

    rocksdb.put_bytes("getall:taxoninset", encoder.encode(this_set.get_taxon_in_set()))
    rocksdb.put_bytes("getall:nc_genes", ",".join(nc_genes).encode())
    rocksdb.put_bytes("getall:exclusive_refs", ",".join(exclusive_refs).encode())

    if target_to_taxon is not None:
        rocksdb.put_bytes("getall:targetreference", encoder.encode(target_to_taxon))

    for gene, data in this_set.get_core_sequences().items():
        rocksdb.put_bytes(f"getcore:{gene}", encoder.encode(data))
    rocksdb.flush()

    printv(f"Done! Took {tk.differential():.2f}s", verbosity, 1)
    return True
