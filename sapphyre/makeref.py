"""makeref - Build reference ortholog sets from FASTA/SQLite inputs.

Handles ingestion, alignment, culling, deviation filtering, splice-overlap
merging, and Diamond DB construction for downstream phylogenomic pipelines.
"""

from __future__ import annotations

import os
import re
import sqlite3
from collections import Counter, defaultdict, namedtuple
from itertools import combinations
from math import ceil, floor as math_floor
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import copyfile, rmtree
from statistics import median
from tempfile import NamedTemporaryFile
from json import dumps

import numpy as np
import wrap_rocks
import xxhash
from isal import igzip as isal_gzip
from msgspec import DecodeError, json
from numpy import frombuffer, uint8
from sapphyre_tools import (
    constrained_distance,
    find_index_pair,
    get_overlap,
)

from .utils.checkpoint import ensure_available, is_sealed, seal
from .utils.core import get_temp_dir, log_step, logv
from .utils.common import ISOFORM_CONTAINMENT_FRACTION, ISOFORM_IDENTITY_THRESHOLD, _overlap_identity, _ungapped_len, famsa_align, log_worker_errors, run_tool
from .utils.local_check import local_check
from .utils.parsers import parse_fasta, write_fasta
from .utils.ref_order import orthoset_orders

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

VALID_CHARACTERS = set("STJGNWMERFVPYBKIQCZLOD.HXA*")

# Splice defaults
DEFAULT_ALLOWED_ADJACENCY = 3
DEFAULT_MAXIMUM_OVERLAP = 0.5

# Isoform handling defaults (ISOFORM_* live in utils/common, shared with finalize)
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
        "do_cull",
        "do_internal",
        "cull_percent",
        "cull_internal",
        "has_nt",
        "skip_deviation_filter",
        "skip_violation_filter",
        "realign",
        "skip_splice",
        "compress",
        "local_check_drop",
        "local_check_whole_gap",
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
        "mean",
        "all_mean",
        "gene",
        "fail",
    )

    def __init__(self, header: str, seq: str, gene: str):
        self.header = header
        self.raw_header = header
        self.seq = seq
        self.gene = gene
        self.mean = None
        self.all_mean = None
        self.fail = None
        self.remake_indices()

    def remake_indices(self):
        """(Re)compute alignment boundary indices from current seq."""
        self.start, self.end = find_index_pair(self.seq, "-")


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

    def get_gene_taxon_count(self) -> Counter:
        data: dict[str, set] = defaultdict(set)
        for seq in self.sequences:
            data[seq.taxon].add(seq.gene)
        return Counter({taxon: len(genes) for taxon, genes in data.items()})

    def get_taxon_in_set(self) -> list[str]:
        return list({s.taxon for s in self.sequences})

    def get_gene_dict(self) -> dict[str, list[Sequence]]:
        data: dict[str, list[Sequence]] = {}
        for seq in self.sequences:
            data.setdefault(seq.gene, []).append(seq)
        return data

    def _flat_sequences(self) -> list[Sequence]:
        """Return aligned sequences (flattened) if available, else raw sequences."""
        if self.has_aligned:
            return [s for batch in self.aligned_sequences.values() for s in batch]
        return self.sequences

    def get_core_sequences(self) -> dict:
        core: dict = {}
        for seq in self._flat_sequences():
            entry = core.setdefault(seq.gene, {"aa": [], "nt": []})
            entry["aa"].append((seq.taxon, seq.header, seq.aa_sequence))
            if seq.nt_sequence:
                entry["nt"].append((seq.taxon, seq.header, seq.nt_sequence))
        return core

    def get_diamond_data(self) -> tuple[str, dict]:
        parts = []
        target_to_taxon = {}
        for seq in self._flat_sequences():
            aa = seq.aa_sequence.replace("-", "")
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


# ---------------------------------------------------------------------------
# Alignment helpers
# ---------------------------------------------------------------------------


def _run_aligner(method: str, input_path, output_path, threads: int = 1):
    """Run an external aligner via subprocess (with error checking)."""
    if method == "clustal":
        run_tool(
            [
                "clustalo", "-i", str(input_path), "-o", str(output_path),
                f"--threads={threads}", "--force",
            ],
        )
    elif method == "mafft":
        with open(output_path, "w") as out_fh:
            run_tool(
                [
                    "mafft", "--quiet", "--anysymbol", "--legacygappenalty",
                    "--thread", str(threads), str(input_path),
                ],
                stdout=out_fh,
            )
    else:
        raise ValueError(f"Unknown align method: {method}")


# ---------------------------------------------------------------------------
# Column / cull operations
# ---------------------------------------------------------------------------


DASH_ORD = ord("-")


def _alignment_matrix(records: list[AlignedRecord]) -> np.ndarray:
    """The records' aligned sequences as an (n, columns) uint8 array."""
    return frombuffer("".join(r.seq for r in records).encode(), dtype=uint8).reshape(len(records), -1)


def internal_cull(
    records: list[AlignedRecord], cull_internal: float, has_nt: bool
) -> tuple[dict, list[AlignedRecord]]:
    """Remove highly-gapped internal columns (gap fraction > cull_internal)."""
    block = _alignment_matrix(records)
    keep = (block == DASH_ORD).sum(0) / len(records) <= cull_internal
    if keep.all():
        return ({rec.header: set() for rec in records} if has_nt else {}), records

    cull_result: dict = {}
    if has_nt:
        # NT culls are codon offsets of the dropped residues in each ungapped sequence.
        residue = block != DASH_ORD
        residue_index = np.cumsum(residue, 1) - 1
        for rec, index_row, dropped_row in zip(records, residue_index, residue & ~keep):
            cull_result[rec.header] = set((index_row[dropped_row] * 3).tolist())

    for rec, row in zip(records, block[:, keep]):
        rec.seq = row.tobytes().decode()
        rec.remake_indices()
    return cull_result, records


def cull(
    records: list[AlignedRecord], percent: float, has_nt: bool
) -> tuple[dict, list[AlignedRecord]]:
    """Trim alignment edges to columns with >= *percent* occupancy."""
    if not records:
        return {}, []

    block = _alignment_matrix(records)
    passing = np.flatnonzero((block != DASH_ORD).sum(0) / len(records) >= percent)
    if len(passing) == 0:
        # No column meets the threshold
        return {}, []
    cull_start, cull_end = int(passing[0]), int(passing[-1]) + 1
    has_residues = (block[:, cull_start:cull_end] != DASH_ORD).any(1)

    cull_result: dict = {}
    out = []
    for rec, keep in zip(records, has_residues):
        if not keep:
            continue
        trimmed = rec.seq[cull_start:cull_end]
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


def delete_empty_columns(references: list[AlignedRecord]) -> None:
    """Remove all-gap columns from alignment.

    WARNING: mutates records in place. Records with mismatched length are
    removed from the list to avoid downstream corruption.
    """
    if not references:
        return
    seq_len = len(references[0].seq)

    # Rectangular alignments transpose into uint8; occupancy and the rebuild
    # become column operations. No record can raise IndexError in that case,
    # so nothing is dropped. Ragged input keeps the original path.
    if len({len(r.seq) for r in references}) == 1:
        block = _alignment_matrix(references)
        occupied = (block != DASH_ORD).any(axis=0)
        for ref, row in zip(references, block[:, occupied]):
            ref.seq = row.tobytes().decode()
            ref.remake_indices()
        return

    to_keep = [i for i in range(seq_len) if any(r.seq[i] != "-" for r in references)]

    bad_indices = set()
    for idx, ref in enumerate(references):
        try:
            ref.seq = "".join(ref.seq[x] for x in to_keep)
            ref.remake_indices()
        except IndexError:
            bad_indices.add(idx)

    for idx in sorted(bad_indices, reverse=True):
        references.pop(idx)


# ---------------------------------------------------------------------------
# Violation filtering
# ---------------------------------------------------------------------------


def severe_violation(
    aligned_result: list[AlignedRecord],
    threshold: float = 1.5,
    violation_floor: float = 0.2,
) -> tuple[list[AlignedRecord], list[str]]:
    """Drop records whose consensus distance exceeds an IQR-based bound."""
    violations: list[str] = []
    if not aligned_result:
        return [], violations

    # Per-column consensus over residues and gaps, with "?" outside a record's span.
    block = _alignment_matrix(aligned_result)
    columns = np.arange(block.shape[1])
    starts = np.array([node.start for node in aligned_result])
    ends = np.array([node.end for node in aligned_result])
    in_span = (columns >= starts[:, None]) & (columns < ends[:, None])
    chars = np.where(in_span, block, ord("?"))
    counts = np.bincount(
        (chars.astype(np.int64) + columns * 256).ravel(), minlength=256 * block.shape[1]
    ).reshape(block.shape[1], 256)
    # Of equally common characters, keep the one held by the first record, as
    # Counter.most_common(1) did.
    is_top = counts[columns, chars] == counts.max(1)
    consensus = chars[is_top.argmax(0), columns].tobytes().decode()

    differences = []
    for i, node in enumerate(aligned_result):
        kmer = node.seq[node.start : node.end]
        dist = constrained_distance(consensus[node.start : node.end], kmer)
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

    for comp_records in component_dict.values():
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
                    splice_idx = calculate_splice(
                        ka, kb, overlap[0], candidate_consensus,
                    )
                else:
                    splice_idx = ra.end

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
# Local check (distance filter)
# ---------------------------------------------------------------------------


def _species_key(taxon: str) -> str:
    """OrthoDB taxa are ``<taxid>_<assembly>``; assemblies of one species share the taxid."""
    taxid, _, assembly = taxon.partition("_")
    return taxid if taxid.isdigit() and assembly.isdigit() else taxon


def run_local_check(
    records: list[AlignedRecord],
    sequences: list[Sequence],
    drop: float,
    whole_gap: float,
) -> tuple[list[AlignedRecord], list[AlignedRecord]]:
    """Split *records* into (passed, failed) with the local reference check."""
    taxon = {seq.header: seq.taxon for seq in sequences}
    failures = local_check(
        [r.header for r in records],
        [r.seq for r in records],
        [_species_key(taxon.get(r.header, r.header)) for r in records],
        drop,
        whole_gap,
    )
    passed, failed = [], []
    for rec in records:
        result = failures.get(rec.header)
        if result is None:
            passed.append(rec)
            continue
        rec.fail = f"{result.kind}:{result.res_from}-{result.res_to}"
        rec.mean = result.value
        rec.all_mean = drop if result.kind == "local" else whole_gap
        failed.append(rec)
    return passed, failed


# ---------------------------------------------------------------------------
# Raw / alignment generation
# ---------------------------------------------------------------------------


@log_worker_errors
def _write_raw_gene(gene, sequences, raw_path, raw_nt_path, compress):
    """Write raw AA (and optionally NT) FASTA for a single gene."""
    logv(f"Generating: {gene}", level=2)
    write_fasta(raw_path / f"{gene}.fa", [s.seq_with_regen_data() for s in sequences], compress)
    if raw_nt_path:
        write_fasta(
            raw_nt_path / f"{gene}.nt.fa",
            [s.seq_with_regen_data(nt=True) for s in sequences],
            compress,
        )


def generate_raw(
    seq_set: SequenceSet,
    processes: int,
    raw_path: Path,
    raw_nt_path: Path | None,
    compress: bool,
):
    """Write raw FASTA files for every gene in the set, and only those."""
    sequences = seq_set.get_gene_dict()

    # Rewritten from the current input every run: a gene no longer in it, or a
    # copy with the other extension (aln_function reads .fa first), must not stay.
    rmtree(raw_path, ignore_errors=True)
    if raw_nt_path:
        rmtree(raw_nt_path, ignore_errors=True)

    raw_path.mkdir(exist_ok=True)
    if raw_nt_path:
        raw_nt_path.mkdir(exist_ok=True)

    args_list = [
        (gene, fasta, raw_path, raw_nt_path, compress)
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


def _aln_matches_raw(aln_file, raw_seqs):
    """True when a cached alignment holds exactly these raw records (headers cut at 127, as clustal does)."""
    def ungapped(records):
        return {h[:127]: seq.replace("-", "").upper() for h, seq in records}
    return ungapped(parse_fasta(aln_file, True)) == ungapped(raw_seqs)


@log_worker_errors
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
    if existing_aln is not None and not _aln_matches_raw(existing_aln, raw_seqs):
        logv(f"Input changed for {args.gene}; realigning", level=2)
        existing_aln.unlink()
        existing_aln = None

    if existing_aln is None:
        logv(f"Generating: {args.gene}", level=2)
        if not raw_fa.exists():
            raise FileNotFoundError(f"Raw file {raw_fa} does not exist")
        if len(raw_seqs) == 1:
            # A single sequence can't be aligned; pass it straight through.
            # Keep it in memory (like the famsa branch) rather than writing and
            # re-reading -- write_fasta appends ".gz" under compression, so the
            # old write-then-parse round-trip looked for a path that didn't
            # exist and crashed at parse_fasta below.
            aligned_seqs = raw_seqs
        elif args.align_method == "famsa":
            aligned_seqs = famsa_align(raw_seqs, args.align_threads)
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
        h = xxhash.xxh3_64((component + rec.seq).encode()).hexdigest()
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
        n for n, l in zip(aligned_result, lengths)
        if l >= med_len * min_length
    ]

    # Edge culling
    cull_result: dict = {}
    if args.do_cull:
        cull_result, aligned_result = cull(aligned_result, args.cull_percent, args.has_nt)

    # Violation filter
    violation_log: list[str] = []
    if not args.skip_violation_filter:
        aligned_result, violation_log = severe_violation(aligned_result)

    # Drop extremely short (<10 non-gap AA)
    aligned_result = [
        r for r in aligned_result
        if len(r.seq) - r.seq.count("-") >= 10
    ]

    # Build first trimmed output
    nt_result = []
    if args.has_nt:
        trimmed_headers = {r.header for r in aligned_result}
        for seq in sequences:
            if seq.header in trimmed_headers:
                _apply_nt_culling(seq, cull_result, {})
                nt_result.append((seq.header, seq.nt_sequence))

    write_fasta(trimmed_path, [(r.header, r.seq) for r in aligned_result], args.compress)
    if nt_result:
        write_fasta(nt_trimmed_path, nt_result, args.compress)

    # Distance filter (local check)
    passed = aligned_result
    failed: list[AlignedRecord] = []

    if not args.skip_deviation_filter:
        passed, failed = run_local_check(
            aligned_result, sequences, args.local_check_drop, args.local_check_whole_gap,
        )
        # NT is stored ungapped and an all-gap column holds no residues, so NT needs no matching change.
        delete_empty_columns(passed)

    # Optional realignment of passing sequences
    realign_cull: dict = {}
    if args.realign:
        if len(passed) == 1:
            realigned = {r.header: r.seq for r in passed}
        elif args.align_method == "famsa":
            realigned = dict(famsa_align([(r.header, r.seq) for r in passed]))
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

        for rec in passed:
            rec.seq = realigned[rec.header]
            rec.remake_indices()
        # Realignment makes new columns, so edge-cull the new alignment.
        if args.do_cull:
            realign_cull, passed = cull(passed, args.cull_percent, args.has_nt)

    # Internal culling runs after the kicks and any realignment, so each column's
    # gap fraction is judged on the sequences that are kept.
    internal_result: dict = {}
    if args.do_internal and passed:
        internal_result, passed = internal_cull(passed, args.cull_internal, args.has_nt)
    passed = [r for r in passed if len(r.seq) - r.seq.count("-") >= 10]

    # Final cleaned output: sequences in input order, carrying their cleaned alignment
    clean_dict = {r.header: r.seq for r in passed}
    output: list[Sequence] = []
    nt_result = []
    for seq in sequences:
        if seq.header in clean_dict:
            seq.aa_sequence = clean_dict[seq.header]
            if args.has_nt:
                _apply_nt_culling(seq, realign_cull, internal_result)
                nt_result.append((seq.header, seq.nt_sequence))
            output.append(seq)

    clean_file = args.cleaned_path / f"{args.gene}.aln.fa"
    clean_nt_file = args.cleaned_nt_path / f"{args.gene}.nt.aln.fa"

    write_fasta(clean_file, [(r.header, r.seq) for r in passed], args.compress)
    if nt_result:
        write_fasta(clean_nt_file, nt_result, args.compress)

    log = [
        f"{r.header.split()[0]},{r.end - r.start},{r.fail},{r.mean},{r.all_mean},{r.gene}\n"
        for r in failed
    ]

    return args.gene, output, duped_headers, log, violation_log, splice_log


def generate_aln(
    seq_set: SequenceSet,
    align_method: str,
    align_threads: int,
    overwrite: bool,
    processes: int,
    set_path: Path,
    raw_path: Path,
    do_cull: bool,
    do_internal: bool,
    cull_internal: float,
    cull_percent: float,
    has_nt: bool,
    skip_deviation_filter: bool,
    skip_violation_filter: bool,
    realign: bool,
    skip_splice: bool,
    compress: bool,
    local_check_drop: float,
    local_check_whole_gap: float,
) -> SequenceSet:
    """Align, filter, and clean all genes. Returns updated SequenceSet."""
    sequences = seq_set.get_gene_dict()

    aln_path = set_path / "aln"
    if overwrite:
        rmtree(aln_path, ignore_errors=True)
    aln_path.mkdir(exist_ok=True)
    # A gene no longer in the input keeps no alignment: aln/ is read when cleaned/ is absent.
    for f in aln_path.iterdir():
        if f.name.endswith((".aln.fa", ".aln.fa.gz")) and f.name.split(".aln.fa")[0] not in sequences:
            f.unlink()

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
                do_cull, do_internal, cull_percent,
                cull_internal, has_nt, skip_deviation_filter,
                skip_violation_filter, realign, skip_splice,
                compress, local_check_drop, local_check_whole_gap,
            ),
            fasta,
        ))

    if caller_threads > 1:
        with Pool(caller_threads) as pool:
            components = pool.starmap(aln_function, aln_args_list)
    else:
        components = [aln_function(*a) for a in aln_args_list]

    clean_log_out, splice_log_out, violation_log_out = [], [], []
    aligned_genes, dupes_in_genes = {}, {}
    for gene, aligned_seqs, dupe_headers, dist_log, viol_log, spl_log in components:
        dupes_in_genes[gene] = dupe_headers
        aligned_genes[gene] = aligned_seqs
        clean_log_out.extend(dist_log)
        splice_log_out.extend(spl_log)
        violation_log_out.extend(viol_log)

    # Attach the aligned sequences and drop each gene's duplicate records. This is
    # bookkeeping only, so it runs here rather than round-tripping through a pool.
    merged = SequenceSet(seq_set.name)
    merged.has_nt = seq_set.has_nt
    merged.has_aligned = True
    for gene, gene_sequences in sequences.items():
        dupes = dupes_in_genes[gene]
        merged.sequences.extend(s for s in gene_sequences if s.header not in dupes)
        merged.aligned_sequences[gene] = aligned_genes[gene]

    logv("Writing Aln to RocksDB")

    if not skip_deviation_filter:
        (set_path / "cleaned.log").write_text("".join(clean_log_out))
    (set_path / "splice.log").write_text("".join(splice_log_out))
    (set_path / "violations.log").write_text(
        "Gene,Upper Bound,Header,Difference\n" + "\n".join(violation_log_out)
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
        run_tool(
            ["diamond", "makedb", "--in", fp.name, "--db", str(db_file),
             "--threads", str(processes)],
            "diamond makedb",
        )

    return target_to_taxon


# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

SETS_DIR: Path | None = None


def _is_fasta_file(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in FASTA_SUFFIXES)


@log_worker_errors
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

        counter = Counter()

        # Detect multi-headers
        headers: set[str] = set()
        multiheaders: set[str] = set()
        if not gfm and not skip_multi_headers:
            with _open_fasta(raw_file) as fp:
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

        for desc, seq in parse_fasta(raw_file):
            _parse_one_record(
                desc, seq, raw_file, gfm, multiheaders, counter,
                taxon_to_kick, nt_seqs, subset, exclusive_refs,
            )

    return subset, exclusive_refs


def _open_fasta(p):
    """Open a fasta for text reading, decompressing .gz on the fly.

    This replaces decompressing the whole file to a temp path and reading
    that back twice; both readers below take a handle.
    """
    return isal_gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def _parse_one_record(
    desc, seq, raw_file, gfm, multiheaders, counter,
    taxon_to_kick, nt_seqs, subset, exclusive_refs,
):
    """Parse one FASTA record into *subset* (mutates in place)."""

    def _dedup_header(header):
        if header in multiheaders:
            counter[header] += 1
            return f"{header}_{counter[header]}"
        multiheaders.add(header)
        return header

    if gfm:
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
            Sequence(None, header, seq, nt_seqs.get(desc), taxon, gene)
        )

    elif "{" in desc and "organism_name" in desc:
        header, raw_data = desc.split(" {", 1)
        header = header.replace(" ", "_")
        raw_data = "{" + raw_data
        header = _dedup_header(header)

        try:
            data = json.decode(raw_data)
        except DecodeError:
            # Not strict JSON (e.g. a Python dict repr): normalise, then retry.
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
                seq, nt_seqs.get(desc), taxon, gene,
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
            Sequence(header, header, seq, nt_seqs.get(desc), taxid, gene)
        )


# ---------------------------------------------------------------------------
# Input directory resolution
# ---------------------------------------------------------------------------


def _resolve_inputs(input_file: str, nt_input: str | None, sealed: list):
    """Resolve input_file (possibly a directory) into (aa_path, nt_path) pairs.

    Stage folders found sealed are unpacked and appended to ``sealed``.
    """
    if not os.path.isdir(input_file):
        return [(input_file, nt_input)]

    def _open(stage_root):
        if is_sealed(stage_root):
            sealed.append(stage_root)
            ensure_available(stage_root)

    for subdir in ("merge", "align"):
        _open(os.path.join(input_file, subdir))
        candidate = os.path.join(input_file, subdir, "aa")
        if os.path.exists(candidate):
            return [(candidate, os.path.join(input_file, subdir, "nt"))]

    # Super-directory: each child has merge/aa
    subdirs = os.listdir(input_file)
    for d in subdirs:
        _open(os.path.join(input_file, d, "merge"))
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


def store_reference_orders(set_path: Path, processes: int) -> bool:
    """Write ``getall:reforder`` into an existing set's RocksDB."""
    if not (set_path / "rocksdb").exists():
        logv(f"Fatal: no RocksDB at {set_path}; build the set with --diamond first", level=0)
        return False
    orders = orthoset_orders(str(set_path), processes)
    rocksdb = wrap_rocks.RocksDB(str(set_path / "rocksdb"))
    rocksdb.put_bytes("getall:reforder", json.Encoder().encode(orders))
    rocksdb.close()
    logv(f"Stored the reference order of {len(orders)} genes", level=0)
    return True


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main(args) -> bool:

    global SETS_DIR
    SETS_DIR = Path(args.orthoset_dir)

    set_name = args.set
    if not set_name:
        logv("Fatal: Missing set name (-s)", level=0)
        assume = os.path.basename(args.INPUT).split(".")[0].replace(" ", "_")
        answer = input(
            f"Use input filename as set name? ({assume}) (y/n): "
        ).lower()
        if answer == "y":
            set_name = assume
        else:
            return False

    if getattr(args, "ref_order_only", False):
        return store_reference_orders(SETS_DIR / set_name, args.processes)

    # Load kick list
    kick: set[str] = set()
    if args.kick:
        if not os.path.exists(args.kick):
            logv(f"Warning: Kick file {args.kick} does not exist, ignoring", level=0)
        else:
            kick = _load_file_set(args.kick)
            logv(f"Found {len(kick)} taxon to kick.")

    # Load non-coding gene list
    nc_genes: set[str] = set()
    if args.non_coding_genes:
        if not os.path.exists(args.non_coding_genes):
            logv(f"Warning: NC gene file {args.non_coding_genes} does not exist, ignoring", level=0)
        else:
            with open(args.non_coding_genes) as fh:
                nc_genes = set(fh.read().splitlines())
            logv(f"Found {len(nc_genes)} non-coding genes.")

    input_file = args.INPUT
    print(input_file)
    if not input_file or not os.path.exists(input_file):
        logv("Fatal: Input file not defined or does not exist (-i)", level=0)
        return False

    align_method = args.align_method
    align_threads = args.align_threads
    nt_input = args.nt_input
    processes = args.processes
    overwrite = args.overwrite
    do_align = args.align or args.all
    do_count = args.count or args.all
    do_diamond = args.diamond or args.all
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

    sealed_inputs = []
    inputs = _resolve_inputs(input_file, nt_input, sealed_inputs)

    for inp_file, inp_nt in inputs:
        logv(f"Reading files from {inp_file}")

        ext = inp_file.rsplit(".", 1)[-1]

        if ext == "fa" and os.path.isfile(inp_file):
            logv("Input Detected: Single fasta")
            subset, exc = generate_subset(
                [inp_file], kick, args.skip_multi_headers, gfm
            )
            exclusive_refs.update(exc)
            this_set.absorb(subset)

        elif ext in SQLITE_EXTENSIONS:
            # an ortholog set in Orthograph's SQLite schema (Petersen et al. 2017)
            logv("Input Detected: Legacy SQL database")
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
            logv("Input Detected: Folder containing Fasta")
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

            logv(f"Generating {processes} subsets of ~{per_thread} files each")
            if processes == 1:
                subsets = [generate_subset(*c) for c in chunks]
            else:
                with Pool(processes) as pool:
                    subsets = pool.starmap(generate_subset, chunks)

            logv("Merging subsets")
            for subset, exc in subsets:
                exclusive_refs.update(exc)
                this_set.absorb(subset)

    logv("Got input!")

    raw_path = set_path / "raw"
    raw_nt_path = (set_path / "raw_nt") if this_set.has_nt else None
    if raw_nt_path is None:
        # An earlier build's NT, which this input no longer has.
        rmtree(set_path / "raw_nt", ignore_errors=True)

    logv("Generating raw")
    generate_raw(this_set, processes, raw_path, raw_nt_path, args.compress)

    if do_align or do_cull:
        logv("Generating aln")
        this_set = generate_aln(
            this_set, align_method, align_threads, overwrite, processes,
            set_path, raw_path, do_cull, do_internal, cull_internal,
            cull_percent, this_set.has_nt, skip_deviation_filter,
            skip_violation_filter, realign, args.skip_splice, args.compress,
            args.local_check_drop, args.local_check_whole_gap,
        )

    target_to_taxon = None
    if do_diamond:
        logv("Making Diamond DB")
        target_to_taxon = make_diamonddb(this_set, processes)

    if do_count:
        logv("Generating taxon stats")
        counts = this_set.get_gene_taxon_count()
        with open(set_path / "taxon_stats.csv", "w") as fp:
            fp.write("taxon,count\n")
            for taxon, cnt in counts.most_common():
                fp.write(f"{taxon},{cnt}\n")

    logv("Writing core sequences to RocksDB")
    if do_diamond:
        # Every key is rewritten below, so start empty: getcore keys of genes no
        # longer in the input would otherwise stay. Without --diamond the earlier
        # targetreference must stay with the diamond DB it describes.
        rmtree(set_path / "rocksdb", ignore_errors=True)
    rocksdb = wrap_rocks.RocksDB(str(set_path / "rocksdb"))
    encoder = json.Encoder()

    rocksdb.put_bytes("getall:taxoninset", encoder.encode(this_set.get_taxon_in_set()))
    rocksdb.put_bytes("getall:nc_genes", ",".join(nc_genes).encode())
    rocksdb.put_bytes("getall:exclusive_refs", ",".join(exclusive_refs).encode())

    if target_to_taxon is not None:
        rocksdb.put_bytes("getall:targetreference", encoder.encode(target_to_taxon))
        logv("Ordering references of genes over the group size")
        rocksdb.put_bytes("getall:reforder", encoder.encode(orthoset_orders(str(set_path), processes)))

    for gene, data in this_set.get_core_sequences().items():
        rocksdb.put_bytes(f"getcore:{gene}", encoder.encode(data))
    # The core sequences land as a pile of overlapping L0 SSTs, and close()
    # cancels the background compaction that would merge them. Left that way,
    # every getcore lookup in the reporter probes each L0 file (decompressing
    # a ~600 KB block per file, no bloom filter on older sets): ~7 ms a gene
    # instead of ~0.5 ms, ~20 s per taxa. Compact once here, while we still
    # hold the handle read-write.
    logv("Compacting RocksDB")
    rocksdb.compact_range()
    rocksdb.close()  # flushes then releases the handle

    for stage_root in sealed_inputs:
        seal(stage_root, True)

    log_step("Done!", elapsed=True)
    return True
