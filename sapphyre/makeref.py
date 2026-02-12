from json import dumps
import re
import os
import sqlite3
from collections import Counter, defaultdict, namedtuple
from itertools import combinations
from math import ceil, floor
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import copyfile, copyfileobj, rmtree
from statistics import median
from tempfile import NamedTemporaryFile

from isal import igzip as isal_gzip

import wrap_rocks
import xxhash
from Bio import SeqIO
from msgspec import DecodeError, json
from sapphyre_tools import (
    constrained_distance,
    find_index_pair,
    get_overlap,
    blosum62_distance,
)
import numpy as np
import pyfamsa

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.parsers import parse_fasta, write_fasta
from .utils.core import get_temp_dir, printv


alnArgs = namedtuple(
    "alnArgs",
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


class aligned_record:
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

    def __init__(self, header, seq, gene):
        """Initialize a aligned_record instance.

        Args:
        ----
            header (Any): Value for header.
            seq (Any): Value for seq.
            gene (Any): Gene identifier.
        Returns:
        -------
            None: None.
        """
        self.header = header
        self.raw_header = header
        self.seq = seq
        self.start, self.end = find_index_pair(seq, "-")
        self.half = len(seq) // 2
        self.first_start, self.first_end = find_index_pair(seq[0 : self.half], "-")
        s_start, s_end = find_index_pair(seq[self.half : self.end], "-")
        self.second_start, self.second_end = s_start + self.half, s_end + self.half
        self.distances = []
        self.mean = None
        self.all_mean = None
        self.gene = gene
        self.fail = None

    def remake_indices(self):
        """Recompute cached alignment boundary indices for this record.

        Args:
        ----
            None
        Returns:
        -------
            None: None.
        """
        self.start, self.end = find_index_pair(self.seq, "-")
        self.half = len(self.seq) // 2
        self.first_start, self.first_end = find_index_pair(self.seq[0 : self.half], "-")
        s_start, s_end = find_index_pair(self.seq[self.half : self.end], "-")
        self.second_start, self.second_end = s_start + self.half, s_end + self.half


VALID_CHARACTERS = {
    "S",
    "T",
    "J",
    "G",
    "N",
    "W",
    "M",
    "E",
    "R",
    "F",
    "V",
    "P",
    "Y",
    "B",
    "K",
    "I",
    "Q",
    "C",
    "Z",
    "L",
    "O",
    ".",
    "D",
    "H",
    "X",
    "*",
    "A",
}


class Sequence:
    __slots__ = (
        "raw_head",
        "header",
        "aa_sequence",
        "nt_sequence",
        "taxon",
        "gene",
    )

    def __init__(self, raw_head, header, aa_sequence, nt_sequence, taxon, gene) -> None:
        """Initialize a Sequence instance.

        Args:
        ----
            raw_head (Any): Value for raw head.
            header (Any): Value for header.
            aa_sequence (Any): Value for aa sequence.
            nt_sequence (Any): Value for nt sequence.
            taxon (Any): Value for taxon.
            gene (Any): Gene identifier.
        Returns:
        -------
            None: None.
        """
        self.raw_head = raw_head
        self.header = header
        self.aa_sequence = aa_sequence.replace("-", "").upper().replace("U", "X")
        self.nt_sequence = (
            nt_sequence if nt_sequence is None else nt_sequence.replace("-", "").upper()
        )
        invalid_characters = set(self.aa_sequence) - VALID_CHARACTERS
        if invalid_characters:
            raise ValueError(
                f"Invalid characters in sequence {self.header}, {invalid_characters}"
            )
        self.taxon = taxon
        self.gene = gene

    def raw_seq(self):
        """Returns the unaligned aa sequence.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for raw seq.
        """
        return self.aa_sequence.replace("-", "")

    def to_tuple(self):
        """Returns the record tuple (header, aa_sequence).

        Args:
        ----
            None
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        return self.header, self.aa_sequence

    def seq_with_regen_data(self, nt=False):
        """Returns the sequence with the organism name and pub_og_id present for regeneration.

        Args:
        ----
            nt (Any): Value for nt.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """

        sequence = self.nt_sequence if nt else self.aa_sequence

        if self.raw_head:
            return self.raw_head, sequence

        return (
            f"{self.header}"
            + ' {"organism_name": "'
            + self.taxon
            + '", "pub_og_id": "'
            + self.gene
            + '"}',
            sequence,
        )

    def __str__(self) -> str:
        """Return a string representation of this object.

        Args:
        ----
            None
        Returns:
        -------
            str: Computed result for   str  .
        """
        return f">{self.header}\n{self.aa_sequence}\n"


class Sequence_Set:
    def __init__(self, name) -> None:
        """Initialize a Sequence_Set instance.

        Args:
        ----
            name (Any): Value for name.
        Returns:
        -------
            None: None.
        """
        self.name = name
        self.sequences = []
        self.aligned_sequences = {}
        self.has_aligned = False
        self.has_nt = False

    def add_sequence(self, seq: Sequence) -> None:
        """Adds a sequence to the set.

        Args:
        ----
            seq (Sequence): Sequence value for seq.
        Returns:
        -------
            None: None.
        """
        if not self.has_nt and seq.nt_sequence:
            self.has_nt = True
        self.sequences.append(seq)

    def get_aligned_sequences(self) -> dict:
        """Returns the aligned sequences dict.

        Args:
        ----
            None
        Returns:
        -------
            dict: Computed result for get aligned sequences.
        """
        return self.aligned_sequences

    def get_taxon_present(self) -> set:
        """Returns a set of all taxon present.

        Args:
        ----
            None
        Returns:
        -------
            set: Computed result for get taxon present.
        """
        return {seq.taxon for seq in self.sequences}

    def get_gene_taxon_count(self) -> Counter:
        """Returns the count of genes present for each taxon.

        Args:
        ----
            None
        Returns:
        -------
            Counter: Computed result for get gene taxon count.
        """
        data = defaultdict(set)

        for seq in self.sequences:
            data[seq.taxon].add(seq.gene)

        return Counter({taxon: len(genes) for taxon, genes in data.items()})

    def kick_dupes(self, headers):
        """Kicks sequences with headers in the headers list.

        Args:
        ----
            headers (Any): Value for headers.
        Returns:
        -------
            None: None.
        """
        self.sequences = [i for i in self.sequences if i.header not in headers]

    def get_taxon_in_set(self) -> list:
        """Returns every taxon contained in the set.

        Args:
        ----
            None
        Returns:
        -------
            list: Computed result for get taxon in set.
        """
        data = set()
        for sequence in self.sequences:
            data.add(sequence.taxon)

        return list(data)

    def get_genes(self) -> list:
        """Returns every gene contained in the set.

        Args:
        ----
            None
        Returns:
        -------
            list: Computed result for get genes.
        """
        data = set()
        for sequence in self.sequences:
            data.add(sequence.gene)

        return list(data)

    def get_gene_dict(self, raw=False) -> dict:
        """Returns a dictionary with every gene and its corresponding sequences.

        Args:
        ----
            raw (Any): Value for raw.
        Returns:
        -------
            dict: Computed result for get gene dict.
        """
        data = {}
        for sequence in self.sequences:
            if raw:
                data.setdefault(sequence.gene, []).append(sequence)
            else:
                data.setdefault(sequence.gene, []).append(str(sequence))

        return data

    def get_core_sequences(self) -> dict:
        """Returns a dictionary of every gene and its corresponding taxon, headers and sequences.

        Args:
        ----
            None
        Returns:
        -------
            dict: Computed result for get core sequences.
        """
        core_sequences = {}
        from_sequence_list = (
            [item for sublist in self.aligned_sequences.values() for item in sublist]
            if self.has_aligned
            else self.sequences
        )
        for sequence in from_sequence_list:
            core_sequences.setdefault(sequence.gene, {}).setdefault("aa", []).append(
                (
                    sequence.taxon,
                    sequence.header,
                    (
                        sequence.aa_sequence
                        if not self.has_aligned
                        else sequence.raw_seq()
                    ),
                ),
            )
            core_sequences.setdefault(sequence.gene, {}).setdefault("nt", [])
            if sequence.nt_sequence:
                core_sequences[sequence.gene]["nt"].append(
                    (
                        sequence.taxon,
                        sequence.header,
                        (
                            sequence.aa_sequence
                            if not self.has_aligned
                            else sequence.raw_seq()
                        ),
                    ),
                )

        return core_sequences

    def get_diamond_data(self):
        """Returns the data required to generate a diamond database.

        Args:
        ----
            None
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        diamond_data = []
        target_to_taxon = {}
        from_sequence_list = (
            [item for sublist in self.aligned_sequences.values() for item in sublist]
            if self.has_aligned
            else self.sequences
        )
        for seq in from_sequence_list:
            aaseq = seq.raw_seq() if self.has_aligned else seq.aa_sequence
            key = f"{seq.gene}|{seq.header}"
            diamond_data.append(f">{key}\n{aaseq}\n")
            target_to_taxon[key] = seq.gene, seq.taxon, len(aaseq)

        return "".join(diamond_data), target_to_taxon

    def __str__(self) -> str:
        """Return a string representation of this object.

        Args:
        ----
            None
        Returns:
        -------
            str: Computed result for   str  .
        """
        return "".join(map(str, self.sequences))

    def absorb(self, other):
        """Merges two sets together.

        Args:
        ----
            other (Any): Value for other.
        Returns:
        -------
            None: None.
        """
        if not self.has_aligned and other.has_aligned:
            self.has_aligned = other.has_aligned
        if not self.has_nt and other.has_nt:
            self.has_nt = other.has_nt
        for seq in other.sequences:
            self.sequences.append(seq)

        for gene, seqs in other.aligned_sequences.items():
            self.aligned_sequences[gene] = seqs

    def seperate(self, amount_of_subsets):
        """Splits the set into a number of subsets.

        Args:
        ----
            amount_of_subsets (Any): Value for amount of subsets.
        Returns:
        -------
            Any: Computed result for seperate.
        """
        subsets = []

        genes_present = self.get_genes()

        total_genes = len(genes_present)
        amount_per_subset = ceil(total_genes / amount_of_subsets)

        sequences = self.get_gene_dict(True)

        for i in range(amount_of_subsets):
            subset = Sequence_Set(f"{self.name}_{i}")
            genes = genes_present[
                (amount_per_subset * i) : (amount_per_subset * (i + 1))
            ]
            subset.sequences = [
                seq for gene in genes for seq in sequences.get(gene, [])
            ]

            subset.has_nt = self.has_nt
            subset.has_aligned = self.has_aligned
            subsets.append((subset, genes))
        return subsets


def internal_cull(records, cull_internal, has_nt):
    """Culls internal columns where the percentage of non-gap characters is greater than or equal to the percent argument.

    Args:
    ----
        records (Any): Sequence records to process.
        cull_internal (Any): Value for cull internal.
        has_nt (Any): Boolean flag controlling whether to nt.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    msa_length = len(records[0].seq)
    out = []
    cull_result = {}
    cull_positions = set()
    for i in range(msa_length):
        gap_fraction = sum(1 for rec in records if rec.seq[i] == "-") / len(records)
        if gap_fraction > cull_internal:
            continue

        cull_positions.add(i)

    for rec in records:
        if has_nt:
            actual_i = 0
            this_actual_culls = set()
            for i, let in enumerate(rec.seq[rec.start : rec.end], rec.start):
                if let == "-":
                    continue

                if i in cull_positions:
                    this_actual_culls.add(actual_i * 3)

                actual_i += 1

            cull_result[rec.header] = this_actual_culls

        new_seq = "".join(
            [rec.seq[i] for i in range(msa_length) if i not in cull_positions]
        )
        rec.seq = new_seq
        rec.remake_indices()
        out.append(rec)

    return cull_result, out


def cull(records, percent, has_nt):
    """Culls each edge of the sequences to a column where the percentage of non-gap characters is greater than or equal to the percent argument.

    Args:
    ----
        records (Any): Sequence records to process.
        percent (Any): Fraction/ratio used for percent.
        has_nt (Any): Boolean flag controlling whether to nt.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    msa_length = len(records[0].seq)
    out = []
    cull_result = {}

    for i in range(msa_length):
        cull_start = i
        if sum(1 for rec in records if rec.seq[i] != "-") / len(records) >= percent:
            break

    for i in range(msa_length - 1, 0, -1):
        cull_end = i
        if sum(1 for rec in records if rec.seq[i] != "-") / len(records) >= percent:
            break

    cull_end += 1  # include last bp
    for rec in records:
        new_record = aligned_record(rec.header, rec.seq[cull_start:cull_end], rec.gene)
        if (
            not any(letter != "-" for letter in rec.seq[cull_start:cull_end])
            or cull_start >= cull_end
        ):
            continue
        if has_nt:
            left_flank = rec.seq[:cull_start]
            right_flank = rec.seq[cull_end:]
            left_bp = len(left_flank) - left_flank.count("-")
            right_bp = len(right_flank) - right_flank.count("-")

            cull_result[rec.header] = left_bp, right_bp

        out.append(new_record)

    return cull_result, out


def generate_raw(
    set: Sequence_Set,
    overwrite,
    processes,
    verbosity,
    raw_path,
    raw_nt_path,
    compress,
):
    """Generates the .fa files for each gene in the set.

    Args:
    ----
        set (Sequence_Set): Sequence_Set value for set.
        overwrite (Any): Whether to overwrite existing outputs.
        processes (Any): Value for processes.
        verbosity (Any): Verbosity level.
        raw_path (Any): Path to raw.
        raw_nt_path (Any): Path to raw nt.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        None: None.
    """
    sequences = set.get_gene_dict(True)

    if overwrite:
        rmtree(raw_path, ignore_errors=True)
        if raw_nt_path:
            rmtree(raw_nt_path, ignore_errors=True)

    raw_path.mkdir(exist_ok=True)
    if raw_nt_path:
        raw_nt_path.mkdir(exist_ok=True)

    arguments = []
    for gene, fasta in sequences.items():
        arguments.append((gene, fasta, raw_path, raw_nt_path, verbosity, compress))

    if processes > 1:
        with Pool(processes) as pool:
            pool.starmap(raw_function, arguments)
    else:
        for argument in arguments:
            raw_function(*argument)


def raw_function(gene, sequences, raw_path, raw_nt_path, verbosity, compress):
    """Writes the sequences to a .fa file.

    Args:
    ----
        gene (Any): Gene identifier.
        sequences (Any): Sequence records to process.
        raw_path (Any): Path to raw.
        raw_nt_path (Any): Path to raw nt.
        verbosity (Any): Verbosity level.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        None: None.
    """
    raw_fa_file = raw_path.joinpath(gene + ".fa")
    if not raw_fa_file.exists():
        printv(f"Generating: {gene}", verbosity, 2)
        write_fasta(raw_fa_file, [i.seq_with_regen_data() for i in sequences], compress)
    if not raw_nt_path:
        return
    raw_nt_fa_file = raw_nt_path.joinpath(gene + ".nt.fa")
    if not raw_nt_fa_file.exists():
        write_fasta(
            raw_nt_fa_file, [i.seq_with_regen_data(True) for i in sequences], compress
        )


def mine_aln(subset, genes, aligned_sequence_dict, dupes_in_genes):
    """Attempt at speeding up aln write to memory.

    Args:
    ----
        subset (Any): Value for subset.
        genes (Any): Value for genes.
        aligned_sequence_dict (Any): Value for aligned sequence dict.
        dupes_in_genes (Any): Value for dupes in genes.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    genes_to_kick = []
    for gene in genes:
        dupe_headers = dupes_in_genes.get(gene)
        sequences = aligned_sequence_dict.get(gene)

        if dupe_headers:
            subset.kick_dupes(dupe_headers)

        subset.aligned_sequences[gene] = sequences

    return subset, genes_to_kick


def generate_aln(
    set: Sequence_Set,
    align_method,
    align_threads,
    overwrite,
    processes,
    verbosity,
    set_path,
    raw_path,
    do_cull,
    do_internal,
    cull_internal,
    cull_percent,
    has_nt,
    no_halves,
    skip_deviation_filter,
    skip_violation_filter,
    realign,
    taxon_set,
    kick_genes_percent,
    debug_halves,
    skip_splice,
    compress,
):
    """Generates the .aln.fa files for each gene in the set.

    Args:
    ----
        set (Sequence_Set): Sequence_Set value for set.
        align_method (Any): Value for align method.
        align_threads (Any): Value for align threads.
        overwrite (Any): Whether to overwrite existing outputs.
        processes (Any): Value for processes.
        verbosity (Any): Verbosity level.
        set_path (Any): Path to set.
        raw_path (Any): Path to raw.
        do_cull (Any): Boolean flag controlling whether to cull.
        do_internal (Any): Boolean flag controlling whether to internal.
        cull_internal (Any): Value for cull internal.
        cull_percent (Any): Fraction/ratio used for cull percent.
        has_nt (Any): Boolean flag controlling whether to nt.
        no_halves (Any): Boolean flag controlling whether to halves.
        skip_deviation_filter (Any): Boolean flag controlling whether to deviation filter.
        skip_violation_filter (Any): Boolean flag controlling whether to violation filter.
        realign (Any): Value for realign.
        taxon_set (Any): Value for taxon set.
        kick_genes_percent (Any): Fraction/ratio used for kick genes percent.
        debug_halves (Any): Value for debug halves.
        skip_splice (Any): Boolean flag controlling whether to splice.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        Any: Computed result for generate aln.
    """
    sequences = set.get_gene_dict(True)

    aln_path = set_path.joinpath("aln")

    if overwrite:
        rmtree(aln_path, ignore_errors=True)
    aln_path.mkdir(exist_ok=True)

    trimmed_path = set_path.joinpath("trimmed")
    if os.path.exists(trimmed_path):
        rmtree(trimmed_path)
    trimmed_path.mkdir(exist_ok=True)

    nt_trimmed_path = set_path.joinpath("trimmed_nt")
    if os.path.exists(nt_trimmed_path):
        rmtree(nt_trimmed_path)

    cleaned_path = set_path.joinpath("cleaned")
    if os.path.exists(cleaned_path):
        rmtree(cleaned_path)
    cleaned_first = Path(cleaned_path, "first")
    cleaned_second = Path(cleaned_path, "second")
    if os.path.exists(cleaned_first):
        rmtree(cleaned_first)
    if os.path.exists(cleaned_second):
        rmtree(cleaned_second)
    cleaned_path.mkdir(exist_ok=True)
    cleaned_first.mkdir(exist_ok=True)
    cleaned_second.mkdir(exist_ok=True)
    cleaned_nt_path = set_path.joinpath("cleaned_nt")
    if os.path.exists(cleaned_nt_path):
        rmtree(cleaned_nt_path)

    clean_log = set_path.joinpath("cleaned.log")
    splice_log_path = set_path.joinpath("splice.log")
    violation_log_path = set_path.joinpath("violations.log")

    if has_nt:
        cleaned_nt_path.mkdir(exist_ok=True)
        nt_trimmed_path.mkdir(exist_ok=True)

    arguments = []
    aligner_caller_threads = floor(processes / align_threads)
    for gene, fasta in sequences.items():
        arguments.append(
            (
                alnArgs(
                    gene,
                    raw_path,
                    aln_path,
                    trimmed_path,
                    nt_trimmed_path,
                    cleaned_path,
                    cleaned_nt_path,
                    align_method,
                    align_threads,
                    overwrite,
                    verbosity,
                    do_cull,
                    do_internal,
                    cull_percent,
                    cull_internal,
                    has_nt,
                    no_halves,
                    skip_deviation_filter,
                    skip_violation_filter,
                    realign,
                    debug_halves,
                    skip_splice,
                    compress,
                ),
                fasta,
            )
        )

    if aligner_caller_threads > 1:
        with Pool(aligner_caller_threads) as pool:
            aligned_sequences_components = pool.starmap(aln_function, arguments)
    else:
        aligned_sequences_components = []
        for argument in arguments:
            aligned_sequences_components.append(aln_function(*argument))

    set.has_aligned = True

    clean_log_out = []
    splice_log_out = []
    violation_log_out = []
    aligned_genes = {}
    dupes_in_genes = {}
    for (
        gene,
        aligned_sequences,
        dupe_headers,
        distance_log,
        violation_log,
        splice_log,
    ) in aligned_sequences_components:
        dupes_in_genes[gene] = dupe_headers
        aligned_genes[gene] = aligned_sequences
        clean_log_out.extend(distance_log)
        splice_log_out.extend(splice_log)
        violation_log_out.extend(violation_log)

    subsets = set.seperate(processes)

    arguments = []
    for subset, genes in subsets:
        this_align = {gene: aligned_genes[gene] for gene in genes}
        dupes = {gene: dupes_in_genes[gene] for gene in genes}

        arguments.append((subset, genes, this_align, dupes))

    if processes > 1:
        with Pool(processes) as pool:
            subsets = pool.starmap(mine_aln, arguments)
    else:
        subsets = []
        for arg in arguments:
            subsets.append(mine_aln(*arg))

    set = Sequence_Set(set.name)
    for subset, thread_genes_to_kick in subsets:
        set.absorb(subset)
        for gene in thread_genes_to_kick:
            print(f"Kicking {gene}")
            for path in [aln_path, trimmed_path, cleaned_path]:
                file = path.joinpath(f"{gene}.aln.fa")
                if file.exists():
                    file.unlink()
            for nt_path in [nt_trimmed_path, cleaned_nt_path]:
                file = nt_path.joinpath(f"{gene}.nt.aln.fa")
                if file.exists():
                    file.unlink()

    printv("Writing Aln to RocksdDB", verbosity, 1)

    if not skip_deviation_filter:
        with open(str(clean_log), "w") as f:
            f.write("".join(clean_log_out))

    with open(str(splice_log_path), "w") as f:
        f.write("".join(splice_log_out))

    with open(str(violation_log_path), "w") as f:
        f.write("Gene,Header,Upper Bound,Difference\n")
        f.write("\n".join(violation_log_out))

    return set


def short_seq_check(records: list, min_aa: int) -> tuple[list, list]:
    """Split records into sequences above or below the minimum AA length.

    Args:
    ----
        records (list): Sequence records to process.
        min_aa (int): int value for min aa.
    Returns:
    -------
        tuple[list, list]: Tuple containing computed output values.
    """
    too_short = []
    regular = []
    for record in records:
        seq = record.seq[record.start : record.end]
        data = len(seq) - seq.count("-")
        if data >= min_aa:
            regular.append(record)
        else:
            too_short.append(record)
    return regular, too_short


def filter_deviation(
    records: list, repeats: int, iqr_coefficient=1.0, floor=0.03, min_aa=0
) -> tuple:
    """Filter deviation.

    Args:
    ----
        records (list): Sequence records to process.
        repeats (int): int value for repeats.
        iqr_coefficient (Any): Value for iqr coefficient.
        floor (Any): Value for floor.
        min_aa (Any): Value for min aa.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    has_changed = True
    failed = []
    too_short = []
    if min_aa:
        records, too_short = short_seq_check(records, min_aa)
        if not records:
            return too_short, failed
    while has_changed and repeats > 0:
        repeats -= 1
        has_changed = False
        rec_medians = []
        for i, rec1 in enumerate(records):
            rd = [
                rec2
                for j, rec2 in enumerate(records)
                if j != i and min(rec1.end, rec2.end) > max(rec1.start, rec2.start)
            ]
            rd = [
                blosum62_distance(
                    rec1.seq[max(rec1.start, rec2.start) : min(rec1.end, rec2.end)],
                    rec2.seq[max(rec1.start, rec2.start) : min(rec1.end, rec2.end)],
                )
                for rec2 in rd
            ]
            rec_medians.append(median(rd))
        if not rec_medians:
            break
        q3, med, q1 = np.percentile(rec_medians, [75, 50, 25])
        cutoff = max(med + iqr_coefficient * (q3 - q1), floor)

        for i, record in enumerate(records):
            if not record.distances:
                too_short.append(record)
                records[i] = None
                continue
            avg = np.median(record.distances)
            record.mean = avg
            record.all_mean = cutoff
            record.distances = []
            if avg > cutoff:
                failed.append(record)
                records[i] = None
                has_changed = True
        records = [x for x in records if x]
    if min_aa:
        records.extend(too_short)
    return records, failed


def check_halves(
    references: list,
    repeats,
    distance_exponent,
    iqr_coefficient,
    floor,
    min_aa,
    out_dir,
    fasta_name,
    debug_halves,
):
    # repeats is the number of checks to do during the filter
    """Check halves.

    Args:
    ----
        references (list): list value for references.
        repeats (Any): Value for repeats.
        distance_exponent (Any): Value for distance exponent.
        iqr_coefficient (Any): Value for iqr coefficient.
        floor (Any): Value for floor.
        min_aa (Any): Value for min aa.
        out_dir (Any): Directory containing out.
        fasta_name (Any): Value for fasta name.
        debug_halves (Any): Value for debug halves.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    for ref in references:
        ref.start, ref.end = ref.first_start, ref.first_end

    if debug_halves:
        os.makedirs(Path(out_dir, "first"), exist_ok=True)
        first_path = Path(out_dir, "first", fasta_name)
        with open(first_path, "w") as f:
            for rec in references:
                f.write(f">{rec.header}\n{rec.seq[0:rec.half]}\n")

    # run check on first half
    references, first_failing = filter_deviation(
        references, repeats, distance_exponent, iqr_coefficient, floor, min_aa
    )

    for ref in references:
        ref.start, ref.end = ref.first_start, ref.first_end
    # remake failed seqs for debug output

    for fail in first_failing:
        fail.fail = "first half"
    # swap seq and saved half
    for ref in references:
        ref.start, ref.end, ref.second_start, ref.second_end = (
            ref.second_start,
            ref.second_end,
            ref.start,
            ref.end,
        )
    if debug_halves:
        os.makedirs(Path(out_dir, "second"), exist_ok=True)
        second_path = Path(out_dir, "second", fasta_name)
        with open(second_path, "w") as f:
            for rec in references:
                f.write(f">{rec.header}\n{rec.seq[rec.half:]}\n")
    # check second half
    references, second_failing = filter_deviation(
        references, repeats, iqr_coefficient, floor, min_aa
    )

    # remake failed seqs for debug output
    for fail in second_failing:
        fail.fail = "second half"
    # remake passing refs for normal output
    for ref in references:
        ref.start, ref.end, ref.second_start, ref.second_end = (
            ref.second_start,
            ref.second_end,
            ref.start,
            ref.end,
        )
    return references, first_failing, second_failing


def delete_empty_columns(references: list[aligned_record], verbose=False) -> list[int]:
    """Iterates over each sequence and deletes columns
    that consist of 100% dashes.

    Args:
    ----
        raw_fed_sequences (list): List of tuples containing header and sequence
        verbose (bool): Whether to print verbose output
    Returns:
    -------
        tuple[list, list]: List of tuples containing header and sequence with empty columns removed and a list of positions to keep
    """
    sequence_length = len(references[0].seq)
    positions_to_keep = []
    for i in range(sequence_length):
        if any(ref.seq[i] != "-" for ref in references):
            positions_to_keep.append(i)

    for ref in references:
        try:
            ref.seq = "".join(ref.seq[x] for x in positions_to_keep)
            ref.remake_indices()
        except IndexError:
            if verbose:
                print(
                    f"WARNING: Sequence length is not the same as other sequences: {ref.header}"
                )
            continue
    return positions_to_keep


def delete_nt_columns(
    references: list[tuple[str, str]], to_keep: list[int]
) -> list[tuple[str, str]]:
    """Delete NT columns.

    Args:
    ----
        references (list[tuple[str, str]]): list[tuple[str, str]] value for references.
        to_keep (list[int]): list[int] value for to keep.
    Returns:
    -------
        list[tuple[str, str]]: Computed result for delete nt columns.
    """
    headers = [ref_tuple[0] for ref_tuple in references]
    sequences = [ref_tuple[1] for ref_tuple in references]
    output_seqs = []
    for seq in sequences:
        output_seqs.append("".join([seq[x : x + 3] for x in to_keep]))
    result = list(zip(headers, output_seqs))
    return result


def del_cols(sequence, columns, nt=False):
    """Mask selected AA columns or NT codons with gap characters.

    Args:
    ----
        sequence (Any): Value for sequence.
        columns (Any): Value for columns.
        nt (Any): Value for nt.
    Returns:
    -------
        Any: Computed result for del cols.
    """
    if nt:
        seq = [sequence[i : i + 3] for i in range(0, len(sequence), 3)]
        for i in columns:
            seq[i] = "---"
        return "".join(seq)
    seq = list(sequence)
    for i in columns:
        seq[i] = "-"
    return "".join(seq)


def calculate_splice(kmer_a, kmer_b, overlap_start, candidate_consensus):
    """Calculate splice.

    Args:
    ----
        kmer_a (Any): Value for kmer a.
        kmer_b (Any): Value for kmer b.
        overlap_start (Any): Value for overlap start.
        candidate_consensus (Any): Value for candidate consensus.
    Returns:
    -------
        Any: Computed result for calculate splice.
    """
    best_index = None
    best_score = -1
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
    records: list[aligned_record],
    candidate_consensus,
    allowed_adjacency,
    maximum_overlap,
) -> None:
    """Splice overlap.

    Args:
    ----
        records (list[aligned_record]): Sequence records to process.
        candidate_consensus (Any): Value for candidate consensus.
        allowed_adjacency (Any): Value for allowed adjacency.
        maximum_overlap (Any): Value for maximum overlap.
    Returns:
    -------
        None: None.
    """
    logs = []
    merged_out = set()
    has_merge = {}
    component_dict = defaultdict(list)
    for record in records:
        component = record.header.split(":")[0]
        component_dict[component].append(record)

    for comp_records in component_dict.values():
        comp_records.sort(key=lambda x: x.start)

        merge_occured = True
        while merge_occured:
            merge_occured = False
            for record_a, record_b in combinations(comp_records, 2):
                if record_a.header in merged_out or record_b.header in merged_out:
                    continue
                overlap_coords = get_overlap(
                    record_a.start,
                    record_a.end,
                    record_b.start,
                    record_b.end,
                    -allowed_adjacency + 1,
                )
                if overlap_coords is None:
                    continue

                amount = overlap_coords[1] - overlap_coords[0]
                percent = amount / min(
                    (record_b.end - record_b.start), (record_a.end - record_a.start)
                )

                if percent > maximum_overlap:
                    continue

                if amount > 0:
                    kmer_a = record_a.seq[overlap_coords[0] : overlap_coords[1]]
                    kmer_b = record_b.seq[overlap_coords[0] : overlap_coords[1]]

                    if constrained_distance(kmer_a, kmer_b) == 0:
                        continue

                    splice_index = calculate_splice(
                        kmer_a, kmer_b, overlap_coords[0], candidate_consensus
                    )
                else:
                    splice_index = record_a.end

                if splice_index is not None:
                    # TODO Handle NT splice
                    record_a.seq = (
                        record_a.seq[:splice_index] + record_b.seq[splice_index:]
                    )
                    record_a.header = (
                        f"{record_a.header}&&{record_b.header.split(':')[1]}"
                    )
                    record_a.remake_indices()
                    merged_out.add(record_b.header)
                    merge_occured = True
                    logs.append(
                        f"Spliced {record_a.gene}|{record_a.header} and {record_b.gene}|{record_b.header} at {splice_index}\n"
                    )
                    break

    records = [i for i in records if i.header not in merged_out]
    for record in records:
        if "&&" in record.header:
            has_merge[record.raw_header] = record.header

    return records, has_merge, logs


def severe_violation(aligned_result, threshold=1.5, floor=0.2):
    """Drop records whose consensus distance exceeds an IQR-based bound.

    Args:
    ----
        aligned_result (Any): Value for aligned result.
        threshold (Any): Threshold used for threshold.
        floor (Any): Value for floor.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    violations = []
    node_matrix = defaultdict(list)
    for node in aligned_result:
        for i, let in enumerate(node.seq):
            if i >= node.start and i < node.end:
                node_matrix[i].append(let)
            else:
                node_matrix[i].append("?")

    this_consensus = "".join(
        Counter(node_matrix[i]).most_common(1)[0][0] for i in range(len(node_matrix))
    )
    differences = []
    for i, node in enumerate(aligned_result):
        node_kmer = node.seq[node.start : node.end]
        distance = constrained_distance(
            node_kmer, this_consensus[node.start : node.end]
        )
        if distance > 0:
            difference = distance / len(node_kmer)

            differences.append((i, difference))
    if differences:
        Q1 = np.percentile([i[1] for i in differences], 25)
        Q3 = np.percentile([i[1] for i in differences], 75)
        IQR = Q3 - Q1
        upper_bound = max((Q3 + (threshold * IQR)), floor)
        for i, difference in differences:
            node = aligned_result[i]
            if difference > upper_bound:
                violations.append(
                    f"{node.gene},{upper_bound},{node.header},{difference}"
                )
                aligned_result[i] = None

    aligned_result = [node for node in aligned_result if node is not None]
    return aligned_result, violations


def aln_function(
    this_args: alnArgs,
    sequences,
    min_length=0.5,
):
    """Calls the alignment program, runs some additional logic on the result and returns the aligned sequences.

    Args:
    ----
        this_args (alnArgs): alnArgs value for this args.
        sequences (Any): Sequence records to process.
        min_length (Any): Value for min length.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    raw_fa_file = this_args.raw_path.joinpath(this_args.gene + ".fa")
    if not raw_fa_file.exists():
        raw_fa_file = this_args.raw_path.joinpath(this_args.gene + ".fa.gz")
    aln_file = this_args.aln_path.joinpath(this_args.gene + ".aln.fa")
    if not aln_file.exists():
        aln_file = this_args.aln_path.joinpath(this_args.gene + ".aln.fa.gz")
    trimmed_path = this_args.trimmed_path.joinpath(this_args.gene + ".aln.fa")
    nt_trimmed_path = this_args.nt_trimmed_path.joinpath(this_args.gene + ".nt.aln.fa")

    trimmed_header_to_full = {}
    raw_seqs = list(parse_fasta(raw_fa_file))
    for header, _ in raw_seqs:
        trimmed_header_to_full[header[:127]] = header

    aligned_seqs = None
    if not aln_file.exists():
        printv(f"Generating: {this_args.gene}", this_args.verbosity, 2)

        if not raw_fa_file.exists():
            msg = f"Raw file {raw_fa_file} does not exist"
            raise FileNotFoundError(msg)
        if len(list(raw_seqs)) == 1:
            write_fasta(aln_file, raw_seqs, this_args.compress)
        elif this_args.align_method == "clustal":
            os.system(
                f"clustalo -i '{raw_fa_file}' -o '{aln_file}' --threads={this_args.align_threads} --force",
            )
        elif this_args.align_method == "mafft":
            os.system(
                f"mafft --quiet --anysymbol --legacygappenalty --thread {this_args.align_threads} '{raw_fa_file}' > '{aln_file}'"
            )
        if this_args.align_method == "famsa":
            famsa_sequences = [
                pyfamsa.Sequence(header.encode(), seq.encode())
                for header, seq in raw_seqs
            ]
            aligner = pyfamsa.Aligner(threads=this_args.align_threads)
            msa = aligner.align(famsa_sequences)
            aligned_seqs = [
                (sequence.id.decode(), sequence.sequence.decode()) for sequence in msa
            ]

    aligned_result = []
    aligned_dict = {}
    for header, seq in (
        aligned_seqs
        if aligned_seqs is not None and this_args.align_method == "famsa"
        else parse_fasta(aln_file, True)
    ):
        header = trimmed_header_to_full[header[:127]]
        aligned_result.append((header, seq.upper()))

    write_fasta(aln_file, aligned_result, this_args.compress)

    aligned_result = [
        aligned_record(header.split(" ")[0], seq, this_args.gene)
        for header, seq in aligned_result
    ]

    duped_headers = set()
    seq_hashes = set()
    for record in aligned_result:
        component = record.header.split(":")[0]
        seq_hash = xxhash.xxh3_64(component + record.seq).hexdigest()
        if seq_hash in seq_hashes:
            duped_headers.add(record.header)
        else:
            seq_hashes.add(seq_hash)

    if duped_headers:
        aligned_result = [i for i in aligned_result if i.header not in duped_headers]

    cand_consensus = defaultdict(list)
    for record in aligned_result:
        for i, let in enumerate(record.seq[record.start : record.end], record.start):
            if let != "-":
                cand_consensus[i].append(let)

    splice_log = []
    if not this_args.skip_splice:
        allowed_adjacency = 3  # Allow x bp of non-overlapping adjacent bp to merge
        maximum_overlap = 0.5
        aligned_result, merged_header, splice_log = splice_overlap(
            aligned_result, cand_consensus, allowed_adjacency, maximum_overlap
        )

        for seq in sequences:
            if seq.header in merged_header:
                seq.header = merged_header[seq.header]
    lengths = []
    for node in aligned_result:
        lengths.append(len(node.seq) - node.seq.count("-"))

    median_length = median(lengths)

    aligned_result = [
        node
        for node in aligned_result
        if len(node.seq) - node.seq.count("-") >= median_length * min_length
    ]

    cull_result = {}
    if this_args.do_cull:
        cull_result, aligned_result = cull(
            aligned_result, this_args.cull_percent, this_args.has_nt
        )

    violation_log = []
    if not this_args.skip_violation_filter:
        aligned_result, violation_log = severe_violation(aligned_result)

    internal_result = {}
    if this_args.do_internal:
        internal_result, aligned_result = internal_cull(
            aligned_result, this_args.cull_internal, this_args.has_nt
        )

    fails = set()
    for i, record in enumerate(aligned_result):
        if len(record.seq) - record.seq.count("-") < 10:
            fails.add(i)

    aligned_dict = {
        rec.header: rec.seq for i, rec in enumerate(aligned_result) if i not in fails
    }

    output = []
    nt_result = []
    for seq in sequences:
        if seq.header in aligned_dict:
            seq.aa_sequence = aligned_dict[seq.header]

            if this_args.has_nt:
                if cull_result:
                    left_bp_remove, right_bp_remove = cull_result.get(
                        seq.header, (0, 0)
                    )
                    if left_bp_remove:
                        seq.nt_sequence = seq.nt_sequence[left_bp_remove:]
                    if right_bp_remove:
                        seq.nt_sequence = seq.nt_sequence[:-right_bp_remove]

                if internal_result:
                    remove_set = internal_result.get(seq.header, set())
                    seq.nt_sequence = "".join(
                        seq.nt_sequence[i : i + 3]
                        for i in range(0, len(seq.nt_sequence), 3)
                        if i not in remove_set
                    )
                nt_result.append((seq.header, seq.nt_sequence))

            output.append(seq)

    trimmed_output = [(rec.header, rec.seq) for rec in aligned_result]
    write_fasta(trimmed_path, trimmed_output, this_args.compress)
    if nt_result:
        write_fasta(nt_trimmed_path, nt_result, this_args.compress)

    FULLSEQ_DISTANCE_EXPONENT = 2.0
    HALFSEQ_DISTANCE_EXPONENT = 2.0
    FULLSEQ_IQR_COEFFICIENT = 2
    HALFSEQ_IQR_COEFFICIENT = 2
    FULLSEQ_CUTOFF_FLOOR = 0.03
    HALFSEQ_CUTOFF_FLOOR = 0.05

    FULLSEQ_REPEATS = 2
    HALFSEQ_REPEATS = 1
    MIN_AA = 15

    log = []
    passed = aligned_result
    failed = []
    to_keep = None
    to_keep2 = None
    if not this_args.skip_deviation_filter:
        passed, failed = filter_deviation(
            aligned_result,
            FULLSEQ_REPEATS,
            FULLSEQ_IQR_COEFFICIENT,
            FULLSEQ_CUTOFF_FLOOR,
            MIN_AA,
        )
        for fail in failed:
            fail.fail = "full"
        to_keep = delete_empty_columns(passed)
    if this_args.realign:
        if len(passed) == 1:
            realigned_sequences = {rec.header: rec.seq for rec in passed}
        elif this_args.align_method == "famsa":
            pyfamsa_sequences = [
                pyfamsa.Sequence(rec.header.encode(), rec.seq.encode())
                for rec in passed
            ]
            aligner = pyfamsa.Aligner(threads=1)
            msa = aligner.align(pyfamsa_sequences)
            realigned_sequences = {
                sequence.id.decode(): sequence.sequence.decode() for sequence in msa
            }
        else:
            with (
                NamedTemporaryFile(dir=get_temp_dir()) as temp,
                NamedTemporaryFile(dir=get_temp_dir()) as final_file,
            ):
                write_fasta(
                    temp.name,
                    [(rec.header, rec.seq.replace("-", "")) for rec in passed],
                    False,
                )

                if this_args.align_method == "clustal":
                    os.system(
                        f"clustalo -i '{temp.name}' -o '{final_file.name}' --threads=1 --force",
                    )
                elif this_args.align_method == "mafft":
                    os.system(
                        f"mafft --quiet --anysymbol --legacygappenalty --thread 1 '{temp.name}' > '{final_file.name}'"
                    )

                realigned_sequences = {}
                for header, seq in parse_fasta(final_file.name, True):
                    realigned_sequences[header] = seq

        cull_result = {}
        if this_args.do_cull:
            cull_result, passed = cull(passed, this_args.cull_percent, this_args.has_nt)

        for record in passed:
            if cull_result:
                left_bp_remove, right_bp_remove = cull_result.get(record.header, (0, 0))
                if left_bp_remove:
                    record.nt_sequence = record.nt_sequence[left_bp_remove:]
                if right_bp_remove:
                    record.nt_sequence = record.nt_sequence[:-right_bp_remove]
            record.seq = realigned_sequences[record.header]
            record.remake_indices()

    if not this_args.skip_deviation_filter and not this_args.no_halves:
        passed, former, latter = check_halves(
            passed,
            HALFSEQ_REPEATS,
            HALFSEQ_DISTANCE_EXPONENT,
            HALFSEQ_IQR_COEFFICIENT,
            HALFSEQ_CUTOFF_FLOOR,
            MIN_AA,
            this_args.cleaned_path,
            this_args.gene + ".fa",
            this_args.debug_halves,
        )
        failed.extend(former)
        failed.extend(latter)
        to_keep2 = delete_empty_columns(passed)

    clean_dict = {rec.header: rec.seq for rec in passed}

    output = []
    nt_result = []
    for seq in sequences:
        if seq.header in clean_dict:
            seq.aa_sequence = clean_dict[seq.header]

            if this_args.has_nt:
                nt_result.append((seq.header, seq.nt_sequence))

            output.append(seq)
    if nt_result:
        if to_keep is not None:
            nt_result = delete_nt_columns(nt_result, to_keep)
        if not this_args.no_halves and to_keep2 is not None:
            nt_result = delete_nt_columns(nt_result, to_keep2)
    clean_file = this_args.cleaned_path.joinpath(this_args.gene + ".aln.fa")
    clean_nt_file = this_args.cleaned_nt_path.joinpath(this_args.gene + ".nt.aln.fa")

    write_fasta(
        clean_file, [(rec.header, rec.seq) for rec in passed], this_args.compress
    )
    if nt_result:
        write_fasta(clean_nt_file, nt_result, this_args.compress)

    log = [
        f"{r.header.split()[0]},{r.end-r.start},{r.fail},{r.mean},{r.all_mean},{r.gene}\n"
        for r in failed
    ]

    aligned_dict = {rec.header: rec.seq for rec in passed}

    output = []
    nt_result = []
    for seq in sequences:
        if seq.header in aligned_dict:
            seq.aa_sequence = aligned_dict[seq.header]
            output.append(seq)

    return this_args.gene, output, duped_headers, log, violation_log, splice_log


def make_diamonddb(set: Sequence_Set, processes):
    """Calls the diamond makedb function and returns the data to insert into the rocksdb.

    Args:
    ----
        set (Sequence_Set): Sequence_Set value for set.
        processes (Any): Value for processes.
    Returns:
    -------
        Any: Computed result for make diamonddb.
    """
    diamond_dir = Path(SETS_DIR, set.name, "diamond")
    diamond_dir.mkdir(exist_ok=True)

    db_file = diamond_dir.joinpath(set.name + ".dmnd")

    diamond_db_data, target_to_taxon = set.get_diamond_data()

    with NamedTemporaryFile(mode="w") as fp:
        fp.write(diamond_db_data)
        fp.flush()

        os.system(
            f"diamond makedb --in '{fp.name}' --db '{db_file}' --threads {processes}",
        )

    return target_to_taxon


SETS_DIR = None


def generate_subset(
    file_paths, taxon_to_kick: set, skip_multi_headers, gfm, nt_input: str = None
):
    """Grabs alls sequences in a fasta file and inserts them into a subset.

    Args:
    ----
        file_paths (Any): Collection of paths for file.
        taxon_to_kick (set): set value for taxon to kick.
        skip_multi_headers (Any): Boolean flag controlling whether to multi headers.
        gfm (Any): Value for gfm.
        nt_input (str): str value for nt input.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    subset = Sequence_Set("subset")
    exclusive_refs = set()
    for raw_file in file_paths:
        nt_seqs = {}
        if nt_input:
            gene_as_nt = os.path.join(
                nt_input, os.path.basename(raw_file).replace(".aa.", ".nt.")
            )
            if os.path.exists(gene_as_nt):
                nt_seqs = dict(parse_fasta(gene_as_nt))

        temp_file = None
        if raw_file.endswith(".gz"):
            with NamedTemporaryFile(dir=get_temp_dir(), delete=False) as temp_file:
                with (
                    isal_gzip.open(raw_file, "rb") as f_in,
                    open(temp_file.name, "wb") as f_out,
                ):
                    copyfileobj(f_in, f_out)
                file = temp_file.name
        else:
            file = raw_file

        this_counter = Counter()

        # Grab headers
        headers = set()
        multiheaders = set()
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
                        continue

                    headers.add(header)

        for seq_record in SeqIO.parse(file, "fasta"):
            if gfm:
                seq = str(seq_record.seq)
                taxon = seq_record.description.split("|")[0].replace(" ", "_")
                gene = os.path.basename(file).split(".")[0].replace(" ", "_")
                if taxon.startswith(f"{gene}_"):
                    header = taxon
                    taxon = taxon[len(gene) + 1 :]
                else:
                    header = f"{gene}_{taxon}"

                if header in multiheaders:
                    this_counter[header] += 1
                    header = f"{header}_{this_counter[header]}"

                multiheaders.add(header)

                subset.add_sequence(
                    Sequence(
                        None,
                        header,
                        seq,
                        nt_seqs.get(seq_record.description),
                        taxon,
                        gene,
                    )
                )
            elif "|" in seq_record.description and " " not in seq_record.description:
                # Assuming legacy GENE|TAXON|ID
                if seq_record.description.endswith("."):
                    continue

                gene, taxon, header = seq_record.description.replace(" ", "_").split(
                    "|"
                )[:3]
                if header in multiheaders:
                    this_counter[header] += 1
                    header = f"{header}_{this_counter[header]}"

                # header = gene+"_"+header
                if taxon.lower().strip() in taxon_to_kick:
                    continue

                subset.add_sequence(
                    Sequence(
                        None,  # Want to generate new style
                        header,
                        str(seq_record.seq),
                        nt_seqs.get(seq_record.description),
                        taxon,
                        gene,
                    )
                )
            elif (
                "{" in seq_record.description
                and "organism_name" in seq_record.description
            ):
                header, data = seq_record.description.split(" {", 1)
                header = header.replace(" ", "_")
                data = "{" + data
                if header in multiheaders:
                    this_counter[header] += 1
                    header = f"{header}_{this_counter[header]}"
                # Assuming ID {JSON}
                cleaned_data = (
                    re.sub(r'(".*?")', lambda m: m.group(1).replace("'", ""), data)
                    .replace("'", '"')
                    .replace('""', '"')
                    .replace("True", "true")
                    .replace("False", "false")
                )
                try:
                    data = json.decode(cleaned_data)
                except DecodeError:
                    print(
                        f"FATAL: Failed to load {seq_record.description} in\n{raw_file} {cleaned_data} due to invalid json data or malformed header."
                    )
                    exit(1)
                if "exclusive" in data and data["exclusive"] == True:
                    exclusive_refs.add(header)
                seq = str(seq_record.seq)
                taxon = data["organism_name"].replace(" ", "_")
                if (
                    taxon.lower().strip() in taxon_to_kick
                    or data["organism_name"].lower().strip() in taxon_to_kick
                ):
                    continue
                gene = data["pub_og_id"].replace(" ", "_")

                subset.add_sequence(
                    Sequence(
                        f"{header} {dumps(data)}",
                        header,
                        seq,
                        nt_seqs.get(seq_record.description),
                        taxon,
                        gene,
                    )
                )
            else:
                header = seq_record.description.split(" ")[0].replace(" ", "_")
                if header in multiheaders:
                    this_counter[header] += 1
                    header = f"{header}_{this_counter[header]}"
                seq_id, taxid = header.split(":", 1)
                gene = os.path.basename(file).split(".")[0].replace(" ", "_")
                if taxid.lower().strip() in taxon_to_kick:
                    continue
                subset.add_sequence(
                    Sequence(
                        header,
                        header,
                        str(seq_record.seq),
                        nt_seqs.get(seq_record.description),
                        taxid,
                        gene,
                    )
                )
        del temp_file

    return subset, exclusive_refs


def main(args):
    """Run the makeref entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    tk = TimeKeeper(KeeperMode.DIRECT)
    global SETS_DIR
    SETS_DIR = Path(args.orthoset_dir)

    verbosity = args.verbose  # 0

    set_name = args.set  # eg "Ortholog_set_Mecopterida_v4"
    if not set_name:
        printv("Fatal: Missing set name (-s)", verbosity, 0)
        assume = os.path.basename(args.INPUT).split(".")[0].replace(" ", "_")
        if (
            input(
                f"Would you like to use the input file name as the set name? ({assume}) (y/n): "
            ).lower()
            == "y"
        ):
            set_name = assume
        else:
            return False

    kick = args.kick
    if kick:
        if not os.path.exists(kick):
            printv(f"Warning: Kick file {kick} does not exist, Ignoring", verbosity, 0)
            kick = set()
        else:
            with open(kick) as fp:
                kick = {
                    line.lower().strip()
                    for line in fp.read().splitlines()
                    if line.strip()
                }
            printv(f"Found {len(kick)} taxon to kick.", verbosity)
    else:
        kick = set()

    nc_genes = args.non_coding_genes
    if nc_genes:
        if not os.path.exists(nc_genes):
            printv(
                f"Warning: NCD Gene file {nc_genes} does not exist, Ignoring",
                verbosity,
                0,
            )
            nc_genes = set()
        else:
            with open(nc_genes) as fp:
                nc_genes = set(fp.read().splitlines())
            printv(f"Found {len(nc_genes)} non-coding genes.", verbosity)
    else:
        nc_genes = set()

    input_file = args.INPUT  # "Ortholog_set_Mecopterida_v4.sqlite"
    print(input_file)
    if not input_file or not os.path.exists(input_file):
        printv("Fatal: Input file not defined or does not exist (-i)", verbosity, 0)
        return False
    align_method = args.align_method  # "clustal"
    align_threads = args.align_threads  # 1
    nt_input = args.nt_input
    processes = args.processes  # 2
    overwrite = args.overwrite  # False
    do_align = args.align or args.all
    do_count = args.count or args.all
    do_diamond = args.diamond or args.all
    no_halves = args.no_halves
    skip_deviation_filter = args.skip_deviation_filter
    skip_violation_filter = args.skip_violation_filter
    realign = args.realign
    cull_percent = args.cull_percent
    if cull_percent > 1:
        cull_percent = cull_percent / 100

    do_cull = cull_percent != 0
    cull_internal = args.cull_internal
    if cull_internal > 1:
        cull_internal = cull_internal / 100

    do_internal = cull_internal != 0
    this_set = Sequence_Set(set_name)
    set_path = SETS_DIR.joinpath(set_name)
    set_path.mkdir(exist_ok=True)

    # special case for reconcile inputs
    inputs = None
    if os.path.isdir(input_file):
        if os.path.exists(os.path.join(input_file, "merge")):
            nt_input = os.path.join(input_file, "merge", "nt")
            input_file = os.path.join(input_file, "merge", "aa")
        elif os.path.exists(os.path.join(input_file, "align")):
            nt_input = os.path.join(input_file, "align", "nt")
            input_file = os.path.join(input_file, "align", "aa")
        else:
            # detect super dir
            subdirs = os.listdir(input_file)
            if os.path.exists(os.path.join(input_file, subdirs[0], "merge", "aa")):
                inputs = [
                    (
                        os.path.join(input_file, i, "merge", "aa"),
                        os.path.join(input_file, i, "merge", "nt"),
                    )
                    for i in subdirs
                    if os.path.exists(os.path.join(input_file, i, "merge", "aa"))
                ]

    if not inputs:
        inputs = [(input_file, nt_input)]

    raw_input_path = set_path.joinpath("input")
    raw_input_path.mkdir(exist_ok=True)

    exclusive_refs = set()
    gfm = args.gene_finding_mode != "normal"
    for input_file, nt_input in inputs:
        printv(f"Reading files from {input_file}", verbosity)
        if input_file.split(".")[-1] == "fa" and os.path.isfile(input_file):
            printv("Input Detected: Single fasta", verbosity)
            subset, exclusive_refs = generate_subset(
                [input_file], kick, args.skip_multi_headers, gfm
            )
            this_set.absorb(subset)

        elif input_file.split(".")[-1] in {
            "sql",
            "sqlite",
            "sqlite3",
            "db",
            "db3",
            "s3db",
            "sl3",
        }:
            printv("Input Detected: Legacy SQL database", verbosity)
            input_path = Path(input_file)
            if not input_path.exists():
                input_path = SETS_DIR.joinpath(input_file)

            orthoset_db_con = sqlite3.connect(input_path)
            cursor = orthoset_db_con.cursor()

            nt_data = {}
            query = """SELECT n.id, n.sequence FROM orthograph_ntseqs AS n"""

            rows = cursor.execute(query)

            nt_data = dict(rows)

            cursor = orthoset_db_con.cursor()

            query = """SELECT p.nt_seq, t.name, o.ortholog_gene_id, a.header, a.sequence
                    FROM orthograph_orthologs         AS o
                INNER JOIN orthograph_sequence_pairs    AS p
                ON o.sequence_pair = p.id
                INNER JOIN orthograph_aaseqs      AS a
                ON a.id = p.aa_seq
                INNER JOIN orthograph_taxa AS t
                ON a.taxid = t.id
            """

            rows = cursor.execute(query)

            for row in rows:
                nt_seq = None
                nt_id, taxon, gene, header, aa_seq = row
                if taxon not in kick:
                    if nt_id in nt_data:
                        nt_seq = nt_data[nt_id]
                    this_set.add_sequence(
                        Sequence(None, header, aa_seq, nt_seq, taxon, gene)
                    )
        else:
            printv("Input Detected: Folder containing Fasta", verbosity)
            file_paths = []
            for file in os.listdir(input_file):
                raw_file = file.lower()
                if (
                    raw_file.endswith(".fa")
                    or raw_file.endswith(".fasta")
                    or raw_file.endswith(".fa.gz")
                    or raw_file.endswith(".fasta.gz")
                ):
                    file_paths.append(os.path.join(input_file, file))

            for file in file_paths:
                dest_file = raw_input_path.joinpath(os.path.basename(file))
                if not dest_file.exists() or overwrite:
                    copyfile(file, dest_file)

            per_thread = ceil(len(file_paths) / processes)
            distributed_files = [
                (
                    file_paths[i : i + per_thread],
                    kick,
                    args.skip_multi_headers,
                    gfm,
                    nt_input,
                )
                for i in range(0, len(file_paths), per_thread)
            ]

            printv(
                f"Generating {processes} subsets containing {per_thread} fasta files each",
                verbosity,
            )
            if processes == 1:
                subsets = [generate_subset(*arg) for arg in distributed_files]
            else:
                with Pool(processes) as pool:
                    subsets = pool.starmap(generate_subset, distributed_files)

            printv("Merging subsets", verbosity)
            for subset, this_exclusive in subsets:
                exclusive_refs.update(this_exclusive)
                this_set.absorb(subset)

    printv("Got input!", verbosity)

    taxon_set = this_set.get_taxon_present()

    raw_path = set_path.joinpath("raw")
    raw_nt_path = None

    if this_set.has_nt:
        raw_nt_path = set_path.joinpath("raw_nt")

    printv("Generating raw", verbosity)
    generate_raw(
        this_set,
        overwrite,
        processes,
        verbosity,
        raw_path,
        raw_nt_path,
        args.compress,
    )

    if do_align or do_cull:
        printv("Generating aln", verbosity)
        this_set = generate_aln(
            this_set,
            align_method,
            align_threads,
            overwrite,
            processes,
            verbosity,
            set_path,
            raw_path,
            do_cull,
            do_internal,
            cull_internal,
            cull_percent,
            this_set.has_nt,
            no_halves,
            skip_deviation_filter,
            skip_violation_filter,
            realign,
            taxon_set,
            args.kick_genes,
            args.debug,
            args.skip_splice,
            args.compress,
        )
    if do_diamond:
        printv("Making Diamond DB", verbosity)
        target_to_taxon = make_diamonddb(this_set, processes)
    if do_count:
        taxon_counts = this_set.get_gene_taxon_count()
        printv("Generating taxon stats", verbosity)
        with open(os.path.join(set_path, "taxon_stats.csv"), "w") as fp:
            fp.write("taxon,count\n")
            for taxon, tcount in taxon_counts.most_common():
                fp.write(f"{taxon},{tcount}\n")

    printv("Writing core sequences to RocksDB", verbosity, 1)
    rocks_db_path = set_path.joinpath("rocksdb")
    rocksdb_db = wrap_rocks.RocksDB(str(rocks_db_path))

    encoder = json.Encoder()
    rocksdb_db.put_bytes(
        "getall:taxoninset", encoder.encode(this_set.get_taxon_in_set())
    )

    rocksdb_db.put_bytes("getall:nc_genes", ",".join(list(nc_genes)).encode())

    rocksdb_db.put_bytes(
        "getall:exclusive_refs", ",".join(list(exclusive_refs)).encode()
    )

    if do_diamond:
        rocksdb_db.put_bytes("getall:targetreference", encoder.encode(target_to_taxon))

    for gene, data in this_set.get_core_sequences().items():
        rocksdb_db.put_bytes(f"getcore:{gene}", encoder.encode(data))
    rocksdb_db.flush()
    printv(f"Done! Took {tk.differential():.2f}s", verbosity, 1)
    return True
