import csv
import json
import os
from collections import Counter, defaultdict
from dataclasses import dataclass
from glob import glob
from math import ceil
from multiprocessing.pool import Pool
from pathlib import Path
import re
from shutil import rmtree
from sapphyre_tools import find_index_pair
from openpyxl import Workbook
from openpyxl.styles import PatternFill

import requests
from bs4 import BeautifulSoup

from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils.parsers import parse_fasta, write_fasta
from .utils.core import printv

STOPCODON = "*"
AA_REPLACE = "X"
NT_REPLACE = "N"
NUC_SET = {"A", "T", "C", "G"}
AMBIG_OK = NUC_SET | {"-", "?"}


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
    to_kick: set
    taxa_to_taxon: dict
    target: set
    verbose: int
    count_taxa: bool
    generating_names: bool
    keep_references: bool
    compress: bool
    internal_char: str
    runcolumn_stats: bool
    root_taxa: str
    id_for_rename: dict
    is_gfm: bool
    prefix: str
    suffix: str


def normalize_percent(x):
    """Accept 0-1 fractions or 0-100 percentages; return None if x is None.

    Args:
    ----
        x (Any): Index/value used in normalize_percent.
    Returns:
    -------
        Any: Computed result for normalize percent.
    """
    if x is None:
        return None
    return x if x <= 1 else (x / 100)


def load_merge_subcluster_lookup(taxa_folder: Path) -> dict:
    """Load `merge_coords.gff` cluster IDs keyed by `(gene, coords, strand)`."""
    gff_path = taxa_folder.joinpath("merge", "merge_coords.gff")
    if not gff_path.exists():
        return {}

    lookup = {}
    with gff_path.open(encoding="utf-8") as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue

            cluster_name = None
            for attribute in fields[8].split(";"):
                if attribute.startswith("ID="):
                    cluster_name = attribute[3:]
                    break

            if not cluster_name or "_clus_" not in cluster_name:
                continue

            gene, cluster_index = cluster_name.rsplit("_clus_", 1)
            coords = f"{fields[3]}-{fields[4]}"
            lookup[(gene, coords, fields[6])] = cluster_index

    return lookup


def header_has_subcluster(header: str, subcluster_lookup: dict) -> bool:
    """Return True when a merged header maps to a replay subcluster in the GFF."""
    if header.endswith("."):
        return False

    fields = header.split("|")
    if len(fields) < 6:
        return False

    cluster_index = subcluster_lookup.get((fields[0], fields[4], fields[5]))
    return cluster_index is not None and bool(re.search(r"[._]\d+$", cluster_index))


def apply_global_completeness(
    aa_content: list[tuple[str, str]],
    nt_content: list[tuple[str, str]],
    taxa_global: set,
    completeness: float,
    minimum_bp: int,
):
    """Cull columns whose data-count is below completeness * |taxa_global|.

    Args:
    ----
        aa_content (list[tuple[str, str]]): list[tuple[str, str]] value for aa content.
        nt_content (list[tuple[str, str]]): list[tuple[str, str]] value for nt content.
        taxa_global (set): set value for taxa global.
        completeness (float): float value for completeness.
        minimum_bp (int): Minimum number of non-gap bases/residues required.
    Returns:
    -------
        Any: Computed result for apply global completeness.
    """
    if not aa_content:
        return aa_content, nt_content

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

    keep_cols = []
    for i in range(gene_len):
        data_count = 0
        for taxon in taxa_global:
            seq = aa_by_taxon.get(taxon)
            if seq is None:
                continue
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
    # Minimum bp
    nt_final = []
    headers_with_minimum = set()
    for head, seq in nt_out:
        nt_data = sum(1 for ch in seq if ch in NUC_SET)
        if nt_data >= minimum_bp:
            nt_final.append((head, seq))
            headers_with_minimum.add(head)
    aa_final = [(head, seq) for head, seq in aa_out if head in headers_with_minimum]
    taxa_local = get_taxa_local(aa_final)
    # Minimum taxa count

    if kick_gene(taxa_local, completeness, taxa_global):
        return [], []

    return aa_final, nt_final


def kick_taxa(content: list[tuple, tuple], to_kick: set, is_gfm, prefix) -> list:
    """Remove taxa.

    Args:
    ----
        content (list[tuple, tuple]): list[tuple, tuple] value for content.
        to_kick (set): Set of taxa/indices marked for removal.
        is_gfm (Any): Boolean flag controlling whether to gfm.
        prefix (Any): Value for prefix.
    Returns:
    -------
        list: Computed result for kick taxa.
    """
    out = []
    for header, sequence in content:
        taxon = header.split("|")[1].lower()
        taxa = header.split("|")[2].lower()
        if is_gfm:
            taxon = taxon.split(prefix.lower())[0]
        if taxon not in to_kick and taxa not in to_kick:
            out.append((header, sequence))
    return out


def coverage_kick_masked(
    candidates: list[tuple[str, str]],
    required_coverage: float,
    min_col_occupancy: float = 0.10,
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

    keep_set = set(keep_cols)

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

        if cov < required_coverage:
            kicks.append(header)
        else:
            passed.append((header, sequence))

    return passed, kicks, keep_cols


def coverage_kick(
    candidates: list[tuple[str, str]], required_coverage: float
) -> list[tuple[str, str]]:
    """Filter sequences that do not meet minimum data coverage.

    Args:
    ----
        candidates (list[tuple[str, str]]): list[tuple[str, str]] value for candidates.
        required_coverage (float): Minimum non-gap coverage required to keep a sequence.
    Returns:
    -------
        list[tuple[str, str]]: Computed result for coverage kick.
    """
    NONDATA_CHARS = ["-", "?", "X"]

    def data_char_percent(sequence: str) -> float:
        """Return the fraction of non-gap, non-ambiguous characters.

        Args:
        ----
            sequence (str): str value for sequence.
        Returns:
        -------
            float: Computed result for data char percent.
        """
        return 1 - sum(
            map(lambda char: 1 if char in NONDATA_CHARS else 0, sequence)
        ) / len(sequence)

    kicks = []
    passed = []
    for header, sequence in candidates:
        if data_char_percent(sequence) < required_coverage:
            kicks.append(header)
        else:
            passed.append((header, sequence))

    return passed, kicks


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
    aa_out = []
    nt_out = []

    for (aa_header, aa_line), (nt_header, nt_line) in zip(aa_content, nt_content):
        if aa_header != nt_header:
            print(
                "Warning STOPCODON: Nucleotide order doesn't match Amino Acid order",
            )
        elif STOPCODON in aa_line:
            if is_gfm:
                continue

            aa_line = list(aa_line)
            nt_line = list(nt_line)
            for pos, char in enumerate(aa_line):
                if char == STOPCODON:
                    aa_line[pos] = AA_REPLACE

                    nt_line[pos * 3] = NT_REPLACE
                    nt_line[(pos * 3) + 1] = NT_REPLACE
                    nt_line[(pos * 3) + 2] = NT_REPLACE

            aa_line = "".join(aa_line)
            nt_line = "".join(nt_line)

        aa_out.append((aa_header, aa_line))
        nt_out.append((nt_header, nt_line))

    return aa_out, nt_out


def rename_taxon(
    aa_content: list,
    nt_content: list,
    generating_names: bool,
    taxa_to_taxon: dict,
    ids_for_gfm: dict,
    root_taxa: str,
    prefix: str,
    suffix: str,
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
        prefix (str): str value for prefix.
        suffix (str): str value for suffix.
    Returns:
    -------
        tuple: Tuple containing computed output values.
    """
    new_aa_content = []
    new_nt_content = []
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
            taxa = aa_components[2]

            if generating_names:
                taxon = taxa_to_taxon.setdefault(taxa, taxa)
            else:
                if taxa not in taxa_to_taxon:
                    print(
                        f"Error: Taxa ID, {taxa}, not found in names csv file",
                    )

                taxon = taxa_to_taxon[taxa]

            if ids_for_gfm is not None:
                id, isoform = ids_for_gfm.get(aa_header, ("ERROR", False))
                add_isoform = f"_Isoform{isoform}" if isoform else ""
                taxon = f"{taxon}{prefix}{id}{add_isoform}_{gene}"
                if suffix:
                    taxon = f"{taxon}_{suffix}"

            aa_components[1] = taxon
            nt_components[1] = taxon

            aa_header = "|".join(aa_components)
            nt_header = "|".join(nt_components)
            if root_taxa:
                aa_header = root_taxa + aa_header
                nt_header = root_taxa + nt_header

        new_aa_content.append((aa_header, aa_line))
        new_nt_content.append((nt_header, nt_line))

    return new_aa_content, new_nt_content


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
    if len(present_taxa) == 0:
        return 0 <= minimum_percentage

    return (len(present_taxa) / len(global_total_taxon)) < minimum_percentage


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
        ambig = aa_line.count("X") / (len(aa_line) - aa_line.count("-"))
        if ambig >= kick_ambiguities:
            log.append(f"{aa_header},{ambig}")
            kicks.add(aa_header)
            continue
        aa_out.append((aa_header, aa_line))

    nt_out = [
        (nt_header, nt_line)
        for nt_header, nt_line in nt_content
        if not nt_header.endswith(".") and nt_header not in kicks
    ]

    return aa_out, nt_out, log


def clean_gene(gene_config: GeneConfig):
    """Clean gene.

    Args:
    ----
        gene_config (GeneConfig): GeneConfig value for gene config.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    printv(f"Doing: {gene_config.gene}", gene_config.verbose, 2)
    if not gene_config.keep_references:
        aa_content = parse_fasta(str(gene_config.aa_file))
        nt_content = parse_fasta(str(gene_config.nt_file))
    else:
        aa_content = [
            pair
            for pair in parse_fasta(str(gene_config.aa_file))
            if not pair[0].endswith(".")
        ]
        nt_content = [
            pair
            for pair in parse_fasta(str(gene_config.nt_file))
            if not pair[0].endswith(".")
        ]

    if gene_config.stopcodon:
        aa_content, nt_content = stopcodon(aa_content, nt_content, gene_config.is_gfm)

    if gene_config.rename:
        aa_content, nt_content = rename_taxon(
            aa_content,
            nt_content,
            gene_config.generating_names,
            gene_config.taxa_to_taxon,
            gene_config.id_for_rename,
            gene_config.root_taxa,
            gene_config.prefix,
            gene_config.suffix,
        )

    if gene_config.to_kick:
        aa_content = kick_taxa(
            aa_content, gene_config.to_kick, gene_config.is_gfm, gene_config.prefix
        )
        nt_content = kick_taxa(
            nt_content, gene_config.to_kick, gene_config.is_gfm, gene_config.prefix
        )

    if gene_config.localcull:
        aa_content, aa_kicks, cols_to_kick = kick_empty_columns(
            aa_content,
            gene_config.localcull,
            gene_config.minimum_bp,
        )
        nt_content = align_kick_nt(nt_content, cols_to_kick, aa_kicks)

    coverage_kicks = []
    if gene_config.coverage:
        aa_content, coverage_kicks, _keep_cols = coverage_kick_masked(
            aa_content,
            gene_config.coverage,
            min_col_occupancy=0.10,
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
    taxon_count = {}
    gene_taxon_to_taxa = {}
    gene_taxa_present = {}

    column_stats = {}
    candidate_count = 0

    if not gene_config.target or gene_config.gene in gene_config.target:
        if gene_config.count_taxa or gene_config.generating_names:
            taxon_count, gene_taxon_to_taxa, gene_taxa_present = taxon_present(
                aa_content
            )

        if gene_config.runcolumn_stats:
            col_dict = defaultdict(list)
            has_ambig = {}
            for header, sequence in nt_content:
                if not header.endswith("."):
                    candidate_count += 1

                for i, char in enumerate(sequence):
                    # Coverage normalization only
                    char_norm = char.replace("X", "-").replace("?", "-")
                    col_dict[i].append(char_norm)
                    # Ambiguity: based on raw char
                    if not has_ambig.get(i) and char not in AMBIG_OK:
                        has_ambig[i] = True

            for col, chars in col_dict.items():
                this_most_common = Counter(chars).most_common()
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

                pi_counts = Counter()
                for b in chars:
                    b2 = "T" if b == "U" else b
                    if b2 in NUC_SET:
                        pi_counts[b2] += 1
                is_pi = sum(1 for v in pi_counts.values() if v >= 2) >= 2

                column_stats[col] = (
                    len(chars),
                    non_gap,
                    most_common_inclusive,
                    most_common_AA_count,
                    has_ambig.get(col, False),
                    is_pi,
                )

        aa_target_content.extend(aa_content)
        nt_target_content.extend(nt_content)

        aa_path = str(on_target_aa.joinpath(gene_config.aa_file.name))
        nt_path = str(on_target_nt.joinpath(gene_config.nt_file.name))

    else:
        aa_path = str(off_target_aa.joinpath(gene_config.aa_file.name))
        nt_path = str(off_target_nt.joinpath(gene_config.nt_file.name))

    path_to = (aa_path, nt_path)

    taxa_local = get_taxa_local(aa_target_content)

    return (
        gene_config.gene,
        taxa_local,
        aa_target_content,
        nt_target_content,
        taxon_count,
        gene_taxon_to_taxa,
        path_to,
        column_stats,
        candidate_count,
        gene_taxa_present,
        coverage_kicks,
        ambig_log,
    )


def get_taxa_local(aa_content: list) -> set:
    """Return taxa local.

    Args:
    ----
        aa_content (list): list value for aa content.
    Returns:
    -------
        set: Computed result for get taxa local.
    """
    taxa_local = set()
    for header, _ in aa_content:
        taxa_local.add(header.split("|")[1])

    return taxa_local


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
        taxa = header.split("|")[2]
        taxon = header.split("|")[1]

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
        got_res = False

        try:
            # json_req = requests.get(f"https://www.ncbi.nlm.nih.gov/datasets/api/publications/genome/{taxa}")
            # taxa_id = json_req.json()["genbank"]["taxid"]
            # req = requests.get(f"https://www.ncbi.nlm.nih.gov/datasets/taxonomy/{taxa_id}")
            # soup = BeautifulSoup(req.content, "html.parser")
            # taxon = soup.title.text.split(" - ")[0]
            req = requests.get(f"https://www.ncbi.nlm.nih.gov/datasets/genome/{taxa}")
            soup = BeautifulSoup(req.content, "html.parser")
            title = soup.title.text

            if "genome" not in title:
                continue

            taxon = title.split(" genome")[0]

            result[taxa] = taxon
        except:
            pass

        if got_res:
            continue

        try:
            req = requests.get(f"https://www.ncbi.nlm.nih.gov/sra/{taxa}[accn]")
            soup = BeautifulSoup(req.content, "html.parser")
            for anchor in soup.find("div", {"id": "maincontent"}).find_all("a"):
                if anchor.get("href", "").startswith("/Taxonomy/Browser/wwwtax.cgi?"):
                    result[taxa] = anchor.contents[0]
                    break
        except:
            pass

    return json.dumps(result)


def generate_stats(
    taxon_to_taxa,
    counter_dict,
    codon_dict,
    kick_dict,
    subcluster_dict,
    taxons_present,
):
    """Generate stats.

    Args:
    ----
        taxon_to_taxa (Any): Value for taxon to taxa.
        counter_dict (Any): Count value for counter dict.
        codon_dict (Any): Value for codon dict.
        kick_dict (Any): Value for kick dict.
        subcluster_dict (Any): Count of replay subclusters per taxon.
        taxons_present (Any): Value for taxons present.
    Returns:
    -------
        Any: Computed result for generate stats.
    """
    taxons_present = sorted(list(taxons_present), key=lambda x: taxon_to_taxa.get(x, x))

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
        match = re.match(r"([A-Za-z]+)(\d*)(_\d+)?", column_name)
        if match:
            letters = match.group(1)
            number = int(match.group(2)) if match.group(2) else 0
            subset = (
                int(match.group(3)[1:]) if match.group(3) else -1
            )  # Parent comes before subsets
            return (letters, number, subset)
        return (column_name, float("inf"), -1)

    # genes_present = sorted(list(counter_dict.keys()))
    genes_present = sorted(list(counter_dict.keys()), key=custom_sort_key)
    this_stats = [
        ["Taxa Id", "Organism name"]
        + list(genes_present)
        + ["Subclusters", "Total", "Stops", "Kicks"]
    ]
    taxon_totals = Counter()
    gene_totals = Counter()

    for taxon in taxons_present:
        this_line = [taxon_to_taxa.get(taxon, ""), taxon]
        for gene in genes_present:
            this_line.append(str(counter_dict.get(gene, {}).get(taxon, 0)))
            taxon_totals[taxon] += counter_dict.get(gene, {}).get(taxon, 0)
            gene_totals[gene] += counter_dict.get(gene, {}).get(taxon, 0)
        this_stats.append(
            this_line
            + [
                str(subcluster_dict[taxon]),
                str(taxon_totals[taxon]),
                str(codon_dict[taxon]),
                str(kick_dict[taxon]),
            ]
        )

    this_stats.append(
        ["", "Total"]
        + [str(gene_totals[gene]) for gene in genes_present]
        + [
            str(sum(subcluster_dict.values())),
            str(sum(gene_totals.values())),
            str(sum(codon_dict.values())),
            str(sum(kick_dict.values())),
        ]
    )

    return this_stats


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
    tk = TimeKeeper(KeeperMode.DIRECT)
    taxa_folder = Path(input_path)
    basename = os.path.basename(taxa_folder)
    no_suffix = basename.split(".")[0]
    print(f"Processing: {basename}")
    for pos_aa, pos_nt in [
        (os.path.join("merge", "aa"), os.path.join("merge", "nt")),
        (os.path.join("align", "aa"), os.path.join("align", "nt")),
        ("aa", "nt"),
        ("aa_merged", "nt_merged"),
        ("align", "nt_aligned"),
    ]:
        if (
            taxa_folder.joinpath(pos_aa).exists()
            and taxa_folder.joinpath(pos_nt).exists()
        ):
            aa_folder = taxa_folder.joinpath(pos_aa)
            nt_folder = taxa_folder.joinpath(pos_nt)
            break

    def makent(gene, aa_path):
        """Build the matching NT filename for a gene AA file.

        Args:
        ----
            gene (Any): Gene identifier.
            aa_path (Any): Path to amino-acid FASTA data.
        Returns:
        -------
            Any: Computed result for makent.
        """
        name = gene + ".nt.fa"
        if ".gz" in str(aa_path):
            name += ".gz"
        return name

    printv("Grabbing necessary files and directories", args.verbose)
    processed_folder = taxa_folder.joinpath("Processed")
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
        printv(
            "No/Blank Names.csv file found. Will continue and use ID for name. Edit names.csv to provide alternate names.",
            args.verbose,
            0,
        )

    prefix = ""
    if args.prefix:
        prefix = "_" + args.prefix

    id_generation = None
    if args.gene_finding_mode in {"multi", "exonfinder", "prokka"}:
        id_generation = defaultdict(dict)
        id_counter = defaultdict(dict)
        for aa_file in aa_folder.glob("*.fa*"):
            gene = aa_file.name.split(".")[0]
            for header, _ in parse_fasta(str(aa_file)):
                if prefix:
                    id = header.split("|")[2] + "_" + gene  # Include gene
                else:
                    id = header.split("|")[2]

                node = header.split("|")[3]
                if id not in id_counter:
                    id_counter[id] = 0

                has_isoform = "_Isoform" in node
                isoform_id = node.split("_Isoform")[1] if has_isoform else None

                if has_isoform and "_Isoform1" not in node:
                    pass
                else:
                    id_counter[id] += 1
                id_generation[gene][header] = id_counter[id], isoform_id

    arguments = []
    for aa_file in aa_folder.glob("*.fa*"):
        gene = aa_file.name.split(".")[0]
        nt_file = nt_folder.joinpath(makent(gene, aa_file))
        coverage = args.coverage
        if coverage:
            coverage /= 100
        this_config = GeneConfig(
            gene=gene,
            localcull=normalize_percent(args.localcull),
            kick_ambiguities=normalize_percent(args.kick_ambiguities),
            coverage=coverage,
            minimum_bp=args.minimum_bp,
            stopcodon=args.stopcodon,
            rename=args.rename,
            taxa_folder=taxa_folder,
            aa_file=aa_file,
            nt_file=nt_file,
            to_kick=to_kick,
            taxa_to_taxon=taxa_to_taxon,
            target=target,
            verbose=args.verbose,
            count_taxa=args.count,
            generating_names=generate_names,
            keep_references=args.keep_references,
            compress=args.compress,
            internal_char=args.replace_internals,
            runcolumn_stats=args.column_stats,
            root_taxa=args.root,
            id_for_rename=(id_generation[gene] if id_generation is not None else None),
            is_gfm=(args.gene_finding_mode == "multi"),
            prefix=prefix,
            suffix=args.suffix,
        )

        arguments.append((this_config,))

    if args.processes > 1:
        with Pool(args.processes) as pool:
            to_write = pool.starmap(clean_gene, arguments, chunksize=1)
    else:
        to_write = [clean_gene(argument[0]) for argument in arguments]

    taxa_global = set()
    to_scrape = set()
    max_candidate_count = 0
    for (
        _,
        taxa_local,
        _,
        _,
        _,
        _,
        _,
        _,
        candidate_count,
        taxa_present,
        _,
        _,
    ) in to_write:
        taxa_global.update(taxa_local)
        if generate_names:
            to_scrape.update(taxa_present)

        max_candidate_count = max(max_candidate_count, candidate_count)

    if generate_names:
        to_scrape = list(to_scrape)
        scrape = {}
        if args.scrape:
            printv("Attempting to scrape names.csv", args.verbose)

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

        with open(taxa_folder.joinpath("names.csv"), "w") as fp:
            writer = csv.writer(fp)
            for taxa in to_scrape:
                organism_name = (
                    scrape.get(taxa, "" if args.scrape else taxa)
                    .strip()
                    .replace(" ", "_")
                    .replace("\t", "_")
                    .replace("[", "{")
                    .replace("]", "}")
                    .replace("(", "{")
                    .replace(")", "}")
                    .replace("*", "")
                    .replace(",", "")
                    .replace(":", "")
                    .replace(";", "")
                    .replace("*", "")
                )
                writer.writerow([taxa, organism_name])

    sequences = {"aa": defaultdict(dict), "nt": defaultdict(dict)}
    gene_lengths = defaultdict(dict)
    total = defaultdict({"p": 0, "bp": 0}.copy)
    taxon_to_taxa = {}

    positions = None
    if args.position != {1, 2, 3}:
        positions = [i for i in range(3) if str(i + 1) not in set(str(args.position))]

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
    MISMATCHES = 2

    taxaculls = Counter()
    gene_recovered = defaultdict(dict)
    gene_cluster_with_codons = Counter()
    gene_subclusters = Counter()
    taxons_present = set()
    subcluster_lookup = load_merge_subcluster_lookup(taxa_folder)

    ambig_global = []

    column_completeness = normalize_percent(args.completeness)
    taxacull = normalize_percent(args.taxacull)

    for (
        gene,
        taxa_local,
        aa_content,
        nt_content,
        taxon_count,
        gene_taxon_to_taxa,
        path_to,
        column_stats,
        _,
        _,
        coverage_kicks,
        ambig_kicks,
    ) in to_write:
        ambig_global.extend(ambig_kicks)

        # Optional global completeness cull applied to each gene BEFORE concatenation.
        # This cleans the individual gene FASTAs and ensures concat partitions reflect the same columns.
        if column_completeness:
            aa_content, nt_content = apply_global_completeness(
                aa_content=aa_content,
                nt_content=nt_content,
                taxa_global=taxa_global,
                completeness=column_completeness,
                minimum_bp=args.minimum_bp,
            )

        if not nt_content:
            continue

        # Completeness/min-bp culls can drop taxa entirely; update taxa_local before taxacull.
        taxa_local = get_taxa_local(aa_content)

        if taxacull and kick_gene(taxa_local, taxacull, taxa_global):
            continue

        # Write final per-gene outputs after taxacull (no further kicks).
        aa_path, nt_path = path_to
        aa_write = taxon_only(aa_content) if args.rename else aa_content
        nt_write = taxon_only(nt_content) if args.rename else nt_content
        write_fasta(aa_path, aa_write, args.compress)
        if nt_content:
            write_fasta(nt_path, nt_write, args.compress)

        for header, seq in aa_content:
            taxon = header.split("|")[1]
            taxon = taxon.split(prefix)[0]  # TODO HANDLE THIS BETTER?
            taxons_present.add(taxon)

            if taxon not in gene_recovered[gene]:
                gene_recovered[gene][taxon] = 0

            gene_recovered[gene][taxon] += 1
            if "*" in seq:
                gene_cluster_with_codons[taxon] += 1
            if header_has_subcluster(header, subcluster_lookup):
                gene_subclusters[taxon] += 1

        for header in coverage_kicks:
            taxon = header.split("|")[1].split(prefix)[0]  # TODO HANDLE THIS BETTER?
            taxaculls[taxon] += 1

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
            if positions and not position_relative_to_triplet in positions:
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

        if args.count:
            taxon_to_taxa.update(gene_taxon_to_taxa)
            for taxon, count in taxon_count.items():
                total[taxon]["p"] += count["p"]
                total[taxon]["bp"] += count["bp"]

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
                    sequence = list(sequence)
                    for ai in range(0, len(sequence), 3):
                        for ti in positions:
                            sequence[ai + ti] = ""
                    sequence = "".join(sequence)

                if i == 0:
                    this_gene_global_length = len(sequence)
                    gene_lengths["nt"][gene] = this_gene_global_length

                taxon = header.split("|")[1]
                sequences["nt"][gene][taxon] = sequence

    if args.concat:
        for type_ in ["aa", "nt"]:
            log = {}
            taxa_sequences_global = defaultdict(list)

            for gene_i, gene in enumerate(sequences[type_]):
                this_sequences = sequences[type_][gene]

                if gene_i == 0:
                    start = 1
                    end = gene_lengths[type_][gene]
                else:
                    start = end + 1
                    end = start + (gene_lengths[type_][gene] - 1)

                for taxa in taxa_global:
                    if taxa not in this_sequences:
                        seq = "-" * gene_lengths[type_][gene]
                    else:
                        seq = this_sequences[taxa]

                    taxa_sequences_global[taxa].append(seq)

                log[gene] = (start, end)

            output_fas = processed_folder.joinpath(no_suffix + f".{type_}.fas")
            output_nex = processed_folder.joinpath(no_suffix + f".{type_}.nex")

            taxa_present = sorted(taxa_sequences_global.keys())

            with open(output_fas, "w", encoding="UTF-8") as fp:
                for taxa in taxa_present:
                    taxa_contig_sequence = taxa_sequences_global[taxa]
                    fp.write(">" + taxa + "\n")
                    fp.write("".join(taxa_contig_sequence) + "\n")

            with open(output_nex, "w", encoding="UTF-8") as fp:
                fp.write("#nexus\nbegin sets;\n")
                for gene, (start, end) in log.items():
                    fp.write(f"CHARSET {gene} = {start}-{end} ;\n")

                fp.write("end;\n")

    if args.rename and id_generation is not None and not generate_names:
        ors_stats = generate_stats(
            names_taxon_to_taxa,
            gene_recovered,
            gene_cluster_with_codons,
            taxaculls,
            gene_subclusters,
            taxons_present,
        )

        # Define the file path
        excel_path = str(processed_folder.joinpath("OrsStats.xlsx"))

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
            str(processed_folder.joinpath(f"ColumnStats_{basename}.csv")), "w"
        ) as fwcsv:
            fwcsv.write("\n".join(column_stats_res))

    if ambig_global:
        with open(
            str(processed_folder.joinpath(f"Ambiguities_{basename}.csv")), "w"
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
            str(processed_folder.joinpath(f"TaxaPresent_{basename}.csv")), "w"
        ) as fp:
            fp.write("\n".join(out))

    printv(f"Done! Took {tk.lap():.2f}s", 1)


def main(args):
    """Run the finalize entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    global_time = TimeKeeper(KeeperMode.DIRECT)
    if not all(os.path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exists.", args.verbose, 0)
        return False
    for input_path in args.INPUT:
        process_folder(args, input_path)
    if len(args.INPUT) > 1 or not args.verbose:
        printv(f"Took {global_time.differential():.2f}s overall.", args.verbose, 0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre finalize"
    raise Exception(
        msg,
    )
