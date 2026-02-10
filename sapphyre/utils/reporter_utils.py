from collections import namedtuple
import re
from Bio.Seq import Seq
from msgspec import json
from .core import printv
from .common import trim_to_codon
from wrap_rocks import RocksDB


def translate_cdna(cdna_seq, translate_table, verbose=1):
    """Translates Nucleotide sequence to Amino Acid sequence.

    Args:
        cdna_seq (str): Nucleotide sequence
        translate_table (int): Translation table (e.g. NCBI translation table ID)
        verbose (int): Verbosity level
    Returns:
        str: Amino acid sequence
    """
    trimmed = trim_to_codon(cdna_seq)
    if len(trimmed) != len(cdna_seq):
        printv("WARNING: NT sequence length is not divisible by 3; trimming trailing bases", verbose, 0)
    return str(Seq(trimmed).translate(table=translate_table))


def translate_sequences(hits, table):
    """Assigns translated AA sequences to each hit."""
    for hit in hits:
        hit.aa_sequence = translate_cdna(hit.seq, table)


def check_minimum_bp(hits, minimum_bp):
    """Filters hits by minimum base pair length."""
    return [hit for hit in hits if len(hit.seq) >= minimum_bp]


def get_gene_variants(rocks_hits_db: RocksDB, verbose) -> dict[str, list[str]]:
    """Fetches target variants from hits database."""
    variants_data = rocks_hits_db.get("getall:target_variants")
    if variants_data is None:
        printv("ERROR: No target variants found in hits database", verbose, 0)
        printv("Please make sure diamond completed successfully.", verbose, 0)
    return json.decode(variants_data, type=dict[str, list[str]])


def get_toprefs(rocks_nt_db: RocksDB, verbose) -> list[str]:
    """Fetches valid reference taxa from the nucleotide database."""
    ref_data = rocks_nt_db.get("getall:valid_refs")
    if ref_data is None:
        printv("ERROR: No valid references found in nt database", verbose, 0)
        printv("Please make sure diamond completed successfully.", verbose, 0)
    return json.decode(ref_data, type=dict[str, list])


def get_core_sequences(gene: str, orthoset_db: RocksDB, verbose) -> list[tuple[str, str, str]]:
    """Gets core reference AA sequences for a gene from the orthoset database."""
    core_data = orthoset_db.get(f"getcore:{gene}")
    if core_data is None:
        printv(f"ERROR: No reference sequences found for {gene}.", verbose, 0)
        printv("Please make sure the orthoset database is correct.", verbose, 0)
    core_seqs = json.decode(core_data, type=dict[str, list[tuple[str, str, str]]])
    return core_seqs["aa"]


def print_core_sequences(gene, core_sequences, target_taxon, top_refs):
    """Filters core sequences based on target taxa and reference inclusion list."""
    result = []
    for taxon, taxa_id, seq in sorted(core_sequences):
        if taxon not in top_refs:
            continue
        if target_taxon:
            if f"{gene}|{taxa_id}" not in target_taxon and taxa_id not in target_taxon:
                continue
        header = gene + "|" + taxon + "|" + taxa_id + "|."
        result.append((header, seq))
    return result


def print_unmerged_sequences(hits: list) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Extracts (header, sequence) tuples for both AA and NT sequences from hits."""
    aa_result = [(hit.header, hit.aa_sequence) for hit in hits]
    nt_result = [(hit.header, hit.seq) for hit in hits]
    return aa_result, nt_result


def clean_taxa(taxa: str) -> str:
    match = re.search(r"(\d\.\d\_).*", taxa)
    if match:
        return taxa[:match.start()+3].replace(".fa", "")
    else:
        return taxa.replace(".fa", "")


OutputArgs = namedtuple(
    "OutputArgs",
    [
        "gene",
        "list_of_hits",
        "aa_out_path",
        "debug_path",
        "taxa_id",
        "nt_out_path",
        "verbose",
        "compress",
        "target_taxon",
        "prepare_dupes",
        "top_refs",
        "minimum_bp",
        "debug",
        "table",
        "gene_finding_mode",
    ],
)
