from collections import namedtuple
from functools import lru_cache
import re
from sapphyre_tools import translate
from .core import logv
from .common import decode_db, trim_to_codon
from wrap_rocks import RocksDB

_ITERATION_PREFIX_RE = re.compile(r"^iteration\d+_")
_GROUP_SUFFIX_RE = re.compile(r"(_group\d+)+$")


@lru_cache(maxsize=None)
def normalize_gene_name(gene: str) -> str:
    """Normalize a gene name by stripping iteration and group suffixes.

    Args:
    ----
        gene (str): Raw gene name.
    Returns:
        str: Normalized gene name.
    """
    gene = _ITERATION_PREFIX_RE.sub("", gene)
    return _GROUP_SUFFIX_RE.sub("", gene)


def get_hmmresults(
    rocks_hits_db: RocksDB,
    list_of_wanted_genes: list,
    blacklist: set,
    verbose,
    is_map_or_mapreads,
) -> list[tuple[str, bytes]]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
        list_of_wanted_genes (set): Set of genes to filter by
        blacklist (set): Set of genes to exclude
        verbose (int): Verbosity level
        is_map_or_mapreads (bool): Whether the hits are from map or mapreads mode
    Returns:
        list[tuple[str, bytes]]: list of (gene, encoded-hits) pairs
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        logv("ERROR: No genes found in hits database", level=0)
        logv("Please make sure Hmmsearch completed successfully", level=0)
        return None
    genes_to_process = present_genes.split(",")

    if list_of_wanted_genes:
        genes_to_process = [
            gene for gene in genes_to_process if gene in list_of_wanted_genes
        ]
    if blacklist:
        genes_to_process = [gene for gene in genes_to_process if gene not in blacklist]

    prefix = "gethits:" if is_map_or_mapreads else "gethmmhits:"
    # Per-key get_bytes, deliberately not a batched MultiGet: benchmarked at
    # 1.4-2.2x SLOWER here because it copies every key in and builds every
    # result PyBytes at once, while per-key borrows and streams.
    gene_based_results = []
    for gene in genes_to_process:
        gene_result = rocks_hits_db.get_bytes(f"{prefix}{gene}")
        if not gene_result:
            logv(f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue")
            continue
        gene_based_results.append((gene, gene_result))

    return gene_based_results


def read_gene_set(file_path):
    """Load a newline-delimited gene set file (empty lines skipped)."""
    if not file_path:
        return set()
    with open(file_path) as fp:
        return {line for line in fp.read().splitlines() if line}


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
        logv("WARNING: NT sequence length is not divisible by 3; trimming trailing bases", level=0)
    return translate(trimmed, translate_table)


def translate_sequences(hits, table):
    """Assigns translated AA sequences to each hit.

    Args:
    ----
        hits (Any): Collection of hits to process.
        table (Any): Value for table.
    Returns:
    -------
        None: None.
    """
    for hit in hits:
        hit.aa_sequence = translate_cdna(hit.seq, table)


def check_minimum_bp(hits, minimum_bp):
    """Filters hits by minimum base pair length.

    Args:
    ----
        hits (Any): Collection of hits to process.
        minimum_bp (Any): Minimum number of non-gap bases/residues required.
    Returns:
    -------
        Any: Computed result for check minimum bp.
    """
    return [hit for hit in hits if len(hit.seq) >= minimum_bp]


def get_gene_variants(rocks_hits_db: RocksDB, verbose) -> dict[str, list[str]] | None:
    """Fetches target variants from hits database.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB value for rocks hits db.
        verbose (Any): Verbosity level.
    Returns:
    -------
        dict[str, list[str]]: Computed result for get gene variants.
    """
    return decode_db(
        rocks_hits_db.get_bytes("getall:target_variants"),
        dict[str, list[str]],
        "getall:target_variants",
        "Diamond",
    )


def get_toprefs(rocks_hits_db: RocksDB, verbose) -> dict[str, list] | None:
    """Fetches valid reference taxa from the per-orthoset hits database.

    Args:
    ----
        rocks_hits_db (RocksDB): per-orthoset hits rocksdb.
        verbose (Any): Verbosity level.
    Returns:
    -------
        list[str]: Computed result for get toprefs.
    """
    return decode_db(
        rocks_hits_db.get_bytes("getall:valid_refs"),
        dict[str, list],
        "getall:valid_refs",
        "Diamond",
    )


def get_core_sequences(
    gene: str, orthoset_db: RocksDB, verbose
) -> list[tuple[str, str, str]] | None:
    """Gets core reference AA sequences for a gene from the orthoset database.

    Args:
    ----
        gene (str): Gene identifier.
        orthoset_db (RocksDB): RocksDB value for orthoset db.
        verbose (Any): Verbosity level.
    Returns:
    -------
        list[tuple[str, str, str]]: Computed result for get core sequences.
    """
    core_seqs = decode_db(
        orthoset_db.get_bytes(f"getcore:{gene}"),
        dict[str, list[tuple[str, str, str]]],
        f"getcore:{gene}",
        "Makeref",
    )
    if core_seqs is None:
        return None
    return core_seqs["aa"]


def print_core_sequences(gene, core_sequences, target_taxon, top_refs):
    """Filters core sequences based on target taxa and reference inclusion list.

    Args:
    ----
        gene (Any): Gene identifier.
        core_sequences (Any): Value for core sequences.
        target_taxon (Any): Value for target taxon.
        top_refs (Any): Value for top refs.
    Returns:
    -------
        Any: Computed result for print core sequences.
    """
    result = []
    top_refs = set(top_refs)
    for taxon, taxa_id, seq in sorted(core_sequences):
        if taxon not in top_refs:
            continue
        if target_taxon:
            if f"{gene}|{taxa_id}" not in target_taxon and taxa_id not in target_taxon:
                continue
        header = gene + "|" + taxon + "|" + taxa_id + "|."
        result.append((header, seq))
    return result


def print_unmerged_sequences(
    hits: list,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Extracts (header, sequence) tuples for both AA and NT sequences from hits.

    Args:
    ----
        hits (list): Collection of hits to process.
    Returns:
    -------
        tuple[list[tuple[str, str]], list[tuple[str, str]]]: Tuple containing computed output values.
    """
    aa_result = [(hit.header, hit.aa_sequence) for hit in hits]
    nt_result = [(hit.header, hit.seq) for hit in hits]
    return aa_result, nt_result


def clean_taxa(taxa: str) -> str:
    """Clean taxa.

    Args:
    ----
        taxa (str): str value for taxa.
    Returns:
    -------
        str: Computed result for clean taxa.
    """
    match = re.search(r"(\d\.\d\_).*", taxa)
    if match:
        return taxa[: match.start() + 3].replace(".fa", "")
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
