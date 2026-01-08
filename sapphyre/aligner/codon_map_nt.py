from os import path

from ..utils.parsers import write_fasta, parse_fasta
from ..utils.core import printv
from sapphyre_tools import find_index_pair
from pr2codon import pn2codon

def _original_order_sort(order: list, sequences: list) -> list:
    """Accepts a list of headers and a list of Records. Returns a list of
    Records in the order of the original list.
    """
    candidates = {header: (header, seq) for header, seq in sequences}
    output = [candidates.get(header, False) for header in order]
    return [x for x in output if x]


def _read_and_convert_fasta_files(
    gene: str,
    aa_file: str,
    nt_file: str,
    verbose: bool,
    trimmed_aa: dict,
) -> dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]:
    """
    Grabs the aa and nt sequence pairs while also checking whether the NT file has refs or if any of the headers are missing in either files

    Args:
    ----
        gene (str): Name of gene
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        verbose (int): Verbosity level
    Returns:
    -------
        dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]: Dictionary of headers to tuples of (AA header, AA sequence) and (NT header, NT sequence)
    """
    aas = []
    nts = {}

    aa_order = []

    nt_has_refs = False
    for i, (nt_header, nt_seq) in enumerate(parse_fasta(nt_file)):
        if i == 0 and nt_header[-1] == ".":
            nt_has_refs = True

        if nt_header in trimmed_aa:
            left_remove, right_remove = trimmed_aa[nt_header]
            if left_remove > 0:
                nt_seq = nt_seq[left_remove * 3 :]
            if right_remove > 0:
                nt_seq = nt_seq[:-(right_remove * 3)]
        nts[nt_header] = (nt_header, nt_seq)
    # sort shouldn't affect refs, so they need a seperate list
    aa_intermediate = []

    for aa_header, aa_seq in parse_fasta(aa_file, True):
        if aa_header[-1] == ".":
            aas.append((aa_header.strip(), aa_seq.strip()))
        else:
            aa_order.append(aa_header)
            aa_intermediate.append((aa_header.strip(), aa_seq.strip()))
    # sort aa candidates by first and last data bp
    aa_intermediate.sort(key=lambda x: find_index_pair(x[1], "-"))
    # add candidates to references
    aas.extend(aa_intermediate)

    # if no nt refs found, do not process aa refs
    aa_final = aas
    if not nt_has_refs:
        aa_final = aa_intermediate

    # Nt has header AA doesn't
    if len(nts) > len(aa_final):
        printv(
            f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA ({len(nts)}) file than in PEP sequence FASTA file ({len(aa_final)})",
            verbose,
            0,
        )
        return False, []

    result = {}
    i = -1
    for header, sequence in aa_final:
        try:
            if header not in result:
                i += 1
            result[header] = ((header, sequence), (i, *nts[header]))
        except KeyError as e:
            printv(
                f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence FASTA file that does not exist in NUC sequence FASTA file",
                verbose,
                0,
            )
            printv(f"SEQUENCE MISSING: {e}", verbose, 0)
            return False, []
    return result, aa_order

def align_nt(
    aa_file: str,
    nt_file: str,
    out_file: str,
    trimmed_aa: dict,
    specified_dna_table: int,
    verbose: bool,
    compress: bool,
) -> bool:
    """
    Runs pr2codon on a single gene and writes the result to a file

    Args:
    ----
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        out_file (Path): Path to output file
        specified_dna_table (dict): DNA table to use
        verbose (int): Verbosity level
        compress (bool): Whether to compress output
    Returns:
    -------
        bool: Whether the gene was processed successfully
    """
    # TODO clean up docstring and add type hints, add error handling for file not found and further logging/debug

    gene = path.basename(aa_file).split(".")[0]
    printv(f"Doing: {gene}", verbose, 2)
    if not path.exists(aa_file):
        if path.exists(aa_file + ".gz"):
            aa_file += ".gz"
        else:
            if path.exists(aa_file.replace(".gz", "")):
                aa_file = aa_file.replace(".gz", "")
            else:
                printv(f"ERROR CAUGHT in {gene}: AA file does not exist", verbose, 0)
                return False
    if not path.exists(nt_file):
        if path.exists(nt_file + ".gz"):
            nt_file += ".gz"
        else:
            if path.exists(nt_file.replace(".gz", "")):
                nt_file = nt_file.replace(".gz", "")
            else:
                printv(f"ERROR CAUGHT in {gene}: NT file does not exist", verbose, 0)
                return False
    seqs, order = _read_and_convert_fasta_files(gene, aa_file, nt_file, verbose, trimmed_aa)
    if seqs is False:
        return False

    outfile_stem = path.basename(out_file).split(".")[0]
    aligned_result = pn2codon(outfile_stem, specified_dna_table, seqs)
    aligned_lines = aligned_result.splitlines()

    records = []
    for i in range(0, len(aligned_lines) - 1, 2):
        records.append((aligned_lines[i].lstrip(">"), aligned_lines[i + 1]))

    records = _original_order_sort(order, records)

    write_fasta(str(out_file), records, compress)

    return True