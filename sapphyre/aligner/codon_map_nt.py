from os import path, remove
from tempfile import NamedTemporaryFile

from ..utils.parsers import write_fasta, parse_fasta
from ..utils.core import printv
from sapphyre_tools import find_index_pair
from pr2codon import pn2codon


def _original_order_sort(order: list, sequences: list) -> list:
    """Return sequence records in the order of the provided headers.

    Args:
    ----
        order (list): List of headers in desired order
        sequences (list): List of (header, sequence) tuples
    Returns:
    -------
        list: Records sorted to match the original header order
    """
    candidates = {header: (header, seq) for header, seq in sequences}
    output = [candidates.get(header, False) for header in order]
    return [x for x in output if x]


def _read_and_convert_fasta_files(
    gene: str,
    aa_file: str,
    nt_file: str,
    verbose: bool,
) -> dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]:
    """
    Load AA/NT sequence pairs while checking for missing headers and refs.

    Args:
    ----
        gene (str): Name of gene
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        verbose (int): Verbosity level
    Returns:
    -------
        dict[str, tuple[list[tuple[str, str]], list[tuple[str, str]]]]: Mapping of headers to ((AA header, AA sequence), (index, NT header, NT sequence))
    """
    aas = []
    nts = {}

    aa_order = []

    nt_has_refs = False
    for i, (nt_header, nt_seq) in enumerate(parse_fasta(nt_file)):
        if i == 0 and nt_header[-1] == ".":
            nt_has_refs = True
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
    specified_dna_table: int,
    verbose: bool,
    compress: bool,
) -> bool:
    """Run pr2codon on a single gene and write the aligned NT output.

    Args:
    ----
        aa_file (str): Path to amino acid file
        nt_file (str): Path to nucleotide file
        out_file (str): Path to output file
        specified_dna_table (int): DNA table to use
        verbose (int): Verbosity level
        compress (bool): Whether to compress output
    Returns:
    -------
        bool: Whether the gene was processed successfully
    """

    def _resolve_fasta_path(file_path: str, label: str) -> str | None:
        """Resolve FASTA path.

        Args:
        ----
            file_path (str): Path to file.
            label (str): str value for label.
        Returns:
        -------
            str | None: Computed result for  resolve fasta path.
        """
        if path.exists(file_path):
            return file_path
        if file_path.endswith(".gz"):
            alt_path = file_path[:-3]
        else:
            alt_path = file_path + ".gz"
        if path.exists(alt_path):
            printv(f"{label} file resolved to: {alt_path}", verbose, 3)
            return alt_path
        printv(f"ERROR CAUGHT in {gene}: {label} file does not exist", verbose, 0)
        return None

    gene = path.basename(aa_file).split(".")[0]
    printv(f"Doing: {gene}", verbose, 2)
    aa_file = _resolve_fasta_path(aa_file, "AA")
    if aa_file is None:
        return False
    nt_file = _resolve_fasta_path(nt_file, "NT")
    if nt_file is None:
        return False
    try:
        seqs, order = _read_and_convert_fasta_files(gene, aa_file, nt_file, verbose)
    except FileNotFoundError as exc:
        printv(f"ERROR CAUGHT in {gene}: file not found: {exc}", verbose, 0)
        return False
    printv(f"{gene}: AA/NT pairs={len(seqs)} order={len(order)}", verbose, 3)
    if seqs is False:
        return False

    outfile_stem = path.basename(out_file).split(".")[0]
    aligned_result = pn2codon(outfile_stem, specified_dna_table, seqs)
    with NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tmp_fa:
        tmp_fa.write(aligned_result)
        tmp_path = tmp_fa.name

    try:
        records = list(parse_fasta(tmp_path, has_interleave=True))
        # Normalize any bytes to str
        normalized = []
        for header, seq in records:
            if isinstance(header, (bytes, bytearray)):
                header = header.decode()
            if isinstance(seq, (bytes, bytearray)):
                seq = seq.decode()
            normalized.append((header, seq))
        records = normalized
    finally:
        remove(tmp_path)

    if records:
        lengths = {len(seq) for _, seq in records}
        if len(lengths) > 1:
            printv(
                f"WARNING in {gene}: pn2codon output has inconsistent lengths: {sorted(lengths)}",
                verbose,
                0,
            )

    records = _original_order_sort(order, records)

    write_fasta(str(out_file), records, compress)

    return True
