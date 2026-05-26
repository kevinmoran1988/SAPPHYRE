import traceback
from os import path

from .core import printv
from .parsers import parse_fasta, write_fasta
from sapphyre_tools import find_index_pair

from pr2codon import pn2codon


AARecord = tuple[str, str]
NTRecord = tuple[str, str]
Pn2CodonSeq = tuple[AARecord, tuple[int, str, str]]
Pn2CodonInput = dict[str, Pn2CodonSeq]


def _sort_records_by_original_order(
    order: list[str],
    records: list[tuple[str, str]],
) -> list[tuple[str, str]]:
    """Return records in the same order as their original AA headers."""
    records_by_header = dict(records)
    return [
        (header, records_by_header[header])
        for header in order
        if header in records_by_header
    ]


def _resolve_fasta_path(
    file_path: str,
    label: str,
    gene: str,
    verbose: int,
) -> str | None:
    """Resolve a FASTA path, allowing the .gz toggled variant."""
    if path.exists(file_path):
        return file_path

    alt_path = file_path[:-3] if file_path.endswith(".gz") else f"{file_path}.gz"
    if path.exists(alt_path):
        printv(f"{label} file resolved to: {alt_path}", verbose, 3)
        return alt_path

    printv(f"ERROR CAUGHT in {gene}: {label} file does not exist", verbose, 0)
    return None


def _load_nt_records(nt_file: str) -> tuple[dict[str, NTRecord], bool]:
    """Load NT records and detect whether the NT file starts with refs."""
    nt_records: dict[str, NTRecord] = {}
    nt_has_refs = False

    for i, (nt_header, nt_seq) in enumerate(parse_fasta(nt_file)):
        if i == 0 and nt_header.endswith("."):
            nt_has_refs = True
        nt_records[nt_header] = (nt_header, nt_seq)

    return nt_records, nt_has_refs


def _load_aa_records(aa_file: str) -> tuple[list[AARecord], list[AARecord], list[str]]:
    """Load AA records split into refs and candidates plus the original order."""
    aa_refs: list[AARecord] = []
    aa_candidates: list[AARecord] = []
    aa_order: list[str] = []

    for aa_header, aa_seq in parse_fasta(aa_file, True):
        clean_header = aa_header.strip()
        clean_seq = aa_seq.strip().replace(".", "-")

        if clean_header.endswith("."):
            aa_refs.append((clean_header, clean_seq))
            continue

        aa_order.append(clean_header)
        aa_candidates.append((clean_header, clean_seq))

    # Sort candidates by first and last non-gap positions.
    aa_candidates.sort(key=lambda record: find_index_pair(record[1], "-"))
    return aa_refs, aa_candidates, aa_order


def _parse_aligned_result(aligned_result: str) -> list[tuple[str, str]]:
    """Parse pn2codon's two-line FASTA-style output into header/sequence records.

    pn2codon writes each record as exactly two lines — a header line followed
    by its sequence line — and the whole string is newline-terminated, so
    splitlines() always yields an even number of lines. Any translation error
    raises ValueError mid-stream, so we never see partial output here. Header
    lines are written without a leading '>'; the lstrip guards against a
    future pn2codon change that adds one.
    """
    aligned_lines = aligned_result.splitlines()
    return [
        (aligned_lines[i].lstrip(">"), aligned_lines[i + 1])
        for i in range(0, len(aligned_lines), 2)
    ]


def _read_and_convert_fasta_files(
    gene: str,
    aa_file: str,
    nt_file: str,
    verbose: int,
) -> tuple[Pn2CodonInput | None, list[str]]:
    """Load AA/NT pairs and convert them into pn2codon's expected input shape."""
    nt_records, nt_has_refs = _load_nt_records(nt_file)
    aa_refs, aa_candidates, aa_order = _load_aa_records(aa_file)

    aa_final = aa_refs + aa_candidates if nt_has_refs else aa_candidates

    if len(nt_records) > len(aa_final):
        printv(
            (
                f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA "
                f"({len(nt_records)}) file than in PEP sequence FASTA file "
                f"({len(aa_final)})"
            ),
            verbose,
            0,
        )
        return None, []

    result: Pn2CodonInput = {}
    for header, aa_seq in aa_final:
        if header not in nt_records:
            printv(
                (
                    f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence "
                    f"FASTA file that does not exist in NUC sequence FASTA file"
                ),
                verbose,
                0,
            )
            printv(f"SEQUENCE MISSING: {header!r}", verbose, 0)
            return None, []

        nt_header, nt_seq = nt_records[header]
        result[header] = ((header, aa_seq), (len(result), nt_header, nt_seq))

    return result, aa_order


def align_nt(
    aa_file: str,
    nt_file: str,
    out_file: str,
    specified_dna_table: int,
    verbose: int,
    compress: bool,
) -> bool:
    """Run pn2codon on a single gene and write aligned NT output."""

    # Strip all extensions (e.g. "gene.aa.fa" -> "gene") for user-facing logs.
    gene = path.basename(aa_file).split(".")[0]
    printv(f"Doing: {gene}", verbose, 2)

    aa_file = _resolve_fasta_path(aa_file, "AA", gene, verbose)
    if aa_file is None:
        return False

    nt_file = _resolve_fasta_path(nt_file, "NT", gene, verbose)
    if nt_file is None:
        return False

    try:
        seqs, order = _read_and_convert_fasta_files(gene, aa_file, nt_file, verbose)
    except FileNotFoundError as exc:
        printv(f"ERROR CAUGHT in {gene}: file not found: {exc}\n{traceback.format_exc()}", verbose, 0)
        return False

    if seqs is None:
        return False

    printv(f"{gene}: AA/NT pairs={len(seqs)} order={len(order)}", verbose, 3)

    # Basename stem of the output file, passed to pn2codon as its `_file_steem`
    # argument. pn2codon currently ignores the value but still requires it.
    outfile_stem = path.basename(out_file).split(".")[0]
    try:
        aligned_result = pn2codon(
            outfile_stem,
            aa_file,
            nt_file,
            specified_dna_table,
            seqs,
        )
    except ValueError as exc:
        # pn2codon now raises ValueError with a formatted error block.
        printv(f"ERROR in {gene}: {exc}\n{traceback.format_exc()}", verbose, 0)
        return False

    records = _parse_aligned_result(aligned_result)
    records = _sort_records_by_original_order(order, records)

    write_fasta(str(out_file), records, compress)

    return True


def align_nt_from_records(
    aa_records: list[AARecord],
    nt_records: list[NTRecord],
    out_file: str,
    specified_dna_table: int,
    verbose: int,
    compress: bool,
    gene: str = "",
) -> bool:
    """In-memory variant of :func:`align_nt`.

    Skips the AA/NT fasta reads (and the temp NT write that callers would
    otherwise have to do) by accepting the records the caller already has on
    hand.  ``aa_records`` is the full AA list (refs + candidates) in whatever
    order the caller wrote it to disk; the output NT fasta is written in the
    same order, so downstream consumers see no behaviour change.
    """
    if not gene:
        gene = path.basename(out_file).split(".")[0]
    printv(f"Doing: {gene}", verbose, 2)

    nt_map: dict[str, NTRecord] = {h: (h, s) for h, s in nt_records}
    nt_has_refs = any(h.endswith(".") for h in nt_map)

    aa_refs: list[AARecord] = []
    aa_cands: list[AARecord] = []
    aa_order: list[str] = []
    for header, seq in aa_records:
        clean_header = header.strip()
        clean_seq = seq.strip().replace(".", "-")
        if clean_header.endswith("."):
            aa_refs.append((clean_header, clean_seq))
            continue
        aa_order.append(clean_header)
        aa_cands.append((clean_header, clean_seq))

    # pn2codon expects candidates sorted by (first_non_gap, last_non_gap).
    aa_cands.sort(key=lambda record: find_index_pair(record[1], "-"))
    aa_final = aa_refs + aa_cands if nt_has_refs else aa_cands

    if len(nt_map) > len(aa_final):
        printv(
            (
                f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA "
                f"({len(nt_map)}) file than in PEP sequence FASTA file "
                f"({len(aa_final)})"
            ),
            verbose, 0,
        )
        return False

    seqs: Pn2CodonInput = {}
    for header, aa_seq in aa_final:
        if header not in nt_map:
            printv(
                (
                    f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence "
                    f"FASTA file that does not exist in NUC sequence FASTA file"
                ),
                verbose, 0,
            )
            printv(f"SEQUENCE MISSING: {header!r}", verbose, 0)
            return False
        nt_header, nt_seq = nt_map[header]
        seqs[header] = ((header, aa_seq), (len(seqs), nt_header, nt_seq))

    printv(f"{gene}: AA/NT pairs={len(seqs)} order={len(aa_order)}", verbose, 3)

    outfile_stem = path.basename(out_file).split(".")[0]
    try:
        # The aa_file / nt_file args are only used by pn2codon for error
        # context; pass the gene name as a stand-in.
        aligned_result = pn2codon(
            outfile_stem, gene, gene, specified_dna_table, seqs,
        )
    except ValueError as exc:
        printv(f"ERROR in {gene}: {exc}\n{traceback.format_exc()}", verbose, 0)
        return False

    records = _parse_aligned_result(aligned_result)
    records = _sort_records_by_original_order(aa_order, records)
    write_fasta(str(out_file), records, compress)
    return True
