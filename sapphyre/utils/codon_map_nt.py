from os import path

from .core import logerr, logv
from .parsers import parse_fasta, write_fasta
from sapphyre_tools import find_index_pair, pn2codon


AARecord = tuple[str, str]
NTRecord = tuple[str, str]
Pn2CodonSeq = tuple[AARecord, tuple[int, str, str]]
Pn2CodonInput = dict[str, Pn2CodonSeq]


def _reconcile_pair_lengths(
    gene: str,
    header: str,
    aa_seq: str,
    nt_seq: str,
    verbose: int,
) -> tuple[str, str]:
    """Force ``3 * (non-gap AA residues) == len(nt_seq)`` for a single record.

    pn2codon aborts the *entire gene* the moment one AA/NT pair disagrees on
    length (its "Peptide and nucleotide lengths are inconsistent" raise). A
    single desynced recovery — e.g. a flank whose AA carries a trailing residue
    with no backing codons — therefore takes out every other sequence in the
    gene, and (because merge hard-requires the NT file the failed gene never
    produced) crashes the downstream merge run entirely.

    Rather than let that happen, trim the unsupported tail off whichever side is
    longer so the pair is internally consistent, and log the header + delta so
    the true upstream source can be pinned on a real run.
    """
    aa_residues = len(aa_seq) - aa_seq.count("-") - aa_seq.count(".")
    expected_nt = aa_residues * 3
    if len(nt_seq) == expected_nt:
        return aa_seq, nt_seq

    if len(nt_seq) > expected_nt:
        # NT tail has no backing AA residues — drop the trailing nucleotides.
        logv(
            f"WARN {gene}: reconciled {header!r} — NT {len(nt_seq)}nt vs "
            f"{aa_residues}aa*3={expected_nt}; trimmed "
            f"{len(nt_seq) - expected_nt}nt from NT tail",
            level=0,
        )
        return aa_seq, nt_seq[:expected_nt]

    # NT is short: AA carries trailing residues with no codons (the GH29 flank
    # case). Gap out that many trailing non-gap residues so the pair lines up.
    drop = aa_residues - len(nt_seq) // 3
    chars = list(aa_seq)
    removed = 0
    for i in range(len(chars) - 1, -1, -1):
        if removed >= drop:
            break
        if chars[i] not in "-.":
            chars[i] = "-"
            removed += 1
    # NT may not be a whole number of codons if it was itself malformed; clamp
    # to the codons the surviving AA residues can back.
    kept_nt = (len(nt_seq) // 3) * 3
    logv(
        f"WARN {gene}: reconciled {header!r} — NT {len(nt_seq)}nt vs "
        f"{aa_residues}aa*3={expected_nt}; trimmed {removed} trailing AA "
        f"residue(s) with no backing codons",
        level=0,
    )
    return "".join(chars), nt_seq[:kept_nt]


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
        logv(f"{label} file resolved to: {alt_path}", level=3)
        return alt_path

    logv(f"ERROR CAUGHT in {gene}: {label} file does not exist", level=0)
    return None


def _load_nt_records(nt_file: str) -> dict[str, NTRecord]:
    """Load NT records keyed by header."""
    return {nt_header: (nt_header, nt_seq) for nt_header, nt_seq in parse_fasta(nt_file)}


def _load_aa_records(aa_file: str) -> tuple[list[AARecord], list[str]]:
    """Load AA candidate records, without references, plus their original order."""
    aa_candidates: list[AARecord] = []
    aa_order: list[str] = []

    for aa_header, aa_seq in parse_fasta(aa_file, True):
        clean_header = aa_header.strip()
        clean_seq = aa_seq.strip().replace(".", "-")

        if clean_header.endswith("."):
            continue

        aa_order.append(clean_header)
        aa_candidates.append((clean_header, clean_seq))

    # Sort candidates by first and last non-gap positions.
    aa_candidates.sort(key=lambda record: find_index_pair(record[1], "-"))
    return aa_candidates, aa_order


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
    nt_records = _load_nt_records(nt_file)
    aa_candidates, aa_order = _load_aa_records(aa_file)

    if len(nt_records) > len(aa_candidates):
        logv((
                f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA "
                f"({len(nt_records)}) file than in PEP sequence FASTA file "
                f"({len(aa_candidates)})"
            ), level=0)
        return None, []

    result: Pn2CodonInput = {}
    for header, aa_seq in aa_candidates:
        if header not in nt_records:
            logv((
                    f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence "
                    f"FASTA file that does not exist in NUC sequence FASTA file"
                ), level=0)
            logv(f"SEQUENCE MISSING: {header!r}", level=0)
            return None, []

        nt_header, nt_seq = nt_records[header]
        aa_seq, nt_seq = _reconcile_pair_lengths(gene, header, aa_seq, nt_seq, verbose)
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
    logv(f"Doing: {gene}", level=2)

    aa_file = _resolve_fasta_path(aa_file, "AA", gene, verbose)
    if aa_file is None:
        return False

    nt_file = _resolve_fasta_path(nt_file, "NT", gene, verbose)
    if nt_file is None:
        return False

    try:
        seqs, order = _read_and_convert_fasta_files(gene, aa_file, nt_file, verbose)
    except FileNotFoundError:
        logerr(f"ERROR CAUGHT in {gene}: file not found")
        return False

    if seqs is None:
        return False

    logv(f"{gene}: AA/NT pairs={len(seqs)} order={len(order)}", level=3)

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
    except ValueError:
        # pn2codon now raises ValueError with a formatted error block.
        logerr(f"ERROR in {gene}")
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
    logv(f"Doing: {gene}", level=2)
    records = aligned_nt_records(aa_records, nt_records, specified_dna_table, verbose, gene)
    if records is None:
        return False
    write_fasta(str(out_file), records, compress)
    return True


def aligned_nt_records(
    aa_records: list[AARecord],
    nt_records: list[NTRecord],
    specified_dna_table: int,
    verbose: int,
    gene: str,
) -> list[tuple[str, str]] | None:
    """The aligned NT records of :func:`align_nt_from_records`, in the order of
    ``aa_records``, or None on an error. Each record depends on its own AA and
    NT only, so a gene's records can be aligned in parts.
    """
    nt_map: dict[str, NTRecord] = {h: (h, s) for h, s in nt_records}

    aa_cands: list[AARecord] = []
    aa_order: list[str] = []
    for header, seq in aa_records:
        clean_header = header.strip()
        clean_seq = seq.strip().replace(".", "-")
        if clean_header.endswith("."):
            continue
        aa_order.append(clean_header)
        aa_cands.append((clean_header, clean_seq))

    # pn2codon expects candidates sorted by (first_non_gap, last_non_gap).
    aa_cands.sort(key=lambda record: find_index_pair(record[1], "-"))

    if len(nt_map) > len(aa_cands):
        logv((
                f"ERROR CAUGHT in {gene}: There are more headers in NUC sequence FASTA "
                f"({len(nt_map)}) file than in PEP sequence FASTA file "
                f"({len(aa_cands)})"
            ), level=0)
        return None

    seqs: Pn2CodonInput = {}
    for header, aa_seq in aa_cands:
        if header not in nt_map:
            logv((
                    f"ERROR CAUGHT in {gene}: There is a single header in PEP sequence "
                    f"FASTA file that does not exist in NUC sequence FASTA file"
                ), level=0)
            logv(f"SEQUENCE MISSING: {header!r}", level=0)
            return None
        nt_header, nt_seq = nt_map[header]
        aa_seq, nt_seq = _reconcile_pair_lengths(gene, header, aa_seq, nt_seq, verbose)
        seqs[header] = ((header, aa_seq), (len(seqs), nt_header, nt_seq))

    logv(f"{gene}: AA/NT pairs={len(seqs)} order={len(aa_order)}", level=3)

    outfile_stem = gene
    try:
        # The aa_file / nt_file args are only used by pn2codon for error
        # context; pass the gene name as a stand-in.
        aligned_result = pn2codon(
            outfile_stem, gene, gene, specified_dna_table, seqs,
        )
    except ValueError:
        logerr(f"ERROR in {gene}")
        return None

    records = _parse_aligned_result(aligned_result)
    return _sort_records_by_original_order(aa_order, records)
