import re
from .core import printv
from isal import igzip
from collections import defaultdict
from os import path, remove
from wrap_rocks import RocksDB
from msgspec import Struct
from sapphyre_tools import get_overlap

_GROUP_RE = re.compile(r"(_group\d+)+$")


class HmmHit(Struct):
    node: int
    score: float
    frame: int
    evalue: float | None
    qstart: int
    qend: int
    hmm_start: int | None
    hmm_end: int | None
    gene: str
    query: str
    uid: int | str | None
    seq: str = None
    cluster: int | None = None
    chomp_start: int | None = None
    chomp_end: int | None = None
    strand: str | None = None
    raw_node: int | None = None
    parent: str | None = None


def get_score_difference(score_a: float, score_b: float) -> float:
    """Get the decimal difference between two scores.

    Args:
    ----
        score_a (float): The first score.
        score_b (float): The second score.

    Returns:
    -------
        float: The decimal difference between the two scores.
    """
    # If either score is zero return zero.
    if score_a == 0.0 or score_b == 0.0:
        return 0.0

    # Return the decimal difference between the largest score and the smallest score.
    return max(score_a, score_b) / min(score_a, score_b)


def get_overlap_amount(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Get the overlap between two ranges.

    Args:
    ----
        a_start (int): The starting position of range A.
        a_end (int): The ending position of range A.
        b_start (int): The starting position of range B.
        b_end (int): The ending position of range B.

    Returns:
    -------
        int: The amount of overlap between the two ranges.
    """
    overlap_coords = get_overlap(
        a_start,
        a_end,
        b_start,
        b_end,
        1,
    )
    if overlap_coords is None:
        return 0

    return overlap_coords[1] - overlap_coords[0]


def get_results(hmm_output):
    """Parse hmmsearch output and group hits by query.

    Args:
    ----
        hmm_output (Any): Path to an hmmsearch domtblout file.
    Returns:
    -------
        Any: Computed result for get results.
    """
    data = defaultdict(list)

    is_gz = True
    file_content = None
    if path.exists(hmm_output + ".gz"):
        try:
            with igzip.open(hmm_output + ".gz", "rt") as f:
                file_content = f.readlines()
        except EOFError:
            file_content = ""
    else:
        if path.exists(hmm_output):
            with open(hmm_output, "r") as f:
                file_content = f.readlines()
            is_gz = False

    if not file_content:
        return None

    # Replace with gunzip
    if not is_gz:
        remove(hmm_output)
        with igzip.open(hmm_output + ".gz", "wt") as f:
            f.writelines(file_content)

    for line in file_content:
        if line.startswith("#"):
            continue

        line = line.split()

        query = line[0]

        hmm_start = int(line[15]) - 1
        hmm_end = int(line[16])

        start = int(line[17]) - 1
        end = int(line[18])
        score = float(line[13])

        evalue = float(line[11])

        data[query].append((start, end, score, hmm_start, hmm_end, evalue))

    return data.items()


_CIGAR_RE = re.compile(r"(\d+)([MIDFBN])")


def cigar_clean_slice(target_nt, cigar):
    """Walk a BATH CIGAR and emit a codon-aligned NT slice.

    The output, translated naively from position 0, yields the protein BATH
    inferred (with X for frameshift-corrected codons):
      M, I -> copy target NT verbatim (matched / inserted codons)
      F    -> drop spurious target NT (1- or 2-nt frameshift insertion)
      B, D -> pad with 'N' (1-2 nt frameshift deletion, or full-codon deletion)
      N    -> skip target NT entirely (intron)
    Trailing 1-2 nt are trimmed so the final length is a multiple of 3.

    target_nt is the slice covering ali_from..ali_to in 5'-to-3' alignment
    direction (already reverse-complemented for hits on the minus strand).
    """
    out = []
    pos = 0
    for count, op in _CIGAR_RE.findall(cigar):
        count = int(count)
        if op == "M" or op == "I":
            out.append(target_nt[pos:pos + count])
            pos += count
        elif op == "F" or op == "N":
            pos += count
        elif op == "B" or op == "D":
            out.append("N" * count)
    result = "".join(out)
    extra = len(result) % 3
    if extra:
        result = result[:-extra]
    return result


def get_bath_results(tbl_output):
    """Parse a BATH bathsearch --tblout file and group hits by target.

    v2 prepends a 'hit ID' column to v1's layout, shifting every field by +1.
    We autodetect by scanning the comment header for that label and applying
    the offset uniformly. ali_from > ali_to means reverse strand.

    The CIGAR (when --cigar is set on bathsearch) replaces the trailing
    'description' column, so it's always the last token on a data line.
    Returned per-hit tuple is:
      (ali_from, ali_to, score, hmm_start_0, hmm_end, evalue, cigar_or_None)
    """
    data = defaultdict(list)

    is_gz = True
    file_content = None
    if path.exists(tbl_output + ".gz"):
        try:
            with igzip.open(tbl_output + ".gz", "rt") as f:
                file_content = f.readlines()
        except EOFError:
            file_content = ""
    else:
        if path.exists(tbl_output):
            with open(tbl_output, "r") as f:
                file_content = f.readlines()
            is_gz = False

    if not file_content:
        return None

    if not is_gz:
        remove(tbl_output)
        with igzip.open(tbl_output + ".gz", "wt") as f:
            f.writelines(file_content)

    # Detect v2 layout: the header line lists 'hit ID' as the first column.
    # When detected, every column we care about is shifted by +1 relative to
    # the v1.0.4 layout.
    layout_offset = 0
    for line in file_content:
        if line.startswith("#"):
            # Header lines vary in spacing; just look for the hit-ID label.
            if "hit ID" in line or "hit id" in line.lower():
                layout_offset = 1
                break
            # Stop scanning once we hit the dashed separator (`#---...`).
            if line.startswith("#---"):
                break

    target_idx = 0 + layout_offset
    hmm_from_idx = 5 + layout_offset
    hmm_to_idx = 6 + layout_offset
    ali_from_idx = 8 + layout_offset
    ali_to_idx = 9 + layout_offset
    evalue_idx = 12 + layout_offset
    score_idx = 13 + layout_offset
    min_fields = score_idx + 1

    for line in file_content:
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < min_fields:
            continue

        target_name = fields[target_idx]
        hmm_start = int(fields[hmm_from_idx]) - 1
        hmm_end = int(fields[hmm_to_idx])
        ali_from = int(fields[ali_from_idx])
        ali_to = int(fields[ali_to_idx])
        evalue = float(fields[evalue_idx])
        score = float(fields[score_idx])

        # When --cigar was passed to bathsearch the CIGAR replaces the
        # trailing description column. Detect by sniffing the last token:
        # CIGAR strings only contain digits and the opcode letters.
        cigar = None
        last = fields[-1]
        if last and last != "-" and all(c.isdigit() or c in "MIDFBN" for c in last):
            cigar = last

        data[target_name].append(
            (ali_from, ali_to, score, hmm_start, hmm_end, evalue, cigar)
        )

    return data.items()


def get_diamondhits(
    rocks_hits_db: RocksDB,
) -> dict[str, list]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
    Returns:
        dict[str, list[Hit]]: Dictionary of gene to corresponding hits
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        printv("ERROR: No genes found in hits database", 0)
        printv("Please make sure Diamond completed successfully", 0)
        return None, None
    genes_to_process = present_genes.split(",")

    gene_based_results = []
    for gene in genes_to_process:
        gene_result = rocks_hits_db.get_bytes(f"gethits:{gene}")
        if not gene_result:
            printv(
                f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue",
                0,
            )
            continue
        gene_based_results.append((gene, gene_result))

    return genes_to_process, gene_based_results


def miniscule_multi_filter(
    hits, debug, genes_present, global_cluster_genes, iterate_normalisation=False
):
    """Filter overlapping multi-gene hits by score and overlap rules.

    Args:
    ----
        hits (Any): Collection of hits to process.
        debug (Any): Debug level.
        genes_present (Any): Value for genes present.
        global_cluster_genes (Any): Value for global cluster genes.
        iterate_normalisation (Any): Value for iterate normalisation.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    hits.sort(key=lambda hit: (-hit.score, hit.evalue, hit.gene, hit.qstart))

    MULTI_PERCENTAGE_OF_OVERLAP = 0.3
    MULTI_SCORE_DIFFERENCE = 1.05

    edge_log = []
    log = []
    kicked_indices = set()

    # Assign the highest scoring hit as the 'master'

    masters = [hit for hit in hits if hit.gene == hits[0].gene]
    candidates = [(i, hit) for i, hit in enumerate(hits) if hit.gene != hits[0].gene]

    internal_template = "{},{},{},{},{},Kicked due to miniscule score,{},{},{},{},{}"
    internal_template_kick = "{},{},{},{},{},Kicked due to not being in highest scoring gene: {},{},{},{},{},{}"

    for master in masters:
        master_normalised_gene = _GROUP_RE.sub("", master.gene)

        for i, candidate in candidates:
            # Skip if the candidate has been kicked already or if master and candidate are internal hits:
            if i in kicked_indices:
                continue

            if master.gene == candidate.gene:
                continue

            # Get the distance between the master and candidate
            distance = min(
                master.qend - master.qstart, candidate.qend - candidate.qstart
            )

            # Get the amount and percentage overlap between the master and candidate
            amount_of_overlap = get_overlap_amount(
                master.qstart,
                master.qend,
                candidate.qstart,
                candidate.qend,
            )
            
            if distance == 0:
                continue
            percentage_of_overlap = amount_of_overlap / distance

            # If the overlap is greater than 30% and the score difference is greater than 5%
            if percentage_of_overlap >= MULTI_PERCENTAGE_OF_OVERLAP:

                if (
                    (master.score and candidate.score)
                    and (master.score > candidate.score)
                    and (
                        not (
                            iterate_normalisation
                            and master_normalised_gene
                            == _GROUP_RE.sub("", candidate.gene)
                        )
                    )
                ):
                    score_difference = get_score_difference(
                        master.score, candidate.score
                    )
                    if score_difference < MULTI_SCORE_DIFFERENCE:
                        # If the score difference is not greater than 10% trigger miniscule score.
                        # Miniscule score means hits map to loosely to multiple genes thus
                        # we can't determine a viable hit on a single gene and must kick all.

                        hits_with_cluster_genes = [
                            hit
                            for hit in hits
                            if hit and global_cluster_genes.get(hit.node) == hit.gene
                        ]
                        saved_hits = {hit.uid for hit in hits_with_cluster_genes}
                        kicked_hits = [
                            hit for hit in hits if hit and hit.uid not in saved_hits
                        ]

                        if debug:
                            log = [
                                internal_template.format(
                                    hit.gene,
                                    hit.node,
                                    hit.score,
                                    hit.qstart,
                                    hit.qend,
                                    master.gene,
                                    master.node,
                                    master.score,
                                    master.qstart,
                                    master.qend,
                                )
                                for hit in kicked_hits
                            ]
                        return (
                            [hit.uid for hit in kicked_hits],
                            genes_present,
                            len(hits) - len(hits_with_cluster_genes),
                            log,
                            edge_log,
                        )
                else:
                    edge_log.append(
                        f"{candidate.gene},{candidate.node},{candidate.frame},{candidate.evalue},{master.gene}"
                    )

                # If the score difference is great enough
                # kick the candidate and log the kick.
                if debug:
                    log.append(
                        internal_template_kick.format(
                            candidate.gene,
                            candidate.node,
                            candidate.score,
                            candidate.qstart,
                            candidate.qend,
                            master.gene,
                            master.gene,
                            master.node,
                            master.score,
                            master.qstart,
                            master.qend,
                        )
                    )
                kicked_indices.add(i)

    return (
        [hit.uid for i, hit in enumerate(hits) if i in kicked_indices],
        genes_present,
        len(kicked_indices),
        log,
        edge_log,
    )
