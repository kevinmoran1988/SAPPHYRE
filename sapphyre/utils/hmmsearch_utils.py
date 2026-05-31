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




def get_bath_results(tbl_output):
    """Parse a BATH bathsearch --tblout file and group hits by target.

    v2 prepends a 'hit ID' column to v1's layout, shifting every field by +1.
    We autodetect by scanning the comment header for that label and applying
    the offset uniformly. ali_from > ali_to means reverse strand.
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

        data[target_name].append(
            (ali_from, ali_to, score, hmm_start, hmm_end, evalue)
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


