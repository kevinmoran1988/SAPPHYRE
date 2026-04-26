import os
from msgspec import json
import sapphyre_tools


SEQUENCES_FOLDER_NAME = "sequences"
SEQUENCES_DB_SUBPATH = os.path.join(SEQUENCES_FOLDER_NAME, "nt")
GENOMIC_FLAG_SUBPATH = os.path.join(SEQUENCES_FOLDER_NAME, "genomic.json")
HITS_DB_SUBPATH = os.path.join("rocksdb", "hits")


def sequences_db_path(taxa_dir):
    """Return the absolute path to the per-taxa sequences RocksDB.

    Sequences DB is taxa-scoped and shared across orthosets.
    """
    return os.path.join(taxa_dir, SEQUENCES_DB_SUBPATH)


def orthoset_dir(taxa_dir, orthoset):
    """Return the per-orthoset subdirectory under a taxa folder.

    All orthoset-derived output (hits DB, top, align, outlier, merge, etc.)
    lives under this folder.
    """
    if not orthoset:
        raise ValueError("orthoset is required")
    return os.path.join(taxa_dir, orthoset)


def hits_db_path(taxa_dir, orthoset):
    """Return the absolute path to the per-orthoset hits RocksDB."""
    return os.path.join(orthoset_dir(taxa_dir, orthoset), HITS_DB_SUBPATH)


def top_dir(taxa_dir, orthoset):
    """Return the per-orthoset top references folder."""
    return os.path.join(orthoset_dir(taxa_dir, orthoset), "top")


def to_percent(value, name="value"):
    """Convert a value to a decimal fraction.

    Accepts either a 0-1 decimal or a 1-100 whole-number percentage.
    Returns None unchanged if given None.

    Args:
    ----
        value: The numeric value to normalise.
        name: Human-readable label used in the error message.
    Returns:
    -------
        float: The value expressed as a 0-1 fraction.
    Raises:
    ------
        ValueError: If the value cannot be interpreted as a percentage.
    """
    if value is None:
        return None
    if 0 <= value <= 1.0:
        return value
    if value > 1.0:
        return value / 100
    raise ValueError(
        f"Cannot convert {name} to a percent. Use a decimal or a whole number between 0 and 100"
    )


def trim_to_codon(seq: str) -> str:
    """Trim trailing bases so sequence length is divisible by 3.

    Args:
    ----
        seq (str): str value for seq.
    Returns:
    -------
        str: Computed result for trim to codon.
    """
    if not seq:
        return seq
    remainder = len(seq) % 3
    if remainder:
        return seq[:-remainder]
    return seq


def has_non_refrence_entry(
    sequences: list[tuple],
):
    """Returns true if a header in a list of sequence tuples does not contain the reference tag

    Args:
        sequences (list[tuple]): a tuple containing header, sequences

    Returns:
        bool: non reference entry found
    """
    for header, _ in sequences:
        if not header.endswith("."):
            return True

    return False


def get_node_to_seq(hits_db):
    """Get a dictionary of headers to sequences from the hits DB.

    The filtered node-to-seq map is orthoset-specific (Diamond writes only the
    headers that hit references for the active orthoset), so it lives in the
    per-orthoset hits DB.

    Args:
    ----
        hits_db (RocksDB): The per-orthoset hits rocksdb database.
    Returns:
    -------
        dict[int, bytes]: A dictionary of headers to sequences.
    """

    batches = hits_db.get("getall:filtered_batches")
    if batches is None:
        head_to_seq = json.decode(
            hits_db.get_bytes("getall:nodetoseq"), type=dict[int, bytes]
        )
    else:
        if batches == "1":
            head_to_seq = json.decode(
                hits_db.get_bytes("getall:nodetoseq:1"), type=dict[int, bytes]
            )
        else:
            head_to_seq = {}
            for batch in batches.split(","):
                head_to_seq.update(
                    json.decode(
                        hits_db.get_bytes(f"getall:nodetoseq:{batch}"),
                        type=dict[int, bytes],
                    )
                )

    return head_to_seq


def is_genome_by_flag(path):
    """Return whether genome by flag.

    Args:
    ----
        path (Any): Filesystem path.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    flag_path = os.path.join(path, GENOMIC_FLAG_SUBPATH)
    if os.path.exists(flag_path):
        with open(flag_path, "r") as f:
            genomic = json.decode(f.read(), type=dict[str, bool])
            return genomic.get("is_genome", False)
    return False


def get_orthoset(orthoset_input, orthoset, input_dir=None):
    """Return orthoset.

    Args:
    ----
        orthoset_input (Any): Value for orthoset input.
        orthoset (Any): Value for orthoset.
        input_dir (Any): Directory containing input.
    Returns:
    -------
        Any: Computed result for get orthoset.
    """
    if orthoset_input == "iterate" and input_dir:
        # Iteration archives live under the per-orthoset folder:
        #   <input_dir>/<orthoset>/iteration<N>/iterate/<orthoset>
        per_orthoset_root = os.path.join(input_dir, orthoset)
        this_index = 1
        if os.path.isdir(per_orthoset_root):
            for folder in os.listdir(per_orthoset_root):
                if folder.startswith("iteration") and os.path.exists(
                    os.path.join(per_orthoset_root, folder, "iterate", orthoset)
                ):
                    this_index = max(int(folder.lstrip("iteration")) + 1, this_index)

        if this_index > 1:
            orthoset_input = os.path.join(
                per_orthoset_root, f"iteration{this_index - 1}", "iterate"
            )
        else:
            orthoset_input = "orthosets"

    resolved = os.path.join(orthoset_input, orthoset)
    if not os.path.exists(resolved):
        raise FileNotFoundError(
            f"Orthoset {orthoset!r} not found at {resolved!r} "
            f"(searched orthoset_input={orthoset_input!r})"
        )
    return resolved
