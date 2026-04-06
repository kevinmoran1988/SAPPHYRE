import os
from msgspec import json
import sapphyre_tools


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


def get_node_to_seq(nt_db):
    """Get a dictionary of headers to sequences.

    Args:
    ----
        nt_db (RocksDB): The NT rocksdb database.
    Returns:
    -------
        dict[int, bytes]: A dictionary of headers to sequences.
    """

    batches = nt_db.get("getall:filtered_batches")
    if batches is None:
        head_to_seq = json.decode(
            nt_db.get_bytes("getall:nodetoseq"), type=dict[int, bytes]
        )
    else:
        if batches == "1":
            head_to_seq = json.decode(
                nt_db.get_bytes("getall:nodetoseq:1"), type=dict[int, bytes]
            )
        else:
            head_to_seq = {}
            for batch in batches.split(","):
                head_to_seq.update(
                    json.decode(
                        nt_db.get_bytes(f"getall:nodetoseq:{batch}"),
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
    flag_path = os.path.join(path, "rocksdb", "genomic.json")
    if os.path.exists(flag_path):
        with open(flag_path, "r") as f:
            genomic = json.decode(f.read(), type=dict[str, bool])
            return genomic.get("is_genome", False)
    return False


def delete_empty_columns(records):
    """Delete empty columns from an alignment.

    Args:
    ----
        records (list[tuple[str, str]]): A list of headers and sequences.
    Returns:
    -------
        list[tuple[str, str]]: A list of headers and sequences with empty columns removed.
    """
    # Get the length of the first sequence
    length = len(records[0][1])

    # Create a set of indices to keep
    keep_indices = set()

    # Iterate over the columns
    for i in range(length):
        # If any sequence has a letter in the column, add it to the set
        if any(seq[i] != "-" for _, seq in records):
            keep_indices.add(i)

    # Create a list of the filtered sequences
    return [
        (header, "".join([seq[i] for i in keep_indices])) for header, seq in records
    ]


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
        this_index = 1
        for folder in os.listdir(input_dir):
            if folder.startswith("iteration") and os.path.exists(
                os.path.join(input_dir, folder, "iterate", orthoset)
            ):
                this_index = max(int(folder.lstrip("iteration")) + 1, this_index)

        if orthoset_input == "iterate" and this_index > 1:
            orthoset_input = os.path.join(
                input_dir, f"iteration{this_index - 1}", "iterate"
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
