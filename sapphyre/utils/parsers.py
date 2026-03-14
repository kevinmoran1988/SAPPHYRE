from collections.abc import Generator
from isal import igzip as isal_gzip
from needletail import parse_fastx_file


def parse_fasta(
    path: str,
    has_interleave=False,
) -> Generator[tuple[str, str], None, None]:
    """Iterate over a Fasta file returning sequence records as string tuples.

    Args:
    ----
        path (str): Filesystem path.
        has_interleave (Any): Boolean flag controlling whether to interleave.
    Returns:
    -------
        Generator[tuple[str, str], None, None]: Generator yielding processed items.
    """
    if has_interleave or str(path).rsplit(".", maxsplit=1)[-1] in {"fastq", "fq", "gz"}:
        fa = parse_fastx_file(str(path))
        for entry in fa:  # Deinterleave
            yield entry.id, entry.seq
    else:
        with open(path) as fp:
            header = None
            sequence_lines = []
            for line in fp:
                line = line.strip()
                if not line:
                    continue

                if line.startswith(">"):
                    if header is not None:
                        yield header, "".join(sequence_lines)
                    header = line.lstrip(">").strip()
                    sequence_lines = []
                    continue

                if header is None:
                    raise ValueError(
                        f"Malformed FASTA in {path}: sequence data encountered before a header"
                    )

                sequence_lines.append(line)

            if header is not None:
                yield header, "".join(sequence_lines)


def parse_fasta_headers(path: str, has_interleave=False) -> Generator[str, None, None]:
    """Iterate over a Fasta file returning only headers.

    Args:
    ----
        path (str): Filesystem path.
        has_interleave (Any): Boolean flag controlling whether to interleave.
    Returns:
    -------
        Generator[str, None, None]: Generator yielding processed items.
    """
    if has_interleave or str(path).rsplit(".", maxsplit=1)[-1] in {"fastq", "fq", "gz"}:
        fa = parse_fastx_file(str(path))
        for entry in fa:
            yield entry.id
    else:
        with open(path) as fp:
            for line in fp:
                if line.startswith(">"):
                    yield line.lstrip(">").strip()


HEADER_TEMPLATE = ">{}\n{}\n"


def write_fasta(path: str, records: tuple[str, str], compress=False):
    """Writes sequence records to a Fasta format file.

    Args:
    ----
        path (str): Filesystem path.
        records (tuple[str, str]): Sequence records to process.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        None: None.
    """
    func = open
    path = str(path)
    if compress:
        if not path.endswith(".gz"):
            path += ".gz"
        func = isal_gzip.open
    elif path.endswith(".gz"):
        path = path.rstrip(".gz")

    with func(path, "wb") as fp:
        for header, sequence in records:
            fp.write(HEADER_TEMPLATE.format(header, sequence).encode())


def write_two_line_fasta(path: str, records: list[str], compress=False):
    """Write two line FASTA.

    Args:
    ----
        path (str): Filesystem path.
        records (list[str]): Sequence records to process.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        None: None.
    """
    func = open
    if compress:
        path += ".gz"
        func = isal_gzip.open

    with func(path, "wb") as fp:
        for i in range(0, len(records), 2):
            fp.write(f"{records[i]}\n{records[i+1]}\n".encode())
