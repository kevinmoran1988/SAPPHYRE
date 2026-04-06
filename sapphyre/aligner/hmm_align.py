import subprocess
from tempfile import NamedTemporaryFile
from ..utils.parsers import parse_fasta, write_fasta


def clean_sequences(recs):
    """Clean sequences by removing any existing alignment and forcing uppercase.

    Args:
    ----
        recs (list): List of tuples containing header and sequence to clean.
    Returns:
    -------
        Generator: Generator yielding cleaned `(header, sequence)` tuples.
    """
    for header, sequence in recs:
        yield header, sequence.replace(".", "-").upper()


def align(
    sequences: list[tuple[str, str]],
    reference_sequences: list[tuple[str, str]],
    tmpdir: str,
    target_dict: dict,
):
    """Align sequences.

    Args:
    ----
        sequences (list[tuple[str, str]]): Sequence records to process.
        reference_sequences (list[tuple[str, str]]): Reference sequence records.
        tmpdir (str): Temporary directory used to create intermediate alignment files.
        target_dict (dict): Mapping of normalized headers to original headers.
    Returns:
    -------
        Generator: Generator yielding aligned `(header, sequence)` tuples.
    """
    with (
        NamedTemporaryFile(dir=tmpdir) as temp_aln,
        NamedTemporaryFile(dir=tmpdir) as temp_hmm,
        NamedTemporaryFile(dir=tmpdir) as temp_candidates,
        NamedTemporaryFile(dir=tmpdir) as temp_result,
    ):

        write_fasta(temp_aln.name, reference_sequences)
        # hmmbuild
        subprocess.run(
            ["hmmbuild", temp_hmm.name, temp_aln.name],
            stdout=subprocess.DEVNULL,
            check=True,
        )

        write_fasta(temp_candidates.name, sequences)
        # hmmalign --mapali -> afa
        subprocess.run(
            [
                "hmmalign",
                "--mapali",
                temp_aln.name,
                "--outformat",
                "afa",
                "-o",
                temp_result.name,
                temp_hmm.name,
                temp_candidates.name,
            ],
            check=True,
        )
        recs = list(parse_fasta(temp_result.name, True))
    return clean_sequences(recs)
