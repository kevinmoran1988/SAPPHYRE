from os import path
import subprocess
from tempfile import TemporaryDirectory

from ..utils.parsers import parse_fasta, write_fasta


def align(
    msa: list[tuple[str, str]],
    fragments: list[tuple[str, str]],
    aligner_threads: int,
    tmpdir: str,
):
    """Uses mafft to align fragment sequences to an MSA.
    This function takes an Alignment and a list of fragments and performs
    multiple sequence alignment using the mafft add fragments algorithm.
    The aligned sequences are returned as a list of tuples, where each tuple contains the sequence ID and
    the aligned sequence.

    Args:
        msa (list[tuple[str, str]]): Reference multiple sequence alignment, as (header, sequence) tuples.
        fragments (list[tuple[str, str]]): Candidate fragment sequences to add to the MSA, as (header, sequence) tuples.
        aligner_threads (int): Number of threads to use for alignment.
        tmpdir (str): Temporary directory under which a per-call workspace is created.
    Returns:
        list[tuple[str, str]]: A list of tuples containing sequence IDs and aligned sequences.
    """
    with TemporaryDirectory(dir=tmpdir) as gene_tmpdir:
        # Write input FASTA
        msa_file = path.join(gene_tmpdir, "msa.fasta")
        fragments_file = path.join(gene_tmpdir, "fragments.fasta")
        result_file = path.join(gene_tmpdir, "aligned.fasta")

        write_fasta(msa_file, msa)
        write_fasta(fragments_file, fragments)

        # Build mafft command
        cmd = [
            "mafft",
            "--anysymbol",
            "--quiet",
            "--legacygappenalty",
            "--addfragments",
            fragments_file,
            "--thread",
            str(aligner_threads),
            msa_file,
        ]

        # Run alignment and capture output
        with open(result_file, "w") as outfile:
            subprocess.run(cmd, check=True, stdout=outfile)

        # Return parsed aligned result
        return list(parse_fasta(result_file, has_interleave=True))
