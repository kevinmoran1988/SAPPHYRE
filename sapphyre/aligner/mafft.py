from os import path
import subprocess
from tempfile import TemporaryDirectory

from ..utils.parsers import parse_fasta, write_fasta


def align(
    sequences: list[tuple[str, str]],
    aligner_threads: int,
    tmpdir: str,
) -> list[tuple[str, str]]:
    """Aligns sequences using mafft.
    This function takes a list of sequences and performs
    multiple sequence alignment using the mafft algorithm. The aligned sequences
    are returned as a list of tuples, where each tuple contains the sequence ID and
    the aligned sequence.
    
    Args:
        sequences (list[tuple[str, str]]): A list of tuples containing candidate sequence IDs and sequences to be aligned.
        aligner_threads (int): Number of threads to use for alignment.
        tmpdir (str): Temporary directory to store intermediate files.
    Returns:
        list[tuple[str, str]]: A list of tuples containing sequence IDs and aligned sequences.
    """
    with TemporaryDirectory(dir=tmpdir) as gene_tmpdir:
        temp_file = path.join(gene_tmpdir, "raw.fasta")
        result_file = path.join(gene_tmpdir, "aligned.fasta")
        
        # Write input FASTA
        write_fasta(temp_file, sequences)
        
        # Build MAFFT command
        cmd = [
            "mafft",
            "--localpair",
            "--quiet",
            "--anysymbol",
            "--thread", str(aligner_threads),
            temp_file,
        ]
        
        # Run alignment and capture to file
        with open(result_file, "w") as outfile:
            subprocess.run(cmd, stdout=outfile, check=True)
            
        # Return parsed aligned result
        return list(parse_fasta(result_file, has_interleave=True))
        