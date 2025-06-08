from os import path
import subprocess
from tempfile import TemporaryDirectory

from ..utils.parsers import parse_fasta, write_fasta


def align(
        sequences: list[tuple[str, str]],
        aligner_threads: int,
        tmpdir: str,
    ):
    """Aligns sequences using clustalo.
    This function takes a list of sequences and performs
    multiple sequence alignment using the clustalo algorithm. The aligned sequences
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
        # Write input FASTA
        temp_file = path.join(gene_tmpdir, "raw.fasta")
        result_file = path.join(gene_tmpdir, "aligned.fasta")
        
        write_fasta(temp_file, sequences)
        
        # Build clustalo command
        cmd = [
            "clustalo",
            "-i",
            temp_file,
            "-o",
            result_file,
            f"--thread={aligner_threads}",
            "--full",
            "--force"
        ]
        
        # Run alignment
        subprocess.run(cmd, check=True)
        
        # Return parsed aligned result
        return list(parse_fasta(result_file, has_interleave=True))