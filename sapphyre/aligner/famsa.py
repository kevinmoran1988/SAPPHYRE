from pyfamsa import Aligner, Sequence


class FamsaAligner:
    def __init__(self, threads: int):
        """Initialize a FamsaAligner instance.

        Args:
        ----
            threads (int): Number of worker threads/processes to use.
        Returns:
        -------
            None: None.
        """
        self.aligner = Aligner(threads=threads)

    def align(
        self,
        sequences: list[tuple[str, str]],
    ) -> list[tuple[str, str]]:
        """Aligns sequences using the FAMSA algorithm.
        This function takes a list of sequences and performs
        multiple sequence alignment using the FAMSA algorithm. The aligned sequences
        are returned as a list of tuples, where each tuple contains the sequence ID and
        the aligned sequence.

        Args:
            sequences (list[tuple[str, str]]): A list of tuples containing candidate sequence IDs and sequences to be aligned.
            aligner_threads (int): Number of threads to use for alignment.

        Returns:
            list[tuple[str, str]]: A list of tuples containing sequence IDs and aligned sequences.
        """
        # TODO: Add debug logging for the alignment process with raw file output and printv
        # Combine sequences and references, removing gaps from the reference sequences
        raw_seqs = [(header, seq.replace("-", "")) for header, seq in sequences]

        # Create FAMSA sequences
        famsa_sequences = [
            Sequence(header.encode(), seq.encode()) for header, seq in raw_seqs
        ]

        # Perform alignment using FAMSA
        msa = self.aligner.align(famsa_sequences)

        # Convert aligned sequences back to list of tuples
        return [(sequence.id.decode(), sequence.sequence.decode()) for sequence in msa]
