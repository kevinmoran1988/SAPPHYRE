from pyfamsa import Aligner, Sequence


class FamsaAligner:
    def __init__(self, threads: int):
        """Initialize a FamsaAligner instance.

        Args:
        ----
            threads (int): Number of worker threads/processes to use.
        """
        self.aligner = Aligner(threads=threads)

    def align(
        self,
        sequences: list[tuple[str, str]],
    ) -> list[tuple[str, str]]:
        """Align sequences using the FAMSA algorithm.

        Input gaps are stripped before alignment. If fewer than two
        sequences are provided, the gap-stripped input is returned
        unchanged since there is nothing to align.

        Args:
            sequences (list[tuple[str, str]]): A list of (header, sequence) tuples to be aligned.

        Returns:
            list[tuple[str, str]]: A list of (header, aligned_sequence) tuples.
        """
        # Strip gaps from all input sequences before handing them to FAMSA.
        raw_seqs = [(header, seq.replace("-", "")) for header, seq in sequences]

        # FAMSA needs at least two sequences to produce an alignment; for
        # zero/one inputs there's nothing to align, so just return the
        # gap-stripped sequences directly.
        if len(raw_seqs) < 2:
            return raw_seqs

        # Create FAMSA sequences
        famsa_sequences = [
            Sequence(header.encode(), seq.encode()) for header, seq in raw_seqs
        ]

        # Perform alignment using FAMSA
        msa = self.aligner.align(famsa_sequences)

        # Convert aligned sequences back to list of tuples
        return [(sequence.id.decode(), sequence.sequence.decode()) for sequence in msa]
