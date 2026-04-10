import subprocess
from tempfile import NamedTemporaryFile
from ..utils.parsers import parse_fasta, write_fasta


def align(
    sequences: list[tuple[str, str]],
    reference_sequences: list[tuple[str, str]],
    tmpdir: str,
):
    """Align sequences.

    Header remapping (normalized -> original) is handled uniformly in
    output_sequences after alignment, so no target_dict is needed here.

    Args:
    ----
        sequences (list[tuple[str, str]]): Sequence records to process.
        reference_sequences (list[tuple[str, str]]): Reference sequence records.
        tmpdir (str): Temporary directory used to create intermediate alignment files.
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
    # Normalize hmmalign output: convert insertion dots to gap dashes and
    # force uppercase so downstream consumers see a single canonical form.
    return ((header, seq.replace(".", "-").upper()) for header, seq in recs)
