import subprocess
from tempfile import NamedTemporaryFile
from ..utils.parsers import parse_fasta, write_fasta

def clean_sequences(recs):
    for header, sequence in recs:
        yield header, sequence.replace(".", "-").upper()

def align(
    sequences: list[tuple[str, str]],
    reference_sequences: list[tuple[str, str]],
    tmpdir: str,
    target_dict: dict,
        ):
    
    with NamedTemporaryFile(dir=tmpdir) as temp_aln, NamedTemporaryFile(dir=tmpdir) as temp_hmm, NamedTemporaryFile(dir=tmpdir) as temp_candidates, NamedTemporaryFile(dir=tmpdir) as temp_result:
        
        write_fasta(temp_aln.name, reference_sequences)
        # hmmbuild
        subprocess.run(["hmmbuild", temp_hmm.name, temp_aln.name], stdout=subprocess.DEVNULL)

        write_fasta(temp_candidates.name, sequences)
        # hmmalign --mapali -> afa
        subprocess.run([
            "hmmalign",
            "--mapali", temp_aln.name,
            "--outformat", "afa",
            "-o", temp_result.name,
            temp_hmm.name,
            temp_candidates.name
        ])
        recs = list(parse_fasta(temp_result.name, True))
    return clean_sequences(recs)
