import subprocess
from tempfile import NamedTemporaryFile
from ..utils.parsers import parse_fasta, write_fasta


def trim_by_reference(recs, ref_ids: set):
    # Normalize sequences first
    recs = [(h, s.replace(".", "-").replace(" ", "").upper()) for h, s in recs]
    if not recs:
        return recs
    
    trims = {} # Dict of unaligned aa positions trimmed. Equivalent to the count of aa removed on each edge

    aln_len = len(recs[0][1])
    if any(len(s) != aln_len for _, s in recs):
        raise SystemExit("ERROR: alignment records not the same length")

    # Identify ref sequences by ID up to first whitespace
    def rid(h): return h.split()[0]
    ref_recs = [s for (h, s) in recs if rid(h) in ref_ids]
    if not ref_recs:
        return recs  # no refs found, do nothing

    # Scan left -> right for first ref residue
    left = 0
    while left < aln_len and all(s[left] == "-" for s in ref_recs):
        left += 1

    # Scan right -> left for last ref residue
    right = aln_len - 1
    while right >= 0 and all(s[right] == "-" for s in ref_recs):
        right -= 1
    
    masked_recs = []
    for h, s in recs:
        trim_left = s[:left]
        trim_right = s[right + 1:]
        final_seq = s[left:right + 1]
        
        left_bp_remove = len(trim_left) - trim_left.count("-")
        right_bp_remove = len(trim_right) - trim_right.count("-")
                
        trims[h] = left_bp_remove, right_bp_remove
        masked_recs.append((h, final_seq))
    
    return trims, masked_recs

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
        trims, recs = trim_by_reference(recs, target_dict)
        
    return recs, trims