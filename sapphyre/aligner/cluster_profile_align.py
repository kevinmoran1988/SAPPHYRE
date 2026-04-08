import os
from subprocess import run
from tempfile import TemporaryDirectory

from ..utils.parsers import write_fasta
from .cluster_profiles import generate_clusters
from .common import postprocess_subalignments


def align(
    sequences: list[tuple[str, str]],
    reference_alignment: list[tuple[str, str]],
    aligner_threads: int,
    tmpdir: str,
    target_dict: dict,
) -> list[tuple[str, str]]:
    """
    Cluster-aligns sequences using Clustal Omega for cluster alignment and profile merging,
    then postprocesses insertions using gap-aware subalignment correction.

    Args:
        sequences: Candidate sequences (header, seq)
        reference_alignment: Aligned reference sequences (header, seq)
        aligner_threads: Thread count for Clustal Omega
        tmpdir: Parent temp directory under which a per-call workspace is created
        target_dict: Header-rewrite map passed through to postprocess_subalignments

    Returns:
        Final list of aligned (header, sequence) tuples (refs + candidates)
    """
    with TemporaryDirectory(dir=tmpdir) as gene_tmpdir:
        # Step 1: Cluster candidate sequences
        clusters = generate_clusters(
            sequences=sequences,
            tmpdir=gene_tmpdir,
            approx_identity=85.0,
            minimum_member_coverage=70.0,
            subcluster_threshold=1000,
            target_subcluster_size=500,
            threads=aligner_threads,
        )

        # Step 2: Write initial reference alignment
        ref_path = os.path.join(gene_tmpdir, "ref_initial.fa")
        write_fasta(ref_path, reference_alignment)

        # Step 3: Align each cluster and profile-align into reference.
        #
        # NOTE: ref_path is intentionally NOT updated between iterations.
        # Each cluster must be profile-aligned against the SAME original
        # reference so that every part_*.fa shares one coordinate system.
        # postprocess_subalignments / get_insertions then takes the union
        # of insertions across all parts and reinserts them into the
        # original ref. Updating ref_path iteratively would shift the
        # reference coordinates per cluster and break that union logic.
        for idx, cluster_seqs in clusters.items():
            cluster_fa = os.path.join(gene_tmpdir, f"cluster_{idx}.fa")
            cluster_aln = os.path.join(gene_tmpdir, f"cluster_{idx}.aln")
            part_output = os.path.join(gene_tmpdir, f"part_{idx}.fa")

            # Align cluster with Clustalo
            if len(cluster_seqs) == 1:
                write_fasta(cluster_aln, cluster_seqs)
            else:
                write_fasta(cluster_fa, cluster_seqs)
                run(
                    [
                        "clustalo",
                        "--infile",
                        cluster_fa,
                        "--outfile",
                        cluster_aln,
                        "--threads",
                        str(aligner_threads),
                        "--full",
                    ],
                    check=True,
                )

            # Merge with current reference using Clustal Omega
            command = [
                "clustalo",
                "--p1",
                ref_path,
                "--p2",
                cluster_aln,
                "-o",
                part_output,
                "--threads",
                str(aligner_threads),
                "--full",
                "--force",
                "--is-profile",
            ]

            run(command, check=True)

        # Step 4: Postprocess insertions
        return postprocess_subalignments(
            parent_tmpdir=gene_tmpdir,
            target_dict=target_dict,
            ref_path=ref_path,
            candidate_headers={i[0] for i in sequences},
        )
