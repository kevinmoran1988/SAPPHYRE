from collections import defaultdict
import json
import os
from tempfile import NamedTemporaryFile
from sapphyre_tools import translate
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.common import famsa_align, log_worker_errors, run_tool, trim_to_codon
from multiprocessing import Pool


def dedupe(sequences):
    """Remove duplicate sequences while preserving first occurrence.

    Args:
    ----
        sequences (Any): Sequence records to process.
    Returns:
    -------
        Any: Computed result for dedupe.
    """
    dupes = set()
    out_sequences = []
    for header, sequence in sequences:
        if sequence in dupes:
            continue
        dupes.add(sequence)
        out_sequences.append((header, sequence))
    return out_sequences


@log_worker_errors
def worker(
    fasta_file,
    out_path,
    sequence_data,
    align_method,
    table,
):
    """Process one FASTA file and apply isoform replacements or insertions.

    Args:
    ----
        fasta_file (Any): File path for fasta.
        out_path (Any): Path to output file.
        sequence_data (Any): Value for sequence data.
        align_method (Any): Value for align method.
    Returns:
    -------
        Any: Computed result for worker.
    """
    print(fasta_file)
    og_pubs = {}
    out_sequences = []
    sequences = []
    replacements = []
    insertions = []
    log = []
    for i, (header, seq) in enumerate(parse_fasta(fasta_file, True)):
        description, data = header.split(" ", 1)
        json_data = json.loads(data)
        pub_gene_id = json_data["pub_gene_id"]

        og_pubs[pub_gene_id] = header, seq, i

        out_sequences.append((header, seq))

    for json_data in sequence_data:
        pub_gene_id = json_data["pub_gene_id"]
        description = json_data["description"]

        if "isoform" in description:
            genome_seq = trim_to_codon(json_data["genome_sequence"])
            sequences.append(
                (
                    "isoform_///" + pub_gene_id + "///" + description,
                    translate(genome_seq, table).strip("*"),
                )
            )
    if align_method == "famsa":
        # With the OG records, as the other aligners get them, so the consensus has data.
        aligned_sequences = famsa_align(out_sequences + sequences)
    else:
        with (
            NamedTemporaryFile(mode="w") as raw_fa_file,
            NamedTemporaryFile(mode="w") as aln_file,
        ):

            short_to_full = {}
            for header, _ in out_sequences + sequences:
                short_to_full[header[:128]] = header

            write_fasta(raw_fa_file.name, out_sequences + sequences)
            if align_method == "clustal":
                run_tool(
                    [
                        "clustalo",
                        "-i",
                        raw_fa_file.name,
                        "-o",
                        aln_file.name,
                        "--threads=1",
                        "--force",
                    ],
                )
            elif align_method == "mafft":
                run_tool(
                    [
                        "mafft",
                        "--thread",
                        "1",
                        "--quiet",
                        "--anysymbol",
                        "--legacygappenalty",
                        raw_fa_file.name,
                    ],
                    stdout=aln_file,
                )
            aligned_sequences = [
                (short_to_full[header[:128]], sequence)
                for header, sequence in parse_fasta(aln_file.name, True)
            ]

    this_consensus = defaultdict(list)
    for header, sequence in aligned_sequences:
        # Every OG record, including one whose description mentions an isoform.
        if not header.startswith("isoform_///"):
            for i, aa in enumerate(sequence):
                this_consensus[i].append(aa)

    pub_to_transcripts = defaultdict(list)
    for header, sequence in aligned_sequences:
        if header.startswith("isoform_///"):
            _, pub_gene_id, description = header.split("///")
            pub_to_transcripts[pub_gene_id].append((description, sequence))

    for pub_gene_id, aligned_sequences in pub_to_transcripts.items():
        # Dedupe
        aligned_sequences = dedupe(aligned_sequences)

        highest_scoring_index = None
        highest_score = -1

        for i, (_, sequence) in enumerate(aligned_sequences):
            score = sum(
                this_consensus[j].count(sequence[j]) for j in range(len(sequence))
            )
            if score > highest_score:
                highest_score = score
                highest_scoring_index = i

        best_head, best_seq = aligned_sequences[highest_scoring_index]
        best_seq = best_seq.replace("-", "")

        if pub_gene_id in og_pubs:
            if best_seq != og_pubs[pub_gene_id][1]:
                i = og_pubs[pub_gene_id][2]
                replacements.append((i, (best_head, best_seq), pub_gene_id))
                log.append(
                    "Replaced: " + og_pubs[pub_gene_id][0] + " with " + best_head
                )
        else:
            insertions.append((0, (best_head, best_seq), pub_gene_id))
            log.append("Inserted: " + best_head)

    for i, (header, seq), pub_gene_id in replacements:
        out_sequences[i] = (og_pubs[pub_gene_id][0], seq)

    insertions.sort(key=lambda x: x[0])
    inserted = 0
    for i, (description, seq), pub_gene_id in insertions:
        # The "<pub_gene_id> {json}" form every record has, so the output reads back in.
        header = pub_gene_id + " " + json.dumps(
            {"pub_gene_id": pub_gene_id, "description": description}
        )
        out_sequences.insert(i + inserted, (header, seq))
        inserted += 1

    if align_method == "famsa":
        out = famsa_align(out_sequences)
    else:
        with (
            NamedTemporaryFile(mode="w") as raw_fa_file,
            NamedTemporaryFile(mode="w") as aln_file,
        ):
            short_to_full = {}
            for header, _ in out_sequences:
                short_to_full[header[:128]] = header
            write_fasta(raw_fa_file.name, out_sequences)
            if align_method == "clustal":
                run_tool(
                    [
                        "clustalo",
                        "-i",
                        raw_fa_file.name,
                        "-o",
                        aln_file.name,
                        "--threads=1",
                        "--force",
                    ],
                )
            else:
                run_tool(
                    ["mafft", "--thread", "1", "--quiet", "--anysymbol", raw_fa_file.name],
                    stdout=aln_file,
                )
            out = []
            for header, sequence in parse_fasta(aln_file.name, True):
                out.append((short_to_full[header[:128]], sequence))
    write_fasta(out_path, out)

    return log


def main(args):
    """Run the isoform entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    print("Begin")
    folder = args.INPUT
    output = args.OUTPUT
    tsv_path = args.tsv

    if not os.path.exists(output):
        os.makedirs(output)

    fasta_files = os.listdir(folder)
    print("Grabbing TSV file")
    data = defaultdict(list)
    with open(tsv_path, "r") as f:
        for line in f:
            # pub_og_id,organism_name,pub_gene_id,description,assembly_accession,genome_sequence
            (
                pub_og_id,
                organism_name,
                pub_gene_id,
                description,
                assembly_accession,
                genome_sequence,
            ) = line.strip().split("\t")
            data[pub_og_id].append(
                {
                    "pub_og_id": pub_og_id,
                    "organism_name": organism_name,
                    "pub_gene_id": pub_gene_id,
                    "description": description,
                    "assembly_accession": assembly_accession,
                    "genome_sequence": genome_sequence,
                }
            )

    arguments = []
    logs = []

    for file in fasta_files:
        fasta_file = os.path.join(folder, file)
        gene_name = file.split(".")[0]
        if args.processes <= 1:
            logs.append(
                worker(
                    fasta_file,
                    os.path.join(output, file),
                    data[gene_name],
                    args.align_method,
                    args.table,
                )
            )
        else:
            arguments.append(
                (
                    fasta_file,
                    os.path.join(output, file),
                    data[gene_name],
                    args.align_method,
                    args.table,
                )
            )

    if args.processes > 1:
        with Pool(args.processes) as p:
            logs = p.starmap(worker, arguments)

    with open(os.path.join(output, "log.txt"), "w") as f:
        for log in logs:
            for line in log:
                f.write(line + "\n")

    print("Done!")
