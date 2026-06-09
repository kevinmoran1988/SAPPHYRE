from collections import defaultdict, Counter
import csv
import hashlib
from multiprocessing import Pool
import os
from shutil import rmtree
import subprocess
from tempfile import NamedTemporaryFile
from openpyxl import load_workbook
from ..utils.parsers import parse_fasta, write_fasta


def _load_whitelist(whitelist_file):
    """Load whitelist.

    Args:
    ----
        whitelist_file (Any): File path for whitelist.
    Returns:
    -------
        Any: Computed result for  load whitelist.
    """
    whitelist = set()
    if whitelist_file is not None:
        with open(whitelist_file, "r") as bf:
            whitelist = {line.strip() for line in bf if line.strip()}
    return whitelist


def _whitelist_hash(whitelist):
    """Stable fingerprint of the whitelist set.

    Used to namespace the per-gene BLAST cache: whitelisted taxa are excluded
    from the BLAST DB, so a changed whitelist means a different DB (and a
    different reported-hit set under max_target_seqs). Keying the cache on this
    hash makes a whitelist change auto-regenerate instead of reusing stale
    results. Empty whitelist hashes to a stable value, so unfiltered runs share
    one cache.
    """
    joined = ",".join(sorted(whitelist))
    return hashlib.sha1(joined.encode()).hexdigest()[:12]


def _load_taxonomy(names_file):
    """Load taxonomy mapping TaxID -> SynName from CSV or Excel.

    Args:
    ----
        names_file (Any): File path for names.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    taxonomy_data = {}
    generate_names = False
    if names_file is None:
        return taxonomy_data, generate_names

    if os.path.exists(names_file) is False:
        generate_names = True
        return taxonomy_data, generate_names

    if names_file.endswith(".csv"):
        with open(names_file, "r") as infile:
            for line in infile:
                cols = line.strip().split(",")
                if not cols or cols[0] == "TaxID":
                    continue
                if len(cols) >= 2:
                    taxonomy_data[cols[0]] = cols[1]
    else:
        wb_full = load_workbook(names_file)
        ws_full = wb_full.active
        for row in ws_full.iter_rows(min_row=2, values_only=True):
            tax_id = row[0]
            SynName = row[1]
            if tax_id is None:
                continue
            taxonomy_data[str(tax_id)] = SynName
    return taxonomy_data, generate_names


def _prepare_output_dirs(input_folder):
    """Prepare output dirs.

    Args:
    ----
        input_folder (Any): Directory containing input.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    nt_output = os.path.join(input_folder, "nt_blasted")
    aa_output = os.path.join(input_folder, "aa_blasted")

    if os.path.exists(nt_output):
        rmtree(nt_output)
    if os.path.exists(aa_output):
        rmtree(aa_output)

    os.makedirs(nt_output, exist_ok=True)
    os.makedirs(aa_output, exist_ok=True)

    return nt_output, aa_output


SIMILARITY_LOG_FIELDS = [
    "gene",
    "identity_pct",
    "kept_header",
    "kept_taxa",
    "kept_length_bp",
    "kept_match_start",
    "kept_match_end",
    "kept_match_span_bp",
    "kept_match_coverage_pct",
    "kicked_header",
    "kicked_taxa",
    "kicked_length_bp",
    "kicked_match_start",
    "kicked_match_end",
    "kicked_match_span_bp",
    "kicked_match_coverage_pct",
    "length_delta_bp",
]


def _extract_taxa(header):
    """Extract taxa id from FASTA header."""
    parts = header.split("|")
    return parts[2] if len(parts) > 2 else ""


def _build_filtered_result(
    gene_file,
    kept_header,
    kept_seq,
    kept_start,
    kept_end,
    kicked_header,
    kicked_seq,
    kicked_start,
    kicked_end,
    identity,
):
    """Build one structured kick entry.

    Args:
    ----
        gene_file (Any): File path for gene.
        kept_header (Any): Header for the retained sequence.
        kept_seq (Any): Sequence retained after comparison.
        kept_start (Any): Match start on retained sequence.
        kept_end (Any): Match end on retained sequence.
        kicked_header (Any): Header for the removed sequence.
        kicked_seq (Any): Sequence removed after comparison.
        kicked_start (Any): Match start on removed sequence.
        kicked_end (Any): Match end on removed sequence.
        identity (Any): BLAST percent identity.
    Returns:
    -------
        Any: Computed result for  build filtered result.
    """
    kept_len = len(kept_seq)
    kicked_len = len(kicked_seq)
    kept_span = abs(kept_end - kept_start) + 1
    kicked_span = abs(kicked_end - kicked_start) + 1
    kept_coverage = (kept_span / kept_len * 100) if kept_len else 0.0
    kicked_coverage = (kicked_span / kicked_len * 100) if kicked_len else 0.0

    return {
        "gene": gene_file,
        "identity_pct": round(identity, 2),
        "kept_header": kept_header,
        "kept_taxa": _extract_taxa(kept_header),
        "kept_length_bp": kept_len,
        "kept_match_start": kept_start,
        "kept_match_end": kept_end,
        "kept_match_span_bp": kept_span,
        "kept_match_coverage_pct": round(kept_coverage, 2),
        "kicked_header": kicked_header,
        "kicked_taxa": _extract_taxa(kicked_header),
        "kicked_length_bp": kicked_len,
        "kicked_match_start": kicked_start,
        "kicked_match_end": kicked_end,
        "kicked_match_span_bp": kicked_span,
        "kicked_match_coverage_pct": round(kicked_coverage, 2),
        "length_delta_bp": kept_len - kicked_len,
    }


def _format_filtered_result_txt(filtered_result):
    """Build a readable txt log entry for one kick decision."""
    return (
        f"Gene: {filtered_result['gene']}\n"
        f"Identity: {filtered_result['identity_pct']:.2f}%\n"
        f"Kept Header: {filtered_result['kept_header']}\n"
        f"Kept Taxa: {filtered_result['kept_taxa']}\n"
        f"Kept Length: {filtered_result['kept_length_bp']} bp\n"
        f"Kept Match: ({filtered_result['kept_match_start']}, {filtered_result['kept_match_end']}) "
        f"[{filtered_result['kept_match_span_bp']} bp; {filtered_result['kept_match_coverage_pct']:.2f}% coverage]\n"
        f"Kicked Header: {filtered_result['kicked_header']}\n"
        f"Kicked Taxa: {filtered_result['kicked_taxa']}\n"
        f"Kicked Length: {filtered_result['kicked_length_bp']} bp\n"
        f"Kicked Match: ({filtered_result['kicked_match_start']}, {filtered_result['kicked_match_end']}) "
        f"[{filtered_result['kicked_match_span_bp']} bp; {filtered_result['kicked_match_coverage_pct']:.2f}% coverage]\n"
        f"Length Delta (Kept-Kicked): {filtered_result['length_delta_bp']} bp\n"
        "\n"
    )


def _write_similarity_results(outfile, log_format, filtered_results, csv_writer=None):
    """Write formatted similarity records to file."""
    if not filtered_results:
        return
    if log_format == "csv":
        csv_writer.writerows(filtered_results)
        return
    for filtered_result in filtered_results:
        outfile.write(_format_filtered_result_txt(filtered_result))


def filter_gene(
    gene_file,
    blast_db_path,
    full_data,
    whitelist,
    nt_raw_input,
    nt_input,
    aa_input,
    aa_align_input,
    nt_align_input,
    nt_output,
    aa_output,
    compress,
    overwrite=False,
):
    """Filter gene.

    Args:
    ----
        gene_file (Any): File path for gene.
        blast_db_path (Any): Path to blast db.
        full_data (Any): Value for full data.
        whitelist (Any): Value for whitelist.
        nt_raw_input (Any): Value for nt raw input.
        nt_input (Any): Value for nt input.
        aa_input (Any): Value for aa input.
        aa_align_input (Any): Value for aa align input.
        nt_align_input (Any): Value for nt align input.
        nt_output (Any): Value for nt output.
        aa_output (Any): Value for aa output.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    to_kick = set()
    taxa_kicks = Counter()
    filtered_results = []
    print(f"Processing {gene_file}")
    gene_path = os.path.join(nt_raw_input, gene_file)
    gene_db_path = os.path.join(blast_db_path, gene_file)
    os.makedirs(gene_db_path, exist_ok=True)
    kick_stats = defaultdict(Counter)

    tax_ids = set()

    with NamedTemporaryFile() as tmp_seqs:
        db_path = os.path.join(gene_db_path, "current_db")
        # Namespace the cache by the whitelist fingerprint so a changed
        # whitelist auto-regenerates instead of reusing results built from a
        # different DB membership.
        blast_path = os.path.join(
            gene_db_path,
            f"{gene_file}_blast_results.{_whitelist_hash(whitelist)}.txt",
        )

        sequences = {}
        original_seq_names = {}

        # Read gene file
        for i, (header, seq) in enumerate(parse_fasta(gene_path)):
            third_pipe = header.split("|")[2]
            tax_ids.add(third_pipe)
            if third_pipe in whitelist:
                continue
            sequences[str(i)] = seq
            original_seq_names[str(i)] = header

        if overwrite or not os.path.exists(blast_path) or os.path.getsize(blast_path) == 0:
            # Write temporary sequences
            write_fasta(tmp_seqs.name, sequences.items())

            # Run makeblastdb and blastn commands
            makeblastdb_command = [
                "makeblastdb",
                "-in",
                tmp_seqs.name,
                "-dbtype",
                "nucl",
                "-out",
                db_path,
            ]
            subprocess.run(makeblastdb_command, check=True, stdout=subprocess.DEVNULL)

            blastp_command = [
                "blastn",
                "-query",
                tmp_seqs.name,
                "-db",
                db_path,
                "-out",
                blast_path,
                "-outfmt",
                "6 qseqid sseqid pident qstart qend sstart send",
                "-perc_identity",
                "99",
                "-num_threads",
                "1",
            ]
            subprocess.run(blastp_command, check=True, stdout=subprocess.DEVNULL)

        # Parse BLAST results
        with open(blast_path, "r") as infile:
            for line in infile:
                cols = line.strip().split("\t")
                id_a, id_b = cols[0], cols[1]
                identity = float(cols[2])
                start_a, end_a = int(cols[3]), int(cols[4])
                start_b, end_b = int(cols[5]), int(cols[6])

                if id_a == id_b:  # Skip self-hits
                    continue

                header_a, header_b = original_seq_names[id_a], original_seq_names[id_b]
                taxa_a, taxa_b = header_a.split("|")[2], header_b.split("|")[2]

                if header_a in to_kick or header_b in to_kick:
                    continue

                highest_taxonomy_a = full_data.get(taxa_a, None)
                highest_taxonomy_b = full_data.get(taxa_b, None)

                if highest_taxonomy_a is not None and highest_taxonomy_b is not None:
                    if highest_taxonomy_a == highest_taxonomy_b:
                        continue

                len_a = len(sequences[id_a])
                len_b = len(sequences[id_b])

                if len_a > len_b:
                    kick_stats[taxa_b][taxa_a] = kick_stats[taxa_b].get(taxa_a, 0) + 1
                    to_kick.add(header_b)
                    taxa_kicks[taxa_b] += 1
                    filtered_results.append(
                        _build_filtered_result(
                            gene_file,
                            header_a,
                            sequences[id_a],
                            start_a,
                            end_a,
                            header_b,
                            sequences[id_b],
                            start_b,
                            end_b,
                            identity,
                        )
                    )
                else:
                    kick_stats[taxa_b][taxa_a] = kick_stats[taxa_b].get(taxa_a, 0) + 1
                    to_kick.add(header_a)
                    taxa_kicks[taxa_a] += 1
                    filtered_results.append(
                        _build_filtered_result(
                            gene_file,
                            header_b,
                            sequences[id_b],
                            start_b,
                            end_b,
                            header_a,
                            sequences[id_a],
                            start_a,
                            end_a,
                            identity,
                        )
                    )

    # Write filtered NT output
    nt_out_path = os.path.join(nt_output, gene_file)
    nt_final_path = (
        os.path.join(nt_align_input, gene_file)
        if os.path.exists(os.path.join(nt_align_input, gene_file))
        else os.path.join(nt_input, gene_file)
    )

    nt_records = [
        (header, seq)
        for header, seq in parse_fasta(nt_final_path)
        if header not in to_kick
    ]
    if nt_records:
        write_fasta(nt_out_path, nt_records, compress)
    else:
        # Avoid empty output file (breaks merge)
        if os.path.exists(nt_out_path):
            os.remove(nt_out_path)

    # Write filtered AA output
    aa_gene_file = gene_file.replace(".nt.", ".aa.")
    aa_out_path = os.path.join(aa_output, aa_gene_file)
    aa_in_path = (
        os.path.join(aa_align_input, aa_gene_file)
        if os.path.exists(os.path.join(aa_align_input, aa_gene_file))
        else os.path.join(aa_input, aa_gene_file)
    )

    aa_records = [
        (header, seq)
        for header, seq in parse_fasta(aa_in_path)
        if header not in to_kick
    ]
    if aa_records:
        write_fasta(aa_out_path, aa_records, compress)
    else:
        if os.path.exists(aa_out_path):
            os.remove(aa_out_path)

    return filtered_results, taxa_kicks, kick_stats, tax_ids


def main(args):
    """Per-folder mode: run contamination filtering independently within each input folder.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    whitelist = _load_whitelist(args.whitelist)
    taxonomy_data, generate_names = _load_taxonomy(args.names)
    names_file = args.names
    similarity_log_format = getattr(args, "similarity_log_format", "txt")
    overwrite = getattr(args, "overwrite", False)

    # Define the input folder
    for input_folder in args.INPUT:
        nt_raw_input = os.path.join(input_folder, "nt")
        aa_input = os.path.join(input_folder, "aa")
        nt_input = os.path.join(input_folder, "nt")

        aa_align_input = os.path.join(input_folder, "align", "aa")
        nt_align_input = os.path.join(input_folder, "align", "nt")

        nt_output, aa_output = _prepare_output_dirs(input_folder)

        genes = [
            i for i in os.listdir(nt_input) if i.endswith(".fa") or i.endswith(".fa.gz")
        ]

        blast_db_path = os.path.join(input_folder, "blast_dbs")
        os.makedirs(blast_db_path, exist_ok=True)

        if args.processes <= 1:
            thread_results = [
                filter_gene(
                    gene,
                    blast_db_path,
                    taxonomy_data,
                    whitelist,
                    nt_raw_input,
                    nt_input,
                    aa_input,
                    aa_align_input,
                    nt_align_input,
                    nt_output,
                    aa_output,
                    args.compress,
                    overwrite,
                )
                for gene in genes
            ]
        else:
            with Pool(args.processes) as pool:
                thread_results = pool.starmap(
                    filter_gene,
                    [
                        (
                            gene,
                            blast_db_path,
                            taxonomy_data,
                            whitelist,
                            nt_raw_input,
                            nt_input,
                            aa_input,
                            aa_align_input,
                            nt_align_input,
                            nt_output,
                            aa_output,
                            args.compress,
                            overwrite,
                        )
                        for gene in genes
                    ],
                )

        all_taxa_kicks = Counter()
        total_kick_stats = defaultdict(Counter)
        all_tax_ids = set()
        similarity_log_path = os.path.join(
            input_folder, f"99perc_similarity.{similarity_log_format}"
        )
        open_kwargs = {"newline": ""} if similarity_log_format == "csv" else {}
        with open(similarity_log_path, "w", **open_kwargs) as outfile:
            csv_writer = None
            if similarity_log_format == "csv":
                csv_writer = csv.DictWriter(outfile, fieldnames=SIMILARITY_LOG_FIELDS)
                csv_writer.writeheader()
            for filtered_results, kick_counts, kick_stats, tax_ids in thread_results:
                for taxa, count in kick_counts.items():
                    all_taxa_kicks[taxa] += count

                all_tax_ids.update(tax_ids)

                for kicked_taxa, kicked_counter in kick_stats.items():
                    for kicking_taxa, count in kicked_counter.items():
                        total_kick_stats[kicked_taxa][kicking_taxa] += count

                _write_similarity_results(
                    outfile,
                    similarity_log_format,
                    filtered_results,
                    csv_writer=csv_writer,
                )

        if generate_names and names_file is not None:
            with open(names_file, "w") as nf:
                nf.write("TaxID,SynName\n")
                for tax_id in sorted(all_tax_ids):
                    nf.write(f"{tax_id},\n")

        with open(os.path.join(input_folder, "kick_stats.csv"), "w") as outfile2:
            outfile2.write(
                "Kicked Taxa,Most Kicked By,Kicked By Count,Total Kicks Count\n"
            )
            for kicking_taxa, kicked_counter in total_kick_stats.items():
                most_frequently_kicked = (
                    kicked_counter.most_common(1)[0] if kicked_counter else ("", 0)
                )
                total = sum(kicked_counter.values())
                outfile2.write(
                    f"{kicking_taxa},{most_frequently_kicked[0]},{most_frequently_kicked[1]},{total}\n"
                )

        with open(os.path.join(input_folder, "99perc_kicks.txt"), "w") as outfile:
            for taxa, count in all_taxa_kicks.most_common():
                outfile.write(f"{taxa},{count}\n")

    return True


def filter_gene_global(
    gene_file, input_folders, blast_db_path, full_data, whitelist, compress,
    overwrite=False,
):
    """Global mode worker: run one BLAST for this gene across all folders.

    Args:
    ----
        gene_file (Any): File path for gene.
        input_folders (Any): Value for input folders.
        blast_db_path (Any): Path to blast db.
        full_data (Any): Value for full data.
        whitelist (Any): Value for whitelist.
        compress (Any): Whether to gzip-compress output files.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    to_kick = set()
    taxa_kicks = Counter()
    filtered_results = []
    kick_stats = defaultdict(Counter)
    tax_ids = set()

    sequences = {}
    original_seq_names = {}
    folders_with_gene = []

    gid = 0
    for folder in input_folders:
        gene_path = os.path.join(folder, "nt", gene_file)
        if not os.path.exists(gene_path):
            continue
        folders_with_gene.append(folder)

        for header, seq in parse_fasta(gene_path):
            third_pipe = header.split("|")[2]
            tax_ids.add(third_pipe)
            if third_pipe in whitelist:
                continue
            sequences[str(gid)] = seq
            original_seq_names[str(gid)] = header
            gid += 1

    if len(sequences) < 2:
        return filtered_results, taxa_kicks, kick_stats, tax_ids

    gene_db_path = os.path.join(blast_db_path, gene_file)
    os.makedirs(gene_db_path, exist_ok=True)

    with NamedTemporaryFile() as tmp_seqs:
        db_path = os.path.join(gene_db_path, "current_db")
        # Namespace the cache by the whitelist fingerprint so a changed
        # whitelist auto-regenerates instead of reusing results built from a
        # different DB membership.
        blast_path = os.path.join(
            gene_db_path,
            f"{gene_file}_blast_results.{_whitelist_hash(whitelist)}.txt",
        )

        if overwrite or not os.path.exists(blast_path) or os.path.getsize(blast_path) == 0:
            write_fasta(tmp_seqs.name, sequences.items())

            makeblastdb_command = [
                "makeblastdb",
                "-in",
                tmp_seqs.name,
                "-dbtype",
                "nucl",
                "-out",
                db_path,
            ]
            subprocess.run(makeblastdb_command, check=True, stdout=subprocess.DEVNULL)

            blastp_command = [
                "blastn",
                "-query",
                tmp_seqs.name,
                "-db",
                db_path,
                "-out",
                blast_path,
                "-outfmt",
                "6 qseqid sseqid pident qstart qend sstart send",
                "-perc_identity",
                "99",
                "-num_threads",
                "1",
            ]
            subprocess.run(blastp_command, check=True, stdout=subprocess.DEVNULL)

        with open(blast_path, "r") as infile:
            for line in infile:
                cols = line.strip().split("\t")
                id_a, id_b = cols[0], cols[1]
                identity = float(cols[2])
                start_a, end_a = int(cols[3]), int(cols[4])
                start_b, end_b = int(cols[5]), int(cols[6])

                if id_a == id_b:
                    continue

                header_a, header_b = original_seq_names[id_a], original_seq_names[id_b]
                taxa_a, taxa_b = header_a.split("|")[2], header_b.split("|")[2]

                if header_a in to_kick or header_b in to_kick:
                    continue

                highest_taxonomy_a = full_data.get(taxa_a, None)
                highest_taxonomy_b = full_data.get(taxa_b, None)

                if highest_taxonomy_a is not None and highest_taxonomy_b is not None:
                    if highest_taxonomy_a == highest_taxonomy_b:
                        continue

                len_a = len(sequences[id_a])
                len_b = len(sequences[id_b])

                if len_a > len_b:
                    kick_stats[taxa_b][taxa_a] = kick_stats[taxa_b].get(taxa_a, 0) + 1
                    to_kick.add(header_b)
                    taxa_kicks[taxa_b] += 1
                    filtered_results.append(
                        _build_filtered_result(
                            gene_file,
                            header_a,
                            sequences[id_a],
                            start_a,
                            end_a,
                            header_b,
                            sequences[id_b],
                            start_b,
                            end_b,
                            identity,
                        )
                    )
                else:
                    kick_stats[taxa_b][taxa_a] = kick_stats[taxa_b].get(taxa_a, 0) + 1
                    to_kick.add(header_a)
                    taxa_kicks[taxa_a] += 1
                    filtered_results.append(
                        _build_filtered_result(
                            gene_file,
                            header_b,
                            sequences[id_b],
                            start_b,
                            end_b,
                            header_a,
                            sequences[id_a],
                            start_a,
                            end_a,
                            identity,
                        )
                    )

    # Write filtered outputs back into each folder
    for folder in folders_with_gene:
        nt_output = os.path.join(folder, "nt_blasted")
        aa_output = os.path.join(folder, "aa_blasted")

        nt_input = os.path.join(folder, "nt")
        aa_input = os.path.join(folder, "aa")
        aa_align_input = os.path.join(folder, "align", "aa")
        nt_align_input = os.path.join(folder, "align", "nt")

        nt_out_path = os.path.join(nt_output, gene_file)
        nt_final_path = (
            os.path.join(nt_align_input, gene_file)
            if os.path.exists(os.path.join(nt_align_input, gene_file))
            else os.path.join(nt_input, gene_file)
        )

        nt_records = [
            (header, seq)
            for header, seq in parse_fasta(nt_final_path)
            if header not in to_kick
        ]

        aa_gene_file = gene_file.replace(".nt.", ".aa.")
        aa_out_path = os.path.join(aa_output, aa_gene_file)
        aa_in_path = (
            os.path.join(aa_align_input, aa_gene_file)
            if os.path.exists(os.path.join(aa_align_input, aa_gene_file))
            else os.path.join(aa_input, aa_gene_file)
        )

        # If no NT survived for this folder+gene, remove BOTH outputs
        if not nt_records:
            if os.path.exists(nt_out_path):
                os.remove(nt_out_path)
            if os.path.exists(aa_out_path):
                os.remove(aa_out_path)
            continue

        # Write NT
        write_fasta(nt_out_path, nt_records, compress)

        # Write AA only if present and non-empty after kicks
        if os.path.exists(aa_in_path):
            aa_records = [
                (header, seq)
                for header, seq in parse_fasta(aa_in_path)
                if header not in to_kick
            ]
            if aa_records:
                write_fasta(aa_out_path, aa_records, compress)
            else:
                if os.path.exists(aa_out_path):
                    os.remove(aa_out_path)
        else:
            if os.path.exists(aa_out_path):
                os.remove(aa_out_path)

    return filtered_results, taxa_kicks, kick_stats, tax_ids


def global_main(args):
    """Option A: one BLAST check per gene across all input folders.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    whitelist = _load_whitelist(args.whitelist)
    taxonomy_data, generate_names = _load_taxonomy(args.names)
    names_file = args.names
    similarity_log_format = getattr(args, "similarity_log_format", "txt")
    overwrite = getattr(args, "overwrite", False)

    # Prepare output dirs in all folders
    for folder in args.INPUT:
        _prepare_output_dirs(folder)

    # Union of genes across folders
    all_genes = set()
    all_tax_ids = set()
    for folder in args.INPUT:
        nt_dir = os.path.join(folder, "nt")
        if not os.path.isdir(nt_dir):
            continue
        for gene_file in os.listdir(nt_dir):
            if gene_file.endswith(".fa") or gene_file.endswith(".fa.gz"):
                all_genes.add(gene_file)
                # collect tax ids for template creation
                gene_path = os.path.join(nt_dir, gene_file)
                for header, _seq in parse_fasta(gene_path):
                    try:
                        all_tax_ids.add(header.split("|")[2])
                    except (ValueError, IndexError):
                        continue

    # Global blast db cache (shared)
    blast_db_path = os.path.join(args.INPUT[0], "blast_dbs_global")
    os.makedirs(blast_db_path, exist_ok=True)

    if args.processes <= 1:
        thread_results = [
            filter_gene_global(
                gene,
                args.INPUT,
                blast_db_path,
                taxonomy_data,
                whitelist,
                args.compress,
                overwrite,
            )
            for gene in sorted(all_genes)
        ]
    else:
        with Pool(args.processes) as pool:
            thread_results = pool.starmap(
                filter_gene_global,
                [
                    (
                        gene,
                        args.INPUT,
                        blast_db_path,
                        taxonomy_data,
                        whitelist,
                        args.compress,
                        overwrite,
                    )
                    for gene in sorted(all_genes)
                ],
            )

    # Aggregate stats once globally and write to first folder
    out_root = args.INPUT[0]
    all_taxa_kicks = Counter()
    total_kick_stats = defaultdict(Counter)
    similarity_log_path = os.path.join(
        out_root, f"99perc_similarity.global.{similarity_log_format}"
    )
    open_kwargs = {"newline": ""} if similarity_log_format == "csv" else {}
    with open(similarity_log_path, "w", **open_kwargs) as outfile:
        csv_writer = None
        if similarity_log_format == "csv":
            csv_writer = csv.DictWriter(outfile, fieldnames=SIMILARITY_LOG_FIELDS)
            csv_writer.writeheader()
        for filtered_results, kick_counts, kick_stats, tax_ids in thread_results:
            for taxa, count in kick_counts.items():
                all_taxa_kicks[taxa] += count

            for kicked_taxa, kicked_counter in kick_stats.items():
                for kicking_taxa, count in kicked_counter.items():
                    total_kick_stats[kicked_taxa][kicking_taxa] += count

            _write_similarity_results(
                outfile,
                similarity_log_format,
                filtered_results,
                csv_writer=csv_writer,
            )

    if generate_names and names_file is not None:
        with open(names_file, "w") as nf:
            nf.write("TaxID,SynName\n")
            for tax_id in sorted(all_tax_ids):
                nf.write(f"{tax_id},\n")

    with open(os.path.join(out_root, "kick_stats.global.csv"), "w") as outfile2:
        outfile2.write("Kicked Taxa,Most Kicked By,Kicked By Count,Total Kicks Count\n")
        for kicking_taxa, kicked_counter in total_kick_stats.items():
            most_frequently_kicked = (
                kicked_counter.most_common(1)[0] if kicked_counter else ("", 0)
            )
            total = sum(kicked_counter.values())
            outfile2.write(
                f"{kicking_taxa},{most_frequently_kicked[0]},{most_frequently_kicked[1]},{total}\n"
            )

    with open(os.path.join(out_root, "99perc_kicks.global.txt"), "w") as outfile:
        for taxa, count in all_taxa_kicks.most_common():
            outfile.write(f"{taxa},{count}\n")

    return True
