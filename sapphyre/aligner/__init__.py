from collections import defaultdict
from multiprocessing import Process, Queue, connection as mp_connection
from multiprocessing.pool import Pool
from os import listdir, makedirs, path
from shutil import rmtree
from tempfile import NamedTemporaryFile

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.common import delete_empty_columns, get_orthoset, has_non_refrence_entry
from xxhash import xxh3_64
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils import column_cull
from . import (
    addfrags,
    clustalo,
    cluster_profile_align,
    codon_map_nt,
    famsa,
    mafft,
    hmm_align,
)
from sapphyre_tools import find_index_pair

_pool_aligner = None


def _is_coord_span(token: str) -> bool:
    """Return True when token matches genomic span format `start-end`."""
    left, sep, right = token.partition("-")
    return bool(sep) and left.isdigit() and right.isdigit()


def _candidate_header_fields(header: str) -> list[str]:
    """Return header fields with optional genomic coord/strand suffix removed."""
    fields = header.split("|")
    if len(fields) >= 6 and _is_coord_span(fields[-2]) and fields[-1] in {"+", "-"}:
        return fields[:-2]
    return fields


def _candidate_strand(header: str):
    """Return candidate strand as '+'/'-' when present, else None."""
    fields = header.split("|")
    if len(fields) >= 2 and _is_coord_span(fields[-2]) and fields[-1] in {"+", "-"}:
        return fields[-1]

    fields = _candidate_header_fields(header)
    if len(fields) > 4:
        try:
            return "-" if int(fields[4]) < 0 else "+"
        except ValueError:
            return None
    return None


def _init_pool_worker(aligner_instance):
    """Initialize a pool worker with a shared aligner instance.

    Args:
    ----
        aligner_instance (Any): Value for aligner instance.
    Returns:
    -------
        None: None.
    """
    global _pool_aligner
    _pool_aligner = aligner_instance


def _pool_align_gene(gene):
    """Align one gene using the shared pool aligner.

    Args:
    ----
        gene (Any): Gene identifier.
    Returns:
    -------
        Any: Computed result for  pool align gene.
    """
    try:
        return _pool_aligner.align(gene, assigned_threads=1)
    except Exception as e:
        print(f"Error aligning {gene}: {e}")
        return False


class Aligner:
    def __init__(
        self,
        is_genome,
        gene_finding_mode,
        reference_align_method,
        candidate_align_method,
        aa_path,
        nt_path,
        aa_result_path,
        nt_result_path,
        reference_input,
        available_processes,
        tmpdir,
        compress,
        verbose,
        debug,
        table,
        disable_column_cull,
        log_dir,
    ):
        """Initialize a Aligner instance.

        Args:
        ----
            is_genome (Any): Boolean flag controlling whether to genome.
            reference_align_method (Any): Value for reference align method.
            candidate_align_method (Any): Value for candidate align method.
            aa_path (Any): Path to amino-acid FASTA data.
            nt_path (Any): Path to nucleotide FASTA data.
            aa_result_path (Any): Path to aa result.
            nt_result_path (Any): Path to nt result.
            reference_input (Any): Value for reference input.
            available_processes (Any): Value for available processes.
            tmpdir (Any): Temporary directory used to create intermediate files.
            compress (Any): Whether to gzip-compress output files.
            verbose (Any): Verbosity level.
            debug (Any): Debug level.
            table (Any): Value for table.
            disable_column_cull (Any): Boolean flag controlling whether to column cull.
            log_dir (Any): Directory containing log.
        Returns:
        -------
            None: None.
        """
        self.aa_path = aa_path
        self.nt_path = nt_path

        self.aa_result_path = aa_result_path
        self.nt_result_path = nt_result_path

        self.gene_finding_mode = gene_finding_mode
        self.reference_align_method = reference_align_method
        self.candidate_align_method = candidate_align_method

        self.aligner = None
        self.available_processes = available_processes

        self.reference_input = reference_input
        self.is_genome = is_genome

        self.compress = compress
        self.tmpdir = tmpdir
        self.verbose = verbose
        self.debug = debug
        self.table = table
        self.disable_column_cull = disable_column_cull
        self.log_dir = log_dir

    def calculate_threads(self, gene):
        """Determines the optimal thread count for a specific gene based on file size.

        Args:
        ----
            gene (Any): Gene identifier.
        Returns:
        -------
            Any: Computed result for calculate threads.
        """
        file_path = self.aa_path.format(gene)
        if not path.exists(file_path):
            file_path += ".gz"

        try:
            size = path.getsize(file_path)
        except OSError:
            return 1

        if size < 1024 * 10:
            return 1
        elif size < 1024 * 50:
            return max(1, min(self.available_processes, 2))
        elif size < 1024 * 100:
            return max(1, min(self.available_processes, 3))
        else:
            return max(1, min(self.available_processes, 4))

    def output_sequences(
        self,
        align_method_used,
        aa_output_path,
        nt_source_path,
        nt_output_path,
        aligned_sequences,
        reinsertions,
        gene,
        original_headers,
        targets,
    ):
        """Build and write final AA/NT outputs for one gene.

        Args:
        ----
            align_method_used (Any): Value for align method used.
            aa_output_path (Any): Destination path template for amino-acid outputs.
            nt_source_path (Any): Path to nt source.
            nt_output_path (Any): Destination path template for nucleotide outputs.
            aligned_sequences (Any): Value for aligned sequences.
            reinsertions (Any): Value for reinsertions.
            gene (Any): Gene identifier.
            original_headers (Any): Value for original headers.
            targets (Any): Value for targets.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        output = []
        references = []
        for header, seq in aligned_sequences:
            if header.endswith("."):
                references.append((header, seq))
                continue

            if header in targets:
                header = targets[header]
                references.append((header, seq))
                continue
            
            if header in original_headers:
                header = original_headers[header]
            else:
                continue

            if header in reinsertions:
                for insertion_header in reinsertions[header]:
                    output.append((insertion_header, seq))
            output.append((header, seq))

        if self.is_genome:
            reordered = []
            group = defaultdict(list)
            for header, seq in output:
                header_fields = _candidate_header_fields(header)
                try:
                    group[
                        int(header_fields[3].split("&&")[0].split("_")[1])
                    ].append((header, seq))
                except (IndexError, ValueError):
                    reordered.append((header, seq))

            for key in sorted(group.keys()):
                seqs = group[key]
                if len(seqs) == 1:
                    reordered.append(seqs[0])
                else:
                    strand = _candidate_strand(seqs[0][0])
                    if strand == "-":
                        seqs.reverse()
                    reordered.extend(seqs)
            output = reordered
        else:
            output.sort(key=lambda x: find_index_pair(x[1], "-")[0])

        result_path = aa_output_path.format(gene)
        nt_cull_map = {}
        gff_cull_map = {}
        column_cull_ran = (
            align_method_used in ("hmmalign", "frags") and not self.disable_column_cull
        )
        if column_cull_ran:
            final_records, nt_cull_map, gff_cull_map = column_cull.cull_columns(
                references + output,
                debug=self.debug,
                log_dir=self.log_dir,
            )
        else:
            final_records = references + output

        gff_culls = {}
        temp_nt = None
        if has_non_refrence_entry(final_records):
            write_fasta(aa_output_path.format(gene), final_records, self.compress)

            nt_path = nt_source_path.format(gene)
            if not path.exists(nt_path) and path.exists(nt_path + ".gz"):
                nt_path += ".gz"
            nt_out = nt_output_path.format(gene)
            nt_path_for_codon = nt_path
            if column_cull_ran:
                kept_headers = {header for header, _ in final_records}

                adjusted_nt = []
                for header, seq in parse_fasta(nt_path):
                    if header not in kept_headers:
                        continue
                    drops = nt_cull_map.get(header)
                    if drops:
                        codons = [seq[i : i + 3] for i in range(0, len(seq), 3)]
                        for idx in sorted(set(drops), reverse=True):
                            if 0 <= idx < len(codons):
                                codons.pop(idx)
                        seq = "".join(codons)
                    adjusted_nt.append((header, seq))

                with NamedTemporaryFile(dir=self.tmpdir, delete=False) as temp_nt:
                    nt_path_for_codon = temp_nt.name
                write_fasta(nt_path_for_codon, adjusted_nt, False)

            codon_map_nt.align_nt(
                result_path,
                nt_path_for_codon,
                nt_out,
                self.table,
                self.verbose,
                self.compress,
            )

            if not self.is_genome or self.disable_column_cull:
                return True, {}

            for header, _ in final_records:
                if header.endswith("."):
                    continue
                culls = gff_cull_map.get(header)
                if not culls:
                    continue
                parts = _candidate_header_fields(header)
                if len(parts) < 5:
                    continue
                gene_name = parts[0]
                node_name = parts[3].replace("NODE_", "")
                frame = parts[4]
                if not frame.lstrip("-").isdigit():
                    continue
                gff_culls[(gene_name, node_name, frame)] = culls

        if temp_nt:
            del temp_nt

        return True, gff_culls

    def align(self, gene, assigned_threads=None):
        # Default to max if not specified, though the scheduler should always specify
        """Align sequences.

        Args:
        ----
            gene (Any): Gene identifier.
            assigned_threads (Any): Value for assigned threads.
        Returns:
        -------
            Any: Computed result for align.
        """
        if assigned_threads is None:
            assigned_threads = self.available_processes

        candidates = []
        this_aa_path = self.aa_path.format(gene)
        if not path.exists(this_aa_path):
            this_aa_path += ".gz"

        original_headers = {}
        target_dict = {}
        reinsertions = defaultdict(list)

        primary = {}
        sequence_index = 0
        for header, seq in parse_fasta(this_aa_path):
            if header.endswith("."):
                target_dict[_candidate_header_fields(header)[2]] = header
                continue

            seqhash = xxh3_64(seq)
            if seqhash not in primary:
                primary[seqhash] = header
            else:
                reinsertions[primary[seqhash]].append(header)
                continue

            sequence_index += 1
            original_headers[str(sequence_index)] = header
            candidates.append((str(sequence_index), seq))

        references = []
        reference_gene_path = self.reference_input.format(gene)
        if not path.exists(reference_gene_path):
            reference_gene_path += ".gz"

        for header, seq in parse_fasta(reference_gene_path, True):
            header = header.split(" ", 1)[0]
            if (
                self.reference_align_method not in {"base", "existing"}
                or self.candidate_align_method == "famsa"
            ):
                seq = seq.replace("-", "")

            if self.reference_align_method == "existing":
                references.append((header, seq))
                continue

            if header not in target_dict:
                if self.gene_finding_mode != "multi":
                    # For non-multi GFM, only retain references already present in input.
                    continue
                # TODO do this better>6TM|EproGR7|6TM_EproGR7|.
                base_name = header.replace(gene + "_", "")
                new_header = f"{gene}|{base_name}|{header}|."
                target_dict[header] = new_header

            references.append((target_dict[header], seq))

        if self.candidate_align_method == "famsa":
            sequences = candidates + references
            # Famsa instantiated here with assigned threads (currently forced to 1)
            famsa_runner = famsa.FamsaAligner(1)
            aligned_sequences = famsa_runner.align(sequences)
            return self.output_sequences(
                self.candidate_align_method,
                self.aa_result_path,
                self.nt_path,
                self.nt_result_path,
                aligned_sequences,
                reinsertions,
                gene,
                original_headers,
                target_dict,
            )

        if self.reference_align_method == "base":
            reference_alignment = delete_empty_columns(references)

        elif self.reference_align_method == "existing":
            reference_alignment = references

        elif self.reference_align_method == "clustalo":
            # IMPORTANT: clustalo reference alignment should always be 1 thread
            reference_alignment = clustalo.align(
                references,
                1,
                self.tmpdir,
            )

        elif self.reference_align_method == "mafft":
            # MAFFT benefits from threads
            reference_alignment = mafft.align(
                references,
                assigned_threads,
                self.tmpdir,
            )

        if self.candidate_align_method == "frags":
            # MAFFT addfrags benefits from threads
            aligned_sequences = addfrags.align(
                reference_alignment,
                candidates,
                assigned_threads,
                self.tmpdir,
            )

        elif self.candidate_align_method == "profile":
            # IMPORTANT: do not thread clustalo for profile workflow
            aligned_sequences = cluster_profile_align.align(
                candidates,
                reference_alignment,
                1,
                self.tmpdir,
                target_dict,
            )
        elif self.candidate_align_method == "hmmalign":
            aligned_sequences = hmm_align.align(
                candidates,
                reference_alignment,
                self.tmpdir,
                target_dict,
            )

        return self.output_sequences(
            self.candidate_align_method,
            self.aa_result_path,
            self.nt_path,
            self.nt_result_path,
            aligned_sequences,
            reinsertions,
            gene,
            original_headers,
            target_dict,
        )


def run_alignment_wrapper(aligner_instance, gene, threads, queue):
    """Wrapper function to run align in a separate process and put result in queue.

    Args:
    ----
        aligner_instance (Any): Value for aligner instance.
        gene (Any): Gene identifier.
        threads (Any): Number of worker threads/processes to use.
        queue (Any): Multiprocessing queue used to send results.
    Returns:
    -------
        None: None.
    """
    try:
        result = aligner_instance.align(gene, assigned_threads=threads)
        queue.put(result)
    except Exception as e:
        # Depending on how you handle errors, you might want to log this or put False
        print(f"Error aligning {gene}: {e}")
        queue.put(False)


def main(args, is_genome, is_second_run):
    """Run the   init   entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        is_genome (Any): Boolean flag controlling whether to genome.
        is_second_run (Any): Boolean flag controlling whether to second run.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    tk = TimeKeeper(KeeperMode.DIRECT)
    input_folder = args.INPUT
    reference_align_method = args.ref_align_method
    candidate_align_method = args.candidate_align_method

    if args.gene_finding_mode in {"prokka", "multi", "exonfinder"}:
        candidate_align_method = "hmmalign"

    if is_second_run:
        reference_align_method = "mafft"
        candidate_align_method = "hmmalign"

    orthoset_input = args.orthoset_input
    chosen_orthoset = args.orthoset
    orthoset_path = get_orthoset(orthoset_input, chosen_orthoset, input_folder)
    base = path.basename(input_folder)

    printv(f"Processing: {base}", args.verbose, 0)

    orthoset_ref_sources = [
        ("final", "{}.aln.fa"),
        ("cleaned", "{}.aln.fa"),
        ("trimmed", "{}.aln.fa"),
        ("aln", "{}.aln.fa"),
        ("raw", "{}.fa"),
    ]

    reference_input = None
    top_path = path.join(input_folder, "top")
    if path.exists(top_path):
        reference_input = path.join(top_path, "{}.aln.fa")
    else:
        for source, template in orthoset_ref_sources:
            ref_path = path.join(orthoset_path, source)
            if path.exists(ref_path):
                reference_input = path.join(ref_path, template)
                break

    if reference_input is None:
        msg = "No reference alignment source found."
        raise FileNotFoundError(msg)

    aa_path = path.join(input_folder, "aa", "{}.aa.fa")
    nt_path = path.join(input_folder, "nt", "{}.nt.fa")

    align_path = path.join(input_folder, "align")
    if args.overwrite:
        rmtree(align_path, ignore_errors=True)

    aa_result_path = path.join(input_folder, "align", "aa", "{}.aa.fa")
    nt_result_path = path.join(input_folder, "align", "nt", "{}.nt.fa")

    makedirs(path.join(input_folder, "align", "aa"), exist_ok=True)
    makedirs(path.join(input_folder, "align", "nt"), exist_ok=True)

    available_processes = args.processes

    # We no longer strictly divide processes by threads.
    # We allow the scheduler to fit blocks of threads into the available_processes space.
    aligner = Aligner(
        is_genome=is_genome,
        gene_finding_mode=args.gene_finding_mode,
        reference_align_method=reference_align_method,
        candidate_align_method=candidate_align_method,
        aa_path=aa_path,
        nt_path=nt_path,
        aa_result_path=aa_result_path,
        nt_result_path=nt_result_path,
        reference_input=reference_input,
        available_processes=available_processes,
        tmpdir=get_temp_dir(),
        compress=args.compress,
        verbose=args.verbose,
        debug=args.debug,
        table=args.table,
        disable_column_cull=args.disable_column_cull,
        log_dir=input_folder,
    )

    genes = [
        gene.split(".")[0]
        for gene in listdir(path.join(input_folder, "aa"))
        if gene.rsplit(".", 1)[1] in {"fa", "gz", "fq", "fastq", "fasta"}
    ]
    ran_genes = []

    if args.processes > 1:
        printv(
            f"Aligning using dynamic threads on {available_processes} total cores.",
            args.verbose,
            2,
        )
        jobs_to_run = []
        for gene in genes:
            if not args.overwrite and (
                path.exists(aa_result_path.format(gene))
                or path.exists(aa_result_path.format(gene) + ".gz")
            ):
                continue
            jobs_to_run.append(gene)
        ran_genes = list(jobs_to_run)

        prioritized_jobs = []

        mafft_involved = (reference_align_method == "mafft") or (
            candidate_align_method == "frags"
        )

        for gene in jobs_to_run:
            if mafft_involved:
                cost = aligner.calculate_threads(gene)
            else:
                cost = 1
            prioritized_jobs.append((gene, cost))

        prioritized_jobs.sort(key=lambda x: x[1], reverse=True)

        if not mafft_involved:
            # Fast path: many small genes, fixed 1-thread cost.
            chunk = max(
                1, min(100, len(jobs_to_run) // max(1, available_processes * 4))
            )
            with Pool(
                processes=available_processes,
                initializer=_init_pool_worker,
                initargs=(aligner,),
            ) as pool:
                cluster_logs = list(
                    pool.imap_unordered(_pool_align_gene, jobs_to_run, chunksize=chunk)
                )
        else:
            active_processes = []
            current_core_usage = 0
            cluster_logs = []
            results_queue = Queue()

            while prioritized_jobs or active_processes:

                for p, p_threads in active_processes[:]:
                    if not p.is_alive():
                        p.join()
                        active_processes.remove((p, p_threads))
                        current_core_usage -= p_threads
                        cluster_logs.append(results_queue.get())

                if prioritized_jobs:
                    next_gene, next_req_threads = prioritized_jobs[0]

                    can_run = False
                    if current_core_usage == 0:
                        can_run = True
                    elif (current_core_usage + next_req_threads) <= available_processes:
                        can_run = True

                    if can_run:
                        prioritized_jobs.pop(0)  # Remove from queue
                        printv(
                            f"Adding {next_gene} with {next_req_threads} threads to queue.",
                            args.verbose,
                            2,
                        )
                        # Launch Process
                        p = Process(
                            target=run_alignment_wrapper,
                            args=(aligner, next_gene, next_req_threads, results_queue),
                        )
                        p.start()

                        active_processes.append((p, next_req_threads))
                        current_core_usage += next_req_threads
                        continue

                if active_processes:
                    # Avoid indefinite hang if a worker wedges.
                    mp_connection.wait(
                        [p.sentinel for p, _ in active_processes], timeout=1.0
                    )
            expected_results = len(ran_genes)
            if len(cluster_logs) < expected_results:
                missing = expected_results - len(cluster_logs)
                printv(
                    f"Warning: {missing} alignments missing results; marking as failed.",
                    args.verbose,
                    1,
                )
                cluster_logs.extend([False] * missing)
    else:
        if candidate_align_method == "famsa":
            aligner.aligner = famsa.FamsaAligner(1)
        cluster_logs = []
        for gene in genes:
            if not args.overwrite and (
                path.exists(aa_result_path.format(gene))
                or path.exists(aa_result_path.format(gene) + ".gz")
            ):
                continue
            ran_genes.append(gene)
            cluster_logs.append(aligner.align(gene))

    gff_culls = {}
    success = True
    for result in cluster_logs:
        if isinstance(result, tuple):
            ok, culls = result
            success = success and ok
            if culls:
                gff_culls.update(culls)
        else:
            success = success and bool(result)

    can_write_gff = args.overwrite or len(ran_genes) == len(genes)
    if gff_culls and can_write_gff:
        source_gff = path.join(input_folder, "coords", f"{args.orthoset}_coords.gff")
        output_gff = path.join(
            input_folder, "coords", f"{args.orthoset}_column_cull_coords.gff"
        )
        if path.exists(source_gff):
            column_cull.apply_gff_culls(source_gff, output_gff, gff_culls)

    printv(
        f"Done! Took {tk.differential():.2f}s.",
        args.verbose,
    )
    return success
