from collections import defaultdict
from multiprocessing import Manager
from multiprocessing.pool import Pool
from os import listdir, makedirs, path
from shutil import rmtree
from ..utils.common import delete_empty_columns
from xxhash import xxh3_64
from ..utils.core import get_temp_dir, iter_queue, printv
from ..utils.parsers import parse_fasta, write_fasta
from . import addfrags, clustalo, cluster_profile_align, codon_map_nt, famsa, mafft
from sapphyre_tools import find_index_pair

class Aligner:
    def __init__(
        self,
        is_genome,
        reference_align_method,
        candidate_align_method,
        aa_path,
        nt_path,
        aa_result_path,
        nt_result_path,
        reference_input,
        aligner_threads,
        tmpdir,
        compress,
        verbose,
        table,
        ):
        self.aa_path = aa_path
        self.nt_path = nt_path
        
        self.aa_result_path = aa_result_path
        self.nt_result_path = nt_result_path
        
        self.reference_align_method = reference_align_method
        self.candidate_align_method = candidate_align_method
        
        self.aligner = None
        self.aligner_threads = aligner_threads
        
        self.reference_input = reference_input
        
        self.jobs_queue = None
        self.results_queue = None
        
        self.is_genome = is_genome
        
        self.compress = compress
        self.tmpdir = tmpdir
        self.verbose = verbose
        self.table = table
        
    def align_jobs(self, id):
        if self.candidate_align_method == "Famsa":
            self.aligner = famsa.FamsaAligner(self.aligner_threads)
        while True:
            queue_entry = self.jobs_queue.get()
            if queue_entry is None:
                break
            gene = queue_entry
 
            self.results_queue.put(self.align(gene))
        return id
    
    def output_sequences(self, aa_output_path, nt_source_path, nt_output_path, aligned_sequences, reinsertions, gene, original_headers, targets):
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
                # Not a reference or original header
                continue

            if header in reinsertions:
                for insertion_header in reinsertions[header]:
                    output.append((insertion_header, seq))
            output.append((header, seq))
           
        if self.is_genome: 
            reordered = []
            group = defaultdict(list)
            for header, seq in output:
                group[int(header.split("|")[3].split("&&")[0].split("_")[1])].append((header, seq))
                
            for key in sorted(group.keys()):
                seqs = group[key]
                
                if len(seqs) == 1:
                    reordered.append(seqs[0])
                else:
                    strand = int(seqs[0][0].split("|")[4])
                    if strand < 0:
                        seqs.reverse()
                    
                    reordered.extend(seqs)
            
            output = reordered
        else:
            output.sort(key=lambda x: find_index_pair(x[1], "-")[0])
                
        result_path = aa_output_path.format(gene)
        write_fasta(aa_output_path.format(gene), references + output, self.compress)
        
        nt_path = nt_source_path.format(gene)
        nt_out = nt_output_path.format(gene)
        codon_map_nt.align_nt(result_path, nt_path, nt_out, self.table, self.verbose, self.compress)
        
        return True
    
    def align(self, gene):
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
                target_dict[header.split("|")[2]] = header
                continue
            
            seqhash = xxh3_64(seq)
            if seqhash not in primary:
                primary[seqhash] = header
            else:
                reinsertions[primary[seqhash]].append(header)
                continue
            
            # Generate an id
            sequence_index += 1
            original_headers[str(sequence_index)] = header
            candidates.append((str(sequence_index), seq))
            
        
        references = []
        reference_gene_path = self.reference_input.format(gene)
        if not path.exists(reference_gene_path):
            reference_gene_path += ".gz"

        for header, seq in parse_fasta(reference_gene_path, True):
            header = header.split(" ", 1)[0]
            if self.reference_align_method not in {"base", "existing"} or self.candidate_align_method == "famsa":
                seq = seq.replace("-", "")
                
            if self.reference_align_method == "existing":
                references.append((header, seq))
                continue
            
            if header in target_dict:
                references.append((target_dict[header], seq))
                
        if self.candidate_align_method == "Famsa":
            sequences = candidates + references
            aligned_sequences = self.aligner.align(sequences)
            
            return self.output_sequences(self.aa_result_path, self.nt_path, self.nt_result_path, aligned_sequences, reinsertions, gene, original_headers, target_dict)
            
        if self.reference_align_method == "base":
            reference_alignment = delete_empty_columns(references)
        elif self.reference_align_method == "existing":
            reference_alignment = references
        elif self.reference_align_method == "clustalo":
            reference_alignment = clustalo.align(
                references,
                self.aligner_threads,
                self.tmpdir,
            )
        elif self.reference_align_method == "mafft":
            reference_alignment = mafft.align(
                references,
                self.aligner_threads,
                self.tmpdir,
            )
        
        if self.candidate_align_method == "frags":
            aligned_sequences = addfrags.align(
                reference_alignment,
                candidates,
                self.aligner_threads,
                self.tmpdir,
            )
            
        elif self.candidate_align_method == "profile":
            aligned_sequences = cluster_profile_align.align(
                candidates,
                reference_alignment,
                self.aligner_threads,
                self.tmpdir,
                target_dict,
            )
            
        return self.output_sequences(
            self.aa_result_path,
            self.nt_path,
            self.nt_result_path,
            aligned_sequences,
            reinsertions,
            gene,
            original_headers,
            target_dict,
        )


def main(args, is_genome, is_second_run):
    input_folder = args.INPUT
    reference_align_method = args.ref_align_method
    candidate_align_method = args.candidate_align_method
    
    if args.gene_finding_mode in {"prokka", "multi", "exonfinder"}:
        candidate_align_method = "frags"
    
    if is_second_run:
        reference_align_method = "mafft"
    
    orthoset_input = args.orthoset_input
    chosen_orthoset = args.orthoset
    base = path.basename(input_folder)
    
    printv(f"Processing: {base}", args.verbose, 0)

    
    orthoset_ref_sources = [("final", "{}.aln.fa"), ("cleaned", "{}.aln.fa"), ("trimmed", "{}.aln.fa"), ("aln", "{}.aln.fa"), ("raw", "{}.fa")]
    
    reference_input = None
    top_path = path.join(input_folder, "top")
    if path.exists(top_path):
        reference_input = path.join(top_path, "{}.aln.fa")
    else:
        for source, template in orthoset_ref_sources:
            ref_path = path.join(orthoset_input, chosen_orthoset, source)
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
    aligner_threads = args.aligner_threads
    if aligner_threads > 1:
        triggering_processes = available_processes // aligner_threads
        if triggering_processes < 1:
            printv("WARNING: Aligner threads are set higher than available processes. Setting aligner threads to 1.", args.verbose, 0)
        processes = max(1, available_processes // aligner_threads)
        printv(f"Aligning using {aligner_threads} threads in {processes} processes (Total: {processes*aligner_threads})", args.verbose, 0)
    else:
        processes = available_processes
    
    aligner = Aligner(
        is_genome=is_genome,
        reference_align_method=reference_align_method,
        candidate_align_method=candidate_align_method,
        aa_path=aa_path,
        nt_path=nt_path,
        aa_result_path=aa_result_path,
        nt_result_path=nt_result_path,
        reference_input=reference_input,
        aligner_threads=aligner_threads,
        tmpdir=get_temp_dir(),
        compress=args.compress,
        verbose=args.verbose,
        table=args.table,
    )
    
    genes = [
        gene.split(".")[0]
        for gene in listdir(path.join(input_folder, "aa"))
        if gene.rsplit(".", 1)[1] in {"fa", "gz", "fq", "fastq", "fasta"}
    ]
    
    if processes > 1:
        manager = Manager()
        jobs_queue = manager.Queue()
        results_queue = manager.Queue()
        
        for gene in genes:
            if not args.overwrite and (path.exists(aa_result_path.format(gene)) or path.exists(aa_result_path.format(gene) + ".gz")):
                continue
            jobs_queue.put(gene)
            
        for _ in range(processes + 1):
            jobs_queue.put(None)
            
        aligner.jobs_queue = jobs_queue
        aligner.results_queue = results_queue
        
        process_indices = list(range(processes))
        with Pool(processes) as pool:
            pool.map(aligner.align_jobs, process_indices)
            
        cluster_logs = list(iter_queue(results_queue))
    else:
        if candidate_align_method == "Famsa":
            aligner.aligner = famsa.FamsaAligner(aligner_threads)
        cluster_logs = []
        for gene in genes:
            if not args.overwrite and (path.exists(aa_result_path.format(gene)) or path.exists(aa_result_path.format(gene) + ".gz")):
                continue
            cluster_logs.append(aligner.align(gene))
            
    return all(cluster_logs)