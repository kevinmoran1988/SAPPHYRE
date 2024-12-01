import gzip
import math
from time import time
import warnings
import subprocess
from collections import Counter, defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import path, remove, system
from multiprocessing import Manager, Pool, Queue
from .directional_cluster import determine_direction
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp, get_overlap
from Bio import BiopythonWarning
from Bio.Seq import Seq
from .utils import parseFasta, printv, gettempdir, writeFasta
from .diamond import ReporterHit as Hit
from .timekeeper import TimeKeeper, KeeperMode


class HmmHit(Struct):
    node: int
    score: float
    frame: int
    evalue: float|None
    qstart: int
    qend: int
    hmm_start: int|None
    hmm_end: int|None
    gene: str
    query: str
    uid: int|str|None
    seq: str = None
    cluster: int|None = None
    

def get_score_difference(score_a: float, score_b: float) -> float:
    """Get the decimal difference between two scores.

    Args:
    ----
        score_a (float): The first score.
        score_b (float): The second score.

    Returns:
    -------
        float: The decimal difference between the two scores.
    """
    # If either score is zero return zero.
    if score_a == 0.0 or score_b == 0.0:
        return 0.0

    # Return the decimal difference between the largest score and the smallest score.
    return max(score_a, score_b) / min(score_a, score_b)


def get_diamondhits(
    rocks_hits_db: RocksDB,
) -> dict[str, list[Hit]]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
    Returns:
        dict[str, list[Hit]]: Dictionary of gene to corresponding hits
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        printv("ERROR: No genes found in hits database", 0)
        printv("Please make sure Diamond completed successfully", 0)
        return None
    genes_to_process = present_genes.split(",")

    gene_based_results = []
    for gene in genes_to_process:
        gene_result = rocks_hits_db.get_bytes(f"gethits:{gene}")
        if not gene_result:
            printv(
                f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue",
                0,
            )
            continue
        gene_based_results.append((gene, gene_result))

    return genes_to_process, gene_based_results


def shift(frame, by):
    coeff = 1
    if frame <= 0:
        coeff = -1

    frame = abs(frame) + by

    if frame > 3:
        frame = frame - 3
    if frame < 1:
        frame = frame + 3

    return frame * coeff


def get_overlap_amount(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Get the overlap between two ranges.

    Args:
    ----
        a_start (int): The starting position of range A.
        a_end (int): The ending position of range A.
        b_start (int): The starting position of range B.
        b_end (int): The ending position of range B.

    Returns:
    -------
        int: The amount of overlap between the two ranges.
    """
    overlap_coords = get_overlap(
        a_start,
        a_end,
        b_start,
        b_end,
        1,
    )
    if overlap_coords is None:
        return 0

    return overlap_coords[1] - overlap_coords[0]


def internal_filter_gene(this_gene_hits, debug, min_overlap_internal=0.9, score_diff_internal=1.5):
    this_gene_hits.sort(key=lambda hit: hit[0].score, reverse=True)
    filtered_sequences_log = []

    internal_log_template = "{},{},{},{},{},{},Internal Overlapped with Highest Score,{},{},{},{},{},{}"

    for i, (hit_a, start_a, end_a) in enumerate(this_gene_hits):
        if not hit_a:
            continue
        for j in range(len(this_gene_hits) - 1, i, -1):
            hit_b, start_b, end_b = this_gene_hits[j]
            if hit_b:
                if hit_a.node != hit_b.node:
                    if ((hit_a.score / hit_b.score) if hit_b.score != 0 else 0) < score_diff_internal:
                        break

                    amount_of_overlap = get_overlap_amount(start_a, end_a, start_b, end_b)
                    distance = (end_b - start_b) + 1  # Inclusive
                    percentage_of_overlap = amount_of_overlap / distance

                    if percentage_of_overlap >= min_overlap_internal:
                        this_gene_hits[j] = None, None, None
                        if debug:
                            filtered_sequences_log.append(
                                internal_log_template.format(
                                    hit_b.gene,
                                    hit_b.node,
                                    hit_b.frame,
                                    hit_b.score,
                                    start_b,
                                    end_b,
                                    hit_a.gene,
                                    hit_a.node,
                                    hit_a.frame,
                                    hit_a.score,
                                    start_a,
                                    end_a,
                                )
                            )


    return [i[0] for i in this_gene_hits if i[0] is not None], filtered_sequences_log


def merge_clusters(clusters):
    # Sort the clusters by their starting point
    sorted_clusters = sorted(clusters, key=lambda x: x[0])
    merged_clusters = []
    
    current_start, current_end = sorted_clusters[0]
    
    for start, end in sorted_clusters[1:]:
        if get_overlap(current_start, current_end, start, end, 1) is not None:
            current_start = min(current_start, start)  # Handle left overlap
            current_end = max(current_end, end)        # Handle right overlap and containment
        else:
            merged_clusters.append((current_start, current_end))
            current_start, current_end = start, end
    
    merged_clusters.append((current_start, current_end))  # Add the last cluster
    
    return merged_clusters

def load_Sequences(source_seqs):
    if type(source_seqs) is dict:
        this_seqs = source_seqs
    else:
        this_seqs = {int(header): seq for header, seq in parseFasta(source_seqs)}

    return this_seqs

def shift_targets(is_full, query_template, nodes_in_gene, diamond_hits, cluster_full, fallback, hits_have_frames_already, unaligned_sequences, nt_sequences, parents, children, required_frames, this_seqs, bio_revcomp):
    if is_full:
        for node in nodes_in_gene:
            parent_seq = this_seqs.get(node)
            if isinstance(parent_seq, bytes):
                parent_seq = parent_seq.decode()

            if parent_seq is None:
                # Full cluster search introduced header not found in db.
                # Quicker to filter after the fact 
                continue

            strands_present = cluster_full.get(node, {"+", "-"})

            unaligned_sequences.append((node, parent_seq))
            if "+" in strands_present:
                # Forward frame 1
                query = query_template.format(node, 1)
                nt_sequences[query] = parent_seq
                required_frames[node].add(1)
                if query not in parents and node not in cluster_full:
                    children[query] = fallback[node]

                # Forward 2 & 3
                for shift_by in [1, 2]:
                    shifted = shift(1, shift_by)
                    new_query = query_template.format(node, shifted)
                    nt_sequences[new_query] = parent_seq[shift_by:]
                    if new_query in parents:
                        continue
                    if node in cluster_full:
                        continue
                    children[new_query] = fallback[node]

            if "-" in strands_present:
                # Reversed frame 1
                bio_revcomp_seq = bio_revcomp(parent_seq)
                query = query_template.format(node, -1)
                nt_sequences[query] = bio_revcomp_seq
                required_frames[node].add(-1)
                if query not in parents and node not in cluster_full:
                    children[query] = fallback[node]

                # Reversed 2 & 3
                for shift_by in [1, 2]:
                    shifted = shift(-1, shift_by)
                    new_query = query_template.format(node, shifted)
                    nt_sequences[new_query] = bio_revcomp_seq[shift_by:]
                    if new_query in parents:
                        continue
                    if node in cluster_full:
                        continue
                    children[new_query] = fallback[node]
    else:
        for hit in diamond_hits:
            raw_sequence = hit.seq
            frame = hit.frame
            query = query_template.format(hit.node, frame)
            unaligned_sequences.append((query, raw_sequence))
            parents[query] = hit

            for shift_by in [1, 2]:
                shifted = shift(frame, shift_by)
                if not shifted in hits_have_frames_already[hit.node]:
                    new_query = query_template.format(hit.node, shifted)
                    unaligned_sequences.append((new_query, raw_sequence[shift_by:]))
                    hits_have_frames_already[hit.node].add(shifted)
                    children[new_query] = hit


def add_full_cluster_search(clusters, edge_margin, source_clusters, cluster_full, nodes_in_gene, cluster_dict):
    for cluster in clusters:
        for i in range(cluster[0][0] - edge_margin, cluster[0][1] + edge_margin + 1):
            header = i
            
            if header in nodes_in_gene:
                continue
            
            this_crange, strands_present = cluster_dict.get(header, (None, None))
            
            if this_crange:
                source_clusters[header] = this_crange
                cluster_full[header] = strands_present
                nodes_in_gene.add(header)


def get_results(hmm_output):
    data = defaultdict(list)
    best_score = {}
    high_score = 0
    
    is_gz = False
    if not path.exists(hmm_output):
        if path.exists(hmm_output + ".gz"):
            hmm_output = hmm_output + ".gz"
            is_gz = True
            
            with gzip.open(hmm_output, 'rt') as f:
                file_content = f.readlines()
        else:
            return None
    else:
        with open(hmm_output) as f:
            file_content = f.readlines()
        
    if not file_content:
        return None
    
    #Replace with gunzip
    if not is_gz:
        remove(hmm_output)
        with gzip.open(hmm_output+".gz", 'wt') as f:
            f.writelines(file_content)
        
    for line in file_content:
        if line.startswith("#"):
            continue

        line = line.split()

        query = line[0]
        
        hmm_start = int(line[15]) - 1
        hmm_end = int(line[16])
        
        start = int(line[17]) - 1
        end = int(line[18])
        score = float(line[13])
        hmm_score = float(line[7])
        
        best_score[query] = max(score, best_score.get(query, 0))

        if score > high_score:
            high_score = score

        data[query].append((start, end, score, hmm_start, hmm_end))
        
    return data.items(), best_score


def add_new_result(new_uid_template, gfm, gene, query, results, is_full, cluster_to_genes_recovered, cluster_full, cluster_queries, source_clusters, nt_sequences, parents, children, parents_done, passed_ids, output, hmm_log, hmm_log_template, debug):
    node, frame = query.split("|")
    id = int(node)
    if id in cluster_full:
        if not query in parents_done:
            frame = int(frame)
            for result in results:
                start, end, score, hmm_start, hmm_end = result
                start = start * 3
                end = end * 3

                sequence = nt_sequences[query][start: end]

                new_qstart = start
                if frame < 0:
                    new_qstart -= (3 - abs(frame))
                else:
                    new_qstart += frame

                passed_ids.add(id)
                parents_done.add(query)

                cluster_range = source_clusters[id]
                cluster_to_genes_recovered[cluster_range].add(gene)
                where_from = "Cluster Full"
                cquery = cluster_queries[cluster_range]

                new_hit = HmmHit(node=id, score=score, frame=int(frame), evalue=0, qstart=new_qstart, qend=new_qstart + len(sequence), hmm_start=hmm_start, hmm_end=hmm_end, gene=gene, query=cquery, uid=None, seq=sequence)
                if debug:
                    hmm_log.append(hmm_log_template.format(new_hit.gene, new_hit.node, new_hit.frame, where_from))
                output.append(new_hit)
        return
    
    if query in parents or query in children:
        if query in parents:
            hit = parents[query]
            if f"{hit.node}|{hit.frame}" in parents_done:
                return
            
            frame = hit.frame
        else:
            hit = children[query]
            frame = int(query.split("|")[1])
        for result in results:
            start, end, score, hmm_start, hmm_end = result
            start = start * 3
            end = end * 3

            if gfm:
                sequence = nt_sequences[query]
                if len(sequence) % 3 != 0:
                    sequence += ("N" * (3 - len(sequence) % 3))
                start = 0
            else:
                sequence = nt_sequences[query][start: end]

            if is_full:
                new_qstart = start
                if frame < 0:
                    new_qstart -= (3 - abs(frame))

                else:
                    new_qstart += frame

            else:
                new_qstart = hit.qstart + start

            new_uid = new_uid_template.format(hit.uid,start,end)

            passed_ids.add(hit.node)
            parents_done.add(f"{hit.node}|{frame}")
            new_hit = HmmHit(node=hit.node, score=score, frame=frame, evalue=hit.evalue, qstart=new_qstart, qend=new_qstart + len(sequence), hmm_start=hmm_start, hmm_end=hmm_end, gene=hit.gene, query=hit.query, uid=new_uid, seq=sequence)
            output.append(new_hit)


class hmm_search:
    def __init__(self, source_seqs, is_full, is_genome, gfm, hmm_output_folder, aln_ref_location, overwrite, debug, verbose, evalue_threshold, cluster_max_distance, edge_margin):
        self.source_seqs = load_Sequences(source_seqs) if source_seqs is not None else None
        self.is_full = is_full
        self.is_genome = is_genome
        self.gfm = gfm
        self.hmm_output_folder = hmm_output_folder
        self.aln_ref_location = aln_ref_location
        self.overwrite = overwrite
        self.debug = debug
        self.verbose = verbose
        self.evalue_threshold = evalue_threshold
        self.cluster_max_distance = cluster_max_distance
        self.edge_margin = edge_margin
        self.job_queue = None
        self.results_queue = None
        
    def search_jobs(self, index):
        start = time()
        while True:
            if self.job_queue.empty():
                break
            gene, raw_hits = self.job_queue.get()
 
            self.results_queue.put(self.search(gene, raw_hits))
        end = time()
        return index, (end - start)
        
    def search(self, gene, raw_hits):
        warnings.filterwarnings("ignore", category=BiopythonWarning)
        new_uid_template = "{}_{}{}"

        diamond_hits = json.decode(raw_hits, type=list[Hit])
        printv(f"Processing: {gene}", self.verbose, 2)
        aligned_sequences = []
        this_hmm_output = path.join(self.hmm_output_folder, f"{gene}.hmmout")

        
        hits_have_frames_already = defaultdict(set)
        diamond_ids = []
        for hit in diamond_hits:
            diamond_ids.append((hit.node, hit.frame))
            hits_have_frames_already[hit.node].add(hit.frame)

        if self.is_genome:
            diamond_ids.sort()
            clusters = []
            current_cluster = []

            strands_present = set()

            for child_index, frame in diamond_ids:
                if not current_cluster:
                    current_cluster.append(child_index)
                    current_index = child_index
                    strand = "+" if frame > 0 else "-"
                    strands_present.add(strand)
                else:
                    if child_index - current_index <= self.cluster_max_distance:
                        current_cluster.append(child_index)
                        current_index = child_index
                        strand = "+" if frame > 0 else "-"
                        strands_present.add(strand)
                    else:
                        if len(current_cluster) > 2:
                            clusters.append(((current_cluster[0], current_cluster[-1]), strands_present))
                        current_cluster = [child_index]
                        strand = "+" if frame > 0 else "-"
                        strands_present = {strand}
                        current_index = child_index
            
            if current_cluster:
                if len(current_cluster) > 2:
                    clusters.append(((current_cluster[0], current_cluster[-1]), strands_present))
                    
            cluster_dict = {}
            for cluster, strands_present in clusters:
                for i in range(cluster[0]-self.cluster_max_distance, cluster[1] + self.cluster_max_distance + 1):
                    cluster_dict[i] = (cluster, strands_present)
        
        nt_sequences = {}
        parents = {}

        cluster_full = {}
        cluster_queries = defaultdict(list)
        source_clusters = {}
        
        children = {}
        unaligned_sequences = []
        required_frames = defaultdict(set)
        query_template = "{}|{}"
        fallback = {}
        nodes_in_gene = set()
        if self.is_full:
            for hit in diamond_hits:
                nodes_in_gene.add(hit.node)
                query = query_template.format(hit.node, hit.frame)
                parents[query] = hit

                if hit.node not in fallback:
                    fallback[hit.node] = hit
                
                if not self.is_genome:
                    continue

                this_crange, _ = cluster_dict.get(hit.node, (None, None))
                if this_crange:
                    cluster_queries[this_crange].append((hit.query, hit.evalue))
                
            if self.is_genome and clusters:
                add_full_cluster_search(clusters, self.edge_margin, source_clusters, cluster_full, nodes_in_gene, cluster_dict)
                
            cluster_queries = {k : min(v, key=lambda x: x[1])[0] for k, v in cluster_queries.items()}
                      
        shift_targets(self.is_full, query_template, nodes_in_gene, diamond_hits, cluster_full, fallback, hits_have_frames_already, unaligned_sequences, nt_sequences, parents, children, required_frames, self.source_seqs, bio_revcomp)
        del hits_have_frames_already
        aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa")
        output = []
        new_outs = []
        parents_done = set()
        passed_ids = set()
        hmm_log = []
        hmm_log_template = "{},{},{},{}"
        queries = None
        if self.debug <= 2 and not self.overwrite and (path.exists(this_hmm_output+".gz") or path.exists(this_hmm_output)):
            queries, best_score = get_results(this_hmm_output)
        
        if queries is None:
            if self.is_full:
                with NamedTemporaryFile(dir=gettempdir()) as unaligned_tmp, NamedTemporaryFile(dir=gettempdir()) as aln_tmp:
                    writeFasta(unaligned_tmp.name, unaligned_sequences)
                    ft = ["fastatranslate", unaligned_tmp.name]
                    subprocess.run(ft, stdout=aln_tmp)
                    #system(f"fastatranslate {unaligned_tmp.name} > {aln_tmp.name}")

                    for header, seq in parseFasta(aln_tmp.name, True):
                        frame = 1
                        if "rev" in header:
                            frame = -frame
                        node = int(header.split(" ", 1)[0])
                        if frame in required_frames[node]:
                            frame = int(header[header.find("slate(")+6]) * frame
                            query = query_template.format(node, frame)
                            aligned_sequences.append((query, seq))
            else:
                for header, seq in unaligned_sequences:
                    nt_sequences[header] = seq
                    aligned_sequences.append((header, str(Seq(seq).translate())))
                    
                        
            with NamedTemporaryFile(dir=gettempdir()) as hmm_temp_file:
                hmmb = ["hmmbuild", hmm_temp_file.name, aln_file]
                subprocess.run(hmmb, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                #system(f"hmmbuild '{hmm_temp_file.name}' '{aln_file}' > /dev/null")

                if self.debug > 2:
                    this_hmm_in = path.join(self.hmm_output_folder, f"{gene}_input.fa")
                    writeFasta(this_hmm_in, aligned_sequences)
                    system(
                    f"hmmsearch -o {this_hmm_output} --nobias --domT 10.0 {hmm_temp_file.name} {this_hmm_in} > /dev/null",
                    )
                else:
                    with NamedTemporaryFile(dir=gettempdir()) as aligned_files:
                        writeFasta(aligned_files.name, aligned_sequences)
                        aligned_files.flush()
                        hmms = ["hmmsearch", "--nobias", "--domtblout", this_hmm_output, "--domT", "10.0", hmm_temp_file.name, aligned_files.name]
                        subprocess.run(hmms, stdout=subprocess.DEVNULL)
                        #system(
                        #f"hmmsearch --nobias --domtblout {this_hmm_output} --domT 10.0 {hmm_temp_file.name} {aligned_files.name} > /dev/null",
                        #)
        elif not self.is_full:
            for header, seq in unaligned_sequences:
                nt_sequences[header] = seq
        del (unaligned_sequences, aligned_sequences, diamond_ids)
        if self.debug > 2:
            return "", [], [], [], []

        if queries is None:
            queries, best_score = get_results(this_hmm_output)
        
        cluster_to_genes_recovered = defaultdict(set)
        
        for query, results in queries:
            add_new_result(new_uid_template, self.gfm, gene, query, results, self.is_full, cluster_to_genes_recovered, cluster_full, cluster_queries, source_clusters, nt_sequences, parents, children, parents_done, passed_ids, output, hmm_log, hmm_log_template, self.debug)

        diamond_kicks = []
        for hit in diamond_hits:
            if not query_template.format(hit.node, hit.frame) in parents_done:
                if self.is_genome and hit.evalue > 0 and math.floor(math.log10(abs(hit.evalue))) <= -self.evalue_threshold:
                    this_id = hit.node
                    has_neighbour = False
                    neighbour = None
                    for id in passed_ids:
                        if abs(this_id - id) <= self.cluster_max_distance:
                            neighbour = str(id)
                            has_neighbour = True
                            break

                    if has_neighbour:
                        printv(f"Rescued {hit.node}", self.verbose, 2)
                                     
                        if hit.frame < 0:      
                            new_start = hit.qend
                            new_start = len(self.source_seqs[hit.node]) - 2 - new_start # -1 for len inclusive and -1 for 0 based
                            new_end = new_start + len(hit.seq)
                        else:
                            new_start = hit.qstart
                            new_end = new_start + len(hit.seq)
                        
                        new_hit = HmmHit(node=hit.node, score=0, frame=hit.frame, evalue=hit.evalue, qstart=new_start, qend=new_end, hmm_start=None, hmm_end=None,  gene=hit.gene, query=hit.query, uid=hit.uid, seq=hit.seq)
                        output.append(new_hit)
                        parents_done.add(query_template.format(hit.node, hit.frame))
                        if self.debug:
                            hmm_log.append(hmm_log_template.format(hit.gene, hit.node, hit.frame, f"Rescued by {neighbour}. Evalue: {hit.evalue}"))
                        continue

                if self.debug:
                    diamond_kicks.append(hmm_log_template.format(hit.gene, hit.node, hit.frame, f"Kicked. Evalue: {hit.evalue}"))
                
        cluster_to_genes_recovered = {k: list(v)[0] for k, v in cluster_to_genes_recovered.items() if len(v) == 1} 
                
        return gene, output, cluster_to_genes_recovered, new_outs, hmm_log, diamond_kicks, best_score

def get_head_to_seq(nt_db, recipe):
    """Get a dictionary of headers to sequences.

    Args:
    ----
        nt_db (RocksDB): The NT rocksdb database.
        recipe (list[str]): A list of each batch index.
    Returns:
    -------
        dict[str, str]: A dictionary of headers to sequences.
    """

    head_to_seq = {}
    for i in recipe:
        lines = nt_db.get_bytes(f"ntbatch:{i}")
        
        # Using memory-efficient chunk reading and processing
        start = 0
        while start < len(lines):
            # Find the end of the current header line
            end = lines.find(b'\n', start)
            if end == -1:
                break

            header = int(lines[start + 1:end])  # Skipping the '>'

            start = end + 1  # Move to the sequence line

            # Find the end of the current sequence line
            end = lines.find(b'\n', start)
            if end == -1:
                break
            
            head_to_seq[header] = lines[start:end]

            start = end + 1  # Move to the next header

    return head_to_seq


def miniscule_multi_filter(hits, debug, global_cluster_genes):
    hits.sort(key=lambda hit: hit.score, reverse=True)
    
    MULTI_PERCENTAGE_OF_OVERLAP = 0.3
    MULTI_SCORE_DIFFERENCE = 1.1

    edge_log = []
    log = []
    kicked_indices = set()

    # Assign the highest scoring hit as the 'master'
    master = hits[0]

    # Assign all the lower scoring hits as 'candidates'
    candidates = hits[1:]

    internal_template = "{},{},{},{},{},Kicked due to miniscule score,{},{},{},{},{}"
    internal_template_kick = "{},{},{},{},{},Kicked due to not being in highest scoring gene: {},{},{},{},{},{}"

    for i, candidate in enumerate(candidates, 1):
        # Skip if the candidate has been kicked already or if master and candidate are internal hits:
        if i in kicked_indices or master.gene == candidate.gene:
            continue

        # Get the distance between the master and candidate
        distance = master.qend - master.qstart

        # Get the amount and percentage overlap between the master and candidate
        amount_of_overlap = get_overlap_amount(
            master.qstart,
            master.qend,
            candidate.qstart,
            candidate.qend,
        )
        percentage_of_overlap = amount_of_overlap / distance

        # If the overlap is greater than 30% and the score difference is greater than 5%
        if percentage_of_overlap >= MULTI_PERCENTAGE_OF_OVERLAP:
            if master.score and candidate.score:
                score_difference = get_score_difference(master.score, candidate.score)
                if score_difference < MULTI_SCORE_DIFFERENCE:
                    # If the score difference is not greater than 10% trigger miniscule score.
                    # Miniscule score means hits map to loosely to multiple genes thus
                    # we can't determine a viable hit on a single gene and must kick all.
                    
                    hits_with_cluster_genes = [hit for hit in hits if hit and global_cluster_genes.get(hit.node) == hit.gene]
                    saved_hits = {hit.uid for hit in hits_with_cluster_genes}
                    kicked_hits = [hit for hit in hits if hit and hit.uid not in saved_hits]
                    
                    # for hit in hits_with_cluster_genes:
                    #     print("Rescued:",hit)
                    
                    if debug:
                        log = [internal_template.format(hit.gene, hit.node, hit.score, hit.qstart, hit.qend, master.gene, master.node, master.score, master.qstart, master.qend) for hit in kicked_hits]

                    return hits_with_cluster_genes, len(hits) - len(hits_with_cluster_genes), log, edge_log
            else:
                edge_log.append(f"{candidate.gene},{candidate.node},{candidate.frame},{candidate.evalue},{master.gene}")

        # If the score difference is great enough
        # kick the candidate and log the kick.
        if debug:
            log.append(internal_template_kick.format(candidate.gene, candidate.node, candidate.score, candidate.qstart, candidate.qend, master.gene, master.gene, master.node, master.score, master.qstart, master.qend))
        kicked_indices.add(i)

    return [hit for i, hit in enumerate(hits) if i not in kicked_indices], len(list(kicked_indices)), log, edge_log


def iterate_through_queue(queue):
    while not queue.empty():
        next_entry = queue.get()
        yield next_entry


def do_folder(input_folder, args):
    printv(f"Processing {input_folder}", args.verbose, 1)
    hits_db = RocksDB(path.join(input_folder, "rocksdb", "hits"))
    gene_counts = hits_db.get("get:genecount")
    if gene_counts is None:
        gene_counts = {}
    else:
        gene_counts = json.decode(gene_counts, type=dict[str, int])
    tk = TimeKeeper(KeeperMode.DIRECT)
    diamond_genes, transcripts_mapped_to = get_diamondhits(
        hits_db
    )
    transcripts_mapped_to.sort(key=lambda x: gene_counts.get(x[0], 0), reverse=True)

    seq_source = None
    temp_source_file = None
    seq_db = RocksDB(path.join(input_folder, "rocksdb", "sequences", "nt"))
    is_genome = seq_db.get("get:isgenome")
    is_genome = is_genome == "True"
    is_full = is_genome or args.full
    gfm = args.gene_finding_mode == 2
    seq_source = {}
    if is_full:
        temp_source_file = None
        if args.processes > 1:
            recipe = seq_db.get("getall:batches").split(",")
            temp_source_file = NamedTemporaryFile(dir=gettempdir(), prefix="seqs_", suffix=".fa")
            for i in recipe:
                temp_source_file.write(seq_db.get_bytes(f"ntbatch:{i}"))
            temp_source_file.flush()
            seq_source = temp_source_file.name
        else:
            seq_source = get_head_to_seq(seq_db, seq_db.get("getall:batches").split(","))


    del seq_db

    hmm_output_folder = path.join(input_folder, "hmmsearch")
    
    if (args.debug > 1 or args.overwrite) and path.exists(hmm_output_folder):
        rmtree(hmm_output_folder, ignore_errors=True)
    if not path.exists(hmm_output_folder):
        system(f"mkdir {hmm_output_folder}")

    aln_ref_location = path.join(input_folder, "top")
    if not path.exists(aln_ref_location):
        orthoset_path = path.join(args.orthoset_input, args.orthoset)
        aln_ref_location = None
        for ortho_path in ["final", "cleaned", "trimmed", "aln"]:
            if path.exists(path.join(orthoset_path, ortho_path)):
                aln_ref_location = ortho_path
                break
    if aln_ref_location is None:
        printv("ERROR: Could not find alignment reference", args.verbose, 0)
        return False

    all_hits = []
    if args.processes <= 1:
        hmmsearch_wrapper = hmm_search(seq_source, is_full, is_genome, gfm, hmm_output_folder, aln_ref_location, args.overwrite, args.debug, args.verbose, args.evalue_threshold, args.cluster_max_distance, args.edge_margin)

        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        manager = Manager()
        job_queue = manager.Queue()
        results_queue = manager.Queue()
        
        hmmsearch_wrapper = hmm_search(seq_source, is_full, is_genome, gfm, hmm_output_folder, aln_ref_location, args.overwrite, args.debug, args.verbose, args.evalue_threshold, args.cluster_max_distance, args.edge_margin)

        hmmsearch_wrapper.job_queue = job_queue
        hmmsearch_wrapper.results_queue = results_queue
        
        for gene, transcripts in transcripts_mapped_to:
            job_queue.put((gene, transcripts))

        process_index = list(range(args.processes))
    
        with Pool(args.processes) as p:
            p.map(hmmsearch_wrapper.search_jobs, process_index)
            
        all_hits = iterate_through_queue(results_queue)

    printv("Running miniscule score filter", args.verbose, 1)

    log = ["Gene,Node,Frame"]
    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    multi_causing_log = ["Gene,Node,Frame,Evalue,Master Gene"]
    header_based_results = defaultdict(list)
    global_cluster_genes = {}
    best_scores = {}
    printv("Processing results", args.verbose, 1)
    for gene, hits, clusters_to_genes, logs, klogs, dkicks, bscores in all_hits:
            this_best_scores = {}
            for key, score in bscores.items():
                node, _ = key.split("|")
                this_best_scores[int(node)] = this_best_scores.get(node, 0) + score
            best_scores[gene] = this_best_scores
            if not gene:
                continue
            
            for (cstart, cend), gene in clusters_to_genes.items():
                for i in range(cstart, cend + 1):
                    if i in global_cluster_genes:
                        global_cluster_genes[i] = None
                        continue
                    global_cluster_genes[i] = gene

            for _ in range(len(hits)):
                hit = hits.pop(0)
                header_based_results[hit.node].append(hit)
            
            log.extend(logs)
            klog.extend(klogs)
            kick_log.extend(dkicks)
            
    viable_targets = {}
    viable_ranges = []
    cluster_corrections = 0
    if is_genome:
        # NEW LOGIC TODO IMPROVE
        target_clusters = defaultdict(list)
        for hits in header_based_results.values():
            hits.sort(key=lambda hit: hit.score, reverse=True)
            frames_present = set()
            for hit in hits:
                if hit.frame not in frames_present:
                    sign = hit.frame // abs(hit.frame)
                    frames_present.add(hit.frame)
                    if hit.hmm_start is not None:
                        target_clusters[sign].append(hit)
            
        clusters = []
        for sign, group in target_clusters.items():
            group = sorted(group, key=lambda x: (x.node, x.hmm_start if sign == 1 else -x.hmm_start))
            current_cluster = None
            for hit in group:
                current_id = hit.node
                target_name = f"{hit.node}|{hit.frame}"
                this_ref = hit.query
                query_name = hit.gene
                seq_scores = best_scores[hit.gene][hit.node]
                hmm_from = hit.hmm_start
                hmm_to = hit.hmm_end

                if current_cluster is None:
                    current_cluster = {
                        'ids': {current_id}, 'refs': [this_ref], 'names': [target_name], 'queries': [query_name],
                        'scores': [seq_scores], 'hmm_from': [hmm_from], 'hmm_to': [hmm_to], 'direction': 'reverse' if sign == -1 else 'forward'
                    }
                    continue

                last_cluster_from = current_cluster['hmm_from'][-1]
                last_cluster_to = current_cluster['hmm_to'][-1]
                
                direction = determine_direction(hmm_from, hmm_to, last_cluster_from, last_cluster_to, current_cluster['direction'])
                
                if (
                    (abs(current_id - min(current_cluster['ids'])) <= 100 or abs(current_id - max(current_cluster['ids'])) <= 100)
                    and direction is not None
                ):
                    current_cluster['ids'].add(current_id)  # Extend ID range
                    current_cluster['refs'].append(this_ref)  # Add target_name to the cluster
                    current_cluster['names'].append(target_name)  # Add target_name to the cluster
                    current_cluster['queries'].append(query_name)  # Add query_name to the cluster
                    current_cluster['scores'].append(seq_scores)  # Add seq_scores to the cluster
                    current_cluster['hmm_from'].append(hmm_from)  # Add hmm_from to the cluster
                    current_cluster['hmm_to'].append(hmm_to)  # Add hmm_to to the cluster
                    current_cluster['direction'] = direction # Update direction
                else:
                    clusters.append(current_cluster)
                    current_cluster = {
                        'ids': {current_id}, 'refs': [this_ref], 'names': [target_name], 'queries': [query_name],
                        'scores': [seq_scores], 'hmm_from': [hmm_from], 'hmm_to': [hmm_to], 'direction': 'bi'
                    }
            if current_cluster:
                clusters.append(current_cluster)
                
        output_file = path.join(input_folder, "clusters.txt")
        if args.debug:
            f =  open(output_file, 'w')
        else:
            f = None
            
        for idx, cluster in enumerate(clusters):
            # Determine the most common query name in the cluster
            # Detect tie
            query_counts = Counter(cluster['queries'])
            max_count = max(query_counts.values())
            # most_common_queries = [query for query, count in query_counts.items() if count == max_count]

            # if len(most_common_queries) > 1:
            #     scored_queries = [(query, score) for query, score in zip(cluster['queries'], cluster['scores']) if query in most_common_queries]
            #     most_common_query = max(scored_queries, key=lambda x: x[1])[0]
            # else:
            #     most_common_query = most_common_queries[0]
                
            most_common_query = max(zip(cluster['queries'], cluster['scores']), key=lambda x: x[1])[0]
                
            most_common_ref = Counter([ref for ref, query in zip(cluster['refs'], cluster['queries']) if query == most_common_query]).most_common(1)[0][0]
            if f:
                f.write(f"Cluster {idx + 1}:\n")
                f.write("Targets, Queries, Scores, and Coordinates:\n")
                for target, query, score, hmm_from, hmm_to in zip(
                    cluster['names'], cluster['queries'], cluster['scores'], cluster['hmm_from'], cluster['hmm_to']
                ):
                    f.write(f"  - Target Name: {target}, Query Name: {query}, "
                            f"Score: {score}, HMM From: {hmm_from}, HMM To: {hmm_to}\n")
                    
            rstart = min(cluster['ids'])
            rend = max(cluster['ids']) + 1
            
            viable_ranges.append((rstart, rend, most_common_query))
                    
            for name in cluster['names']:
                viable_targets[name] = idx, most_common_query, most_common_ref

            if f:
                discrepancies = [
                    (name, query) for name, query in zip(cluster['names'], cluster['queries'])
                    if query != most_common_query
                ]
                if discrepancies:
                    f.write("Discrepancies:\n")
                    for name, query in discrepancies:
                        f.write(f"  - Target Name: {name}, Query Name: {query}, Expected Query Name: {most_common_query}\n")
            if f:
                f.write("\n")
            
        if f:
            f.close()
            
        if args.debug:
            assignment_debug = open(path.join(input_folder, "cluster_assignments.txt"), "w")
        else:
            assignment_debug = None
            
        for header, hits in header_based_results.items():
            new_out = []
            genes_present = {hit.gene for hit in hits}
            hits.sort(key=lambda hit: hit.score, reverse=True)
            correct_hmmhit_added = False
            for hit in hits:
                if hit.hmm_start is None:
                    passed = False
                    for start, end, gene in viable_ranges:
                        if start-100 <= hit.node <= end+100 and hit.gene == gene:
                            new_out.append(hit)
                            passed = True
                            break
                    if not passed:
                        if assignment_debug:
                            assignment_debug.write(f"Kicked {hit.gene}|{hit.node}|{hit.frame} due to being a rescue in the incorrect gene\n")
                        cluster_corrections += 1
                else:
                    correct_cluster, correct_gene, cluster_query = viable_targets.get(f"{hit.node}|{hit.frame}", (None, None, None))
                    if correct_gene is None:
                        if assignment_debug:
                            assignment_debug.write(f"Could not find query for {hit.gene}|{hit.node}|{hit.frame} kicked for now\n")
                        cluster_corrections += 1
                        continue
                    
                    hit.cluster = correct_cluster
                    if correct_gene in genes_present:
                        if correct_gene == hit.gene:
                            new_out.append(hit)
                        else:
                            if assignment_debug:
                                assignment_debug.write(f"Removed {hit.gene}|{hit.node}|{hit.frame} in {hit.gene} as {correct_gene} is the correct gene for this cluster\n")
                            cluster_corrections += 1
                    elif not correct_hmmhit_added:
                        new_hit = HmmHit(node=hit.node, score=0, frame=hit.frame, evalue=hit.evalue, qstart=hit.qstart, qend=hit.qend, hmm_start=None, hmm_end=None, gene=correct_gene, query=cluster_query, uid=hit.uid, seq=hit.seq)
                        new_out.append(new_hit)
                        correct_hmmhit_added = True
                        if assignment_debug:
                            assignment_debug.write(f"Moved {hit.gene}|{hit.node}|{hit.frame} to {correct_gene} as this was the correct gene for this cluster\n")
                        cluster_corrections += 1
            header_based_results[header] = new_out
            
    mlog = ["Gene,Node,Score,Start,End,Reason,Master Gene,Header,Score,Start,End"]
    mkicks = 0

    multi_filter_args = []

    gene_based_results = {gene: [] for gene in diamond_genes}
    for hits in header_based_results.values():
        genes_present = {hit.gene for hit in hits}
        if len(genes_present) > 1:
            multi_filter_args.append((hits, args.debug, global_cluster_genes))
        else:
            for hit in hits:
                gene_based_results[hit.gene].append(hit)
    del header_based_results
    if args.processes <= 1:
        result = []
        for hits, debug, cgenes in multi_filter_args:
            result.append(miniscule_multi_filter(hits, debug, cgenes))
    else:
        with Pool(args.processes) as p:
            result = p.starmap(miniscule_multi_filter, multi_filter_args)
    
    for hits, kicked_count, this_log, edge_log in result:
        mlog.extend(this_log)
        multi_causing_log.extend(edge_log)
        if kicked_count:
            mkicks += kicked_count

        for hit in hits:
            gene_based_results[hit.gene].append(hit)
        
    if args.debug:
        printv(f"Kicked {mkicks} hits due to multi-filter. Corrected {cluster_corrections} hits during global cluster check", args.verbose, 1)
    else:
        printv(f"Kicked {mkicks} hits due to multi-filter. ", args.verbose, 1)
    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    del temp_source_file
    del hits_db
    if args.debug:
        if klog:
            with open(path.join(input_folder, "hmmsearch_log.log"), "w") as f:
                f.write("\n".join(klog))
        if kick_log:
            with open(path.join(input_folder, "hmmsearch_kick.log"), "w") as f:
                f.write("\n".join(kick_log))
        with open(path.join(input_folder, "hmmsearch_multi.log"), "w") as f:
            f.write("\n".join(mlog))
        with open(path.join(input_folder, "hmmsearch_zero_multis.log"), "w") as f:
            f.write("\n".join(multi_causing_log))

    printv(f"Done with {input_folder}. Took {tk.lap():.2f}s", args.verbose, 1)
    return True

def main(args):
    if not all(path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exist.", args.verbose, 0)
        return False
    result = []
    for input_path in args.INPUT:
        result.append(
            do_folder(
                input_path,
                args,
            ),
        )
    
    return all(result)
