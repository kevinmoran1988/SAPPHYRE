from decimal import Decimal
from time import time
from isal import igzip
from itertools import combinations
import math
import uuid
import warnings
import subprocess
from collections import Counter, defaultdict
from shutil import rmtree
from tempfile import NamedTemporaryFile
from os import path, remove, system
from multiprocessing import Manager, Pool
from isal import igzip
from wrap_rocks import RocksDB
from msgspec import Struct, json
from sapphyre_tools import bio_revcomp, get_overlap
from Bio import BiopythonWarning
from Bio.Seq import Seq
from .utils import parseFasta, printv, gettempdir, writeFasta, iter_queue, get_node_to_seq
from .directional_cluster import determine_direction
from .diamond import ReporterHit as Hit
from .timekeeper import TimeKeeper, KeeperMode


class Cluster(Struct):
    hits: list[Hit]
    direction: str
    sign: int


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
    chomp_start: int|None = None
    chomp_end: int|None = None
    strand: str|None = None
    raw_node: int|None = None
    parent: str|None = None

    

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
        return None, None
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
    
    is_gz = True
    file_content = None
    if path.exists(hmm_output + ".gz"):
        with igzip.open(hmm_output + ".gz", 'rt') as f:
            file_content = f.readlines()
    else:
        if path.exists(hmm_output):
            with open(hmm_output, 'r') as f:
                file_content = f.readlines()
            is_gz = False

    if not file_content:
        return None, None
    
    #Replace with gunzip
    if not is_gz:
        remove(hmm_output)
        with igzip.open(hmm_output+".gz", 'wt') as f:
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
        
        best_score[query] = max(score, best_score.get(query, 0))

        if score > high_score:
            high_score = score

        data[query].append((start, end, score, hmm_start, hmm_end))
        
    return data.items(), best_score


def add_new_result(new_uid_template, map_full_sequence, gene, query, results, is_full, cluster_to_genes_recovered, cluster_full, cluster_queries, source_clusters, nt_sequences, parents, children, parents_done, passed_ids, output, hmm_log, hmm_log_template, debug):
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

                new_hit = HmmHit(node=id, score=score, frame=int(frame), evalue=0, qstart=new_qstart, qend=new_qstart + len(sequence), hmm_start=hmm_start, hmm_end=hmm_end, gene=gene, query=cquery, uid=uuid.uuid4().hex, seq=sequence)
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

            if map_full_sequence:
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
    def __init__(self, source_seqs, is_full, is_genome, map_full_sequence, hmm_output_folder, aln_ref_location, overwrite, debug, verbose, evalue_threshold, cluster_max_distance, edge_margin, force):
        self.source_seqs = source_seqs
        self.is_full = is_full
        self.is_genome = is_genome
        self.map_full_sequence = map_full_sequence
        self.hmm_output_folder = hmm_output_folder
        self.aln_ref_location = aln_ref_location
        self.overwrite = overwrite
        self.debug = debug
        self.verbose = verbose
        self.evalue_threshold = evalue_threshold
        self.cluster_max_distance = cluster_max_distance
        self.edge_margin = edge_margin
        self.force = force
        self.job_queue = None
        self.results_queue = None
        
    def search_jobs(self, index):
        start = time()
        while True:
            queue_entry = self.job_queue.get()
            if queue_entry is None:
                break
            gene, raw_hits = queue_entry
 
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
        if not path.exists(aln_file):
            aln_file = path.join(self.aln_ref_location, f"{gene}.aln.fa.gz")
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
            add_new_result(new_uid_template, self.map_full_sequence, gene, query, results, self.is_full, cluster_to_genes_recovered, cluster_full, cluster_queries, source_clusters, nt_sequences, parents, children, parents_done, passed_ids, output, hmm_log, hmm_log_template, self.debug)

        diamond_kicks = []
        for hit in diamond_hits:
            if not query_template.format(hit.node, hit.frame) in parents_done:
                if self.is_genome and (self.force or (hit.evalue > 0 and math.floor(math.log10(abs(hit.evalue))) <= -self.evalue_threshold)):
                    this_id = hit.node
                    has_neighbour = False
                    neighbour = None
                    if self.force:
                        has_neighbour = True
                        neighbour = "Exonfinder"
                    else:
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
                        
                        new_hit = HmmHit(node=hit.node, score=0, frame=hit.frame, evalue=hit.evalue, qstart=new_start, qend=new_end, hmm_start=None, hmm_end=None,  gene=hit.gene, query=hit.query, uid=uuid.uuid4().hex, seq=hit.seq)
                        output.append(new_hit)
                        parents_done.add(query_template.format(hit.node, hit.frame))
                        if self.debug:
                            hmm_log.append(hmm_log_template.format(hit.gene, hit.node, hit.frame, f"Rescued by {neighbour}. Evalue: {hit.evalue}"))
                        continue

                if self.debug:
                    diamond_kicks.append(hmm_log_template.format(hit.gene, hit.node, hit.frame, f"Kicked. Evalue: {hit.evalue}"))
                
        cluster_to_genes_recovered = {k: list(v)[0] for k, v in cluster_to_genes_recovered.items() if len(v) == 1} 
                
        return gene, output, cluster_to_genes_recovered, new_outs, hmm_log, diamond_kicks, best_score
    

def gff_overlap_filter(hits, debug):
    hits.sort(key=lambda hit: hit.chomp_start)
    
    OVERLAP_PERCENT = 0.33
    
    log = []
    kicked_indices = []
    
    for i in range(len(hits) - 1):
        for j in range(i + 1, len(hits)):
            hit_a = hits[i]
            hit_b = hits[j]
            
            if i in kicked_indices or j in kicked_indices:
                continue
            
            if hit_a.node == hit_b.node:
                continue
            
            hit_a_start = hit_a.chomp_start
            hit_a_end = hit_a.chomp_end
            hit_b_start = hit_b.chomp_start
            hit_b_end = hit_b.chomp_end
            
            amount_of_overlap = get_overlap_amount(
                hit_a_start,
                hit_a_end,
                hit_b_start,
                hit_b_end,
            )
            percentage_of_overlap = amount_of_overlap / min(hit_a_end - hit_a_start, hit_b_end - hit_b_start)
            
            if percentage_of_overlap >= OVERLAP_PERCENT:
                if hit_a.gene == hit_b.gene:
                    continue
                kicked_indices.append(j)
                if debug:
                    log.append(f"{hit_b.gene},{hit_b.node},{hit_b.score},{hit_a_start},{hit_a_end},Kicked By,{hit_a.gene},{hit_a.node},{hit_a.score},{hit_b_start},{hit_b_end}")
            else:
                break
            
    return [kick.uid for i, kick in enumerate(hits) if i in kicked_indices], len(kicked_indices), log

def miniscule_multi_filter(hits, debug, genes_present, global_cluster_genes):
    hits.sort(key=lambda hit: hit.score, reverse=True)
    
    MULTI_PERCENTAGE_OF_OVERLAP = 0.3
    MULTI_SCORE_DIFFERENCE = 1.05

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

                    return [hit.uid for hit in kicked_hits], genes_present, len(hits) - len(hits_with_cluster_genes), log, edge_log
            else:
                edge_log.append(f"{candidate.gene},{candidate.node},{candidate.frame},{candidate.evalue},{master.gene}")

        # If the score difference is great enough
        # kick the candidate and log the kick.
        if debug:
            log.append(internal_template_kick.format(candidate.gene, candidate.node, candidate.score, candidate.qstart, candidate.qend, master.gene, master.gene, master.node, master.score, master.qstart, master.qend))
        kicked_indices.add(i)

    return [hit.uid for i, hit in enumerate(hits) if i in kicked_indices], genes_present, len(list(kicked_indices)), log, edge_log


def finalize_cluster(idx, cluster, viable_targets, viable_ranges, f, hit_to_genes):
    hits = cluster.hits
    genes_present = {hit.gene: 0 for hit in hits}
    for hit in hits:
        genes_present[hit.gene] += hit.score
    most_common_gene = max(genes_present, key=genes_present.get)
    common_count = len([1 for hit in hits if hit.gene == most_common_gene])
    most_common_query = None
    kicks = []
    kicked_uids = []
    if common_count < 2:
        most_common_gene = None
        for hit_a, hit_b in combinations(hits, 2):
            if hit_a.gene == hit_b.gene:
                continue
            overlap = get_overlap_amount(hit_a.chomp_start, hit_a.chomp_end, hit_b.chomp_start, hit_b.chomp_end)
            if overlap > 0:
                kicks.append((f"{hit_b.node}|{hit_b.frame}", hit_b.gene))
                kicked_uids.append(hit_b.uid)
    else:
        most_common_query = Counter([hit.query for hit in hits if hit.gene == most_common_gene]).most_common(1)[0][0]
    if f:
        f.write(f"Cluster {idx}:\n")
        f.write("Targets, Queries, Scores, and Coordinates:\n")
        for hit in hits:
            f.write(f"  - Target Name: {hit.node}|{hit.frame}, Query Name: {hit.gene}, "
                    f"Score: {hit.score}, HMM From: {hit.hmm_start}, HMM To: {hit.hmm_end}\n")
            
    cluster_ids = [hit.node for hit in hits]
    rstart = min(cluster_ids)
    rend = max(cluster_ids) + 1

    viable_ranges.append((rstart, rend, most_common_gene))
         
    keep_set = set()   
    keep_threshold = Decimal("0.1") ** Decimal(10)
    for hit in hits:
        if hit.evalue <= keep_threshold and most_common_gene not in hit_to_genes[f"{hit.node}|{hit.frame}"]:
            keep_set.add(hit.uid)
            viable_targets[f"{hit.node}|{hit.frame}"] = idx, hit.gene, hit.query
        else:
            viable_targets[f"{hit.node}|{hit.frame}"] = idx, most_common_gene, most_common_query

    
    if f:
        discrepancies = []
        
        for hit in hits:
            if hit.gene != most_common_gene and most_common_gene is not None:
                if hit.uid in keep_set:
                    continue
                discrepancies.append((f"{hit.node}|{hit.frame}", hit.gene, hit.evalue))
        
        if discrepancies:
            f.write("Discrepancies:\n")
            for name, query, evalue in discrepancies:
                f.write(f"  - Target Name: {name}, Query Name: {query}, Expected Query Name: {most_common_gene}, Evalue: {evalue}\n")
        if kicks:
            f.write("Kicked Hits:\n")
            for name, query in kicks:
                f.write(f"  - Target Name: {name}, Query Name: {query}, Kicked due to overlapping coords in different genes with better scoring seq\n")
    if f:
        f.write("\n")
        
    return kicked_uids


def do_folder(input_folder, args):
    printv(f"Processing {input_folder}", args.verbose, 1)
    hits_db = RocksDB(path.join(input_folder, "rocksdb", "hits"))
    tk = TimeKeeper(KeeperMode.DIRECT)
    diamond_genes, transcripts_mapped_to = get_diamondhits(
        hits_db
    )
    
    if diamond_genes is None:
        return False
    
    transcripts_mapped_to.reverse()

    seq_source = None
    temp_source_file = None
    seq_db = RocksDB(path.join(input_folder, "rocksdb", "sequences", "nt"))
    is_genome = seq_db.get("get:isgenome")
    is_genome = is_genome == "True"
    is_full = is_genome or args.full
    map_full_sequence = args.map_full_sequence
    if is_full:
        seq_source = get_node_to_seq(seq_db)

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
    hmmsearch_wrapper = hmm_search(seq_source, is_full, is_genome, map_full_sequence, hmm_output_folder, aln_ref_location, args.overwrite, args.debug, args.verbose, args.evalue_threshold, args.cluster_max_distance, args.edge_margin, args.force_rescue)

    all_hits = []
    if args.processes <= 1:
        for gene, transcripts in transcripts_mapped_to:
            all_hits.append(hmmsearch_wrapper.search(gene, transcripts))
    else:
        manager = Manager()
        job_queue = manager.Queue()
        results_queue = manager.Queue()
        
        hmmsearch_wrapper.job_queue = job_queue
        hmmsearch_wrapper.results_queue = results_queue
        
        for gene, transcripts in transcripts_mapped_to:
            job_queue.put((gene, transcripts))
            
        for _ in range(args.processes + 1):
            job_queue.put(None)

        process_index = list(range(args.processes))
    
        with Pool(args.processes) as p:
            p.map(hmmsearch_wrapper.search_jobs, process_index)
            
        all_hits = iter_queue(results_queue)

    printv("Running miniscule score filter", args.verbose, 1)

    log = ["Gene,Node,Frame"]
    klog = ["Gene,Node,Frame"]
    kick_log = ["Gene,Node,Frame"]
    multi_causing_log = ["Gene,Node,Frame,Evalue,Master Gene"]
    header_based_results = defaultdict(list)
    gene_based_results = {gene: [] for gene in diamond_genes}
    global_cluster_genes = {}
    best_scores = {}
    # MAX_DISTANCE = 30
    printv("Processing results", args.verbose, 1)
    original_coords = {}
    if is_genome:
        raw_data = seq_db.get("getall:original_coords")
        
        if raw_data:
            original_coords = json.decode(raw_data, type = dict[str, tuple[str, int, int, int, int]])
            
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

        for hit in hits:
            if is_genome:
                parent, chomp_start, chomp_end, _, chomp_len = original_coords.get(str(hit.node), (None, None, None, None, None))
                hit.parent = parent
                hit.raw_node = hit.node
                if hit.frame < 0:
                    hit.strand = "-"
                    hit.chomp_start = (chomp_len - hit.qend) + chomp_start
                    hit.chomp_end = (chomp_len - hit.qstart) + chomp_start - 1
                else:
                    hit.strand = "+"
                    hit.chomp_start = hit.qstart + chomp_start
                    hit.chomp_end = hit.qend + chomp_start - 1
            gene_based_results[gene].append(hit)
            header_based_results[hit.node].append(hit)
        
        log.extend(logs)
        klog.extend(klogs)
        kick_log.extend(dkicks)
            
    viable_targets = {}
    viable_ranges = []
    cluster_corrections = 0
    gff_kicks = 0
    gff_log = ["Gene,Node,Score,Start,End,Kicked By,Gene,Node,Score,Start,End"]
    if is_genome:        
        target_clusters = []
        hit_to_genes = defaultdict(set)
        for hits in header_based_results.values():
            hits.sort(key=lambda hit: hit.score, reverse=True)
            best_hits = {}
            for hit in hits:
                hit_to_genes[f"{hit.node}|{hit.frame}"].add(hit.gene)
                if hit.hmm_start is not None:
                    if hit.frame in best_hits:
                        if hit.score > best_hits[hit.frame].score:
                            best_hits[hit.frame] = hit
                    else:
                        best_hits[hit.frame] = hit
            target_clusters.extend(best_hits.values())

        output_file = path.join(input_folder, "clusters.txt")
        if args.debug:
            f =  open(output_file, 'w')
        else:
            f = None

        if args.recluster:
            cluster_id = 0
            current_cluster = None
            target_clusters.sort(key=lambda x: (x.node, x.hmm_start if x.frame > 0 else -x.hmm_start))
            cluster_kicks = set()
            for hit in target_clusters:
                sign = hit.frame // abs(hit.frame)
                target_name = f"{hit.node}|{hit.frame}"
                seq_scores = best_scores[hit.gene][hit.node]
                
                if current_cluster is None:
                    current_cluster = Cluster(
                        hits=[hit],
                        direction='reverse' if sign == -1 else 'forward',
                        sign=sign
                    )
                    cluster_ids = [hit.node]
                    last_cluster_from = hit.hmm_start
                    last_cluster_to = hit.hmm_end
                    continue

                # coord_overlap = get_overlap(hit.hmm_start, hit.hmm_end, last_cluster_from, last_cluster_to, -MAX_DISTANCE)
                # coord_distance = (coord_overlap[1] - coord_overlap[0]) / -1 if coord_overlap else None

                # if current_cluster.sign != sign or coord_distance is None or coord_distance > MAX_DISTANCE:
                if current_cluster.sign != sign:
                    direction = None
                else:
                    direction = determine_direction(hit.hmm_start, hit.hmm_end, last_cluster_from, last_cluster_to, current_cluster.direction)

                # Check clustering conditions
                if ((abs(hit.node - min(cluster_ids)) <= 100 or abs(hit.node - max(cluster_ids)) <= 100)
                    and direction is not None):
                    # Update the current cluster
                    current_cluster.hits.append(hit)
                    current_cluster.direction = direction
                    cluster_ids.append(hit.node)
                    last_cluster_from = hit.hmm_start
                    last_cluster_to = hit.hmm_end
                else:
                    # Finalize the current cluster and start a new one
                    cluster_id += 1
                    cluster_kicks.update(finalize_cluster(cluster_id, current_cluster, viable_targets, viable_ranges, f, hit_to_genes))
                    current_cluster = Cluster(
                        hits=[hit],
                        direction='reverse' if sign == -1 else 'forward',
                        sign=sign
                    )
                    cluster_ids = [hit.node]
                    last_cluster_from = hit.hmm_start
                    last_cluster_to = hit.hmm_end

            # Finalize the last cluster if it exists
            if current_cluster:
                cluster_id += 1
                cluster_kicks.update(finalize_cluster(cluster_id, current_cluster, viable_targets, viable_ranges, f, hit_to_genes))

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
                    if hit.uid in cluster_kicks:
                        continue
                    if hit.hmm_start is None:
                        if args.force_rescue:
                            new_out.append(hit)
                            continue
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
                        if correct_cluster is None:
                            if assignment_debug:
                                assignment_debug.write(f"Could not find query for {hit.gene}|{hit.node}|{hit.frame} kicked for now\n")
                            cluster_corrections += 1
                            continue
                        
                        if correct_gene is not None:
                            hit.cluster = correct_cluster
                            if correct_gene in genes_present:
                                if correct_gene == hit.gene:
                                    new_out.append(hit)
                                else:
                                    if assignment_debug:
                                        assignment_debug.write(f"Removed {hit.gene}|{hit.node}|{hit.frame} in {hit.gene} as {correct_gene} is the correct gene for this cluster\n")
                                    cluster_corrections += 1
                            elif not correct_hmmhit_added:
                                new_hit = HmmHit(node=hit.node, score=hit.score, frame=hit.frame, evalue=hit.evalue, qstart=hit.qstart, qend=hit.qend, chomp_start=hit.chomp_start, chomp_end=hit.chomp_end, hmm_start=None, hmm_end=None, gene=correct_gene, query=cluster_query, uid=uuid.uuid4().hex, seq=hit.seq, parent=hit.parent, raw_node=hit.raw_node, strand=hit.strand)
                                new_out.append(new_hit)
                                correct_hmmhit_added = True
                                if assignment_debug:
                                    assignment_debug.write(f"Moved {hit.gene}|{hit.node}|{hit.frame} to {correct_gene} as this was the correct gene for this cluster\n")
                                cluster_corrections += 1
                        else:
                            new_out.append(hit) # Let multi deal with it
                header_based_results[header] = new_out
            
        parent_based_reuslts = defaultdict(list)
        for hits in header_based_results.values():
            for hit in hits:
                parent_based_reuslts[hit.parent].append(hit)
                
        gff_filter_args = []
        for parent, hits in parent_based_reuslts.items():
            if len(hits) > 1:
                gff_filter_args.append((hits, args.debug))
                
        if args.processes <= 1:
            result = []
            for hits, debug in gff_filter_args:
                result.append(gff_overlap_filter(hits, debug))
        else:
            with Pool(args.processes) as p:
                result = p.starmap(gff_overlap_filter, gff_filter_args)
                
        gff_kicked_uids = set()
        for kicked_hits, kicked_count, this_log in result:
            if kicked_count:
                gff_kicks += kicked_count
                gff_kicked_uids.update(kicked_hits)
            if args.debug:
                gff_log.extend(this_log)
            
        gene_based_results = {gene: [] for gene in diamond_genes}
        for hits in header_based_results.values():
            for hit in hits:
                if hit.uid in gff_kicked_uids:
                    continue
                gene_based_results[hit.gene].append(hit)
            
    seq_db.flush()
    del seq_db
    mlog = ["Gene,Node,Score,Start,End,Reason,Master Gene,Header,Score,Start,End"]
    mkicks = 0

    multi_filter_args = []

    for hits in header_based_results.values():
        genes_present = {hit.gene for hit in hits}
        if len(genes_present) > 1:
            multi_filter_args.append((hits, args.debug, genes_present, global_cluster_genes))

                
    del header_based_results
    if args.processes <= 1:
        result = []
        for hits, debug, genes_present, cgenes in multi_filter_args:
            result.append(miniscule_multi_filter(hits, debug, genes_present, cgenes))
    else:
        with Pool(args.processes) as p:
            result = p.starmap(miniscule_multi_filter, multi_filter_args)
    
    global_kicked_uids = set()
    global_genes_affected = set()
    for kicked_uids, genes_affected, kicked_count, this_log, edge_log in result:
        mlog.extend(this_log)
        multi_causing_log.extend(edge_log)
        if kicked_count:
            mkicks += kicked_count
            global_genes_affected.update(genes_affected)
            global_kicked_uids.update(kicked_uids)
    
    for gene in global_genes_affected:
        gene_based_results[gene] = [hit for hit in gene_based_results[gene] if hit.uid not in global_kicked_uids]

    if args.debug and is_genome:
        printv(f"Kicked {mkicks} hits due to multi-filter. Kicked {gff_kicks} due to multi overlapping chomp coords. Corrected {cluster_corrections} hits during global cluster check", args.verbose, 1)
    else:
        printv(f"Kicked {mkicks} hits due to multi-filter. Kicked {gff_kicks} due to multi overlapping chomp coords.", args.verbose, 1)
    printv("Writing results to db", args.verbose, 1)
    encoder = json.Encoder()
    for gene, hits in gene_based_results.items():
        hits_db.put_bytes(f"gethmmhits:{gene}", encoder.encode(hits))

    del temp_source_file
    hits_db.flush()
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
        if gff_log:
            with open(path.join(input_folder, "hmmsearch_chomp_kicks.log"), "w") as f:
                f.write("\n".join(gff_log))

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
