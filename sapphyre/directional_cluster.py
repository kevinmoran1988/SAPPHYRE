### Clustering code

from functools import cached_property
from sapphyre_tools import get_overlap

class cluster_rec:
    def __init__(self, header, node, start, end, seq_data_coords, strand) -> None:
        self.header = header
        self.node = node
        self.start = start
        self.end = end
        self.seq_data_coords = seq_data_coords
        self.strand = strand
    
    @cached_property
    def get_ids(self): 
        return node_to_ids(self.node)
    
    def get_first_id(self):
        return min(self.get_ids)

def determine_direction(start, end, current_start, current_end, current_direction):
    this_direction = None
    overlap = get_overlap(start, end, current_start, current_end, 1)
    amount = overlap[1] - overlap[0] if overlap else 0
    if amount == min(end - start, current_end - current_start):
        this_direction =  current_direction
    else:
        middle = (start + end) / 2
        current_middle = (current_start + current_end) / 2
        
        if abs(middle - current_middle) < 3:
            return current_direction
        
        if middle >= current_middle:
            this_direction = "forward"
        else:
            this_direction = "reverse"

    if current_direction == "bi" or this_direction == "bi" or this_direction == current_direction:
        return this_direction
    return None

def quick_rec(header, frame, seq, start, end):
    node = header.split("|")[3]
    data_cols = {i for i, let in enumerate(seq[start:end], start) if let != "-"}
    strand = None if frame is None else "-" if frame < 0 else "+"
    return cluster_rec(header, node, start, end, data_cols, strand)

def node_to_components(node):
    if "NODE_" in node:
        node = node.replace("NODE_","")
    return node.split("&&")

def node_to_ids(node):
    return list(map(lambda x: int(x.split("_")[0]), node_to_components(node)))
   
def get_min_distance(a: set, b: set) -> int:
    """Get the minimum distance between two sets."""
    min_distance = float("inf")
    for a_obj in a:
        for b_obj in b:
            distance = abs(a_obj - b_obj)
            if distance < min_distance:
                min_distance = distance
    return min_distance
    
    
def within_distance(a: set, b: set, distance: int) -> bool:
    """Check if any object from set a is within distance of set b."""
    for a_obj in a:
        for b_obj in b:
            if abs(a_obj - b_obj) <= distance:
                return True
    return False


def finalize_cluster(current_cluster, current_indices, ref_coords, clusters, kicks, req_seq_coverage, median_ref_length):

    if len(current_cluster) >= 2:
        cluster_data_cols = set()
        for rec in current_cluster:
            cluster_data_cols.update(rec.seq_data_coords)
            
        cluster_coverage = len(cluster_data_cols.intersection(ref_coords)) / median_ref_length
        clusters.append(({i.node for i in current_cluster}, (min(current_indices), max(current_indices)), cluster_coverage))
    elif len(current_cluster) == 1:
        cluster_rec = current_cluster[0]
        cluster_coverage = len(cluster_rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
        
        if cluster_coverage > req_seq_coverage:
            clusters.append(({i.node for i in current_cluster}, (min(current_indices), max(current_indices)), cluster_coverage))
        else:
            kicks.add(cluster_rec.node)


def cluster_ids(ids, max_id_distance, max_gap, ref_coords, median_ref_length, req_seq_coverage = 0.5, forced_pairs = {}, high_coverage_seq = 0.66, high_overlap = 0.9):
    clusters = []
    kicks = set()
    negative_ids = sorted([id for id in ids if id.strand == "-"], key=lambda x: (x.get_first_id(), -x.start))
    positive_ids = sorted([id for id in ids if id.strand == "+"], key=lambda x: (x.get_first_id(), x.start))
    for ids in [negative_ids, positive_ids]:
        current_cluster = None
        for x, rec in enumerate(ids):
            if current_cluster is None:
                current_cluster = [rec]
                current_indices = set(rec.get_ids)
                current_direction = "reverse" if rec.strand == "-" else "forward"
            else:   
                passed = False
                cluster_distance = get_min_distance(current_indices, rec.get_ids)
                current_rec = current_cluster[-1]
                if rec.strand == current_cluster[-1].strand:
                    
                    seq_coverage = len(rec.seq_data_coords.intersection(ref_coords)) / median_ref_length
                    # print(current_rec.header)
                    # input(seq_coverage)
                    if seq_coverage >= high_coverage_seq:
                        cluster_coords = set()
                        for rec in current_cluster:
                            cluster_coords.update(rec.seq_data_coords)
                            
                        seq_cluster_overlap = len(cluster_coords.intersection(rec.seq_data_coords)) / max(len(cluster_coords), len(rec.seq_data_coords))
                        if seq_cluster_overlap > high_overlap:
                            passed = False
                    
                    
                    elif cluster_distance <= max_id_distance:
                        cluster_overlap = get_overlap(rec.start, rec.end, current_rec.start, current_rec.end, -(max_gap)+1)

                        if rec.start == current_rec.start and rec.end == current_rec.end:
                            passed = True
                            passed_direction = current_direction
                        
                        elif cluster_overlap:
                            cluster_pos_distance = min(
                                abs(rec.start - current_rec.start), 
                                abs(rec.start - current_rec.end), 
                                abs(rec.end - current_rec.start), 
                                abs(rec.end - current_rec.end)
                            )
                            if "_A" in rec.node or "_B" in rec.node:
                                passed_direction = current_direction
                                passed = True
                            else:
                                this_direction = determine_direction(rec.start, rec.end, current_rec.start, current_rec.end, current_direction)
                                if this_direction:
                                    passed_direction = this_direction
                                    passed = True

                if (current_rec.header in forced_pairs and rec.header == forced_pairs[current_rec.header] or
                    rec.header in forced_pairs and current_rec.header == forced_pairs[rec.header]):
                    passed = True
                    passed_direction = current_direction
                        
                if passed:
                    current_cluster.append(rec)
                    current_indices.update(rec.get_ids)
                    if passed_direction != "bi":
                        current_direction = passed_direction
                else:
                    finalize_cluster(current_cluster, current_indices, ref_coords, clusters, kicks, req_seq_coverage, median_ref_length)
                    current_cluster = [rec]
                    current_indices = set(rec.get_ids)
                    current_direction = "reverse" if rec.strand == "-" else "forward"
        
        if current_cluster:
            finalize_cluster(current_cluster, current_indices, ref_coords, clusters, kicks, req_seq_coverage, median_ref_length)
                
    return clusters, kicks

###