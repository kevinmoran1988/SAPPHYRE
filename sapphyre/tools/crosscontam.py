from collections import defaultdict
from multiprocessing import Pool
import os
from shutil import rmtree
import subprocess
from tempfile import TemporaryDirectory
from typing import Counter
from openpyxl import load_workbook
from ..utils import parseFasta, writeFasta


def filter_gene(gene_file, debug_path, full_data, nt_raw_input, nt_input, aa_input, nt_output, aa_output, compress):
    to_kick = set()
    taxa_kicks = Counter()
    filtered_results = []
    print(f"Processing {gene_file}")
    gene_path = os.path.join(nt_raw_input, gene_file)
    kick_stats = defaultdict(Counter)

    with TemporaryDirectory(prefix="blastdb_") as temp_dir:
        db_path = os.path.join(temp_dir, "current_db")
        if debug_path:
            blast_path = os.path.join(temp_dir, f"{gene_file}_blast_results.txt")
            temp_seqs = os.path.join(temp_dir, f"{gene_file}_current_seqs.fa")
        else:
            blast_path = os.path.join(temp_dir, f"{gene_file}_blast_results.txt")
            temp_seqs = os.path.join(temp_dir, "current_seqs.fa")

        sequences = {}
        original_seq_names = {}

        # Read gene file
        for i, (header, seq) in enumerate(parseFasta(gene_path)):
            sequences[str(i)] = seq
            original_seq_names[str(i)] = header

        # Write temporary sequences
        writeFasta(temp_seqs, sequences.items())

        # Run makeblastdb and blastn commands
        makeblastdb_command = [
            'makeblastdb',
            '-in', temp_seqs,
            '-dbtype', 'nucl',
            '-out', db_path
        ]
        subprocess.run(makeblastdb_command, check=True, stdout=subprocess.DEVNULL)

        blastp_command = [
            'blastn',
            '-query', temp_seqs,
            '-db', db_path,
            '-out', blast_path,
            '-outfmt', '6 qseqid sseqid pident qstart qend sstart send',
            '-perc_identity', '99',
            '-num_threads', '1'
        ]
        subprocess.run(blastp_command, check=True, stdout=subprocess.DEVNULL)

        # Parse BLAST results
        with open(blast_path, 'r') as infile:
            for line in infile:
                cols = line.strip().split('\t')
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

                if len(sequences[id_a]) > len(sequences[id_b]):
                    kick_stats[taxa_a][taxa_b] += 1
                    to_kick.add(header_b)
                    taxa_kicks[taxa_b] += 1
                    filtered_results.append(f"{header_a}\n{sequences[id_a]}\nKicked ({identity}% Identity between ({start_a}, {end_a}) and ({start_b}, {end_b}))\n{header_b}\n{sequences[id_b]}\n\n")
                else:
                    kick_stats[taxa_b][taxa_a] += 1
                    to_kick.add(header_a)
                    taxa_kicks[taxa_a] += 1
                    filtered_results.append(f"{header_b}\n{sequences[id_b]}\nKicked ({identity}% Identity between ({start_b}, {end_b}) and ({start_a}, {end_a}))\n{header_a}\n{sequences[id_a]}\n\n")

    # Write filtered NT output
    nt_out_path = os.path.join(nt_output, gene_file)
    writeFasta(nt_out_path, [(header, seq) for header, seq in parseFasta(gene_path) if header not in to_kick], compress)

    # Write filtered AA output
    aa_gene_file = gene_file.replace(".nt.", ".aa.")
    aa_out_path = os.path.join(aa_output, aa_gene_file)
    aa_in_path = os.path.join(aa_input, aa_gene_file)
    writeFasta(aa_out_path, [(header, seq) for header, seq in parseFasta(aa_in_path) if header not in to_kick], compress)

    return filtered_results, taxa_kicks, kick_stats

def main(args):
    names_file = args.names
    if names_file.endswith(".csv"):
        taxonomy_data = {}
        with open(names_file, 'r') as infile:
            for line in infile:
                cols = line.strip().split(",")
                taxonomy_data[cols[0]] = cols[1]
    else:
        wb_full = load_workbook(names_file)

        ws_full = wb_full.active

        taxonomy_data = {}
        for row in ws_full.iter_rows(min_row=2, values_only=True):
            id = row[0]
            family = row[1]
            taxonomy_data[id] = family

    # Define the input folder
    input_folder = args.INPUT

    nt_raw_input = os.path.join(input_folder, "nt")
    aa_input = os.path.join(input_folder, "aa")
    nt_input = os.path.join(input_folder, "nt")

    nt_output = os.path.join(input_folder, "nt_blasted")
    aa_output = os.path.join(input_folder, "aa_blasted")

    if os.path.exists(nt_output):
        rmtree(nt_output)
        
    if os.path.exists(aa_output):
        rmtree(aa_output)
        
    os.makedirs(nt_output)
    os.makedirs(aa_output)

    genes = [i for i in os.listdir(nt_input) if i.endswith(".fa") or i.endswith(".fa.gz")]
    
    if args.debug:
        debug_path = os.path.join(input_folder, "blast_debug")
        if os.path.exists(debug_path):
            rmtree(debug_path)
        os.makedirs(debug_path, True)
    else:
        debug_path = None
    
    with Pool(args.processes) as pool:
        thread_results = pool.starmap(filter_gene, [(gene, debug_path, taxonomy_data, nt_raw_input, nt_input, aa_input, nt_output, aa_output, args.compress) for gene in genes])

    all_taxa_kicks = Counter()
    total_kick_stats = defaultdict(Counter)
    with open(os.path.join(input_folder, f"99perc_similarity.txt"), 'w') as outfile:
        for filtered_results, kick_counts, kick_stats in thread_results:
            for taxa, count in kick_counts.items():
                all_taxa_kicks[taxa] += count
                
            
            for kicking_taxa, kicked_counter in kick_stats.items():
                for kicked_taxa, count in kicked_counter.items():
                    total_kick_stats[kicking_taxa][kicked_taxa] += count
                
            if filtered_results:
                outfile.write("".join(filtered_results))
             
    with open(os.path.join(input_folder, f"kick_stats.csv"), 'w') as outfile2:
        outfile2.write("Kicking Taxa,Most Kicked Taxa,Most Kicked Count,Total Kicked Count\n")
        for kicking_taxa, kicked_counter in total_kick_stats.items():
            most_frequently_kicked = kicked_counter.most_common(1)[0]
            total = sum(kicked_counter.values())
            outfile2.write(f"{kicking_taxa},{most_frequently_kicked[0]},{most_frequently_kicked[1]},{total}\n")
              
    with open(os.path.join(input_folder, f"99perc_kicks.txt"), 'w') as outfile:
        for taxa, count in all_taxa_kicks.most_common():
            outfile.write(f"{taxa},{count}\n")
            
    return True