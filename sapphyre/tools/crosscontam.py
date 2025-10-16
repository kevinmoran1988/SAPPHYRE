from collections import defaultdict
from multiprocessing import Pool
import os
from shutil import rmtree
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from typing import Counter
from openpyxl import load_workbook
from ..utils.parsers import parse_fasta, write_fasta


def filter_gene(gene_file, blast_db_path, full_data, whitelist, nt_raw_input, nt_input, aa_input, aa_align_input, nt_align_input, nt_output, aa_output, compress):
    to_kick = set()
    taxa_kicks = Counter()
    filtered_results = []
    print(f"Processing {gene_file}")
    gene_path = os.path.join(nt_raw_input, gene_file)
    gene_db_path = os.path.join(blast_db_path, gene_file)
    kick_stats = defaultdict(Counter)
    
    tax_ids = set()

    with NamedTemporaryFile() as tmp_seqs:
        db_path = os.path.join(gene_db_path, "current_db")
        blast_path = os.path.join(gene_db_path, f"{gene_file}_blast_results.txt")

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

        if not os.path.exists(blast_path) or os.path.getsize(blast_path) == 0:
            # Write temporary sequences
            write_fasta(tmp_seqs.name, sequences.items())

            # Run makeblastdb and blastn commands
            makeblastdb_command = [
                'makeblastdb',
                '-in', tmp_seqs.name,
                '-dbtype', 'nucl',
                '-out', db_path
            ]
            subprocess.run(makeblastdb_command, check=True, stdout=subprocess.DEVNULL)

            blastp_command = [
                'blastn',
                '-query', tmp_seqs.name,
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
                    kick_stats[taxa_b][taxa_a] += 1
                    to_kick.add(header_b)
                    taxa_kicks[taxa_b] += 1
                    filtered_results.append(f"{header_a}\n{sequences[id_a]}\nKicked ({identity}% Identity between ({start_a}, {end_a}) and ({start_b}, {end_b}))\n{header_b}\n{sequences[id_b]}\n\n")
                else:
                    kick_stats[taxa_a][taxa_b] += 1
                    to_kick.add(header_a)
                    taxa_kicks[taxa_a] += 1
                    filtered_results.append(f"{header_b}\n{sequences[id_b]}\nKicked ({identity}% Identity between ({start_b}, {end_b}) and ({start_a}, {end_a}))\n{header_a}\n{sequences[id_a]}\n\n")


    # Write filtered NT output
    nt_out_path = os.path.join(nt_output, gene_file)
    nt_final_path = os.path.join(nt_align_input, gene_file) if os.path.exists(os.path.join(nt_align_input, gene_file)) else os.path.join(nt_input, gene_file)
    write_fasta(nt_out_path, [(header, seq) for header, seq in parse_fasta(nt_final_path) if header not in to_kick], compress)

    # Write filtered AA output
    aa_gene_file = gene_file.replace(".nt.", ".aa.")
    aa_out_path = os.path.join(aa_output, aa_gene_file)
    aa_in_path = os.path.join(aa_align_input, aa_gene_file) if os.path.exists(os.path.join(aa_align_input, aa_gene_file)) else os.path.join(aa_input, aa_gene_file)
    write_fasta(aa_out_path, [(header, seq) for header, seq in parse_fasta(aa_in_path) if header not in to_kick], compress)

    return filtered_results, taxa_kicks, kick_stats, tax_ids

def main(args):
    whitelist_file = args.whitelist
    whitelist = set()
    if whitelist_file is not None:
        with open(whitelist_file, 'r') as bf:
            whitelist = {line.strip() for line in bf}
        
    generate_names = False
    names_file = args.names
    if names_file is not None:
        
        if os.path.exists(names_file) is False:
            generate_names = True
        
        elif names_file.endswith(".csv"):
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
    for input_folder in args.INPUT:
        nt_raw_input = os.path.join(input_folder, "nt")
        aa_input = os.path.join(input_folder, "aa")
        nt_input = os.path.join(input_folder, "nt")
        
        align_input = os.path.join(input_folder, "align", "aa")
        nt_align_input = os.path.join(input_folder, "align", "nt")

        nt_output = os.path.join(input_folder, "nt_blasted")
        aa_output = os.path.join(input_folder, "aa_blasted")

        if os.path.exists(nt_output):
            rmtree(nt_output)
            
        if os.path.exists(aa_output):
            rmtree(aa_output)
            
        os.makedirs(nt_output)
        os.makedirs(aa_output)

        genes = [i for i in os.listdir(nt_input) if i.endswith(".fa") or i.endswith(".fa.gz")]
        
        blast_db_path = os.path.join(input_folder, "blast_dbs")
        
        with Pool(args.processes) as pool:
            thread_results = pool.starmap(filter_gene, [(gene, blast_db_path, taxonomy_data, whitelist, nt_raw_input, nt_input, aa_input, align_input, nt_align_input, nt_output, aa_output, args.compress) for gene in genes])

        all_taxa_kicks = Counter()
        total_kick_stats = defaultdict(Counter)
        all_tax_ids = set()
        with open(os.path.join(input_folder, f"99perc_similarity.txt"), 'w') as outfile:
            for filtered_results, kick_counts, kick_stats, tax_ids in thread_results:
                for taxa, count in kick_counts.items():
                    all_taxa_kicks[taxa] += count

                all_tax_ids.update(tax_ids)

                for kicked_taxa, kicked_counter in kick_stats.items():
                    for kicking_taxa, count in kicked_counter.items():
                        total_kick_stats[kicked_taxa][kicking_taxa] += count
                    
                if filtered_results:
                    outfile.write("".join(filtered_results))
                    
        if generate_names:
            with open(names_file, 'w') as nf:
                nf.write("TaxID,Family\n")
                for tax_id in sorted(all_tax_ids):
                    nf.write(f"{tax_id},\n")
                
        with open(os.path.join(input_folder, f"kick_stats.csv"), 'w') as outfile2:
            outfile2.write("Kicked Taxa,Most Kicked By,Kicked By Count,Total Kicks Count\n")
            for kicking_taxa, kicked_counter in total_kick_stats.items():
                most_frequently_kicked = kicked_counter.most_common(1)[0]
                total = sum(kicked_counter.values())
                outfile2.write(f"{kicking_taxa},{most_frequently_kicked[0]},{most_frequently_kicked[1]},{total}\n")
                
        with open(os.path.join(input_folder, f"99perc_kicks.txt"), 'w') as outfile:
            for taxa, count in all_taxa_kicks.most_common():
                outfile.write(f"{taxa},{count}\n")
                
    return True