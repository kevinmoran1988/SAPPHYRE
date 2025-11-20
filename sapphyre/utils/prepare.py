from collections import Counter, defaultdict
from collections.abc import Generator
from multiprocessing import Pool
import os
import re
from itertools import count
from pathlib import Path
from shutil import move, rmtree
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from typing import Any
from isal import igzip as isal_gzip
from tqdm import tqdm

import wrap_rocks
from msgspec import json
from needletail import NeedletailError

from .timekeeper import KeeperMode, TimeKeeper
from .parsers import parse_fasta
from .core import get_temp_dir, printv


class IndexIter:
    """
    Utilize the itertools count function but with the ability to call the index without incrementing it
    """

    def __init__(self) -> None:
        self.counter = count(1)
        self.x = next(self.counter)

    def __next__(self):
        self.x = next(self.counter)
        
MERGE_SPLIT_RE = re.compile(r'_(?:un)?merged', re.IGNORECASE)

def normalize_taxa_name(taxa: str) -> str:
    """
    Normalize taxa name for grouping:
    - Drop trailing `_filtered`
    - Strip anything starting at `_merged` or `_unmerged`
      so merged + unmerged files from the same sample cluster together.
    """
    # Drop a simple `_filtered` suffix if present
    if taxa.endswith("_filtered"):
        taxa = taxa[: -len("_filtered")]

    # Cut off at `_merged` or `_unmerged` (and anything after)
    m = MERGE_SPLIT_RE.search(taxa)
    if m:
        taxa = taxa[: m.start()]

    return taxa


def truncate_taxa(taxa: str, extension=None) -> str:
    """Given a fasta header, checks the end for problematic tails.
    If found, truncates the string.
    Returns the string + suffix to check for name matches.
    """

    result = taxa#.rstrip("_001")
    m = re.search(r"(_\d{1,2}.fa)|(_R\d{1,2}.fa)|(_I\d{1,2}.fa)|(_part\d{1,2}.fa)|(_L00\d{1,2}.fa)", result + extension)

    if m:
        tail_length = m.end() - m.start() - len(extension)
        result = result[0:-tail_length]
    if extension:
        result += extension

    return result


def group_taxa_in_glob(
    globbed: Generator[Path, Any, Any],
) -> dict[str, list[Path]]:
    """Filters and truncates fasta files for processing. Returns a dict of taxa to files."""
    ALLOWED_FILETYPES_NORMAL = [
        ".fa",
        ".fna",
        ".fas",
        ".fasta",
        ".fq",
        ".fastq",
        ".fq",
        ".fsa_nt",
    ]
    ALLOWED_FILETYPES_GZ = [f"{ft}.gz" for ft in ALLOWED_FILETYPES_NORMAL]

    ALLOWED_FILETYPES = ALLOWED_FILETYPES_NORMAL + ALLOWED_FILETYPES_GZ
    taxa_runs = {}

    for f in globbed:
        file_is_file = f.is_file()

        file_name = f.name
        file_suffix_allowed = any(suff in file_name for suff in ALLOWED_FILETYPES)

        if file_is_file and file_suffix_allowed:
            taxa = f.stem
            
            suffix_is_file_type = True
            while suffix_is_file_type:
                suffix_is_file_type = False
                for file_type in ALLOWED_FILETYPES:
                    if taxa.endswith(file_type):
                        taxa = taxa[0:-len(file_type)]
                        suffix_is_file_type = True
                        break

            # NEW: normalize before truncation
            taxa = normalize_taxa_name(taxa)

            formatted_taxa = truncate_taxa(taxa, extension=".fa")


            taxa_runs.setdefault(formatted_taxa, [])
            taxa_runs[formatted_taxa].append(f)

    return taxa_runs


def gz_size(fname):
    if fname.suffix == ".gz":
        with isal_gzip.open(fname, 'rb') as f:
            return f.seek(0, whence=2)
    else:
        return fname.stat().st_size


class SequenceCleaner:
    def __init__(self, overlap_length:int, minimum_sequence_length: int, verbose: int, rename: bool, map_mode: bool, purge: bool, gfm: bool) -> None:
        self.overlap_length = overlap_length
        self.minimum_sequence_length = minimum_sequence_length
        self.verbose = verbose
        self.rename = rename
        self.map_mode = map_mode
        self.purge = purge
        self.gfm = gfm
        self.file_index = 0
        self.is_genome = False
        
    def check_genome(self, fa_file_path: Path):
        CHOMP_BEGIN = 50000
        
        if not self.is_genome and not self.map_mode:
            try:
                for _, seq in parse_fasta(fa_file_path, True):
                    this_length = len(seq)
                    if not self.is_genome and this_length > CHOMP_BEGIN:
                        self.is_genome = True
                        break
                            
            except NeedletailError as e:
                printv("Failed to parse {} with error:\n\t{}\n".format(fa_file_path, e), self.verbose, 0)
                return False
        
        
    def __call__(self, fa_file_path: Path, fa_dud_path: Path):
        this_index = IndexIter()
        out_tuples = []
        
        CHOMP_LEN = 747
        KICK_LEN = 1000000

        largest_length = 0
        
        if self.purge:
            try:
                for _, seq in parse_fasta(fa_file_path, True):
                    this_length = len(seq)
                    if this_length > largest_length:
                        largest_length = this_length
                    if largest_length >= KICK_LEN:
                        break  
            except NeedletailError as e:
                printv("Failed to parse {} with error:\n\t{}\n".format(fa_file_path, e), self.verbose, 0)
                return False
            
        if self.purge:
            if largest_length < KICK_LEN:
                os.makedirs(fa_dud_path.parent, exist_ok=True)
                move(fa_file_path, fa_dud_path)
                return False 

        for_loop = enumerate(parse_fasta(fa_file_path, True))
        
        if self.verbose > 1:
            for_loop = tqdm(for_loop)
        else:
            for_loop = list(for_loop)

        for line_index, (raw_header, parent_seq) in for_loop:
            raw_header = raw_header.replace(" ", "U+0020")
            if self.is_genome:
                this_chromosone = False
                this_plasmid = False
                this_mitochondria = False
                if "chromosome:" in raw_header:
                    this_chromosone = True
                if "organelle: mitochondrion" in raw_header:
                    this_mitochondria = True
                if "organelle: plasmid" in raw_header:
                    this_plasmid = True
                
            if '|' in raw_header:
                delimiter = '|'
            else:
                delimiter = ' '
                    
            trimmed_header = raw_header.replace("\t","U+0020").split(delimiter)[0]

            if len(parent_seq) < self.minimum_sequence_length:
                continue


            parent_len = len(parent_seq)
            

            current_position = 0
            n_sequences = []
            if self.map_mode or "N" not in parent_seq:
                n_sequences.append((0, len(parent_seq)))
            else:
                # Split the parent sequence by 'N' and process each chunk
                for chunk in parent_seq.split("N"):
                    if len(chunk) >= self.minimum_sequence_length:
                        start_position = current_position
                        end_position = current_position + len(chunk)
                        n_sequences.append((start_position, end_position))
                    # Update the current position to account for the length of this chunk and the skipped 'N's
                    current_position += len(chunk) + 1  # +1 to account for the 'N' that was removed in the split

            individual_index = IndexIter()
            append_index_template = "{}_{}"
            
            for start, end in n_sequences:
                seq = parent_seq[start:end]
                
                initial_size = 0
                if not self.is_genome:
                    initial_size = int(trimmed_header.rsplit("=")[-1].split(" ")[0])
                
                if self.rename:
                    header = this_index.x
                else:
                    header = trimmed_header.split(" ")[0]

                if self.map_mode or not self.is_genome:
                    this_header = f"{header};prefilter_dupes={initial_size}"
                    if not self.rename and len(n_sequences) > 1:
                        this_header = append_index_template.format(header, individual_index)
                        next(individual_index)

                    this_child_len = len(seq)
                    if self.gfm != "normal":
                        this_header = f"{this_header};prefilter_dupes={initial_size};original={raw_header};start={start};end={end-1};nstart={start};nend={end-1};parent_len={parent_len};child_len={this_child_len - 1}"
                    
                    out_tuples.append((this_index.x, this_header, seq))
                    
                    # if self.prepared_output is not None:
                    #     self.prepared_output.write(sequence_template.format(this_header, seq))
                    next(this_index)
                else:
                    individual_index = IndexIter()
                    for i in range(0, len(seq), CHOMP_LEN - self.overlap_length):
                        if self.rename:
                            this_header = this_index.x
                        else:
                            this_header = append_index_template.format(header, individual_index.x)
                            next(individual_index)
                            
                        this_chomp_seq = seq[i:i+CHOMP_LEN] 
                        if len(this_chomp_seq) < self.minimum_sequence_length:
                            continue
                        
                        this_child_len = len(this_chomp_seq)
                        
                        this_header = f"{this_header};prefilter_dupes={initial_size};original={trimmed_header};start={start+i};end={start+i+CHOMP_LEN-1};nstart={start};nend={end-1};parent_len={parent_len};child_len={this_child_len - 1};chromosome={this_chromosone};plasmid={this_plasmid};mitochondria={this_mitochondria}"
                    
                        out_tuples.append((this_index.x, this_header, this_chomp_seq))
                        
                        # if self.prepared_output is not None:
                        #     self.prepared_output.write(sequence_template.format(this_header, this_chomp_seq))
                        next(this_index)

        self.file_index += 1

        return out_tuples, this_index.x - 1, self.is_genome


def index_add(tuples, from_index, has_data):
    for i, header, seq in tuples:
        i + from_index
        if has_data:
            yield f">id={i+from_index};" + header.split(";",1)[1] + "\n" + seq + "\n"
        else:
            yield f">id={i+from_index}\n{seq}\n"
        
def to_lines(tuples):
    for _, header, seq in tuples:
        yield f">id={header}\n{seq}\n"
     
def prefilter_from_label(label: str) -> int:
    m = re.search(r'prefilter_dupes=(\d+)', label)
    return int(m.group(1)) if m else 0   

def dupe_inheritance_dict(uc_path: str):
    inherited = defaultdict(int)  # centroid -> sum(prefilter_dupes)
    with open(uc_path, 'r', encoding='utf-8') as f:
        for line in f:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            t = parts[0]
            if t == 'H':
                query, target = parts[8], parts[9]
                target = target.split(";",1)[0]  # Remove any extra info after ;
                inherited[target] += prefilter_from_label(query) - 1

    # Build final dict with inherited minus postfilter
    return inherited


def run_vsearch_merge(r1, r2, merged_out, unmerged_r1_out, unmerged_r2_out, min_overlap, max_diffs, log_out=None):
    """Run vsearch to merge paired-end reads, keeping unmerged R1/R2."""
    cmd = [
        "vsearch",
        "--fastq_mergepairs", r1,
        "--reverse", r2,
        "--fastq_minovlen", str(min_overlap),
        "--fastq_maxdiffs", str(max_diffs),
        "--fastqout", merged_out,
        "--fastqout_notmerged_fwd", unmerged_r1_out,
        "--fastqout_notmerged_rev", unmerged_r2_out,
    ]

    # Optional: capture stats + header into a log file
    if log_out is not None:
        cmd += ["--log", log_out]

    # print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def run_vsearch_filter(fastq_in, fastq_out, max_expected_errors, min_length, max_ns):
    """Run vsearch to quality-filter reads."""
    cmd = [
        "vsearch",
        "--fastq_filter", fastq_in,
        "--fastq_maxee", str(max_expected_errors),
        "--fastq_minlen", str(min_length),
        "--fastq_maxns", str(max_ns),
        "--fastqout", fastq_out,
    ]
    # print("Running:", " ".join(cmd))
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)




def map_taxa_runs(
    formatted_taxa_out,
    secondary_directory,
    verbose,
    minimum_sequence_length,
    overlap_length,
    rename,
    components,
    keep_prepared,
    map_mode,
    purge,
    gene_finding_mode,
    vsearch_args,
):
    """
    Removes duplicate sequences, renames them and inserts them into the taxa database.
    """
    ROCKSDB_FOLDER_NAME = "rocksdb"
    SEQUENCES_FOLDER_NAME = "sequences"
    NT_DB_NAME = "nt"

    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    printv(f"Preparing: {formatted_taxa_out}", verbose)

    taxa_destination_directory = secondary_directory.joinpath(formatted_taxa_out)

    rocksdb_path = taxa_destination_directory.joinpath(ROCKSDB_FOLDER_NAME)
    
    genomic_flag = rocksdb_path.joinpath("genomic.json")
    
    sequences_folder = rocksdb_path.joinpath(SEQUENCES_FOLDER_NAME)
    nt_db_path = sequences_folder.joinpath(NT_DB_NAME)

    if rocksdb_path.exists():
        printv("Clearing old database", verbose)
        rmtree(rocksdb_path)

    printv("Creating rocksdb database", verbose)
    rocksdb_path.mkdir(parents=True, exist_ok=True)
    taxa_destination_directory.mkdir(parents=True, exist_ok=True)

    nt_db = wrap_rocks.RocksDB(str(nt_db_path))
    prepared_file_destination = taxa_destination_directory.joinpath(formatted_taxa_out)
    prepared_file = None
    if keep_prepared:
        prepared_file = prepared_file_destination.open("w")

    duplicates = Counter()

    printv(
        f"Got rocksdb database. Took {time_keeper.lap():.2f}s. Running initial deduplication.",
        verbose,
    )
    
    recipe = []
    recipe_index = IndexIter()
    final = IndexIter()

    current_count = IndexIter()
    current_batch = []
    
    cleaner = SequenceCleaner(
        overlap_length,
        minimum_sequence_length,
        verbose,
        rename,
        map_mode,
        purge,
        gene_finding_mode,
    )
    
    for fa_file_path in components:
        if not cleaner.is_genome:
            cleaner.check_genome(fa_file_path)
    
    this_is_genome = cleaner.is_genome
    
    temp_vsearch_dir = None

    if not this_is_genome:
        if vsearch_args is not None and len(components) == 2:
            temp_vsearch_dir = TemporaryDirectory(dir=get_temp_dir())
            temp_dir = temp_vsearch_dir.name
            # Merge filter step
            merged_temp = Path(temp_dir).joinpath("merged.fastq")
            unmerged_r1_temp = Path(temp_dir).joinpath("unmerged_r1.fastq")
            unmerged_r2_temp = Path(temp_dir).joinpath("unmerged_r2.fastq")
            print("Merging reads with vsearch")
            run_vsearch_merge(
                str(components[0]),
                str(components[1]),
                str(merged_temp),
                str(unmerged_r1_temp),
                str(unmerged_r2_temp),
                vsearch_args['min_overlap'],
                vsearch_args['max_diff'],
            )
            # Filter merged reads
            print("Filtering merged reads")
            run_vsearch_filter(
                str(merged_temp),
                str(merged_temp) + ".filtered",
                vsearch_args['max_expected_errors'],
                vsearch_args['min_length'],
                vsearch_args['max_n'],
            )
            # Filter unmerged R1 reads
            print("Filtering unmerged R1 reads")
            run_vsearch_filter(
                str(unmerged_r1_temp),
                str(unmerged_r1_temp) + ".filtered",
                vsearch_args['max_expected_errors'],
                vsearch_args['min_length'],
                vsearch_args['max_n'],
            )
            # Filter unmerged R2 reads
            print("Filtering unmerged R2 reads")
            run_vsearch_filter(
                str(unmerged_r2_temp),
                str(unmerged_r2_temp) + ".filtered",
                vsearch_args['max_expected_errors'],
                vsearch_args['min_length'],
                vsearch_args['max_n'],
            )
            
            components = [Path(str(merged_temp) + ".filtered"), Path(str(unmerged_r1_temp) + ".filtered"), Path(str(unmerged_r2_temp) + ".filtered")]

    fail = False
    this_index = []
    has_data = False
    
    with TemporaryDirectory(dir=get_temp_dir()) as temp_dir, NamedTemporaryFile(
            dir=temp_dir
        ) as temp_file, NamedTemporaryFile(
            dir=temp_dir
        ) as temp_pass_file, NamedTemporaryFile(
            dir=temp_dir
        ) as temp_uc_file, open(
            temp_file.name, "w"
        ) as this_fp:
    # with open("temp.fa", "w") as this_fp:
        # File path and dud file path if it happens to fail purge
        
        temp_files_for_initial_dedup = [NamedTemporaryFile(dir=temp_dir) for _ in components]
        if not this_is_genome:
            for i, fa_file_path in enumerate(components):
                os.system(f"vsearch --fastx_uniques {fa_file_path} --fastaout {temp_files_for_initial_dedup[i].name} --strand both --sizeout")

        printv(
            f"Initial dereplication complete. Took {time_keeper.lap():.2f}s. Renaming sequences.",
            verbose,
        )
        

        arguments = [(temp_files_for_initial_dedup[i].name, Path(fa_file_path.parent, "duds", fa_file_path.name)) for i, fa_file_path in enumerate(components)]

        with Pool() as pool:
            x = pool.starmap(cleaner, arguments)
            
        for temp_f in temp_files_for_initial_dedup:
            temp_f.close()
            
        for i, (out_lines, last_index, is_genome) in enumerate(x):
            if out_lines:
                has_data = has_data or ";" in str(out_lines[0][1])
                this_is_genome = this_is_genome or is_genome
                if i == 0:
                    this_fp.writelines(to_lines(out_lines))
                    this_index.append(last_index)
                else:
                    if out_lines:
                        this_fp.writelines(index_add(out_lines, sum(this_index), has_data))
                        this_index.append(last_index)

        printv(
            f"Sequences renamed. Took {time_keeper.lap():.2f}s. Running deduplication.",
            verbose,
        )

        if this_index and not this_is_genome:
            os.system(f"vsearch --fastx_uniques {this_fp.name} --fastaout {temp_pass_file.name} --strand both --sizeout --uc {temp_uc_file.name}")


        if fail:
            if os.path.exists(taxa_destination_directory):
                rmtree(taxa_destination_directory)
            return
        # original_coords = deduper.original_coords
        
        printv(
            f"Done! Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Inserting sequences into database.",
            verbose,
        )

        
        original_coords = {}
        n_coords = {}
        input_tags = {}
        
        inheritance_dict = dupe_inheritance_dict(temp_uc_file.name)
        
        sequence_template = ">{}\n{}\n"
        dupes = 0
        source = temp_file.name if this_is_genome else temp_pass_file.name  #TODO do this better instead of writing and reading
        if this_index:
            for header, seq in parse_fasta(source, True):
                if prepared_file is not None:
                    prepared_file.write(sequence_template.format(header, seq))

                fields = {kv.split('=')[0]: kv.split('=')[1] for kv in header.split(";") if '=' in kv}
                
                this_id = int(fields["id"])
                id_header = "id={}".format(this_id) # TODO this better
                
                this_dupes = (int(fields.get("size", 1)) - 1) + (int(fields.get("prefilter_dupes", 0)) - 1) + inheritance_dict[id_header]
                if this_dupes > 0:
                    dupes += this_dupes
                    duplicates[this_id] = this_dupes

                if "parent_len" in fields and "original" in fields:
                    original_coords[this_id] = (fields.get("original").replace("U+0020", " ").split(" ")[0], int(fields.get("start")), int(fields.get("end")), int(fields.get("parent_len")), int(fields.get("child_len")))
                    n_coords[this_id] = (int(fields.get("nstart")), int(fields.get("nend")))
                    
                if "chromosome" in fields:
                    input_tags[this_id] = (bool(fields.get("chromosome") == "True"), bool(fields.get("plasmid") == "True"), bool(fields.get("mitochondria") == "True"))

                next(final)
                current_batch.append(sequence_template.format(this_id, seq))
                next(current_count)

                if current_count.x > 500000:
                    current_count = IndexIter()
                    next(recipe_index)
                    recipe.append(str(recipe_index.x))

                    nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                    current_batch = []
                    
            if current_batch:
                next(recipe_index)
                recipe.append(str(recipe_index.x))

                nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                
            recipe_data = ",".join(recipe)
            nt_db.put("getall:batches", recipe_data)
            
    if prepared_file is not None:
        prepared_file.close()
        
    if temp_vsearch_dir is not None:
        temp_vsearch_dir.cleanup()
    
    nt_db.put("get:isgenome", str(this_is_genome))
    if this_is_genome:
        with open(genomic_flag, "w") as f:
            f.write('{"is_genome": true}')

    printv(
        f"Inserted {final.x} sequences. Found {dupes} duplicates. Took {time_keeper.lap():.2f}s.",
        verbose,
    )

    # Store the original positions
    if original_coords:
        nt_db.put_bytes("getall:original_inputs", json.encode([str(i) for i in components]))
        nt_db.put_bytes("getall:original_coords", json.encode(original_coords))
        nt_db.put_bytes("getall:input_tags", json.encode(input_tags))
        nt_db.put_bytes("getall:n_coords", json.encode(n_coords))

    # Store the count of dupes in the database
    nt_db.put_bytes("getall:dupes", json.encode(duplicates))
    nt_db.flush()
    printv(
        f"Done! {formatted_taxa_out} took {time_keeper.differential():.2f}s overall.",
        verbose,
    )


def main(args):
    input_path = Path(args.INPUT)

    if not input_path.exists():
        printv("ERROR: An existing directory must be provided.", args.verbose, 0)
        return False

    minimum_sequence_length = args.minimum_sequence_length

    core_directory = Path(args.out).joinpath(input_path.parts[-1])
    secondary_directory = Path(os.getcwd()).joinpath(core_directory)

    # Create necessary directories
    printv("Creating directories", args.verbose)
    secondary_directory.mkdir(parents=True, exist_ok=True)

    global_time_keeper = TimeKeeper(KeeperMode.DIRECT)

    globbed = list(input_path.glob("*"))
    globbed.sort()
    taxa_runs = group_taxa_in_glob(globbed)

    vsearch_args = None

    if args.vsearch_merge_filter:
        vsearch_args = {
            "min_overlap": args.vsearch_min_overlap,
            "max_diff": args.vsearch_max_diff,
            "max_expected_errors": args.vsearch_max_expected_errors,
            "min_length": args.vsearch_min_length,
            "max_n": args.vsearch_max_n,
        }

    for formatted_taxa_out, components in taxa_runs.items():
        components = [i for i in components if gz_size(i) > 0]
        if not components:
            printv(f"Skipping {formatted_taxa_out} due to empty files.", args.verbose)
            continue
        map_taxa_runs(
            formatted_taxa_out,
            secondary_directory,
            args.verbose,
            minimum_sequence_length,
            args.overlap_length,
            not args.no_rename,
            components,
            args.keep_prepared,
            args.gene_finding_mode in {"map", "mapmulti"},
            args.purge,
            args.gene_finding_mode,
            vsearch_args,
        )

    printv(
        f"Finished! Took {global_time_keeper.differential():.2f}s overall.",
        args.verbose,
        0,
    )

    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Prepare"
    raise Exception(
        msg,
    )
