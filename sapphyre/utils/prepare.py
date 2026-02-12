from collections import Counter
from collections.abc import Generator
import os
import re
from itertools import count
from pathlib import Path
from shutil import rmtree
from typing import Any
from tempfile import NamedTemporaryFile, TemporaryDirectory
from multiprocessing.pool import Pool
from isal import igzip as isal_gzip
from tqdm import tqdm

import sapphyre_tools
import wrap_rocks
from msgspec import json
from needletail import NeedletailError

from .timekeeper import KeeperMode, TimeKeeper
from .parsers import parse_fasta
from .core import get_temp_dir, printv

from itertools import islice

SEQUENCE_TEMPLATE = ">{}\n{}\n"
BATCH_SIZE = 500_000


def chunk_iterator(iterable, chunk_size):
    """Yield fixed-size chunks from an iterable.

    Args:
    ----
        iterable (Any): Value for iterable.
        chunk_size (Any): Value for chunk size.
    Returns:
    -------
        Generator: Generator of processed results.
    """
    iterator = iter(iterable)
    while True:
        # Create a "slice" of the next N items
        chunk = list(islice(iterator, chunk_size))
        if not chunk:
            break
        yield chunk


class IndexIter:
    """
    Utilize the itertools count function but with the ability to call the index without incrementing it
    """

    def __init__(self) -> None:
        """Initialize a IndexIter instance.

        Args:
        ----
            None
        Returns:
        -------
            None: None.
        """
        self.counter = count(1)
        self.x = next(self.counter)

    def __next__(self):
        """Return the next item from the iterator.

        Args:
        ----
            None
        Returns:
        -------
            None: None.
        """
        self.x = next(self.counter)


def truncate_taxa(taxa: str, extension=None) -> str:
    """Given a fasta header, checks the end for problematic tails.

    Args:
    ----
        taxa (str): str value for taxa.
        extension (Any): Value for extension.
    Returns:
    -------
        str: Computed result for truncate taxa.
    """

    result = taxa  # .rstrip("_001")
    m = re.search(
        r"(_\d{1,2}\.(?:fa|fq))|(_R\d{1,2}\.(?:fa|fq))|(_I\d{1,2}\.(?:fa|fq))|(_part\d{1,2}\.(?:fa|fq))|(_L00\d{1,2}\.(?:fa|fq))",
        result + extension,
    )

    if m:
        tail_length = m.end() - m.start() - len(extension)
        result = result[0:-tail_length]
    if extension:
        result += extension

    return result


def group_taxa_in_glob(
    globbed: Generator[Path, Any, Any],
) -> dict[str, list[Path]]:
    """Filters and truncates fasta files for processing. Returns a dict of taxa to files.

    Args:
    ----
        globbed (Generator[Path, Any, Any]): Generator[Path, Any, Any] value for globbed.
    Returns:
    -------
        dict[str, list[Path]]: Computed result for group taxa in glob.
    """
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

            suffix_is_file_type = True  # Check for multiple file types eg .fas.fa
            while suffix_is_file_type:
                suffix_is_file_type = False
                for file_type in ALLOWED_FILETYPES:
                    if taxa.endswith(file_type):
                        taxa = taxa[0 : -len(file_type)]
                        suffix_is_file_type = True
                        break
            formatted_taxa = truncate_taxa(taxa, extension=".fa")

            taxa_runs.setdefault(formatted_taxa, [])
            taxa_runs[formatted_taxa].append(f)

    return taxa_runs


def gz_size(fname):
    """Return uncompressed size for `.gz` files or file size otherwise.

    Args:
    ----
        fname (Any): Value for fname.
    Returns:
    -------
        Any: Computed result for gz size.
    """
    if fname.suffix == ".gz":
        with isal_gzip.open(fname, "rb") as f:
            return f.seek(0, whence=2)
    else:
        return fname.stat().st_size


class GenomicProcessor:
    def __init__(
        self,
        minimum_sequence_length: int,
        verbose: int,
        overlap_length,
        rename,
        prepared_output,
        map_mode,
        purge,
    ) -> None:
        """Initialize a GenomicProcessor instance.

        Args:
        ----
            minimum_sequence_length (int): int value for minimum sequence length.
            verbose (int): Verbosity level.
            overlap_length (Any): Value for overlap length.
            rename (Any): Value for rename.
            prepared_output (Any): Value for prepared output.
            map_mode (Any): Value for map mode.
            purge (Any): Value for purge.
        Returns:
        -------
            None: None.
        """
        self.original_coords = {}
        self.n_coords = {}
        self.input_tags = {}
        self.prepared_output = prepared_output
        self.file_index = 0
        self.minimum_sequence_length = minimum_sequence_length
        self.purge = purge
        self.verbose = verbose
        self.overlap_length = overlap_length
        self.rename = rename
        self.map_mode = map_mode
        self.current_count = IndexIter()
        self.this_index = IndexIter()
        self.final = 0

    def process_as_genomic(
        self,
        recipe: list[str],
        recipe_index: IndexIter,
        current_batch: list[str],
        nt_db: wrap_rocks.RocksDB,
        fa_file_path: str,
    ):
        """Process as genomic.

        Args:
        ----
            recipe (list[str]): list[str] value for recipe.
            recipe_index (IndexIter): IndexIter value for recipe index.
            current_batch (list[str]): list[str] value for current batch.
            nt_db (wrap_rocks.RocksDB): wrap_rocks.RocksDB value for nt db.
            fa_file_path (str): Path to fa file.
        Returns:
        -------
            bool: True when the operation succeeds or condition is met; otherwise False.
        """
        CHOMP_LEN = 1494
        KICK_LEN = 1000000

        fa_dud_path = Path(fa_file_path.parent, "duds", fa_file_path.name)

        largest_length = 0

        if not self.map_mode:
            try:
                for _, seq in parse_fasta(fa_file_path, True):
                    this_length = len(seq)
                    if this_length > largest_length:
                        largest_length = this_length

            except NeedletailError as e:
                printv(
                    "Failed to parse {} with error:\n\t{}\n".format(fa_file_path, e),
                    self.verbose,
                    0,
                )
                return False

        # if self.purge:
        #     if largest_length < KICK_LEN:
        #         os.makedirs(fa_dud_path.parent, exist_ok=True)
        #         move(fa_file_path, fa_dud_path)
        #         return False

        for_loop = parse_fasta(fa_file_path, True)

        if self.verbose > 1:
            for_loop = tqdm(for_loop)
        else:
            for_loop = list(for_loop)

        for raw_header, parent_seq in for_loop:
            this_chromosone = False
            this_plasmid = False
            this_mitochondria = False
            if "chromosome:" in raw_header:
                this_chromosone = True
            if "organelle: mitochondrion" in raw_header:
                this_mitochondria = True
            if "organelle: plasmid" in raw_header:
                this_plasmid = True

            if "|" in raw_header:
                delimiter = "|"
            else:
                delimiter = " "

            trimmed_header = raw_header.replace("\t", " ").split(delimiter)[0]
            self.input_tags[trimmed_header] = (
                this_chromosone,
                this_mitochondria,
                this_plasmid,
            )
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
                    current_position += (
                        len(chunk) + 1
                    )  # +1 to account for the 'N' that was removed in the split

            if self.prepared_output is not None:
                self.prepared_output.write(
                    SEQUENCE_TEMPLATE.format(raw_header, parent_seq)
                )

            for start, end in n_sequences:
                seq = parent_seq[start:end]

                for i in range(0, len(seq), CHOMP_LEN - self.overlap_length):
                    this_header = self.this_index.x

                    this_chomp_seq = seq[i : i + CHOMP_LEN]
                    if len(this_chomp_seq) < self.minimum_sequence_length:
                        continue

                    this_child_len = len(this_chomp_seq)
                    self.original_coords[this_header] = (
                        trimmed_header,
                        start + i,
                        start + i + CHOMP_LEN - 1,
                        parent_len,
                        this_child_len - 1,
                    )
                    self.n_coords[this_header] = start, end

                    ##
                    current_batch.append(
                        SEQUENCE_TEMPLATE.format(this_header, this_chomp_seq)
                    )
                    next(self.current_count)

                    if self.current_count.x > BATCH_SIZE:
                        self.final += self.current_count.x
                        self.current_count = IndexIter()
                        next(recipe_index)
                        recipe.append(str(recipe_index.x))

                        nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                        current_batch = []
                    ##

                    if self.prepared_output is not None:
                        self.prepared_output.write(
                            SEQUENCE_TEMPLATE.format(this_header, this_chomp_seq)
                        )
                    next(self.this_index)

        self.file_index += 1
        self.final += self.current_count.x


def process_as_reads(
    components,
    recipe_index,
    prepared_file,
    duplicates,
    minimum_sequence_length,
    recipe,
    nt_db,
    verbose,
):
    """Process as reads.

    Args:
    ----
        components (Any): Value for components.
        recipe_index (Any): Value for recipe index.
        prepared_file (Any): File path for prepared.
        duplicates (Any): Value for duplicates.
        minimum_sequence_length (Any): Value for minimum sequence length.
        recipe (Any): Value for recipe.
        nt_db (Any): Value for nt db.
        verbose (Any): Verbosity level.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    CHUNK_SIZE = 1_000_000

    with (
        TemporaryDirectory(dir=get_temp_dir()) as temp_dir,
        NamedTemporaryFile(dir=temp_dir) as temp_file,
    ):
        printv("Running fast dedupe on sequences...", verbose)
        sapphyre_tools.fast_dedupe(list(map(str, components)), temp_file.name, True, 1)
        source = temp_file.name

        current_batch = []
        current_count = IndexIter()
        final = 0
        dupes = 0

        for chunk in chunk_iterator(parse_fasta(source), CHUNK_SIZE):
            processed_chunk = sapphyre_tools.preprocess_n_chunks(
                chunk, minimum_sequence_length
            )

            for header, seq in processed_chunk:

                this_header, occurences = header.split("|", 1)
                this_dupes = int(occurences) - 1
                duplicates[this_header] = this_dupes
                dupes += this_dupes
                current_batch.append(SEQUENCE_TEMPLATE.format(this_header, seq))
                if prepared_file:
                    prepared_file.write(SEQUENCE_TEMPLATE.format(this_header, seq))
                next(current_count)

                if current_count.x > BATCH_SIZE:
                    final += 1
                    current_count = IndexIter()
                    next(recipe_index)
                    recipe.append(str(recipe_index.x))

                    nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                    current_batch = []

    final = final * BATCH_SIZE

    if current_batch:
        final += len(current_batch)
        next(recipe_index)
        recipe.append(str(recipe_index.x))

        nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
    recipe_data = ",".join(recipe)
    nt_db.put("getall:batches", recipe_data)

    return final, dupes


def looks_like_fastq(path: Path) -> bool:
    """Minimal FASTQ signature check.

    Args:
    ----
        path (Path): Filesystem path.
    Returns:
    -------
        bool: Computed result for looks like fastq.
    """
    try:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as fh:
            l1 = fh.readline()
            l2 = fh.readline()
            l3 = fh.readline()
            l4 = fh.readline()
    except Exception:
        return False

    if not l1 or not l3:
        return False

    return l1.startswith("@") and l3.startswith("+")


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
    processes,
    input_type,
    is_iterate,
    force_overwrite,
):
    """Removes duplicate sequences, renames them and inserts them into the taxa database.

    Args:
    ----
        formatted_taxa_out (Any): Value for formatted taxa out.
        secondary_directory (Any): Value for secondary directory.
        verbose (Any): Verbosity level.
        minimum_sequence_length (Any): Value for minimum sequence length.
        overlap_length (Any): Value for overlap length.
        rename (Any): Value for rename.
        components (Any): Value for components.
        keep_prepared (Any): Boolean flag controlling whether to prepared.
        map_mode (Any): Value for map mode.
        purge (Any): Value for purge.
        gene_finding_mode (Any): Value for gene finding mode.
        processes (Any): Value for processes.
        input_type (Any): Value for input type.
        is_iterate (Any): Boolean flag controlling whether to iterate.
        force_overwrite (Any): Value for force overwrite.
    Returns:
    -------
        None: None.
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
        if is_iterate:
            if not force_overwrite:
                printv(
                    f"Prepared DB already exists from previous iterate run. Continuing without reprocessing. Use -f to force a new db",
                    verbose,
                )
                return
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
        f"Got rocksdb database. Took {time_keeper.lap():.2f}s. Detecting input type",
        verbose,
    )

    recipe = []
    recipe_index = IndexIter()

    original_coords = {}
    n_coords = {}
    input_tags = {}

    this_is_genome = False

    if input_type == "genomic":
        this_is_genome = True

    elif input_type == "detect":

        # --------------------------------------------------
        # SHORT CIRCUIT 1: multiple files => reads
        # --------------------------------------------------
        if len(components) >= 2:
            this_is_genome = False

        # --------------------------------------------------
        # SHORT CIRCUIT 2: single FASTQ file => reads
        # --------------------------------------------------
        elif len(components) == 1 and looks_like_fastq(components[0]):
            this_is_genome = False

        # --------------------------------------------------
        # FALLBACK: full sequence-length scan
        # --------------------------------------------------
        elif not map_mode:
            GENOMIC_SIZE_THRESHOLD = 50000

            for file in components:
                try:
                    for _, seq in parse_fasta(file, True):
                        if len(seq) > GENOMIC_SIZE_THRESHOLD:
                            this_is_genome = True
                            break
                    if this_is_genome:
                        break
                except NeedletailError as e:
                    printv(
                        "Failed to parse {} with error:\n\t{}\n".format(file, e),
                        verbose,
                        0,
                    )

    type_here = "Genomic" if this_is_genome else "Reads"

    printv(
        f"{type_here} input found. Took {time_keeper.lap():.2f}s. Processing sequences.",
        verbose,
    )

    dupes = 0
    if this_is_genome:
        processor = GenomicProcessor(
            minimum_sequence_length,
            verbose,
            overlap_length,
            rename,
            prepared_file,
            map_mode,
            purge,
        )

        current_batch = []
        for file in components:
            processor.process_as_genomic(
                recipe, recipe_index, current_batch, nt_db, file
            )

        if current_batch:
            next(recipe_index)
            recipe.append(str(recipe_index.x))

            nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))

        final = processor.final

        recipe_data = ",".join(recipe)
        nt_db.put("getall:batches", recipe_data)

        original_coords = processor.original_coords
        n_coords = processor.n_coords
        input_tags = processor.input_tags

    else:
        final, dupes = process_as_reads(
            components,
            recipe_index,
            prepared_file,
            duplicates,
            minimum_sequence_length,
            recipe,
            nt_db,
            verbose,
        )

    printv(
        f"Done! Elapsed time {time_keeper.differential():.2f}s. Took {time_keeper.lap():.2f}s. Inserting sequences into database.",
        verbose,
    )

    if prepared_file:
        del prepared_file

    nt_db.put("get:isgenome", str(this_is_genome))
    if this_is_genome:
        with open(genomic_flag, "w") as f:
            f.write('{"is_genome": true}')

    if this_is_genome:
        printv(
            f"Inserted {final} sequences. Took {time_keeper.lap():.2f}s.",
            verbose,
        )
    else:
        printv(
            f"Inserted {final} sequences. Found {dupes} duplicates. Took {time_keeper.lap():.2f}s.",
            verbose,
        )

    # Store the original positions
    if original_coords:
        nt_db.put_bytes(
            "getall:original_inputs", json.encode([str(i) for i in components])
        )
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


def _prepare_taxa_job(job):
    """Prepare taxa job.

    Args:
    ----
        job (Any): Value for job.
    Returns:
    -------
        None: None.
    """
    (
        formatted_taxa_out,
        components,
        secondary_directory,
        verbose,
        minimum_sequence_length,
        overlap_length,
        rename,
        keep_prepared,
        map_mode,
        purge,
        gene_finding_mode,
        processes,
        input_type,
        is_iterate,
        force_overwrite,
    ) = job
    map_taxa_runs(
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
        processes,
        input_type,
        is_iterate,
        force_overwrite,
    )


def main(args):
    """Run the prepare entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    print(args)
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

    jobs = []
    for formatted_taxa_out, components in taxa_runs.items():
        components = [i for i in components]  # if gz_size(i) > 0]
        if not components:
            printv(f"Skipping {formatted_taxa_out} due to empty files.", args.verbose)
            continue
        jobs.append(
            (
                formatted_taxa_out,
                components,
                secondary_directory,
                args.verbose,
                minimum_sequence_length,
                args.overlap_length,
                not args.no_rename,
                args.keep_prepared,
                args.gene_finding_mode in {"map", "mapmulti"},
                args.purge,
                args.gene_finding_mode,
                args.processes,
                args.input_type,
                args.orthoset_input == "iterate",
                args.force,
            )
        )

    if args.processes > 1 and len(jobs) > 1:
        pool_size = min(args.processes, len(jobs))
        printv(
            f"Preparing {len(jobs)} taxa in parallel using {pool_size} processes.",
            args.verbose,
        )
        with Pool(pool_size) as pool:
            pool.map(_prepare_taxa_job, jobs)
    else:
        for job in jobs:
            _prepare_taxa_job(job)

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
