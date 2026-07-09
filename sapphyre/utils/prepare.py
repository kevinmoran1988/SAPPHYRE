import re
from collections import Counter
from collections.abc import Generator
from dataclasses import dataclass
from itertools import islice
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory

import sapphyre_tools
import wrap_rocks
from isal import igzip as isal_gzip
from msgspec import json
from needletail import NeedletailError
from tqdm import tqdm

from .core import get_temp_dir, printv
from .parsers import parse_fasta
from .timekeeper import KeeperMode, TimeKeeper

SEQUENCE_TEMPLATE = ">{}\n{}\n"
BATCH_SIZE = 500_000

ALLOWED_FILETYPES_NORMAL = [
    ".fa",
    ".fna",
    ".fas",
    ".fasta",
    ".fq",
    ".fastq",
    ".fsa_nt",
]
ALLOWED_FILETYPES_GZ = [f"{ft}.gz" for ft in ALLOWED_FILETYPES_NORMAL]
ALLOWED_FILETYPES = ALLOWED_FILETYPES_NORMAL + ALLOWED_FILETYPES_GZ

_TRUNCATE_TAXA_RE = re.compile(
    r"_(?:\d{1,2}|R\d{1,2}|I\d{1,2}|part\d{1,2}|L00\d{1,2})\.(?:fa|fq)"
)

# Residues accepted in a stored nucleotide sequence: the four bases, U, N, and
# the IUPAC ambiguity codes, in either case. Anything else -- most often a "|"
# leaking in from a malformed input assembly -- would be stored verbatim and
# later abort bathsearch with an opaque "illegal character" parse error against
# a temp file. We reject it here at ingestion, where the offending scaffold and
# offset can be named.
_VALID_NT_CHARS = "ACGTUNRYSWKMBDHVacgtunryswkmbdhv"
_STRIP_VALID_NT = str.maketrans("", "", _VALID_NT_CHARS)


def check_nt_residues(name, seq):
    """Raise ValueError if seq holds a character bathsearch rejects as illegal.

    ``name`` identifies the source record (scaffold or read header) so the
    error points at the offending input rather than a downstream temp file.
    """
    illegal = seq.translate(_STRIP_VALID_NT)
    if not illegal:
        return
    pos = seq.index(illegal[0])
    offending = sorted(set(illegal))
    preview = seq[max(0, pos - 20) : pos + 21]
    raise ValueError(
        f"{name}: nucleotide sequence contains character(s) {offending} that "
        f"are not valid IUPAC nucleotide codes and would make bathsearch fail. "
        f"First at offset {pos} of {len(seq)}: ...{preview}... Check the input "
        f"file for non-sequence data (e.g. a stray '|') on this record."
    )


def chunk_iterator(iterable, chunk_size):
    """Yield fixed-size chunks from an iterable."""
    iterator = iter(iterable)
    while True:
        chunk = list(islice(iterator, chunk_size))
        if not chunk:
            break
        yield chunk


class Counter1:
    """Simple 1-based mutable counter."""

    __slots__ = ("x",)

    def __init__(self) -> None:
        self.x = 1

    def increment(self) -> int:
        self.x += 1
        return self.x

    def reset(self) -> None:
        self.x = 1


def truncate_taxa(taxa: str, extension: str = "") -> str:
    """Given a fasta header, checks the end for problematic tails."""
    result = taxa
    m = _TRUNCATE_TAXA_RE.search(result + extension)

    if m:
        tail_length = m.end() - m.start() - len(extension)
        result = result[:-tail_length]
    if extension:
        result += extension

    return result


def group_taxa_in_glob(
    globbed: Generator[Path, None, None],
) -> dict[str, list[Path]]:
    """Filters and truncates fasta files for processing. Returns a dict of taxa to files."""
    taxa_runs: dict[str, list[Path]] = {}

    for f in globbed:
        if not f.is_file():
            continue

        file_name = f.name
        if not any(suff in file_name for suff in ALLOWED_FILETYPES):
            continue

        taxa = f.stem

        # Strip stacked extensions e.g. .fas.fa
        stripped = True
        while stripped:
            stripped = False
            for file_type in ALLOWED_FILETYPES:
                if taxa.endswith(file_type):
                    taxa = taxa[: -len(file_type)]
                    stripped = True
                    break

        formatted_taxa = truncate_taxa(taxa, extension=".fa")
        taxa_runs.setdefault(formatted_taxa, []).append(f)

    return taxa_runs




class GenomicProcessor:
    def __init__(
        self,
        minimum_sequence_length: int,
        verbose: int,
        overlap_length: int,
        rename: bool,
        prepared_output,
        map_mode: bool,
    ) -> None:
        self.original_coords: dict = {}
        self.n_coords: dict = {}
        self.input_tags: dict = {}
        self.parent_sequences: dict[str, str] = {}
        self.prepared_output = prepared_output
        self.minimum_sequence_length = minimum_sequence_length
        self.verbose = verbose
        self.overlap_length = overlap_length
        self.rename = rename
        self.map_mode = map_mode
        self.current_count = Counter1()
        self.this_index = Counter1()
        self.final = 0

    def process_as_genomic(
        self,
        recipe: list[str],
        recipe_index: Counter1,
        current_batch: list[str],
        nt_db: wrap_rocks.RocksDB,
        fa_file_path: Path,
    ) -> bool:
        """Process a single genomic FASTA file into chomped, indexed batches."""
        CHOMP_LEN = 1494

        if not self.map_mode:
            try:
                # Validate the file is parseable before doing real work.
                for _ in parse_fasta(fa_file_path, True):
                    pass
            except NeedletailError as e:
                printv(
                    f"Failed to parse {fa_file_path} with error:\n\t{e}\n",
                    self.verbose,
                    0,
                )
                return False

        for_loop = parse_fasta(fa_file_path, True)

        if self.verbose > 1:
            for_loop = tqdm(for_loop)
        else:
            for_loop = list(for_loop)

        for raw_header, parent_seq in for_loop:
            this_chromosome = "chromosome:" in raw_header
            this_mitochondria = "organelle: mitochondrion" in raw_header
            this_plasmid = "organelle: plasmid" in raw_header

            delimiter = "|" if "|" in raw_header else " "

            trimmed_header = raw_header.replace("\t", " ").split(delimiter)[0]
            check_nt_residues(trimmed_header, parent_seq)
            self.input_tags[trimmed_header] = (
                this_chromosome,
                this_mitochondria,
                this_plasmid,
            )
            if trimmed_header in self.parent_sequences:
                raise ValueError(
                    f"Duplicate scaffold name '{trimmed_header}' found in "
                    f"{fa_file_path}. Cannot store parent sequences with "
                    f"colliding names."
                )
            self.parent_sequences[trimmed_header] = parent_seq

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
                    # +1 to account for the 'N' removed by split
                    current_position += len(chunk) + 1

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

                    current_batch.append(
                        SEQUENCE_TEMPLATE.format(this_header, this_chomp_seq)
                    )
                    self.current_count.increment()

                    if self.current_count.x > BATCH_SIZE:
                        self.final += self.current_count.x - 1  # count is 1-based
                        self.current_count.reset()
                        recipe_index.increment()
                        recipe.append(str(recipe_index.x))

                        nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                        current_batch.clear()

                    if self.prepared_output is not None:
                        self.prepared_output.write(
                            SEQUENCE_TEMPLATE.format(this_header, this_chomp_seq)
                        )
                    self.this_index.increment()

        # current_count.x is 1-based, so x-1 is the number of items in the
        # unflushed remainder of the current batch.
        self.final += self.current_count.x - 1

        return True


def process_as_reads(
    components,
    recipe_index: Counter1,
    prepared_file,
    duplicates: Counter,
    minimum_sequence_length: int,
    recipe: list[str],
    nt_db: wrap_rocks.RocksDB,
    verbose: int,
) -> tuple[int, int]:
    """Deduplicate reads and insert into the database in batches."""
    CHUNK_SIZE = 1_000_000

    with (
        TemporaryDirectory(dir=get_temp_dir()) as temp_dir,
        NamedTemporaryFile(dir=temp_dir) as temp_file,
    ):
        printv("Running fast dedupe on sequences...", verbose)
        sapphyre_tools.fast_dedupe(list(map(str, components)), temp_file.name, True, 1)
        source = temp_file.name

        current_batch: list[str] = []
        current_count = Counter1()
        final = 0
        dupes = 0

        for chunk in chunk_iterator(parse_fasta(source), CHUNK_SIZE):
            processed_chunk = sapphyre_tools.preprocess_n_chunks(
                chunk, minimum_sequence_length
            )

            for header, seq in processed_chunk:
                this_header, occurrences = header.split("|", 1)
                check_nt_residues(this_header, seq)
                this_dupes = int(occurrences) - 1
                duplicates[this_header] = this_dupes
                dupes += this_dupes
                current_batch.append(SEQUENCE_TEMPLATE.format(this_header, seq))
                if prepared_file:
                    prepared_file.write(SEQUENCE_TEMPLATE.format(this_header, seq))
                current_count.increment()

                if current_count.x > BATCH_SIZE:
                    final += current_count.x - 1  # 1-based counter
                    current_count.reset()
                    recipe_index.increment()
                    recipe.append(str(recipe_index.x))

                    nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
                    current_batch = []

    if current_batch:
        final += len(current_batch)
        recipe_index.increment()
        recipe.append(str(recipe_index.x))

        nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))
    recipe_data = ",".join(recipe)
    nt_db.put("getall:batches", recipe_data)

    return final, dupes


def looks_like_fastq(path: Path) -> bool:
    """Minimal FASTQ signature check."""
    try:
        opener = isal_gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as fh:
            l1 = fh.readline()
            _l2 = fh.readline()
            l3 = fh.readline()
            _l4 = fh.readline()
    except (OSError, UnicodeDecodeError):
        return False

    if not l1 or not l3:
        return False

    return l1.startswith("@") and l3.startswith("+")


@dataclass
class PrepareTaxaJob:
    """Holds all parameters needed to prepare a single taxa run."""

    formatted_taxa_out: str
    components: list[Path]
    secondary_directory: Path
    verbose: int
    minimum_sequence_length: int
    overlap_length: int
    rename: bool
    keep_prepared: bool
    map_mode: bool
    purge: bool
    gene_finding_mode: str
    processes: int
    input_type: str
    force_overwrite: bool


def map_taxa_runs(job: PrepareTaxaJob) -> None:
    """Removes duplicate sequences, renames them and inserts them into the taxa database."""
    SEQUENCES_FOLDER_NAME = "sequences"
    NT_DB_NAME = "nt"

    time_keeper = TimeKeeper(KeeperMode.DIRECT)

    printv(f"Preparing: {job.formatted_taxa_out}", job.verbose)

    taxa_destination_directory = job.secondary_directory / job.formatted_taxa_out
    sequences_folder = taxa_destination_directory / SEQUENCES_FOLDER_NAME
    genomic_flag = sequences_folder / "genomic.json"
    nt_db_path = sequences_folder / NT_DB_NAME

    if sequences_folder.exists():
        if not job.force_overwrite:
            printv(
                f"Sequences DB already exists at {sequences_folder}. "
                "Skipping prepare. Use -ovw to force a rebuild.",
                job.verbose,
                0,
            )
            return
        printv("Clearing old database", job.verbose)
        rmtree(sequences_folder)

    printv("Creating sequences database", job.verbose)
    sequences_folder.mkdir(parents=True, exist_ok=True)
    taxa_destination_directory.mkdir(parents=True, exist_ok=True)

    nt_db = wrap_rocks.RocksDB(str(nt_db_path))
    prepared_file_destination = taxa_destination_directory / job.formatted_taxa_out
    prepared_file = None
    if job.keep_prepared:
        prepared_file = prepared_file_destination.open("w")

    duplicates = Counter()

    printv(
        f"Got rocksdb database. Took {time_keeper.lap():.2f}s. Detecting input type",
        job.verbose,
    )

    recipe: list[str] = []
    recipe_index = Counter1()

    original_coords: dict = {}
    n_coords: dict = {}
    input_tags: dict = {}

    this_is_genome = False

    if job.input_type == "genomic":
        this_is_genome = True

    elif job.input_type == "detect":
        # SHORT CIRCUIT 1: multiple files => reads
        if len(job.components) >= 2:
            this_is_genome = False

        # SHORT CIRCUIT 2: single FASTQ file => reads
        elif len(job.components) == 1 and looks_like_fastq(job.components[0]):
            this_is_genome = False

        # FALLBACK: full sequence-length scan
        elif not job.map_mode:
            GENOMIC_SIZE_THRESHOLD = 50000

            for file in job.components:
                try:
                    for _, seq in parse_fasta(file, True):
                        if len(seq) > GENOMIC_SIZE_THRESHOLD:
                            this_is_genome = True
                            break
                    if this_is_genome:
                        break
                except NeedletailError as e:
                    printv(
                        f"Failed to parse {file} with error:\n\t{e}\n",
                        job.verbose,
                        0,
                    )

    type_here = "Genomic" if this_is_genome else "Reads"

    printv(
        f"{type_here} input found. Took {time_keeper.lap():.2f}s. Processing sequences.",
        job.verbose,
    )

    dupes = 0
    if this_is_genome:
        processor = GenomicProcessor(
            job.minimum_sequence_length,
            job.verbose,
            job.overlap_length,
            job.rename,
            prepared_file,
            job.map_mode,
        )

        current_batch: list[str] = []
        for file in job.components:
            processor.process_as_genomic(
                recipe, recipe_index, current_batch, nt_db, file
            )

        if current_batch:
            recipe_index.increment()
            recipe.append(str(recipe_index.x))
            nt_db.put(f"ntbatch:{recipe_index.x}", "".join(current_batch))

        final = processor.final

        recipe_data = ",".join(recipe)
        nt_db.put("getall:batches", recipe_data)

        # Store parent sequences as batched FASTA blobs for fast bulk loading
        parent_batch: list[str] = []
        parent_batch_index = 0
        PARENT_BATCH_SIZE = 500_000
        char_count = 0
        # Build an index: scaffold_name -> (batch_index, byte_offset, seq_length)
        # so Rust can do targeted reads instead of scanning all batches.
        scaffold_index: list[str] = []
        batch_byte_offset = 0
        for parent_name, parent_seq in processor.parent_sequences.items():
            entry = SEQUENCE_TEMPLATE.format(parent_name, parent_seq)
            entry_header_len = len(parent_name) + 2  # '>' + name + '\n'
            seq_offset = batch_byte_offset + entry_header_len
            scaffold_index.append(f"{parent_name}\t{parent_batch_index + 1}\t{seq_offset}\t{len(parent_seq)}")
            parent_batch.append(entry)
            batch_byte_offset += len(entry)
            char_count += len(parent_seq)
            if char_count >= PARENT_BATCH_SIZE:
                parent_batch_index += 1
                nt_db.put(f"parentbatch:{parent_batch_index}", "".join(parent_batch))
                parent_batch.clear()
                char_count = 0
                batch_byte_offset = 0
        if parent_batch:
            parent_batch_index += 1
            nt_db.put(f"parentbatch:{parent_batch_index}", "".join(parent_batch))
        nt_db.put(
            "getall:parentbatches",
            ",".join(str(i) for i in range(1, parent_batch_index + 1)),
        )
        nt_db.put("scaffold_index", "\n".join(scaffold_index))

        original_coords = processor.original_coords
        n_coords = processor.n_coords
        input_tags = processor.input_tags

    else:
        final, dupes = process_as_reads(
            job.components,
            recipe_index,
            prepared_file,
            duplicates,
            job.minimum_sequence_length,
            recipe,
            nt_db,
            job.verbose,
        )

    printv(
        f"Done! Elapsed time {time_keeper.differential():.2f}s. "
        f"Took {time_keeper.lap():.2f}s. Inserting sequences into database.",
        job.verbose,
    )

    if prepared_file:
        prepared_file.close()

    nt_db.put("get:isgenome", str(this_is_genome))
    if this_is_genome:
        with open(genomic_flag, "w") as f:
            f.write('{"is_genome": true}')
        printv(
            f"Inserted {final} sequences. Took {time_keeper.lap():.2f}s.",
            job.verbose,
        )
    else:
        printv(
            f"Inserted {final} sequences. Found {dupes} duplicates. "
            f"Took {time_keeper.lap():.2f}s.",
            job.verbose,
        )

    # Store the original positions
    if original_coords:
        nt_db.put_bytes(
            "getall:original_inputs", json.encode([str(i) for i in job.components])
        )
        nt_db.put_bytes("getall:original_coords", json.encode(original_coords))
        nt_db.put_bytes("getall:input_tags", json.encode(input_tags))
        nt_db.put_bytes("getall:n_coords", json.encode(n_coords))

    # Store the count of dupes in the database
    nt_db.put_bytes("getall:dupes", json.encode(duplicates))
    nt_db.flush()
    printv(
        f"Done! {job.formatted_taxa_out} took {time_keeper.differential():.2f}s overall.",
        job.verbose,
    )


def _prepare_taxa_job(job: PrepareTaxaJob) -> None:
    """Wrapper for multiprocessing dispatch."""
    map_taxa_runs(job)


def main(args):
    """Run the prepare entry point."""
    input_path = Path(args.INPUT)

    if not input_path.exists():
        printv("ERROR: An existing directory must be provided.", args.verbose, 0)
        return False

    minimum_sequence_length = args.minimum_sequence_length

    core_directory = Path(args.out) / input_path.parts[-1]
    secondary_directory = Path.cwd() / core_directory

    # Create necessary directories
    printv("Creating directories", args.verbose)
    secondary_directory.mkdir(parents=True, exist_ok=True)

    global_time_keeper = TimeKeeper(KeeperMode.DIRECT)

    globbed = sorted(input_path.glob("*"))
    taxa_runs = group_taxa_in_glob(globbed)

    jobs: list[PrepareTaxaJob] = []
    for formatted_taxa_out, components in taxa_runs.items():
        if not components:
            printv(f"Skipping {formatted_taxa_out} due to empty files.", args.verbose)
            continue
        jobs.append(
            PrepareTaxaJob(
                formatted_taxa_out=formatted_taxa_out,
                components=components,
                secondary_directory=secondary_directory,
                verbose=args.verbose,
                minimum_sequence_length=minimum_sequence_length,
                overlap_length=args.overlap_length,
                rename=not args.no_rename,
                keep_prepared=args.keep_prepared,
                map_mode=args.gene_finding_mode in {"map", "mapmulti"},
                purge=args.purge,
                gene_finding_mode=args.gene_finding_mode,
                processes=args.processes,
                input_type=args.input_type,
                force_overwrite=args.overwrite,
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
    raise Exception(msg)
