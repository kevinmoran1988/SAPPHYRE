import re
from collections import Counter
from collections.abc import Generator
from dataclasses import dataclass
from itertools import islice
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import rmtree
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import time
from isal import igzip as isal_gzip

import sapphyre_tools
import wrap_rocks
from isal import igzip as isal_gzip
from msgspec import json
from needletail import NeedletailError
from tqdm import tqdm

from .core import get_temp_dir, log_step, logv, reset_lap
from .packed_coords import pack_original_coords, pack_n_coords
from .common import (
    log_worker_errors,
    NT_COMPRESSION_DEFAULT,
    NTBATCH_ABSENT_KEY,
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_CHUNKED,
)
from .parsers import parse_fasta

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

        # Parse the file exactly once. Materializing here (instead of a separate
        # validate-only pass followed by a second real parse) still fails before
        # any DB write: list() consumes the whole file, so a malformed record
        # raises NeedletailError up front, before the write loop below. Non-map
        # runs downgrade that to a skip+log; map runs let it propagate, matching
        # the previous behaviour.
        try:
            records = list(parse_fasta(fa_file_path, True))
        except NeedletailError as e:
            if self.map_mode:
                raise
            logv(f"Failed to parse {fa_file_path} with error:\n\t{e}\n", level=0)
            return False

        for_loop = tqdm(records) if self.verbose > 1 else records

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

                    # The chomped window is not stored: it is rebuilt on demand
                    # from the pseq chunks + original_coords downstream (the
                    # genome was otherwise held twice). The recipe/count are kept
                    # so getall:batches stays valid for consumers that read it.
                    self.current_count.increment()

                    if self.current_count.x > BATCH_SIZE:
                        self.final += self.current_count.x - 1  # count is 1-based
                        self.current_count.reset()
                        recipe_index.increment()
                        recipe.append(str(recipe_index.x))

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
        logv("Running fast dedupe on sequences...")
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
    first_iteration: bool = True
    never_overwrite: bool = False
    nt_compression: str = NT_COMPRESSION_DEFAULT


def _detect_is_genome(job: PrepareTaxaJob) -> bool:
    """Return whether this taxa's input is genomic (vs reads)."""
    if job.input_type == "genomic":
        return True
    if job.input_type != "detect":
        return False
    # SHORT CIRCUIT 1: multiple files => reads
    if len(job.components) >= 2:
        return False
    # SHORT CIRCUIT 2: single FASTQ file => reads
    if len(job.components) == 1 and looks_like_fastq(job.components[0]):
        return False
    # FALLBACK: full sequence-length scan
    if not job.map_mode:
        GENOMIC_SIZE_THRESHOLD = 50000
        for file in job.components:
            try:
                for _, seq in parse_fasta(file, True):
                    if len(seq) > GENOMIC_SIZE_THRESHOLD:
                        return True
            except NeedletailError as e:
                logv(f"Failed to parse {file} with error:\n\t{e}\n", level=0)
    return False


def map_taxa_runs(job: PrepareTaxaJob) -> None:
    """Removes duplicate sequences, renames them and inserts them into the taxa database."""
    SEQUENCES_FOLDER_NAME = "sequences"
    NT_DB_NAME = "nt"

    job_start = time()
    reset_lap()

    logv(f"Preparing: {job.formatted_taxa_out}")

    taxa_destination_directory = job.secondary_directory / job.formatted_taxa_out
    sequences_folder = taxa_destination_directory / SEQUENCES_FOLDER_NAME
    genomic_flag = sequences_folder / "genomic.json"
    nt_db_path = sequences_folder / NT_DB_NAME

    # Detect genome vs reads up front: it drives the overwrite decision below
    # (reads always rebuild; genomes only on the first iteration).
    this_is_genome = _detect_is_genome(job)

    if sequences_folder.exists():
        if job.force_overwrite:
            rebuild = True            # -ovw forces a rebuild
        elif job.never_overwrite:
            rebuild = False           # --never-overwrite forces reuse
        else:
            # reads always rebuild; genomes only on the first iteration
            rebuild = (not this_is_genome) or job.first_iteration
        if not rebuild:
            logv(f"Sequences DB already exists at {sequences_folder}. "
                "Reusing existing database. Use -ovw to force a rebuild.", level=0)
            return
        logv("Clearing old database")
        rmtree(sequences_folder)

    logv("Creating sequences database")
    sequences_folder.mkdir(parents=True, exist_ok=True)
    taxa_destination_directory.mkdir(parents=True, exist_ok=True)

    # bulk_load disables auto-compaction (and lifts the L0 write-stall triggers)
    # for this write-once, rebuilt-each-run load: it skips the L0->L1 zstd
    # re-compression that is pure write amplification here. Benchmarked ~9-11%
    # faster genomic prepare, byte-identical output, no read-side penalty
    # (close() still flushes the memtable to SST). Requires wrap_rocks>=0.6.10.
    nt_db = wrap_rocks.RocksDB(
        str(nt_db_path), compression=job.nt_compression, bulk_load=True
    )
    # Prepare rebuilds this DB from scratch on every run, so the WAL buys
    # nothing: skipping it makes the per-key writes ~3x faster. close() still
    # flushes the memtable to SST, so a completed run is durable.
    nt_db.disable_wal()
    prepared_file_destination = taxa_destination_directory / job.formatted_taxa_out
    prepared_file = None
    if job.keep_prepared:
        prepared_file = prepared_file_destination.open("w")

    duplicates = Counter()

    log_step("Got rocksdb database.", "Detecting input type", lap=True)

    recipe: list[str] = []
    recipe_index = Counter1()

    original_coords: dict = {}
    n_coords: dict = {}
    input_tags: dict = {}

    type_here = "Genomic" if this_is_genome else "Reads"

    log_step(f"{type_here} input found.", "Processing sequences.", lap=True)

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

        final = processor.final

        # Windows are never stored (rebuilt from pseq + original_coords
        # downstream); getall:batches is still written for consumers that read
        # it, and NTBATCH_ABSENT_KEY tells them to reconstruct.
        recipe_data = ",".join(recipe)
        nt_db.put("getall:batches", recipe_data)
        nt_db.put(NTBATCH_ABSENT_KEY, "True")

        # Store each parent scaffold uppercased, split into fixed-size chunks
        # keyed "pseq:{sid}:{blk}", so the genome reporter can random-access a
        # hit-region window (a handful of chunks) instead of decompressing and
        # UTF-8-decoding a whole (up to chromosome-scale) blob. `sid` is the
        # scaffold's 0-based enumeration index. The scaffold_index stays
        # 4-column -- name, sid, 0 (unused), bp_length -- so _load_parent_lens
        # (which reads only column 0 and 3) keeps working unchanged.
        scaffold_index: list[str] = []
        # Accumulate chunks and flush them in bounded batches so the re-key
        # doesn't turn one big blob-put into thousands of tiny per-key puts.
        for sid, (parent_name, parent_seq) in enumerate(
            processor.parent_sequences.items()
        ):
            # Store the scaffold in its ORIGINAL case (softmask preserved),
            # matching the old parentbatch blobs so the native exon_dp reader
            # sees identical bytes; the genome reporter uppercases on read.
            # Sequences are validated ASCII IUPAC upstream (check_nt_residues),
            # so encode("ascii") is exact and fails loud on corruption.
            blob = parent_seq.encode("ascii")
            scaffold_index.append(f"{parent_name}\t{sid}\t0\t{len(blob)}")
            for blk, start in enumerate(range(0, len(blob), PARENT_CHUNK_SIZE)):
                nt_db.put_bytes(
                    f"pseq:{sid}:{blk}", blob[start : start + PARENT_CHUNK_SIZE]
                )
        # scaffold_index then the format flag are the commit markers, written
        # last (after every pseq chunk) so a half-written store never routes
        # as chunk-v1.
        nt_db.put("scaffold_index", "\n".join(scaffold_index))
        nt_db.put(PARENT_SEQ_FORMAT_KEY, PARENT_SEQ_FORMAT_CHUNKED)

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

    log_step("Done!", "Inserting sequences into database.", lap=True)

    if prepared_file:
        prepared_file.close()

    nt_db.put("get:isgenome", str(this_is_genome))
    if this_is_genome:
        with open(genomic_flag, "w") as f:
            f.write('{"is_genome": true}')
        log_step(f"Inserted {final} sequences.", lap=True)
    else:
        log_step(f"Inserted {final} sequences. Found {dupes} duplicates.", lap=True)

    # Coordinate metadata (genome runs only; reads have no original_coords).
    # original_coords / n_coords use the packed columnar format
    # (utils/packed_coords) so consumers skip the ~1s JSON dict rebuild on load;
    # input_tags stays JSON (tiny). Legacy JSON blobs still decode via the
    # magic-prefix sniff in decode_coords.
    if original_coords:
        nt_db.put_bytes("getall:original_coords", pack_original_coords(original_coords))
        nt_db.put_bytes("getall:input_tags", json.encode(input_tags))
        nt_db.put_bytes("getall:n_coords", pack_n_coords(n_coords))

    # Store the count of dupes in the database
    nt_db.put_bytes("getall:dupes", json.encode(duplicates))
    nt_db.close()  # flushes then releases the handle
    logv(f"Done! {job.formatted_taxa_out} took {time() - job_start:.2f}s overall.")


@log_worker_errors
def _prepare_taxa_job(job: PrepareTaxaJob) -> None:
    """Wrapper for multiprocessing dispatch."""
    map_taxa_runs(job)


def main(args):
    """Run the prepare entry point."""
    input_path = Path(args.INPUT)

    if not input_path.exists():
        logv("ERROR: An existing directory must be provided.", level=0)
        return False

    minimum_sequence_length = args.min_seq_length

    core_directory = Path(args.out) / input_path.parts[-1]
    secondary_directory = Path.cwd() / core_directory

    # Create necessary directories
    logv("Creating directories")
    secondary_directory.mkdir(parents=True, exist_ok=True)

    globbed = sorted(input_path.glob("*"))
    taxa_runs = group_taxa_in_glob(globbed)

    jobs: list[PrepareTaxaJob] = []
    for formatted_taxa_out, components in taxa_runs.items():
        if not components:
            logv(f"Skipping {formatted_taxa_out} due to empty files.")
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
                first_iteration=getattr(args, "first_iteration", True),
                never_overwrite=getattr(args, "never_overwrite", False),
                nt_compression=getattr(args, "nt_compression", NT_COMPRESSION_DEFAULT),
            )
        )

    if args.processes > 1 and len(jobs) > 1:
        pool_size = min(args.processes, len(jobs))
        logv(f"Preparing {len(jobs)} taxa in parallel using {pool_size} processes.")
        with Pool(pool_size) as pool:
            pool.map(_prepare_taxa_job, jobs)
    else:
        for job in jobs:
            _prepare_taxa_job(job)

    log_step("Finished!", "overall.", module=True, level=0)

    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Prepare"
    raise Exception(msg)
