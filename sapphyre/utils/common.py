import os
import subprocess
from functools import wraps
from shutil import rmtree
from msgspec import json, DecodeError, ValidationError

from pyfamsa import Aligner as FamsaAligner, Sequence as FamsaSequence

from .core import log_sink_fd, log_sink_path, logerr, set_log_file
from sapphyre_tools import dumb_consensus_dupe, get_overlap, unpack_pseq, unpack_pseq_many


SEQUENCES_FOLDER_NAME = "sequences"
SEQUENCES_DB_SUBPATH = os.path.join(SEQUENCES_FOLDER_NAME, "nt")
DUPES_DB_SUBPATH = os.path.join(SEQUENCES_FOLDER_NAME, "dupes")
GENOMIC_FLAG_SUBPATH = os.path.join(SEQUENCES_FOLDER_NAME, "genomic.json")
HITS_DB_SUBPATH = os.path.join("rocksdb", "hits")

# Isoform handling defaults (shared by the makeref + finalize isoform pickers)
ISOFORM_IDENTITY_THRESHOLD = 0.95
ISOFORM_CONTAINMENT_FRACTION = 0.80

# Genome parent-scaffold store (prepare write side <-> genome reporter read
# side). Scaffolds are stored in their original case, one fixed-size chunk per
# key, so readers can random-access hit-region windows without decoding whole
# chromosomes. The chunk size MUST match on both sides; the format is tagged in
# the DB under ``get:seq_format``: chunk-v1 keeps text under "pseq:{sid}:{blk}",
# chunk-v2 2-bit packed values (sapphyre_tools.pack_pseq) under "pseq2:...".
PARENT_CHUNK_SIZE = 65536
PARENT_SEQ_FORMAT_KEY = "get:seq_format"
PARENT_SEQ_FORMAT_CHUNKED = "chunk-v1"
PARENT_SEQ_FORMAT_PACKED = "chunk-v2"
PSEQ_PACKED_PREFIX = "pseq2"


class PseqStore:
    """A genome nt DB's scaffold chunks as text, from a chunk-v1 or chunk-v2 store."""

    def __init__(self, nt_db):
        fmt = nt_db.get(PARENT_SEQ_FORMAT_KEY)
        if fmt not in (PARENT_SEQ_FORMAT_CHUNKED, PARENT_SEQ_FORMAT_PACKED):
            raise ValueError(f"nt DB has parent sequence format {fmt!r}; rerun prepare")
        self.db = nt_db
        self.packed = fmt == PARENT_SEQ_FORMAT_PACKED
        self.prefix = PSEQ_PACKED_PREFIX if self.packed else "pseq"

    def chunk(self, sid, blk, upper=False):
        """Chunk ``blk`` of scaffold ``sid`` as bytes, or None when it is missing."""
        v = self.db.get_bytes(f"{self.prefix}:{sid}:{blk}")
        if v is None:
            return None
        if self.packed:
            return unpack_pseq(v, upper)
        return v.upper() if upper else v

    def span(self, sid, first, last, upper=False):
        """Chunks ``first``..``last`` of scaffold ``sid`` joined; KeyError when one is missing."""
        vals = []
        for b in range(first, last + 1):
            v = self.db.get_bytes(f"{self.prefix}:{sid}:{b}")
            if v is None:
                raise KeyError(f"{self.prefix}:{sid}:{b} missing from the nt db")
            vals.append(v)
        if self.packed:
            return unpack_pseq_many(vals, upper)
        out = b"".join(vals)
        return out.upper() if upper else out

# Genome prepares no longer store the chomped search windows (``ntbatch:{i}``)
# -- each window is exactly a slice of its parent scaffold, so it is rebuilt
# on demand from the ``pseq`` chunks + ``getall:original_coords`` (see
# diamond_utils.write_reconstructed_windows / reconstruct_seqs). That halves the
# nt DB (the genome was stored twice: as windows AND as scaffolds). This flag
# marks such DBs; older genome DBs lack it and still carry real ntbatch blobs.
NTBATCH_ABSENT_KEY = "get:ntbatch_absent"

# RocksDB compression codecs, per DB (override with --nt-compression /
# --hits-compression). Benchmarked on DNA-like chunks (393MB raw):
#   zstd   3.05x smaller,  write 1.78s  read 0.70s   <- best compression
#   lz4    1.75x smaller,  write 0.95s  read 0.38s   <- ~1.9x faster, +74% disk
#   snappy 2.13x smaller,  write 1.07s  read 0.92s   (dominated by lz4)
#   none   1.00x,          write 0.50s  read 0.18s
# The nt DB holds the genome and dominates storage -> favour compression.
# The hits DB is small next to it -> favour speed; the extra disk is negligible.
# Codecs are recorded per SST block, so changing these only affects newly
# written data; existing DBs stay readable.
NT_COMPRESSION_DEFAULT = "zstd"
HITS_COMPRESSION_DEFAULT = "lz4"


class _Partial:
    """Stage result when some inputs or taxa failed and others completed.

    Falsy, so every ``if not result`` check still treats it as a failure;
    only the CLI's exit status tells it apart (see ``__main__.main``).
    """

    def __bool__(self):
        return False

    def __repr__(self):
        return "PARTIAL"


PARTIAL = _Partial()


def stage_outcome(attempted, failed):
    """True if all of ``attempted`` succeeded, PARTIAL if only some failed,
    False if all failed or nothing could be attempted."""
    if not attempted:
        return False
    if not failed:
        return True
    return PARTIAL if failed < attempted else False


# FAMSA's alphabet (src/core/sequence.cpp mapping_table). Anything else --
# selenocysteine 'U', pyrrolysine 'O', 'J', '.' -- is an "extra symbol" that
# pyfamsa refuses to align, so mask those to X for the alignment and put them
# back afterwards (FAMSA itself does the same internally).
FAMSA_ALPHABET = frozenset("ARNDCQEGHILKMFPSTWYVBZX*")


def _mask_for_famsa(seq: str) -> tuple[str, dict]:
    """Return (masked seq, {ungapped index: original char}) for one sequence."""
    if FAMSA_ALPHABET.issuperset(seq):
        return seq, {}

    masked = []
    extra = {}
    for index, char in enumerate(seq):
        # FAMSA uppercases as it reads, so lowercase residues are standard too.
        if char.upper() in FAMSA_ALPHABET:
            masked.append(char)
        else:
            masked.append("X")
            extra[index] = char

    return "".join(masked), extra


def _restore_masked(aligned: str, extra: dict) -> str:
    """Write the masked characters back into an aligned sequence."""
    if not extra:
        return aligned

    out = list(aligned)
    index = -1
    for column, char in enumerate(out):
        if char == "-":
            continue
        index += 1
        if index in extra:
            out[column] = extra[index]

    return "".join(out)


def famsa_align(sequences: list, threads: int = 1, refine=None) -> list:
    """Align (header, sequence) pairs with FAMSA. Strips gaps before aligning.

    refine=False turns FAMSA's refinement off: refined alignments differ between calls on the same input,
    unrefined ones do not. None keeps FAMSA's default.

    Sequences carrying residues outside FAMSA's alphabet are aligned masked and
    restored on the way out, so unusual characters survive the round trip
    instead of crashing pyfamsa.
    """
    raw_seqs = [(header, seq.replace("-", "")) for header, seq in sequences]
    if len(raw_seqs) < 2:
        return raw_seqs

    extras = {}
    famsa_seqs = []
    for header, seq in raw_seqs:
        masked, extra = _mask_for_famsa(seq)
        if extra:
            extras[header] = extra
        famsa_seqs.append(FamsaSequence(header.encode(), masked.encode()))

    msa = FamsaAligner(threads=threads, **({} if refine is None else {"refine": refine})).align(famsa_seqs)

    result = []
    for seq in msa:
        header = seq.id.decode()
        result.append((header, _restore_masked(seq.sequence.decode(), extras.get(header))))

    return result


def make_duped_consensus(raw_sequences: list, threshold: float) -> str:
    """Build a consensus from duped candidate sequences.

    Bundles each non-reference sequence with its dupe count (header field 5)
    and feeds them to ``dumb_consensus_dupe``.
    """
    bundled_seqs = [
        (seq, int(header.split("|")[5]))
        for header, seq in raw_sequences
        if header[-1] != "."
    ]
    return dumb_consensus_dupe(bundled_seqs, threshold, 0)


def _extract_gff_name(attrs):
    """Extract the Name value from a GFF attributes string."""
    name_start = attrs.find("Name=")
    if name_start == -1:
        return None
    name_start += 5
    name_end = attrs.find(";", name_start)
    return attrs[name_start:name_end] if name_end != -1 else attrs[name_start:].strip()


def sequence_region(line):
    """(seqid, line) of a ``##sequence-region`` directive, the line space-separated as
    GFF3 has it; runs before 0.11.5 wrote these and ``##gff-version`` with tabs."""
    seqid, start, end = line.split(None, 1)[1].rsplit(None, 2)
    return seqid, f"##sequence-region {seqid} {start} {end}"


def _write_filtered_gff(source_gff, output_dir, surviving_nodes):
    """Write a filtered copy of ``source_gff`` keeping only the surviving nodes.

    Accepts ``str`` or ``Path`` for both ``source_gff`` and ``output_dir``.
    """
    gff_out = os.path.join(str(output_dir), os.path.basename(str(source_gff)))
    with open(source_gff) as fp_in, open(gff_out, "w") as fp_out:
        for line in fp_in:
            if line.startswith("#"):
                fp_out.write(line)
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue
            name = _extract_gff_name(fields[8])
            if name and name in surviving_nodes:
                fp_out.write(line)


def _ungapped_len(seq: str, start: int, end: int) -> int:
    """Count non-gap characters in seq[start:end]."""
    return sum(1 for c in seq[start:end] if c != "-")


def _overlap_identity(seq_a: str, seq_b: str, start: int, end: int) -> float:
    """Fraction of identical non-gap residues in the overlap window.

    Positions where both sequences have a residue (not '-') are compared.
    Returns 1.0 if there are no comparable positions.
    """
    match = 0
    total = 0
    for i in range(start, end):
        a, b = seq_a[i], seq_b[i]
        if a == "-" or b == "-":
            continue
        total += 1
        if a == b:
            match += 1
    return match / total if total else 1.0


def is_taxon_path(path):
    """True when ``path`` is a single taxon rather than a parent of taxa.

    A taxon is either a prepared taxon folder (carries the ``sequences/``
    marker ``prepare`` writes) or a ``*.fa`` entry (the raw/processed naming
    convention).  Any other directory is treated as a parent that may contain
    taxa.

    A directory that still holds raw input files (``ALLOWED_FILETYPES``) is a
    container being prepared, not a finished taxon -- a leftover ``sequences/``
    marker from an earlier in-place run must not shadow the datasets/ redirect.
    """
    if not isinstance(path, str):
        return False
    if path.endswith(".fa"):
        return True
    if not os.path.isdir(os.path.join(path, SEQUENCES_FOLDER_NAME)):
        return False
    # Late import breaks the common<->prepare cycle; ALLOWED_FILETYPES stays the
    # single source of truth for raw-input extensions.
    from .prepare import ALLOWED_FILETYPES

    try:
        for entry in os.listdir(path):
            if entry.endswith(tuple(ALLOWED_FILETYPES)) and os.path.isfile(
                os.path.join(path, entry)
            ):
                return False
    except OSError:
        pass
    return True


def expand_input_taxa(inputs):
    """Normalise INPUT into concrete taxa paths.

    Accepts taxa directly (a ``sequences/``-marked folder or a ``*.fa`` entry)
    or a parent directory containing ``*.fa`` / ``sequences/``-marked taxa; a
    parent is expanded to its taxa children.  This lets the standalone
    subcommands accept a parent folder the same way ``auto`` does, and lets
    ``auto`` accept an already-globbed ``*.fa`` list.  Order is preserved,
    duplicates removed, and paths with no taxa-shaped children pass through
    unchanged so downstream "does not exist" / empty-input handling still runs.
    """
    if isinstance(inputs, str):
        inputs = [inputs]
    out = []
    seen = set()

    def _add(p):
        if p not in seen:
            seen.add(p)
            out.append(p)

    for path in inputs:
        # A raw file, a *.fa taxon, or a prepared taxon folder: use directly.
        if is_taxon_path(path) or not (isinstance(path, str) and os.path.isdir(path)):
            _add(path)
            continue
        # A parent directory: expand to its taxa (*.fa entries and/or
        # sequences/-marked children).
        children = []
        try:
            entries = sorted(os.listdir(path))
        except OSError:
            entries = []
        for entry in entries:
            child = os.path.join(path, entry)
            if entry.endswith(".fa") or os.path.isdir(
                os.path.join(child, SEQUENCES_FOLDER_NAME)
            ):
                children.append(child)
        if children:
            for child in children:
                _add(child)
        else:
            _add(path)  # nothing taxa-shaped inside -- leave as-is
    return out


def sequences_db_path(taxa_dir):
    """Return the absolute path to the per-taxa sequences RocksDB.

    Sequences DB is taxa-scoped and shared across orthosets.
    """
    return os.path.join(taxa_dir, SEQUENCES_DB_SUBPATH)


def dupes_db_path(taxa_dir):
    """Return the absolute path to the per-taxa duplicate-counts RocksDB.

    Kept out of the sequences DB: it is one large blob written by prepare
    and read only by diamond, so it has no business inflating the DB every
    later stage opens.
    """
    return os.path.join(taxa_dir, DUPES_DB_SUBPATH)


def orthoset_dir(taxa_dir, orthoset):
    """Return the per-orthoset subdirectory under a taxa folder.

    All orthoset-derived output (hits DB, top, align, outlier, merge, etc.)
    lives under this folder. For genome inputs the actual run output
    nests one level deeper inside an iteration<N>/ folder; use run_root
    for that.
    """
    if not orthoset:
        raise ValueError("orthoset is required")
    return os.path.join(taxa_dir, orthoset)


def iteration_dir(taxa_dir, orthoset, n):
    """Return <taxa>/<orthoset>/iteration<n>/."""
    return os.path.join(orthoset_dir(taxa_dir, orthoset), f"iteration{n}")


def latest_iteration(taxa_dir, orthoset):
    """Highest existing iteration<N>/ folder under <taxa>/<orthoset>/, or 0.

    Counts every well-formed iteration<N>/ folder regardless of whether it
    contains pipeline data or only an iterate spec.  Use
    ``latest_iteration_with_data`` when you need the highest iteration that
    actually has pipeline output.
    """
    root = orthoset_dir(taxa_dir, orthoset)
    if not os.path.isdir(root):
        return 0
    max_n = 0
    for item in os.listdir(root):
        if not item.startswith("iteration"):
            continue
        suffix = item[len("iteration"):]
        if not suffix.isdigit():
            continue
        if not os.path.isdir(os.path.join(root, item)):
            continue
        max_n = max(max_n, int(suffix))
    return max_n


# Entries of iteration<N>/ that are not pipeline output: its input spec, and the
# logs/ a run opens there before any stage has written anything.
_NOT_PIPELINE_OUTPUT = frozenset(("iterate", "logs"))


def _iteration_has_pipeline_data(iter_dir):
    """True if iteration<N>/ has anything beyond the iterate spec and logs.

    iteration<N>/iterate/<orthoset>/ now belongs to iteration<N>'s pipeline
    run as its input spec; it does not by itself indicate the iteration
    has produced pipeline output.  An iteration carries data once any
    other entry (aa/, nt/, outlier/, merge/, ...) has been written.
    """
    if not os.path.isdir(iter_dir):
        return False
    try:
        for entry in os.listdir(iter_dir):
            if entry not in _NOT_PIPELINE_OUTPUT:
                return True
    except OSError:
        return False
    return False


def latest_iteration_with_data(taxa_dir, orthoset):
    """Highest iteration<N>/ that contains pipeline output, or 0 if none."""
    root = orthoset_dir(taxa_dir, orthoset)
    if not os.path.isdir(root):
        return 0
    max_n = 0
    for item in os.listdir(root):
        if not item.startswith("iteration"):
            continue
        suffix = item[len("iteration"):]
        if not suffix.isdigit():
            continue
        iter_dir = os.path.join(root, item)
        if _iteration_has_pipeline_data(iter_dir):
            max_n = max(max_n, int(suffix))
    return max_n


_iteration_target_cap = None


def set_iteration_target_cap(target):
    """Clamp ``current_iteration_index`` to ``target`` for the rest of this process.

    Set by ``auto.main`` when the user passes ``--iterate N`` so the
    pipeline targets iteration N even if higher iteration<M>/ folders
    already exist on disk with stale pipeline data. Pass ``None`` (or
    ``0``) to disable.
    """
    global _iteration_target_cap
    _iteration_target_cap = target if target and target > 0 else None


def current_iteration_index(taxa_dir, orthoset):
    """Iteration index this run writes into, for genome inputs.

    Rules under the new spec-lives-with-consumer layout:
      - 1 if no iteration<N>/ folders exist yet (fresh start, base run).
      - If the latest iteration<N>/ has only an iterate spec but no
        pipeline data: return N (the spec is waiting to be consumed).
      - If the latest iteration<N>/ has pipeline data and a follow-on
        iteration<N+1>/iterate/<orthoset> spec exists: return N+1
        (advance into the freshly-prepared iteration).
      - Otherwise: return N (refresh the latest iteration in place).

    When ``set_iteration_target_cap`` has been set, the result is clamped
    so we never resolve past the user-requested target iteration.
    """
    n = latest_iteration(taxa_dir, orthoset)
    if n == 0:
        return _apply_cap(1)
    iter_dir = iteration_dir(taxa_dir, orthoset, n)
    if not _iteration_has_pipeline_data(iter_dir):
        # iteration<n>/iterate exists but no pipeline output yet.
        # Only treat iter<n> as "ready to run into" if its spec actually
        # finished (makeref writes iter<n>/iterate/<orthoset>/ and populates
        # it last). If the dir is missing or empty the previous iterate
        # crashed mid-way -- fall back to the latest iteration with real
        # data so the next iterate run can rebuild iter<n>/iterate cleanly.
        if _spec_is_complete(iter_dir, orthoset):
            return _apply_cap(n)
        return _apply_cap(max(latest_iteration_with_data(taxa_dir, orthoset), 1))
    next_spec_dir = iteration_dir(taxa_dir, orthoset, n + 1)
    if _spec_is_complete(next_spec_dir, orthoset):
        return _apply_cap(n + 1)
    return _apply_cap(n)


def _apply_cap(n):
    if _iteration_target_cap is None:
        return n
    return min(n, _iteration_target_cap)


def _spec_is_complete(iter_dir, orthoset):
    """True if iter_dir/iterate/<orthoset>/ exists and is non-empty."""
    spec_path = os.path.join(iter_dir, "iterate", orthoset)
    try:
        return any(os.scandir(spec_path))
    except (FileNotFoundError, NotADirectoryError):
        return False


# The last per-iteration pipeline stage (prepare -> ... -> merge). An
# iteration that produced this dir ran the whole pipeline; one a crash left
# half-built has earlier-stage dirs (diamond/, rocksdb/, ...) but not this one.
_ITERATION_TERMINAL_DIR = "merge"


def iteration_is_complete(iter_dir):
    """True if iteration<N>/ ran through the terminal pipeline stage.

    A finished iteration has a non-empty ``merge/`` output; an iteration a run
    crashed part-way through has only earlier-stage dirs.
    """
    terminal = os.path.join(iter_dir, _ITERATION_TERMINAL_DIR)
    try:
        return any(os.scandir(terminal))
    except (FileNotFoundError, NotADirectoryError):
        return False


def verify_and_clean_broken_iteration(taxa_dir, orthoset):
    """Clear a half-built current iteration left by a crashed genome run.

    A crash mid-pipeline leaves the current ``iteration<N>/`` with partial
    output (a half-written diamond/rocksdb, no ``merge/``). The next run then
    reuses that partial state and fails -- the manual workaround being to delete
    the folder. Detect that case and remove the iteration's pipeline output
    while KEEPING its valid ``iterate/`` spec (written by the previous, complete
    iteration) and its ``logs/``, so stages rebuild it cleanly.

    Scoped to iteration2+ whose own ``iterate/`` spec finished building (its
    ``<orthoset>/`` subfolder is there -- makeref writes that last): iteration1
    is the base run with no spec of its own, and an iteration whose spec never
    finished is iterate's to rebuild, not ours -- in both cases partial output
    is not evidence of a crashed pipeline run.
    Beyond that, only acts when the iteration this run targets has pipeline
    data, did NOT reach ``merge/``, and has not already been consumed by
    iterate (no successor spec) -- i.e. a genuine crash, not a finished
    iteration awaiting iterate or a legitimate resume. Genome inputs only.
    Returns True if it cleaned.
    """
    if not is_genome_by_flag(taxa_dir):
        return False
    n = current_iteration_index(taxa_dir, orthoset)
    if n < 2:
        return False  # base run -- nothing built it, so nothing to verify against
    iter_dir = iteration_dir(taxa_dir, orthoset, n)
    if not _spec_is_complete(iter_dir, orthoset):
        return False  # spec is half-built; iterate rebuilds this iteration
    if not _iteration_has_pipeline_data(iter_dir):
        return False  # only the spec present -- nothing half-built to clear
    if iteration_is_complete(iter_dir):
        return False  # finished the pipeline
    if _spec_is_complete(iteration_dir(taxa_dir, orthoset, n + 1), orthoset):
        return False  # iterate already consumed it, so it did finish
    logerr(
        f"Iteration {n} at {iter_dir} is incomplete (no '{_ITERATION_TERMINAL_DIR}/' "
        "output) -- a previous run crashed mid-pipeline. Clearing its partial "
        "output so this run rebuilds it cleanly (the iterate spec and logs are kept)."
    )
    cleaned = False
    for entry in os.listdir(iter_dir):
        if entry in _NOT_PIPELINE_OUTPUT:
            continue  # preserve the valid input spec and the logs
        path = os.path.join(iter_dir, entry)
        try:
            rmtree(path) if os.path.isdir(path) else os.remove(path)
            cleaned = True
        except OSError as exc:
            logerr(f"Warning: failed to remove {path}: {exc}")
    return cleaned


def run_root(taxa_dir, orthoset):
    """Per-run output root.

    Genome inputs nest each run inside <taxa>/<orthoset>/iteration<N>/.
    Reads keep the flat <taxa>/<orthoset>/ root.
    """
    if not is_genome_by_flag(taxa_dir):
        return orthoset_dir(taxa_dir, orthoset)
    return iteration_dir(
        taxa_dir, orthoset, current_iteration_index(taxa_dir, orthoset)
    )


def hits_db_path(taxa_dir, orthoset):
    """Return the absolute path to the per-run hits RocksDB."""
    return os.path.join(run_root(taxa_dir, orthoset), HITS_DB_SUBPATH)


def top_dir(taxa_dir, orthoset):
    """Return the per-run top references folder."""
    return os.path.join(run_root(taxa_dir, orthoset), "top")


def to_percent(value, name="value"):
    """Convert a value to a decimal fraction.

    Accepts either a 0-1 decimal or a 1-100 whole-number percentage.
    Returns None unchanged if given None.

    Args:
    ----
        value: The numeric value to normalise.
        name: Human-readable label used in the error message.
    Returns:
    -------
        float: The value expressed as a 0-1 fraction.
    Raises:
    ------
        ValueError: If the value cannot be interpreted as a percentage.
    """
    if value is None:
        return None
    if 0 <= value <= 1.0:
        return value
    if value > 1.0:
        return value / 100
    raise ValueError(
        f"Cannot convert {name} to a percent. Use a decimal or a whole number between 0 and 100"
    )


def trim_to_codon(seq: str) -> str:
    """Trim trailing bases so sequence length is divisible by 3.

    Args:
    ----
        seq (str): str value for seq.
    Returns:
    -------
        str: Computed result for trim to codon.
    """
    if not seq:
        return seq
    remainder = len(seq) % 3
    if remainder:
        return seq[:-remainder]
    return seq


def has_non_refrence_entry(
    sequences: list[tuple],
):
    """Returns true if a header in a list of sequence tuples does not contain the reference tag

    Args:
        sequences (list[tuple]): a tuple containing header, sequences

    Returns:
        bool: non reference entry found
    """
    for header, _ in sequences:
        if not header.endswith("."):
            return True

    return False


def require_db_bytes(db, key, producer):
    """Return ``db.get_bytes(key)``; log and return None when the key is absent.

    A missing key means ``producer`` did not finish writing this database.
    """
    val = db.get_bytes(key)
    if val is None:
        logerr(f"Database key '{key}' is missing. Please make sure {producer} has run for this taxa.")
    return val


def require_db_value(db, key, producer):
    """Return ``db.get(key)``; log and return None when the key is absent."""
    val = db.get(key)
    if val is None:
        logerr(f"Database key '{key}' is missing. Please make sure {producer} has run for this taxa.")
    return val


def decode_db(raw, type_, key, producer):
    """Decode a DB blob; log and return None when it is missing or corrupt/unreadable."""
    if raw is None:
        logerr(f"Database key '{key}' is missing. Please make sure {producer} has run for this taxa.")
        return None
    try:
        return json.decode(raw, type=type_)
    except (DecodeError, ValidationError, ValueError):
        logerr(f"Database key '{key}' is corrupt or unreadable. Try regenerating it by re-running {producer}.")
        return None


def log_worker_errors(fn):
    """Add gene/item context to a failing multiprocessing worker, then re-raise.

    Wraps ``fn`` so any unhandled exception is logged with the worker name and
    its first argument (the gene/item) plus the traceback, then **re-raised** so
    the failure propagates out of ``pool.map``/``starmap`` and stops the stage.
    The exception is NOT swallowed: a failed item must fail the run, never
    silently drop output.
    """
    @wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except Exception:
            label = repr(args[0]) if args else ""
            if len(label) > 80:
                label = label[:77] + "..."
            logerr(f"Worker {fn.__name__} failed for {label}")
            raise
    return wrapper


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


def _taxa_dir_for_log(input_path):
    """Return the taxa dir to log into: the path itself, or its sole taxa child.

    ``auto`` and the stage runners are handed either a taxa dir or a container
    of them; a container with one taxa resolves to it, anything else returns
    None so we never write a log beside a raw input tree.
    """
    if not isinstance(input_path, str) or not os.path.isdir(input_path):
        return None
    if is_taxon_path(input_path):
        return input_path
    try:
        children = [
            os.path.join(input_path, entry)
            for entry in sorted(os.listdir(input_path))
            if os.path.isdir(os.path.join(input_path, entry))
            and is_taxon_path(os.path.join(input_path, entry))
        ]
    except OSError:
        return None
    return children[0] if len(children) == 1 else None


def set_taxa_log(input_path, args=None):
    """Route logv and child-tool output into this taxa's own ``logs/run.log``.

    Called at every taxa boundary, so each taxon's run is logged inside it --
    ``<run_root>/logs/run.log``, beside the ``cli_history.log`` written there.
    ``--log-file`` overrides the location; a path that isn't a taxa dir yet
    (prepare builds them) leaves the current sink alone.
    """
    log_file = getattr(args, "log_file", None)
    if log_file:
        set_log_file(log_file)
        return
    taxa = _taxa_dir_for_log(input_path)
    if taxa is None:
        return
    orthoset = getattr(args, "orthoset", None)
    root = run_root(taxa, orthoset) if orthoset else taxa
    set_log_file(os.path.join(root, "logs", "run.log"))


def run_tool(cmd, tool=None, *, context="", **kwargs):
    """Run an external tool via ``subprocess.run(check=True)`` with a clear error.

    On a missing binary (``FileNotFoundError``) or non-zero exit
    (``CalledProcessError``), log a message naming the tool (defaulting to the
    command's first element), the optional ``context`` (e.g. ``"for OG123"``)
    and any captured stderr, then re-raise -- so a missing/failing dependency
    stops the run with context instead of a bare traceback.  Pass
    ``stderr=subprocess.PIPE`` to have the tool's stderr included in the message.

    While a log sink is open (this taxa's ``logs/run.log``, or ``--log-file``)
    the tool's output goes there instead of the terminal it would otherwise
    inherit -- a paused or backed-up console blocks the tool, and the stall
    lands on whatever pipeline step spans it.  Callers that set their own
    ``stdout``/``stderr`` (or ``capture_output``) keep those.
    """
    if tool is None:
        tool = cmd.split()[0] if isinstance(cmd, str) else str(cmd[0])
    cmd_str = cmd if isinstance(cmd, str) else " ".join(map(str, cmd))
    ctx = f" {context}" if context else ""
    sink = None if kwargs.get("capture_output") else log_sink_fd()
    if sink is not None:
        kwargs.setdefault("stdout", sink)
        kwargs.setdefault("stderr", sink)
    try:
        return subprocess.run(cmd, check=True, **kwargs)
    except FileNotFoundError:
        logerr(f"'{tool}' not found{ctx}. Is it installed and on your PATH?\ncommand: {cmd_str}")
        raise
    except subprocess.CalledProcessError as e:
        stderr = e.stderr
        if isinstance(stderr, (bytes, bytearray)):
            stderr = stderr.decode(errors="replace")
        msg = f"'{tool}' failed (exit {e.returncode}){ctx}.\ncommand: {cmd_str}"
        if stderr and stderr.strip():
            msg += f"\nstderr:\n{stderr.strip()}"
        elif kwargs.get("stderr") == sink and sink is not None:
            msg += f"\ntool output: {log_sink_path()}"
        logerr(msg)
        raise


def is_genome_by_flag(path):
    """Return whether genome by flag.

    Args:
    ----
        path (Any): Filesystem path.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    flag_path = os.path.join(path, GENOMIC_FLAG_SUBPATH)
    if os.path.exists(flag_path):
        with open(flag_path, "r") as f:
            genomic = json.decode(f.read(), type=dict[str, bool])
            return genomic.get("is_genome", False)
    return False


def get_orthoset(orthoset_input, orthoset, input_dir=None):
    """Resolve the orthoset directory.

    Spec is co-located with its consumer: ``iteration<N>/iterate/<orthoset>``
    is the spec iteration<N>'s pipeline run will read from.  Auto-detects
    that spec when applicable:
      - Genome inputs: source from ``iteration<current>/iterate/<orthoset>``
        when it exists (where ``current`` is the iteration the next pipeline
        run will write to).  iteration1 is the base run and normally has no
        spec, so this falls through to the library on first runs.
      - Reads inputs: source from the highest ``iteration<N>/iterate/<orthoset>``
        present (the spec waiting to be consumed by the next reads run).
    Falls back to ``<orthoset_input>/<orthoset>`` when no iterate-built spec
    is available.

    Args:
    ----
        orthoset_input (Any): Path to the orthoset library (e.g. "orthosets").
        orthoset (Any): Orthoset name.
        input_dir (Any): Per-taxa directory; required to detect genome
            mode and locate prior iterations.
    Returns:
    -------
        str: Absolute path to the resolved orthoset directory.
    """
    if input_dir:
        if is_genome_by_flag(input_dir):
            current = current_iteration_index(input_dir, orthoset)
            spec = os.path.join(
                iteration_dir(input_dir, orthoset, current),
                "iterate",
                orthoset,
            )
            if os.path.isdir(spec):
                return spec
        else:
            # Reads: walk all iteration<N>/ folders and pick the highest one
            # that carries an iterate spec (the most recent unconsumed spec).
            root = orthoset_dir(input_dir, orthoset)
            if os.path.isdir(root):
                max_spec = 0
                for item in os.listdir(root):
                    if not item.startswith("iteration"):
                        continue
                    suffix = item[len("iteration"):]
                    if not suffix.isdigit():
                        continue
                    spec_path = os.path.join(root, item, "iterate", orthoset)
                    if os.path.isdir(spec_path):
                        max_spec = max(max_spec, int(suffix))
                if max_spec > 0:
                    return os.path.join(
                        root, f"iteration{max_spec}", "iterate", orthoset
                    )

    resolved = os.path.join(orthoset_input, orthoset)
    if not os.path.exists(resolved):
        raise FileNotFoundError(
            f"Orthoset {orthoset!r} not found at {resolved!r} "
            f"(searched orthoset_input={orthoset_input!r})"
        )
    return resolved
