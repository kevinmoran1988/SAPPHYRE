import os
import re
from collections.abc import Generator
from dataclasses import dataclass
from multiprocessing.pool import Pool
from pathlib import Path
from shutil import rmtree
from time import time
from isal import igzip as isal_gzip

import sapphyre_tools
import wrap_rocks
from msgspec import json
from needletail import NeedletailError

from .core import log_step, logv, reset_lap
from .packed_coords import CoordColumns, pack_original_coords, pack_n_coords
from .common import (
    log_worker_errors,
    NT_COMPRESSION_DEFAULT,
    NTBATCH_ABSENT_KEY,
    PARENT_CHUNK_SIZE,
    PARENT_SEQ_FORMAT_KEY,
    PARENT_SEQ_FORMAT_PACKED,
    PSEQ_PACKED_PREFIX,
)
from .parsers import parse_fasta

SEQUENCE_TEMPLATE = ">{}\n{}\n"
BATCH_SIZE = 500_000
# About six read batches per memtable flush.
READS_WRITE_BUFFER_MB = 512

MAX_PARALLEL_TAXA = 4
# Two workers: one leaves the readers and the insert waiting on it, and past a
# few they are what bounds the stage.
DEDUPE_THREADS = 2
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

# A trailing mate/lane marker, optionally followed by the segment index
# bcl2fastq appends to every file it writes ("_001", bumped per chunk once a
# library outgrows one file). Both come off, so R1_002/R2_002/R1_003/... of one
# library land on a single taxa name.
_TRUNCATE_TAXA_RE = re.compile(
    r"_(?:\d{1,2}|R\d{1,2}|I\d{1,2}|part\d{1,2}|L00\d{1,2})(?:_\d{1,3})?\.(?:fa|fq)"
)

# Residues accepted in a stored nucleotide sequence: the four bases, U, N, and
# the IUPAC ambiguity codes, in either case. Anything else -- most often a "|"
# leaking in from a malformed input assembly -- would be stored verbatim and
# later abort bathsearch with an opaque "illegal character" parse error against
# a temp file. We reject it here at ingestion, where the offending scaffold and
# offset can be named.
_VALID_NT_CHARS = "ACGTUNRYSWKMBDHVacgtunryswkmbdhv"
_STRIP_VALID_NT = str.maketrans("", "", _VALID_NT_CHARS)

# Bytes of a genome file handed to the scanner at a time.
GENOME_BLOCK = 1 << 23


def check_nt_residues(name, seq):
    """Raise ValueError if seq holds a character bathsearch rejects as illegal.

    ``name`` identifies the source record (scaffold or read header) so the
    error points at the offending input rather than a downstream temp file.
    """
    illegal = seq.translate(_STRIP_VALID_NT)
    if not illegal:
        return
    pos = seq.index(illegal[0])
    preview = seq[max(0, pos - 20) : pos + 21]
    raise _illegal_residues(name, sorted(set(illegal)), pos, len(seq), preview)


def _illegal_residues(name, offending, pos, length, preview) -> ValueError:
    return ValueError(
        f"{name}: nucleotide sequence contains character(s) {offending} that "
        f"are not valid IUPAC nucleotide codes and would make bathsearch fail. "
        f"First at offset {pos} of {length}: ...{preview}... Check the input "
        f"file for non-sequence data (e.g. a stray '|') on this record."
    )


class FastaError(Exception):
    """A genome file the scanner cannot read."""


def _fasta_opener(path):
    """How to open the file when it is FASTA, plain or gzip; None when it is not."""
    try:
        with open(path, "rb") as fh:
            opener = isal_gzip.open if fh.read(2) == b"\x1f\x8b" else open
        with opener(path, "rb") as fh:
            return opener if fh.read(1) == b">" else None
    except (OSError, EOFError):
        return None


def _genome_events(path, min_len: int):
    """A genome file's scaffolds as sapphyre_tools.GenomeScanner reports them.

    FASTA, plain or gzip, goes in a block at a time, so no scaffold is held
    whole; anything else needletail reads goes in a record at a time.
    """
    scanner = sapphyre_tools.GenomeScanner(PARENT_CHUNK_SIZE, min_len)

    def scan(call, *block):
        try:
            return call(*block)
        except ValueError as e:
            raise FastaError(f"{path}: {e}") from e

    opener = _fasta_opener(path)
    if opener is None:
        for header, seq in parse_fasta(path, True):
            if seq.startswith(">"):
                check_nt_residues(header, seq)
            record = b">%b\n%b\n" % (header.encode(), seq.encode("ascii", "replace"))
            yield from scan(scanner.feed, record)
    else:
        try:
            with opener(path, "rb") as fh:
                while block := fh.read(GENOME_BLOCK):
                    yield from scan(scanner.feed, block)
        except (OSError, EOFError) as e:
            raise FastaError(f"{path}: {e}") from e
    yield from scan(scanner.finish)


class _Scaffold:
    """The scaffold being read."""

    def __init__(self, raw_header: str, sid: int, dup: bool, keep: bool) -> None:
        self.header = raw_header
        header = raw_header.replace("\t", " ").lstrip()
        self.pipe = "|" in header
        self.name = header.split("|" if self.pipe else " ")[0]
        self.tags = (
            "chromosome:" in raw_header,
            "organelle: mitochondrion" in raw_header,
            "organelle: plasmid" in raw_header,
        )
        self.sid = sid
        self.dup = dup  # its name is taken: nothing of it is stored
        self.blocks = 0  # pseq chunks written
        self.kept = [] if keep else None  # the whole sequence, for -k


class Counter1:
    """Simple 1-based mutable counter."""

    __slots__ = ("x",)

    def __init__(self) -> None:
        self.x = 1

    def increment(self) -> int:
        self.x += 1
        return self.x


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
        nt_db: wrap_rocks.RocksDB,
    ) -> None:
        self.coords = CoordColumns()
        self.input_tags: dict = {}
        self.scaffold_names: set[str] = set()
        # "name\tsid\t0\tlength" per stored scaffold; sid is the list position.
        self.scaffold_index: list[str] = []
        self.nt_db = nt_db
        self.prepared_output = prepared_output
        self.minimum_sequence_length = minimum_sequence_length
        self.verbose = verbose
        self.overlap_length = overlap_length
        self.rename = rename
        self.this_index = Counter1()
        self.final = 0
        self._scaffold: _Scaffold | None = None

    def process_as_genomic(self, fa_file_path: Path) -> bool:
        """Chomp a genomic FASTA into overlapping windows recorded in coords.

        The windows themselves are never stored -- they are rebuilt on demand
        from the pseq chunks + original_coords downstream. A scaffold's chunks
        are written as its residues are read, so not even one scaffold is held
        whole; this fills coords / input_tags / scaffold_index and counts windows
        for the summary log.
        """
        # A malformed record skips the whole file (map runs raise instead), so
        # what the file stored before it is rolled back to this point.
        first_sid = len(self.scaffold_index)
        first_window = len(self.coords)
        first_node = self.this_index.x
        first_final = self.final
        prepared_pos = None if self.prepared_output is None else self.prepared_output.tell()
        file_names: list[str] = []

        events = _genome_events(fa_file_path, self.minimum_sequence_length)
        try:
            try:
                for kind, *found in events:
                    if kind == "C":
                        self._put_chunk(*found)
                    elif kind == "H":
                        self._scaffold = sc = _Scaffold(
                            *found, len(self.scaffold_index), False, self.prepared_output is not None
                        )
                        sc.dup = sc.name in self.scaffold_names
                    elif kind == "E":
                        self._end_scaffold(*found, fa_file_path, file_names)
                    else:
                        length, pos, characters, preview = found
                        raise _illegal_residues(self._scaffold.name, characters, pos, length, preview)
            except ValueError:
                # A bad scaffold (duplicate name, illegal residue) used to be
                # found only after the whole file parsed, so a parse error later
                # in the file still wins: finish parsing before raising.
                self._drop_scaffold()
                for _ in events:
                    pass
                raise
        except (NeedletailError, FastaError) as e:
            self._drop_scaffold()
            self._roll_back(first_sid, first_window, first_node, first_final, prepared_pos, file_names)
            logv(f"Failed to parse {fa_file_path} with error:\n\t{e}\n", level=0)
            return False
        return True

    def _roll_back(self, first_sid, first_window, first_node, first_final, prepared_pos, file_names):
        """Undo what one file stored before its parse failed."""
        for sid, entry in enumerate(self.scaffold_index[first_sid:], first_sid):
            for blk in range(-(-int(entry.rsplit("\t", 1)[1]) // PARENT_CHUNK_SIZE)):
                self.nt_db.delete(f"{PSEQ_PACKED_PREFIX}:{sid}:{blk}")
        del self.scaffold_index[first_sid:]
        coords = self.coords
        for column in (
            coords.nodes, coords.scaffold_idx, coords.starts, coords.ends,
            coords.parent_lens, coords.child_lens, coords.n_starts, coords.n_ends,
        ):
            del column[first_window:]
        for name in file_names:
            self.scaffold_names.discard(name)
            self.input_tags.pop(name, None)
            coords.scaffolds.pop(name, None)
        self.this_index.x = first_node
        self.final = first_final
        if prepared_pos is not None:
            self.prepared_output.seek(prepared_pos)
            self.prepared_output.truncate()

    def _put_chunk(self, chunk: bytes) -> None:
        """Store the open scaffold's next chunk.

        In its ORIGINAL case (softmask preserved), 2-bit packed (chunk-v2) under
        "pseq2:{sid}:{blk}", so readers can random-access a hit-region window
        instead of decoding a whole (up to chromosome-scale) scaffold.
        """
        sc = self._scaffold
        if sc.dup:
            return
        self.nt_db.put_bytes(f"{PSEQ_PACKED_PREFIX}:{sc.sid}:{sc.blocks}", sapphyre_tools.pack_pseq(chunk))
        sc.blocks += 1
        if sc.kept is not None:
            sc.kept.append(chunk)

    def _drop_scaffold(self) -> None:
        """Forget a scaffold cut short, with the chunks it wrote."""
        sc, self._scaffold = self._scaffold, None
        if sc is not None:
            for blk in range(sc.blocks):
                self.nt_db.delete(f"{PSEQ_PACKED_PREFIX}:{sc.sid}:{blk}")

    def _end_scaffold(
        self, parent_len: int, saw_n: bool, runs: list, last_chunk: bytes,
        fa_file_path: Path, file_names: list[str],
    ) -> None:
        """Close the open scaffold and record its windows."""
        CHOMP_LEN = 1494

        sc = self._scaffold
        trimmed_header = sc.name
        self.input_tags[trimmed_header] = sc.tags
        rule = "its first '|' field" if sc.pipe else "its first word"
        if not trimmed_header or any(c.isspace() for c in trimmed_header):
            raise ValueError(
                f"Scaffold header '{sc.header}' in {fa_file_path} gives the name "
                f"'{trimmed_header}': a scaffold is named by {rule}, which must be "
                f"non-empty and hold no spaces."
            )
        if sc.dup:
            raise ValueError(
                f"Duplicate scaffold name '{trimmed_header}' found in "
                f"{fa_file_path} (header '{sc.header}'; a scaffold is named by "
                f"{rule}). Cannot store parent sequences with colliding names."
            )
        self.scaffold_names.add(trimmed_header)
        file_names.append(trimmed_header)
        if last_chunk:
            self._put_chunk(last_chunk)
        self._scaffold = None
        self.scaffold_index.append(f"{trimmed_header}\t{sc.sid}\t0\t{parent_len}")

        if parent_len < self.minimum_sequence_length:
            return

        # Windows are offsets into the scaffold; its sequence is only kept
        # when -k writes them.
        if not saw_n:
            runs = [(0, parent_len)]
        coords = self.coords
        count, columns = sapphyre_tools.genome_windows(
            runs, parent_len, CHOMP_LEN, self.overlap_length, self.minimum_sequence_length,
            self.this_index.x, coords.scaffolds.get(trimmed_header, len(coords.scaffolds)),
        )
        if not count:
            return
        # Entered in the scaffold table at its first window, not before.
        coords.scaffolds.setdefault(trimmed_header, len(coords.scaffolds))
        for column, values in zip(
            (
                coords.nodes, coords.scaffold_idx, coords.starts, coords.ends,
                coords.parent_lens, coords.child_lens, coords.n_starts, coords.n_ends,
            ),
            columns,
        ):
            column.frombytes(values)

        if self.prepared_output is not None:
            parent_seq = b"".join(sc.kept).decode("ascii")
            for node, start, child_len in zip(
                coords.nodes[-count:], coords.starts[-count:], coords.child_lens[-count:]
            ):
                self.prepared_output.write(
                    SEQUENCE_TEMPLATE.format(node, parent_seq[start : start + child_len + 1])
                )
        self.final += count  # window count for the summary log
        self.this_index.x += count


def process_as_reads(
    components,
    recipe_index: Counter1,
    prepared_file,
    minimum_sequence_length: int,
    recipe: list[str],
    nt_db: wrap_rocks.RocksDB,
    trim: bool,
    repeat_filter: bool = True,
    report_prefix: Path | None = None,
    html_report: bool = True,
) -> tuple[int, int, bytes]:
    """Deduplicate reads and insert into the database in batches.

    The dedupe, the length filter, the N-splitting, the residue check and the
    batch assembly all happen in sapphyre_tools: doing them here meant writing a
    multi-GB temp fasta, re-parsing it in Python and marshalling every record
    back across the boundary, for ~112M records.

    Returns ``(sequences_written, duplicate_total, packed_dupe_counts)``.
    """
    logv("Running fast dedupe on sequences...")
    prepared = sapphyre_tools.dedupe_reads(
        list(map(str, components)), minimum_sequence_length, BATCH_SIZE, trim, repeat_filter
    )
    if trim:
        _log_trim_summary(prepared)
        if report_prefix is not None:
            report = _build_report(
                prepared, components, minimum_sequence_length, repeat_filter
            )
            _write_report_json(report, report_prefix.with_suffix(".json"))
            if html_report:
                _write_report_html(report, report_prefix.with_suffix(".html"))
    log_step("Dedupe done.", "Inserting batches.", lap=True)

    for index in range(prepared.batch_count()):
        batch = prepared.batch(index)
        recipe_index.increment()
        recipe.append(str(recipe_index.x))
        nt_db.put_bytes(f"ntbatch:{recipe_index.x}", batch)
        if prepared_file:
            prepared_file.write(batch.decode())

    nt_db.put("getall:batches", ",".join(recipe))

    return prepared.record_count(), prepared.total_dupes(), prepared.packed_dupes()


def _build_report(
    prepared, components, min_length: int, repeat_filter: bool = True
) -> dict:
    """Collect what prepare did to the reads.

    Everything here is already counted during the single pass over the input,
    so a report costs a dict and a file write. Per-cycle quality curves are
    deliberately absent: accumulating those is a large share of what makes
    fastp slow, and nothing downstream reads them.
    """
    qual, n_base, length, dimer = prepared.filtered_counts()
    r1, r2 = prepared.detected_adapters()
    bases_in, bases_out = prepared.base_counts()
    polyx_reads, polyx_bases = prepared.polyx_trimmed()
    rep_seqs, rep_reads, rep_bases = prepared.repeats_removed()
    rep_units, rep_distinct = prepared.repeat_units()
    reads_in = prepared.reads_in()
    reads_out = prepared.reads_passed()
    uniques = prepared.record_count()
    # Removals are gone from the record count, so add them back.
    seqs_seen = uniques + rep_seqs
    dupes = prepared.total_dupes()

    insert = prepared.insert_size_histogram()
    insert_block = None
    if insert:
        # The final bucket holds pairs whose overlap could not be placed.
        placed = insert[:-1]
        peak = max(range(len(placed)), key=placed.__getitem__) if any(placed) else None
        insert_block = {"peak": peak, "unplaced": insert[-1], "histogram": insert}

    lengths = prepared.length_histogram()
    report = {
        "tool": "sapphyre prepare",
        "inputs": [str(c) for c in components],
        "summary": {
            "reads_before": reads_in,
            "reads_after": reads_out,
            "bases_before": bases_in,
            "bases_after": bases_out,
            "mean_length_before": round(bases_in / reads_in, 1) if reads_in else 0,
            "mean_length_after": round(bases_out / reads_out, 1) if reads_out else 0,
        },
        "adapter_trimming": {
            "read1_adapter": r1,
            "read2_adapter": r2,
            "reads_trimmed": prepared.adapter_trimmed_reads(),
            "bases_trimmed": prepared.adapter_trimmed_bases(),
            "polyx_reads_trimmed": polyx_reads,
            "polyx_bases_trimmed": polyx_bases,
        },
        "repeat_filter": {
            "enabled": repeat_filter,
            "sequences_removed": rep_seqs,
            "sequences_removed_pct": round(100 * rep_seqs / seqs_seen, 2)
            if seqs_seen
            else 0.0,
            "reads_removed": rep_reads,
            "reads_removed_pct": round(100 * rep_reads / reads_out, 2)
            if reads_out
            else 0.0,
            "bases_removed": rep_bases,
            "distinct_units": rep_distinct,
            "units": [
                {
                    "unit": u,
                    "sequences": n,
                    "share_pct": round(100 * n / rep_seqs, 2) if rep_seqs else 0.0,
                }
                for u, n in rep_units
            ],
            "note": (
                "Tandem repeats, dropped after dedup and after the length "
                "floor. Detected by composition-normalised self-similarity, so "
                "base-biased but aperiodic sequence is kept. A unit is the "
                "consensus over its copies, folded across rotation and strand, "
                "so (AG)n, (GA)n and (CT)n are one satellite rather than three."
            )
            if repeat_filter
            else "Disabled with --no-repeat-filter; no sequences were tested.",
        },
        "filtering": {
            "passed": reads_out,
            "low_quality": qual,
            "too_many_n": n_base,
            "too_short": length,
            "adapter_dimer": dimer,
        },
        "duplication": {
            "unique_sequences": uniques,
            "duplicate_observations": dupes,
            "rate": round(dupes / (uniques + dupes), 4) if uniques + dupes else 0.0,
            "note": (
                "Counted after trimming and after the --min-seq-length filter, "
                "so these are the sequences actually stored."
            ),
        },
        "length_filter": {
            "min_seq_length": min_length,
            "reads_after_trimming": reads_out,
            "below_floor": sum(lengths[:min_length]),
            "reads_stored": uniques + dupes,
            "histogram": lengths,
        },
    }
    if insert_block is not None:
        report["insert_size"] = insert_block
    return report


def _write_report_json(report: dict, path: Path) -> None:
    try:
        # `json` here is msgspec's, already imported for the rest of prepare.
        path.write_bytes(json.format(json.encode(report), indent=1))
        logv(f"Wrote report to {path}")
    except OSError as e:
        logv(f"WARNING: could not write report to {path}: {e}", level=0)


def _svg_histogram(counts: list[int], marker: int | None, marker_label: str) -> str:
    """A bar chart over every bucket, as inline SVG so the page stays offline."""
    if not counts or not any(counts):
        return "<p class='empty'>No data.</p>"
    width, height, pad = 720, 160, 24
    top = max(counts)
    n = len(counts)
    step = width / n
    bars = []
    for i, c in enumerate(counts):
        if not c:
            continue
        h = max(1.0, (c / top) * (height - pad))
        bars.append(
            f"<rect x='{i * step:.2f}' y='{height - pad - h:.2f}' "
            f"width='{max(step, 0.8):.2f}' height='{h:.2f}'/>"
        )
    mark = ""
    if marker is not None and 0 <= marker < n:
        x = marker * step
        mark = (
            f"<line class='mark' x1='{x:.2f}' y1='0' x2='{x:.2f}' y2='{height - pad}'/>"
            f"<text class='marktext' x='{min(x + 4, width - 90):.2f}' y='12'>"
            f"{marker_label}</text>"
        )
    ticks = "".join(
        f"<text class='tick' x='{(n * f) * step:.2f}' y='{height - 8}'>{int(n * f)}</text>"
        for f in (0, 0.25, 0.5, 0.75)
    )
    return (
        f"<svg viewBox='0 0 {width} {height}' preserveAspectRatio='none' "
        f"role='img'><g class='bars'>{''.join(bars)}</g>{mark}{ticks}</svg>"
    )


def _nsplit_note(lf: dict) -> str:
    """Explain the gap when the three rows do not subtract exactly.

    A read containing N is stored as its N-free runs, so one read can become
    several records or none. That makes `stored` differ slightly from
    `after trimming - below the floor`, and a reader who subtracts will notice.
    """
    expected = lf["reads_after_trimming"] - lf["below_floor"]
    gap = lf["reads_stored"] - expected
    if gap == 0:
        return ""
    direction = "more" if gap > 0 else "fewer"
    return (
        f"<p class='note'>{abs(gap):,} {direction} than the subtraction implies: "
        "reads containing N are stored as their N-free runs, so one read can "
        "become several records or none.</p>"
    )


def _write_report_html(report: dict, path: Path) -> None:
    """Render the same numbers as a self-contained page.

    No external assets: this has to open from a results directory on a machine
    with no network.
    """

    def num(x):
        return f"{x:,}" if isinstance(x, int) else x

    def pct(part, whole):
        return f"{100 * part / whole:.1f}%" if whole else "-"

    s = report["summary"]
    a = report["adapter_trimming"]
    f = report["filtering"]
    d = report["duplication"]
    lf = report["length_filter"]
    ins = report.get("insert_size")
    reads_in = s["reads_before"]

    rows = lambda pairs: "".join(
        f"<tr><th>{k}</th><td>{v}</td></tr>" for k, v in pairs
    )

    filter_rows = "".join(
        f"<tr><th>{label}</th><td>{num(f[key])}</td><td>{pct(f[key], reads_in)}</td></tr>"
        for label, key in (
            ("passed", "passed"),
            ("low quality", "low_quality"),
            ("too short", "too_short"),
            ("adapter dimer", "adapter_dimer"),
            ("too many N", "too_many_n"),
        )
    )

    insert_section = ""
    if ins:
        insert_section = f"""
    <section>
      <h2>Insert size</h2>
      <table>{rows([
        ("peak", f"{ins['peak']} bp"),
        ("pairs unplaced", f"{num(ins['unplaced'])} ({pct(ins['unplaced'], reads_in // 2)})"),
      ])}</table>
      <figure>{_svg_histogram(ins["histogram"][:-1], ins["peak"], f"peak {ins['peak']} bp")}
      <figcaption>Fragment length, one bar per bp. Pairs whose overlap could not
      be placed are excluded.</figcaption></figure>
    </section>"""

    rf = report["repeat_filter"]
    if not rf["enabled"]:
        repeat_body = f"<table>{rows([('status', 'disabled')])}</table>"
    else:
        rep_seqs = rf["sequences_removed"]
        # Fold the truncated tail back in so the shares add to the whole.
        listed = sum(u["sequences"] for u in rf["units"])
        unit_rows = "".join(
            f"<tr><th>({u['unit']})n</th><td>{num(u['sequences'])}</td>"
            f"<td>{u['share_pct']:.1f}%</td></tr>"
            for u in rf["units"][:10]
        )
        if rep_seqs > listed or len(rf["units"]) > 10:
            rest = rep_seqs - sum(u["sequences"] for u in rf["units"][:10])
            unit_rows += (
                f"<tr><th>other ({num(rf['distinct_units'] - 10)} units)</th>"
                f"<td>{num(rest)}</td><td>{pct(rest, rep_seqs)}</td></tr>"
            )

        repeat_body = f"""<table>{rows([
        ("sequences removed", f'{num(rep_seqs)} ({rf["sequences_removed_pct"]:.1f}% of unique)'),
        ("reads they represented", f'{num(rf["reads_removed"])} ({rf["reads_removed_pct"]:.1f}% of surviving)'),
        ("bases removed", num(rf["bases_removed"])),
        ("distinct repeat units", num(rf["distinct_units"])),
      ])}</table>

      <h3>Repeat units</h3>
      <table><tr><th>unit</th><th>sequences</th><th>share</th></tr>{unit_rows}</table>"""

    repeat_section = f"""    <section>
      <h2>Repeat filter</h2>
      {repeat_body}
      <p class="note">{rf["note"]}</p>
    </section>"""

    body = f"""<h1>SAPPHYRE prepare</h1>
    <p class="sub">{"<br>".join(report["inputs"])}</p>

    <section>
      <h2>Summary</h2>
      <table>{rows([
        ("reads in", num(s["reads_before"])),
        ("reads out", f'{num(s["reads_after"])} ({pct(s["reads_after"], reads_in)})'),
        ("bases in", num(s["bases_before"])),
        ("bases out", f'{num(s["bases_after"])} ({pct(s["bases_after"], s["bases_before"])})'),
        ("mean length", f'{s["mean_length_before"]} &rarr; {s["mean_length_after"]} bp'),
      ])}</table>
    </section>

    <section>
      <h2>Adapter trimming</h2>
      <table>{rows([
        ("read 1 adapter", f'<code>{a["read1_adapter"] or "none detected"}</code>'),
        ("read 2 adapter", f'<code>{a["read2_adapter"] or "none detected"}</code>'),
        ("reads trimmed", f'{num(a["reads_trimmed"])} ({pct(a["reads_trimmed"], reads_in)})'),
        ("bases removed", f'{num(a["bases_trimmed"])} ({pct(a["bases_trimmed"], s["bases_before"])} of input)'),
        ("polyG / polyX", f'{num(a["polyx_reads_trimmed"])} reads, {num(a["polyx_bases_trimmed"])} bases'),
      ])}</table>
    </section>

    <section>
      <h2>Filtering</h2>
      <table class="wide">{filter_rows}</table>
    </section>

    <section>
      <h2>Length filter</h2>
      <table class="wide">
        <tr><th>reads after trimming</th><td>{num(lf["reads_after_trimming"])}</td><td></td></tr>
        <tr><th>below the floor ({lf["min_seq_length"]} bp)</th>
            <td>{num(lf["below_floor"])}</td>
            <td>{pct(lf["below_floor"], lf["reads_after_trimming"])}</td></tr>
        <tr><th>stored</th><td>{num(lf["reads_stored"])}</td>
            <td>{pct(lf["reads_stored"], lf["reads_after_trimming"])}</td></tr>
      </table>
      {_nsplit_note(lf)}
      <figure>{_svg_histogram(lf["histogram"], lf["min_seq_length"], f"floor {lf['min_seq_length']} bp")}
      <figcaption>One bar per read length. Everything left of the marker is
      discarded before the sequences database.</figcaption></figure>
    </section>
{insert_section}
{repeat_section}

    <section>
      <h2>Duplication</h2>
      <table>{rows([
        ("unique sequences", num(d["unique_sequences"])),
        ("duplicate observations", num(d["duplicate_observations"])),
        ("rate", f'{100 * d["rate"]:.1f}%'),
      ])}</table>
      <p class="note">{d["note"]}</p>
    </section>"""

    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>prepare report</title>
<style>
 :root {{ --ink:#16202a; --soft:#5b6a78; --line:#d8e0e6; --bg:#fbfcfd;
          --panel:#fff; --bar:#2f7f8a; --mark:#b4502c; }}
 * {{ box-sizing:border-box }}
 body {{ margin:0; padding:2rem 1.25rem 4rem; background:var(--bg); color:var(--ink);
        font:15px/1.55 ui-sans-serif,system-ui,"Segoe UI",Helvetica,sans-serif; }}
 .wrap {{ max-width:820px; margin:0 auto; }}
 h1 {{ font-size:1.5rem; margin:0 0 .25rem; letter-spacing:-.01em }}
 h2 {{ font-size:1rem; margin:0 0 .6rem; text-transform:uppercase;
       letter-spacing:.08em; color:var(--soft); font-weight:600 }}
 .sub {{ margin:0 0 2rem; color:var(--soft); font-size:.85rem;
         font-family:ui-monospace,Menlo,Consolas,monospace; word-break:break-all }}
 section {{ background:var(--panel); border:1px solid var(--line); border-radius:6px;
            padding:1.1rem 1.25rem; margin-bottom:1rem }}
 table {{ border-collapse:collapse; width:100%; font-variant-numeric:tabular-nums }}
 th {{ text-align:left; font-weight:500; color:var(--soft); padding:.3rem .75rem .3rem 0;
       white-space:nowrap; width:1%; }}
 td {{ padding:.3rem 0; text-align:right }}
 table.wide td {{ text-align:right; padding-left:1.5rem }}
 table.wide td:last-child {{ color:var(--soft); width:5rem }}
 code {{ font-family:ui-monospace,Menlo,Consolas,monospace; font-size:.85em }}
 figure {{ margin:1rem 0 0 }}
 svg {{ width:100%; height:160px; display:block }}
 .bars rect {{ fill:var(--bar) }}
 .mark {{ stroke:var(--mark); stroke-width:1.5; stroke-dasharray:3 3 }}
 .marktext {{ fill:var(--mark); font-size:11px }}
 .tick {{ fill:var(--soft); font-size:10px }}
 figcaption, .note {{ color:var(--soft); font-size:.82rem; margin-top:.5rem }}
 .empty {{ color:var(--soft) }}
</style></head><body><div class="wrap">
{body}
</div></body></html>"""
    try:
        path.write_text(html)
        logv(f"Wrote report to {path}")
    except OSError as e:
        logv(f"WARNING: could not write report to {path}: {e}", level=0)


def _log_trim_summary(prepared) -> None:
    """Report what trimming did, so a surprising read count is explainable."""
    r1, r2 = prepared.detected_adapters()
    if r1 or r2:
        found = ", ".join(a for a in (r1, r2) if a)
        logv(f"Adapters detected: {found}")
    else:
        logv("No adapter detected; the library looks clean.")

    qual, n_base, length, dimer = prepared.filtered_counts()
    rep_seqs, rep_reads, _ = prepared.repeats_removed()
    if rep_seqs:
        logv(f"Dropped {rep_seqs:,} tandem-repeat sequences ({rep_reads:,} reads).")
    dropped = qual + n_base + length + dimer
    logv(
        f"Trimmed {prepared.adapter_trimmed_reads():,} reads "
        f"({prepared.adapter_trimmed_bases():,} bases of adapter). "
        f"Dropped {dropped:,} of {prepared.reads_in():,} reads "
        f"(quality {qual:,}, N {n_base:,}, length {length:,}, dimer {dimer:,})."
    )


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
    gene_finding_mode: str
    processes: int
    input_type: str
    force_overwrite: bool
    trim: bool = True
    repeat_filter: bool = True
    reports: bool = True
    first_iteration: bool = True
    never_overwrite: bool = False
    nt_compression: str = NT_COMPRESSION_DEFAULT


def _has_long_sequence(path: Path, threshold: int, block: int = 1 << 20) -> bool:
    """True when any record in ``path`` holds more than ``threshold`` bases.

    Stops at the first long record, so a genome costs one block instead of a
    whole decompressed chromosome.
    """
    opener = isal_gzip.open if path.suffix == ".gz" else open
    run = 0
    in_seq = False
    tail = b""
    with opener(path, "rb") as fh:
        while chunk := fh.read(block):
            lines = (tail + chunk).split(b"\n")
            tail = lines.pop()  # may be a partial line
            for line in lines:
                if line.startswith(b">"):
                    if run > threshold:
                        return True
                    run, in_seq = 0, True
                elif in_seq:
                    run += len(line.rstrip(b"\r"))
                    if run > threshold:
                        return True
    if in_seq and not tail.startswith(b">"):
        run += len(tail.rstrip(b"\r"))
    return run > threshold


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
    # FALLBACK: sequence-length scan, stopping at the first long record
    GENOMIC_SIZE_THRESHOLD = 50000
    for file in job.components:
        try:
            if _has_long_sequence(file, GENOMIC_SIZE_THRESHOLD):
                return True
        except OSError as e:
            logv(f"Failed to read {file} with error:\n\t{e}\n", level=0)
    return False


def map_taxa_runs(job: PrepareTaxaJob) -> None:
    """Removes duplicate sequences, renames them and inserts them into the taxa database."""
    SEQUENCES_FOLDER_NAME = "sequences"
    NT_DB_NAME = "nt"
    DUPES_DB_NAME = "dupes"

    job_start = time()
    reset_lap()

    logv(f"Preparing: {job.formatted_taxa_out}")

    taxa_destination_directory = job.secondary_directory / job.formatted_taxa_out
    sequences_folder = taxa_destination_directory / SEQUENCES_FOLDER_NAME
    genomic_flag = sequences_folder / "genomic.json"
    nt_db_path = sequences_folder / NT_DB_NAME
    dupes_db_path = sequences_folder / DUPES_DB_NAME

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

    # bulk_load: no auto-compaction during the load; compacted once before close().
    nt_db = wrap_rocks.RocksDB(
        str(nt_db_path),
        compression=job.nt_compression,
        bulk_load=True,
        # Read batches are ~80 MB, past the 64 MB default memtable, so each one
        # flushed alone. Genomes keep the default: the whole genome is still in
        # memory while its chunks are written.
        write_buffer_mb=None if this_is_genome else READS_WRITE_BUFFER_MB,
    )
    # Prepare rebuilds this DB from scratch on every run, so the WAL buys
    # nothing: skipping it makes the per-key writes ~3x faster. close() still
    # flushes the memtable to SST, so a completed run is durable.
    nt_db.disable_wal()
    prepared_file_destination = taxa_destination_directory / job.formatted_taxa_out
    prepared_file = None
    if job.keep_prepared:
        prepared_file = prepared_file_destination.open("w")

    # Reads get their counts packed by the crate; genomes have none.
    packed_dupe_counts = None

    log_step("Got rocksdb database.", "Detecting input type", lap=True)

    recipe: list[str] = []
    recipe_index = Counter1()

    coords = None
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
            nt_db,
        )

        # Writes every scaffold's pseq chunks as it goes. A malformed file is
        # skipped, but a genome left with no parsed file fails here instead of
        # passing on an empty store.
        parsed = [processor.process_as_genomic(file) for file in job.components]
        if job.components and not any(parsed):
            raise ValueError(
                f"No genome FASTA of {job.formatted_taxa_out} could be parsed: "
                + ", ".join(str(f) for f in job.components)
            )

        final = processor.final

        # Windows aren't stored -- rebuilt from pseq + original_coords
        # downstream -- so there is no ntbatch and no batches recipe. The flag
        # is read by ntbatch_absent, which tells diamond to reconstruct.
        nt_db.put(NTBATCH_ABSENT_KEY, "True")

        # The scaffold_index stays 4-column -- name, sid, 0 (unused), bp_length
        # -- so _load_parent_lens (which reads only column 0 and 3) keeps working
        # unchanged. It and the format flag are the commit markers, written last
        # (after every pseq chunk) so a half-written store is never read as a
        # finished one.
        nt_db.put("scaffold_index", "\n".join(processor.scaffold_index))
        nt_db.put(PARENT_SEQ_FORMAT_KEY, PARENT_SEQ_FORMAT_PACKED)

        coords = processor.coords
        input_tags = processor.input_tags

    else:
        final, dupes, packed_dupe_counts = process_as_reads(
            job.components,
            recipe_index,
            prepared_file,
            job.minimum_sequence_length,
            recipe,
            nt_db,
            job.trim,
            job.repeat_filter,
            # <taxa>_qual.json / .html, beside the sequences database.
            taxa_destination_directory
            / f"{Path(job.formatted_taxa_out).stem}_qual",
            job.reports,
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
    if coords:
        nt_db.put_bytes("getall:original_coords", pack_original_coords(coords))
        nt_db.put_bytes("getall:input_tags", json.encode(input_tags))
        nt_db.put_bytes("getall:n_coords", pack_n_coords(coords))

    # Merge the overlapping L0 files, or every later Get probes all of them.
    logv("Compacting sequences database")
    reset_lap()
    nt_db.compact_range()
    log_step("Compacted sequences database.", lap=True)
    nt_db.close()  # flushes then releases the handle

    # Dupes live in their own DB: one large blob, written here and read only by
    # diamond's reads path. Packed, with zero counts dropped -- consumers read
    # this as .get(node, 0), so a stored zero says nothing an absent key does
    # not. Genomes have no dupe counts, so they get no DB.
    if packed_dupe_counts is not None:
        dupes_db = wrap_rocks.RocksDB(str(dupes_db_path))
        dupes_db.disable_wal()
        dupes_db.put_bytes("getall:dupes", packed_dupe_counts)
        dupes_db.close()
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
                gene_finding_mode=args.gene_finding_mode,
                processes=args.processes,
                input_type=args.input_type,
                force_overwrite=args.overwrite,
                trim=not getattr(args, "no_trim", False),
                repeat_filter=not getattr(args, "no_repeat_filter", False),
                reports=not getattr(args, "no_reports", False),
                first_iteration=getattr(args, "first_iteration", True),
                never_overwrite=getattr(args, "never_overwrite", False),
                nt_compression=getattr(args, "nt_compression", NT_COMPRESSION_DEFAULT),
            )
        )

    # --processes is a total budget. A read taxon costs four threads, a genomic
    # one costs one: it never reaches dedupe_reads and decompresses inline.
    # Peak memory scales with taxa, so the budget buys taxa up to
    # MAX_PARALLEL_TAXA and nothing else.
    requested = max(1, args.processes)
    reads_present = any(job.input_type != "genomic" for job in jobs)
    ceiling = min(len(jobs), MAX_PARALLEL_TAXA)

    if not reads_present:
        dedupe_threads, per_taxon = 0, 1
        pool_size = min(requested, ceiling)
    else:
        # The dedupe workers, the reader, and the main thread doing the insert.
        dedupe_threads = DEDUPE_THREADS
        per_taxon = dedupe_threads + 2
        pool_size = max(1, min(ceiling, requested // per_taxon))

    if requested > MAX_PARALLEL_TAXA and len(jobs) > MAX_PARALLEL_TAXA:
        logv(
            f"Capping taxa run in parallel at {MAX_PARALLEL_TAXA} "
            f"(--processes {args.processes}); the remaining taxa queue.",
            level=0,
        )
    if reads_present:
        used = pool_size * per_taxon
        logv(
            f"Budget: {pool_size} taxa x ({dedupe_threads} dedupe "
            f"{'worker' if dedupe_threads == 1 else 'workers'} + reader + "
            f"insert) = {used} threads of --processes {requested}."
        )
        if used > requested:
            logv(
                f"--processes {requested} cannot seat one read taxon; "
                f"running {used} threads.",
                level=0,
            )
        os.environ.setdefault("SAPPHYRE_THREADS", str(dedupe_threads))
    else:
        logv(f"Genomic input: {pool_size} taxa in parallel, dedupe not used.")

    if pool_size > 1:
        logv(f"Preparing {len(jobs)} taxa in parallel using {pool_size} processes.")
        with Pool(pool_size) as pool:
            pool.map(_prepare_taxa_job, jobs)
    else:
        for job in jobs:
            _prepare_taxa_job(job)

    if getattr(args, "kraken_db", None):
        # Optional: one Kraken2 pass over every prepared read taxon, then repack.
        from .kraken_screen import screen_taxa
        if not screen_taxa(
            [job.secondary_directory / job.formatted_taxa_out for job in jobs],
            args.kraken_db, args.kraken_taxa, args.kraken_confidence, args.processes,
            getattr(args, "kraken_bin", "kraken2"), getattr(args, "kraken_vertebrate", False),
            getattr(args, "kraken_chunk_size", None),
        ):
            return False

    log_step("Finished!", "overall.", module=True, level=0)

    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre Prepare"
    raise Exception(msg)
