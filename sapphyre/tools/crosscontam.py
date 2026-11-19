from array import array
from collections import defaultdict, Counter
import statistics
import csv
from isal import igzip as isal_gzip
from hashlib import blake2b
from multiprocessing import Pool
import os
import re
from glob import glob
from shutil import rmtree
import subprocess
from sys import intern
from tempfile import NamedTemporaryFile
import numpy as np
from openpyxl import load_workbook
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.common import log_worker_errors, run_tool


def _load_whitelist(whitelist_file):
    """Load a flat list of taxa IDs, one per line.

    Args:
    ----
        whitelist_file (Any): File path for whitelist.
    Returns:
    -------
        Any: Computed result for  load whitelist.
    """
    whitelist = set()
    if whitelist_file is not None:
        with open(whitelist_file, "r") as bf:
            whitelist = {line.strip() for line in bf if line.strip()}
    return whitelist
# Illumina-style library ids of the shape
# ``<sample>_<libprep>_<flowcell>_<lane>`` -- e.g.
# ``DDM8654_CKDL240015142-1A_H3TNNDSXC_L1``. Index hopping is a property of the
# flowcell (one pool spread across its lanes), so the flowcell is the batch.
_FLOWCELL_RE = re.compile(
    r"^.+_[A-Za-z0-9]+-\d+[A-Za-z]?_(?P<flowcell>[A-Z0-9]{5,12})_L\d+$"
)


def _infer_batch(taxa_id):
    """Return the sequencing batch encoded in ``taxa_id``, else the id itself.

    A taxon whose batch cannot be inferred becomes its own batch, so it is
    never treated as sharing a flowcell with anything -- the conservative
    reading, since same-batch is what licenses an automatic kick.
    """
    match = _FLOWCELL_RE.match(taxa_id)
    return match.group("flowcell") if match else taxa_id


def _batch_of(taxa_id, batch_map):
    """Resolve a taxon's batch: explicit mapping first, then inference."""
    return batch_map.get(taxa_id) or _infer_batch(taxa_id)


def _load_taxonomy(names_file):
    """Load ``id, name, group, batch`` from CSV or Excel.

    ``group`` is the entity -- a genus, typically. Two libraries sharing one
    are the same organism as far as this check is concerned and are never
    kicked against each other; it is also the group a sequence is judged
    against in the outlier pass. ``name`` labels reports and decides nothing.
    ``batch`` is the sequencing batch, reported so a flagged pair can be seen
    to have been run together.

    A two-column file is the older form, where the one label served as both
    name and group, and is still read that way.
    """
    names, groups, batches = {}, {}, {}
    generate_names = False
    if names_file is None:
        return names, groups, batches, generate_names
    if not os.path.exists(names_file):
        return names, groups, batches, True

    def take(row):
        cells = [("" if c is None else str(c)).strip() for c in row]
        if not cells or not cells[0]:
            return
        if cells[0].lower() in ("taxid", "id", "sample"):
            return
        tax_id = cells[0]
        name = cells[1] if len(cells) > 1 and cells[1] else tax_id
        group = cells[2] if len(cells) > 2 and cells[2] else name
        names[tax_id] = name
        groups[tax_id] = group
        if len(cells) > 3 and cells[3]:
            batches[tax_id] = cells[3]

    if names_file.endswith(".csv"):
        with open(names_file, "r", encoding="utf-8-sig") as infile:
            for row in csv.reader(infile):
                take(row)
    else:
        for row in load_workbook(names_file).active.iter_rows(values_only=True):
            take(row)
    return names, groups, batches, generate_names


def _prepare_output_dirs(input_folder):
    """Prepare output dirs.

    Args:
    ----
        input_folder (Any): Directory containing input.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    nt_output = os.path.join(input_folder, "nt_blasted")
    aa_output = os.path.join(input_folder, "aa_blasted")

    if os.path.exists(nt_output):
        rmtree(nt_output)
    if os.path.exists(aa_output):
        rmtree(aa_output)

    os.makedirs(nt_output, exist_ok=True)
    os.makedirs(aa_output, exist_ok=True)

    return nt_output, aa_output


SIMILARITY_LOG_FIELDS = [
    "gene",
    "identity_pct",
    "kept_header",
    "kept_taxa",
    "kept_length_bp",
    "kept_match_start",
    "kept_match_end",
    "kept_match_span_bp",
    "kept_match_coverage_pct",
    "kicked_header",
    "kicked_taxa",
    "kicked_length_bp",
    "kicked_match_start",
    "kicked_match_end",
    "kicked_match_span_bp",
    "kicked_match_coverage_pct",
    "length_delta_bp",
]

PAIR_REPORT_FIELDS = [
    "taxa_a",
    "name_a",
    "batch_a",
    "taxa_b",
    "name_b",
    "batch_b",
    "same_batch",
    "loci_shared",
    "loci_a",
    "loci_b",
    "coverage",
    "identical_loci",
    "median_identity",
    "min_identity",
    "frac_loci_at_100",
    "max_hit_bp",
    "classification",
    "action",
]

# Why a pair was or was not acted on. Only SAME_BATCH is evidence of
# contamination in the mechanistic sense: the two libraries shared a flowcell,
# so a molecule could physically move between them. Everything else is a
# finding to read, not a licence to delete data.
CLASS_SPARSE = "too_few_loci"
CLASS_NORMAL = "normal_divergence"
CLASS_SAME_ENTITY = "same_entity"
# Reported, not acted on: the pair looks heavily contaminated, but what gets
# removed is decided per sequence in the outlier pass.
CLASS_CONTAMINATION = "contamination"

# blastn floor. Low on purpose: a pair's ordinary divergence has to be visible,
# and a 99 floor leaves only the 100% tail that conservation produces too.
BLAST_IDENTITY = 85.0
MAX_TARGET_SEQS = 5000
_CACHE_HEADER = "#crosscontam-hits-v1"
# Shortest hit worth believing.
MIN_HIT_BP = 100

# A hit shorter than MIN_HIT_BP still counts when it spans this much of the
# sequence being judged. The floor is there to stop a conserved stretch
# condemning a long contig; a contig shorter than the floor can never clear it,
# however completely it matches somebody else.
MIN_HIT_COVERAGE = 0.7
# Two different taxa at or above this on one locus are holding the same
# molecule. Measured on a contaminated panel, cross-taxon per-locus identity
# tapers off below 99.5 and spikes at exactly 100, with a near-empty trough
# between; this sits in the trough.
IDENTICAL = 99.0
# Fraction of the smaller taxon's loci a pair must share to be two related
# organisms rather than contamination. Related taxa share most of their loci
# whatever their divergence; contamination shares only where it landed. On a
# 210-library panel the two are cleanly separated, with nothing at all between
# 0.3 and 0.6.
SAME_ENTITY_COVERAGE = 0.5
# Loci below which a pair's median is not worth reporting on. Labels only.
MIN_LOCI = 15
# Median identity a pair needs before its identical loci read as contamination.
# When two diverged taxa hold the same molecule, the loci they genuinely share
# mostly fail the BLAST floor, so what is left is the contaminant and the median
# runs to ~100. Congeners have the opposite shape: many shared loci at their own
# divergence, a few of them conserved to identity.
CONTAM_MEDIAN = 97.0
# Identity at which a group-mate counts as recognising a sequence. Congeners
# diverge, so this sits well below IDENTICAL: the question is whether a mate
# knows the sequence at all, not whether it is the same molecule.
OWN_GROUP_IDENTITY = 97.0
# Share of a library's loci that can hold an outlier before the library itself
# is the problem. Contamination lands on some loci; a mislabelled or swapped
# library is wrong at all of them, and deleting it locus by locus would destroy
# the data while leaving the label wrong.
MISLABEL_FRACTION = 0.33

# Share of a sequence the foreign match must span before it is that sequence's
# own story. A conserved stretch is the same ~140 bp whatever it sits in, so
# without this a long genuine contig is removed for the one region it shares
# with everything.
OUTLIER_COVERAGE = 0.5

# Share of a sequence's group-mates that must still recognise it, at
# OWN_GROUP_IDENTITY, for it to be its own. Asking only whether the best mate
# recognises it lets a contaminant be vouched for by the one or two libraries
# that took the same contaminant.
OWN_GROUP_SUPPORT = 0.34

# Depth a sequence may carry, against its library's median, and still be that
# library's own. Contamination arrives as a small amount of foreign material,
# so it assembles shallow where the library's real sequence is deep.
OUTLIER_DEPTH = 0.5

# Share of a library's loci holding a sequence IDENTICAL to another group's read
# library before the library counts as mixed. Clean libraries sit near 2% (6% at
# most on a 222-library AHE panel); low-input libraries that took up a plate's
# DNA run 20-65%. In a mixed library the median depth is itself mostly foreign,
# so the depth test cannot tell its own sequence apart.
MIXED_FRACTION = 0.10
# Inside a mixed library a deep sequence is still foreign when the donor's copy
# is this much longer and at least as deep: the library holds a fragment of
# the donor's molecule.
MIXED_LENGTH_RATIO = 1.5
# Identity the length rule needs. Plate carryover is the donor's own molecule
# (median 100%); a sister species mislabelled into another group sits near
# 99.3% with a third of loci exact, and must not be removed on length alone.
MIXED_IDENTITY = 99.5

# Inside a pair pass 1 called contamination, a shallow sequence need not be the
# same molecule as its donor. Carryover from a relative of the donor sits just
# under IDENTICAL. Keep this at or above OWN_GROUP_IDENTITY, the floor of the
# strong hits pass 2 reads.
CONTAM_PAIR_IDENTITY = 97.0
# Points the donor must beat the sequence's own group by. Below IDENTICAL the
# hit alone does not say whose sequence it is.
CONTAM_PAIR_MARGIN = 1.0

# Pass 3 runs on what pass 2 left, before merge, because a sequence can hold a
# foreign block that pass 2 cannot see whole. A block is built from k-mers of
# this length.
BLOCK_K = 27
# Fewest libraries of another group that must hold a k-mer for it to be theirs.
BLOCK_DONORS = 2
# Shortest block, and the widest break in k-mer cover inside one. A mismatch to
# the donor breaks the cover without ending the block.
BLOCK_MIN_BASES = 40
BLOCK_MERGE_GAP = 30
# A block must also sit badly in its own columns, or it is conserved sequence
# both groups hold. Columns need two other rows to be judged.
BLOCK_MATCH = 0.90
BLOCK_MIN_EVALUATED = 20
# Below this, the rest of a sequence holding a block is off its columns too, so
# the whole sequence goes. Above it, the block sits on a native contig and only
# the block goes.
BLOCK_REST_MATCH = 0.85

ACTION_REPORT = "report_only"
ACTION_INVESTIGATE = "investigate"


def _extract_taxa(header):
    """Extract taxa id from FASTA header."""
    parts = header.split("|")
    return parts[2] if len(parts) > 2 else ""


def _carries(span, length):
    """Is this hit long enough to say anything about a sequence of this length?"""
    return span >= MIN_HIT_BP or (
        length > 0 and span / length >= MIN_HIT_COVERAGE
    )


def _seq_depth(header):
    """Node count from the header, the stand-in for read depth.

    Genome-derived headers carry no count; those return None and are exempt.
    """
    parts = header.split("|")
    if len(parts) < 5:
        return None
    try:
        return int(parts[4])
    except ValueError:
        return None


def _seq_key(header, seq):
    """Stable BLAST id for one sequence: its taxa plus a digest of its nodes and sequence.

    Numbering by position instead makes every id depend on every sequence
    ahead of it, so one kick upstream silently re-points a cached hit table at
    the wrong sequences. Keyed this way an id follows its own sequence, and a
    cached hit for a sequence that no longer exists, or has changed under the
    same header, simply finds no match. Nodes are unique within a gene; the
    digest only has to stay unique there.
    """
    parts = header.split("|")
    taxa = parts[2] if len(parts) > 2 else ""
    nodes = "|".join(parts[3:])
    digest = blake2b(f"{nodes}\0{seq}".encode(), digest_size=4).hexdigest()
    return f"{taxa}_{digest}"
def _format_filtered_result_txt(filtered_result):
    """Build a readable txt log entry for one kick decision."""
    return (
        f"Gene: {filtered_result['gene']}\n"
        f"Identity: {filtered_result['identity_pct']:.2f}%\n"
        f"Kept Header: {filtered_result['kept_header']}\n"
        f"Kept Taxa: {filtered_result['kept_taxa']}\n"
        f"Kept Length: {filtered_result['kept_length_bp']} bp\n"
        f"Kept Match: ({filtered_result['kept_match_start']}, {filtered_result['kept_match_end']}) "
        f"[{filtered_result['kept_match_span_bp']} bp; {filtered_result['kept_match_coverage_pct']:.2f}% coverage]\n"
        f"Kicked Header: {filtered_result['kicked_header']}\n"
        f"Kicked Taxa: {filtered_result['kicked_taxa']}\n"
        f"Kicked Length: {filtered_result['kicked_length_bp']} bp\n"
        f"Kicked Match: ({filtered_result['kicked_match_start']}, {filtered_result['kicked_match_end']}) "
        f"[{filtered_result['kicked_match_span_bp']} bp; {filtered_result['kicked_match_coverage_pct']:.2f}% coverage]\n"
        f"Length Delta (Kept-Kicked): {filtered_result['length_delta_bp']} bp\n"
        "\n"
    )


def _write_similarity_results(outfile, log_format, filtered_results, csv_writer=None):
    """Write formatted similarity records to file."""
    if not filtered_results:
        return
    if log_format == "csv":
        csv_writer.writerows(filtered_results)
        return
    for filtered_result in filtered_results:
        outfile.write(_format_filtered_result_txt(filtered_result))


# Whitelisted taxa, exempt from the screen. Published to workers through the
# pool initializer rather than copied onto every job.
_CC_EXTERNAL = frozenset()
# Library pairs pass 1 called contamination, published the same way.
_CC_PAIRS = frozenset()


def _init_cc_worker(external, pairs=frozenset()):
    global _CC_EXTERNAL, _CC_PAIRS
    _CC_EXTERNAL = external
    _CC_PAIRS = pairs


def _run_blast(gene_file, blast_db_path, sequences, overwrite):
    """Build the per-gene BLAST db and run the all-vs-all search, with cache.

    blastn is asked for a low identity floor on purpose. The signal here is a
    taxon pair's *median* identity across loci, so the ordinary divergence
    between the pair has to be visible; a 99% floor truncates the distribution
    exactly where the baseline lives and leaves only its 100% tail, which
    conservation and contamination both produce. ``overwrite`` forces a rebuild
    when the blastn command changes.
    """
    gene_db_path = os.path.join(blast_db_path, gene_file)
    os.makedirs(gene_db_path, exist_ok=True)
    db_path = os.path.join(gene_db_path, "current_db")
    blast_path = os.path.join(gene_db_path, f"{gene_file}_blast_results.tsv.gz")

    if not overwrite and _cache_covers(blast_path, sequences):
        _ensure_strong(blast_path)
        _drop_stale_artifacts(blast_db_path, gene_file)
        return blast_path

    with NamedTemporaryFile() as tmp_seqs, NamedTemporaryFile() as tmp_hits:
        write_fasta(tmp_seqs.name, sequences.items())

        run_tool(
            [
                "makeblastdb",
                "-in",
                tmp_seqs.name,
                "-dbtype",
                "nucl",
                "-out",
                db_path,
            ],
            stdout=subprocess.DEVNULL,
        )
        run_tool(
            [
                "blastn",
                "-query",
                tmp_seqs.name,
                "-db",
                db_path,
                "-out",
                tmp_hits.name,
                "-outfmt",
                "6 qseqid sseqid pident qstart qend sstart send",
                "-perc_identity",
                str(BLAST_IDENTITY),
                # blastn defaults to 500, which silently truncates hits in the
                # densest genes. Every sequence in the gene is a legitimate
                # target here, so raise the ceiling above any realistic count.
                "-max_target_seqs",
                str(MAX_TARGET_SEQS),
                "-num_threads",
                "1",
            ],
            stdout=subprocess.DEVNULL,
        )
        _write_cache(blast_path, sequences, tmp_hits.name)

    _drop_stale_artifacts(blast_db_path, gene_file)
    return blast_path


def _drop_stale_artifacts(blast_db_path, gene_file):
    """Clear what an earlier run left beside this gene's cache.

    The db is only the means of producing the hits, and a rerun of an earlier
    stage invalidates it anyway. Called from every path that settles a gene,
    including the ones too small to search, so nothing is stranded.
    """
    gene_db_path = os.path.join(blast_db_path, gene_file)
    for leftover in glob(os.path.join(gene_db_path, "current_db.*")):
        os.remove(leftover)
    old_txt = os.path.join(gene_db_path, f"{gene_file}_blast_results.txt")
    if os.path.exists(old_txt):
        os.remove(old_txt)


def _write_cache(blast_path, sequences, hits_path):
    """Write the queried ids and then the hits, gzipped.

    A companion holds just the hits at or above OWN_GROUP_IDENTITY. Pass 1 needs
    every hit to find a pair's ordinary divergence, but pass 2 never looks
    below that bar, and on a divergent set the strong hits are a few percent
    of the table.
    """
    strong_path = _strong_path(blast_path)
    with isal_gzip.open(blast_path, "wt") as out, isal_gzip.open(strong_path, "wt") as strong:
        out.write(f"{_CACHE_HEADER}\t{len(sequences)}\n")
        for key in sequences:
            out.write(f"#\t{key}\n")
        with open(hits_path, "r") as hits:
            for line in hits:
                out.write(line)
                cols = line.split("\t", 3)
                if len(cols) > 2:
                    try:
                        if float(cols[2]) >= OWN_GROUP_IDENTITY:
                            strong.write(line)
                    except ValueError:
                        pass


def _strong_path(blast_path):
    """Companion holding only the hits pass 2 can act on."""
    return blast_path[: -len(".tsv.gz")] + "_strong.tsv.gz"


def _ensure_strong(blast_path):
    """Build the companion from a cache that predates it, without searching again."""
    strong_path = _strong_path(blast_path)
    if os.path.exists(strong_path):
        return
    with isal_gzip.open(strong_path, "wt") as strong:
        for line in _read_hits(blast_path):
            cols = line.split("\t", 3)
            if len(cols) > 2:
                try:
                    if float(cols[2]) >= OWN_GROUP_IDENTITY:
                        strong.write(line)
                except ValueError:
                    pass


def _cache_covers(blast_path, sequences):
    """Is every sequence we are about to query already in this cache?

    The ids hash their own sequences, so a cache holding all of them is
    answering about the same molecules whatever else has changed around it.
    Anything missing means the locus gained sequence and has to be rerun.
    """
    if not os.path.exists(blast_path):
        return False
    wanted = set(sequences)
    try:
        with isal_gzip.open(blast_path, "rt") as infile:
            first = infile.readline()
            if not first.startswith(_CACHE_HEADER):
                return False
            for line in infile:
                if not line.startswith("#\t"):
                    break
                wanted.discard(line[2:].rstrip("\n"))
    except (OSError, EOFError):
        return False
    return not wanted


def _read_hits(blast_path):
    """Yield the hit rows, skipping the id manifest."""
    with isal_gzip.open(blast_path, "rt") as infile:
        for line in infile:
            if line.startswith("#"):
                continue
            yield line


def _read_strong_hits(blast_path):
    """Yield only the hits pass 2 can act on, from the companion if written."""
    strong_path = _strong_path(blast_path)
    if os.path.exists(strong_path):
        with isal_gzip.open(strong_path, "rt") as infile:
            for line in infile:
                yield line
        return
    yield from _read_hits(blast_path)


def _scan_blast_results(gene_file, blast_path, sequences, original_seq_names):
    """Record the best hit per taxon pair for this locus. Nothing is judged here.

    A single hit carries almost no information: two congeners share long exact
    stretches by descent all the time, so neither identity nor alignment length
    separates contamination from conservation on its own. What does separate
    them is the pair's own baseline -- the median identity across every locus
    the two taxa share. Ordinary congeners sit well below 100%; a pair that is
    the same sample, or heavily cross-contaminated, sits at 100% everywhere.

    So this collects, and :func:`_aggregate_pairs` decides. Each pair comes
    back as ``(taxa_a, taxa_b, identity, span)``.
    """
    best = {}

    for line in _read_hits(blast_path):
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 7:
            continue
        id_a, id_b = cols[0], cols[1]
        if id_a == id_b:
            continue
        if id_a not in original_seq_names or id_b not in original_seq_names:
            continue

        header_a, header_b = original_seq_names[id_a], original_seq_names[id_b]
        taxa_a, taxa_b = _extract_taxa(header_a), _extract_taxa(header_b)
        if taxa_a == taxa_b:
            continue

        start_a, end_a = int(cols[3]), int(cols[4])
        start_b, end_b = int(cols[5]), int(cols[6])
        span_a = abs(end_a - start_a) + 1
        span_b = abs(end_b - start_b) + 1
        if min(span_a, span_b) < MIN_HIT_BP:
            continue

        len_a, len_b = len(sequences[id_a]), len(sequences[id_b])
        if not len_a or not len_b:
            continue
        identity = float(cols[2])

        key = tuple(sorted((taxa_a, taxa_b)))
        prev = best.get(key)
        if prev is not None and prev[0] >= identity:
            continue
        best[key] = (identity, min(span_a, span_b))
    return [(a, b, identity, span) for (a, b), (identity, span) in best.items()]


@log_worker_errors
def scan_gene(gene_file, blast_db_path, nt_raw_input, overwrite=False):
    """Pass 1 (per-folder mode): gather identity evidence for one gene."""
    gene_path = os.path.join(nt_raw_input, gene_file)

    sequences = {}
    original_seq_names = {}
    tax_ids = set()
    tax_bp = Counter()
    tax_depth = defaultdict(Counter)
    for header, seq in parse_fasta(gene_path):
        key = _seq_key(header, seq)
        sequences[key] = seq
        original_seq_names[key] = header
        taxa = _extract_taxa(header)
        tax_ids.add(taxa)
        tax_bp[taxa] += len(seq)
        d = _seq_depth(header)
        if d is not None:
            tax_depth[taxa][d] += 1

    if len(sequences) < 2:
        _drop_stale_artifacts(blast_db_path, gene_file)
        return gene_file, [], tax_bp, tax_ids, tax_depth

    blast_path = _run_blast(gene_file, blast_db_path, sequences, overwrite)
    events = _scan_blast_results(
        gene_file, blast_path, sequences, original_seq_names
    )
    return gene_file, events, tax_bp, tax_ids, tax_depth


@log_worker_errors
def scan_gene_global(gene_file, input_folders, blast_db_path, overwrite=False):
    """Pass 1 (global mode): one BLAST for this gene across all folders."""
    sequences = {}
    original_seq_names = {}
    tax_ids = set()
    tax_bp = Counter()
    tax_depth = defaultdict(Counter)

    for folder in input_folders:
        gene_path = os.path.join(folder, "nt", gene_file)
        if not os.path.exists(gene_path):
            continue
        for header, seq in parse_fasta(gene_path):
            key = _seq_key(header, seq)
            sequences[key] = seq
            original_seq_names[key] = header
            taxa = _extract_taxa(header)
            tax_ids.add(taxa)
            tax_bp[taxa] += len(seq)
            d = _seq_depth(header)
            if d is not None:
                tax_depth[taxa][d] += 1

    if len(sequences) < 2:
        _drop_stale_artifacts(blast_db_path, gene_file)
        return gene_file, [], tax_bp, tax_ids, tax_depth

    blast_path = _run_blast(gene_file, blast_db_path, sequences, overwrite)
    events = _scan_blast_results(
        gene_file, blast_path, sequences, original_seq_names
    )
    return gene_file, events, tax_bp, tax_ids, tax_depth


def _entity_groups(pair_rows, group_data, all_tax_ids):
    """Map each taxon to its entity.

    The group column of ``--names`` when given, otherwise the connected
    components of the coverage graph, so the outlier pass has a group to
    compare against either way. A taxon with no partner is its own group and is
    never judged below.
    """
    if group_data:
        return {t: group_data.get(t, t) for t in all_tax_ids}
    parent = {t: t for t in all_tax_ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for row in pair_rows:
        if float(row["coverage"]) < SAME_ENTITY_COVERAGE:
            continue
        a, b = find(row["taxa_a"]), find(row["taxa_b"])
        if a != b:
            parent[a] = b
    return {t: find(t) for t in parent}


@log_worker_errors
def _contaminated_pairs(pair_rows):
    """Library pairs pass 1 called contamination."""
    return frozenset(
        frozenset((row["taxa_a"], row["taxa_b"]))
        for row in pair_rows
        if row["classification"] == CLASS_CONTAMINATION
    )


def outlier_gene(gene_file, sources, blast_db_path, groups, depth_floor):
    """Pass 2: sequences at this locus that belong to somebody else.

    Asks of each sequence whether it resembles its own group or another one.
    Unlike the pairwise view this needs no median and no minimum locus count: a
    single sequence sitting inside another group's cluster is the whole signal.
    """
    seqs, names = _load_gene(gene_file, sources)
    blast_path = os.path.join(blast_db_path, gene_file, f"{gene_file}_blast_results.tsv.gz")
    if len(seqs) < 2 or not os.path.exists(blast_path):
        return []

    present = defaultdict(set)
    for header in names.values():
        taxa = _extract_taxa(header)
        if taxa in _CC_EXTERNAL:
            continue
        group = groups.get(taxa)
        if group is not None:
            present[group].add(taxa)

    other = defaultdict(float)
    own_support = defaultdict(set)
    own_best = defaultdict(float)
    paired = defaultdict(float)
    donor = {}
    paired_donor = {}
    mixed_taxa = set()
    longer = {}
    for line in _read_strong_hits(blast_path):
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 7 or cols[0] == cols[1]:
            continue
        header_a, header_b = names.get(cols[0]), names.get(cols[1])
        if header_a is None or header_b is None:
            continue
        taxa_a, taxa_b = _extract_taxa(header_a), _extract_taxa(header_b)
        if taxa_a == taxa_b:
            continue
        if taxa_a in _CC_EXTERNAL or taxa_b in _CC_EXTERNAL:
            continue
        start_a, end_a = int(cols[3]), int(cols[4])
        start_b, end_b = int(cols[5]), int(cols[6])
        span_a, span_b = abs(end_a - start_a) + 1, abs(end_b - start_b) + 1
        len_a, len_b = len(seqs[cols[0]]), len(seqs[cols[1]])

        group_a, group_b = groups.get(taxa_a), groups.get(taxa_b)
        if group_a is None or group_b is None:
            continue
        identity = float(cols[2])
        side_a = (header_a, taxa_a, len_a, start_a, end_a, span_a)
        side_b = (header_b, taxa_b, len_b, start_b, end_b, span_b)
        for group, other_group, mine, theirs in (
            (group_a, group_b, side_a, side_b),
            (group_b, group_a, side_b, side_a),
        ):
            header = mine[0]
            if not _carries(mine[5], mine[2]):
                # Long enough to say something about this sequence, which is
                # not the same question as whether it says anything about the
                # one it matched.
                continue
            if group == other_group:
                if identity >= OWN_GROUP_IDENTITY:
                    own_support[header].add(theirs[1])
                    own_best[header] = max(own_best[header], identity)
            elif mine[2] and mine[5] / mine[2] >= OUTLIER_COVERAGE:
                if identity > other[header]:
                    other[header] = identity
                    donor[header] = (mine, theirs)
                their_depth = _seq_depth(theirs[0])
                if identity >= IDENTICAL and their_depth is not None:
                    my_depth = _seq_depth(header)
                    if my_depth is not None:
                        mixed_taxa.add(mine[1])
                        if (
                            identity >= MIXED_IDENTITY
                            and theirs[2] >= MIXED_LENGTH_RATIO * mine[2]
                            and their_depth >= my_depth
                            and identity > longer.get(header, (0,))[0]
                        ):
                            longer[header] = (identity, mine, theirs)
                if (
                    identity > paired[header]
                    and frozenset((mine[1], theirs[1])) in _CC_PAIRS
                ):
                    paired[header] = identity
                    paired_donor[header] = (mine, theirs)

    out = []
    for header, best_other in other.items():
        taxa = _extract_taxa(header)
        floor = depth_floor.get(taxa)
        seq_depth = _seq_depth(header)
        measured = floor is not None and seq_depth is not None
        deep = measured and seq_depth >= floor
        mates = len(present.get(groups.get(taxa), ())) - 1
        # Its own group can speak for it, so both have to agree: the group no
        # longer recognises it, and it is too shallow to be the library's own.
        # A sequence carrying no depth is judged on the group alone. With one
        # library per organism there is nothing of its own to compare against.
        # Depth decides where the library is deep enough for the ratio to mean
        # anything; where it is not, identity and span are all there is, and a
        # lone library is the case contamination is least likely to be caught
        # any other way.
        if mates > 0 and len(own_support[header]) >= OWN_GROUP_SUPPORT * mates:
            continue
        rule = "outlier"
        if best_other >= IDENTICAL and not deep:
            mine, theirs = donor[header]
        elif (
            measured
            and seq_depth < floor / OUTLIER_DEPTH
            and paired[header] >= CONTAM_PAIR_IDENTITY
            and paired[header] >= own_best[header] + CONTAM_PAIR_MARGIN
        ):
            # Under the library's median depth, from a pair already judged
            # contaminated, and closer to the donor than to its own group.
            mine, theirs = paired_donor[header]
            best_other = paired[header]
        elif header in longer:
            # Kept only if the library turns out to be mixed (_judge_outliers).
            best_other, mine, theirs = longer[header]
            rule = "length"
        else:
            continue
        out.append({
            "gene": gene_file,
            "header": header,
            "taxa": taxa,
            "donor": theirs[1],
            "identity": best_other,
            "kicked": mine,
            "kept": theirs,
            "rule": rule,
        })
    # one marker per library holding an IDENTICAL read-donor sequence here
    out.extend({"gene": gene_file, "taxa": t, "rule": "mixed_locus"} for t in mixed_taxa)
    return out


def _load_gene(gene_file, sources):
    """Read one gene from every source folder, numbered as the BLAST db was."""
    seqs, names = {}, {}
    for source in sources:
        path = os.path.join(source, gene_file)
        if not os.path.exists(path):
            continue
        for header, seq in parse_fasta(path):
            key = _seq_key(header, seq)
            seqs[key] = seq
            names[key] = header
    return seqs, names


def _scan_job(job):
    return scan_gene(*job)


def _scan_job_global(job):
    return scan_gene_global(*job)


def _fold_scans(results):
    """Reduce per-gene scan results as they arrive, so no gene's hits outlive it.

    Returns per-pair identities, per-pair longest hit, the libraries seen, loci
    per library and node counts per library.
    """
    identities = defaultdict(lambda: array("d"))
    longest = Counter()
    all_tax_ids = set()
    loci_per_taxon = Counter()
    depths = defaultdict(Counter)
    for result in results:
        if result is None:
            continue
        _gene_file, events, _tax_bp, tax_ids, tax_depth = result
        all_tax_ids.update(tax_ids)
        for taxa in tax_ids:
            loci_per_taxon[taxa] += 1
        for taxa, counts in tax_depth.items():
            depths[taxa].update(counts)
        for taxa_a, taxa_b, identity, span in events:
            key = (intern(taxa_a), intern(taxa_b))
            identities[key].append(identity)
            if span > longest[key]:
                longest[key] = span
    return identities, longest, all_tax_ids, loci_per_taxon, depths


def _depth_floors(per):
    """Per-library depth below which a sequence is too shallow to be its own.

    A library with no depths -- genome input -- gets no floor and is exempt.
    """
    floors = {}
    for taxa, counts in per.items():
        total = sum(counts.values())
        if not total:
            continue
        seen = 0
        for depth in sorted(counts):
            seen += counts[depth]
            if seen * 2 >= total:
                floors[taxa] = depth * OUTLIER_DEPTH
                break
    return floors


def _judge_outliers(records, total_by_taxa):
    """Pass 3: is the library wrong, or only some of its loci?

    A library whose loci are mostly outliers is not contaminated, it is
    mislabelled -- kicking it locus by locus would delete it and leave the label
    standing. Those are reported; everything else is kicked.

    Counted in loci on both sides. Counting outlier contigs against loci
    present rates a library by how fragmented its assembly is: several short
    contaminated contigs at one locus score several times over, and the share
    can pass 1.0.
    """
    mixed_loci = defaultdict(set)
    for rec in records:
        if rec["rule"] == "mixed_locus":
            mixed_loci[rec["taxa"]].add(rec["gene"])
    mixed = {
        taxa: (len(loci), total_by_taxa.get(taxa, 0), len(loci) / total_by_taxa[taxa])
        for taxa, loci in mixed_loci.items()
        if total_by_taxa.get(taxa) and len(loci) / total_by_taxa[taxa] >= MIXED_FRACTION
    }
    by_taxa = defaultdict(list)
    for rec in records:
        if rec["rule"] == "outlier" or (rec["rule"] == "length" and rec["taxa"] in mixed):
            by_taxa[rec["taxa"]].append(rec)

    kicks_by_gene = defaultdict(set)
    taxa_kicks = Counter()
    kick_stats = defaultdict(Counter)
    suspect = []
    for taxa, recs in by_taxa.items():
        total = total_by_taxa.get(taxa, 0)
        # the mislabel test reads the ordinary outliers only: a mixed library is
        # foreign at many loci by definition
        hit_loci = {rec["gene"] for rec in recs if rec["rule"] == "outlier"}
        share = len(hit_loci) / total if total else 0.0
        if share >= MISLABEL_FRACTION:
            suspect.append((taxa, len(hit_loci), total, share))
            continue
        for rec in recs:
            kicks_by_gene[rec["gene"]].add(rec["header"])
            taxa_kicks[taxa] += 1
            kick_stats[taxa][rec["donor"]] += 1
    return kicks_by_gene, taxa_kicks, kick_stats, sorted(suspect, key=lambda x: -x[3]), mixed


def _outlier_log(records, kicks_by_gene):
    """Similarity-log rows for the sequences actually removed."""
    rows = []
    for rec in records:
        if rec["header"] not in kicks_by_gene.get(rec["gene"], ()):
            continue
        (kh, kt, klen, kstart, kend, kspan) = rec["kicked"]
        (ph, pt, plen, pstart, pend, pspan) = rec["kept"]
        rows.append({
            "gene": rec["gene"],
            "identity_pct": round(rec["identity"], 2),
            "kept_header": ph,
            "kept_taxa": pt,
            "kept_length_bp": plen,
            "kept_match_start": pstart,
            "kept_match_end": pend,
            "kept_match_span_bp": pspan,
            "kept_match_coverage_pct": round(100 * pspan / plen, 2) if plen else 0.0,
            "kicked_header": kh,
            "kicked_taxa": kt,
            "kicked_length_bp": klen,
            "kicked_match_start": kstart,
            "kicked_match_end": kend,
            "kicked_match_span_bp": kspan,
            "kicked_match_coverage_pct": round(100 * kspan / klen, 2) if klen else 0.0,
            "length_delta_bp": plen - klen,
        })
    return rows


def _summarise_outliers(records, kicks_by_gene, suspect, mixed=None):
    """Console summary of pass 2: what was removed, and what needs a human."""
    kicked = sum(len(v) for v in kicks_by_gene.values())
    by_length = sum(r["rule"] == "length" and r["header"] in kicks_by_gene.get(r["gene"], ())
                    for r in records)
    libs = len({r["taxa"] for r in records})
    print(f"\nOutlier sequences: {len(records)} across {libs} libraries; "
          f"{kicked} removed, {by_length} of them by the mixed-library length rule")
    flows = Counter((r["taxa"], r["donor"]) for r in records
                    if r["header"] in kicks_by_gene.get(r["gene"], ()))
    for (a, b), n in flows.most_common(10):
        print(f"   {n:>5}  {a} <- {b}")
    if suspect:
        print("\nLibraries that are mostly outliers -- mislabelled, not "
              "contaminated; nothing removed:")
        for taxa, n, total, share in suspect[:20]:
            print(f"   {100*share:>5.1f}%  {n}/{total}  {taxa}")
    if mixed:
        removed = Counter(r["taxa"] for r in records if r["rule"] == "length"
                          and r["header"] in kicks_by_gene.get(r["gene"], ()))
        print(f"\nMixed libraries (>= {100*MIXED_FRACTION:.0f}% of loci hold another group's "
              "sequence; review them):")
        for taxa, (n, total, share) in sorted(mixed.items(), key=lambda kv: -kv[1][2]):
            print(f"   {100*share:>5.1f}%  {n}/{total}  {taxa}  ({removed[taxa]} removed by length)")


def _aggregate_pairs(
    identities, longest, loci_per_taxon, external, batch_map, taxonomy_data, group_data
):
    """Judge each taxon pair, then remove the loci that carry foreign molecules.

    One sample under two names matches its twin at nearly every locus it has;
    contamination matches only where the stray molecules landed. So the
    discriminator is locus coverage, not identity, which puts both at 100%.

    Coverage needs no ``--names`` and works on ungrouped input; names, where
    given, declare entities outright.
    """
    pair_rows = []

    for key in sorted(identities):
        taxa_a, taxa_b = key
        # Either side is enough: a whitelisted taxon is never kicked and never
        # kicks, which is what --whitelist promises. Not worth a report row
        # either -- a panel with 160 reference genomes buries the findings.
        if taxa_a in external or taxa_b in external:
            continue
        ids = sorted(identities[key])
        shared = len(ids)
        median_id = statistics.median(ids)
        frac100 = sum(1 for x in ids if x >= 99.9) / len(ids)
        batch_a, batch_b = _batch_of(taxa_a, batch_map), _batch_of(taxa_b, batch_map)

        name_a = taxonomy_data.get(taxa_a, "")
        name_b = taxonomy_data.get(taxa_b, "")
        # The group declares an entity; coverage detects one, and where the two
        # disagree the labels have been the coarser of the pair.
        group_a = group_data.get(taxa_a, "")
        group_b = group_data.get(taxa_b, "")
        declared_same = bool(group_a) and group_a == group_b

        loci_a = loci_per_taxon.get(taxa_a, 0)
        loci_b = loci_per_taxon.get(taxa_b, 0)
        smaller = min(loci_a, loci_b)
        coverage = shared / smaller if smaller else 0.0
        identical = sum(1 for x in ids if x >= IDENTICAL)

        if declared_same:
            classification = CLASS_SAME_ENTITY
        elif coverage >= SAME_ENTITY_COVERAGE:
            classification = CLASS_SAME_ENTITY
        elif shared < MIN_LOCI:
            # Before the median can say anything it has to be a median. Pairs
            # sharing a handful of loci are where the noise lives.
            classification = CLASS_SPARSE
        elif median_id >= CONTAM_MEDIAN and identical:
            classification = CLASS_CONTAMINATION
        else:
            classification = CLASS_NORMAL

        action = ACTION_REPORT
        if classification == CLASS_SAME_ENTITY and not declared_same:
            # Relabel, drop or re-extract: sequence cannot say which.
            action = ACTION_INVESTIGATE

        pair_rows.append(
            {
                "taxa_a": taxa_a,
                "name_a": name_a,
                "batch_a": batch_a,
                "taxa_b": taxa_b,
                "name_b": name_b,
                "batch_b": batch_b,
                "same_batch": "yes" if batch_a == batch_b else "no",
                "loci_shared": shared,
                "loci_a": loci_a,
                "loci_b": loci_b,
                "coverage": round(coverage, 4),
                "identical_loci": identical,
                "median_identity": round(median_id, 3),
                "min_identity": round(ids[0], 3),
                "frac_loci_at_100": round(frac100, 4),
                "max_hit_bp": longest[key],
                "classification": classification,
                "action": action,
            }
        )

    pair_rows.sort(key=lambda r: (-r["median_identity"], -r["loci_shared"]))
    return pair_rows
def _filter_to(in_path, out_path, kicked_headers, compress):
    """Write ``in_path`` minus ``kicked_headers``; drop the output if empty."""
    if not os.path.exists(in_path):
        if os.path.exists(out_path):
            os.remove(out_path)
        return False
    records = [
        (header, seq)
        for header, seq in parse_fasta(in_path)
        if header not in kicked_headers
    ]
    if not records:
        # Avoid empty output file (breaks merge)
        if os.path.exists(out_path):
            os.remove(out_path)
        return False
    write_fasta(out_path, records, compress)
    return True


@log_worker_errors
def apply_gene(
    gene_file,
    kicked_headers,
    nt_input,
    aa_input,
    aa_align_input,
    nt_align_input,
    nt_output,
    aa_output,
    compress,
):
    """Pass 2 (per-folder mode): write one gene's outputs minus the kicks."""
    nt_final_path = (
        os.path.join(nt_align_input, gene_file)
        if os.path.exists(os.path.join(nt_align_input, gene_file))
        else os.path.join(nt_input, gene_file)
    )
    # The AA file still holds the references, so it would be written alone and
    # merge would look for an NT partner that is not there.
    if not _filter_to(
        nt_final_path,
        os.path.join(nt_output, gene_file),
        kicked_headers,
        compress,
    ):
        return True

    aa_gene_file = gene_file.replace(".nt.", ".aa.")
    aa_in_path = (
        os.path.join(aa_align_input, aa_gene_file)
        if os.path.exists(os.path.join(aa_align_input, aa_gene_file))
        else os.path.join(aa_input, aa_gene_file)
    )
    _filter_to(
        aa_in_path,
        os.path.join(aa_output, aa_gene_file),
        kicked_headers,
        compress,
    )
    return True


@log_worker_errors
def apply_gene_global(gene_file, input_folders, kicked_headers, compress):
    """Pass 2 (global mode): write the gene back into every folder holding it."""
    for folder in input_folders:
        nt_input = os.path.join(folder, "nt")
        if not os.path.exists(os.path.join(nt_input, gene_file)):
            continue

        nt_output = os.path.join(folder, "nt_blasted")
        aa_output = os.path.join(folder, "aa_blasted")
        aa_input = os.path.join(folder, "aa")
        aa_align_input = os.path.join(folder, "align", "aa")
        nt_align_input = os.path.join(folder, "align", "nt")

        nt_out_path = os.path.join(nt_output, gene_file)
        nt_final_path = (
            os.path.join(nt_align_input, gene_file)
            if os.path.exists(os.path.join(nt_align_input, gene_file))
            else os.path.join(nt_input, gene_file)
        )
        aa_gene_file = gene_file.replace(".nt.", ".aa.")
        aa_out_path = os.path.join(aa_output, aa_gene_file)
        aa_in_path = (
            os.path.join(aa_align_input, aa_gene_file)
            if os.path.exists(os.path.join(aa_align_input, aa_gene_file))
            else os.path.join(aa_input, aa_gene_file)
        )

        # If no NT survived for this folder+gene, remove BOTH outputs
        if not _filter_to(nt_final_path, nt_out_path, kicked_headers, compress):
            if os.path.exists(aa_out_path):
                os.remove(aa_out_path)
            continue
        _filter_to(aa_in_path, aa_out_path, kicked_headers, compress)
    return True


_BASE_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate(b"ACGT"):
    _BASE_CODE[_c] = _i


def _base_codes(seq):
    return _BASE_CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]


def _kmer_windows(row):
    """Start column and value of every BLOCK_K-mer holding only ACGT."""
    n = len(row)
    none = (np.empty(0, np.int64), np.empty(0, np.uint64))
    if n < BLOCK_K:
        return none
    bad = row >= 4
    seen = np.concatenate(([0], np.cumsum(bad)))
    clean = np.flatnonzero(seen[BLOCK_K:] == seen[:-BLOCK_K])
    if not len(clean):
        return none
    powers = np.uint64(4) ** np.arange(BLOCK_K - 1, -1, -1, dtype=np.uint64)
    values = np.lib.stride_tricks.sliding_window_view(row, BLOCK_K)[clean].astype(np.uint64) @ powers
    return clean, values


def _shared_kmers(gene_file, input_folders, groups):
    """K-mers two or more groups hold at this gene, and how many libraries of each."""
    held = defaultdict(lambda: defaultdict(list))
    for folder in input_folders:
        path = os.path.join(folder, "nt_blasted", gene_file)
        if not os.path.exists(path):
            continue
        for header, seq in parse_fasta(path):
            taxa = _extract_taxa(header)
            if header.endswith(".") or taxa in _CC_EXTERNAL or taxa not in groups:
                continue
            _, values = _kmer_windows(_base_codes(seq))
            if len(values):
                held[groups[taxa]][taxa].append(values)
    if len(held) < 2:
        return None
    order = sorted(held)
    tables = []
    for group in order:
        per_taxa = [np.unique(np.concatenate(v)) for v in held[group].values()]
        tables.append(np.unique(np.concatenate(per_taxa), return_counts=True))
    values, seen_in = np.unique(np.concatenate([t[0] for t in tables]), return_counts=True)
    shared = values[seen_in >= 2]
    if not len(shared):
        return None
    holders = np.zeros((len(shared), len(order)), dtype=float)
    for i, (kmers, counts) in enumerate(tables):
        pos = np.searchsorted(kmers, shared).clip(max=len(kmers) - 1)
        hit = kmers[pos] == shared
        holders[hit, i] = counts[pos[hit]]
    return order, shared, holders


def _column_match(row, cols, counts):
    """Rows matching the majority of the other rows, and rows that could be judged."""
    cols = cols[row[cols] < 4]
    if not len(cols):
        return 0, 0
    bases = row[cols]
    others = counts[:, cols].copy()
    others[bases, np.arange(len(cols))] -= 1
    judged = others.sum(0) >= 2
    match = judged & (others[bases, np.arange(len(cols))] == others.max(0))
    return int(match.sum()), int(judged.sum())


def _foreign_blocks(row, own, panel, group_size, counts):
    """Yield (first column, last column, donor group) for each foreign block on a row."""
    order, shared, holders = panel
    if own not in order:
        return
    start, values = _kmer_windows(row)
    if not len(values):
        return
    pos = np.searchsorted(shared, values).clip(max=len(shared) - 1)
    hit = shared[pos] == values
    if not hit.any():
        return
    start, held = start[hit], holders[pos[hit]].copy()
    d = order.index(own)
    size = np.array([group_size[g] for g in order], dtype=float)
    # the row's own library always holds its own k-mers
    own_share = np.maximum(held[:, d] - 1, 0) / max(1, size[d] - 1)
    held[:, d] = 0
    share = held / size
    top = share.argmax(1)
    donors = held[np.arange(len(top)), top]
    best = share[np.arange(len(top)), top]
    foreign = (donors >= BLOCK_DONORS) & (best > own_share) & (own_share < OWN_GROUP_SUPPORT)
    if not foreign.any():
        return
    start, top = start[foreign], top[foreign]
    cover = np.zeros(len(row) + 1, dtype=int)
    np.add.at(cover, start, 1)
    np.add.at(cover, start + BLOCK_K, -1)
    covered = np.flatnonzero(np.cumsum(cover)[:-1] > 0)
    for run in np.split(covered, np.flatnonzero(np.diff(covered) > BLOCK_MERGE_GAP + 1) + 1):
        cols = np.arange(run[0], run[-1] + 1)
        if (row[cols] < 4).sum() < BLOCK_MIN_BASES:
            continue
        match, judged = _column_match(row, cols, counts)
        if judged >= BLOCK_MIN_EVALUATED and match / judged < BLOCK_MATCH:
            inside = (start >= cols[0]) & (start <= cols[-1])
            yield int(cols[0]), int(cols[-1]), order[int(np.bincount(top[inside]).argmax())]


def _library_counts(reads, width):
    """Column base counts over one row per library, deepest sequence on top."""
    rows = defaultdict(lambda: np.full(width, 4, dtype=np.uint8))
    for header, seq in sorted(reads, key=lambda r: _seq_depth(r[0]) or 0):
        codes = _base_codes(seq)
        have = codes < 4
        rows[_extract_taxa(header)][have] = codes[have]
    matrix = np.array(list(rows.values()))
    return np.stack([(matrix == b).sum(0) for b in range(4)])


def block_gene(gene_file, input_folders, groups, group_size):
    """Pass 3: take this gene's foreign blocks out of nt_blasted and aa_blasted.

    A sequence that is mostly foreign, or whose remainder is also off its columns,
    goes whole. Otherwise whole codons of the block are gapped, so aa and nt stay
    in step and the native contig stays. Merge then runs on what is left.
    """
    panel = _shared_kmers(gene_file, input_folders, groups)
    if panel is None:
        return []
    out = []
    for folder in input_folders:
        nt_path = os.path.join(folder, "nt_blasted", gene_file)
        if not os.path.exists(nt_path):
            continue
        reads = list(parse_fasta(nt_path))
        widths = {len(seq) for _, seq in reads}
        if len(widths) != 1:
            continue
        counts = _library_counts(reads, widths.pop())
        kicked, cuts = set(), {}
        for header, seq in reads:
            taxa = _extract_taxa(header)
            if header.endswith(".") or taxa in _CC_EXTERNAL or taxa not in groups:
                continue
            row = _base_codes(seq)
            blocks = list(_foreign_blocks(row, groups[taxa], panel, group_size, counts))
            if not blocks:
                continue
            inside = np.zeros(len(row), dtype=bool)
            for first, last, _ in blocks:
                inside[first:last + 1] = True
            residues = row < 4
            match, judged = _column_match(row, np.flatnonzero(residues & ~inside), counts)
            whole = (
                (residues & inside).sum() >= OUTLIER_COVERAGE * residues.sum()
                or (judged >= BLOCK_MIN_EVALUATED and match / judged < BLOCK_REST_MATCH)
            )
            if whole:
                kicked.add(header)
            else:
                cuts[header] = [(first // 3, last // 3 + 1) for first, last, _ in blocks]
            for first, last, donor in blocks:
                out.append((gene_file, taxa, groups[taxa], donor, first, last,
                            int(residues[first:last + 1].sum()), "kick" if whole else "cut"))
        if not kicked and not cuts:
            continue
        aa_path = os.path.join(folder, "aa_blasted", gene_file.replace(".nt.", ".aa."))
        for path, step in ((nt_path, 3), (aa_path, 1)):
            if not os.path.exists(path):
                continue
            kept = []
            for header, seq in parse_fasta(path):
                if header in kicked:
                    continue
                if header in cuts:
                    row = bytearray(seq.encode())
                    for lo, hi in cuts[header]:
                        row[lo * step:hi * step] = b"-" * ((hi - lo) * step)
                    seq = row.decode()
                    if not seq.strip("-"):
                        continue
                kept.append((header, seq))
            if step == 3 and not kept:
                os.remove(nt_path)
                if os.path.exists(aa_path):
                    os.remove(aa_path)
                break
            write_fasta(path, kept, path.endswith(".gz"))
    return out


def remove_foreign_blocks(args, genes, groups, external):
    """Pass 3 over every gene, across all input folders."""
    group_size = Counter(groups.values())
    jobs = [(gene, args.INPUT, groups, group_size) for gene in genes]
    if args.processes <= 1:
        _init_cc_worker(external)
        blocks = [b for job in jobs for b in block_gene(*job)]
    else:
        with Pool(
            args.processes, initializer=_init_cc_worker, initargs=(external,)
        ) as pool:
            blocks = [b for batch in pool.starmap(block_gene, jobs) for b in batch]
    with open(os.path.join(args.INPUT[0], "foreign_blocks.global.csv"), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["gene", "taxa", "group", "donor", "first", "last", "bases", "action"])
        writer.writerows(blocks)
    print(f"Foreign blocks: {len(blocks)} across {len({b[1] for b in blocks})} libraries; "
          f"{sum(b[6] for b in blocks)} bases, "
          f"{sum(b[7] == 'kick' for b in blocks)} in sequences removed whole")


def _write_reports(
    out_root,
    suffix,
    similarity_log_format,
    pair_rows,
    filtered_results,
    taxa_kicks,
    kick_stats,
):
    """Emit the pair report, the per-event kick log, and the kick summaries."""
    with open(
        os.path.join(out_root, f"contam_pairs{suffix}.csv"), "w", newline=""
    ) as outfile:
        writer = csv.DictWriter(outfile, fieldnames=PAIR_REPORT_FIELDS)
        writer.writeheader()
        writer.writerows(pair_rows)

    similarity_log_path = os.path.join(
        out_root, f"99perc_similarity{suffix}.{similarity_log_format}"
    )
    open_kwargs = {"newline": ""} if similarity_log_format == "csv" else {}
    with open(similarity_log_path, "w", **open_kwargs) as outfile:
        csv_writer = None
        if similarity_log_format == "csv":
            csv_writer = csv.DictWriter(outfile, fieldnames=SIMILARITY_LOG_FIELDS)
            csv_writer.writeheader()
        _write_similarity_results(
            outfile, similarity_log_format, filtered_results, csv_writer=csv_writer
        )

    with open(os.path.join(out_root, f"kick_stats{suffix}.csv"), "w") as outfile:
        outfile.write("Kicked Taxa,Most Kicked By,Kicked By Count,Total Kicks Count\n")
        for kicked_taxa, kicked_counter in kick_stats.items():
            most_frequently_kicked = (
                kicked_counter.most_common(1)[0] if kicked_counter else ("", 0)
            )
            total = sum(kicked_counter.values())
            outfile.write(
                f"{kicked_taxa},{most_frequently_kicked[0]},{most_frequently_kicked[1]},{total}\n"
            )

    with open(os.path.join(out_root, f"99perc_kicks{suffix}.txt"), "w") as outfile:
        for taxa, count in taxa_kicks.most_common():
            outfile.write(f"{taxa},{count}\n")


def _write_names_template(names_file, all_tax_ids):
    """Create the label template when --names points at a missing file."""
    with open(names_file, "w") as nf:
        nf.write("id,name,group,batch\n")
        for tax_id in sorted(all_tax_ids):
            nf.write(f"{tax_id},,,\n")


def _cc_settings(args):
    """Resolve the shared taxa lists, thresholds and policy from args."""
    external = _load_whitelist(getattr(args, "whitelist", None))
    return external


def _summarise(pair_rows):
    """Console summary: the run's own identity distribution, then the outliers."""
    by_class = Counter(row["classification"] for row in pair_rows)
    scored = sorted(
        r["median_identity"] for r in pair_rows
        if r["classification"] != CLASS_SPARSE
    )
    print(f"Taxon pairs compared: {len(pair_rows)}")
    if scored:
        print(
            "Per-pair median identity across the run: "
            f"median {statistics.median(scored):.2f}%, "
            f"90th {scored[int(0.9 * (len(scored) - 1))]:.2f}%, "
            f"99th {scored[int(0.99 * (len(scored) - 1))]:.2f}%"
        )
    for classification, count in by_class.most_common():
        print(f"  {classification}: {count}")
    flagged = [r for r in pair_rows if r["action"] == ACTION_INVESTIGATE]
    if flagged:
        print("\nOne sample under two names -- investigate:")
        for r in flagged[:20]:
            print(
                f"  {r['median_identity']:7.2f}%  cov {r['coverage']:.2f}  "
                f"{r['loci_shared']:4d} loci  "
                f"{r['name_a'] or r['taxa_a']} ~ {r['name_b'] or r['taxa_b']}"
            )


def main(args):
    """Per-folder mode: run contamination filtering independently within each input folder.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    external = _cc_settings(args)
    taxonomy_data, group_data, batch_map, generate_names = _load_taxonomy(
        args.names
    )
    names_file = args.names
    similarity_log_format = getattr(args, "similarity_log_format", "txt")
    overwrite = getattr(args, "overwrite", False)
    initargs = (external,)

    # Define the input folder
    for input_folder in args.INPUT:
        nt_input = os.path.join(input_folder, "nt")
        aa_input = os.path.join(input_folder, "aa")
        aa_align_input = os.path.join(input_folder, "align", "aa")
        nt_align_input = os.path.join(input_folder, "align", "nt")

        nt_output, aa_output = _prepare_output_dirs(input_folder)

        genes = [
            i for i in os.listdir(nt_input) if i.endswith(".fa") or i.endswith(".fa.gz")
        ]

        blast_db_path = os.path.join(input_folder, "blast_dbs")
        os.makedirs(blast_db_path, exist_ok=True)

        # Pass 1 -- gather evidence. No sequence is removed here, because the
        # direction of a kick depends on totals that are only known once every
        # gene has been scanned.
        _init_cc_worker(*initargs)
        scan_jobs = [(gene, blast_db_path, nt_input, overwrite) for gene in genes]
        if args.processes <= 1:
            folded = _fold_scans(scan_gene(*job) for job in scan_jobs)
        else:
            with Pool(
                args.processes, initializer=_init_cc_worker, initargs=initargs
            ) as pool:
                folded = _fold_scans(pool.imap(_scan_job, scan_jobs, chunksize=4))
        identities, longest, all_tax_ids, total_by_taxa, depths = folded

        pair_rows = _aggregate_pairs(
            identities,
            longest,
            total_by_taxa,
            external,
            batch_map,
            taxonomy_data,
            group_data,
        )

        # Pass 2 -- what to remove. The pairwise pass only settled who is the
        # same organism; a sequence is removed for looking like somebody else.
        del identities, longest, folded
        groups = _entity_groups(pair_rows, group_data, all_tax_ids)
        depth_floor = _depth_floors(depths)
        initargs = (external, _contaminated_pairs(pair_rows))
        _init_cc_worker(*initargs)
        out_jobs = [(gene, [nt_input], blast_db_path, groups, depth_floor) for gene in genes]
        if args.processes <= 1:
            records = [r for job in out_jobs for r in outlier_gene(*job)]
        else:
            with Pool(
                args.processes, initializer=_init_cc_worker, initargs=initargs
            ) as pool:
                records = [r for b in pool.starmap(outlier_gene, out_jobs) for r in b]

        kicks_by_gene, taxa_kicks, kick_stats, suspect, mixed = _judge_outliers(
            records, total_by_taxa
        )
        records = [r for r in records if r["rule"] == "outlier" or (r["rule"] == "length" and r["taxa"] in mixed)]
        filtered_results = _outlier_log(records, kicks_by_gene)
        _summarise(pair_rows)
        _summarise_outliers(records, kicks_by_gene, suspect, mixed)

        # Pass 3 -- apply the decisions.
        apply_jobs = [
            (
                gene,
                kicks_by_gene.get(gene, frozenset()),
                nt_input,
                aa_input,
                aa_align_input,
                nt_align_input,
                nt_output,
                aa_output,
                args.compress,
            )
            for gene in genes
        ]
        if args.processes <= 1:
            for job in apply_jobs:
                apply_gene(*job)
        else:
            with Pool(args.processes) as pool:
                pool.starmap(apply_gene, apply_jobs)

        if generate_names and names_file is not None:
            _write_names_template(names_file, all_tax_ids)

        _write_reports(
            input_folder,
            "",
            similarity_log_format,
            pair_rows,
            filtered_results,
            taxa_kicks,
            kick_stats,
        )

    return True


def global_main(args):
    """Option A: one BLAST check per gene across all input folders.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    external = _cc_settings(args)
    taxonomy_data, group_data, batch_map, generate_names = _load_taxonomy(
        args.names
    )
    names_file = args.names
    similarity_log_format = getattr(args, "similarity_log_format", "txt")
    overwrite = getattr(args, "overwrite", False)
    initargs = (external,)

    # Prepare output dirs in all folders
    for folder in args.INPUT:
        _prepare_output_dirs(folder)

    # Union of genes across folders
    all_genes = set()
    for folder in args.INPUT:
        nt_dir = os.path.join(folder, "nt")
        if not os.path.isdir(nt_dir):
            continue
        for gene_file in os.listdir(nt_dir):
            if gene_file.endswith(".fa") or gene_file.endswith(".fa.gz"):
                all_genes.add(gene_file)
    genes = sorted(all_genes)

    # Global blast db cache (shared)
    blast_db_path = os.path.join(args.INPUT[0], "blast_dbs_global")
    os.makedirs(blast_db_path, exist_ok=True)

    _init_cc_worker(*initargs)
    scan_jobs = [(gene, args.INPUT, blast_db_path, overwrite) for gene in genes]
    if args.processes <= 1:
        folded = _fold_scans(scan_gene_global(*job) for job in scan_jobs)
    else:
        with Pool(
            args.processes, initializer=_init_cc_worker, initargs=initargs
        ) as pool:
            folded = _fold_scans(pool.imap(_scan_job_global, scan_jobs, chunksize=4))
    identities, longest, all_tax_ids, total_by_taxa, depths = folded

    pair_rows = _aggregate_pairs(
        identities,
        longest,
        total_by_taxa,
        external,
        batch_map,
        taxonomy_data,
        group_data,
    )

    # Pass 2 decides what to remove; the pairwise pass above only decided who
    # is the same organism. Rereading the cached blast output is cheap next to
    # producing it, and the groups it needs do not exist until pass 1 is done.
    del identities, longest, folded
    groups = _entity_groups(pair_rows, group_data, all_tax_ids)
    sources = [os.path.join(folder, "nt") for folder in args.INPUT]
    depth_floor = _depth_floors(depths)
    initargs = (external, _contaminated_pairs(pair_rows))
    _init_cc_worker(*initargs)
    out_jobs = [(gene, sources, blast_db_path, groups, depth_floor) for gene in genes]
    if args.processes <= 1:
        records = [r for job in out_jobs for r in outlier_gene(*job)]
    else:
        with Pool(
            args.processes, initializer=_init_cc_worker, initargs=initargs
        ) as pool:
            records = [r for batch in pool.starmap(outlier_gene, out_jobs) for r in batch]

    kicks_by_gene, taxa_kicks, kick_stats, suspect, mixed = _judge_outliers(
        records, total_by_taxa
    )
    records = [r for r in records if r["rule"] == "outlier" or (r["rule"] == "length" and r["taxa"] in mixed)]
    filtered_results = _outlier_log(records, kicks_by_gene)
    _summarise(pair_rows)
    _summarise_outliers(records, kicks_by_gene, suspect, mixed)

    apply_jobs = [
        (gene, args.INPUT, kicks_by_gene.get(gene, frozenset()), args.compress)
        for gene in genes
    ]
    if args.processes <= 1:
        for job in apply_jobs:
            apply_gene_global(*job)
    else:
        with Pool(args.processes) as pool:
            pool.starmap(apply_gene_global, apply_jobs)

    if getattr(args, "foreign_blocks", False):
        remove_foreign_blocks(args, genes, groups, external)

    out_root = args.INPUT[0]
    if generate_names and names_file is not None:
        _write_names_template(names_file, all_tax_ids)

    _write_reports(
        out_root,
        ".global",
        similarity_log_format,
        pair_rows,
        filtered_results,
        taxa_kicks,
        kick_stats,
    )

    return True
