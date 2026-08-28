import subprocess
from tempfile import NamedTemporaryFile

from .core import logv
from .common import run_tool
from isal import igzip
from collections import defaultdict
from os import devnull, makedirs, path, remove
from wrap_rocks import RocksDB
from msgspec import Struct
from sapphyre_tools import bio_revcomp


# Drop bathsearch hits worse than this E-value (E-value > this). The search call
# is left unchanged; the parser just skips the weak tail so those hits never
# enter the pipeline.
MAX_HIT_EVALUE = 1.0


class HmmHit(Struct):
    node: int
    score: float
    frame: int
    evalue: float | None
    qstart: int
    qend: int
    hmm_start: int | None
    hmm_end: int | None
    gene: str
    query: str
    uid: int | str | None
    seq: str = None
    cluster: int | None = None
    chomp_start: int | None = None
    chomp_end: int | None = None
    strand: str | None = None
    raw_node: int | None = None
    parent: str | None = None


def decode_bath_alignment(ali_from, ali_to, raw, chomp_len):
    """Decode one BATH alignment row into strand + sequence + genomic coords.

    Returns ``(strand_sign, sequence, qstart, qend)``, or ``None`` when the row
    should be skipped (out-of-bounds slice or empty sequence). The ``qstart``/
    ``qend`` carry the genomic-coord chomp offsets used by the genome
    (windows/exhaustive) paths; the reads path computes its own coords and does
    not use this helper.
    """
    if ali_from > ali_to:
        strand_sign = -1
        fwd_lo = ali_to - 1
        fwd_hi = ali_from
        if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
            return None
        sequence = bio_revcomp(raw[fwd_lo:fwd_hi])
        # Reporter's reverse chomp math (chomp_len - q + offset) bakes in
        # a shift that the OLD hmmsearch pipeline compensated for; without
        # it, BATH GFFs land 4 nt low on both endpoints. Subtract 2 from
        # the raw revcomp coords to push reporter's chomp_X up by 2 each.
        qstart = chomp_len - ali_from - 2
        qend = chomp_len - ali_to - 1
    else:
        strand_sign = 1
        fwd_lo = ali_from - 1
        fwd_hi = ali_to
        if fwd_lo < 0 or fwd_hi > chomp_len or fwd_lo >= fwd_hi:
            return None
        sequence = raw[fwd_lo:fwd_hi]
        # OLD hmmsearch baked a +frame offset into qstart for forward
        # hits; reporter relies on that to land on the right NT. BATH
        # gives 0-based clean coords, so add 1 on both endpoints.
        qstart = ali_from
        qend = ali_to + 1
    if not sequence:
        return None
    return strand_sign, sequence, qstart, qend


def full_sequence_override(raw, strand_sign):
    """Full-sequence map override: pad NT to a multiple of 3 and reset coords.

    Returns ``(sequence, qstart, qend)``.
    """
    full_seq = raw if strand_sign > 0 else bio_revcomp(raw)
    if len(full_seq) % 3 != 0:
        full_seq += "N" * (3 - len(full_seq) % 3)
    return full_seq, 0, len(full_seq)


def assign_genomic_coords(all_hits, original_coords, gene_based_results, klog, kick_log, all_rescued_uids):
    """Assign genomic chomp coords to each hit and collect per-gene results.

    Mutates ``gene_based_results`` (appends per gene), ``klog``/``kick_log``
    (extends), and ``all_rescued_uids`` (updates) in place. Shared by the
    windows + exhaustive genome paths.
    """
    for gene, hits, klogs, dkicks, rescued_uids in all_hits:
        if not gene:
            continue

        all_rescued_uids.update(rescued_uids)

        for hit in hits:
            parent, chomp_start, chomp_end, _, chomp_len = original_coords.get(
                str(hit.node), (None, None, None, None, None)
            )
            hit.parent = parent
            hit.raw_node = hit.node
            if hit.frame < 0:
                hit.strand = "-"
                hit.chomp_start = (chomp_len - hit.qend) + chomp_start
                hit.chomp_end = (chomp_len - hit.qstart) + chomp_start - 1
            else:
                hit.strand = "+"
                hit.chomp_start = hit.qstart + chomp_start
                hit.chomp_end = hit.qend + chomp_start - 1
            gene_based_results[gene].append(hit)

        klog.extend(klogs)
        kick_log.extend(dkicks)


def write_hmm_debug_logs(orthoset_root, gene_based_results, klog, kick_log, all_rescued_uids):
    """Write the hmmsearch debug logs + per-hit CSV under ``<orthoset_root>/logs``."""
    log_dir = path.join(orthoset_root, "logs")
    makedirs(log_dir, exist_ok=True)
    if len(klog) > 1:
        with open(path.join(log_dir, "hmmsearch.log"), "w") as f:
            f.write("\n".join(klog))
    if len(kick_log) > 1:
        with open(path.join(log_dir, "hmmsearch_kick.log"), "w") as f:
            f.write("\n".join(kick_log))

    csv_lines = ["Gene,Node,Frame,Score,Evalue,Qstart,Qend,HmmStart,HmmEnd,Scaffold,GenomicStart,GenomicEnd,Strand,Source"]
    for gene, hits in gene_based_results.items():
        for hit in hits:
            source = "rescued" if hit.uid in all_rescued_uids else "hmm"
            csv_lines.append(
                f"{hit.gene},{hit.node},{hit.frame},{hit.score},{hit.evalue},"
                f"{hit.qstart},{hit.qend},{hit.hmm_start},{hit.hmm_end},"
                f"{hit.parent},{hit.chomp_start},{hit.chomp_end},{hit.strand},{source}"
            )
    with open(path.join(log_dir, "hmmsearch_hits.csv"), "w") as f:
        f.write("\n".join(csv_lines))


def run_bath(gene, aln_file, nt_input_path, tbl_output, table, debug, hmm_output_folder, temp_dir):
    """Build a per-gene HMM and run BATH bathsearch against ``nt_input_path``.

    Writes hits to ``tbl_output``. bathbuild v2.0.0-rc1 misreads a single-MSA
    aligned FASTA as multi-MSA, so we build with HMMER3 ``hmmbuild`` (which has
    no codon-table option of its own) then ``bathconvert`` to BATH's ``.bhmm``,
    where the table is applied. Cleans up its temp ``.bhmm``/``.hmm`` files.

    The codon table (global ``-t/--table``) must be given to ``bathsearch`` as
    well: it defaults to ``--ct 1`` and aborts outright when that disagrees with
    the ``CODON TABLE`` baked into the model, so both flags come off the same
    ``ct`` local and cannot drift apart.

    TODO: BATH >= 2.0 fixes the single-MSA misread, so once the cluster has rc4
    the hmmbuild + bathconvert pair collapses to a single
    ``bathbuild --informat afa --ct <ct>`` call (``--informat afa`` is required;
    BATH 2.0 will not autodetect aligned FASTA, and bathbuild has no ``--amino``).
    """
    ct = str(table or 1)
    with NamedTemporaryFile(dir=temp_dir, suffix=".bhmm", delete=False) as bhmm_temp_file:
        bhmm_path = bhmm_temp_file.name
    with NamedTemporaryFile(dir=temp_dir, suffix=".hmm", delete=False) as hmm_temp_file:
        hmm_path = hmm_temp_file.name
    try:
        hbuild = ["hmmbuild", "--amino", "-n", gene, hmm_path, aln_file]
        run_tool(hbuild, "hmmbuild", context=f"for {gene}",
                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

        bconvert = ["bathconvert", "--ct", ct, bhmm_path, hmm_path]
        run_tool(bconvert, "bathconvert", context=f"for {gene}",
                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)

        main_out = devnull
        if debug > 2:
            main_out = path.join(hmm_output_folder, f"{gene}.bathout")
        bsearch = [
            "bathsearch",
            "--cpu",
            "1",
            "--ct",
            ct,
            "--tblout",
            tbl_output,
            "-o",
            main_out,
            bhmm_path,
            nt_input_path,
        ]
        run_tool(bsearch, "bathsearch", context=f"for {gene}",
                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    finally:
        if path.exists(bhmm_path):
            remove(bhmm_path)
        if path.exists(hmm_path):
            remove(hmm_path)


def get_bath_results(tbl_output):
    """Parse a BATH bathsearch --tblout file and group hits by target.

    v2 prepends a 'hit ID' column to v1's layout, shifting every field by +1.
    We autodetect by scanning the comment header for that label and applying
    the offset uniformly. ali_from > ali_to means reverse strand.
    """
    data = defaultdict(list)

    is_gz = True
    file_content = None
    if path.exists(tbl_output + ".gz"):
        try:
            with igzip.open(tbl_output + ".gz", "rt") as f:
                file_content = f.readlines()
        except EOFError:
            remove(tbl_output + ".gz")
            file_content = ""
    else:
        if path.exists(tbl_output):
            with open(tbl_output, "r") as f:
                file_content = f.readlines()
            is_gz = False

    if not file_content:
        return None

    if not is_gz:
        remove(tbl_output)
        with igzip.open(tbl_output + ".gz", "wt") as f:
            f.writelines(file_content)

    # Detect v2 layout: the header line lists 'hit ID' as the first column.
    # When detected, every column we care about is shifted by +1 relative to
    # the v1.0.4 layout.
    layout_offset = 0
    for line in file_content:
        if line.startswith("#"):
            # Header lines vary in spacing; just look for the hit-ID label.
            if "hit id" in line.lower():
                layout_offset = 1
                break
            # Stop scanning once we hit the dashed separator (`#---...`).
            if line.startswith("#---"):
                break

    target_idx = 0 + layout_offset
    hmm_from_idx = 5 + layout_offset
    hmm_to_idx = 6 + layout_offset
    ali_from_idx = 8 + layout_offset
    ali_to_idx = 9 + layout_offset
    evalue_idx = 12 + layout_offset
    score_idx = 13 + layout_offset
    min_fields = score_idx + 1

    for line in file_content:
        if line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < min_fields:
            continue

        target_name = fields[target_idx]
        hmm_start = int(fields[hmm_from_idx]) - 1
        hmm_end = int(fields[hmm_to_idx])
        ali_from = int(fields[ali_from_idx])
        ali_to = int(fields[ali_to_idx])
        evalue = float(fields[evalue_idx])
        score = float(fields[score_idx])
        if evalue > MAX_HIT_EVALUE:
            continue

        data[target_name].append(
            (ali_from, ali_to, score, hmm_start, hmm_end, evalue)
        )

    return data.items()


def get_diamondhits(
    rocks_hits_db: RocksDB,
) -> dict[str, list]:
    """Returns a dictionary of gene to corresponding hits.

    Args:
    ----
        rocks_hits_db (RocksDB): RocksDB instance
    Returns:
        dict[str, list[Hit]]: Dictionary of gene to corresponding hits
    """
    present_genes = rocks_hits_db.get("getall:presentgenes")
    if not present_genes:
        logv("ERROR: No genes found in hits database")
        logv("Please make sure Diamond completed successfully")
        return None, None
    genes_to_process = present_genes.split(",")

    # Per-key get_bytes, deliberately not a batched MultiGet: benchmarked at
    # 1.4-2.2x SLOWER here (it copies every key in and builds every result
    # PyBytes at once, while per-key borrows and streams).
    gene_based_results = []
    for gene in genes_to_process:
        gene_result = rocks_hits_db.get_bytes(f"gethits:{gene}")
        if not gene_result:
            logv(f"WARNING: No hits found for {gene}. If you are using a gene list file this may be a non-issue")
            continue
        gene_based_results.append((gene, gene_result))

    return genes_to_process, gene_based_results


