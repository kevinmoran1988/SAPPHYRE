import re
import subprocess
from tempfile import NamedTemporaryFile

from .core import logv, logerr
from .bhmm_cache import ensure_entry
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
        # assign_genomic_coords maps reverse q back as chomp_len - q, so these
        # put the chomp span on exactly the bases the sequence came from.
        qstart = chomp_len - ali_from - 1
        qend = chomp_len - ali_to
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


def build_window_index(original_coords):
    """Group the per-window coords by scaffold, sorted by start, for lookup."""
    from collections import defaultdict

    index = defaultdict(list)
    for node, meta in original_coords.items():
        index[meta[0]].append((meta[1], meta[2], int(node)))
    # prepare chomps each scaffold front to back, so the lists usually arrive
    # sorted; only pay for a sort when they did not.
    for parent, entries in index.items():
        if any(entries[i][0] < entries[i - 1][0] for i in range(1, len(entries))):
            entries.sort()
    return index


def merge_node_runs(node_ids, original_coords):
    """Group nodes into contiguous per-scaffold runs.

    Overlapping windows join; a gap in the layout (an N-run prepare skipped)
    starts a new run. Returns ``{scaffold: [(start, end, spans), ...]}``, each
    run with the windows it covers, for attributing a hit back to a node.
    """
    from collections import defaultdict

    by_scaffold = defaultdict(list)
    for node in node_ids:
        meta = original_coords.get(str(node)) or original_coords.get(node)
        if meta is not None:
            by_scaffold[meta[0]].append((meta[1], meta[2], int(node)))

    out = {}
    for scaffold, spans in by_scaffold.items():
        runs = []
        for start, end, node in sorted(spans):
            if runs and start <= runs[-1][1] + 1:
                runs[-1][1] = max(runs[-1][1], end)
                runs[-1][2].append((start, end, node))
            else:
                runs.append([start, end, [(start, end, node)]])
        out[scaffold] = [(a, b, sp) for a, b, sp in runs]
    return out


def attribute_to_window(index, parent, chomp_start, chomp_end):
    """Resolve genomic coords back to the window holding the hit's start.

    Whole-scaffold and per-locus records carry no node identity, so the hit is
    attributed to the window containing its start; every other window it covers
    is returned as children. Returns ``(node, children, win_start, win_len)``
    or ``(None, [], 0, 0)`` -- the window extent lets the caller rebase
    record-relative coords onto that window.
    """
    import bisect

    entries = index.get(parent)
    if not entries:
        return None, [], 0, 0
    pos = bisect.bisect_right(entries, (chomp_start, float("inf"), 0))
    node = None
    win_start = win_len = 0
    for i in range(min(pos, len(entries) - 1), -1, -1):
        start, end, nid = entries[i]
        if start <= chomp_start <= end:
            node, win_start, win_len = nid, start, end - start
            break
        if end < chomp_start - 2000:
            break
    if node is None:
        return None, [], 0, 0
    children = [
        nid
        for start, end, nid in entries[max(0, pos - 1):]
        if nid != node and start <= chomp_end and end >= chomp_start
    ]
    return node, children, win_start, win_len


# A diamond hit whose span the gene's BATH hits already cover this much is the same locus seen
# from an overlapping window, not a rescue.
RESCUE_COVERED_FRAC = 0.5


def hit_genomic_span(meta, frame, qstart, qend):
    """(start, end) on the scaffold of a window-relative hit, mapped as assign_genomic_coords maps it."""
    _parent, win_start, _win_end, _plen, chomp_len = meta
    if frame < 0:
        return (chomp_len - qend) + win_start, (chomp_len - qstart) + win_start - 1
    return qstart + win_start, qend + win_start - 1


def covered_spans(hits, coords):
    """Merged scaffold spans of hits, keyed by (scaffold, strand sign)."""
    spans = defaultdict(list)
    for h in hits:
        meta = coords.get(str(h.node))
        if meta is not None:
            spans[(meta[0], 1 if h.frame > 0 else -1)].append(hit_genomic_span(meta, h.frame, h.qstart, h.qend))
    merged = {}
    for key, v in spans.items():
        v.sort()
        out = [list(v[0])]
        for lo, hi in v[1:]:
            if lo <= out[-1][1] + 1:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        merged[key] = out
    return merged


def rescue_is_covered(meta, frame, qstart, qend, covered):
    """True when covered_spans already hold RESCUE_COVERED_FRAC of this window-relative hit's span."""
    lo, hi = hit_genomic_span(meta, frame, qstart, qend)
    seen = sum(max(0, min(hi, b) - max(lo, a) + 1)
               for a, b in covered.get((meta[0], 1 if frame > 0 else -1), ()))
    return seen >= RESCUE_COVERED_FRAC * max(1, hi - lo + 1)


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


def run_bath(gene, aln_file, nt_input_path, tbl_output, table, debug, hmm_output_folder,
             temp_dir, bhmm_folder=None, min_orf=None):
    """Build a per-gene HMM and run BATH bathsearch against ``nt_input_path``.

    Writes hits to ``tbl_output``.

    With ``bhmm_folder`` the model goes to the bhmm cache and stays there for
    align's pass 1 to reuse; the model is rebuilt whenever hmmsearch reruns
    against an empty cache. Without it the model is a temp file, removed after
    the search.

    ``--informat afa`` is required: BATH will not autodetect an aligned FASTA
    and errors out asking to be told. bathbuild takes no ``--amino`` -- BATH
    profiles are amino by definition.

    The codon table (global ``-t/--table``) goes to both tools. bathbuild bakes
    it into the model as ``CODON TABLE``; bathsearch defaults to ``--ct 1`` and
    aborts outright when that disagrees with the model, so both flags come off
    the same ``ct`` local and cannot drift apart.

    ``min_orf`` is bathsearch ``-l``, the shortest ORF in amino acids it
    searches; None leaves BATH's default (20), which no read under 60 nt passes.
    """
    ct = str(table or 1)
    # get_bath_results reads <tbl>.gz first; a rejected one would hide this search.
    if path.exists(tbl_output + ".gz"):
        remove(tbl_output + ".gz")
    cached = bool(bhmm_folder)
    if cached:
        _, bhmm_path = ensure_entry(bhmm_folder, gene, aln_file, ct)
    else:
        with NamedTemporaryFile(dir=temp_dir, suffix=".bhmm", delete=False) as bhmm_temp_file:
            bhmm_path = bhmm_temp_file.name
    try:
        if not cached:
            bbuild = [
                "bathbuild",
                "--informat",
                "afa",
                "--cpu",
                "1",
                "--ct",
                ct,
                "-n",
                gene,
                bhmm_path,
                aln_file,
            ]
            run_tool(bbuild, "bathbuild", context=f"for {gene}",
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
            *(["-l", str(min_orf)] if min_orf is not None else []),
            bhmm_path,
            nt_input_path,
        ]
        run_tool(bsearch, "bathsearch", context=f"for {gene}",
                 stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    finally:
        if not cached and path.exists(bhmm_path):
            remove(bhmm_path)


# The header labels BATH prints for the columns we consume, lowercased.
_BATH_COLUMN_LABELS = {
    "target": "target name",
    "hmm_from": "hmm from",
    "hmm_to": "hmm to",
    "ali_from": "ali from",
    "ali_to": "ali to",
    "evalue": "e-value",
    "score": "score",
}


def _bath_column_indices(file_content, tbl_output=""):
    """Map our field names to --tblout column positions for this file.

    Reads the '#' header, whose labels are separated by runs of two or more
    spaces (individual labels contain single spaces, e.g. 'ali from').

    Raises ValueError when no header carries every label we need. Guessing at
    positions is what produced the bias-as-E-value bug this replaced: fixed
    offsets read plausible numbers out of the wrong columns and corrupted
    scores silently for months. A file we cannot map is a file we refuse.
    """
    for line in file_content:
        if not line.startswith("#"):
            break
        if line.startswith("#-"):
            continue
        labels = [
            label.lower()
            for label in re.split(r"\s{2,}", line.lstrip("#").strip())
            if label
        ]
        if not labels:
            continue
        found = {}
        for name, label in _BATH_COLUMN_LABELS.items():
            if label in labels:
                found[name] = labels.index(label)
        if len(found) == len(_BATH_COLUMN_LABELS):
            return found

    where = f" in {tbl_output}" if tbl_output else ""
    logerr(
        f"Could not find the bathsearch --tblout column header{where}. "
        f"Expected labels: {sorted(_BATH_COLUMN_LABELS.values())}. "
        "SAPPHYRE requires BATH >= 2.0.0-rc4; check the installed version."
    )
    raise ValueError(f"unrecognised bathsearch --tblout header{where}")


def get_bath_results(tbl_output):
    """Parse a BATH bathsearch --tblout file and group hits by target.

    Requires BATH >= 2.0.0-rc4. Columns are located by the labels in the '#'
    header rather than by fixed positions: BATH has reordered this table in a
    way no single offset describes, so a header we cannot map raises instead
    of being guessed at. ali_from > ali_to means reverse strand.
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

    idx = _bath_column_indices(file_content, tbl_output)
    target_idx = idx["target"]
    hmm_from_idx = idx["hmm_from"]
    hmm_to_idx = idx["hmm_to"]
    ali_from_idx = idx["ali_from"]
    ali_to_idx = idx["ali_to"]
    evalue_idx = idx["evalue"]
    score_idx = idx["score"]
    min_fields = max(idx.values()) + 1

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


